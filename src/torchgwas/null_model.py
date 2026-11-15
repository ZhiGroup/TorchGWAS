"""Linear mixed null model on the GPU, for the two-step mixed-model association.

The method is TorchGWAS2's (M. Zhang, H. Chen et al., medRxiv
10.64898/2026.09.10.26362744); this is an independent implementation of its
mathematics, not a port of its code.

Step 1, per phenotype on its own observed samples S (n = |S|), fits

    y = X a + u + e,   u ~ N(0, tau_g K),   e ~ N(0, tau_e I),
    Sigma = tau_e I + tau_g K,   P = Sigma^-1 - Sigma^-1 X (X' Sigma^-1 X)^-1 X' Sigma^-1

by average-information REML (GMMAT's glmmkin.ai iteration), and returns the
pseudo-phenotype e = c1 P y (zero outside S) and a scalar c2 with

    c1 = tr(K_all) / tr(P K),        c2 = c1 ||P y||^2 / (N - 1),

where K_all is the kinship over all N analysed samples. Both factors are exact
traces, with no random markers. Step 2 (the genome scan) correlates the
covariate-adjusted genotype with e; with r that correlation,

    z = sqrt(c2) r sqrt(N - 2) / sqrt(1 - r^2),   BETA = g'e / g'g,   p = 2 Phi(-|z|).

**Why this is fast on a GPU.** A sparse kinship (relatives only, as UK
Biobank's) falls apart into small families: the connected components of its
graph. Sigma is block diagonal over them, so each family is a tiny dense
matrix, factorised exactly, and every family of every phenotype is factorised
in one batched call. A sample a phenotype misses keeps an identity row and
column in its family block and a zero in the data, which is exactly the
restriction of Sigma to that phenotype's samples. All phenotypes iterate
together, each with its own variance components and its own convergence.

Matching the reference to its six printed digits needs its iteration exactly:
an EM-type first step, AI updates with step halving and zeroing below tol,
the joint relative-change test on (alpha, tau), a refit with any component
that reached the boundary fixed at zero, and the scaled residual taken from
the last iteration's starting point and divided by the final tau_e.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .reduce import SignificantPairs

TOL = 1e-5
MAX_ITER = 500
# A family larger than this is a dense block per phenotype: (batch x s x s)
# float64. Larger components mean a dense relationship matrix, which this
# solver does not take; sparsify it (relatives only) first.
MAX_BLOCK = 8192


@dataclass
class Kinship:
    """A symmetric sparse relatedness matrix over the analysed samples, in their order.

    `diagonal` holds K_ii; `rows`, `cols`, `values` the off-diagonal pairs, each
    unordered pair once (i < j).
    """
    n: int
    diagonal: np.ndarray
    rows: np.ndarray
    cols: np.ndarray
    values: np.ndarray

    @classmethod
    def from_triplets(cls, sample_ids, id1, id2, values, *, diagonal=1.0):
        """Triplets (ID1, ID2, value) aligned to `sample_ids`, TorchGWAS2's convention.

        Every sample gets K_ii = `diagonal`, and a listed (i, i) value is added
        to it (several are summed). An off-diagonal pair keeps its first
        listing in either order. Pairs naming samples outside `sample_ids` are
        dropped, and a sample the file never names is unrelated to everyone.
        So a file of 2 x kinship with diagonal rows of 1 wants diagonal=0, and
        a file of kinship coefficients without diagonal rows diagonal=0.5.
        """
        index = {str(sample): position for position, sample in enumerate(sample_ids)}
        n = len(index)
        diag = np.full(n, float(diagonal), dtype=np.float64)
        seen = set()
        rows, cols, kept = [], [], []
        for a, b, value in zip(id1, id2, values):
            i, j = index.get(str(a)), index.get(str(b))
            if i is None or j is None:
                continue
            value = float(value)
            if i == j:
                diag[i] += value
                continue
            pair = (i, j) if i < j else (j, i)
            if pair in seen:
                continue
            seen.add(pair)
            rows.append(pair[0])
            cols.append(pair[1])
            kept.append(value)
        return cls(n, diag, np.asarray(rows, dtype=np.int64), np.asarray(cols, dtype=np.int64),
                   np.asarray(kept, dtype=np.float64))

    @classmethod
    def from_file(cls, path, sample_ids, *, diagonal=1.0, delimiter=None):
        """A three-column text file (ID1, ID2, value) with one header line; whitespace-split by default."""
        id1, id2, values = [], [], []
        with open(Path(path), encoding='utf-8') as handle:
            next(handle, None)
            for line in handle:
                fields = [field.strip().strip('"') for field in
                          (line.split(delimiter) if delimiter else line.split())]
                if not fields or fields == ['']:
                    continue
                if len(fields) != 3:
                    raise ValueError(f'kinship rows need three columns (ID1, ID2, value): {line.strip()!r}')
                id1.append(fields[0])
                id2.append(fields[1])
                values.append(fields[2])
        return cls.from_triplets(sample_ids, id1, id2, values, diagonal=diagonal)

    def trace(self):
        return float(self.diagonal.sum())

    def subset(self, kept):
        """This kinship over the samples at positions `kept` (increasing), in that order."""
        kept = np.asarray(kept, dtype=np.int64)
        position = np.full(self.n, -1, dtype=np.int64)
        position[kept] = np.arange(kept.size)
        rows, cols = position[self.rows], position[self.cols]
        both = (rows >= 0) & (cols >= 0)
        return Kinship(int(kept.size), self.diagonal[kept], rows[both], cols[both], self.values[both])

    def families(self, device='cpu'):
        """Connected components as (size, sample indices (B x size), dense blocks (B x size x size)), by size.

        Tensors on `device`. Each sample is labelled with its component's
        smallest index (components.component_labels: the GPU union-find, or
        hook-to-root where it does not run), so families come out in the same
        order whichever runs.
        """
        import torch
        from .components import component_labels
        device = torch.device(device)
        n = self.n
        rows = torch.as_tensor(self.rows, dtype=torch.int64, device=device)
        cols = torch.as_tensor(self.cols, dtype=torch.int64, device=device)
        label = component_labels(rows, cols, n, device)
        _, family = torch.unique(label, return_inverse=True)
        sizes = torch.bincount(family)
        if int(sizes.max()) > MAX_BLOCK:
            raise ValueError(f'a family of {int(sizes.max())} related samples exceeds {MAX_BLOCK}: the kinship '
                             'is too dense for the block solver; keep relatives only (e.g. kinship > 0.05)')
        order = torch.sort(family, stable=True).indices          # by family, then sample index
        starts = torch.cumsum(sizes, 0) - sizes
        position = torch.empty(n, dtype=torch.int64, device=device)  # place of each sample in its family
        position[order] = torch.arange(n, device=device) - starts[family[order]]
        diagonal = torch.as_tensor(self.diagonal, dtype=torch.float64, device=device)
        values = torch.as_tensor(self.values, dtype=torch.float64, device=device)
        groups = []
        for size in torch.unique(sizes).tolist():
            members = (sizes == size).nonzero()[:, 0]
            slot = torch.full_like(sizes, -1)
            slot[members] = torch.arange(members.numel(), device=device)
            index = torch.empty((members.numel(), size), dtype=torch.int64, device=device)
            chosen = (sizes[family] == size).nonzero()[:, 0]
            index[slot[family[chosen]], position[chosen]] = chosen
            blocks = torch.zeros((members.numel(), size, size), dtype=torch.float64, device=device)
            blocks.diagonal(dim1=1, dim2=2).copy_(diagonal[index])
            pairs = (sizes[family[rows]] == size).nonzero()[:, 0]
            b = slot[family[rows[pairs]]]
            i, j = position[rows[pairs]], position[cols[pairs]]
            blocks[b, i, j] = values[pairs]
            blocks[b, j, i] = values[pairs]
            groups.append((int(size), index, blocks))
        return groups


@dataclass
class MixedModelStatistic:
    """What step 2 needs per phenotype column: sqrt(c2), and the pseudo-phenotype's SD.

    The scan standardises each pseudo-phenotype column, so its beta is per SD
    of e; beta_scale restores BETA = g'e / g'g.
    """
    trait_scale: np.ndarray
    beta_scale: np.ndarray
    # exact_score.ExactScoreModel (missing_phenotype='exact'): the scan forms the
    # exact score test's z and BETA instead of the scaled t.
    exact_score: object = None

    def select(self, columns):
        """This statistic for a trait tile (a slice or index array of columns), or self for None."""
        if columns is None:
            return self
        return MixedModelStatistic(np.asarray(self.trait_scale)[columns], np.asarray(self.beta_scale)[columns],
                                   None if self.exact_score is None else self.exact_score.select(columns))


class NormalSignificantPairs(SignificantPairs):
    """SignificantPairs on a standard normal statistic (the mixed-model z).

    One critical |z| for every df: the selection must see z, which the scan
    forms from t on the device before it selects (linear._mixed_model_statistic).
    Kept out of reduce.py, whose bytes the device selector's kernel census pins.
    """

    def prepare_integer_df(self, n_samples: int, n_traits: int):
        if isinstance(n_samples, bool) or not isinstance(n_samples, int) or n_samples < 1:
            raise ValueError('Positive sample count required for critical-value table')
        table = np.full(n_samples + 1, self._critical_z(n_traits), dtype=np.float64)
        table[0] = np.nan
        table.setflags(write=False)
        return table

    def critical_abs_t(self, variant_df, n_traits: int):
        df = np.asarray(variant_df, dtype=np.float64)
        return np.where(df > 0, self._critical_z(n_traits), np.nan)

    def _critical_z(self, n_traits):
        import torch
        threshold = self.resolved_threshold(n_traits)
        return 0.0 if threshold == 1.0 else float(-torch.special.ndtri(
            torch.tensor(threshold / 2.0, dtype=torch.float64)))


class MixedModelJagwas:
    """JAGWAS under the mixed model, around an unchanged JagwasReduction or JagwasGroups.

    R stays what JAGWAS takes from the scanned panel: under the mixed model the
    panel is the null model's residuals (the pseudo-phenotypes), so R is their
    correlation. The scores become the mixed-model ones,
        sqrt(c2) sqrt(n - 2) r = z sqrt(c2 (n - 2) / df),   z = t / sqrt(1 + t^2 / df),
    formed here and handed to JAGWAS with df = inf, which makes its own score
    form t / sqrt(1 + t^2 / df) the identity, exactly. A variant flagged
    linear.FLAT_STATUS (no variation left) enters with zero scores as valid and
    leaves with T = 0, p = 1, keeping its status.

    A wrapper, not a change to jagwas_projection.py: that file's bytes identify
    the recorded JAGWAS work census (reduction_tensor_work.source_sha256).
    """

    mode = 'jagwas'

    def __init__(self, inner):
        self.inner = inner

    def __getattr__(self, name):
        return getattr(self.inner, name)

    def spawn(self):
        return MixedModelJagwas(self.inner.spawn())

    def reduce(self, beta, t, status, variant_df, width, mixed_model=None):
        import torch
        from .utils import FLAT_STATUS
        if mixed_model is None:
            raise ValueError('the mixed-model JAGWAS needs the scan\'s mixed_model scales')
        scale, n_minus_2 = mixed_model
        df = variant_df.unsqueeze(1)
        scores = t * torch.rsqrt(1.0 + t * t / df) * scale * torch.sqrt(n_minus_2 / variant_df).unsqueeze(1)
        flat = status == FLAT_STATUS
        joint = self.inner.reduce(beta, scores, torch.where(flat, torch.zeros_like(status), status),
                                  torch.full_like(variant_df, float('inf')), width)
        return (*joint[:3], status, variant_df)


@dataclass
class NullModel:
    """Step 1's result: everything step 2 needs, and diagnostics."""
    pseudo_phenotype: np.ndarray        # N x K, c1 * P y, zero where missing (a device tensor if kept there)
    c1: np.ndarray                      # K
    c2: np.ndarray                      # K
    tau: np.ndarray                     # K x 2: (tau_e, tau_g); tau_g is 0 without kinship
    alpha: np.ndarray                   # K x p fixed effects
    n_observed: np.ndarray              # K
    iterations: np.ndarray              # K (AI iterations of the final fit; 0 without kinship)
    converged: np.ndarray               # K
    seconds: float = 0.0
    details: dict = field(default_factory=dict)
    pseudo_sd: np.ndarray | None = None  # K, the float64 column SD, taken before any float32 conversion
    covariate_rank: np.ndarray | None = None  # K, the columns of [1, covariates] the phenotype's samples identify

    def statistic(self):
        """The pseudo-phenotype as float32 for the scan, and its MixedModelStatistic."""
        sd = self.pseudo_phenotype.std(0) if self.pseudo_sd is None else self.pseudo_sd
        pseudo = self.pseudo_phenotype
        if isinstance(pseudo, np.ndarray):
            pseudo = pseudo.astype(np.float32, copy=False)
        else:
            import torch
            pseudo = pseudo.to(torch.float32)
        return pseudo, MixedModelStatistic(np.sqrt(self.c2), sd)

    def record(self):
        """A JSON-ready summary for the run metadata; per-phenotype values go to write_table."""
        def spread(values):
            return None if values.size == 0 else dict(zip(('min', 'median', 'max'),
                                                         (float(v) for v in np.quantile(values, [0, 0.5, 1]))))
        return dict(method='two-step linear mixed model (TorchGWAS2: medRxiv 10.64898/2026.09.10.26362744)',
                    model=self.details.get('model'), seconds=round(self.seconds, 3),
                    # c1, c2 over all analysed samples ('all', TorchGWAS2's) or each phenotype's own ('own')
                    factor_samples=self.details.get('samples'),
                    converged=int(self.converged.sum()), traits=int(self.c2.size),
                    max_iterations=int(self.iterations.max(initial=0)),
                    # phenotypes whose observed samples leave [1, covariates] rank-deficient, fitted
                    # without the covariates they cannot identify (_identified_columns)
                    rank_deficient=None if self.covariate_rank is None else int(
                        (self.covariate_rank < self.alpha.shape[1]).sum()),
                    boundary_tau_g=int((self.tau[:, 1] == 0).sum()) if self.details.get('model') == 'mixed' else None,
                    families=self.details.get('families'),
                    c2=spread(self.c2), tau_e=spread(self.tau[:, 0]), tau_g=spread(self.tau[:, 1]))

    def write_table(self, path, names=None):
        """One tab-separated row per phenotype: its sample count, variance components, factors and fit."""
        names = [f'trait_{k}' for k in range(self.c2.size)] if names is None else list(names)
        rank = self.covariate_rank
        with open(path, 'w', encoding='utf-8') as handle:
            handle.write('trait\tn_observed\ttau_e\ttau_g\tc1\tc2\titerations\tconverged'
                         + ('\tcovariate_rank\n' if rank is not None else '\n'))
            for k, name in enumerate(names):
                handle.write(f'{name}\t{self.n_observed[k]}\t{self.tau[k, 0]:.17g}\t{self.tau[k, 1]:.17g}\t'
                             f'{self.c1[k]:.17g}\t{self.c2[k]:.17g}\t{self.iterations[k]}\t{int(self.converged[k])}'
                             + (f'\t{rank[k]}\n' if rank is not None else '\n'))


def design_matrix(covariates, n):
    """[1, covariates], dropping a covariate collinear with those before it.

    TorchGWAS2's rule: unpivoted Householder QR, column j dropped when
    |R_jj| < max |R_jj| sqrt(eps_float64).
    """
    columns = np.ones((n, 1)) if covariates is None else np.column_stack(
        [np.ones(n), np.asarray(covariates, dtype=np.float64)])
    r = np.linalg.qr(columns, mode='r')
    diagonal = np.abs(np.diag(r))
    keep = diagonal >= diagonal.max() * math.sqrt(np.finfo(np.float64).eps)
    keep[0] = True
    return columns[:, keep], keep[1:] if covariates is not None else np.zeros(0, dtype=bool)


# A covariate is left out of a phenotype's null model when the share of its sum of squares over the
# phenotype's observed samples that the covariates before it leave unexplained (the squared pivot of the
# unit-diagonal X_S'X_S's Cholesky factor) is below this. On voxel panels full-rank phenotypes stay near
# 1e-4 and above; a covariate identical to another, or constant, on the observed samples falls to rounding
# (~1e-15) or fails the factorisation.
RANK_TOL = 1e-10


def _identified_columns(xtx):
    """Which columns of [1, covariates] each phenotype's observed samples identify: k x p bool.

    xtx: X_S'X_S per phenotype (k x p x p). design_matrix's rule, per phenotype and in column order: a
    column is dropped when, given the kept columns before it, what is left of it on S is below RANK_TOL of
    its sum of squares there (a column that is zero on S, a multiple of the intercept there, or equal there
    to an earlier one). One batched Cholesky pass settles the full-rank phenotypes, which keep everything;
    only the others take the column-by-column pass.
    """
    import torch
    k, p, _ = xtx.shape
    d = torch.diagonal(xtx, dim1=-2, dim2=-1)
    s = torch.where(d > 0, torch.rsqrt(torch.where(d > 0, d, torch.ones_like(d))), torch.zeros_like(d))
    unit = xtx * s[:, :, None] * s[:, None, :]
    keep = torch.ones(k, p, dtype=torch.bool, device=xtx.device)
    factor, info = torch.linalg.cholesky_ex(unit)
    pivot = torch.diagonal(factor, dim1=-2, dim2=-1) ** 2
    suspect = (info != 0) | ~(pivot >= RANK_TOL).all(1) | ~(d > 0).all(1)
    if not bool(suspect.any()):
        return keep
    rows = suspect.nonzero()[:, 0]
    c, dr = unit[rows], d[rows]
    low = torch.zeros_like(c)                 # the kept columns' factor; dropped rows and columns stay zero
    kept = torch.ones(rows.numel(), p, dtype=torch.bool, device=xtx.device)
    for j in range(p):
        lj = low[:, j, :j]
        rest = c[:, j, j] - (lj * lj).sum(1)
        ok = (rest >= RANK_TOL) & (dr[:, j] > 0)
        kept[:, j] = ok
        root = torch.sqrt(torch.where(ok, rest, torch.ones_like(rest)))
        low[:, j, j] = torch.where(ok, root, torch.zeros_like(root))
        low[:, j, :j] = torch.where(ok[:, None], lj, torch.zeros_like(lj))
        if j + 1 < p:
            below = (c[:, j + 1:, j] - torch.einsum('bij,bj->bi', low[:, j + 1:, :j], lj)) / root[:, None]
            low[:, j + 1:, j] = torch.where(ok[:, None], below, torch.zeros_like(below))
    keep[rows] = kept
    return keep


def _kept_inverse(a, keep):
    """The inverse of a (k x p x p, symmetric) over each phenotype's kept columns, zero in the dropped rows
    and columns: (X_S' W X_S)^-1 of the design without the covariates S cannot identify, so alpha, P and the
    traces are those of the fit that leaves them out. A phenotype whose weights are not finite (variance
    components both fixed at zero) gets NaN, as the full-rank path's Cholesky gives it, rather than stopping
    the batch."""
    import torch
    kf = keep.to(a.dtype)
    inner = a * kf[:, :, None] * kf[:, None, :] + torch.diag_embed(1 - kf)
    factor, info = torch.linalg.cholesky_ex(inner)
    failed = info != 0
    if bool(failed.any()):
        factor = torch.where(failed[:, None, None], torch.eye(a.shape[1], dtype=a.dtype, device=a.device), factor)
    inverse = torch.cholesky_inverse(factor) * kf[:, :, None] * kf[:, None, :]
    return torch.where(failed[:, None, None], torch.full_like(inverse, float('nan')), inverse)


def fit_null_model(phenotype, covariates=None, kinship: Kinship | None = None, *, device='cuda',
                   tol=TOL, max_iter=MAX_ITER, trait_batch=None, pseudo_dtype=np.float64,
                   keep_on_device=False, exact=False):
    """Fit every phenotype column's null model; NaN marks a missing value.

    phenotype (N x K) and covariates (N x q, no intercept) share the sample
    order of `kinship`. Without kinship the model is ordinary least squares,
    in closed form: e = N (y - X b) / (n - p) and c2 = N / (N - 1).

    Each phenotype is fitted on its own observed samples S (n = |S|) either
    way. By default (TorchGWAS2's convention) the factors use every analysed
    sample, c1 = tr(K_all) / tr(P K) and c2 = c1 ||P y||^2 / (N - 1), and the
    pseudo-phenotype is 0 outside S. exact=True takes them over S alone,
    c1 = tr(K_S) / tr(P K) and c2 = c1 ||P y||^2 / (n - 1) (without kinship
    e = n (y - X b) / (n - p) and c2 = n / (n - 1)), leaves the pseudo-phenotype
    NaN outside S and its SD over S: for a scan that tests each phenotype on its
    own samples (missing_phenotype='exact').

    A phenotype whose observed samples cannot identify every column of
    [1, covariates] (a covariate constant there, or equal there to another:
    the masks of a voxel panel do this) is fitted without those columns,
    exactly as with them dropped (_identified_columns); covariate_rank and
    record()['rank_deficient'] report it. Full-rank phenotypes take the same
    solves as before.

    The phenotype crosses to the device one block of columns at a time and
    everything else runs there: the checks, the fit, the boundary refits and
    the column SD. pseudo_dtype=np.float32 returns the pseudo-phenotype in the
    scan's precision, converted on the device after the float64 fit.
    keep_on_device=True leaves it there as a tensor, for a scan on the same
    device, when it fits; otherwise it is NumPy.
    """
    import time
    import torch

    started = time.perf_counter()
    y_all = np.asarray(phenotype)
    if y_all.ndim == 1:
        y_all = y_all[:, None]
    n, traits = y_all.shape
    x, _ = design_matrix(covariates, n)
    p = x.shape[1]
    device = torch.device(device)
    if kinship is not None and kinship.n != n:
        raise ValueError('kinship and phenotype sample counts differ')
    families = None if kinship is None else _Families(kinship, x, device)
    xt = torch.as_tensor(x, device=device, dtype=torch.float64)
    pseudo_torch = torch.float32 if np.dtype(pseudo_dtype) == np.float32 else torch.float64
    # The whole phenotype in and the whole result out in one copy each when
    # both fit in a tenth of the device; otherwise a column block at a time.
    free = torch.cuda.mem_get_info(device)[0] if device.type == 'cuda' else 0
    whole = y_all.nbytes + n * traits * np.dtype(pseudo_dtype).itemsize < 0.1 * free
    y_device = None
    if whole and y_all.flags.c_contiguous:
        y_device = torch.as_tensor(y_all, device=device)
    elif whole:  # a column slice or other strided view: column blocks, not a whole host copy
        y_device = torch.empty((n, traits), dtype=torch.from_numpy(y_all[:1, :1].copy()).dtype, device=device)
        step = max(1, (64 << 20) // max(1, n * y_all.itemsize))
        for first in range(0, traits, step):
            y_device[:, first:first + step] = torch.as_tensor(np.ascontiguousarray(y_all[:, first:first + step]),
                                                              device=device)
    pseudo_device = torch.empty(n, traits, dtype=pseudo_torch, device=device) if whole else None
    if trait_batch is None:
        trait_batch = _trait_batch(n, traits, p, families, device)
    out = dict(pseudo=None if whole else np.empty((n, traits), dtype=pseudo_dtype), sd=np.empty(traits),
               c1=np.empty(traits), c2=np.empty(traits), tau=np.empty((traits, 2)), alpha=np.empty((traits, p)),
               n_observed=np.empty(traits, np.int64), iterations=np.empty(traits, np.int64),
               converged=np.empty(traits, bool), rank=np.empty(traits, np.int64))
    for first in range(0, traits, trait_batch):
        stop = min(traits, first + trait_batch)
        y = (y_device[:, first:stop] if whole else
             torch.as_tensor(np.ascontiguousarray(y_all[:, first:stop]), device=device)).to(torch.float64)
        observed = ~torch.isnan(y)
        _check_columns(y, observed, p, first)
        m = observed.to(torch.float64)
        y = torch.where(observed, y, 0.0)
        fit = (_fit_unrelated(y, m, xt, exact) if families is None
               else _fit_mixed(families, y, m, tol, max_iter, exact))
        pseudo = fit.pop('pseudo')
        fit['n_observed'] = count = m.sum(0)
        if exact:   # the SD over S, and NaN outside it
            mean = (pseudo * m).sum(0) / count
            fit['sd'] = torch.sqrt((((pseudo - mean) * m) ** 2).sum(0) / count)
            pseudo = torch.where(observed, pseudo, torch.nan)
        else:
            fit['sd'] = pseudo.std(0, correction=0)
        if whole:
            pseudo_device[:, first:stop] = pseudo
        else:
            out['pseudo'][:, first:stop] = pseudo.to(pseudo_torch).cpu().numpy()
        for key, value in fit.items():
            out[key][first:stop] = value.cpu().numpy()
    if whole:
        del y_device
        out['pseudo'] = pseudo_device if keep_on_device else pseudo_device.cpu().numpy()
    return NullModel(out['pseudo'], out['c1'], out['c2'], out['tau'], out['alpha'], out['n_observed'],
                     out['iterations'], out['converged'], seconds=time.perf_counter() - started,
                     details=dict(model='ols', samples='own' if exact else 'all') if families is None else dict(
                         model='mixed', families=families.sizes, trait_batch=trait_batch,
                         samples='own' if exact else 'all'),
                     pseudo_sd=out['sd'], covariate_rank=out['rank'])


def _trait_batch(n, traits, p, families, device):
    """Phenotype columns per device block: a fifth of free device memory.

    Per column: some 28 float64 columns of N live at once in the mixed fit,
    and at most every family a patch (eigenvectors, eigh workspace, rotated
    X); the closed-form fit holds about 8.
    """
    import torch
    if families is None:
        per_trait = 8 * 8 * n
    else:
        per_trait = 8 * (28 * n + sum(g['index'].shape[0] * g['size'] * (4 * g['size'] + p)
                                      for g in families.groups))
    budget = 0.2 * torch.cuda.mem_get_info(device)[0] if device.type == 'cuda' else 4 << 30
    return int(max(1, min(traits, budget // per_trait)))


def _check_columns(y, observed, p, first):
    """Refuse a binary phenotype column (two or fewer distinct values) or one with too few samples."""
    import torch
    low = torch.where(observed, y, torch.inf).amin(0)
    high = torch.where(observed, y, -torch.inf).amax(0)
    binary = ~(observed & (y != low) & (y != high)).any(0)
    if binary.any():
        raise ValueError(f'phenotype column {first + int(binary.nonzero()[0, 0])} has two or fewer distinct values: '
                         'binary traits need the logistic (PQL) null model, which is not implemented')
    if (observed.sum(0) <= p + 1).any():
        raise ValueError('a phenotype has too few observed samples for its null model')


def _fit_unrelated(y, m, xt, exact=False):
    """OLS per phenotype on its observed samples, a block of phenotypes at once (device tensors).

    The factors' sample count is N (all analysed samples), or with exact each
    phenotype's own n (fit_null_model).
    """
    import torch
    n, traits = y.shape
    xtx = torch.einsum('nk,ni,nj->kij', m, xt, xt)
    xty = (m * y).T @ xt
    keep = _identified_columns(xtx)
    deficient = ~keep.all(1)
    alpha = torch.linalg.solve_ex(xtx, xty.unsqueeze(-1))[0].squeeze(-1)
    if bool(deficient.any()):   # without the columns S cannot identify
        alpha[deficient] = (_kept_inverse(xtx[deficient], keep[deficient])
                            @ xty[deficient].unsqueeze(-1)).squeeze(-1)
    rank = keep.sum(1)
    residual = (y - xt @ alpha.T) * m
    count = m.sum(0)
    dof = count - rank.to(count.dtype)       # n - p for a full-rank phenotype, n - rank otherwise
    sigma2 = (residual ** 2).sum(0) / dof
    size = count if exact else torch.full_like(count, n)
    # c1 = N sigma^2 / (n - p) and r = residual / sigma^2, so c1 r = N residual / (n - p).
    c1 = size * sigma2 / dof
    return dict(pseudo=size * residual / dof, c1=c1, c2=size / (size - 1),
                tau=torch.stack((sigma2, torch.zeros_like(sigma2)), 1), alpha=alpha,
                iterations=torch.zeros(traits, dtype=torch.int64, device=y.device),
                converged=torch.ones(traits, dtype=torch.bool, device=y.device), rank=rank)


class _Families:
    """The kinship's families on the device, each in the eigenbasis of its own block.

    A family block is diagonalised once, K_b = U diag(lambda) U', and X rotated
    with it. For a phenotype that observes the whole family, U then makes
    Sigma = tau_e I + tau_g K diagonal at every tau. A family the phenotype
    observes only in part (a patch) is diagonalised again, on its observed
    members. In these coordinates each AI-REML iteration is elementwise over
    samples x phenotypes plus p x p reductions, with no solve per family.

    Rotated values sit in the family's own sample rows: row index[b, i] holds
    eigencomponent i of family b. Singletons are their own eigenbasis.
    """

    def __init__(self, kinship, x, device):
        import torch
        self.t = dict(device=device, dtype=torch.float64)
        self.n, self.p = x.shape
        self.trace_all = kinship.trace()
        self.kin_diag = torch.as_tensor(kinship.diagonal, **self.t)
        xt = self.x0 = torch.as_tensor(x, **self.t)
        self.x = xt.clone()                     # U' X, shared by phenotypes observing the whole family
        self.groups, self.sizes = [], []        # sizes: (family size, how many), singletons included
        for size, index, kin in kinship.families(device):
            self.sizes.append((size, int(index.shape[0])))
            if size == 1:
                continue
            lam, u = torch.linalg.eigh(kin)
            self.x[index] = torch.einsum('bji,bjp->bip', u, xt[index])
            # Every eigenvalue of a principal submatrix is >= -bound (Gershgorin).
            # A patch puts a missing member's coordinate at floor, well below.
            bound = kin.abs().sum(2).amax(1)
            self.groups.append(dict(size=size, index=index, kin=kin, lam=lam, u=u, x=xt[index],
                                    floor=-(2 * bound + 1), cut=-(bound + 0.5)))
        self.outer = (self.x[:, :, None] * self.x[:, None, :]).reshape(self.n, self.p * self.p)

    def load(self, y, m):
        """A phenotype batch (N x k, zeros where missing; m its 0/1 mask) in the families' coordinates.

        Sets y (rotated), lam (K's eigenvalue per coordinate), obs (1 for a
        coordinate of observed samples), shared (0 where a patch replaces the
        shared rotation) and the patches.
        """
        import torch
        self.y = y.clone()
        self.lam = self.kin_diag[:, None].expand_as(y).clone()
        self.obs = m.clone()
        self.shared = torch.ones_like(y)
        self.patches = []
        for g in self.groups:
            index, u = g['index'], g['u']
            mb = m[index]                                           # B x s x k
            self.y[index] = torch.einsum('bji,bjk->bik', u, y[index])
            self.lam[index] = g['lam'].unsqueeze(-1).expand_as(mb)
            b, k = torch.nonzero(mb.amin(1) == 0, as_tuple=True)    # (family, phenotype) missing a member
            if b.numel() == 0:
                continue
            rows, cols, mj = index[b], k[:, None], mb[b, :, k]       # J x s, J x 1, J x s
            masked = (g['kin'][b] * mj[:, :, None] * mj[:, None, :]
                      + torch.diag_embed((1 - mj) * g['floor'][b, None]))
            lam, uj = torch.linalg.eigh(masked)
            obs = (lam > g['cut'][b, None]).to(lam.dtype)
            self.y[rows, cols] = torch.einsum('jsi,js->ji', uj, y[rows, cols])
            self.lam[rows, cols] = lam * obs
            self.obs[rows, cols] = obs
            self.shared[rows, cols] = 0
            self.patches.append(dict(rows=rows, col=k, u=uj,
                                     x=torch.einsum('jsi,jsp->jip', uj, g['x'][b] * mj.unsqueeze(-1))))

    def gram(self, weights):
        """sum_n w X~ X~' per phenotype, for each N x k weight: (len(weights) x k x p x p)."""
        import torch
        k, p = weights[0].shape[1], self.p
        stacked = torch.cat([w * self.shared for w in weights], 1)
        out = (self.outer.T @ stacked).T.reshape(len(weights), k, p, p)
        for patch in self.patches:
            rows, cols = patch['rows'], patch['col'][:, None]
            for c, w in enumerate(weights):
                out[c].index_add_(0, patch['col'], torch.einsum('jsp,js,jsq->jpq', patch['x'], w[rows, cols],
                                                                patch['x']))
        return out

    def xt(self, v):
        """X~' v per phenotype (k x p) for an N x k v."""
        import torch
        out = (v * self.shared).T @ self.x
        for patch in self.patches:
            out.index_add_(0, patch['col'], torch.einsum('jsp,js->jp', patch['x'],
                                                         v[patch['rows'], patch['col'][:, None]]))
        return out

    def x_times(self, a):
        """X~ a_k per phenotype (N x k) for k x p coefficients a."""
        import torch
        out = self.x @ a.T
        for patch in self.patches:
            out[patch['rows'], patch['col'][:, None]] = torch.einsum('jsp,jp->js', patch['x'], a[patch['col']])
        return out

    def unrotate(self, v):
        """Rotated N x k values back to samples."""
        import torch
        out = v.clone()
        for g in self.groups:
            out[g['index']] = torch.einsum('bij,bjk->bik', g['u'], v[g['index']])
        for patch in self.patches:
            rows, cols = patch['rows'], patch['col'][:, None]
            out[rows, cols] = torch.einsum('jis,js->ji', patch['u'], v[rows, cols])
        return out


def _fit_mixed(families, y, m, tol, max_iter, exact=False):
    """AI-REML for a block of phenotypes (device tensors), with the boundary refits (exact: fit_null_model)."""
    import torch
    columns = None
    fixed = torch.zeros(y.shape[1], 2, dtype=torch.bool, device=y.device)
    for _ in range(3):  # two components: at most two boundary refits
        if columns is None:
            out = fit = _ai_reml(families, y, m, fixed, tol, max_iter, exact)
        else:
            fit = _ai_reml(families, y[:, columns], m[:, columns], fixed, tol, max_iter, exact)
            out['pseudo'][:, columns] = fit['pseudo']
            for key in ('c1', 'c2', 'tau', 'alpha', 'iterations', 'converged', 'rank'):
                out[key][columns] = fit[key]
        # A component that ended below 1.01 tol is fixed at zero and the
        # phenotype refitted from the start, until no new one does.
        newly = (fit['tau'] < 1.01 * tol) & ~fixed
        redo = newly.any(1)
        if not redo.any():
            break
        chosen = redo.nonzero()[:, 0]
        columns = chosen if columns is None else columns[chosen]
        fixed = (fixed | newly)[chosen]
    return out


def _ai_reml(families, y, m, fixed, tol, max_iter, exact=False):
    """AI-REML for a batch of k phenotypes: y (zero where missing) and its 0/1 mask m, N x k on the device.

    c1 = tr(K) / tr(P K) and c2 = c1 ||P y||^2 / (N - 1) take K's trace and N
    over all analysed samples, or with exact over the phenotype's own (fit_null_model).
    """
    import torch
    t = families.t
    n, k = y.shape
    xt = families.x0
    count = m.sum(0)
    families.load(y, m)
    yr, lam, obs = families.y, families.lam, families.obs

    def dot(a, b):          # sum over samples (or rotated coordinates), per phenotype
        return (a * b).sum(0)

    def state(tau):
        """Everything the scores need, at variance components tau (k x 2), in rotated coordinates.

        Sigma is diagonal there, with entries d = tau_e + tau_g lambda, so
        Sigma^-1 is the weight w = 1/d on observed coordinates and 0 elsewhere,
        and K is lambda.
        """
        w = torch.where(obs > 0, 1.0 / (tau[:, 0] + tau[:, 1] * lam), 0.0)
        xsx, sxsx, sxksx = families.gram([w, w * w, w * w * lam])
        factor = torch.linalg.cholesky_ex(xsx)[0]
        if any_deficient:   # their factor is not invertible: a placeholder, replaced below
            factor = torch.where(deficient[:, None, None], torch.eye(factor.shape[1], **t), factor)
        cov = torch.cholesky_inverse(factor)
        if any_deficient:   # (X_S' Sigma^-1 X_S)^-1 over the columns S identifies (_identified_columns)
            cov[deficient] = _kept_inverse(xsx[deficient], keep[deficient])
        alpha = (cov @ families.xt(w * yr).unsqueeze(-1)).squeeze(-1)
        py = w * (yr - families.x_times(alpha))

        def proj(v):         # P v = Sigma^-1 v - Sigma^-1 X cov X' Sigma^-1 v
            sv = w * v
            return sv - w * families.x_times((cov @ families.xt(sv).unsqueeze(-1)).squeeze(-1))

        # Traces over each phenotype's observed samples.
        tr_p = w.sum(0) - torch.einsum('kpq,kqp->k', cov, sxsx)
        tr_pk = (w * lam).sum(0) - torch.einsum('kpq,kqp->k', cov, sxksx)
        kpy = lam * py
        return dict(alpha=alpha, py=py, kpy=kpy, tr_p=tr_p, tr_pk=tr_pk, proj=proj,
                    pyy=dot(py, py), pykpy=dot(py, kpy))

    # Starting values: tau = var(y) / 2 per free component, tau_g further
    # divided by the mean kinship diagonal over the phenotype's samples.
    mean_y = (y * m).sum(0) / count
    variance = (((y - mean_y) * m) ** 2).sum(0) / (count - 1)
    mean_kin = (families.kin_diag[:, None] * m).sum(0) / count
    tau = torch.stack((variance / 2, variance / 2 / mean_kin), 1)
    tau = torch.where(fixed, torch.zeros_like(tau), tau)
    # The starting alpha: OLS on the phenotype's samples, without the columns they cannot identify.
    xtx = torch.einsum('nk,ni,nj->kij', m, xt, xt)
    keep = _identified_columns(xtx)
    deficient = ~keep.all(1)
    any_deficient = bool(deficient.any())
    xty = torch.einsum('nk,ni->ki', m * y, xt).unsqueeze(-1)
    alpha = torch.linalg.solve_ex(xtx, xty)[0].squeeze(-1)
    if any_deficient:
        alpha[deficient] = (_kept_inverse(xtx[deficient], keep[deficient]) @ xty[deficient]).squeeze(-1)

    # One EM-type step at the starting tau.
    s0 = state(tau)
    scores = torch.stack((s0['pyy'] - s0['tr_p'], s0['pykpy'] - s0['tr_pk']), 1)
    tau = torch.where(fixed, tau, torch.clamp(tau + tau ** 2 * scores / count[:, None], min=0))

    active = torch.ones(k, dtype=torch.bool, device=t['device'])
    converged = torch.zeros_like(active)
    iterations = torch.zeros(k, dtype=torch.int64, device=t['device'])
    final = dict(py=torch.zeros_like(yr), tr_pk=torch.zeros(k, **t),
                 tau0_e=torch.zeros(k, **t), tau=tau.clone(), alpha=alpha.clone())
    for _ in range(max_iter):
        tau0, alpha0 = tau, alpha
        s = state(tau0)
        alpha = torch.where(active[:, None], s['alpha'], alpha0)
        ppy = s['proj'](s['py'])
        pkpy = s['proj'](s['kpy'])
        ai = torch.stack((torch.stack((dot(s['py'], ppy), dot(ppy, s['kpy'])), 1),
                          torch.stack((dot(ppy, s['kpy']), dot(s['kpy'], pkpy)), 1)), 1)
        score = torch.stack((s['pyy'] - s['tr_p'], s['pykpy'] - s['tr_pk']), 1)
        # Fixed components: identity rows, zero scores, so their step is zero.
        eye = torch.eye(2, **t).expand(k, 2, 2)
        free = (~fixed).to(t['dtype'])
        ai = ai * free[:, :, None] * free[:, None, :] + eye * (1 - free)[:, :, None]
        # solve_ex: a phenotype whose AI matrix is singular (a degenerate fit) gets a non-finite step and leaves
        # the iteration below, instead of stopping the batch; the others' steps are solve's
        step = torch.linalg.solve_ex(ai, (score * free).unsqueeze(-1))[0].squeeze(-1)

        def bounded(delta):
            new = tau0 + delta
            return torch.where((new < tol) & (tau0 < tol), torch.zeros_like(new), new)
        new_tau = bounded(step)
        for _ in range(100):  # halve until no component is negative
            negative = (new_tau < 0).any(1)
            if not negative.any():
                break
            step = torch.where(negative[:, None], step / 2, step)
            new_tau = bounded(step)
        new_tau = torch.where(new_tau < tol, torch.zeros_like(new_tau), new_tau)
        tau = torch.where(active[:, None], new_tau, tau0)
        iterations += active.long()
        # This iteration's starting point is what the outputs use.
        final['py'] = torch.where(active, s['py'], final['py'])
        final['tr_pk'] = torch.where(active, s['tr_pk'], final['tr_pk'])
        final['tau0_e'] = torch.where(active, tau0[:, 0], final['tau0_e'])
        change = torch.maximum(
            ((alpha - alpha0).abs() / (alpha.abs() + alpha0.abs() + tol)).amax(1),
            ((tau - tau0).abs() / (tau.abs() + tau0.abs() + tol)).amax(1))
        done = active & (2 * change < tol)
        diverged = active & ~(tau.abs().amax(1) <= tol ** -2)     # NaN counts as diverged
        converged |= done
        active &= ~(done | diverged)
        if not active.any():
            break
    if exact:
        # The exact score test's U = g' P y and V = g' P g need one P: the final tau's.
        s = state(tau)
        final = dict(py=s['py'], tr_pk=s['tr_pk'], tau0_e=tau[:, 0])

    # Scaled residual: from the last iteration's starting point, divided by the
    # final tau_e. With tau_e fixed at zero (all variance in K) both are zero
    # and the ratio is taken as its limit, 1; GMMAT's form gives 0/0 there.
    ratio = torch.where((final['tau0_e'] == 0) & (tau[:, 0] == 0), torch.ones_like(tau[:, 0]),
                        final['tau0_e'] / tau[:, 0])
    r = families.unrotate(final['py']) * m * ratio    # m: exact zeros, not rounding, at missing samples
    if exact:
        c1 = (families.kin_diag[:, None] * m).sum(0) / final['tr_pk']
        c2 = c1 * (r ** 2).sum(0) / (count - 1)
    else:
        c1 = families.trace_all / final['tr_pk']
        c2 = c1 * (r ** 2).sum(0) / (n - 1)
    return dict(pseudo=r * c1, c1=c1, c2=c2, tau=tau, alpha=alpha, iterations=iterations, converged=converged,
                rank=keep.sum(1))
