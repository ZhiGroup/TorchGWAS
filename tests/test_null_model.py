"""The batched family-block null model against a dense, one-phenotype-at-a-time reference.

The reference below inverts each phenotype's full Sigma over its own observed
samples and follows the same AI-REML iteration; the batched solver must give
its pseudo-phenotype, c1, c2 and variance components.
"""
import numpy as np
import pytest
import torch

from torchgwas.null_model import Kinship, _identified_columns, _kept_inverse, design_matrix, fit_null_model

DEVICES = ['cpu'] + (['cuda:0'] if torch.cuda.is_available() else [])


def _reference(y_all, covariates, kin_dense, tol=1e-5, max_iter=500, exact=False):
    """Dense AI-REML per phenotype (GMMAT's iteration), and c1, c2, the pseudo-phenotype.

    exact: c1 = tr(K_S) / tr(P K) and c2 = c1 ||P y||^2 / (n - 1) over the
    phenotype's own samples S, the pseudo-phenotype NaN outside S, and P at
    the final tau (the exact score test's).
    """
    n, traits = y_all.shape
    x_all, _ = design_matrix(covariates, n)
    trace_all = np.trace(kin_dense)
    out = dict(pseudo=np.full((n, traits), np.nan if exact else 0.0), c1=np.zeros(traits), c2=np.zeros(traits),
               tau=np.zeros((traits, 2)))
    for t in range(traits):
        keep = ~np.isnan(y_all[:, t])
        y, x, kin = y_all[keep, t], x_all[keep], kin_dense[np.ix_(keep, keep)]
        m, p = x.shape

        def state(tau):
            si = np.linalg.inv(tau[0] * np.eye(m) + tau[1] * kin)
            six = si @ x
            cov = np.linalg.inv(x.T @ six)
            p_mat = si - six @ cov @ six.T
            return cov @ six.T @ y, p_mat, p_mat @ y

        fixed = np.zeros(2, bool)
        while True:
            variance = y.var(ddof=1)
            tau = np.where(fixed, 0.0, [variance / 2, variance / 2 / kin.diagonal().mean()])
            alpha = np.linalg.solve(x.T @ x, x.T @ y)
            _, p_mat, py = state(tau)
            score = np.array([py @ py - np.trace(p_mat), py @ kin @ py - np.trace(p_mat @ kin)])
            tau = np.where(fixed, tau, np.maximum(0, tau + tau ** 2 * score / m))
            for _ in range(max_iter):
                tau0, alpha0 = tau.copy(), alpha.copy()
                alpha, p_mat, py = state(tau0)
                kpy = kin @ py
                ai = np.array([[py @ p_mat @ py, py @ p_mat @ kpy], [py @ p_mat @ kpy, kpy @ p_mat @ kpy]])
                score = np.array([py @ py - np.trace(p_mat), py @ kpy - np.trace(p_mat @ kin)])
                free = ~fixed
                step = np.zeros(2)
                step[free] = np.linalg.solve(ai[np.ix_(free, free)], score[free])

                def bounded(delta):
                    new = tau0 + delta
                    new[(new < tol) & (tau0 < tol)] = 0
                    return new
                tau = bounded(step)
                while (tau < 0).any():
                    step = step / 2
                    tau = bounded(step)
                tau[tau < tol] = 0
                py0, p0, tau0_e = py, p_mat, tau0[0]
                change = max(np.max(np.abs(alpha - alpha0) / (np.abs(alpha) + np.abs(alpha0) + tol)),
                             np.max(np.abs(tau - tau0) / (np.abs(tau) + np.abs(tau0) + tol)))
                if 2 * change < tol:
                    break
            newly = (tau < 1.01 * tol) & ~fixed
            if not newly.any():
                break
            fixed |= newly
        if exact:
            _, p0, py0 = state(tau)
            tau0_e = tau[0]
        # tau_e fixed at zero: the ratio's limit, 1 (null_model's convention).
        r = py0 * (1.0 if tau0_e == 0 and tau[0] == 0 else tau0_e / tau[0])
        c1 = (np.trace(kin) if exact else trace_all) / np.trace(p0 @ kin)
        out['pseudo'][keep, t] = c1 * r
        out['c1'][t], out['c2'][t] = c1, c1 * (r @ r) / ((m if exact else n) - 1)
        out['tau'][t] = tau
    return out


def _panel(seed=7, n=240, traits=6, missing=0.15):
    rng = np.random.default_rng(seed)
    ids = [f's{i}' for i in range(n)]
    # Families of 1-6 members: 2 x kinship 0.5 among siblings, 1 on the diagonal.
    id1, id2, value = [], [], []
    start = 0
    while start < n:
        size = min(n - start, int(rng.integers(1, 7)))
        for i in range(start, start + size):
            id1.append(ids[i]); id2.append(ids[i]); value.append(1.0)
            for j in range(i + 1, start + size):
                id1.append(ids[i]); id2.append(ids[j]); value.append(0.5)
        start += size
    kinship = Kinship.from_triplets(ids, id1, id2, value, diagonal=0.0)
    dense = np.diag(kinship.diagonal)
    dense[kinship.rows, kinship.cols] = kinship.values
    dense[kinship.cols, kinship.rows] = kinship.values
    covariates = np.column_stack([rng.normal(size=n), rng.integers(0, 2, n)]).astype(np.float64)
    chol = np.linalg.cholesky(dense)
    heritability = np.linspace(0.0, 0.8, traits)
    y = np.empty((n, traits))
    for t, h in enumerate(heritability):
        y[:, t] = 1 + covariates @ [0.3, -0.5] + np.sqrt(h) * chol @ rng.normal(size=n) + \
            np.sqrt(1 - h) * rng.normal(size=n)
    # The first trait alternates in sign within families, against the positive
    # kinship: REML puts tau_g on the boundary, and the fit is redone with it fixed.
    rank_in_family = np.zeros(n)
    for _, index, _ in kinship.families():
        rank_in_family[index.numpy()] = np.arange(index.shape[1])
    y[:, 0] = 1 + covariates @ [0.3, -0.5] + np.where(rank_in_family % 2 == 0, 1.0, -1.0) + 0.3 * rng.normal(size=n)
    y[rng.random(y.shape) < missing] = np.nan
    return ids, kinship, dense, covariates, y


@pytest.mark.parametrize('device', DEVICES)
def test_batched_family_solver_matches_the_dense_reference(device):
    ids, kinship, dense, covariates, y = _panel()
    fit = fit_null_model(y, covariates, kinship, device=device, trait_batch=4)
    want = _reference(y, covariates, dense)
    np.testing.assert_allclose(fit.tau, want['tau'], rtol=1e-8, atol=1e-10)
    np.testing.assert_allclose(fit.c1, want['c1'], rtol=1e-8)
    np.testing.assert_allclose(fit.c2, want['c2'], rtol=1e-8)
    np.testing.assert_allclose(fit.pseudo_phenotype, want['pseudo'], rtol=1e-7, atol=1e-10)
    assert fit.converged.all()
    # The trait without genetic variance reached the boundary and was refitted with tau_g = 0.
    assert fit.tau[0, 1] == 0 and (fit.tau[1:, 1] > 0).all()
    # Missing samples carry zero, and e is orthogonal to the covariates (P X = 0).
    assert np.all(fit.pseudo_phenotype[np.isnan(y)] == 0)
    x, _ = design_matrix(covariates, len(ids))
    np.testing.assert_allclose(x.T @ fit.pseudo_phenotype, 0, atol=1e-8)


@pytest.mark.parametrize('device', DEVICES)
def test_a_residual_variance_on_the_boundary_keeps_its_residuals(device):
    # seed 11: the most heritable trait ends with tau_e fixed at zero.
    _, kinship, dense, covariates, y = _panel(seed=11)
    fit = fit_null_model(y, covariates, kinship, device=device)
    want = _reference(y, covariates, dense)
    assert fit.tau[-1, 0] == 0 and np.isfinite(fit.pseudo_phenotype).all()
    np.testing.assert_allclose(fit.pseudo_phenotype, want['pseudo'], rtol=1e-7, atol=1e-10)
    np.testing.assert_allclose(fit.c2, want['c2'], rtol=1e-8)


@pytest.mark.parametrize('device', DEVICES)
def test_without_kinship_the_null_model_is_ols_in_closed_form(device):
    _, _, _, covariates, y = _panel(seed=3)
    n = y.shape[0]
    fit = fit_null_model(y, covariates, None, device=device)
    x, _ = design_matrix(covariates, n)
    for t in range(y.shape[1]):
        keep = ~np.isnan(y[:, t])
        beta = np.linalg.lstsq(x[keep], y[keep, t], rcond=None)[0]
        residual = y[keep, t] - x[keep] @ beta
        np.testing.assert_allclose(fit.pseudo_phenotype[keep, t], n * residual / (keep.sum() - x.shape[1]),
                                   rtol=1e-9, atol=1e-12)
    np.testing.assert_allclose(fit.c2, n / (n - 1))


@pytest.mark.parametrize('device', DEVICES)
def test_exact_factors_are_each_phenotypes_own(device):
    ids, kinship, dense, covariates, y = _panel()
    fit = fit_null_model(y, covariates, kinship, device=device, exact=True)
    want = _reference(y, covariates, dense, exact=True)
    np.testing.assert_allclose(fit.c1, want['c1'], rtol=1e-8)
    np.testing.assert_allclose(fit.c2, want['c2'], rtol=1e-8)
    np.testing.assert_allclose(fit.pseudo_phenotype, want['pseudo'], rtol=1e-7, atol=1e-10)   # NaN where missing
    assert np.array_equal(np.isnan(fit.pseudo_phenotype), np.isnan(y))
    # The SD the scan rescales beta by: over each phenotype's own samples.
    np.testing.assert_allclose(fit.pseudo_sd, np.nanstd(want['pseudo'], axis=0), rtol=1e-8)
    assert fit.record()['factor_samples'] == 'own'
    # Without kinship: e = n (y - X b) / (n - p) and c2 = n / (n - 1), n the phenotype's own count.
    ols = fit_null_model(y, covariates, None, device=device, exact=True)
    x, _ = design_matrix(covariates, len(ids))
    for t in range(y.shape[1]):
        keep = ~np.isnan(y[:, t])
        residual = y[keep, t] - x[keep] @ np.linalg.lstsq(x[keep], y[keep, t], rcond=None)[0]
        count = keep.sum()
        np.testing.assert_allclose(ols.pseudo_phenotype[keep, t], count * residual / (count - x.shape[1]),
                                   rtol=1e-9, atol=1e-12)
        assert ols.c2[t] == pytest.approx(count / (count - 1), rel=1e-12)


def test_a_kinship_subset_keeps_the_kept_samples_pairs():
    ids, kinship, dense, _, _ = _panel()
    kept = np.flatnonzero(np.random.default_rng(1).random(len(ids)) < 0.7)
    sub = kinship.subset(kept)
    got = np.diag(sub.diagonal)
    got[sub.rows, sub.cols] = sub.values
    got[sub.cols, sub.rows] = sub.values
    np.testing.assert_array_equal(got, dense[np.ix_(kept, kept)])
    assert sub.n == kept.size and (sub.rows < sub.cols).all()


def test_a_strided_panel_stays_on_the_device_and_matches():
    if not torch.cuda.is_available():
        pytest.skip('CUDA required')
    ids, kinship, dense, covariates, y = _panel()
    wide = np.concatenate([y, y[:, :3]], axis=1)       # a column slice of it is strided
    want = fit_null_model(np.ascontiguousarray(wide[:, :y.shape[1]]), covariates, kinship, device='cuda')
    got = fit_null_model(wide[:, :y.shape[1]], covariates, kinship, device='cuda', keep_on_device=True)
    assert isinstance(got.pseudo_phenotype, torch.Tensor) and got.pseudo_phenotype.is_cuda
    # Equal to FP64 rounding: the patches' index_add_ sums in no fixed order on a GPU.
    np.testing.assert_allclose(got.pseudo_phenotype.cpu().numpy(), want.pseudo_phenotype, rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(got.c2, want.c2, rtol=1e-12)


def test_kinship_triplets_follow_the_torchgwas2_convention():
    ids = ['a', 'b', 'c', 'd']
    kin = Kinship.from_triplets(ids, ['a', 'a', 'b', 'a', 'c', 'x', 'c'], ['a', 'b', 'a', 'b', 'c', 'a', 'd'],
                                [0.05, 0.25, 0.9, 0.7, 0.1, 0.3, 0.125], diagonal=0.5)
    # A listed diagonal adds to `diagonal`; an unlisted sample keeps it.
    np.testing.assert_allclose(kin.diagonal, [0.55, 0.5, 0.6, 0.5])
    # A pair keeps its first listing in either order; unknown IDs are dropped.
    assert list(zip(kin.rows, kin.cols, kin.values)) == [(0, 1, 0.25), (2, 3, 0.125)]
    sizes = sorted((size, index.shape[0]) for size, index, _ in kin.families())
    assert sizes == [(2, 2)]


def _unidentify(covariates, y, seed=7):
    """Three more covariates that some phenotypes' observed samples cannot identify, as a voxel panel's masks
    make them: a copy of the binary covariate that differs from it only on rows phenotype 1 misses (equal to
    it on phenotype 1's samples), an indicator of rows phenotype 2 misses (zero on its samples) and a column
    of ones but for rows phenotype 3 misses (the intercept on its samples). Every covariate is identified
    over all samples. Returns the covariates, y with those rows missing, and per phenotype the covariate
    columns its fit keeps (the later of a dependent pair goes, as in design_matrix)."""
    n = y.shape[0]
    order = np.random.default_rng(seed + 1).permutation(n)
    a, b, c = order[:9], order[9:16], order[16:22]
    copy = covariates[:, 1].copy()
    copy[a] = 1 - copy[a]
    rare = np.zeros(n)
    rare[b] = 1.0
    almost = np.ones(n)
    almost[c] = 0.0
    full = np.column_stack([covariates, copy, rare, almost])
    y = y.copy()
    y[a, 1] = np.nan
    y[b, 2] = np.nan
    y[c, 3] = np.nan
    keep = {t: list(range(full.shape[1])) for t in range(y.shape[1])}
    keep[1], keep[2], keep[3] = [0, 1, 3, 4], [0, 1, 2, 4], [0, 1, 2, 3]
    assert design_matrix(full, n)[0].shape[1] == full.shape[1] + 1
    return full, y, keep


def test_the_identified_columns_drop_a_copy_a_constant_and_an_intercept_multiple():
    rng = np.random.default_rng(3)
    x = np.column_stack([np.ones(50), rng.normal(size=50), rng.integers(0, 2, 50)]).astype(np.float64)
    cases = {'full': x, 'copy': np.column_stack([x, x[:, 2]]), 'zero': np.column_stack([x, np.zeros(50)]),
             'intercept': np.column_stack([x, 3 * np.ones(50)]),
             'copy first': np.column_stack([x[:, :1], x[:, 2], x[:, 1:]])}
    want = {'full': [1, 1, 1], 'copy': [1, 1, 1, 0], 'zero': [1, 1, 1, 0], 'intercept': [1, 1, 1, 0],
            'copy first': [1, 1, 1, 0]}
    p = 4
    stacked = torch.zeros(len(cases), p, p, dtype=torch.float64)
    for i, v in enumerate(cases.values()):
        g = v.T @ v
        stacked[i, :g.shape[0], :g.shape[0]] = torch.as_tensor(g)
        stacked[i, g.shape[0]:, g.shape[0]:] = torch.eye(p - g.shape[0], dtype=torch.float64)  # pad: identified
    keep = _identified_columns(stacked).numpy()
    for i, name in enumerate(cases):
        assert keep[i, :len(want[name])].tolist() == [bool(k) for k in want[name]], name
    # The kept inverse is the reduced matrix's inverse, zero in the dropped row and column.
    g = torch.as_tensor(cases['copy'].T @ cases['copy'])[None]
    inv = _kept_inverse(g, _identified_columns(g))[0].numpy()
    np.testing.assert_allclose(inv[:3, :3], np.linalg.inv(x.T @ x), rtol=1e-12)
    assert np.all(inv[3] == 0) and np.all(inv[:, 3] == 0)


@pytest.mark.parametrize('exact', [False, True])
@pytest.mark.parametrize('device', DEVICES)
def test_a_covariate_the_observed_samples_cannot_identify_is_left_out(device, exact):
    ids, kinship, dense, covariates, y = _panel()
    full, y, keep = _unidentify(covariates, y)
    p = full.shape[1] + 1
    fit = fit_null_model(y, full, kinship, device=device, exact=exact)     # no singular solve raises
    assert fit.covariate_rank.tolist() == [p - (len(keep[t]) < full.shape[1]) for t in range(y.shape[1])]
    assert fit.record()['rank_deficient'] == 3
    for t in range(y.shape[1]):
        # The dense reference without the column the phenotype cannot identify.
        want = _reference(y[:, [t]], full[:, keep[t]], dense, exact=exact)
        np.testing.assert_allclose(fit.tau[t], want['tau'][0], rtol=1e-8, atol=1e-10)
        np.testing.assert_allclose(fit.c1[t], want['c1'][0], rtol=1e-8)
        np.testing.assert_allclose(fit.c2[t], want['c2'][0], rtol=1e-8)
        np.testing.assert_allclose(fit.pseudo_phenotype[:, t], want['pseudo'][:, 0], rtol=1e-7, atol=1e-10)
        # Its fixed effects: the reduced fit's, and zero for the left-out column.
        reduced = fit_null_model(y[:, [t]], full[:, keep[t]], kinship, device=device, exact=exact)
        alpha = np.zeros(p)
        alpha[[0] + [c + 1 for c in keep[t]]] = reduced.alpha[0]
        np.testing.assert_allclose(fit.alpha[t], alpha, rtol=1e-8, atol=1e-10)


@pytest.mark.parametrize('device', DEVICES)
def test_without_kinship_an_unidentified_covariate_leaves_the_true_rank(device):
    ids, _, _, covariates, y = _panel(seed=3)
    full, y, keep = _unidentify(covariates, y, seed=3)
    n = len(ids)
    for exact in (False, True):
        fit = fit_null_model(y, full, None, device=device, exact=exact)
        for t in range(y.shape[1]):
            obs = ~np.isnan(y[:, t])
            x = np.column_stack([np.ones(n), full[:, keep[t]]])[obs]
            residual = y[obs, t] - x @ np.linalg.lstsq(x, y[obs, t], rcond=None)[0]
            size = obs.sum() if exact else n
            # e = N (y - X b) / (n - rank): the df of the covariates S identifies
            np.testing.assert_allclose(fit.pseudo_phenotype[obs, t], size * residual / (obs.sum() - x.shape[1]),
                                       rtol=1e-9, atol=1e-12)
        assert fit.record()['rank_deficient'] == 3


@pytest.mark.parametrize('device', DEVICES)
def test_full_rank_phenotypes_are_unchanged_beside_rank_deficient_ones(device):
    ids, kinship, dense, covariates, y = _panel()
    full, y, keep = _unidentify(covariates, y)
    ok = [t for t in range(y.shape[1]) if len(keep[t]) == full.shape[1]]
    together = fit_null_model(y, full, kinship, device=device, trait_batch=y.shape[1])
    alone = fit_null_model(y[:, ok], full, kinship, device=device, trait_batch=len(ok))
    assert alone.record()['rank_deficient'] == 0 and (alone.covariate_rank == full.shape[1] + 1).all()
    for key in ('tau', 'c1', 'c2', 'alpha', 'pseudo_phenotype'):
        np.testing.assert_allclose(np.take(getattr(together, key), ok, axis=1 if key == 'pseudo_phenotype' else 0),
                                   getattr(alone, key), rtol=1e-12, atol=1e-14)
    # The standard panel is full rank throughout, so its fits take the unchanged solves.
    _, kin0, _, cov0, y0 = _panel()
    plain = fit_null_model(y0, cov0, kin0, device=device)
    assert plain.record()['rank_deficient'] == 0 and (plain.covariate_rank == cov0.shape[1] + 1).all()


def test_binary_phenotypes_are_refused():
    _, kinship, _, covariates, y = _panel()
    y[:, 0] = np.where(np.isnan(y[:, 0]), np.nan, (y[:, 0] > 1).astype(float))
    with pytest.raises(ValueError, match='binary'):
        fit_null_model(y, covariates, kinship, device='cpu')
