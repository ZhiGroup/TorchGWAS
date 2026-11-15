"""null_model='mixed': the two-step mixed-model GWAS against its formulas, computed independently.

Step 1 is the dense reference null model (test_null_model). Step 2 follows the
method's own statement: g~ the OLS-residualised genotype over all N samples,
r its correlation with e = c1 P y, z = sqrt(c2) r sqrt(N - 2) / sqrt(1 - r^2),
BETA = g~'e / g~'g~ and -log10 P the normal tail. A variant without variation
reports BETA = z = 0 and p = 1, as TorchGWAS2's does.

That is TorchGWAS2's convention for missing phenotype values (e = 0 where
missing, scanned over all N), missing_phenotype='impute' here. The other two
policies: 'drop_subject' (the default) equals the run on inputs without the
samples missing any phenotype, and 'exact' tests each phenotype on its own
samples S: c1, c2 over S and z = sqrt(c2) r sqrt(n - 2) / sqrt(1 - r^2) with
r, n over S, which without kinship is complete-case OLS's t times
sqrt(c2 (n - 2) / df), c2 = n / (n - 1).
"""
import json

import numpy as np
import pytest
import torch

from torchgwas.api import run_linear_gwas
from torchgwas.null_model import design_matrix
from torchgwas.sumstats import open_binary_sumstats
from torchgwas.tails import upper_tail_log10_from_z
from test_min_p import _read
from test_null_model import _panel, _reference, _unidentify
from test_pgen_native_reader import write_pgen

CUDA = torch.cuda.device_count()
DEVICES = ['cpu'] + (['cuda:0'] if CUDA else [])


MONOMORPHIC = 9


def _write_bed(prefix, ids, calls):
    """PLINK 1 BED of ALT (A2, .bim column 6) dosages: the allele the BED reader counts."""
    m, n = calls.shape
    codes = np.zeros((m, -(-n // 4) * 4), dtype=np.uint8)
    codes[:, :n] = np.array([0b00, 0b10, 0b11], dtype=np.uint8)[calls]
    q = codes.reshape(m, -1, 4)
    packed = q[..., 0] | (q[..., 1] << 2) | (q[..., 2] << 4) | (q[..., 3] << 6)
    prefix.with_suffix('.bed').write_bytes(b'\x6c\x1b\x01' + packed.astype(np.uint8).tobytes())
    prefix.with_suffix('.fam').write_text(''.join(f'{i} {i} 0 0 0 -9\n' for i in ids))
    prefix.with_suffix('.bim').write_text(''.join(f'1 v{i} 0 {i + 1} A C\n' for i in range(m)))
    return prefix.with_suffix('.bed')


def _dataset(tmp_path, *, m=50, fmt='pgen', monomorphic=True):
    ids, kinship, dense, covariates, y = _panel(seed=11)
    n = len(ids)
    rng = np.random.default_rng(5)
    calls = rng.integers(0, 3, size=(m, n), dtype=np.uint8)
    if monomorphic:
        calls[MONOMORPHIC] = 2  # everyone carries two ALT copies (the CPU path refuses such a variant)
    # A few real signals, so the significant pairs are not all noise.
    y[:, 2] += 0.6 * np.where(np.isnan(y[:, 2]), 0, calls[3])
    y[:, 4] += 0.5 * np.where(np.isnan(y[:, 4]), 0, calls[7])
    if fmt == 'bed':
        path = _write_bed(tmp_path / 'input', ids, calls)
    else:
        path = tmp_path / 'input.pgen'
        write_pgen(path, calls)
        path.with_suffix('.psam').write_text('#IID\n' + ''.join(f'{i}\n' for i in ids))
        path.with_suffix('.pvar').write_text('#CHROM\tPOS\tID\tREF\tALT\n' + ''.join(
            f'1\t{i + 1}\tv{i}\tA\tC\n' for i in range(m)))
    kin_file = tmp_path / 'kinship.txt'
    kin_file.write_text('ID1 ID2 kinship\n' + ''.join(f'{ids[i]} {ids[i]} {d}\n' for i, d in enumerate(kinship.diagonal))
                        + ''.join(f'{ids[i]} {ids[j]} {v}\n' for i, j, v in zip(kinship.rows, kinship.cols, kinship.values)))
    return path, kin_file, dense, covariates, y, calls


def _expected(dense, covariates, y, calls, kinship=True):
    n = y.shape[0]
    if kinship:
        null = _reference(y, covariates, dense)
        e, c2 = null['pseudo'], null['c2']
    else:
        x, _ = design_matrix(covariates, n)
        e = np.zeros_like(y)
        for t in range(y.shape[1]):
            keep = ~np.isnan(y[:, t])
            residual = y[keep, t] - x[keep] @ np.linalg.lstsq(x[keep], y[keep, t], rcond=None)[0]
            e[keep, t] = n * residual / (keep.sum() - x.shape[1])
        c2 = np.full(y.shape[1], n / (n - 1))
    x, _ = design_matrix(covariates, n)
    g = calls.astype(np.float64).T
    g_res = g - x @ np.linalg.lstsq(x, g, rcond=None)[0]                 # N x M, OLS over all samples
    r = (g_res.T @ e) / np.sqrt((g_res ** 2).sum(0)[:, None] * (e ** 2).sum(0)[None, :])
    z = np.sqrt(c2)[None, :] * r * np.sqrt(n - 2) / np.sqrt(1 - r ** 2)
    beta = (g_res.T @ e) / (g_res ** 2).sum(0)[:, None]
    flat = (g_res ** 2).sum(0) < 1e-12 * n     # no variation left: beta = z = 0, p = 1
    beta[flat], z[flat] = 0.0, 0.0
    return beta, z, upper_tail_log10_from_z(z)


def _options(device, fmt='pgen', **extra):
    source = (dict(genotype_format='pgen', pgen_mode='hardcall') if fmt == 'pgen'
              else dict(genotype_format='plink'))
    extra.setdefault('missing_phenotype', 'impute')    # TorchGWAS2's convention, which _expected follows
    return dict(**source, compute_dtype='float32', chunk_size=16, device=device, null_model='mixed', **extra)


@pytest.mark.parametrize('fmt', ['pgen', 'bed'])
@pytest.mark.parametrize('device', DEVICES)
@pytest.mark.parametrize('kinship', [True, False])
def test_full_output_is_the_mixed_model_statistic(tmp_path, monkeypatch, device, kinship, fmt):
    monkeypatch.setenv('TORCHGWAS_PGEN_BACKEND', 'native')
    path, kin_file, dense, covariates, y, calls = _dataset(tmp_path, fmt=fmt, monomorphic=device != 'cpu')
    extra = dict(kinship=kin_file, kinship_diagonal=0.0) if kinship else {}
    result = run_linear_gwas(path, y, covariates, output_dir=tmp_path / 'out', **_options(device, fmt, **extra))
    beta, z, logp = _expected(dense, covariates, y, calls, kinship)
    got_beta, got_z, got_logp, manifest = open_binary_sumstats(tmp_path / 'out' / 'sumstats')
    np.testing.assert_allclose(np.asarray(got_z), z, rtol=2e-4, atol=2e-4)
    np.testing.assert_allclose(np.asarray(got_beta), beta, rtol=2e-4, atol=2e-5)
    np.testing.assert_allclose(np.asarray(got_logp), logp, rtol=5e-4, atol=5e-4)
    # The monomorphic variant: exactly beta = z = 0 and p = 1, not NaN.
    for values in (got_beta, got_z, got_logp) if device != 'cpu' else ():
        assert np.all(np.asarray(values)[MONOMORPHIC] == 0)
    run = json.loads((tmp_path / 'out' / 'run.json').read_text())
    assert run['null_model']['model'] == ('mixed' if kinship else 'ols')
    # One GPU: the fit's result goes into the scan without leaving the device,
    # and the writer takes the scan's results from its pinned ring (result_leases).
    assert run['null_model']['pseudo_phenotype_on'] == ('host' if device == 'cpu' else 'device')
    assert (run['sumstats_write'].get('lease_holds', 0) > 0) == (device != 'cpu')
    assert manifest.get('statistic') == 'mixed_model_z' and manifest.get('missing_phenotype') == 'impute'
    assert result.run_metadata['null_model']['traits'] == y.shape[1]
    # Per-phenotype values sit in a table beside run.json, not in it.
    table = (tmp_path / 'out' / 'null_model.tsv').read_text().splitlines()
    assert table[0].split('\t')[:6] == ['trait', 'n_observed', 'tau_e', 'tau_g', 'c1', 'c2']
    assert len(table) == 1 + y.shape[1]
    c2 = np.array([float(line.split('\t')[5]) for line in table[1:]])
    assert run['null_model']['c2']['max'] == pytest.approx(c2.max())


@pytest.mark.parametrize('layout', ['one', 'tiles', 'shards', 'bed'])
def test_significant_pairs_select_on_z(tmp_path, monkeypatch, layout):
    if not CUDA:
        pytest.skip('CUDA required')
    if layout == 'shards' and CUDA < 2:
        pytest.skip('two CUDA devices required')
    monkeypatch.setenv('TORCHGWAS_PGEN_BACKEND', 'native')
    fmt = 'bed' if layout == 'bed' else 'pgen'
    path, kin_file, dense, covariates, y, calls = _dataset(tmp_path, fmt=fmt)
    placement = dict(one=dict(device='cuda:0'), tiles=dict(device='cuda:0', trait_block=2),
                     shards=dict(device=None, variant_devices=['cuda:0', 'cuda:1']),
                     bed=dict(device='cuda:0'))[layout]
    options = _options(placement.pop('device'), fmt, kinship=kin_file, kinship_diagonal=0.0,
                       reduce='significant', significance_threshold=0.05, **placement)
    if options['device'] is None:
        options.pop('device')
    run_linear_gwas(path, y, covariates, output_dir=tmp_path / 'sig', **options)
    beta, z, logp = _expected(dense, covariates, y, calls)
    got = _read(tmp_path / 'sig' / 'sumstats')[1]
    # The same pairs as the normal threshold on the expected z (none borderline here).
    want_v, want_t = np.nonzero(logp >= -np.log10(0.05))
    order = np.lexsort((got['trait_index'], got['variant_index']))
    assert np.array_equal(got['variant_index'][order], want_v) and np.array_equal(got['trait_index'][order], want_t)
    np.testing.assert_allclose(got['t_stat'][order], z[want_v, want_t], rtol=2e-4, atol=2e-4)
    np.testing.assert_allclose(got['beta'][order], beta[want_v, want_t], rtol=2e-4, atol=2e-5)
    np.testing.assert_allclose(got['neg_log10_p'][order], logp[want_v, want_t], rtol=5e-4, atol=5e-4)


# Every route of each mode: one device, phenotype tiles, variant shards (two GPUs), BED input.
ROUTES = dict(one=dict(device='cuda:0'), tiles=dict(device='cuda:0', trait_block=2),
              shards=dict(device=None, variant_devices=['cuda:0', 'cuda:1']), bed=dict(device='cuda:0'))


def _route(tmp_path, monkeypatch, layout, **extra):
    if not CUDA:
        pytest.skip('CUDA required')
    if layout == 'shards' and CUDA < 2:
        pytest.skip('two CUDA devices required')
    monkeypatch.setenv('TORCHGWAS_PGEN_BACKEND', 'native')
    fmt = 'bed' if layout == 'bed' else 'pgen'
    path, kin_file, dense, covariates, y, calls = _dataset(tmp_path, fmt=fmt)
    placement = dict(ROUTES[layout])
    options = _options(placement.pop('device'), fmt, kinship=kin_file, kinship_diagonal=0.0, **placement, **extra)
    if options['device'] is None:
        options.pop('device')
    return path, dense, covariates, y, calls, options


@pytest.mark.parametrize('layout', ['tiles', 'shards'])
def test_full_output_routes(tmp_path, monkeypatch, layout):
    path, dense, covariates, y, calls, options = _route(tmp_path, monkeypatch, layout)
    run_linear_gwas(path, y, covariates, output_dir=tmp_path / 'out', **options)
    beta, z, logp = _expected(dense, covariates, y, calls)
    got_beta, got_z, got_logp, manifest = open_binary_sumstats(tmp_path / 'out' / 'sumstats')
    np.testing.assert_allclose(np.asarray(got_z), z, rtol=2e-4, atol=2e-4)
    np.testing.assert_allclose(np.asarray(got_beta), beta, rtol=2e-4, atol=2e-5)
    np.testing.assert_allclose(np.asarray(got_logp), logp, rtol=5e-4, atol=5e-4)
    assert manifest.get('statistic') == 'mixed_model_z'
    run = json.loads((tmp_path / 'out' / 'run.json').read_text())
    assert run['null_model']['pseudo_phenotype_on'] == 'host'   # tiles and shards take NumPy


@pytest.mark.parametrize('layout', ['one', 'bed'])
def test_full_output_filtered_by_p(tmp_path, monkeypatch, layout):
    path, dense, covariates, y, calls, options = _route(tmp_path, monkeypatch, layout, p_value_threshold=0.05)
    run_linear_gwas(path, y, covariates, output_dir=tmp_path / 'p', **options)
    beta, z, logp = _expected(dense, covariates, y, calls)
    got = _read(tmp_path / 'p' / 'sumstats')[1]
    want_v, want_t = np.nonzero(logp >= -np.log10(0.05))
    order = np.lexsort((got['trait_index'], got['variant_index']))
    assert np.array_equal(got['variant_index'][order], want_v) and np.array_equal(got['trait_index'][order], want_t)
    np.testing.assert_allclose(got['t_stat'][order], z[want_v, want_t], rtol=2e-4, atol=2e-4)
    np.testing.assert_allclose(got['neg_log10_p'][order], logp[want_v, want_t], rtol=5e-4, atol=5e-4)


@pytest.mark.parametrize('layout', ['one', 'tiles', 'shards', 'bed'])
def test_min_p_is_the_largest_mixed_model_z(tmp_path, monkeypatch, layout):
    path, dense, covariates, y, calls, options = _route(tmp_path, monkeypatch, layout, reduce='min-p')
    run_linear_gwas(path, y, covariates, output_dir=tmp_path / 'minp', **options)
    beta, z, logp = _expected(dense, covariates, y, calls)
    got = _read(tmp_path / 'minp' / 'sumstats')[1]
    # The monomorphic variant (z = 0 everywhere) has no winner to compare.
    variants = np.setdiff1d(np.arange(z.shape[0]), [MONOMORPHIC])
    rows = np.searchsorted(got['variant_index'], variants)
    winners = np.abs(z[variants]).argmax(1)
    np.testing.assert_array_equal(got['trait_index'][rows], winners)
    np.testing.assert_allclose(got['t_stat'][rows], z[variants, winners], rtol=2e-4, atol=2e-4)
    np.testing.assert_allclose(got['beta'][rows], beta[variants, winners], rtol=2e-4, atol=2e-5)
    np.testing.assert_allclose(got['neg_log10_p'][rows], logp[variants, winners], rtol=5e-4, atol=5e-4)


@pytest.mark.parametrize('layout', ['one', 'shards', 'bed'])
def test_jagwas_takes_the_mixed_model_scores_and_the_residual_correlation(tmp_path, monkeypatch, layout):
    path, dense, covariates, y, calls, options = _route(tmp_path, monkeypatch, layout, reduce='jagwas')
    run_linear_gwas(path, y, covariates, output_dir=tmp_path / 'joint', **options)
    null = _reference(y, covariates, dense)
    e, c2 = null['pseudo'], null['c2']
    n = y.shape[0]
    x, _ = design_matrix(covariates, n)
    g = calls.astype(np.float64).T
    g_res = g - x @ np.linalg.lstsq(x, g, rcond=None)[0]
    with np.errstate(invalid='ignore', divide='ignore'):
        r = (g_res.T @ e) / np.sqrt((g_res ** 2).sum(0)[:, None] * (e ** 2).sum(0)[None, :])
    # The mixed-model score of each trait, and R the null model's residuals' correlation.
    z = np.sqrt(c2)[None, :] * np.sqrt(n - 2) * r
    corr = np.corrcoef(e, rowvar=False)
    assert np.linalg.eigvalsh(corr).min() > 1e-3 * np.linalg.eigvalsh(corr).max()   # every direction kept
    want = np.einsum('vk,kl,vl->v', z, np.linalg.inv(corr), z)
    want[MONOMORPHIC] = 0.0     # no variation: zero scores
    manifest, got = _read(tmp_path / 'joint' / 'sumstats')
    np.testing.assert_array_equal(got['variant_index'], np.arange(len(want)))
    np.testing.assert_allclose(got['chi2'], want, rtol=5e-4, atol=5e-4)
    assert got['chi2'][MONOMORPHIC] == 0


@pytest.mark.parametrize('layout', ['one', 'tiles', 'shards', 'bed'])
@pytest.mark.parametrize('mixed', [True, False])
def test_minus_log10_p_is_stored_only_when_asked(tmp_path, monkeypatch, layout, mixed):
    path, dense, covariates, y, calls, options = _route(tmp_path, monkeypatch, layout)
    if not mixed:   # the plain scan, same routes
        for key in ('null_model', 'kinship', 'kinship_diagonal'):
            options.pop(key)
    run_linear_gwas(path, y, covariates, output_dir=tmp_path / 'with', **options)
    run_linear_gwas(path, y, covariates, output_dir=tmp_path / 'without', sumstats_log10_p=False, **options)
    beta, t, logp, manifest = open_binary_sumstats(tmp_path / 'with' / 'sumstats')
    beta_, t_, logp_, manifest_ = open_binary_sumstats(tmp_path / 'without' / 'sumstats')
    assert logp is not None and logp_ is None
    assert 'neg_log10_p' in manifest['arrays'] and 'neg_log10_p' not in manifest_['arrays']
    np.testing.assert_allclose(np.asarray(t_), np.asarray(t), rtol=1e-6, atol=1e-6)
    np.testing.assert_allclose(np.asarray(beta_), np.asarray(beta), rtol=1e-6, atol=1e-7)


def test_mixed_model_refuses_what_it_does_not_support(tmp_path):
    path, kin_file, _, covariates, y, _ = _dataset(tmp_path)
    with pytest.raises(ValueError, match="kinship needs null_model"):
        run_linear_gwas(path, y, covariates, output_dir=tmp_path / 'x', kinship=kin_file,
                        genotype_format='pgen', pgen_mode='hardcall')


def _expected_exact(dense, covariates, y, calls):
    """missing_phenotype='exact': the exact score test per phenotype on its own samples S.

    P over S from the phenotype's own Sigma (tau from the dense reference null
    model; sigma^2 I without kinship), U = g' P y, V = g' P g, z = U / sqrt(V),
    BETA = U / V.
    """
    n, traits = y.shape
    x, _ = design_matrix(covariates, n)
    null = None if dense is None else _reference(y, covariates, dense, exact=True)
    g = calls.astype(np.float64).T
    beta, z = np.empty((g.shape[1], traits)), np.empty((g.shape[1], traits))
    for t in range(traits):
        keep = ~np.isnan(y[:, t])
        xs, gs, ys = x[keep], g[keep], y[keep, t]
        if null is None:
            residual = ys - xs @ np.linalg.lstsq(xs, ys, rcond=None)[0]
            sigma = np.eye(keep.sum()) * (residual @ residual) / (keep.sum() - xs.shape[1])
        else:
            tau = null['tau'][t]
            sigma = tau[0] * np.eye(keep.sum()) + tau[1] * dense[np.ix_(keep, keep)]
        si = np.linalg.inv(sigma)
        six = si @ xs
        p_mat = si - six @ np.linalg.solve(xs.T @ six, six.T)
        score = gs.T @ (p_mat @ ys)
        variance = np.einsum('nv,nm,mv->v', gs, p_mat, gs)
        flat = variance < 1e-9 * np.einsum('nv,nm,mv->v', gs, si, gs).clip(1e-300)
        with np.errstate(invalid='ignore', divide='ignore'):
            z[:, t] = np.where(flat, 0.0, score / np.sqrt(variance))
            beta[:, t] = np.where(flat, 0.0, score / variance)
    return beta, z, upper_tail_log10_from_z(z)


@pytest.mark.parametrize('device', DEVICES)
@pytest.mark.parametrize('kinship', [True, False])
def test_exact_is_the_exact_score_test_on_each_phenotypes_own_samples(tmp_path, monkeypatch, device, kinship):
    monkeypatch.setenv('TORCHGWAS_PGEN_BACKEND', 'native')
    path, kin_file, dense, covariates, y, calls = _dataset(tmp_path, monomorphic=device != 'cpu')
    assert np.isnan(y).any()       # 15% missing, which splits families
    extra = dict(kinship=kin_file, kinship_diagonal=0.0) if kinship else {}
    run_linear_gwas(path, y, covariates, output_dir=tmp_path / 'out',
                    **_options(device, missing_phenotype='exact', **extra))
    beta, z, logp = _expected_exact(dense if kinship else None, covariates, y, calls)
    got_beta, got_z, got_logp, manifest = open_binary_sumstats(tmp_path / 'out' / 'sumstats')
    np.testing.assert_allclose(np.asarray(got_z), z, rtol=2e-4, atol=2e-4)
    np.testing.assert_allclose(np.asarray(got_beta), beta, rtol=2e-4, atol=2e-5)
    np.testing.assert_allclose(np.asarray(got_logp), logp, rtol=5e-4, atol=5e-4)
    assert manifest.get('missing_phenotype') == 'exact' and manifest.get('statistic') == 'mixed_model_score_z'
    run = json.loads((tmp_path / 'out' / 'run.json').read_text())
    assert run['null_model']['factor_samples'] == 'own'


@pytest.mark.parametrize('device', DEVICES)
def test_covariates_some_phenotypes_cannot_identify(tmp_path, monkeypatch, device):
    """A voxel panel's masks can leave a phenotype's samples unable to tell covariates apart (equal there, or
    constant there). The run goes through instead of stopping on a singular solve; under 'exact' each such
    phenotype's score test is the one without the covariates it cannot identify, and 'impute' runs too."""
    monkeypatch.setenv('TORCHGWAS_PGEN_BACKEND', 'native')
    path, kin_file, dense, covariates, y, calls = _dataset(tmp_path, monomorphic=device != 'cpu')
    full, y, keep = _unidentify(covariates, y, seed=11)
    extra = dict(kinship=kin_file, kinship_diagonal=0.0)
    run_linear_gwas(path, y, full, output_dir=tmp_path / 'out', **_options(device, missing_phenotype='exact', **extra))
    got_beta, got_z, _, _ = open_binary_sumstats(tmp_path / 'out' / 'sumstats')
    for t in range(y.shape[1]):
        beta, z, _ = _expected_exact(dense, full[:, keep[t]], y[:, [t]], calls)
        np.testing.assert_allclose(np.asarray(got_z)[:, t], z[:, 0], rtol=2e-4, atol=2e-4)
        np.testing.assert_allclose(np.asarray(got_beta)[:, t], beta[:, 0], rtol=2e-4, atol=2e-5)
    assert json.loads((tmp_path / 'out' / 'run.json').read_text())['null_model']['rank_deficient'] == 3
    run_linear_gwas(path, y, full, output_dir=tmp_path / 'impute', **_options(device, **extra))
    _, z_impute, _, _ = open_binary_sumstats(tmp_path / 'impute' / 'sumstats')
    assert np.isfinite(np.asarray(z_impute)).all()


@pytest.mark.parametrize('fmt', ['pgen', 'bed'])
def test_exact_without_kinship_is_the_score_test_of_complete_case_ols(tmp_path, monkeypatch, fmt):
    """z = rho sqrt(n - p), rho the partial correlation over S, so z = t sqrt((n - p) / (df + t^2)) pair by pair."""
    monkeypatch.setenv('TORCHGWAS_PGEN_BACKEND', 'native')
    path, _, _, covariates, y, calls = _dataset(tmp_path, fmt=fmt, monomorphic=False)
    device = 'cuda:0' if CUDA else 'cpu'
    run_linear_gwas(path, y, covariates, output_dir=tmp_path / 'mixed',
                    **_options(device, fmt, missing_phenotype='exact'))
    plain = dict(_options(device, fmt, missing_phenotype='exact'))
    plain.pop('null_model')
    run_linear_gwas(path, y, covariates, output_dir=tmp_path / 'plain', **plain)
    _, z, _, _ = open_binary_sumstats(tmp_path / 'mixed' / 'sumstats')
    _, t, _, _ = open_binary_sumstats(tmp_path / 'plain' / 'sumstats')
    t = np.asarray(t, dtype=np.float64)
    count = (~np.isnan(y)).sum(0)                       # every call observed: n is the phenotype's count
    p = covariates.shape[1] + 1
    df = count - p - 1
    np.testing.assert_allclose(np.asarray(z), t * np.sqrt((count - p) / (df + t * t)), rtol=2e-4, atol=2e-4)


def _reduced(tmp_path, y, calls, covariates):
    """The PGEN of _dataset's samples without any missing phenotype value, and those inputs."""
    ids = _panel(seed=11)[0]
    keep = ~np.isnan(y).any(axis=1)
    path = tmp_path / 'reduced.pgen'
    write_pgen(path, np.ascontiguousarray(calls[:, keep]))
    path.with_suffix('.psam').write_text('#IID\n' + ''.join(f'{i}\n' for i, k in zip(ids, keep) if k))
    path.with_suffix('.pvar').write_text('#CHROM\tPOS\tID\tREF\tALT\n' + ''.join(
        f'1\t{i + 1}\tv{i}\tA\tC\n' for i in range(calls.shape[0])))
    return path, y[keep], covariates[keep]


@pytest.mark.parametrize('device', DEVICES)
@pytest.mark.parametrize('reduce', [None, 'min-p'])
def test_drop_subject_equals_the_run_on_inputs_without_those_samples(tmp_path, monkeypatch, device, reduce):
    if reduce == 'min-p' and device == 'cpu':
        pytest.skip('min-p runs on the GPU scan')
    monkeypatch.setenv('TORCHGWAS_PGEN_BACKEND', 'native')
    path, kin_file, _, covariates, y, calls = _dataset(tmp_path, monomorphic=False)
    options = _options(device, kinship=kin_file, kinship_diagonal=0.0, missing_phenotype='drop_subject',
                       **({} if reduce is None else dict(reduce=reduce)))
    result = run_linear_gwas(path, y, covariates, output_dir=tmp_path / 'dropped', **options)
    reduced, y_kept, covariates_kept = _reduced(tmp_path, y, calls, covariates)
    run_linear_gwas(reduced, y_kept, covariates_kept, output_dir=tmp_path / 'reduced', **options)
    run = json.loads((tmp_path / 'dropped' / 'run.json').read_text())
    assert run['null_model']['missing_phenotype'] == 'drop_subject'
    assert result.run_metadata['null_model']['traits'] == y.shape[1]
    if reduce is None:
        for got, want in zip(open_binary_sumstats(tmp_path / 'dropped' / 'sumstats')[:3],
                             open_binary_sumstats(tmp_path / 'reduced' / 'sumstats')[:3]):
            np.testing.assert_allclose(np.asarray(got), np.asarray(want), rtol=1e-6, atol=1e-7)
    else:
        got, want = _read(tmp_path / 'dropped' / 'sumstats')[1], _read(tmp_path / 'reduced' / 'sumstats')[1]
        np.testing.assert_array_equal(got['trait_index'], want['trait_index'])
        for key in ('t_stat', 'beta', 'neg_log10_p'):
            np.testing.assert_allclose(got[key], want[key], rtol=1e-6, atol=1e-7)


def test_exact_is_refused_for_jagwas(tmp_path):
    path, kin_file, _, covariates, y, _ = _dataset(tmp_path)
    with pytest.raises(ValueError, match="JAGWAS needs one sample set"):
        run_linear_gwas(path, y, covariates, output_dir=tmp_path / 'a', genotype_format='pgen', pgen_mode='hardcall',
                        null_model='mixed', kinship=kin_file, kinship_diagonal=0.0, reduce='jagwas',
                        missing_phenotype='exact')


def test_jagwas_groups_under_drop_subject_drop_every_sample_missing_any_trait(tmp_path, monkeypatch):
    """Not group by group, as without the mixed model: the run equals one on the samples missing nothing."""
    if not CUDA:
        pytest.skip('CUDA required')
    monkeypatch.setenv('TORCHGWAS_PGEN_BACKEND', 'native')
    path, kin_file, _, covariates, y, calls = _dataset(tmp_path, monomorphic=False)
    options = _options('cuda:0', kinship=kin_file, kinship_diagonal=0.0, missing_phenotype='drop_subject',
                       reduce='jagwas', jagwas_groups={'a': [0, 1, 2], 'b': [3, 4, 5]})
    run_linear_gwas(path, y, covariates, output_dir=tmp_path / 'dropped', **options)
    reduced, y_kept, covariates_kept = _reduced(tmp_path, y, calls, covariates)
    run_linear_gwas(reduced, y_kept, covariates_kept, output_dir=tmp_path / 'reduced', **options)
    run = json.loads((tmp_path / 'dropped' / 'run.json').read_text())
    assert run['null_model']['missing_phenotype'] == 'drop_subject'
    got, want = _read(tmp_path / 'dropped' / 'sumstats')[1], _read(tmp_path / 'reduced' / 'sumstats')[1]
    assert got.keys() == want.keys()
    for key in got:
        np.testing.assert_allclose(np.asarray(got[key], dtype=np.float64), np.asarray(want[key], dtype=np.float64),
                                   rtol=1e-6, atol=1e-7, err_msg=key)


@pytest.mark.parametrize('layout', ['tiles', 'shards', 'bed'])
def test_exact_score_routes(tmp_path, monkeypatch, layout):
    path, dense, covariates, y, calls, options = _route(tmp_path, monkeypatch, layout, missing_phenotype='exact')
    run_linear_gwas(path, y, covariates, output_dir=tmp_path / 'out', **options)
    beta, z, logp = _expected_exact(dense, covariates, y, calls)
    got_beta, got_z, got_logp, manifest = open_binary_sumstats(tmp_path / 'out' / 'sumstats')
    np.testing.assert_allclose(np.asarray(got_z), z, rtol=2e-4, atol=2e-4)
    np.testing.assert_allclose(np.asarray(got_beta), beta, rtol=2e-4, atol=2e-5)
    np.testing.assert_allclose(np.asarray(got_logp), logp, rtol=5e-4, atol=5e-4)
    assert manifest.get('statistic') == 'mixed_model_score_z'
