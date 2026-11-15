"""components: the native GPU union-find and hook-to-root against a plain union-find, and
Kinship.families the same whichever runs."""
import numpy as np
import pytest
import torch

from torchgwas import components
from torchgwas.null_model import Kinship

DEVICES = ['cpu'] + (['cuda'] if torch.cuda.is_available() else [])
CUDA_UNION_FIND = torch.cuda.is_available() and components.union_find_available('cuda')


def _reference(rows, cols, n):
    """Union-find in Python; each node's label is its component's smallest node."""
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for u, v in zip(rows.tolist(), cols.tolist()):
        a, b = find(u), find(v)
        if a != b:
            parent[max(a, b)] = min(a, b)
    return np.array([find(x) for x in range(n)])


def _graphs():
    rng = np.random.default_rng(3)
    n = 200_000
    order = rng.permutation(n)                     # a chain visiting the nodes in random order
    yield 'long chain', order[:-1], order[1:], n
    yield 'star', np.full(49_999, 25_000), np.delete(np.arange(50_000), 25_000), 50_000
    rows = rng.integers(0, 5_000, 4_000)
    yield 'random', rows, rng.integers(0, 5_000, 4_000), 5_000
    edges = [(a + i, a + j) for a in range(0, 3_000, 6) for i in range(6) for j in range(i + 1, 6)
             if rng.random() < 0.5]
    yield 'families, both directions and repeats', np.array([e[0] for e in edges] + [e[1] for e in edges[:50]]), \
        np.array([e[1] for e in edges] + [e[0] for e in edges[:50]]), 3_000
    yield 'no edges', np.zeros(0, np.int64), np.zeros(0, np.int64), 10


def _implementations():
    out = [('hook-to-root, cpu', 'cpu', lambda r, c, n: components.hook_to_root(r, c, n)[0])]
    if torch.cuda.is_available():
        out.append(('hook-to-root, cuda', 'cuda', lambda r, c, n: components.hook_to_root(r, c, n)[0]))
    if CUDA_UNION_FIND:
        out.append(('union-find, cuda', 'cuda', components.union_find))
    return out


@pytest.mark.parametrize('implementation', _implementations(), ids=lambda i: i[0])
@pytest.mark.parametrize('graph', list(_graphs()), ids=lambda g: g[0])
def test_labels_are_each_components_smallest_node(implementation, graph):
    _, device, label = implementation
    _, rows, cols, n = graph
    labels = label(torch.as_tensor(rows, device=device), torch.as_tensor(cols, device=device), n)
    np.testing.assert_array_equal(labels.cpu().numpy(), _reference(np.asarray(rows), np.asarray(cols), n))


@pytest.mark.skipif(not torch.cuda.is_available(), reason='CUDA required')
def test_the_union_find_runs_on_this_gpu():
    major, minor = torch.cuda.get_device_capability()
    assert CUDA_UNION_FIND, f'the prebuilt union-find does not launch on sm_{major}{minor}'


def test_hook_to_root_takes_few_rounds_on_a_long_chain():
    _, rows, cols, n = next(_graphs())
    labels, rounds = components.hook_to_root(torch.as_tensor(rows), torch.as_tensor(cols), n)
    assert int(labels.max()) == 0 and rounds <= 2 * np.log2(n)


def _kinship(rows, cols, n):
    rows, cols = np.minimum(rows, cols), np.maximum(rows, cols)
    keep = rows != cols
    return Kinship(n, np.ones(n), rows[keep], cols[keep], np.full(keep.sum(), 0.25))


@pytest.mark.parametrize('device', DEVICES)
def test_families_are_the_same_whichever_labelling_runs(device, monkeypatch):
    rng = np.random.default_rng(5)
    chain = rng.permutation(3_000)
    rows = np.concatenate([chain[:-1], np.full(999, 3_500), rng.integers(4_500, 9_000, 3_000)])
    cols = np.concatenate([chain[1:], np.delete(np.arange(3_000, 4_000), 500), rng.integers(4_500, 9_000, 3_000)])
    kin = _kinship(rows, cols, 9_000)
    default = kin.families(device)
    monkeypatch.setattr(components, 'union_find_available', lambda device: False)
    fallback = kin.families(device)
    assert len(default) == len(fallback)
    for (size, index, blocks), (size2, index2, blocks2) in zip(default, fallback):
        assert size == size2 and torch.equal(index, index2) and torch.equal(blocks, blocks2)
