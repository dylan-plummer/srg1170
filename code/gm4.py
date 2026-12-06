"""Godsil-McKay switching sets of size 4 in the srg(1170,350,115,100), found by hashing pair XORs on random
coordinate subsets (randomized, not exhaustive), verified exactly; switched graphs are tested and compared.
usage: python gm4.py [SEED] [ROUNDS]      or      python gm4.py --rook-control
(--rook-control: the detector against an exhaustive search on the 8x8 rook's graph, 784 switching sets)"""
import sys
from itertools import combinations
from pathlib import Path
import numpy as np, networkx as nx, igraph as ig

DATA = Path(__file__).resolve().parent.parent / 'data'


def is_gm4(A, D):
    s = A[list(D)].sum(0)
    out = np.setdiff1d(np.arange(len(A)), D)
    return bool(np.all(s[out] % 2 == 0) and len(set(A[np.ix_(D, D)].sum(1).tolist())) == 1)


def detect(A, rng, rounds, width=60):
    n = len(A)
    iu, ju = np.triu_indices(n, 1)
    found = set()
    for rd in range(rounds):
        T = rng.choice(n, min(width, n), replace=False)
        w = (A[:, T].astype(np.uint64) << np.arange(len(T), dtype=np.uint64)).sum(1).astype(np.uint64)
        h = w[iu] ^ w[ju]
        order = np.argsort(h, kind='stable')
        hs = h[order]
        for t in np.flatnonzero(hs[1:] == hs[:-1]):
            p, q = order[t], order[t + 1]
            D = tuple(sorted({int(iu[p]), int(ju[p]), int(iu[q]), int(ju[q])}))
            if len(D) == 4 and D not in found and is_gm4(A, D):
                found.add(D)
        print('round', rd, 'switching sets so far', len(found), flush=True)
    return found


if '--rook-control' in sys.argv:
    m = 8
    A = np.array([[int(a != b and (a // m == b // m or a % m == b % m)) for b in range(m * m)] for a in range(m * m)],
                 dtype=np.int8)
    found = detect(A, np.random.default_rng(0), 4)
    truth = {D for D in combinations(range(m * m), 4) if is_gm4(A, D)}
    print(f'rook {m}x{m}: detector {len(found)}, exhaustive {len(truth)}, equal: {found == truth}')
    assert found == truth
    sys.exit()

rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
ROUNDS = int(sys.argv[2]) if len(sys.argv) > 2 else 4
G = nx.read_graph6(DATA.parent / "graphs" / "srg1170_350_115_100.g6")
n = len(G)
A = nx.to_numpy_array(G, nodelist=range(n), dtype=np.int8)
found = detect(A, rng, ROUNDS)


def switch(A, D):
    B = A.copy()
    D = list(D)
    s = A[D].sum(0)
    half = np.flatnonzero(s == 2)
    half = half[~np.isin(half, D)]
    B[np.ix_(D, half)] = 1 - B[np.ix_(D, half)]
    B[np.ix_(half, D)] = 1 - B[np.ix_(half, D)]
    return B


def is_srg(B):
    B = B.astype(np.float32)
    B2 = B @ B
    off = ~np.eye(n, dtype=bool)
    return (set(B.sum(1).tolist()) == {350.0} and set(B2[(B == 1) & off].tolist()) == {115.0}
            and set(B2[(B == 0) & off].tolist()) == {100.0})


def canon(B):
    g = ig.Graph.Adjacency(B.astype(int).tolist(), mode='undirected')
    perm = g.canonical_permutation()
    h = g.permute_vertices(perm)
    return hash(tuple(sorted(tuple(sorted(e)) for e in h.get_edgelist()))), g.count_automorphisms()


base = canon(A)
print('original |Aut|', base[1])
classes = {base[0]: base[1]}
nontriv = 0
for D in sorted(found):
    B = switch(A, D)
    if np.array_equal(B, A):
        continue
    nontriv += 1
    assert is_srg(B)
    c = canon(B)
    if c[0] not in classes:
        classes[c[0]] = c[1]
        print('new class via', D, '|Aut|', c[1], flush=True)
print(f'{len(found)} switching sets ({nontriv} change the graph); {len(classes)} isomorphism classes incl. original')
print('|Aut| of classes:', sorted(classes.values()))
