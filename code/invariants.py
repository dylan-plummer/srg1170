"""Invariants of the srg(1170,350,115,100): automorphism group order (bliss via igraph), vertex orbits,
clique number, and p-ranks of A - rI, A - sI for the primes dividing r - s = 35."""
from pathlib import Path
import numpy as np, networkx as nx, igraph as ig

DATA = Path(__file__).resolve().parent.parent / 'data'


def rank_mod_p(M, p):
    M = np.array(M, dtype=np.int64) % p
    n, m = M.shape
    r = 0
    for c in range(m):
        nz = np.flatnonzero(M[r:, c])
        if len(nz) == 0:
            continue
        i = r + nz[0]
        M[[r, i]] = M[[i, r]]
        M[r] = M[r] * pow(int(M[r, c]), -1, p) % p
        col = M[:, c].copy(); col[r] = 0
        M = (M - np.outer(col, M[r])) % p
        r += 1
        if r == n:
            break
    return r


G = nx.read_graph6(DATA.parent / "graphs" / "srg1170_350_115_100.g6")
n = len(G)
g = ig.Graph(n=n, edges=list(G.edges()))
print('|Aut| =', g.count_automorphisms())
gens = g.automorphism_group()
orb = list(range(n))
def find(x):
    while orb[x] != x:
        orb[x] = orb[orb[x]]; x = orb[x]
    return x
for perm in gens:
    for i, j in enumerate(perm):
        a, b = find(i), find(j)
        if a != b:
            orb[a] = b
sizes = sorted(np.unique([find(i) for i in range(n)], return_counts=True)[1].tolist())
print('vertex orbits', sizes)
print('clique number', g.clique_number())
A = nx.to_numpy_array(G, nodelist=range(n), dtype=np.int64)
for p in (5, 7):
    for th in (25, -10):
        print(f'rank_{p}(A - ({th})I) =', rank_mod_p(A - th * np.eye(n, dtype=np.int64), p))
