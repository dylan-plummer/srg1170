"""Independent exact check of the proof on the exported design (NumPy, int64; no floating point).

From the block file alone:
  1. the blocks form a 4-(27,6,1) design (all 17550 four-subsets once);
  2. with j = |B n C|, the integer matrix T = 13 Q = 13 C(j,2) - 13 j + 9 satisfies T^2 = 455 T and T 1 = 0,
     so Q = T/13 is 35 times a projector, of rank tr(Q)/35 = 324;
  3. 13 A = T - 130 I + 4 J is 13 times the 0/1 matrix of the rule j in {0,3};
  4. A^2 = 250 I + 15 A + 100 J, and the exported graph6 (and its complement) are this graph (and its complement).
"""
from itertools import combinations
from pathlib import Path
import networkx as nx
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
blocks = [tuple(map(int, l.split())) for l in (ROOT / 'data' / 'steiner_4_6_27.blocks').read_text().splitlines()]
b = len(blocks)
assert b == 1170 and all(len(set(B)) == 6 for B in blocks)
seen = set()
for B in blocks:
    for q in combinations(sorted(B), 4):
        assert q not in seen
        seen.add(q)
assert len(seen) == 17550
print('1. 4-(27,6,1): all 17550 four-subsets covered exactly once')

N = np.zeros((b, 27), dtype=np.int64)
for i, B in enumerate(blocks):
    N[i, list(B)] = 1
J = N @ N.T
T = 13 * (J * (J - 1) // 2) - 13 * J + 9
assert np.array_equal(T @ T, 455 * T) and not (T.sum(1)).any()
assert np.trace(T) == 13 * 35 * 324
print('2. T = 13Q: T^2 = 455 T, T1 = 0, rank Q = tr(Q)/35 = 324')

A = ((J == 0) | (J == 3)).astype(np.int64)
np.fill_diagonal(A, 0)
assert np.array_equal(13 * A, T - 130 * np.eye(b, dtype=np.int64) + 4)
print('3. 13A = T - 130I + 4J')

I = np.eye(b, dtype=np.int64)
assert np.array_equal(A @ A, 250 * I + 15 * A + 100)
Ac = 1 - I - A
assert np.array_equal(Ac @ Ac, (819 - 585) * I + (568 - 585) * Ac + 585)
for name, M in (('srg1170_350_115_100.g6', A), ('srg1170_819_568_585.g6', Ac)):
    G = nx.read_graph6(ROOT / 'graphs' / name)
    assert np.array_equal(nx.to_numpy_array(G, nodelist=range(b), dtype=np.int64), M)
print('4. A^2 = 250I + 15A + 100J; complement srg(1170,819,568,585); both graph6 files match')
