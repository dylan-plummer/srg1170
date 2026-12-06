"""Independent check of srg(12972,1190,199,100) (NumPy; exact integer values in float32 < 2^24).

1. data/qr47_dodecads.blocks is a 4-(47,12,36) design with intersection numbers {0,2,4,6};
2. Theorem 2.2 of the note (gamma = c - s2/s1 = 5/2, level sets {0,6}, {2,4}) predicts srg(12972,1190,199,100)
   with eigenvalues 109^1080, (-10)^11891 (harmonic.py, exact);
3. the graph6 file is the graph 'meet in 0 or 6', and A^2 = 1090 I + 99 A + 100 J (row blocks of 1000).
"""
import gzip
from itertools import combinations
from pathlib import Path
import networkx as nx
import numpy as np
from harmonic import variants, srg_from_classes

ROOT = Path(__file__).resolve().parent.parent
blocks = [tuple(map(int, l.split())) for l in (ROOT / 'data' / 'qr47_dodecads.blocks').read_text().splitlines()]
b = len(blocks)
assert b == 12972 and all(len(set(B)) == 12 for B in blocks)
codes = np.array([((a * 47 + c) * 47 + d) * 47 + e for B in blocks for a, c, d, e in combinations(sorted(B), 4)],
                 dtype=np.int64)
cnt = np.bincount(codes, minlength=47 ** 4)
quad = [((a * 47 + c) * 47 + d) * 47 + e for a, c, d, e in combinations(range(47), 4)]
assert (cnt[quad] == 36).all() and cnt.sum() == 36 * len(quad)
print('1. 4-(47,12,36): all', len(quad), 'four-subsets occur 36 times')
N = np.zeros((b, 47), dtype=np.float32)
for i, B in enumerate(blocks):
    N[i, list(B)] = 1
I = (N @ N.T).astype(np.int16)
off = ~np.eye(b, dtype=bool)
vals, freq = np.unique(I[off], return_counts=True)
print('   intersections', dict(zip(vals.tolist(), (freq // 2).tolist())))
assert set(vals.tolist()) == {0, 2, 4, 6}

d, vs = variants(47, 12, 36)
name, cp, kap, s, m = vs[1]
p = srg_from_classes(d['b'], 12, cp, kap, s, m, (0, 6), (2, 4))
print('2. Theorem 2.2:', name, 'gamma =', cp, '->', {k: str(v) for k, v in p.items()})
assert (p['v'], p['k'], p['lam'], p['mu']) == (12972, 1190, 199, 100)

A = ((I == 0) | (I == 6)) & off
del I
G = nx.from_graph6_bytes(gzip.open(ROOT / 'graphs' / 'srg12972_1190_199_100.g6.gz').read().strip())
Ag = nx.to_numpy_array(G, nodelist=range(b), dtype=np.float32)
del G
assert np.array_equal(Ag.astype(bool), A)
del A
assert (Ag.sum(1) == 1190).all()
for s0 in range(0, b, 1000):
    R = Ag[s0:s0 + 1000] @ Ag
    E = 99 * Ag[s0:s0 + 1000] + 100
    E[np.arange(R.shape[0]), np.arange(s0, s0 + R.shape[0])] += 1090
    assert np.array_equal(R, E), s0
print('3. graph6 matches the rule; A^2 = 1090I + 99A + 100J on all', b, 'rows')
