"""Compare data/steiner_4_6_27.blocks with the 5-(28,7,1) design of the Kiermaier-Krcadinac-Wassermann dataset
(doi:10.5281/zenodo.17153238, file 5-28-7-1.des.gz, SHA-256 af09ca5a...7b30), derived at point 28, under the explicit
point map below; also test whether the four intersection relations of the 4-(27,6,1) form an association scheme.
usage: python -I check_kkw.py PATH/5-28-7-1.des.gz"""
import gzip, hashlib, re, sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
MAP = [1, 22, 23, 10, 12, 20, 17, 13, 16, 15, 26, 25, 8, 3, 19, 7, 24, 9, 18, 0, 14, 6, 5, 4, 11, 2, 21]  # point i+1 -> label
path = Path(sys.argv[1])
print('sha256', hashlib.sha256(path.read_bytes()).hexdigest())
text = gzip.open(path, 'rt').read()
m = re.search(r'blocks\s*:=\s*\[(.*?)\]\s*\]', text, re.S)
blocks28 = [tuple(int(x) for x in re.findall(r'\d+', s)) for s in re.findall(r'\[([^\[\]]*)\]', m.group(1) + ']')]
assert len(blocks28) == 4680 and all(len(B) == 7 for B in blocks28)
der = {tuple(sorted(MAP[x - 1] for x in B if x != 28)) for B in blocks28 if 28 in B}
ours = {tuple(map(int, l.split())) for l in (ROOT / 'data' / 'steiner_4_6_27.blocks').read_text().splitlines()}
print('derived design at point 28 has', len(der), 'blocks; equal to ours under the map:', der == ours)
assert der == ours

# association scheme test: is span{I, R_0, R_1, R_2, R_3} closed under multiplication?
bl = sorted(ours)
N = np.zeros((len(bl), 27), dtype=np.int64)
for i, B in enumerate(bl):
    N[i, list(B)] = 1
Jm = N @ N.T
R = [(Jm == j).astype(np.int64) for j in range(4)]
closed = True
for a in range(4):
    for c in range(4):
        P = R[a] @ R[c]
        for j in list(range(4)) + [6]:
            vals = set(P[Jm == j].tolist())
            if len(vals) > 1:
                closed = False
print('intersection relations 0,1,2,3 form a 4-class association scheme:', closed)
