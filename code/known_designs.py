"""Direct test on actual designs: for every split of the off-diagonal block intersection numbers into two
nonempty classes, is 'intersection in class 1' a strongly regular graph?  Compares with the harmonic prediction.

Designs tested
  * the Steiner 5-designs of the Kiermaier-Krcadinac-Wassermann dataset (doi:10.5281/zenodo.17153238, files
    5-v-k-1.des.gz, GAP format), each with its derived 4-design at every point orbit (here: point 1; the
    automorphism groups of these designs are point-transitive or the file gives several designs, all tested);
  * the 5-(24,12,48) design of Golay dodecads and its derived 4-(23,11,48) (control: srg(1288,495,206,180));
  * the Steiner 4-(27,6,1) of this repository.
usage: python -I known_designs.py DIR_WITH_DES_FILES      (only regular expressions are used to read the files)
"""
import gzip
import re
import sys
from itertools import combinations
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def read_des(path):
    text = gzip.open(path, 'rt').read()
    out = []
    for m in re.finditer(r'blocks\s*:=\s*\[(.*?)\]\s*\]', text, re.S):
        blocks = [tuple(int(x) - 1 for x in re.findall(r'\d+', b)) for b in re.findall(r'\[([^\[\]]*)\]', m.group(1) + ']')]
        out.append(blocks)
    return out


def golay_dodecads():
    """Dodecads of the extended binary Golay code (generator polynomial x^11+x^10+x^6+x^5+x^4+x^2+1)."""
    g = sum(1 << e for e in (0, 2, 4, 5, 6, 10, 11))
    masks = []
    for s in range(12):
        w = g << s
        masks.append(w | ((bin(w).count('1') % 2) << 23))   # parity bit
    span = {0}
    for m in masks:
        if m not in span:
            span |= {x ^ m for x in span}
    assert len(span) == 4096
    wd = sorted(bin(w).count('1') for w in span)
    assert {x: wd.count(x) for x in set(wd)} == {0: 1, 8: 759, 12: 2576, 16: 759, 24: 1}
    return [tuple(i for i in range(24) if (w >> i) & 1) for w in span if bin(w).count('1') == 12]


def derived(blocks, p):
    return [tuple(x if x < p else x - 1 for x in b if x != p) for b in blocks if p in b]


def is_srg(A):
    n = len(A)
    k = A.sum(1)
    if len(set(k.tolist())) != 1:
        return None
    k = int(k[0])
    A2 = A @ A
    off = ~np.eye(n, dtype=bool)
    la = set(A2[(A == 1) & off].tolist())
    mu = set(A2[(A == 0) & off].tolist())
    if len(la) <= 1 and len(mu) <= 1:
        p = (n, k, int(la.pop()) if la else None, int(mu.pop()) if mu else None)
        return p if p[3] else ('trivial',) + p      # mu = 0: disjoint union of cliques
    return None


def test(name, blocks, nmax=8000):
    b = len(blocks)
    v = max(max(x) for x in blocks) + 1
    if b > nmax:
        print(f'{name}: b={b} skipped (dense test limit {nmax})')
        return
    N = np.zeros((b, v), dtype=np.float32)
    for i, B in enumerate(blocks):
        N[i, list(B)] = 1
    I = (N @ N.T).astype(np.int32)
    vals = sorted(set(I[~np.eye(b, dtype=bool)].tolist()))
    hits = []
    for r in range(1, len(vals)):
        for S1 in combinations(vals, r):
            if vals[0] not in S1:          # each split once (graph or complement)
                continue
            A = np.isin(I, S1).astype(np.float32)
            np.fill_diagonal(A, 0)
            p = is_srg(A)
            if p:
                hits.append((S1, p))
    print(f'{name}: v={v} b={b} intersections {vals}: ' + ('; '.join(f'{set(S)} -> srg{p}' for S, p in hits) or 'no srg split'),
          flush=True)


def main(d, only_golay=False):
    d = Path(d)
    for f in ([] if only_golay else sorted(d.glob('5-*-1.des.gz'))):
        for idx, blocks in enumerate(read_des(f)):
            tag = f'{f.name[:-7]}#{idx + 1}'
            test(tag, blocks)
            test(tag + ' derived@1', derived(blocks, 0))
    dode = golay_dodecads()
    test('5-24-12-48 dodecads', dode)
    test('5-24-12-48 dodecads derived@0', derived(dode, 0))
    ours = [tuple(map(int, l.split())) for l in (HERE.parent / 'data' / 'steiner_4_6_27.blocks').read_text().splitlines()]
    test('4-27-6-1 (this repo)', ours)


if __name__ == '__main__':
    main(sys.argv[1], '--controls-only' in sys.argv)
