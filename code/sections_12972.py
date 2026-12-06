"""Test all individual QR48 sections pinned on at most five coordinates in the table range."""

import csv
from collections import Counter
from itertools import combinations
from pathlib import Path

from construct_12972 import shortened_basis


def mask(points):
    return sum(1 << p for p in points)


def points(m):
    while m:
        bit = m & -m
        yield bit.bit_length()-1
        m ^= bit


def move(b, p):
    return mask(p[i] for i in points(b))


def parent(here):
    blocks = {mask(map(int,l.split())) for l in (here.parent/"data"/"qr47_dodecads.blocks").read_text().splitlines()}
    basis = shortened_basis()
    # The all-ones word of length 48 is in the extended code. Its coset
    # modulo the shortened code is exactly the half with infinity present.
    word = (1 << 47) - 1
    for i in range(1 << len(basis)):
        if i:
            word ^= basis[(i & -i).bit_length()-1]
        if word.bit_count() == 11:
            blocks.add(word | (1 << 47))
    assert len(blocks) == 17296
    translation = [(i+1)%47 for i in range(47)] + [47]
    inversion = [47]+[(-pow(i,-1,47))%47 for i in range(1,47)]+[0]
    assert all(move(b,g) in blocks for b in blocks for g in (translation,inversion))
    # Translation and inversion act transitively on ordered pairs.
    return blocks


def representatives(extra, negative, permutations):
    available = set(range(1,47))
    unused = {(p,tuple(z)) for p in (range(1,47) if extra else (0,))
              for z in combinations(sorted(available - {p}), negative)}
    while unused:
        seed = min(unused)
        yield seed
        unused.remove(seed)
        orbit = [seed]
        for p,z in orbit:
            for g in permutations:
                y = (g[p] if extra else 0,tuple(sorted(g[x] for x in z)))
                if y in unused:
                    unused.remove(y)
                    orbit.append(y)


def main():
    here = Path(__file__).resolve().parent
    blocks = sorted(b for b in parent(here) if b & 1 and b >> 47)
    assert len(blocks) == 1012
    to_index = {b:i for i,b in enumerate(blocks)}
    group = [[2*i%47 for i in range(47)]+[47],
             [47]+[-pow(i,-1,47)%47 for i in range(1,47)]+[0]]
    assert all(move(b,g) in to_index for b in blocks for g in group)
    all_vertices = (1 << len(blocks)) - 1
    contains = [mask(i for i,b in enumerate(blocks) if b >> p & 1) for p in range(48)]
    rows = {s:[mask(j for j,c in enumerate(blocks) if (b&c).bit_count() in s)
               for b in blocks] for size in (1,2) for s in combinations((2,4,6),size)}
    with (here.parent / "data" / "brouwer_table_snapshot.csv").open() as stream:
        table = {(int(r["v"]),int(r["k"]),int(r["lam"]),int(r["mu"])) for r in csv.DictReader(stream)}
    for extra,neg in ((0,0),(0,1),(0,2),(0,3),(1,0),(1,1),(1,2)):
        count, results = 0, Counter()
        for pos,zeros in representatives(extra,neg,group):
            count += 1
            m = contains[pos] if extra else all_vertices
            for z in zeros:
                m &= ~contains[z]
            n = m.bit_count()
            root = (m & -m).bit_length()-1
            indices = list(points(m))
            for s,neigh in rows.items():
                k = (m & neigh[root]).bit_count()
                if not 0 < 2*k <= n-1:
                    continue
                targets = [(l,u) for v,d,l,u in table if v == n and d == k]
                if not targets:
                    continue
                if any((neigh[i]&m).bit_count() != k for i in indices):
                    continue
                for lam,mu in targets:
                    good = all((neigh[i]&neigh[j]&m).bit_count() == (lam if neigh[i]>>j&1 else mu)
                               for i,j in combinations(indices,2))
                    if good:
                        results[n,k,lam,mu] += 1
        print(f"{2+extra} present, {neg} absent, n={n}, {count} pin orbits, "
              f"successful rule counts {dict(results)}",flush=True)


if __name__ == "__main__":
    main()
