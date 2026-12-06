"""Color local graphs to exclude geometricity. With --exact, compute clique numbers."""

import argparse
from collections import Counter
import gzip
from pathlib import Path


def mask(points):
    return sum(1 << p for p in points)


def colour_classes(rows):
    todo = (1 << len(rows)) - 1
    colours = []
    while todo:
        possible, group = todo, 0
        while possible:
            chosen = possible & -possible
            possible ^= chosen
            possible &= ~rows[chosen.bit_length()-1]
            group |= chosen
        todo ^= group
        colours.append(group)
    return colours


def certify_stabilizer(here, intrinsic):
    import numpy as np

    n = len(intrinsic)
    path = here.parent / "graphs" / "srg12972_1190_199_100.g6.gz"
    payload = np.frombuffer(gzip.decompress(path.read_bytes())[4:-1], dtype=np.uint8) - 63
    digits = (np.arange(64, dtype=np.uint8)[:,None] >> np.arange(5,-1,-1)) & 1
    bits = digits.astype(np.uint8)[payload].ravel()
    offsets = np.arange(n+1, dtype=np.int64)
    offsets = offsets*(offsets-1)//2
    rows = []
    for i in range(n):
        row = np.zeros(n, dtype=np.uint8)
        row[:i] = bits[offsets[i]:offsets[i]+i]
        row[i+1:] = bits[offsets[i+1:n]+i]
        rows.append(int.from_bytes(np.packbits(row, bitorder="little").tobytes(), "little"))

    # Every group element fixing vertex 0 preserves each of these colors.
    labels = [(c, i == 0, rows[0] >> i & 1) for i,c in enumerate(intrinsic)]
    classes = {}
    for i,c in enumerate(labels):
        classes[c] = classes.get(c, 0) | (1 << i)
    signatures = [(c, tuple((rows[i]&cell).bit_count() for cell in classes.values()))
                  for i,c in enumerate(labels)]
    counts = Counter(signatures)
    singles = mask(i for i,s in enumerate(signatures) if counts[s] == 1)
    # The individual vertices in singles are pointwise fixed, so adjacency
    # to each of them is itself an invariant of the point stabilizer.
    final = {(s, rows[i] & singles) for i,s in enumerate(signatures)}
    print(f"Rooted refinement: {len(classes)} classes, then {len(counts)} "
          f"({singles.bit_count()} singletons), then {len(final)}.", flush=True)
    assert len(final) == n


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exact", action="store_true")
    parser.add_argument("--stabilizer", action="store_true")
    args = parser.parse_args()
    if args.exact:
        import igraph
    here = Path(__file__).resolve().parent
    first = here.parent / "data"
    for path, field, meet in ((first / "steiner_4_6_27.blocks", 27, (0, 3)),
                              (first / "qr47_dodecads.blocks", 47, (0, 6))):
        blocks = [tuple(map(int, l.split())) for l in path.read_text().splitlines()]
        bs = list(map(mask, blocks))
        index = {b:i for i,b in enumerate(blocks)}
        if field == 47:
            generators = [[(i+1) % 47 for i in range(47)], [(2*i) % 47 for i in range(47)]]
        else:
            import sys
            sys.path.insert(0, str(here))
            from construct import add, multiply
            generators = [[add(i, 1) for i in range(27)], [multiply(18, i) for i in range(27)]]
        pending = set(range(len(bs)))
        intrinsic = [None] * len(bs)
        while pending:
            start = min(pending)
            pending.remove(start)
            orbit = [start]
            for i in orbit:
                for perm in generators:
                    j = index[tuple(sorted(perm[x] for x in blocks[i]))]
                    if j in pending:
                        pending.remove(j)
                        orbit.append(j)
            local = [b for b in bs if (b & bs[start]).bit_count() in meet]
            rows = []
            for x in local:
                rows.append(mask(i for i,y in enumerate(local) if (x & y).bit_count() in meet))
            colours = colour_classes(rows)
            for group in colours:
                for i,r in enumerate(rows):
                    if group >> i & 1:
                        assert r & group == 0
            result = f"n={len(bs)} vertex={start} orbit={len(orbit)} clique bound={1+len(colours)}"
            six_triangles = sum((r & rows[j]).bit_count()
                                for i,r in enumerate(rows) for j in range(i)
                                if r >> j & 1) * 2
            assert six_triangles % 6 == 0
            four_cliques = six_triangles//6
            for i in orbit:
                intrinsic[i] = four_cliques
            result += f" four-cliques={four_cliques}"
            if args.exact:
                graph = igraph.Graph(n=len(rows), edges=((i,j) for i,r in enumerate(rows)
                                                          for j in range(i) if r >> j & 1))
                clique = graph.largest_cliques()[0]
                assert all(rows[i] >> j & 1 for i in clique for j in clique if i != j)
                result += f" exact={1+len(clique)}"
            print(result, flush=True)
        if field == 47 and args.stabilizer:
            assert sorted(Counter(intrinsic).values()) == [1081]*12
            certify_stabilizer(here, intrinsic)


if __name__ == "__main__":
    main()
