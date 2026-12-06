"""Build the Steiner 4-(27,6,1) and its 1170-vertex graph using plain Python."""

import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parent.parent
# The integer a + 3*b + 9*c encodes a + b*t + c*t^2 in F_3[t]/(t^3-t-1).
SEEDS = ((0, 1, 2, 3, 4, 5), (0, 1, 2, 11, 12, 15), (1, 2, 3, 6, 15, 21))


def add(x, y):
    return sum(((x // place + y // place) % 3) * place for place in (1, 3, 9))


def multiply(x, y):
    result = 0
    for _ in range(3):
        for _ in range(y % 3):
            result = add(result, x)
        y //= 3
        a, b, c = (x // place % 3 for place in (1, 3, 9))
        x = c + 3 * ((a + c) % 3) + 9 * b  # multiply by t, using t^3 = t + 1
    return result


def build():
    blocks = set()
    for seed, expected_size in zip(SEEDS, (117, 702, 351)):
        orbit = set()
        for a in range(1, 27):
            scaled = [multiply(a, point) for point in seed]
            for b in range(27):
                orbit.add(tuple(sorted(add(point, b) for point in scaled)))
        assert len(orbit) == expected_size and blocks.isdisjoint(orbit)
        blocks.update(orbit)
    return sorted(blocks)


def encode_graph(blocks):
    masks = [sum(1 << p for p in block) for block in blocks]
    n = len(blocks)
    # The graph6 upper triangle is column-major, most significant bit first.
    data = bytearray([126, 63 + (n >> 12), 63 + ((n >> 6) & 63), 63 + (n & 63)])
    value = used = 0
    for j, mask in enumerate(masks):
        for i in range(j):
            value = (value << 1) | ((mask & masks[i]).bit_count() in (0, 3))
            used += 1
            if used == 6:
                data.append(63 + value)
                value = used = 0
    if used:
        data.append(63 + (value << (6 - used)))
    data.append(10)
    return data


if __name__ == "__main__":
    blocks = build()
    # optional argument: one output directory for both files (default: data/ and graphs/ of the repository)
    out = [Path(sys.argv[1])] * 2 if len(sys.argv) > 1 else [ROOT / "data", ROOT / "graphs"]
    (out[0] / "steiner_4_6_27.blocks").write_text(
        "".join(" ".join(map(str, block)) + "\n" for block in blocks)
    )
    (out[1] / "srg1170_350_115_100.g6").write_bytes(encode_graph(blocks))
