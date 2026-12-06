"""Construct the graph on the dodecads of the shortened binary QR code of length 47."""

import gzip
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parent.parent


def shortened_basis():
    residues = {i*i % 47 for i in range(1, 47)}
    # Add the coordinate 0 to obtain a word in the even subcode.
    seed = sum(1 << i for i in residues | {0})
    pivots = {}
    for shift in range(47):
        word = ((seed << shift) | (seed >> (47 - shift))) & ((1 << 47) - 1)
        while word and word.bit_length() in pivots:
            word ^= pivots[word.bit_length()]
        if word:
            pivots[word.bit_length()] = word
    basis = list(pivots.values())
    assert len(basis) == 23
    return basis


def dodecads():
    basis = shortened_basis()
    weights = [0] * 48
    blocks = []
    word = 0
    for i in range(1 << len(basis)):
        if i:
            word ^= basis[(i & -i).bit_length() - 1]
        weight = word.bit_count()
        weights[weight] += 1
        if weight == 12:
            blocks.append(word)
    assert sum(weights[1:12]) == 0 and weights[12] == 12972
    return sorted(blocks)


def write_graph(blocks, output):
    n = len(blocks)
    output.write(bytes((126, 63 + (n >> 12), 63 + ((n >> 6) & 63), 63 + (n & 63))))
    chunk = bytearray()
    used = value = 0
    for j, right in enumerate(blocks):
        for i in range(j):
            meet = (blocks[i] & right).bit_count()
            value = (value << 1) | (meet == 0 or meet == 6)
            used += 1
            if used == 6:
                chunk.append(63 + value)
                used = value = 0
        if len(chunk) > 65536:
            output.write(chunk)
            chunk.clear()
    if used:
        chunk.append(63 + (value << (6 - used)))
    chunk.append(10)
    output.write(chunk)


if __name__ == "__main__":
    blocks = dodecads()
    # optional argument: one output directory for both files (default: data/ and graphs/ of the repository)
    out = [Path(sys.argv[1])] * 2 if len(sys.argv) > 1 else [ROOT / "data", ROOT / "graphs"]
    with (out[0] / "qr47_dodecads.blocks").open("w") as output:
        for b in blocks:
            print(*(i for i in range(47) if b >> i & 1), file=output)
    with (out[1] / "srg12972_1190_199_100.g6.gz").open("wb") as raw:
        with gzip.GzipFile(fileobj=raw, filename="", mode="wb", mtime=0) as output:
            write_graph(blocks, output)
