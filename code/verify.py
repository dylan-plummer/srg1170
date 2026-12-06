"""Audit the two exports without importing the construction (NumPy and NetworkX)."""

from collections import Counter
from hashlib import sha256
from itertools import combinations
from math import comb
from pathlib import Path

import networkx as nx
import numpy as np


root = Path(__file__).resolve().parent.parent
block_path = root / "data" / "steiner_4_6_27.blocks"
graph_path = root / "graphs" / "srg1170_350_115_100.g6"
blocks = [tuple(map(int, line.split())) for line in block_path.read_text().splitlines()]
assert len(blocks) == len(set(blocks)) == 1170
assert all(len(b) == len(set(b)) == 6 and 0 <= min(b) <= max(b) <= 26 for b in blocks)
for size, multiplicity in ((1, 260), (2, 50), (3, 8), (4, 1)):
    counts = Counter(subset for b in blocks for subset in combinations(sorted(b), size))
    assert len(counts) == comb(27, size) and set(counts.values()) == {multiplicity}
    print(f"All {len(counts)} subsets of size {size} occur {multiplicity} times.")

graph = nx.read_graph6(graph_path)
assert len(graph) == 1170
adj = nx.to_numpy_array(graph, nodelist=range(len(graph)), dtype=np.int32)
inc = np.zeros((1170, 27), dtype=np.int32)
for i, b in enumerate(blocks):
    inc[i, list(b)] = 1
intersections = inc @ inc.T
assert np.array_equal(adj, (intersections == 0) | (intersections == 3))
assert np.all(adj.sum(axis=1) == 350)
print("All 1170 vertices have degree 350. The graph6 edges match the block rule.")
common = adj @ adj
assert np.array_equal(common, 250 * np.eye(1170, dtype=np.int32) + 15 * adj + 100)
upper = np.triu_indices(1170, k=1)
for j in range(4):
    selected = intersections[upper] == j
    values, = set(map(int, common[upper][selected]))
    print(f"Intersection {j}: {int(selected.sum())} unordered pairs, {values} common neighbors each.")
print(f"Edges: {graph.number_of_edges()}. All {comb(1170, 2)} unordered pairs checked.")
for path in (block_path, graph_path):
    print(sha256(path.read_bytes()).hexdigest(), path.name)
