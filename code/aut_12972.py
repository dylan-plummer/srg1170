"""|Aut| of srg(12972,1190,199,100) with bliss (igraph), independent of the stabilizer certificate in cliques_12972.py."""
import gzip, time
from pathlib import Path
import networkx as nx, igraph as ig
ROOT = Path(__file__).resolve().parent.parent
G = nx.from_graph6_bytes(gzip.open(ROOT / 'graphs' / 'srg12972_1190_199_100.g6.gz').read().strip())
g = ig.Graph(n=G.number_of_nodes(), edges=list(G.edges()))
del G
t = time.time()
print('|Aut| =', g.count_automorphisms(sh='fl'), f'({time.time() - t:.0f} s, bliss)', flush=True)
