> **Archived original write-up**, kept verbatim as written by the discoverer (GPT 6.2 Astra) on 6 December 2026.
> Relative links point to the original working directory; in this repository the files are in `code/`, `data/` and `graphs/`
> (see README.md). The note `note/srg1170.pdf` is the edited account.

# A strongly regular graph on 12,972 dodecads

**Theorem.** Take the weight-12 words of the extended binary quadratic-residue code of length 48 having zero in one fixed coordinate. Two distinct words are adjacent if their supports meet in 0 or 6 points. This graph is strongly regular with parameters \((12972,1190,199,100)\).

The [campaign parameter screen](../../srg1170/logs/screen_v400_b20000.tsv) predicted a \(4\!-\!(47,12,36)\) design with intersection sizes \(0,2,4,6\). The shortened quadratic-residue code realizes exactly that prediction. The code and its minimum-weight design are classical. A search of the SRG literature and Brouwer and Van Maldeghem's monograph did not locate this graph construction. Its order is outside Brouwer's table. [Assmus and Mattson, *New 5-designs*](https://doi.org/10.1016/S0021-9800(69)80115-8) · [Harada, Munemasa and Tonchev, *A characterization of designs related to an extremal doubly-even self-dual code of length 48*](https://digitalcommons.mtu.edu/math-fp/120/)

## The design and its graph

The minimum-weight supports of the extended binary \([48,24,12]\) quadratic-residue code form a \(5\!-\!(48,12,8)\) design. Retaining the blocks avoiding one coordinate gives a \(4\!-\!(47,12,36)\) design. Indeed, each four-set is in 44 blocks of the parent, eight of which also contain the deleted point. The block counts through sets of sizes 0 through 4 in the residual design are \(12972,3312,792,176,36\). Distinct dodecads meet in an even number of points by self-orthogonality, and in at most six by the minimum distance. Thus the only possible intersections are 0, 2, 4 and 6.

Let \(N\) and \(M\) be the block-by-point and block-by-pair incidence matrices. Write \(D\) for the pair-by-point incidence matrix on 47 points. For \(j=|B\cap C|\), the entry at \(B,C\) of \(T=MM^\top-\tfrac52 NN^\top\) is

\[
h(j)=\binom j2-\tfrac52 j=\tfrac12 j(j-6).
\]

It is 0 on both edge intersections, \(-4\) on both nonedge intersections, and 36 on the diagonal. Hence \(4A=T+4J-40I\). The row sum is \(1190\), using \(MM^\top\mathbf1=66\cdot792\,\mathbf1\) and \(NN^\top\mathbf1=12\cdot3312\,\mathbf1\).

On point contrasts \(Nz\), with \(z\perp\mathbf1\), the matrix \(MM^\top\) acts by \(6776=11(792-176)\). This follows from \(MD=11N\) and \(M^\top N=616D+176J\). The matrix \(NN^\top\) acts there by \(2520=3312-792\). Consequently \(T\) acts by 476.

On the space \(M\ker D^\top\), the first matrix again acts by 476 and the second vanishes. Indeed, \(M^\top M=476I+140DD^\top+36J\), by counting blocks through two pairs. These two mutually orthogonal spaces have dimensions 46 and \(\binom{47}{2}-47=1034\). Together with the constants they span the column space of \(M\). Both summands of \(T\) vanish on its orthogonal complement.

Thus the restricted eigenvalues of \(A\) are \(476/4-10=109\) with multiplicity 1080, and \(-10\) with multiplicity 11891. Equivalently,

\[
A^2=1090I+99A+100J .
\]

This also proves the graph theorem for *any* \(4\!-\!(47,12,36)\) design with these four intersection sizes.

## Geometry and symmetry

The parameters agree with those of the block graph of an \(S(2,10,1081)\). In such a graph the blocks through one point would form a clique of size 120. In the graph constructed here the exact clique number is 21. In particular this graph is nongeometric. As a computationally cheaper certificate of that distinction, greedy proper colourings of twelve representative neighbourhoods already bound the global clique number by 72.

In the supplied labelling, the square multipliers and translations of \(\mathbb F_{47}\) preserve the code and the edge rule. They form \(H=C_{47}\rtimes C_{23}\). This group acts freely on the vertices. A nonidentity translation has no invariant 12-set, and a nontranslation in \(H\) has cycle lengths \(1,23,23\). There are twelve \(H\)-orbits, each of length 1081.

In fact \(H\) is the **full graph automorphism group**. Counts of four-cliques through the twelve orbit representatives are pairwise distinct. They are the numbers of triangles in the respective neighbourhoods. To certify that a vertex stabilizer is trivial, distinguish vertex 0 and colour each vertex by its four-clique count and adjacency to vertex 0. These 25 classes are invariant under the stabilizer. Counts of neighbours in the classes refine the partition to 12,432 classes, including 11,892 singletons. Adjacency to these individually fixed vertices distinguishes every remaining vertex. An automorphism is therefore determined by its image of vertex 0, and there are already 1081 such images in \(H\). The [structure checker](cliques.py) recomputes the counts and this certificate from the exports.

## Reproduction

[The constructor](construct.py) uses standard Python. On coordinates \(0,\ldots,46\), it takes the binary cyclic shifts of the indicator of \(\{0\}\) together with the nonzero quadratic residues. They span the 23-dimensional shortened code. Enumerating its words gives the [block list](qr47_dodecads.blocks), with each vertex labelled by its zero-based line number, and the [compressed graph6 file](srg12972_1190_199_100.g6.gz).

~~~sh
python construct.py
g++ -std=c++20 -O3 -march=native verify.cpp -o /tmp/qr48-verify
gzip -dc srg12972_1190_199_100.g6.gz | /tmp/qr48-verify qr47_dodecads.blocks
python cliques.py --exact --stabilizer
~~~

The structure checker uses Python igraph for exact clique numbers and NumPy for the vertex-stabilizer check. The independent [C++ verifier](verify.cpp) checks all 178,365 four-subsets, all 12,972 degrees, every graph6 adjacency against the block list, and the common-neighbour count on all 84,129,906 unordered pairs. It reports 7,718,340 edges and 76,411,566 nonedges.

| Intersection | Number of unordered pairs | Common neighbours |
|---:|---:|---:|
| 0 | 2,724,120 | 199 |
| 2 | 38,954,916 | 100 |
| 4 | 37,456,650 | 100 |
| 6 | 4,994,220 | 199 |

The compressed graph has SHA-256 76a97bd1e427fc5eb0d1383154cb9fa214b583e959332d399e4331be7d8e3944. The block list has SHA-256 ab2eb5887b5906f19680a1b5171f77a65bc82e61a196538bc189d6c509772340.

## Sections within the table

I also tested whether fixing more coordinates gives a second graph on an open row below 1,300. Among individual sections of the parent design specifying at most five coordinates, the orders from 88 through 1,300 are 140, 176, 220, 476, 616, 792 and 1012. On each section I tried every undirected adjacency determined by the original support intersection, up to complementation. The check accounts for all choices of the fixed coordinates, including 34 inequivalent choices for the 616-vertex sections under the tested pair stabilizer. The only graph recovered is the known \((220,84,38,28)\) on blocks containing three prescribed points. Its source is the quasi-symmetric design in Harada, Munemasa and Tonchev. [Section verifier](sections.py) · [Design reference](https://digitalcommons.mtu.edu/math-fp/120/)
