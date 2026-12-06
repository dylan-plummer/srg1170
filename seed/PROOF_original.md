> **Archived original write-up**, kept verbatim as written by the discoverer (GPT 6.2 Astra) on 6 December 2026.
> Relative links point to the original working directory; in this repository the files are in `code/`, `data/` and `graphs/`
> (see README.md). The note `note/srg1170.pdf` is the edited account.

# A strongly regular graph from the blocks of a Steiner 4-design

**Theorem.** On the blocks of any Steiner \(4\!-\!(27,6,1)\) design, join distinct blocks when their intersection has size 0 or 3. The resulting graph is strongly regular with parameters \((1170,350,115,100)\). Its complement has parameters \((1170,819,568,585)\).

Denniston constructed a Steiner \(5\!-\!(28,7,1)\) in 1976. Its blocks through any fixed point give the required 4-design after that point is deleted. This proves existence without any search or assumption about a Steiner \(2\!-\!(325,10,1)\). Brouwer’s table and Kovaľ’s public library both listed the graph row as open when checked on 6 December 2026. [Denniston (1976)](https://doi.org/10.1112/blms/8.3.263) · [Brouwer’s table](https://aeb.win.tue.nl/graphs/srg/srgtab1151-1200.html) · [Kovaľ’s library data](https://tonykoval.github.io/srg-database/data/library/index.json)

## Proof

Let \(N\) and \(M\) be the incidence matrices of blocks against points and unordered pairs of points, respectively. Let \(D\) be the incidence matrix of pairs against points. There are 1,170 blocks, 351 pairs and 27 points. The numbers of blocks through a given point, pair, triple and quadruple are \(260,50,8,1\), respectively. Consequently

\[
D^\top D=25I+J,\qquad MD=5N,\qquad M^\top M=35I+7DD^\top+J .
\]

For the last identity, the entries on equal, intersecting and disjoint pairs are \(50,8,1\). Here \(J\) denotes the all-ones matrix of the indicated dimensions.

Let \(P=I-D(D^\top D)^{-1}D^\top\) be the orthogonal projection onto \(\ker D^\top\), which has dimension \(351-27=324\). The all-ones vector on pairs lies in the column space of \(D\), so \(PM^\top MP=35P\). It follows that \(Q=MPM^\top\) is 35 times an orthogonal projection of rank 324. Also \(Q\mathbf1=0\), since \(M^\top\mathbf1=50\mathbf1\).

For blocks \(B,C\) meeting in \(j\) points, their rows in \(M\) have inner product \(\binom j2\). Using \(MD=5N\) and \((25I+J)^{-1}=(I-J/52)/25\) gives

\[
Q_{BC}=\binom j2-j+\frac9{13}.
\]

Distinct blocks intersect in at most three points. The polynomial \(\binom j2-j\) is 0 at \(0,3\) and \(-1\) at \(1,2\). On the diagonal \(j=6\). The adjacency matrix is therefore

\[
A=Q-10I+\frac4{13}J .
\]

It has row sum 350 and restricted eigenvalues \(25\) and \(-10\) of multiplicities 324 and 845. Equivalently,

\[
A^2=250I+15A+100J .
\]

The off-diagonal entries give 115 common neighbours on every edge and 100 on every nonedge. This proves the theorem.

## Three explicit seed blocks

Put \(F=\mathbb F_3[t]/(t^3-t-1)\). Take all distinct images of the following six-element sets under \(x\mapsto ax+b\) with \(a\in F^\times,\ b\in F\).

\[
\begin{aligned}
B_1 &= \mathbb F_3\ \cup\ (t+\mathbb F_3),\\
B_2 &= \mathbb F_3\ \cup\ \{t^2-1,\ t^2+t,\ t^2-t\},\\
B_3 &= \{\pm1,\ \pm t,\ \pm(t^2-t)\}.
\end{aligned}
\]

Their orbits have sizes 117, 702 and 351. Together they form a Steiner \(4\!-\!(27,6,1)\). This can be checked by counting all \(\binom{27}{4}=17550\) four-subsets. It can also be checked against the design accompanying Kiermaier, Krčadinac and Wassermann. The three orbit lists together agree block for block with their design derived at point 28. [Kiermaier, Krčadinac and Wassermann (2026)](https://doi.org/10.1007/s10623-026-01888-w) · [Authors’ design dataset](https://doi.org/10.5281/zenodo.17153238)

The export represents \(a+bt+ct^2\) by \(a+3b+9c\) for \(a,b,c\in\{0,1,2\}\). In this encoding the images of points 1 through 27 of the published design, in order, are

~~~text
1 22 23 10 12 20 17 13 16 15 26 25 8 3 19 7 24 9 18 0 14 6 5 4 11 2 21
~~~

The comparison used the file 5-28-7-1.des.gz, SHA-256 af09ca5a4f6564b35dfc819b199df67af088154cf67b131bd6087d26ec677b30. [Published block list](https://zenodo.org/records/17153238/files/5-28-7-1.des.gz?download=1)

## Reproduction and independent checks

From this directory, in the srg environment, run

~~~sh
python construct.py
python verify.py
python ../../koval/new_srgs_merged_data/verify_srg.py srg1170_350_115_100.g6 1170 350 115 100
~~~

The constructor uses standard Python. The design export lists the six field labels of each block in increasing order. Vertex 0 of the graph6 file corresponds to the first line of the design export. The verifier reads both exports, checks all four-subsets, checks the edge rule and squares the exported adjacency matrix over the integers. Kovaľ’s separately written checker tests the graph6 file using neighbourhood bitsets.

| Block intersection | Unordered vertex pairs | Common neighbours per pair |
|---:|---:|---:|
| 0 | 122,850 | 115 |
| 1 | 294,840 | 100 |
| 2 | 184,275 | 100 |
| 3 | 81,900 | 115 |

All 1,170 degrees equal 350 and all 683,865 unordered pairs pass. Both checks used the graph6 file with SHA-256 3663debd93f7b825efb5ee59680322d665dfb7b52faa83f666ec9e880b175cc4. The block file has SHA-256 131a1a57d4e2f2758796d0e8839bef7f502bce569589519e774e7c160fbe7e16.
