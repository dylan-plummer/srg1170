# Strongly regular graphs on the blocks of 4-designs: srg(1170,350,115,100) and srg(12972,1190,199,100)

Graph, code and a short note (`note/srg1170.pdf`) for the results below (Dylan Plummer, 6 December 2026).

## Result

| parameters | status in Brouwer's table (checked 6 Dec 2026) | here |
|---|---|---|
| srg(1170, 350, 115, 100) and complement (1170, 819, 568, 585) | open (`?`, "S(2,10,325)?") | constructed |
| srg(12972, 1190, 199, 100) | beyond the table (v > 1300); no earlier construction known to us | constructed |

**Theorem.** On the blocks of any Steiner system S(4,6,27), join two distinct blocks when they meet in 0 or 3
points. The result is strongly regular with parameters (1170,350,115,100). Its eigenvalues are 350^1, 25^324 and
(−10)^845.

An S(4,6,27) exists. It is the derived design of Denniston's S(5,7,28) (1976).

**Proof idea.** Let M be the block-by-pair incidence matrix and P the projector onto the "harmonic" pair
functions, ker Dᵀ (D is the pair-by-point incidence matrix). Then G₂ = MPMᵀ is 35 times a projector of rank 324,
and its entry for two blocks meeting in j points is C(j,2) − j + 9/13. The quadratic C(j,2) − j is 0 on {0,3} and
−1 on {1,2}, so A = G₂ − 10I + (4/13)J.

**Second example (beyond the table).** The screen below predicted a 4-(47,12,36) design with intersection
numbers 0, 2, 4, 6. Such a design exists: take the weight-12 words of the extended binary QR code [48,24,12] that
vanish at ∞; this is the residual of its 5-(48,12,8) design. Join two words when they meet in 0 or 6 points.
The result is srg(12972,1190,199,100), with h(j) = j(j−6)/2 and eigenvalues 109^1080 and (−10)^11891.
- |Aut| = 1081, the group C₄₇ ⋊ C₂₃. Two independent checks agree: bliss, and a stabilizer certificate.
- The clique number is 21, so the graph is not the block graph of an S(2,10,1081).
- Sections of the 5-design with between 88 and 1300 vertices give only the known srg(220,84,38,28).

## What generalizes

- **Theorem 2.2 of the note.** Take any 4-design whose intersection numbers lie in two level sets of
  h(j) = C(j,2) − γj. Here γ = (k−1)²/(v−2) uses the degree-2 projector, and γ = (k−1)²/(v−2) − s₂/s₁ uses
  degree 1 + degree 2. Then "meet in one class" is strongly regular. With degree 1 alone this is the classical
  quasi-symmetric case.
- **Complete screen** of 4-design parameters with b ≤ 20000 (`code/screen_params.py`, cross-checked by
  `code/screen_general.py` with Hahn polynomials). Block sizes k ≥ 4 are included (k = 4 is the complete design). It gives 14 parameter sets:
  - Controls: T(12) from S(4,5,11); the M₂₄ graph srg(1288,495,206,180) from the dodecads through a point; and
    srg(126,25,8,4) and srg(330,63,24,9) from the complete designs on 9 and 11 points. The last two are Mathon's
    mergings of J(9,4) and J(11,4).
  - **1170**: this repository.
  - **273** (open row): would need an S(4,5,15). That design does not exist (Mendelsohn–Hung 1972).
  - Eight more sets: one at 899, a known row, and seven beyond the table (4899, 6150, 7735, 9010, 10494, 12972,
    15875). For these we do not know whether designs with the required intersection numbers exist.
- **All λ** (`code/screen_all_lambda.py`). The quadratic does not depend on λ, so the design equations fix λ.
  For v ≤ 300 and any number of blocks, it adds four parameter sets:
  - 4-(47,23,4725) with intersection numbers {8,14}/{11}, and 4-(191,95,404271). **Neither design exists.**
    The forced inner distribution fails Delsarte's inequalities in J(v,k): entries 5 and 6 of aQ are negative
    (`code/delsarte_check.py`, `logs/delsarte_check.log`). Anton Kovaľ pointed this out for v = 47.
  - v = 199 and v = 287, two more members of the family that also contains 899, 4899 and 15875. We know no
    design for either.
- **Delsarte check.** Every other parameter set in the two screens passes the Delsarte inequalities.
- **That family**, for even m ≥ 4: v = 2m²−1, k = m²−1, b = v(v−2), intersection numbers
  (m²−2)/2 + {−m/2, 0, m/2}, eigenvalues m²−2 and −m². These are the parameters of two-graph descendants.
- **6-designs** with cubic level sets: none, up to b ≤ 100000 (724 parameter sets).
- **Direct test on actual designs** (`code/known_designs.py`). The Steiner 5-designs S(5,6,12), the three
  S(5,6,24), S(5,8,24) and S(5,7,28), and their derived designs, were tested on every split of their
  intersection numbers. Only the predicted splits give strongly regular graphs.

## The graph

- |Aut| = 2106 = |AΓL(1,27)|, which is the automorphism group of the design. The vertex orbits have sizes
  117, 351 and 702, so the graph is **not vertex-transitive**.
- The clique number is 12, far below the Delsarte bound 36. So the graph is not geometric, and in particular
  it is **not** the block graph of an S(2,10,325).
- rank₅(A + 10I) = rank₇(A + 10I) = 325.
- The four intersection relations do not form an association scheme, and neither 3-class refinement of the
  graph does either.
- No Godsil–McKay switching sets of size 4 were found (randomized search). On the 8×8 rook's graph the same
  detector finds all 784 such sets, which matches an exhaustive search (`code/gm4.py --rook-control`).
- Only one S(4,6,27) is known. Any other one would give a graph with the same parameters.

## Files

| path | content |
|---|---|
| `graphs/srg1170_350_115_100.g6`, `graphs/srg1170_819_568_585.g6` | the graph and its complement (graph6) |
| `data/steiner_4_6_27.blocks` | the S(4,6,27); point a + bt + ct² of F₃[t]/(t³−t−1) is a + 3b + 9c |
| `code/construct.py` | builds both from three seed orbits under x ↦ ax + b (standard library) |
| `code/verify.py` | design, edge rule, A² = 250I + 15A + 100J |
| `code/verify_harmonic.py` | the proof in exact integers: T = 13G₂ has T² = 455T, T1 = 0, 13A = T − 130I + 4J |
| `code/harmonic.py`, `code/screen_params.py`, `code/screen_general.py` | the general statement and the screens |
| `code/known_designs.py`, `code/check_kkw.py` | direct tests on known designs; block-for-block comparison with the published S(5,7,28) |
| `code/invariants.py`, `code/gm4.py` | automorphisms, cliques, p-ranks, switching search |
| `graphs/srg12972_1190_199_100.g6.gz`, `data/qr47_dodecads.blocks` | the 12972 graph (gzipped graph6) and its design |
| `code/construct_12972.py`, `code/verify_12972.cpp`, `code/verify_12972.py` | constructor and two independent verifiers |
| `code/cliques_12972.py`, `code/aut_12972.py`, `code/sections_12972.py` | clique numbers, Aut (certificate and bliss), sections |
| `data/brouwer_table_snapshot.csv` | snapshot of Brouwer's table (his; used by the section search) |
| `logs/` | outputs of all of the above |
| `note/srg1170.tex`, `note/figures/*.tikz` | the note and its three TikZ figures |
| `seed/PROOF_original.md`, `seed/PROOF_12972_original.md` | the original write-ups of the two constructions |

Run `./verify_all.sh` (about 5 minutes). `SLOW=1` adds the structure checks, the switching search and the all-λ
screen to v ≤ 300, about 30 minutes more. Set `KKW=<dir>` to include the tests that need the
Kiermaier–Krčadinac–Wassermann design files (doi:10.5281/zenodo.17153238). Those files are not redistributed
here.

## Checksums

See `SHA256SUMS`:
- graph6: `3663debd93f7b825efb5ee59680322d665dfb7b52faa83f666ec9e880b175cc4`
- blocks: `131a1a57d4e2f2758796d0e8839bef7f502bce569589519e774e7c160fbe7e16`
- 12972 graph6.gz: `76a97bd1e427fc5eb0d1383154cb9fa214b583e959332d399e4331be7d8e3944`
- 12972 blocks: `ab2eb5887b5906f19680a1b5171f77a65bc82e61a196538bc189d6c509772340`

## License

CC BY 4.0 (see `LICENSE`).
