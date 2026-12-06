"""Screen all admissible 4-(v,k,lambda) parameters (4 <= k, 2k <= v, b <= BMAX; k = 4 is the complete design)
for degree-2 harmonic SRGs.

A candidate is (v, k, lambda, variant, S1, S2) with
  * the off-diagonal intersection numbers S = S1 u S2 forming the exact support of the intersection
    distribution forced by the 4-design equations (nonnegative integers, all n_j > 0),
  * h = C(j,2) - c' j constant on S1 and on S2 with different values, |S| >= 3 (|S| = 2 is quasi-symmetric),
  * the resulting srg parameters integral and feasible.
Output: one TSV line per candidate (complementary graph pairs are reported once, smaller degree).

usage: python screen_params.py [VMAX] [BMAX]
"""
import sys
from fractions import Fraction as Fr
from math import comb, gcd
from harmonic import variants, h, srg_from_classes, intersection_distribution, feasible_srg, lambdas


def min_lambda(v, k):
    lam = 1
    for i in range(5):
        num, den = comb(v - i, 4 - i), comb(k - i, 4 - i)
        g = gcd(num, den)
        need = den // g
        lam = lam * need // gcd(lam, need)
    return lam


def level_sets(cp, lo, hi):
    """Integer level sets of h(j) = C(j,2) - c' j on [lo, hi]: {a, 2c'+1-a}."""
    seen, out = set(), []
    for a in range(lo, hi + 1):
        if a in seen:
            continue
        p = 2 * cp + 1 - a
        grp = [a]
        if p.denominator == 1 and lo <= p <= hi and p != a:
            grp.append(int(p))
        seen.update(grp)
        out.append(tuple(sorted(grp)))
    return out


def subsets_nonempty(g):
    if len(g) == 1:
        return [g]
    return [(g[0],), (g[1],), g]


def main(VMAX=200, BMAX=10000):
    print('\t'.join('v k lambda b variant S1 S2 n_j srg r^f s^g'.split()))
    for v in range(8, VMAX + 1):
        for k in range(4, v // 2 + 1):
            lam0 = min_lambda(v, k)
            b0 = Fr(lam0 * comb(v, 4), comb(k, 4))
            if b0 > BMAX:
                continue
            lam = lam0
            while lam * comb(v, 4) <= BMAX * comb(k, 4) and lam <= comb(v - 4, k - 4):
                d, vs = variants(v, k, lam)
                b = d['b']
                lo, hi = max(0, 2 * k - v), k - 1
                for name, cp, kap, s, m in vs:
                    lv = level_sets(cp, lo, hi)
                    for i1 in range(len(lv)):
                        for i2 in range(i1 + 1, len(lv)):
                            for X in subsets_nonempty(lv[i1]):
                                for Y in subsets_nonempty(lv[i2]):
                                    S = X + Y
                                    if len(S) < 3:
                                        continue
                                    sol = intersection_distribution(v, k, lam, S)
                                    if not isinstance(sol, dict):
                                        continue
                                    if any(x.denominator != 1 or x <= 0 for x in sol.values()):
                                        continue
                                    S1, S2 = X, Y
                                    p = srg_from_classes(b, k, cp, kap, s, m, S1, S2)
                                    # consistency: degree equals the number of blocks meeting in S1
                                    assert p['k'] == sum(sol[j] for j in S1), (v, k, lam, S1, S2)
                                    if p['k'] > (b - 1) / 2:      # report the complement (smaller degree)
                                        S1, S2 = Y, X
                                        p = srg_from_classes(b, k, cp, kap, s, m, S1, S2)
                                        assert p['k'] == sum(sol[j] for j in S1)
                                    if not feasible_srg(p):
                                        continue
                                    nj = ','.join(f'{j}:{sol[j]}' for j in sorted(S))
                                    print(f"{v}\t{k}\t{lam}\t{b}\t{name}\t{set(S1)}\t{set(S2)}\t{nj}\t"
                                          f"({p['v']},{p['k']},{p['lam']},{p['mu']})\t{p['r']}^{p['f']}\t{p['s']}^{p['g']}",
                                          flush=True)
                lam += lam0


if __name__ == '__main__':
    a = [int(x) for x in sys.argv[1:]]
    main(*a)
