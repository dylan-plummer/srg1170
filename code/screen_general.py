"""General harmonic screen in the Johnson scheme J(v,k) (exact arithmetic, standard library only).

For a t-design X (as a set of k-subsets) and l <= t/2, the restriction of the primitive idempotent E_l of J(v,k)
to X x X is (|X|/C(v,k)) times an orthogonal projector of rank m_l = C(v,l) - C(v,l-1) (Delsarte), and these
projectors are pairwise orthogonal and annihilate the all-one vector.  Hence for every nonempty L of
{1, ..., floor(t/2)} the matrix
        G_L(B, C) = sum_{l in L} Q_l(|B n C|)
is |X| times an orthogonal projector of rank sum_{l in L} m_l, and a split of the off-diagonal intersection
numbers S into two classes on which G_L is constant gives a strongly regular graph on X.
Q_l is the Hahn polynomial (degree l in j): Q_l(j) = m_l E_{k-j}(l) / v_{k-j}, where
E_i(l) = sum_h (-1)^h C(l,h) C(k-l,i-h) C(v-k-l,i-h) is the Eberlein polynomial (the eigenvalue of the distance-i
relation on the l-th eigenspace; function eberlein(v, k, l, i) below) and v_i = C(k,i) C(v-k,i).
k runs from t (the complete design) to v/2.

The intersection distribution n_j (j in S) is forced by sum_j C(j,i) n_j = C(k,i)(lambda_i - 1), i = 0..t, where
only i <= 2e are used (e = max L) - it must be a nonnegative integer vector with full support S.

usage: python screen_general.py E VMAX BMAX     (E = 2: 4-designs, E = 3: 6-designs)
"""
import sys
from fractions import Fraction as Fr
from itertools import combinations
from math import comb, gcd


def eberlein(v, k, l, i):
    return sum((-1) ** h * comb(l, h) * comb(k - l, i - h) * comb(v - k - l, i - h) for h in range(0, i + 1))


def Q(v, k, l, j):
    i = k - j
    return Fr((comb(v, l) - (comb(v, l - 1) if l else 0)) * eberlein(v, k, l, i), comb(k, i) * comb(v - k, i))


def lambdas(v, k, lam, t):
    return [Fr(lam * comb(v - i, t - i), comb(k - i, t - i)) for i in range(t + 1)]


def min_lambda(v, k, t):
    lam = 1
    for i in range(t + 1):
        num, den = comb(v - i, t - i), comb(k - i, t - i)
        need = den // gcd(num, den)
        lam = lam * need // gcd(lam, need)
    return lam


def solve(rows, n):
    rows = [r[:] for r in rows]
    piv = []
    pr = 0
    for col in range(n):
        p = next((r for r in range(pr, len(rows)) if rows[r][col] != 0), None)
        if p is None:
            continue
        rows[pr], rows[p] = rows[p], rows[pr]
        pv = rows[pr][col]
        rows[pr] = [x / pv for x in rows[pr]]
        for r in range(len(rows)):
            if r != pr and rows[r][col] != 0:
                f = rows[r][col]
                rows[r] = [a - f * b for a, b in zip(rows[r], rows[pr])]
        piv.append(col)
        pr += 1
    if any(all(x == 0 for x in row[:n]) and row[n] != 0 for row in rows):
        return None
    if len(piv) < n:
        return 'under'
    return [rows[i][n] for i in range(n)]


def nonempty_subsets(g):
    return [c for r in range(1, len(g) + 1) for c in combinations(g, r)]


def screen(E, VMAX, BMAX):
    t = 2 * E
    out = []
    for v in range(2 * t, VMAX + 1):
        if comb(v, E) > BMAX:          # Ray-Chaudhuri-Wilson: b >= C(v, E)
            break
        for k in range(t, v // 2 + 1):
            lam0 = min_lambda(v, k, t)
            lam = lam0
            while lam * comb(v, t) <= BMAX * comb(k, t) and lam <= comb(v - t, k - t):
                L = lambdas(v, k, lam, t)
                b = L[0]
                lo, hi = max(0, 2 * k - v), k - 1
                Qv = {l: {j: Q(v, k, l, j) for j in range(lo, k + 1)} for l in range(1, E + 1)}
                for r in range(1, E + 1):
                    for Ls in combinations(range(1, E + 1), r):
                        if max(Ls) < E:
                            continue          # handled at the smaller E
                        g = {j: sum(Qv[l][j] for l in Ls) for j in range(lo, k + 1)}
                        levels = {}
                        for j in range(lo, hi + 1):
                            levels.setdefault(g[j], []).append(j)
                        lv = list(levels.values())
                        for a, c in combinations(range(len(lv)), 2):
                            for X in nonempty_subsets(lv[a]):
                                for Y in nonempty_subsets(lv[c]):
                                    S = sorted(X + Y)
                                    if len(S) < 3:
                                        continue
                                    rows = [[Fr(comb(j, i)) for j in S] + [comb(k, i) * (L[i] - 1)] for i in range(t + 1)]
                                    sol = solve(rows, len(S))
                                    if not isinstance(sol, list) or any(x.denominator != 1 or x <= 0 for x in sol):
                                        continue
                                    n = dict(zip(S, sol))
                                    # G = C(v,k) E_L|X and (E_L|X)^2 = (b/C(v,k)) E_L|X, so G^2 = b G
                                    s = b
                                    m = sum(comb(v, l) - comb(v, l - 1) for l in Ls)
                                    y1, y2, yk = g[X[0]], g[Y[0]], g[k]
                                    K1 = sum(n[j] for j in X)
                                    # G = (y1 - y2) A + y2 (J - I) + yk I, G 1 = 0
                                    th_big = (s - (yk - y2)) / (y1 - y2)
                                    th_0 = -(yk - y2) / (y1 - y2)
                                    assert (y1 - y2) * K1 + y2 * (b - 1) + yk == 0, (v, k, lam, Ls, X, Y)
                                    Kd, S1, S2 = K1, X, Y
                                    if Kd > (b - 1) / 2:
                                        Kd = b - 1 - K1
                                        th_big, th_0 = -1 - th_big, -1 - th_0
                                        S1, S2 = Y, X
                                    rr, ss = max(th_big, th_0), min(th_big, th_0)
                                    mu = Kd + rr * ss
                                    la = mu + rr + ss
                                    if any(x.denominator != 1 for x in (rr, ss, mu, la)) or mu <= 0:
                                        continue
                                    out.append((v, k, lam, int(b), '+'.join(f'E{l}' for l in Ls), set(S1), set(S2),
                                                ','.join(f'{j}:{n[j]}' for j in S),
                                                f'({b},{Kd},{la},{mu})', f'{rr},{ss}'))
                                    print(*out[-1], sep='\t', flush=True)
                lam += lam0
    return out


if __name__ == '__main__':
    E, VMAX, BMAX = (int(x) for x in sys.argv[1:4])
    print('v k lambda b projectors S1 S2 n_j srg r,s'.replace(' ', '\t'))
    screen(E, VMAX, BMAX)
