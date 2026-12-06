"""Degree-2 harmonic graphs of 4-designs: exact parameter arithmetic (standard library only).

For a 4-(v,k,lambda) design with b blocks, write lambda_i for the number of blocks through an i-set, i = 0..4.
For blocks B, C meeting in j points put

    G1(j) = j - k^2/v                         (= s1 * projector of rank v-1,         s1 = lambda_1 - lambda_2)
    G2(j) = C(j,2) - c j + c k^2/(2(v-1))     (= s2 * projector of rank C(v,2)-v,    s2 = lambda_2 - 2 lambda_3 + lambda_4)

with c = (k-1)^2/(v-2), and G1 G2 = 0 (Lemma 2.1 of the note).  A graph on the blocks whose adjacency lies in
span{I, J, G1, G2} is strongly regular exactly when it is a combination of I, J and one of
    G2,  G1/s1 + G2/s2,  G1,
or when b = C(v,2) (tight case).  For the first two the adjacency is decided by the quadratic
h(j) = C(j,2) - c' j with c' = c or c' = c - s2/s1, whose level sets are the pairs {a, 2c'+1-a}.
"""
from fractions import Fraction as Fr
from math import comb


def lambdas(v, k, lam, t=4):
    """lambda_0..lambda_t as Fractions (integral iff the parameters are admissible)."""
    return [Fr(lam * comb(v - i, t - i), comb(k - i, t - i)) for i in range(t + 1)]


def harmonic_data(v, k, lam):
    L = lambdas(v, k, lam)
    b, r, l2, l3, l4 = L
    c = Fr((k - 1) ** 2, v - 2)
    s1 = r - l2
    s2 = l2 - 2 * l3 + l4
    m1, m2 = v - 1, comb(v, 2) - v
    kap2 = c * k * k / (2 * (v - 1))
    kap1 = -Fr(k * k, v)
    return dict(L=L, b=b, c=c, s1=s1, s2=s2, m1=m1, m2=m2, kap1=kap1, kap2=kap2)


def variants(v, k, lam):
    """The two quadratic variants: (name, c', kappa', scale s, rank m)."""
    d = harmonic_data(v, k, lam)
    out = [('E2', d['c'], d['kap2'], d['s2'], d['m2'])]
    if d['s1'] != 0:
        # G = (s2/s1) G1 + G2 = s2 (P1 + P2)
        a = d['s2'] / d['s1']
        out.append(('E1+E2', d['c'] - a, d['kap2'] + a * d['kap1'], d['s2'], d['m1'] + d['m2']))
    return d, out


def h(j, cp):
    return Fr(j * (j - 1), 2) - cp * j


def srg_from_classes(b, k, cp, kap, s, m, S1, S2):
    """Parameters of the graph 'intersection in S1' (S1, S2 nonempty, h constant on each)."""
    y1 = {h(j, cp) for j in S1}
    y2 = {h(j, cp) for j in S2}
    assert len(y1) == 1 and len(y2) == 1
    y1, y2 = y1.pop(), y2.pop()
    assert y1 != y2
    hk = h(k, cp)
    K = (-(y2 + kap) * b - (hk - y2)) / (y1 - y2)
    th1 = (s - (hk - y2)) / (y1 - y2)          # multiplicity m
    th0 = -(hk - y2) / (y1 - y2)               # multiplicity b - 1 - m
    r, q = max(th1, th0), min(th1, th0)
    mu = K + r * q
    la = mu + r + q
    f = m if th1 == r else b - 1 - m
    return dict(v=b, k=K, lam=la, mu=mu, r=r, s=q, f=f, g=b - 1 - f)


def intersection_distribution(v, k, lam, S):
    """Solve sum_{j in S} C(j,i) n_j = C(k,i)(lambda_i - 1), i = 0..4, exactly; None if inconsistent."""
    L = lambdas(v, k, lam)
    S = sorted(S)
    rows = [[Fr(comb(j, i)) for j in S] + [comb(k, i) * (L[i] - 1)] for i in range(5)]
    # Gaussian elimination over Q
    n = len(S)
    piv_row = 0
    piv_cols = []
    for col in range(n):
        p = next((r for r in range(piv_row, 5) if rows[r][col] != 0), None)
        if p is None:
            continue
        rows[piv_row], rows[p] = rows[p], rows[piv_row]
        pv = rows[piv_row][col]
        rows[piv_row] = [x / pv for x in rows[piv_row]]
        for r in range(5):
            if r != piv_row and rows[r][col] != 0:
                f = rows[r][col]
                rows[r] = [a - f * bb for a, bb in zip(rows[r], rows[piv_row])]
        piv_cols.append(col)
        piv_row += 1
    if any(all(x == 0 for x in row[:n]) and row[n] != 0 for row in rows):
        return None
    if len(piv_cols) < n:
        return 'underdetermined'
    sol = {S[c]: rows[i][n] for i, c in enumerate(piv_cols)}
    return sol


def feasible_srg(p):
    """Standard integrality checks for srg(v,k,lam,mu) with eigenvalues r, s and multiplicities f, g."""
    v, k, la, mu = p['v'], p['k'], p['lam'], p['mu']
    if any(x.denominator != 1 for x in (v, k, la, mu)):
        return False
    if not (0 < k < v - 1 and 0 <= la < k and 0 < mu <= k):
        return False
    if k * (k - la - 1) != (v - k - 1) * mu:
        return False
    return True
