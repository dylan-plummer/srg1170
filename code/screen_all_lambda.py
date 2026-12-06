"""Degree-2 harmonic screen of 4-(v,k,lambda) designs for ALL lambda (exact, standard library).

The level sets of h_gamma depend only on (v, k): gamma = c = (k-1)^2/(v-2), or gamma = c - s2/s1 where s2/s1 does not
depend on lambda.  For a candidate split S = S1 u S2 (|S| >= 3) the five design equations
    sum_{j in S} C(j,i) n_j = C(k,i) (lambda rho_i - 1),   rho_i = C(v-i,4-i)/C(k-i,4-i),  i = 0..4,
are linear in the unknowns (n_j, lambda); they determine lambda (or leave a one-parameter family, reported).
Kept: lambda a positive multiple of the admissibility modulus, lambda <= C(v-4,k-4) (simple design possible),
all n_j positive integers, srg parameters integral.

usage: python screen_all_lambda.py VMAX
"""
import sys
from fractions import Fraction as Fr
from math import comb
from harmonic import variants, srg_from_classes, feasible_srg
from screen_params import min_lambda, level_sets, subsets_nonempty
from screen_general import solve


def main(VMAX):
    print('v\tk\tlambda\tb\tvariant\tS1\tS2\tn_j\tsrg\tr,s')
    for v in range(8, VMAX + 1):
        for k in range(4, v // 2 + 1):
            rho = [Fr(comb(v - i, 4 - i), comb(k - i, 4 - i)) for i in range(5)]
            lam0 = min_lambda(v, k)
            _, vs = variants(v, k, lam0)            # level sets do not depend on lambda
            lo, hi = max(0, 2 * k - v), k - 1
            for name, cp, _, _, _ in vs:
                lv = level_sets(cp, lo, hi)
                for i1 in range(len(lv)):
                    for i2 in range(i1 + 1, len(lv)):
                        for X in subsets_nonempty(lv[i1]):
                            for Y in subsets_nonempty(lv[i2]):
                                S = sorted(X + Y)
                                if len(S) < 3:
                                    continue
                                rows = [[Fr(comb(j, i)) for j in S] + [-comb(k, i) * rho[i], Fr(-comb(k, i))]
                                        for i in range(5)]
                                sol = solve(rows, len(S) + 1)
                                if sol == 'under':
                                    print(f'# {v} {k} {name} S={S}: lambda not determined', flush=True)
                                    continue
                                if sol is None:
                                    continue
                                *nj, lam = sol
                                if lam <= 0 or lam.denominator != 1 or lam % lam0 or lam > comb(v - 4, k - 4):
                                    continue
                                if any(x.denominator != 1 or x <= 0 for x in nj):
                                    continue
                                lam = int(lam)
                                d, vs2 = variants(v, k, lam)
                                (nm, cp2, kap, s, m), = [t for t in vs2 if t[0] == name]
                                n = dict(zip(S, nj))
                                S1, S2 = X, Y
                                p = srg_from_classes(d['b'], k, cp2, kap, s, m, S1, S2)
                                assert p['k'] == sum(n[j] for j in S1)
                                if p['k'] > (d['b'] - 1) / 2:
                                    S1, S2 = Y, X
                                    p = srg_from_classes(d['b'], k, cp2, kap, s, m, S1, S2)
                                if not feasible_srg(p):
                                    continue
                                print(f"{v}\t{k}\t{lam}\t{d['b']}\t{name}\t{set(S1)}\t{set(S2)}\t"
                                      f"{','.join(f'{j}:{n[j]}' for j in S)}\t({p['v']},{p['k']},{p['lam']},{p['mu']})\t"
                                      f"{p['r']},{p['s']}", flush=True)


if __name__ == '__main__':
    main(int(sys.argv[1]))
