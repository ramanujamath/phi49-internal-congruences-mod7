"""Cusp data (Sections 2, 3, 5).

  * Ligozat's formula for the order of an eta quotient prod eta(delta tau)^{r_delta} at the cusp
    1/c (c | N), measured in the local parameter of that cusp:
        ord_{1/c} = (N/24) * sum_delta gcd(c, delta)^2 r_delta / (gcd(c, N/c) c delta);
    it gives the printed orders of z, y0 on X_0(14) (cusps 1, 2, 7, 14 = [0], [1/2], [1/7], [inf])
    and of F = eta(2t)eta(49t)^2/(eta(t)^2 eta(98t)) on X_0(98);
  * the cusp values z(C) = 1/8 and y0(C) = (1 + 8y)(C) = 0 at C = [1/7], numerically, by
    evaluating at gamma(tau) with gamma = [[1,0],[7,1]] and Im(tau) large;
  * the seven points (1 + 7j)/49 all have denominator with gcd 7 with 14 (Lemma 3.1).

Usage: python3 check_cusps.py
"""

from fractions import Fraction as Fr
from math import gcd

from check_atkin_lehner import zfun, theta_phi, mob


def ligozat(N, r, c):
    return Fr(N, 24) * sum(Fr(gcd(c, d) ** 2 * e, gcd(c, N // c) * c * d) for d, e in r.items())


def main():
    z = {2: 7, 7: 1, 1: -7, 14: -1}
    y0 = {2: 4, 7: 8, 1: -8, 14: -4}
    assert [ligozat(14, z, c) for c in (1, 2, 7, 14)] == [-2, 2, 0, 0]
    assert [ligozat(14, y0, c) for c in (1, 2, 7, 14)] == [-3, 0, 3, 0]
    F = {2: 1, 49: 2, 1: -2, 98: -1}
    assert [ligozat(98, F, c) for c in (1, 2, 7, 14, 49, 98)] == [-6, 0, 0, 0, 6, 0]
    print("Eta-quotient orders: z (-2, 2, 0, 0), y0 (-3, 0, 3, 0) on X_0(14); F (-6, 0, 0, 0, 6, 0) on X_0(98).")
    g = ((1, 0), (7, 1))
    for T in [6.0, 8.0]:
        t = complex(0.1, T)
        w = mob(g, t)
        zc = zfun(w)
        y0c = (theta_phi(w, 7) / theta_phi(w)) ** 4
        assert abs(zc - 1 / 8) < 1e-6 and abs(y0c) < 1e-6, (zc, y0c)
    print("Cusp values at C = [1/7]: z(C) = 1/8 and (1 + 8y)(C) = 0 numerically, so x(C) = y(C) = -1/8.")
    assert all(gcd(49, 14) == 7 for j in range(7)) and all(gcd(1 + 7 * j, 49) == 1 for j in range(7))
    print("Lemma 3.1: the seven limit points (1+7j)/49 are cusps equivalent to [1/7] on Gamma_0(14).")


if __name__ == "__main__":
    main()
