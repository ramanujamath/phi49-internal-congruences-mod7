"""Section 6: the Atkin-Lehner transfer.

  * the matrix factorizations of V tau, 2V tau, 49V tau, 98V tau and of d V tau for d = 1, 2, 7, 14,
    and the eta-multiplier phase exponents (a+d)/(12c) - s(d,c) - 1/4 computed with exact
    Dedekind sums (they match the printed values);
  * the commutation of V with U_7: A_j V = gamma_j V A_k with gamma_j in Gamma_0(98), for j = 0..6;
  * numerically (double precision, at points with Im(tau), Im(V tau) about 0.014):
      (3)  Phi_49(V tau) = q^6 Psi_49(tau),
      (4)  z(V tau) = 1/(8 z(tau)),
      (5)  1 + 8 y(V tau) = q^3 (psi(q^7)/psi(q))^4.

Usage: python3 check_atkin_lehner.py
"""

import cmath
import math
from fractions import Fraction as Fr

V = ((2, 1), (98, 50))


def matmul(A, B):
    return ((A[0][0] * B[0][0] + A[0][1] * B[1][0], A[0][0] * B[0][1] + A[0][1] * B[1][1]),
            (A[1][0] * B[0][0] + A[1][1] * B[1][0], A[1][0] * B[0][1] + A[1][1] * B[1][1]))


def mob(M, t):
    return (M[0][0] * t + M[0][1]) / (M[1][0] * t + M[1][1])


def dedekind_sum(d, c):
    s = Fr(0)
    for k in range(1, c):
        x = Fr(k, c)
        y = Fr(d * k % c, c)
        if y != 0:
            s += (x - Fr(1, 2)) * (y - Fr(1, 2))
    return s


def phase(M):
    (a, b), (c, d) = M
    return Fr(a + d, 12 * c) - dedekind_sum(d, c) - Fr(1, 4)


def qexp(t):
    return cmath.exp(2j * math.pi * t)


def theta_phi(t, k=1):
    """phi(-q^k) = sum (-1)^n q^{k n^2}."""
    q = qexp(k * t)
    s = 1
    n = 1
    while True:
        term = 2 * (-1) ** n * q ** (n * n)
        s += term
        if abs(term) < 1e-18 and n > 3:
            return s
        n += 1


def theta_psi(t, k=1):
    q = qexp(k * t)
    s = 0
    n = 0
    while True:
        term = q ** (n * (n + 1) // 2)
        s += term
        if abs(term) < 1e-18 and n > 3:
            return s
        n += 1


def poch(t, d):
    """(q^d; q^d)_inf at q = e^{2 pi i t}."""
    q = qexp(d * t)
    p = 1
    n = 1
    while True:
        qn = q ** n
        p *= 1 - qn
        if abs(qn) < 1e-18:
            return p
        n += 1


def zfun(t):
    return poch(t, 2) ** 7 * poch(t, 7) / (poch(t, 1) ** 7 * poch(t, 14))


def main():
    # factorizations
    for M, scale, inner in [(((1, 0), (49, 1)), 1, (2, 1)), (((2, 1), (49, 25)), 2, (1, 0)),
                            (((1, 0), (1, 1)), 49, (98, 49)), (((2, 7), (1, 4)), 98, (49, 21)),
                            (((1, 3), (7, 22)), 7, (14, 4)), (((2, 1), (7, 4)), 14, (7, 3))]:
        assert M[0][0] * M[1][1] - M[0][1] * M[1][0] == 1
        for t in [Fr(1, 3), Fr(-2, 7), Fr(5, 11)]:
            assert mob(M, inner[0] * t + inner[1]) == scale * mob(V, t)
    ph = [phase(M) for M in [((1, 0), (49, 1)), ((1, 0), (1, 1)), ((2, 1), (49, 25)), ((2, 7), (1, 4)),
                             ((1, 3), (7, 22)), ((2, 1), (7, 4))]]
    assert ph[0] == Fr(-49, 12) and ph[2] == -2 and ph[1] == Fr(-1, 12) and ph[3] == Fr(1, 4)
    assert ph[4] == Fr(-1, 3) and ph[5] == Fr(-1, 4)
    assert [ph[0] + Fr(1, 12), ph[2] + 0, ph[4] + Fr(4, 12), ph[5] + Fr(3, 12)] == [-4, -2, 0, 0]
    print("Matrix factorizations of dV (d = 1, 2, 7, 14, 49, 98) and the eta phase exponents "
          "-49/12, -2, -1/12, 1/4, -1/3, -1/4 check (exact Dedekind sums).")
    # commutation
    for j in range(7):
        k = (4 * j + 4) % 7
        Aj = ((1, j), (0, 7)); Ak = ((1, k), (0, 7))
        L = matmul(Aj, V)
        R = matmul(V, Ak)
        det = R[0][0] * R[1][1] - R[0][1] * R[1][0]
        Rinv = ((Fr(R[1][1], det), Fr(-R[0][1], det)), (Fr(-R[1][0], det), Fr(R[0][0], det)))
        g = matmul(L, Rinv)
        assert all(x.denominator == 1 for row in g for x in row)
        assert g[1][0] % 98 == 0 and g[0][0] * g[1][1] - g[0][1] * g[1][0] == 1
        a = 2 + 98 * j
        assert g == ((25 * a - 7 * (1 + 50 * j - a * k), Fr(-a, 2) + Fr(1 + 50 * j - a * k, 7)),
                     (14700 + 4802 * k, -293 - 98 * k))
    assert sorted((4 * j + 4) % 7 for j in range(7)) == list(range(7))
    print("Commutation: A_j V = gamma_j V A_k with gamma_j in Gamma_0(98) for all j; j -> k is a permutation; "
          "the printed gamma_j formula checks.")
    # numerical identities
    worst = 0.0
    for re in [-50 / 98, -50 / 98 + 0.003, -50 / 98 - 0.002]:
        t = complex(re, 0.0145)
        Vt = mob(V, t)
        assert Vt.imag > 0.01
        lhs = theta_phi(Vt, 49) / theta_phi(Vt)
        rhs = qexp(6 * t) * theta_psi(t, 49) / theta_psi(t)
        worst = max(worst, abs(lhs / rhs - 1))
        lz = zfun(Vt); rz = 1 / (8 * zfun(t))
        worst = max(worst, abs(lz / rz - 1))
        ly = (theta_phi(Vt, 7) / theta_phi(Vt)) ** 4
        ry = qexp(3 * t) * (theta_psi(t, 7) / theta_psi(t)) ** 4
        worst = max(worst, abs(ly / ry - 1))
    assert worst < 1e-8, worst
    print(f"(3) Phi_49(V tau) = q^6 Psi_49(tau), (4) z(V tau) = 1/(8 z(tau)), (5) 1 + 8y(V tau) = "
          f"q^3 (psi(q^7)/psi(q))^4 hold numerically (max relative error {worst:.1e}).")


if __name__ == "__main__":
    main()
