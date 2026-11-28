"""Exact checks of the finite identities in Sections 2-5 and 8 of the paper.

All arithmetic is exact (Python integers and Fractions). Each identity between modular
functions with a bounded pole at [0] is certified by the divisor-degree argument of the
paper once enough q-coefficients agree; we check many more coefficients than needed.

  * Prop. 2.1 (elliptic relation) and its two rearrangements; identity (1) for r_L;
  * 1 + 8y = (phi(-q^7)/phi(-q))^4, and the Amdeberhan-Merca formula for 1 + 7x (Section 7);
  * cusp values x(C) = y(C) = -1/8 are consistent with Prop. 2.1 (triple root at X = 0);
  * Lemma 5.1: U_7 F = 1 + 176x + 1792x^2 + 3584x^3 - 112y - 896xy, and the 8 printed coefficients;
  * Lemma 5.3: the exact decomposition of E_1 in L(42[0]), its 7-adic valuation vectors,
    the mod-49 certificate, E_1(C) = 0, and that z*E_1 satisfies the clipped weights;
  * Lemma 8.1: T(J) in L(42[0]) with the printed valuations, and T(J)(C) = 0;
  * Lemma 8.2: G_1 = 6J + R_1^*, R_1^* in W_1^(1), R_1^*(C) = 0;
  * (12)-(13): H_0 in L(28[0]) with the printed valuations, H_0 = h (mod 7), H_0(C) = 0;
  * the cusp values h(C) = -7/32, H_1(C) = 0, r_L(C) = -55/512, J(C) = 0.

Usage: python3 check_identities.py
"""

from fractions import Fraction as Fr

from qseries import Coords, Phi49, U, mul, phi_minus, inverse, solve_in_basis, v7
from weights import omega

XC = YC = Fr(-1, 8)


def poly_at_C(A, B):
    return sum(Fr(c) * XC ** m for m, c in enumerate(A)) + YC * sum(Fr(c) * XC ** m for m, c in enumerate(B))


def vals(lst):
    return [v7(c) for c in lst if c != 0]


def check_weights(A, B, eps):
    """Coefficient valuations dominate the clipped weights omega^(eps)."""
    for m, c in enumerate(A):
        if m >= 1 and c != 0:
            assert v7(c) >= omega(eps, 0, m), (eps, "x", m, v7(c))
    for m, c in enumerate(B):
        if c != 0:
            assert v7(c) >= omega(eps, 1, m), (eps, "y", m, v7(c))


def times_z(A, B):
    """Coefficients of z * (A + yB) with z = 1 + 7x."""
    A2 = [Fr(0)] * (len(A) + 1)
    B2 = [Fr(0)] * (len(B) + 1)
    for m, c in enumerate(A):
        A2[m] += c; A2[m + 1] += 7 * c
    for m, c in enumerate(B):
        B2[m] += c; B2[m + 1] += 7 * c
    return A2, B2


def main():
    N = 430
    c = Coords(N)
    x, y = c.x, c.y
    x2, x3 = c.xpow(2), c.xpow(3)
    yy = mul(y, y, N)
    xy = mul(x, y, N)
    # Prop 2.1: 7y^2 + (1-5x)y = x + 3x^2 + 8x^3
    lhs = [7 * yy[i] + y[i] - 5 * xy[i] for i in range(N + 1)]
    rhs = [x[i] + 3 * x2[i] + 8 * x3[i] for i in range(N + 1)]
    assert lhs == rhs
    # rearrangements (polynomial identities)
    # with X = 1+8x, T = 1+8y: 7T^2 - (5X+1)T - X^3 = 0 ; Y = 14T - (5X+1): Y^2 = (7X+1)(4X^2+3X+1)
    # check as polynomials in two variables via random rational points satisfying nothing: use identity
    # 64*[7y^2+(1-5x)y-x-3x^2-8x^3] = -(7T^2-(5X+1)T-X^3)   (verified symbolically below)
    import random
    rng = random.Random(0)
    for _ in range(50):
        xx, yv = Fr(rng.randint(-99, 99), rng.randint(1, 50)), Fr(rng.randint(-99, 99), rng.randint(1, 50))
        X, T = 1 + 8 * xx, 1 + 8 * yv
        e1 = 7 * yv ** 2 + (1 - 5 * xx) * yv - xx - 3 * xx ** 2 - 8 * xx ** 3
        e2 = 7 * T ** 2 - (5 * X + 1) * T - X ** 3
        assert e2 == 64 * e1
        Yv = 14 * T - (5 * X + 1)
        assert Yv ** 2 - (7 * X + 1) * (4 * X ** 2 + 3 * X + 1) == 28 * e2
    # (1): r_L = (x + 3x^2 + x^3 + 6y + 5xy)/7 = y^2 + y - x^3
    num = [x[i] + 3 * x2[i] + x3[i] + 6 * y[i] + 5 * xy[i] for i in range(N + 1)]
    assert all(v % 7 == 0 for v in num)
    rL = [v // 7 for v in num]
    assert rL == [yy[i] + y[i] - x3[i] for i in range(N + 1)]
    # 1 + 8y = (phi(-q^7)/phi(-q))^4
    ratio = mul(phi_minus(N, 7), inverse(phi_minus(N), N), N)
    r4 = mul(mul(ratio, ratio, N), mul(ratio, ratio, N), N)
    assert r4 == [1] + [8 * v for v in y[1:]]
    # Amdeberhan-Merca identity used in Section 7
    from qseries import eta_product, shift
    t1 = shift(eta_product({7: 4, 1: -4}, N), 1, N)
    t2 = shift(eta_product({14: 7, 1: -3, 2: -1, 7: -3}, N), 3, N)
    assert x == [t1[i] - t2[i] for i in range(N + 1)]
    # cusp values: X = 1+8x = 0 is a triple root of 7T^2-(5X+1)T-X^3 at T = 0
    assert 7 * YC ** 2 + (1 - 5 * XC) * YC - XC - 3 * XC ** 2 - 8 * XC ** 3 == 0
    print("Prop. 2.1, its rearrangements, identity (1), 1+8y = (phi(-q^7)/phi(-q))^4 and the "
          "Amdeberhan-Merca formula for x hold "
          f"through q^{N}; x = y = -1/8 lies on the curve.")

    # Lemma 5.1
    F = Phi49(49 * 61)
    U7F = U(F, 7)
    claimed = [1 + 176 * x[i] * 0 for i in range(1)]
    poly = [ (1 if i == 0 else 0) + 176 * x[i] + 1792 * x2[i] + 3584 * x3[i] - 112 * y[i] - 896 * xy[i]
             for i in range(N + 1)]
    assert U7F[:len(poly)] == poly[:len(U7F)]
    assert U7F[:8] == [1, 64, 1040, 9904, 69568, 398640, 1967696, 8652400]
    print(f"Lemma 5.1: U_7 F equals the stated polynomial through q^{min(len(U7F), N + 1) - 1}; "
          "the printed coefficients check.")

    # Lemma 5.3: E1 = (U_7^2 F - U_7 F)/7 in L(42[0])
    U49F = U(F, 49)
    E1 = [(U49F[i] - U7F[i]) for i in range(61)]
    assert all(v % 7 == 0 for v in E1)
    E1 = [v // 7 for v in E1]
    A, B = solve_in_basis(E1, c, 42, extra=18)
    assert all(a.denominator == 1 for a in A + B)
    assert len(A) - 1 == 21 and len(B) - 1 == 19 and A[21] != 0 and B[19] != 0 and A[0] == 0
    vA = [v7(a) for a in A[1:]]
    vB = [v7(b) for b in B]
    assert vA == [1, 0, 0, 2, 3, 4, 4, 5, 6, 7, 8, 9, 10, 11, 11, 12, 13, 15, 16, 17, 17], vA
    assert vB == [0, 0, 2, 3, 4, 6, 5, 6, 7, 8, 9, 10, 11, 11, 12, 13, 14, 17, 18, 18], vB
    check_weights(A, B, 1)
    check_weights(*times_z(A, B), 1)
    mod49 = ([int(a) % 49 for a in A[:4]], [int(b) % 49 for b in B[:2]])
    assert mod49 == ([0, 42, 27, 13], [30, 30]) and all(int(a) % 49 == 0 for a in A[4:]) \
        and all(int(b) % 49 == 0 for b in B[2:])
    assert poly_at_C(A, B) == 0
    # the full series reproduces all 61 computed coefficients
    assert c.evaluate(A, B, 60) == E1
    print("Lemma 5.3: E_1 = A(x) + yB(x), deg A = 21, deg B = 19; valuation vectors as printed; "
          "z E_1 meets the clipped weights; E_1 = 42x+27x^2+13x^3+30y+30xy (mod 49); E_1(C) = 0.")

    # Section 8 objects
    h_at_C = XC + 2 * XC ** 2 + YC
    assert h_at_C == Fr(-7, 32)
    H1A = [Fr(0), Fr(-3, 4), Fr(2)]
    H1B = [Fr(1)]
    assert poly_at_C(H1A, H1B) == 0
    rLC = YC ** 2 + YC - XC ** 3
    assert rLC == Fr(-55, 512)
    # J = r_L - (55/64) x as a polynomial: r_L = (x + 3x^2 + x^3 + 6y + 5xy)/7
    JA = [Fr(0), Fr(1, 7) - Fr(55, 64), Fr(3, 7), Fr(1, 7)]
    JB = [Fr(6, 7), Fr(5, 7)]
    assert poly_at_C(JA, JB) == 0
    # series of J (exact rationals)
    Jser = [Fr(rL[i]) - Fr(55, 64) * x[i] for i in range(N + 1)]
    UJ = [Jser[7 * i] / 7 for i in range(61)]
    den = 1
    for v in UJ:
        den = den * v.denominator // __import__("math").gcd(den, v.denominator)
    TA, TB = solve_in_basis([int(v * den) for v in UJ], c, 42, extra=18)
    TA = [a / den for a in TA]; TB = [b / den for b in TB]
    vTA = [v7(a) for a in TA[1:] if a != 0]
    vTB = [v7(b) for b in TB if b != 0]
    assert vTA == [0, 0, 0, 1, 2, 3, 3, 4, 5, 6, 6, 7, 8, 9, 9, 10, 11, 13, 14, 15, 15], vTA
    assert vTB == [0, 0, 1, 2, 3, 3, 4, 5, 6, 6, 7, 8, 9, 9, 10, 11, 12, 15, 16, 16], vTB
    check_weights(TA, TB, 0)
    assert TA[0] == 0 and poly_at_C(TA, TB) == 0
    print("Lemma 8.1: T(J) in L(42[0]) with the printed valuations; meets the omega^(0) weights; T(J)(C) = 0.")
    # Lemma 8.2: G1 = (E1 - H1)/7 = 6J + R1*
    G1A = [(Fr(A[m]) - (H1A[m] if m < len(H1A) else 0)) / 7 for m in range(len(A))]
    G1B = [(Fr(B[m]) - (H1B[m] if m < len(H1B) else 0)) / 7 for m in range(len(B))]
    RA = [G1A[m] - 6 * (JA[m] if m < len(JA) else 0) for m in range(len(G1A))]
    RB = [G1B[m] - 6 * (JB[m] if m < len(JB) else 0) for m in range(len(G1B))]
    check_weights(RA, RB, 1)
    assert poly_at_C(RA, RB) == 0
    print("Lemma 8.2: R_1^* = G_1 - 6J lies in W_1^(1) and vanishes at C.")
    # H0 = U_7 H1 / 35 in L(28[0])
    H1ser = [Fr(-3, 4) * x[i] + 2 * x2[i] + y[i] for i in range(N + 1)]
    UH = [H1ser[7 * i] / 35 for i in range(61)]
    den = 1
    for v in UH:
        den = den * v.denominator // __import__("math").gcd(den, v.denominator)
    HA, HB = solve_in_basis([int(v * den) for v in UH], c, 28, extra=32)
    HA = [a / den for a in HA]; HB = [b / den for b in HB]
    assert len([a for a in HA]) - 1 <= 14 and len(HB) - 1 <= 12
    vHA = [v7(a) for a in HA[1:] if a != 0]
    vHB = [v7(b) for b in HB if b != 0]
    assert vHA == [0, 0, 1, 1, 2, 3, 4, 4, 5, 6, 8, 9, 10, 10], vHA
    assert vHB == [0, 1, 1, 2, 3, 4, 4, 5, 6, 7, 10, 11, 11], vHB
    check_weights(HA, HB, 0)
    assert HA[0] == 0 and poly_at_C(HA, HB) == 0
    red = lambda fr: (fr.numerator * pow(fr.denominator, -1, 7)) % 7
    assert [red(a) for a in HA[1:3]] == [1, 2] and red(HB[0]) == 1
    assert all(red(a) == 0 for a in HA[3:]) and all(red(b) == 0 for b in HB[1:])
    print("(12)-(13): H_0 in L(28[0]) with the printed valuations; H_0 = x + 2x^2 + y (mod 7); H_0(C) = 0.")
    print("Cusp values: h(C) = -7/32, H_1(C) = 0, r_L(C) = -55/512, J(C) = 0.")
    return c, HA, HB


if __name__ == "__main__":
    main()
