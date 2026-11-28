"""Lemma 8.3: the parity defect K = (U_7 H_0 - 35 H_1)/49 in L(196[0]).

Computes H_0 exactly (as in check_identities.py), expands it as a q-series through q^1400,
applies U_7, forms K through q^200, solves exactly for K = sum a_m x^m + y sum b_m x^m with
m <= 98 and m <= 96, and checks:
  * the solution reproduces all 201 coefficients (the divisor bound needs 197);
  * a_0 = 0 and K(C) = 0;
  * every coefficient meets the clipped weight omega^(1);
  * the full valuation lists of Table 1;
  * the cross-check: coefficients of x, x^2, y in 49 z^7 K are 196, 196, 49 (mod 343).

Usage: python3 check_parity_defect.py      (about a minute)
"""

import time
from fractions import Fraction as Fr
from math import comb, gcd

from qseries import Coords, solve_in_basis, v7
from weights import omega
import check_identities as ci

TABLE_A = [0, 0, 0, 0, 1, 2, 3, 3, 4, 5, 7, 8, 9, 9,
           10, 11, 12, 13, 14, 15, 16, 16, 17, 18, 21, 21, 22, 22,
           23, 24, 25, 27, 28, 29, 29, 30, 31, 32, 34, 35, 36, 36,
           37, 38, 39, 41, 42, 43, 43, 43, 44, 45, 47, 48, 49, 49,
           50, 51, 52, 54, 55, 56, 56, 57, 58, 59, 61, 62, 63, 63,
           64, 65, 66, 69, 70, 71, 71, 73, 74, 75, 76, 77, 78, 78,
           80, 81, 82, 83, 84, 85, 85, 86, 87, 88, 90, 91, 92, 91]
TABLE_B = [0, 0, 0, 1, 2, 3, 3, 4, 5, 6, 8, 9, 10, 10,
           11, 12, 13, 14, 15, 17, 16, 17, 18, 19, 21, 22, 23, 23,
           24, 25, 26, 28, 29, 30, 30, 31, 32, 33, 35, 36, 37, 37,
           38, 39, 40, 42, 43, 43, 43, 44, 45, 46, 48, 49, 50, 50,
           51, 52, 53, 55, 56, 58, 57, 58, 59, 60, 62, 63, 64, 64,
           65, 66, 67, 71, 74, 73, 73, 74, 75, 76, 78, 80, 79, 81,
           82, 83, 83, 84, 85, 86, 86, 87, 88, 89, 93, 93, 93]


def main():
    t0 = time.time()
    _, HA, HB = ci.main()
    print("--")
    big = Coords(1400)
    H0ser = big.evaluate(HA, HB, 1400)
    H1ser = [Fr(-3, 4) * big.x[i] + 2 * big.xpow(2)[i] + big.y[i] for i in range(1401)]
    K = [(H0ser[7 * i] - 35 * H1ser[i]) / 49 for i in range(201)]
    den = 1
    for v in K:
        den = den * v.denominator // gcd(den, v.denominator)
    small = Coords(200)
    A, B = solve_in_basis([int(v * den) for v in K], small, 196, extra=4)
    A = [a / den for a in A]; B = [b / den for b in B]
    assert len(A) == 99 and len(B) == 97 and A[0] == 0
    # reproduce all coefficients
    assert small.evaluate(A, B, 200) == K
    # cusp value
    assert ci.poly_at_C(A, B) == 0
    # weights and table
    vA = [v7(a) for a in A[1:]]
    vB = [v7(b) for b in B]
    assert all(v is not None for v in vA + vB)
    for m in range(1, 99):
        assert vA[m - 1] >= omega(1, 0, m)
    for m in range(0, 97):
        assert vB[m] >= omega(1, 1, m)
    mismatchA = [(m + 1, vA[m], TABLE_A[m]) for m in range(98) if vA[m] != TABLE_A[m]]
    mismatchB = [(m, vB[m], TABLE_B[m]) for m in range(97) if vB[m] != TABLE_B[m]]
    # cross-check 49 z^7 K mod 343
    zA = [Fr(0)] * (len(A) + 8)
    zB = [Fr(0)] * (len(B) + 8)
    for k in range(8):
        cz = comb(7, k) * 7 ** k
        for m, cA in enumerate(A):
            zA[m + k] += cz * cA
        for m, cB in enumerate(B):
            zB[m + k] += cz * cB
    red = lambda fr: (fr.numerator * pow(fr.denominator, -1, 343)) % 343
    cross = (red(49 * zA[1]), red(49 * zA[2]), red(49 * zB[0]))
    print(f"Lemma 8.3: K in L(196[0]) solved exactly ({time.time() - t0:.0f} s); reproduces q^0..q^200; "
          f"a_0 = 0; K(C) = 0; all coefficients meet omega^(1).")
    print(f"  49 z^7 K: coefficients of x, x^2, y mod 343 = {cross} (paper: (196, 196, 49))")
    if mismatchA or mismatchB:
        print(f"  Table 1 differs from the computed valuations at: a_m {mismatchA}; b_m {mismatchB}")
    else:
        print("  Table 1 matches the computed valuations exactly.")
    return mismatchA, mismatchB, cross


if __name__ == "__main__":
    main()
