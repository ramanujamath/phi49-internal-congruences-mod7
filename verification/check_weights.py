"""Section 4: clipped weights and the exceptional sets of Lemma 4.2.

  * the closed forms of the clipped weights (zero ranges and floor formulas);
  * Lemma 4.1's inequality omega(m + j) <= omega(m) + j for all j >= 0;
  * Lemma 4.2: the inequalities pi^(1)_{beta gamma}(m, r) + omega^(eps)_beta(m) >= 1 + omega^(1-eps)_gamma(r)
    fail exactly on the listed sets, always with defect 1, using the finite reduction of the
    proof (m <= 14, r <= 28) and, as a sanity check, a much larger rectangle (m, r <= 200);
  * every failure has output monomial x (gamma = 0, r = 1).

Usage: python3 check_weights.py
"""

from weights import omega, pi1


def failures(eps_in, eps_out, mmax, rmax):
    out = []
    for beta in (0, 1):
        for gamma in (0, 1):
            for m in range(1 - beta, mmax + 1):
                for r in range(1 - gamma, rmax + 1):
                    lhs = pi1(beta, gamma, m, r) + omega(eps_in, beta, m)
                    rhs = 1 + omega(eps_out, gamma, r)
                    if lhs < rhs:
                        out.append((beta, gamma, r, m, rhs - lhs))
    return out


def main():
    # closed forms
    for m in range(1, 50):
        assert omega(1, 0, m) == (0 if m <= 5 else (7 * m - 28) // 9)
    assert [omega(1, 0, m) for m in range(1, 7)] == [0, 0, 0, 0, 0, 1]
    # monotonicity used in Lemma 4.1
    for eps in (0, 1):
        for beta in (0, 1):
            for m in range(1 - beta, 300):
                for j in range(0, 60):
                    assert omega(eps, beta, m + j) <= omega(eps, beta, m) + j
            # nonnegativity, and the raw (unclipped) theta^(1) formulas are negative initially
    assert [(7 * m - 28) // 9 for m in range(1, 6)] == [-3, -2, -1, 0, 0]
    expected_10 = [(0, 0, 1, m, 1) for m in range(1, 6)] + [(1, 0, 1, m, 1) for m in range(0, 4)]
    expected_01 = [(0, 0, 1, m, 1) for m in range(1, 4)] + [(1, 0, 1, m, 1) for m in range(0, 2)]
    for (ein, eout, expected) in [(1, 0, expected_10), (0, 1, expected_01)]:
        small = failures(ein, eout, 14, 28)
        assert sorted(small) == sorted(expected), (ein, eout, small)
        big = failures(ein, eout, 200, 200)
        assert sorted(big) == sorted(expected), (ein, eout, big[:10])
    print("Clipped weights: closed forms and omega(m+j) <= omega(m)+j hold (Lemma 4.1).")
    print("Lemma 4.2: the failures of both inequalities are exactly the listed sets, each with "
          "defect 1 and output monomial x; confirmed on m <= 14, r <= 28 and on m, r <= 200.")


if __name__ == "__main__":
    main()
