"""The clipped weights omega and the U_7 valuation functions pi^(1) of Section 4."""


def omega(eps, beta, m):
    """Clipped weights omega_beta^(eps)(m)."""
    if eps == 1 and beta == 0:
        return 0 if m <= 5 else (7 * m - 28) // 9
    if eps == 1 and beta == 1:
        return 0 if m <= 3 else (7 * m - 14) // 9
    if eps == 0 and beta == 0:
        return 0 if m <= 2 else (7 * m - 16) // 9
    if eps == 0 and beta == 1:
        return 0 if m <= 1 else (7 * m - 5) // 9
    raise ValueError


def pi1(beta, gamma, m, r):
    """pi^(1)_{beta gamma}(m, r) as quoted from Banerjee-Smoot [Theorem 3.1 and Appendix]."""
    if (beta, gamma) == (0, 0):
        if m <= 3 and r >= 9:
            return (7 * r + 2) // 9
        return max(0, (7 * r - m) // 9)
    if (beta, gamma) == (0, 1):
        return max(0, (7 * r - m + 16) // 9)
    if (beta, gamma) == (1, 0):
        if m <= 1 and r >= 11:
            return (7 * r + 2) // 9
        if m == 0 and 1 <= r <= 10:
            return (7 * r - 3) // 9
        return max(0, (7 * r - m - 2) // 9)
    if (beta, gamma) == (1, 1):
        if m <= 1 and r >= 7:
            return (7 * r + 4) // 9 + 1
        if m == 0:
            return (7 * r + 2) // 9 + 1
        return max(0, (7 * r - m + 3) // 9 + 1)
    raise ValueError
