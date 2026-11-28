"""Direct numerical checks of the main theorems, and the Sturm certificate of Section 7.

Coefficients of Phi_49 = prod_{49 not | m} (1+q^m)/(1-q^m) and of
Psi_49 = psi(q^49)/psi(q) = (q;q)(q^98;q^98)^2 / ((q^2;q^2)^2 (q^49;q^49)) are computed
modulo 7^8 up to q^N with N = 7^6 (numpy, exact modular arithmetic). We check:
  * Theorem 1.1 for r = 1..4 and every n with 7^{r+1} n <= N;
  * Theorem 1.2 (shifted Psi_49 family) for r = 1..4;
  * Theorem 1.3: the normalized differences E_r = 5^{r-1} h (mod 7), coefficientwise, r = 1..4;
  * Corollary 1.4 (extra power of 7 on n = 0, 3, 5, 6 mod 7) and Corollary 1.5 (exact valuation r);
  * Section 7: congruences (6), (7), H = h (mod 7) and the twist congruence H (x) chi_7 = H (mod 7)
    through the Sturm bound q^336; the Sturm bound (24/12)[SL_2(Z):Gamma_0(98)] = 336;
    the first 15 coefficients of h mod 7.

Usage: python3 check_congruences.py
"""

import numpy as np

from qseries import Coords, eta_product, mul

MOD = 7 ** 8
N = 7 ** 6


def eta_mod(exps, N, mod=MOD):
    """prod_d (q^d;q^d)^{e_d} modulo mod, by in-place factor multiplication."""
    a = np.zeros(N + 1, dtype=np.int64)
    a[0] = 1
    for d, e in exps.items():
        for m in range(d, N + 1, d):
            for _ in range(abs(e)):
                if e > 0:   # multiply by (1 - q^m)
                    a[m:] = (a[m:] - a[:-m]) % mod
                else:       # divide by (1 - q^m): a[k] += a[k-m], ascending, in chunks of m
                    for j in range(m, N + 1, m):
                        L = min(m, N + 1 - j)
                        a[j:j + L] = (a[j:j + L] + a[j - m:j - m + L]) % mod
    return a


def phi49_mod(N, mod=MOD):
    a = np.zeros(N + 1, dtype=np.int64)
    a[0] = 1
    for m in range(1, N + 1):
        if m % 49 == 0:
            continue
        a[m:] = (a[m:] + a[:-m]) % mod          # times (1 + q^m)
        for j in range(m, N + 1, m):            # divided by (1 - q^m)
            L = min(m, N + 1 - j)
            a[j:j + L] = (a[j:j + L] + a[j - m:j - m + L]) % mod
    return a


def v7(n, cap=20):
    n = int(n) % MOD
    if n == 0:
        return cap
    v = 0
    while n % 7 == 0:
        n //= 7; v += 1
    return v


def main():
    phi = phi49_mod(N)
    psi = eta_mod({1: 1, 98: 2, 2: -2, 49: -1}, N)
    # exact cross-check of the first terms
    from qseries import Phi49, Psi49
    assert [int(v) for v in phi[:500]] == [v % MOD for v in Phi49(499)]
    assert [int(v) for v in psi[:500]] == [v % MOD for v in Psi49(499)]
    c = Coords(N // 49)
    h = [c.x[i] + 2 * c.xpow(2)[i] + c.y[i] for i in range(N // 49 + 1)]
    assert [v % 7 for v in h[:15]] == [0, 2, 4, 0, 1, 0, 0, 0, 2, 4, 0, 2, 0, 0, 0]
    total = 0
    for r in range(1, 5):
        M = 7 ** r
        nmax = N // 7 ** (r + 1)
        for n in range(0, nmax + 1):
            d = int(phi[7 ** (r + 1) * n] - phi[7 ** r * n]) % MOD
            assert d % M == 0, ("Thm 1.1", r, n)
            Er = (d // M) % 7
            assert Er == (pow(5, r - 1, 7) * h[n]) % 7, ("Thm 1.3", r, n)
            if n % 7 in (0, 3, 5, 6):
                assert d % (7 * M) == 0, ("Cor 1.4", r, n)
            total += 1
        # Cor 1.5
        d1 = int(phi[7 ** (r + 1)] - phi[7 ** r]) % MOD
        assert v7(d1) == r
        # Thm 1.2
        for n in range(0, nmax):
            i1 = 7 ** (r + 1) * n + 7 ** (r + 1) - 6
            i0 = 7 ** r * n + 7 ** r - 6
            if i1 <= N:
                assert (int(psi[i1]) - int(psi[i0])) % M == 0, ("Thm 1.2", r, n)
    print(f"Theorems 1.1 and 1.3, Corollaries 1.4 and 1.5: checked for r = 1..4 ({total} pairs, "
          f"coefficients up to q^{N}); Theorem 1.2 likewise.")
    # Section 7
    L = 337
    D1 = [0] + eta_product({1: 24}, L)[:L]           # Delta = q (q;q)^24
    D2 = [0, 0] + eta_product({2: 24}, L)[:L - 1]    # Delta(2 tau) = q^2 (q^2;q^2)^24
    D1, D2 = D1[:L + 1], D2[:L + 1]
    sig5 = lambda n: sum(d ** 5 for d in range(1, n + 1) if n % d == 0)
    E6 = [1] + [-504 * sig5(n) for n in range(1, L + 1)]
    # Delta2^2/Delta and Delta^2/Delta2 as eta quotients
    A = [0, 0, 0] + eta_product({2: 48, 1: -24}, L)[:L - 2]   # q^3 (q^2;q^2)^48/(q;q)^24
    Bq = eta_product({1: 48, 2: -24}, L)                       # (q;q)^48/(q^2;q^2)^24
    A, Bq = A[:L + 1], Bq[:L + 1]
    assert mul(A, D1, L) == mul(D2, D2, L) and mul(Bq, D2, L) == mul(D1, D1, L)
    xs = Coords(L)
    x7 = [(D1[i] - A[i]) % 7 for i in range(L + 1)]
    assert x7 == [v % 7 for v in xs.x], "(6)"
    y7 = [(Bq[i] - (1 if i == 0 else 0)) % 7 for i in range(L + 1)]
    assert y7 == [v % 7 for v in xs.y], "(7)"
    w = [D1[i] - A[i] for i in range(L + 1)]
    w2 = mul(w, w, L)
    E62 = mul(E6, E6, L)
    E64 = mul(E62, E62, L)
    inner = [w[i] + Bq[i] for i in range(L + 1)]
    H = [2 * w2[i] + mul(E62, inner, L)[i] - E64[i] for i in range(L + 1)]
    hh = [xs.x[i] + 2 * xs.xpow(2)[i] + xs.y[i] for i in range(L + 1)]
    assert all((H[i] - hh[i]) % 7 == 0 for i in range(L + 1)), "(9)"
    chi = lambda n: 0 if n % 7 == 0 else (1 if n % 7 in (1, 2, 4) else -1)
    assert all((chi(n) * H[n] - H[n]) % 7 == 0 for n in range(L + 1)), "(10)"
    index98 = 98 * 3 // 2 * 8 // 7
    assert index98 == 168 and 24 * index98 // 12 == 336
    assert all(hh[n] % 7 == 0 for n in range(L + 1) if n % 7 in (0, 3, 5, 6))
    print("Section 7: (6), (7), H = h (mod 7) and H (x) chi_7 = H (mod 7) hold through q^336 = "
          "the Sturm bound (24/12)*168; h vanishes mod 7 on n = 0, 3, 5, 6 (mod 7).")


if __name__ == "__main__":
    main()
