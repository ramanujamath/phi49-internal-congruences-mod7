"""Exact q-series arithmetic for the level-14 / level-98 objects of the paper.

Series are Python lists of integers (or Fractions) [c_0, c_1, ..., c_N], truncated at q^N.
"""

from fractions import Fraction
from functools import lru_cache


def mul(a, b, N):
    out = [0] * (N + 1)
    for i, ai in enumerate(a[:N + 1]):
        if ai:
            lim = N - i
            for j, bj in enumerate(b[:lim + 1]):
                if bj:
                    out[i + j] += ai * bj
    return out


def add(a, b, ca=1, cb=1):
    n = max(len(a), len(b))
    return [ca * (a[i] if i < len(a) else 0) + cb * (b[i] if i < len(b) else 0) for i in range(n)]


def scal(a, c):
    return [c * x for x in a]


def sigma1(n):
    return sum(d for d in range(1, n + 1) if n % d == 0)


def eta_product(exps, N):
    """prod_d (q^d; q^d)_inf^{e_d} as an exact integer series to q^N (log-derivative recurrence)."""
    b = [0] * (N + 1)
    for k in range(1, N + 1):
        s = 0
        for d, e in exps.items():
            if k % d == 0:
                s += e * d * sigma1(k // d)
        b[k] = -s
    p = [0] * (N + 1)
    p[0] = 1
    for n in range(1, N + 1):
        s = 0
        for k in range(1, n + 1):
            if b[k]:
                s += b[k] * p[n - k]
        assert s % n == 0
        p[n] = s // n
    return p


def shift(a, k, N):
    """q^k * a."""
    return ([0] * k + a)[:N + 1]


def U(a, m, N=None):
    """U_m: coefficients a_{m n}."""
    out = a[::m]
    return out if N is None else out[:N + 1]


def inverse(a, N):
    """1/a for a with constant term 1."""
    assert a[0] == 1
    out = [0] * (N + 1)
    out[0] = 1
    for n in range(1, N + 1):
        s = 0
        for k in range(1, min(n, len(a) - 1) + 1):
            if a[k]:
                s += a[k] * out[n - k]
        out[n] = -s
    return out


def phi_minus(N, k=1):
    """phi(-q^k) = sum_{n in Z} (-1)^n q^{k n^2}."""
    out = [0] * (N + 1)
    out[0] = 1
    n = 1
    while k * n * n <= N:
        out[k * n * n] += 2 * (-1) ** n
        n += 1
    return out


def psi(N, k=1):
    """psi(q^k) = sum_{n>=0} q^{k n(n+1)/2}."""
    out = [0] * (N + 1)
    n = 0
    while k * n * (n + 1) // 2 <= N:
        out[k * n * (n + 1) // 2] += 1
        n += 1
    return out


def Phi49(N):
    return mul(phi_minus(N, 49), inverse(phi_minus(N), N), N)


def Psi49(N):
    return mul(psi(N, 49), inverse(psi(N), N), N)


class Coords:
    """x, y, z on X_0(14) as exact series to q^N, with powers cached."""

    def __init__(self, N):
        self.N = N
        z = eta_product({2: 7, 7: 1, 1: -7, 14: -1}, N)
        y0 = eta_product({2: 4, 7: 8, 1: -8, 14: -4}, N)
        assert z[0] == 1 and y0[0] == 1
        assert all(c % 7 == 0 for c in z[1:]) and all(c % 8 == 0 for c in y0[1:])
        self.z = z
        self.x = [0] + [c // 7 for c in z[1:]]
        self.y = [0] + [c // 8 for c in y0[1:]]
        self._xp = {0: [1] + [0] * N, 1: self.x}

    def xpow(self, m):
        if m not in self._xp:
            self._xp[m] = mul(self.xpow(m - 1), self.x, self.N)
        return self._xp[m]

    def basis(self, D):
        """Ordered basis of L(D[0]): 1, x, ..., x^{floor(D/2)}, y, yx, ..., y x^{floor((D-3)/2)}."""
        out = [("x", m) for m in range(0, D // 2 + 1)] + [("y", m) for m in range(0, (D - 3) // 2 + 1)]
        return out

    def series(self, label):
        kind, m = label
        if kind == "x":
            return self.xpow(m)
        return mul(self.y, self.xpow(m), self.N)

    def evaluate(self, A, B, N=None):
        """Series of A(x) + y B(x) (A, B coefficient lists)."""
        N = self.N if N is None else N
        out = [0] * (N + 1)
        for m, c in enumerate(A):
            if c:
                s = self.xpow(m)
                for i in range(N + 1):
                    out[i] += c * s[i]
        yB = [0] * (N + 1)
        for m, c in enumerate(B):
            if c:
                s = self.xpow(m)
                for i in range(N + 1):
                    yB[i] += c * s[i]
        yB = mul(self.y, yB, N)
        return [out[i] + yB[i] for i in range(N + 1)]


def solve_in_basis(target, coords, D, extra=6):
    """Exact solve target = A(x) + y B(x) in L(D[0]) using q^0..q^{D+extra}, fraction-free.

    Returns (A, B) as lists of Fractions; checks all used rows.
    """
    labels = coords.basis(D)
    cols = [coords.series(l) for l in labels]
    nrows = D + 1 + extra
    M = [[cols[j][i] for j in range(len(cols))] + [target[i]] for i in range(nrows)]
    sol = rational_solve(M, len(cols))
    A = [Fraction(0)] * (D // 2 + 1)
    B = [Fraction(0)] * ((D - 3) // 2 + 1)
    for (kind, m), v in zip(labels, sol):
        (A if kind == "x" else B)[m] = v
    return A, B


def rational_solve(M, ncols):
    """Solve an overdetermined consistent system (augmented integer matrix) exactly.

    Fraction-free Gauss-Jordan with row pivoting; raises if inconsistent or singular.
    """
    M = [row[:] for row in M]
    nrows = len(M)
    piv_cols = []
    r = 0
    for c in range(ncols):
        p = next((i for i in range(r, nrows) if M[i][c] != 0), None)
        if p is None:
            raise ValueError("singular")
        M[r], M[p] = M[p], M[r]
        pr = M[r]
        pv = pr[c]
        for i in range(nrows):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                row = M[i]
                M[i] = [pv * row[k] - f * pr[k] for k in range(len(row))]
        # keep numbers small: divide each row by its content
        from math import gcd
        for i in range(nrows):
            g = 0
            for v in M[i]:
                g = gcd(g, v)
                if g == 1:
                    break
            if g > 1:
                M[i] = [v // g for v in M[i]]
        piv_cols.append(c)
        r += 1
    for i in range(r, nrows):
        assert M[i][-1] == 0, "inconsistent system"
    return [Fraction(M[i][-1], M[i][i]) for i in range(ncols)]


def v7(fr):
    fr = Fraction(fr)
    if fr == 0:
        return None
    v = 0
    a, b = fr.numerator, fr.denominator
    while a % 7 == 0:
        a //= 7; v += 1
    while b % 7 == 0:
        b //= 7; v -= 1
    return v
