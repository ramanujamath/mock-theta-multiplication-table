"""Verification for "Mock theta functions and the Erdos multiplication table".

Checks, in exact integer arithmetic, Theorem 1.1 and Proposition 2.1 against
the defining q-series, and the half Lerch formula in Section 6.
Usage: python3 verify_formulas.py [N]      (default N = 1500)
"""
import sys
from math import isqrt

N = int(sys.argv[1]) if len(sys.argv) > 1 else 1500


def div(a, e, s):
    """a / (1 + s q^e)"""
    a = a[:]
    for i in range(e, N + 1):
        a[i] -= s * a[i - e]
    return a


def tri(a, e):
    """a / (1 + q^e + q^(2e))"""
    a = a[:]
    for i in range(e, N + 1):
        a[i] -= a[i - e] + (a[i - 2 * e] if i >= 2 * e else 0)
    return a


def euler(a, t):
    """a * (q^t; q^t)_infinity, by the pentagonal number theorem"""
    r = [0] * (N + 1)
    k = 0
    while t * k * (3 * k - 1) // 2 <= N:
        for j in {k, -k}:
            e = t * j * (3 * j - 1) // 2
            for i in range(e, N + 1):
                r[i] += (-1) ** (j % 2) * a[i - e]
        k += 1
    return r


def series(exponent, factor, start):
    """sum_{n >= start} q^exponent(n) / (product of factors up to n)"""
    term, total, n = [1] + [0] * N, [0] * (N + 1), start
    if start == 0:
        term = factor(term, 0)
    while exponent(n) <= N:
        if n > 0:
            term = factor(term, n)
        e = exponent(n)
        for i in range(e, N + 1):
            total[i] += term[i - e]
        n += 1
    return total


f = series(lambda n: n * n, lambda a, n: div(div(a, n, 1), n, 1) if n else a, 0)
phi = series(lambda n: n * n, lambda a, n: div(a, 2 * n, 1) if n else a, 0)
psi = series(lambda n: n * n, lambda a, n: div(a, 2 * n - 1, -1), 1)
nu = series(lambda n: n * (n + 1), lambda a, n: div(a, 2 * n + 1, 1), 0)
omega = series(lambda n: 2 * n * (n + 1), lambda a, n: div(div(a, 2 * n + 1, -1), 2 * n + 1, -1), 0)
rho = series(lambda n: 2 * n * (n + 1), lambda a, n: tri(a, 2 * n + 1), 0)

c4 = lambda d: (0, 1, 0, -1)[d % 4]
c8 = lambda d: (0, 1, 0, -1, 0, -1, 0, 1)[d % 8]
cm8 = lambda d: c4(d) * c8(d)
divisors = lambda n: [d for d in range(1, n + 1) if n % d == 0]


def S(D, chi):
    return sum(chi(d) for d in divisors(D) if 3 * d * d < D)


def edge(D, chi):
    return sum(chi(d) for d in divisors(D) if 3 * d * d == D)


def split(n):
    u, a = 2 * n, 0
    while u % 2 == 0:
        u, a = u // 2, a + 1
    return a, u


def coeff_rho(n):
    D = 4 * n + 3
    first = 3 * sum(c4(d) for d in divisors(D // 3) if 3 * d * d < D) if D % 3 == 0 else 0
    return first - S(D, c4) + edge(D, c4)


def coeff_f(n):
    a, u = split(n)
    ds = divisors(u)
    v = sum(c4(d) for d in ds if 3 * d * d < 2 ** a * u) - sum(c4(d) for d in ds if d * d > 3 * 2 ** a * u)
    return 4 * v if a == 1 else -4 * v


def coeff_phi(n):
    a, u = split(n)
    ds = divisors(u)
    c, c_ = (c8(u), c4(u)) if a == 1 else (-cm8(u), -1) if a == 2 else (cm8(u), 1)
    return 2 * (c * sum(cm8(d) for d in ds if 3 * 2 ** a * d * d < u)
                + c_ * sum(cm8(d) for d in ds if 3 * d * d < 2 ** a * u))


def check(name, lhs, rhs, start=0):
    ok = all(lhs[n] == rhs(n) for n in range(start, N + 1))
    print(f"{name:12s} n <= {N}: {'OK' if ok else 'FAILED'}")
    return ok


ok = [
    check("nu", euler(nu, 1), lambda n: (-1) ** n * (2 * S(8 * n + 3, cm8) + edge(8 * n + 3, cm8))),
    check("psi", euler(psi, 4), lambda n: S(8 * n + 1, cm8)),
    check("omega", euler(omega, 2), lambda n: 2 * S(4 * n + 3, c4) + edge(4 * n + 3, c4)),
    check("rho", euler(rho, 2), coeff_rho),
    check("f", euler(f, 1), coeff_f, 1),
    check("phi", euler(phi, 1), coeff_phi, 1),
]

h = [0] * (N + 1)
for n in range(1, isqrt(2 * N) + 1):
    for e in range(n * (n + 1) // 2, N + 1, n):
        h[e] += 1 if n % 2 else -1
sq = lambda n: isqrt(n) ** 2 == n
ok.append(check("half Lerch", h, lambda n: 2 * sum(n < 2 * d * d and d * d < n for d in divisors(n))
                + sq(n) + (n % 2 == 0 and sq(n // 2)), 1))
sys.exit(0 if all(ok) else 1)
