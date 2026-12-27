# SPDX-License-Identifier: Apache-2.0
"""Rigorous derivative ranges for the RSJ constriction spacings."""

from math import isqrt, lcm, ceil
from fractions import Fraction as Q
import sys
import numpy as np
from scipy.linalg import eigh_tridiagonal


class Unresolved(Exception):
    pass


def need(test, msg):
    if not test:
        raise Unresolved(msg)


def inertia(ell, b, s, t, N):
    # Inertia of D(b)-s C + t I. The tail is not discarded.
    L = lcm(b.denominator, (s / 2).denominator, t.denominator)
    m = int(s * L / 2)
    B, T = int(b * L), int(t * L)
    R = (N + 1 + ell) * L + T - 2 * m
    need(R > 0, "tail")
    p, q = 0, 1
    count = 0
    for n in range(1, N + 1):
        p, q = q, ((L * (n + ell) + T) * n + B) * q - n * (n - 1) * m * m * p
        need(q != 0, "zero pivot")
        count += int((p > 0) != (q > 0))
    need(q * (q * R - N * m * m * p) > 0, "tail ambiguity")
    return count


def upper_root(x):
    unit = 10**16
    return Q(1 + isqrt(x.numerator * unit**2 // x.denominator), unit)


def propose(ell, b, k):
    # Untrusted solver. A larger section may be needed at large parameters.
    N = max(40, ceil(1.5 * (ell + 2 * float(b) ** 0.5 + 4 * k) + 21))
    n = np.arange(1.0, N + 1)
    d = n + ell + float(b) / n
    w = 0.5 / np.sqrt(d[1:] * d[:-1])
    lam, v = eigh_tridiagonal(np.zeros(N), w, select="i", select_range=(N - k, N - k))
    s = Q(round(1.0e11 / float(lam[0])), 10**11)
    z = [int(round(a)) for a in 1.0e14 * v[:, 0] / np.sqrt(d)]
    return s, z


def bound(ell, b, k, r, s, z):
    need(type(ell) is int and ell >= 0 and type(k) is int and k >= 1, "labels")
    need(all(isinstance(v, Q) for v in (s, b, r)) and b >= r >= 0, "domain")
    N = len(z)
    need(N >= k and all(type(u) is int for u in z) and any(z), "vector")
    eps = Q(1, 10**9)
    need(s > eps, "trial s")
    need(
        inertia(ell, b, s - eps, Q(0), N) == k - 1
        and inertia(ell, b, s + eps, Q(0), N) == k,
        "index",
    )
    gap = Q(1)
    while gap > eps:
        try:
            if inertia(ell, b, s, gap, N) == k - 1 and inertia(ell, b, s, -gap, N) == k:
                break
        except Unresolved:
            pass
        gap /= 2
    need(gap > eps, "isolation")
    e = r + eps + (s + eps) * r / (1 + ell + b)
    need(e < gap, "wide cell")
    # Integer residual on the head and one omitted site.
    L = lcm(*range(1, N + 1)) * lcm(b.denominator, (s / 2).denominator)
    h = int(s * L / 2)
    B = int(b * L)
    y = [0] + z + [0]
    v = sum(u * u for u in z)
    sq = (h * z[-1]) ** 2
    for n in range(1, N + 1):
        sq += (((n + ell) * L + B // n) * y[n] - h * (y[n - 1] + y[n + 1])) ** 2
    res = upper_root(Q(sq, v * L * L))
    sine = (res + e) / (gap - e)
    c = Q(sum(x * y for x, y in zip(z, z[1:])), v)
    w = Q(sum((L // n) * u * u for n, u in enumerate(z, 1)), L * v)
    need(c > 2 * sine, "denominator")
    return max(Q(0), w - sine) / (c + 2 * sine), (w + sine) / (c - 2 * sine)


def cell(ell, k, b, r):
    lower, upper = [bound(ell, b, j, r, *propose(ell, b, j)) for j in (k, k + 1)]
    return lower[0] - upper[1], lower[1] - upper[0]


def cover(ell, k, a, b, depth=20):
    need(0 <= a <= b and k >= 1 and ell >= 0, "interval")
    mid = (a + b) / 2
    try:
        lo, hi = cell(ell, k, mid, (b - a) / 2)
        if lo > 0 or (hi < 0 and a > 0):
            return 1, lo, hi
    except Unresolved:
        pass
    need(a < b and depth > 0, "subdivision limit")
    n, x, y = cover(ell, k, a, mid, depth - 1)
    m, u, v = cover(ell, k, mid, b, depth - 1)
    return n + m, min(x, u), max(y, v)


def run(ell, k, left, right):
    cells, lo, hi = cover(ell, k, left, right)
    print(ell, k, left, right, cells, "cells", float(lo), float(hi), flush=True)
    if lo > 0:
        print("POSITIVE slope difference", flush=True)
    elif hi < 0:
        print("NEGATIVE slope difference", flush=True)
    else:
        raise Unresolved("mixed signs")


if __name__ == "__main__":
    if len(sys.argv) == 1:
        for ell in range(4):
            for k in range(1, 4):
                run(ell, k, Q(0), Q(1))
    else:
        need(len(sys.argv) == 5, "use ell k left_b right_b")
        run(int(sys.argv[1]), int(sys.argv[2]), Q(sys.argv[3]), Q(sys.argv[4]))
