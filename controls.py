# SPDX-License-Identifier: Apache-2.0
"""Independent slope checks, omitted-tail and invalid witness tests."""

import mpmath as mp
from bounds import Q, bound, propose, Unresolved, inertia

mp.mp.dps = 70


def det(ell, b, s, nmax):
    # Backward recurrence, with hard endpoint only for diagnostics.
    u, v = mp.mpf(1), mp.mpf(0)
    for n in range(nmax, 0, -1):
        u, v = ((n + ell + b / n) * u - s * v / 2) * 2 / s, u
    return u * (s / 2) ** nmax / mp.factorial(nmax)


def high(ell, b, k, size):
    # No eigensolver. Bracket the kth change of sign by a dense scan.
    old = mp.mpf("0.01")

    def f(s):
        return det(ell, b, s, size)

    prev = f(old)
    for j in range(1, 501):
        right = mp.mpf(j) / 10
        now = f(right)
        if prev * now <= 0:
            k -= 1
            if k == 0:
                t = mp.findroot(f, (old, right))
                return t, -mp.diff(lambda x: det(ell, x, t, size), b) / mp.diff(f, t)
        old, prev = right, now
    raise ValueError("no bracket")


def real(r):
    return mp.mpf(r.numerator) / r.denominator


diff = mp.mpf(0)
for ell, k in [(0, 1), (0, 2), (1, 3), (2, 1), (3, 4), (6, 5)]:
    for b in (Q(0), Q(1, 3), Q(1), Q(9)):
        t, d = high(ell, real(b), k, 90)
        t2, d2 = high(ell, real(b), k, 140)
        diff = max(diff, abs(t - t2), abs(d - d2))
        if not b:
            assert abs(t - mp.besseljzero(ell, k)) < mp.mpf("1e-50")
        s, v = propose(ell, b, k)
        lo, hi = bound(ell, b, k, Q(0), s, v)
        assert real(lo) < d < real(hi) and abs(real(s) - t) < mp.mpf("1e-9")
print("24 slopes enclosed, max cross-size difference", mp.nstr(diff, 6))

assert diff < mp.mpf("1e-50")
b = Q(1, 4)
s, z = propose(1, b, 2)
_, u = propose(1, b, 1)
samples = [
    (1, b, 1, Q(0), s, z),
    (1, b, 2, Q(0), s, u),
    (1, b, 2, Q(0), s, z[:-1] + [10**13]),
    (1, b, 2, Q(0), s, [0] * len(z)),
    (1, b, 2, Q(0), s, z[:4]),
    (1, b, 2, Q(1, 2), s, z),
    (1, b, 2, Q(0), s + Q(1, 10000), z),
    (-1, b, 2, Q(0), s, z),
    (0, Q(0), 2, Q(0), Q(8138, 1000), [1, 1, 1, 1]),
    (1, b, 2, Q(0), float(s), z),
]
for args in samples:
    try:
        bound(*args)
    except Unresolved as exc:
        print("rejected", exc)
        continue
    raise ValueError("accepted invalid witness")
try:
    inertia(0, Q(0), Q(15, 8), Q(0), 1)
except Unresolved as exc:
    assert str(exc) == "tail ambiguity"
    print("rejected ambiguous tail")
else:
    raise ValueError("accepted ambiguous tail")
