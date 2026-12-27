# SPDX-License-Identifier: Apache-2.0
"""Diagnostics only. Direct phase flow, return ODE, large-a behavior."""

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.integrate import solve_ivp


def roots(ell, a, k=4, N=96):
    n = np.arange(1, N + 1)
    d = n + ell + a * a / (4 * n)
    w = 1 / (2 * np.sqrt(d[1:] * d[:-1]))
    return (
        1
        / eigh_tridiagonal(
            np.zeros(N), w, select="i", select_range=(N - k, N - 1), eigvals_only=True
        )[::-1]
    )


a = 1 / 0.7
worst = 0
for ell in range(4):
    r = roots(ell, a)
    print("A", ell, r / a)
    for s in r:
        u = np.linspace(-np.pi, np.pi, 25)
        sol = solve_ivp(
            lambda t, u: ell + s * np.cos(t) - a * np.sin(u),
            (0, 2 * np.pi),
            u,
            method="DOP853",
            rtol=2e-13,
            atol=1e-14,
        )
        assert sol.success
        worst = max(worst, np.max(abs(sol.y[:, -1] - u - 2 * np.pi * ell)))
print("worst phase residual", worst)
assert worst < 1.0e-9
ell = 2
s = roots(ell, a)[0]


def rhs(t, z):
    x, y = z
    return y * (1 - x * x) - ell * x / t, -x * (1 - y * y) + (ell - 1) * y / t


def hit(t, z):
    return z[0]


sol = solve_ivp(
    rhs, (s, 26), [0, a / s], method="DOP853", events=hit, rtol=2e-13, atol=1e-14
)
for j, (t, v) in enumerate(zip(sol.t_events[0], sol.y_events[0])):
    h = abs(v[1]) * t
    diff = t - roots(ell, h, 10)[j]
    print(j + 1, "s/2", t / 2, "frequency", 1 / h, "A", t / h, "error", diff)
    assert abs(diff) < 1.0e-9
assert sol.success and len(sol.t_events[0]) == 7


def deriv(ell, a, k=7):
    N = round(200 + 2 * a + 2 * ell + 4 * k)
    n = np.arange(1, N + 1)
    d = n + ell + a * a / (4 * n)
    w = 1 / (2 * np.sqrt(d[1:] * d[:-1]))
    lam, V = eigh_tridiagonal(np.zeros(N), w, select="i", select_range=(N - k, N - 1))
    s = 1 / lam[::-1]
    der = s * a / 2 * ((1 / (n * d)) @ (V[:, ::-1] ** 2))
    return s, der


for ell in [0, 1, 2, 10, 30]:
    for a in [0.1, 2, 5, 20, 50, 150, 500]:
        s, d = deriv(ell, a)
        print(
            ell,
            a,
            "smallest slope lead",
            min(-np.diff(d)),
            "scaled first lead",
            (d[0] - d[1]) * a * a,
        )
