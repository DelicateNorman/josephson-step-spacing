# SPDX-License-Identifier: Apache-2.0
"""Exact algebra diagnostics for the analytical arguments."""

import sympy as sp
from itertools import product

z, mu, ell, b = sp.symbols("z mu ell b")
f = sp.Function("f")(z)
E = sp.exp(mu * z) * f
ode = (
    z**2 * E.diff(z, 2)
    + ((ell + 1) * z + mu * (1 - z**2)) * E.diff(z)
    + (b - mu**2 - mu * (ell + 1) * z) * E
)
gauge = z**2 * f.diff(z, 2) + ((ell + 1) * z + mu * (1 + z**2)) * f.diff(z) + b * f
assert sp.simplify(ode * sp.exp(-mu * z) - gauge) == 0
print("gauge verified")

s, x, y = sp.symbols("s x y", real=True)
dx = y * (1 - x * x) - ell * x / s
dy = -x * (1 - y * y) + (ell - 1) * y / s


def dot(v):
    return sp.diff(v, s) + sp.diff(v, x) * dx + sp.diff(v, y) * dy


W = s**2 * dx**2 / (1 - x * x) + s**2 * x * x - ell**2 * x * x / (1 - x * x)
assert sp.factor(dot(W) - 2 * s * x * x) == 0
assert (
    sp.factor(
        dot(dx)
        + dx / s
        + x * dx**2 / (1 - x * x)
        + x * (1 - x * x)
        - ell**2 * x / (s * s * (1 - x * x))
    )
    == 0
)
print("return equation and energy verified")

# Unnormalized number states: lowering from level n contributes n.
m = sp.Symbol("m")


def mat(power, low, level):
    F = sp.Integer(0)
    for path in product([-1, 1], repeat=power):
        if sum(path) != level:
            continue
        u = m
        c = sp.Integer(1)
        for d in path:
            if d == -1:
                c *= u
            elif low:
                c *= -1
            u += d
        F += c
    return sp.expand(F) / (2**power if low else 1)


energy = 2 * m + 1
direct = (
    mat(4, False, 0) / 2
    - 2 * (ell + energy) * mat(2, True, 0)
    - sp.Rational(2, 3) * mat(4, True, 0)
)
mix = sum(
    mat(3, False, j) * mat(3, False, -j).subs(m, m + j) / (-8 * j)
    for j in [-3, -1, 1, 3]
)
c = sp.expand(direct + mix)
print("mixing", sp.factor(mix), "coefficient", c)
assert sp.expand(c - (m * m + m + sp.Rational(1, 2) + ell * energy / 2)) == 0

# Four sites only. Variable t=s^2, not the infinite problem.
t = sp.Symbol("t")
p, q = sp.Integer(0), sp.Integer(1)
for j in range(1, 5):
    p, q = q, sp.expand((j + b / j) * q - t * p / 4)
print("at b=0, determinant and derivative", q.subs(b, 0), q.diff(b).subs(b, 0))
vals = []
for root in sorted(sp.solve(q.subs(b, 0), t), key=float):
    vals.append((-q.diff(b) / (2 * sp.sqrt(t) * q.diff(t))).subs({b: 0, t: root}))
assert sp.simplify(vals[0] ** 2 - vals[1] ** 2) < 0 and min(vals) > 0
print("four-site slopes", *map(float, vals))
