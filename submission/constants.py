"""Exact disk identities, averaging coefficients and kernel moments."""

import sympy as s

Q = s.Rational
m, u, d = s.symbols("m u d", positive=True)
S = 2 * (m * m + u * u) + d * d
assert (
    s.expand(
        S**2 - 4 * (m * m - u * u) ** 2 - (4 * m * m + d * d) * (4 * u * u + d * d)
    )
    == 0
)
disk = m * m + d * d / 2 - d * s.sqrt(4 * m * m + d * d) / 2
assert s.simplify(disk.diff(m).subs(m, 1) - 2 * (1 - d / s.sqrt(4 + d * d))) == 0
assert (
    s.simplify(disk.diff(m, 2) - 2 + 2 * d**3 / (4 * m * m + d * d) ** s.Rational(3, 2))
    == 0
)
assert s.simplify(m * disk.diff(m) / disk - 2 - 2 * d / s.sqrt(4 * m * m + d * d)) == 0
h = disk.subs(m, 1)
assert (
    s.simplify(h.diff(d, 2) - 1 + d * (d**2 + 6) / (d * d + 4) ** s.Rational(3, 2)) == 0
)
print("two disks, Taylor bound, scaling and curvature identities verified")
# Direct primitive rather than the hyperbolic change of variables.
primitive = d + d**3 / 6 - (4 + d**2) ** s.Rational(3, 2) / 6
assert s.simplify(primitive.diff(d) - h) == 0
mass = s.limit(primitive, d, s.oo) - primitive.subs(d, 0)
j, i = s.symbols("j i", positive=True, integer=True)
weights = j / 2 ** (j + 1)
moments = [
    s.simplify(s.summation(weights * j**k, (j, 1, s.oo))) for k in [-2, -1, 0, 1, 2]
]
print("moments -2 through 2", moments, "kernel mass", 2 * mass * moments[3])
assert moments == [s.log(2) / 2, Q(1, 2), 1, 3, 13] and mass == Q(4, 3)
lam = (i - Q(1, 2)) / j
assert (
    s.simplify(
        s.summation((lam**2 + (1 - lam) ** 2) / j, (i, 1, j)) - Q(2, 3) + 1 / (6 * j**2)
    )
    == 0
)
k = [Q(13, 5), Q(29, 5), 8, 10]
margin = -Q(2, 3)
for n, bound in enumerate(k, 1):
    z = Q(1, 2 * n)
    r = Q(56, 15) / (1 + bound) - z
    diff = r * r - z * z - Q(4, 225)
    print("step", n, "positive root margin squared difference", diff)
    assert r > 0 and diff > 0
    margin += weights.subs(j, n) * (1 + 3 * bound) / (6 * n * n)
w = s.symbols("w")
linear = 2 * (1 - w - w * w / 2 + Q(1, 32)) + Q(1, 15)
assert linear.subs(w, Q(4, 5)) == -Q(133, 1200) and margin == Q(217, 11520)
print("short tube margins", -linear.subs(w, Q(4, 5)), margin)
assert margin - weights.subs(j, 4) * (1 + 3 * k[-1]) / (6 * 16) < 0
assert Q(56, 15) / 4 - Q(1, 2) < Q(1, 2)
print("dropping fourth term or using k1=3 in the same sufficient test fails")
