"""Direct root formula on discrete symmetric cut laws. Pure integer/rational bounds."""

from fractions import Fraction as Q
from math import isqrt
from functools import cache

scale = 10**16


@cache
def disk(x, y, d):
    z = x * x + y * y + d * d
    r = z * z - 4 * x * x * y * y
    n = isqrt((r.numerator * scale**2) // r.denominator)
    assert Q(n, scale) ** 2 <= r < Q(n + 1, scale) ** 2
    return (z - Q(n + 1, scale)) / 2, (z - Q(n, scale)) / 2


def rad(x, a, q):
    if x == 0 or x == 1:
        return 1 - a + q * (1 - 2 * x)
    return 1 + a + q * (1 - 2 * x)


def compare(law, L, a, q, n=22):
    assert sum(law.values()) == 1
    assert all(law[1 - x] == w for x, w in law.items())
    assert law[0] * 2 >= Q(4, 5) and 0 <= a and a + abs(q) <= Q(1, 15)
    variance = sum(w * (1 - 2 * x) ** 2 for x, w in law.items())
    total = Q(0)
    for x, u in law.items():
        for y, v in law.items():
            for j in range(1, n + 1):
                step = (y - x) / j
                d = L * abs(step)
                base = disk(Q(1), Q(1), d)[0]
                prev = rad(x, a, q)
                for i in range(1, j + 1):
                    next_r = rad(x + i * step, a, q)
                    total += u * v * (disk(prev, next_r, d)[1] - base) / 2 ** (j + 1)
                    prev = next_r
    # Tail cost bounded by maximal envelope area times total omitted weight.
    total += Q(16, 15) ** 2 * Q(n + 2, 2 ** (n + 1))
    gap = -total - Q(133, 1200) * a - Q(217, 11520) * q * q * variance
    assert gap > 0
    return gap


laws = [
    {Q(0): Q(1, 2), Q(1): Q(1, 2)},
    {Q(0): Q(2, 5), Q(1): Q(2, 5), Q(1, 5): Q(1, 10), Q(4, 5): Q(1, 10)},
]
gaps = [
    compare(law, L, a, q)
    for law in laws
    for L in [Q(1, 2), Q(1, 8)]
    for a, q in [(0, Q(1, 15)), (Q(1, 15), 0), (Q(1, 30), -Q(1, 30))]
]
print(
    len(gaps),
    "finite law tests; certified slack above",
    min(gaps) * 10**6 // 1,
    "millionths",
)
print("Note: tests use envelopes, not necessarily physical ducts.")
