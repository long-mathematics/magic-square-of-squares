"""Exact checks of the two elliptic reductions in rank-three-geometry.md."""

from fractions import Fraction as Q
from itertools import product


def stats(A):
    a1, a2, a3, a4, a6 = A
    b2, b4, b6 = a1 * a1 + 4 * a2, a1 * a3 + 2 * a4, a3 * a3 + 4 * a6
    b8 = a1 * a1 * a6 + 4 * a2 * a6 - a1 * a3 * a4 + a2 * a3 * a3 - a4 * a4
    return b2 * b2 - 24 * b4, -b2 * b2 * b8 - 8 * b4**3 - 27 * b6**2 + 9 * b2 * b4 * b6


def eq(A, x, y):
    a1, a2, a3, a4, a6 = A
    return y * y + a1 * x * y + a3 * y - (x**3 + a2 * x * x + a4 * x + a6)


def count(A, p):
    return 1 + sum(eq(A, x, y) % p == 0 for x, y in product(range(p), repeat=2))


old = (0, 41, 0, 640, 4096)
corner = (1, 1, 1, 5, 9)
edge = (0, -1, 1, 0, 0)
assert stats(corner) == (-239, -(2**10) * 29)
assert stats(edge) == (16, -11)
assert [p + 1 - count(corner, p) for p in (2, 29)] == [1, -1]
assert 12 - count(edge, 11) == 1
for A in (corner, edge):
    assert [count(A, p) for p in (3, 5)] == [5, 5]
for x, y in product(range(4), repeat=2):
    assert eq(old, 4 * x - 12, 8 * y + 4 * x + 4) == 64 * eq(corner, x, y)
for x, y in [(0, 64), (0, -64), (-16, 16), (-16, -16)]:
    assert eq(old, x, y) == 0
for x, y in product((0, 1), (0, -1)):
    assert eq(edge, x, y) == 0
# Polynomial interpolation: more points than the degrees in each variable.
for x in range(1, 11):
    r = x * x
    P = (1 - (1 - r) * (2 * x + 1) ** 2) * (1 - (1 - r) * (2 * x - 1) ** 2)
    assert P == 16 * r**4 - 40 * r**3 + 41 * r**2 - 16 * r
    for y in range(3):
        assert eq(old, Q(-16, r), Q(-16 * y, r * r)) * r**4 == 256 * (y * y - P)
        assert 4 * eq(edge, r, Q(y - 1, 2)) == y * y - 1 + 4 * r * r * (1 - r)
print("Both changes of variables, invariants, bad-prime signs and torsion checks pass.")
