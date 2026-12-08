"""Exact arithmetic checks for audits/varilly-alvarado.md. Python 3, no dependencies."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import gcd
from functools import reduce


def primitive(v):
    d = reduce(gcd, v)
    if not d:
        return None
    if next(x for x in v if x) < 0:
        d = -d
    return tuple(x // d for x in v)


def cross(a, b):
    return primitive(tuple(a[i - 2] * b[i - 1] - a[i - 1] * b[i - 2] for i in range(3)))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


cells = {(1, i, j) for i, j in product(range(-1, 2), repeat=2)}
intersections = {cross(a, b) for a, b in combinations(cells, 2)}
mult = Counter(sum(dot(q, c) == 0 for c in cells) for q in intersections)
assert mult == {2: 12, 3: 8}
nodes = mult[3] * 2 ** (9 - 3 - 1)
assert nodes == 256


def section(line):
    """Cross product with line represents the restriction modulo its span."""
    forms = [cross(line, c) for c in cells if c != line]
    r = len(set(forms))
    components = 2 ** (len(forms) - r)
    genus = 1 + 2 ** (r - 3) * (r - 4)
    return r, components, genus


collisions = {
    primitive(tuple(x - y for x, y in zip(a, b))) for a, b in combinations(cells, 2)
}
eq = Counter(map(section, collisions))
zero = Counter(map(section, cells))
assert eq == {(3, 64, 0): 2, (5, 16, 5): 2, (7, 4, 49): 4}
assert zero == {(4, 16, 1): 1, (5, 8, 5): 4, (6, 4, 17): 4}


def extension_defect(m):
    total = 0
    for n in range(m % 2, m, 2):
        h = (m - n) // 2
        total += (m + 1) * (n + 1) - (m - h + 1) * max(n - h + 1, 0)
    return total


def local_h1(m):
    return Fraction(4 * m**3 + 12 * m**2 + (9 * m, 9 * m + 2, 3 * m - 5)[m % 3], 27)


def rr(m, k2=576, c2=768):
    return Fraction(
        2 * (k2 - c2) * m**3 - 6 * c2 * m * m - (k2 + 3 * c2) * m + k2 + c2, 12
    )


def lower(m, t=0):
    assert 2 * t < 3 * (m - 2)
    return rr(m) + nodes * local_h1(m) + (m + 1) * (32 * t * t - 96 * (m - 1) * t)


def differences(f, start, step):
    values = [f(start + step * i) for i in range(4)]
    out = []
    while values:
        out.append(values[0])
        values = [b - a for a, b in zip(values, values[1:])]
    return out


assert rr(3, 9, 3) == 10
assert [extension_defect(m) for m in range(1, 13)] == [
    0,
    3,
    5,
    12,
    21,
    34,
    49,
    75,
    98,
    134,
    174,
    222,
]
for m in range(1, 301):
    for h in {m // 2, (m + 1) // 2}:
        total = (m + 1) * (Fraction(m, 2) + h * (m - h))
        assert total - extension_defect(m) == local_h1(m)
assert all(lower(m) <= 0 for m in range(3, 47))
assert (lower(46), lower(47), lower(63, 1)) == (-1968, 8448, 20736)
assert all(lower(m, 1) <= 0 for m in range(3, 63))
for start in (47, 48, 49):
    assert min(differences(lower, start, 3)) > 0
lead = Fraction(160, 27) - Fraction(96, 16) + Fraction(32, 256)
assert lead == Fraction(11, 216)
# Along each of the 48 progressions the floor-twisted formula is cubic.
for start in range(48, 96):
    diff = differences(lambda m: lower(m, m // 16), start, 48)
    assert diff[3] == 6 * 48**3 * lead
print(f"{nodes} nodes. Section keys are (branch count, components per line, genus).")
print("Equalities:", sorted(eq.items()))
print("Zeros:", sorted(zero.items()))
print("Bounds at (46,0), (47,0), (63,1):", lower(46), lower(47), lower(63, 1))
print("Leading coefficient at twist floor(m/16):", lead)

# Complement to the section counts: see notes/lines-through-solutions.md.
joins = {cross(p, q) for p, q in combinations(intersections, 2)}
assert len(joins) == 69 and max(abs(l[0]) for l in joins) == 5
assert len(collisions) == 8
assert {l for l in joins if l[0] % 8 == 0} == collisions
assert [1 + 2 ** (r - 3) * (r - 4) for r in (7, 8, 9)] == [49, 129, 321]
print("69 joins. Exactly the 8 collision lines survive the mod-8 test.")
