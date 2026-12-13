"""Pole-pattern check for notes/short-curves.md. Standard library, integer only.

Test all ordered tuples even when two orbit weights agree. The sole symmetry
used within one row is reversal, which exchanges conjugate orbits.
"""
from collections import Counter
from functools import cache
from itertools import combinations, product
from typing import NamedTuple

if not __debug__:
    raise SystemExit("Assertions must be enabled")


class Row(NamedTuple):
    n: tuple[int, ...]   # orders on the four unsquared phases
    d: int               # number of points in one orbit over Q(i)
    k: int               # order of the center hyperplane
    missing: int         # 4 when every order is extreme


@cache
def choices(weight):
    out = []
    for d in range(1, weight+1):
        k, rem = divmod(weight, d)
        if rem:
            continue
        for n in product(range(-k, k+1), repeat=4):
            active = [i for i in range(4) if abs(n[i]) == k]
            if len(active) < 3 or n[active[0]] < 0:
                continue
            t = next((i for i in range(4) if abs(n[i]) < k), 4)
            if d == 1 and t not in (0, 1):
                continue
            out.append(Row(n, d, k, t))
    return tuple(out)


def partitions(n, first=1):
    if n == 0:
        yield ()
    for j in range(first, n+1):
        for rest in partitions(n-j, j):
            yield (j,) + rest


@cache
def nonzero_minor(first, second, third):
    a, b, c = first
    d, e, f = second
    g, h, i = third
    return a*(e*i-f*h) - b*(d*i-f*g) + c*(d*h-e*g) != 0


def independent(rows, cols):
    a, b, c = cols
    vectors = [(r.n[a], r.n[b], r.n[c]) for r in rows]
    return any(nonzero_minor(*w) for w in combinations(vectors, 3))


def degrees(rows):
    return [sum(r.d*abs(r.n[j]) for r in rows) for j in range(4)]


def first_tests(rows):
    m = degrees(rows)
    if min(m) == 0:
        return "constant"
    if not any(independent(rows, c) for c in combinations(range(4), 3)):
        return "rank"
    for r in rows:
        t = r.missing
        if t == 4:
            continue
        labels = [j for j in range(4) if j != t]
        if not independent(rows, labels):
            return "active rank"
        # Only the active coordinates are used, with their pole signs.
        oriented = [tuple(r.n[j]//r.k * u.n[j] for j in labels) for u in rows]
        v = 2*(r.k-abs(r.n[t]))
        pairs = [(0, 1)] if t >= 2 else [(0, 1), (0, 2), (1, 2)]
        for i, j in pairs:
            deg = sum(u.d*abs(a[i]-a[j]) for u, a in zip(rows, oriented))
            if deg < 2*v*r.d:
                return "first"
        if t < 2:
            deg = sum(u.d*abs(a[1]+a[2]-2*a[0]) for u, a in zip(rows, oriented))
            if deg < 4*v*r.d:
                return "second"
    return "pass"


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def last_case(rows, a, b):
    # A character of degree one with its zero and pole in the singleton pair.
    assert all(r.k == 1 for r in rows)
    assert [r.d for r in rows] == [1, 2, 2]
    assert all(r.missing == 4 for r in rows[1:])
    assert any([dot(x, r.n) for r in rows] == [1, 0, 0]
               for x in product((-1, 0, 1), repeat=4))
    m = degrees(rows)
    assert m[a] == 4 and m[b] == 5
    for signs in product((-1, 1), repeat=3):
        w = [abs(sum(e*r.d*r.n[j] for e, r in zip(signs, rows))) for j in range(4)]
        if 2*w[0] > m[1] or 2*w[1] > m[0]:
            continue
        if max(w[2], w[3]) > min(m[0], m[1]):
            continue
        assert any(all(2*r.n[a]+s*r.n[b]+t*r.n[j] == 0 for r in rows)
                   for j, s, t in product((2, 3), (-1, 1), (-1, 1)))
        return "angle"
    return "winding"


def run():
    checked = 0
    for half in range(3, 6):
        for part in partitions(half):
            if len(part) < 3:
                continue
            cnt = Counter()
            for rows in product(*(choices(w) for w in part)):
                checked += 1
                if first_tests(rows) != "pass":
                    continue
                a = rows[0].missing
                assert a in (0, 1)
                b = 1-a
                if part == (1, 1, 1, 2):
                    m = degrees(rows)
                    assert m[a] in (1, 2) and m[b] == 5
                    cnt["odd"] += 1
                else:
                    assert part == (1, 2, 2)
                    cnt[last_case(rows, a, b)] += 1
            print(part, "after degree tests", sum(cnt.values()), dict(cnt))
    print("ordered patterns checked", checked)


if __name__ == "__main__":
    run()
