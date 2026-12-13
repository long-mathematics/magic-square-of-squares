"""Read the C++ dump on stdin and independently verify every exported table."""
from itertools import combinations, permutations, product
from math import isqrt
from collections import defaultdict
import sys

if not __debug__:
    raise RuntimeError("enable assertions")


def line():
    return tuple(map(int, input().split()))


def prime(p):
    return all(p % j for j in range(2, isqrt(p)+1))


def admissible(p):
    n = (p-1)//(4 if p % 8 == 1 else 2)
    return any(all(pow(x, n, p) == 1 for x in (t, 1+t, 1-t))
               for t in range(2, p-1))


def normalized(v):
    # Global inversion.
    return min(v, tuple(-x for x in v))


def square_action(m, swap, a, b):
    def row(q):
        x, y, c, d = q
        if swap:
            x, y, d = y, x, -d
        if a != b:
            c, d = d, c
        return a*x, b*y, a*c, a*d
    return tuple(row(q) for q in m)


def project(v, m):
    def proj(row):
        u = sum(x*y for x, y in zip(row, v))
        assert u % 2 == 0
        return u//2
    return tuple(map(proj, m))


def unpack(c):
    x = (c+2048) % 4096-2048
    y = (c-x)//4096
    assert abs(x) <= 1 and abs(y) <= 1 and (x or y)
    return x, y


def orbit(vectors, triple):
    # Generate the entire orbit via elementary moves, without taking minima.
    seen = {vectors}
    todo = [vectors]
    while todo:
        v = todo.pop()
        for new in (tuple((y, x) for x, y in v),
                    tuple((-x, -y) for x, y in v),
                    tuple((-x, y-x if triple else y) for x, y in v)):
            if new not in seen:
                seen.add(new)
                todo.append(new)
    return seen


def audit_maps(triple):
    maps = []
    for _ in range(int(input())):
        a = line()
        assert len(a) == 8
        maps.append((a[:4], a[4:]))
    cover = {square_action(m, sw, a, b)
             for m in maps for sw, a, b in product((1, 0), (1, -1), (1, -1))}
    # All ordered pairs of signed two-term forms on disjoint supports, or
    # with one common signed term.
    rows = [v for v in product((-1, 0, 1), repeat=4) if v.count(0) == 2]
    required = {(a, b) for a, b in product(rows, repeat=2)
                if sum(x*y != 0 for x, y in zip(a, b)) == triple
                and sum(x*y for x, y in zip(a, b)) == triple}
    assert cover == required
    full = [(1, *x) for x in product((1, -1), repeat=3)]
    capacities = set()
    for m in required:
        images = [project(r, m) for r in full]
        assert images.count((0, 0)) == 2
        capacities.add(tuple(sorted(normalized(v) for v in images if any(v))))
    assert len(capacities) == 1
    axes = next(iter(capacities))
    # Confirm every omitted full pair is killed by at least one map.
    for r, s in combinations(full, 2):
        kind = sum(x == y for x, y in zip(r, s)) != 2
        if kind == triple:
            assert any(project(r, m) == project(s, m) == (0, 0) for m in required)
    sizes = []
    for k in range(2, 7):
        expanded = set()
        for _ in range(int(input())):
            t = tuple(map(unpack, line()))
            assert len(t) == k
            expanded.update(orbit(t, triple))
        expected = set()
        for v in set(permutations(axes, k)):
            if len(set(v)) == 1:
                continue
            for signs in product((1, -1), repeat=k):
                expected.add(tuple((a*c, b*c) for (a, b), c in zip(v, signs)))
        assert expanded == expected
        sizes.append(len(expected))
    print("projections", len(required), "signed tuples covered", sizes)
    return maps


def audit_prime(p, maps):
    m = (p+1)//4
    assert p % 4 == 3 and prime(p) and 12*m < 4096
    logs = line()
    assert len(logs) == p+1

    def mul(z, w):
        a, b = z
        c, d = w
        return (a*c-b*d) % p, (a*d+b*c) % p

    def phase(b):
        if b == p:
            return 1, 0
        inv = pow(1+b*b, -2, p)
        return (1-6*b*b+b**4)*inv % p, 4*b*(1-b*b)*inv % p

    z = phase(logs.index(1))
    powers = [(1, 0)]
    for _ in range(2*m-1):
        powers.append(mul(powers[-1], z))
    assert mul(powers[-1], z) == (1, 0) and len(set(powers)) == 2*m
    assert all(0 <= j < 2*m and powers[j] == phase(i) for i, j in enumerate(logs))
    # Enumerate local points by the actual two offsets, independently of
    # the C++ loop through generator exponents.
    sin = defaultdict(list)
    for j, (_, y) in enumerate(powers):
        sin[y].append(j)
    points = []
    for a, b in product(list(sin), repeat=2):
        for v in product(sin[a], sin[b], sin[(a+b) % p], sin[(a-b) % p]):
            if len({j % 2 for j in v}) == 1:
                points.append(v)
    for family in maps:
        got = line()
        expected = [0]*(m*m)
        for j, pair in enumerate(family):
            (a, b, c, d), (e, f, g, h) = pair
            for x, y, u, v in points:
                w1 = ((a*x+b*y+c*u+d*v)//2) % m
                w2 = ((e*x+f*y+g*u+h*v)//2) % m
                expected[w1*m+w2] |= 1 << j
        assert tuple(expected) == got, p
    return len(points), 2*m*m


def main():
    bad = line()
    assert bad == tuple(p for p in range(5, 2001, 4) if prime(p) and not admissible(p))
    print("excluded primes", bad)
    maps = [audit_maps(i) for i in (0, 1)]
    ps = set()
    points = cells = 0
    for _ in range(48):
        p = int(input())
        ps.add(p)
        a, b = audit_prime(p, maps)
        points += a
        cells += b
    assert len(ps) == 48 and not sys.stdin.read().strip()
    print("auxiliary primes", len(ps), "local points", points, "mask cells", cells)


if __name__ == "__main__":
    main()
