"""Exact finite sieve for mixed two-prime deletions. Python 3, no dependencies."""

from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product
from math import isqrt, prod

UNITS = ((1, 0), (0, 1))
SIGNS = [(1,) + t for t in product((1, -1), repeat=3)]
PATTERNS = [t for t in product((-1, 0, 1), repeat=4) if t.count(0) <= 1]


def check(condition):
    if not condition:
        raise ArithmeticError("mixed descent certificate failed")


def mul(a, b):
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def bar(a):
    return a[0], -a[1]


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1]


def determinant(d):
    # Minus the row determinant in the note, after incorporating signs by i.
    a, b, c, f = d
    return 2 * (
        2 * dot(mul(a, b), mul(c, f))
        - dot(mul(a, c), mul(b, f))
        - dot(mul(a, f), mul(b, c))
    )


def test_expansion():
    """Compare the six-term formula with the full 4-by-4 determinant."""
    forms = ((1, 0), (0, 1), (1, 1), (1, -1))
    choices = gaussian_choices(5, 1) + [(0, 5)]
    for d in product(choices, repeat=4):
        x, y = 0, 0
        for perm in permutations(range(4)):
            inversions = sum(j > k for i, j in enumerate(perm) for k in perm[i + 1 :])
            z = ((-1) ** inversions, 0)
            for t, row, j in zip(d, forms, perm):
                z = mul(z, mul((row[j % 2], 0), bar(t) if j < 2 else t))
            x, y = x + z[0], y + z[1]
        check((x, y) == (-determinant(d), 0))

        def cross(a, b):
            return mul(bar(a), b)[1]

        a, b, c, f = d
        check(x == 4 * (cross(a, c) * cross(b, f) + cross(a, f) * cross(b, c)))


@lru_cache(None)
def factors(n):
    check(n > 0)
    out = Counter()
    r = 2
    while r * r <= n:
        while n % r == 0:
            out[r] += 1
            n //= r
        r += 1
    if n > 1:
        out[n] += 1
    return out


def split(p):
    check(p % 4 == 1 and factors(p) == {p: 1})
    for a in range(1, isqrt(p) + 1):
        b = isqrt(p - a * a)
        if a * a + b * b == p:
            return a, b
    raise ArithmeticError("no split")


def gaussian_choices(p, k):
    """All Gaussian factors of norm p^(2k), modulo units."""
    g = split(p)
    powers = [(1, 0)]
    for _ in range(2 * k):
        powers.append(mul(g, powers[-1]))
    return [mul(u, bar(v)) for u, v in zip(powers, reversed(powers))]


def divisors(f):
    out = [1]
    for p, k in f.items():
        out = [n * p**i for n in out for i in range(k + 1)]
    return out


@lru_cache(None)
def check_center(m):
    zz = [(1, 0)]
    for p, k in factors(m).items():
        zz = [mul(z, t) for z in zz for t in gaussian_choices(p, k)]
    check(all(dot(z, z) == m * m for z in zz))
    vals = {abs(2 * x * y) for x, y in zz} - {0}
    # Signs and ordering only interchange or negate the sum and difference.
    for a, b in combinations(sorted(vals), 2):
        if a + b in vals and b - a in vals and len({a, b, a + b, b - a}) == 4:
            raise ArithmeticError(f"candidate centered at {m}^2 with {a}, {b}")


def sieve(p, q):
    ga, gb = (gaussian_choices(r, 1) for r in (p, q))
    bounded = set()
    count = 0
    for ex, ey in product(PATTERNS, repeat=2):
        d = tuple(mul(ga[x + 1], gb[y + 1]) for x, y in zip(ex, ey))
        for s in SIGNS:
            # A nonreal common ratio on three rows was excluded in the note.
            if max(Counter((min(t, bar(t)), u) for t, u in zip(d, s)).values()) >= 3:
                continue
            count += 1
            counts = Counter()
            ds = [mul(t, UNITS[int(u < 0)]) for t, u in zip(d, s)]
            for signs in SIGNS:
                n = abs(
                    determinant([t if f > 0 else bar(t) for t, f in zip(ds, signs)])
                )
                check(0 < n <= 8 * (p * q) ** 4 and n % 4 == 0)
                counts.update(factors(n // 4))
            for r in (p, q):
                check(counts[r] >= 12)
                counts[r] -= 12
            cap = prod(r ** (v // 4) for r, v in counts.items() if r % 4 == 1)
            bounded.add(cap)
    check(count == 17376)
    candidates = {m for cap in bounded for m in divisors(factors(cap))}
    for m in candidates:
        check_center(m)
    if (p, q) == (5, 13):
        check(candidates == {1, 5, 17, 89})
    print(f"{p * q:4d}   {len(candidates):4d}   {max(candidates):14d}")
    return candidates


if __name__ == "__main__":
    test_expansion()
    # Isogeny calculation in the note, reduction checks.
    check(
        1
        + sum(
            (y * y - x * (x + 1) * (x + 4)) % 5 == 0
            for x, y in product(range(5), repeat=2)
        )
        == 8
    )
    check(
        all(
            (3 * a**4 - 10 * a * a * b * b + 3 * b**4) % 9 not in {0, 1, 4, 7}
            for a, b in product(range(9), repeat=2)
            if a % 3 or b % 3
        )
    )
    print("   P   #m     largest m")
    tested = set()
    for p, q in combinations((5, 13, 17, 29, 37, 41), 2):
        tested.update(sieve(p, q))
    print(f"Excluded all 15 factors. Distinct output centers tested: {len(tested)}.")
