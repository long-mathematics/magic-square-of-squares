"""Exact row classification, two-column bounds and Frobenius-sieve checks."""

from collections import Counter
from itertools import combinations, permutations, product
from math import gcd, isqrt

ROWS = [
    r
    for r in product((-1, 0, 1), repeat=4)
    if r.count(0) <= 1 and next(v for v in r if v) > 0
]
KERNELS = {"0111", "0112", "1111", "1112", "1122", "1123", "1223", "1234"}


def determinant(rows):
    (a, b, c), (d, e, f), (g, h, i) = rows
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


def kernel(rows):
    w = [(-1) ** i * determinant([r[:i] + r[i + 1 :] for r in rows]) for i in range(4)]
    g = gcd(*w)
    if not g:
        return None
    assert all(sum(x * y for x, y in zip(w, r)) == 0 for r in rows)
    return "".join(str(i) for i in sorted(abs(x) // g for x in w))


def directions(shape):
    return [r for r in ROWS if sum(int(c) * x for c, x in zip(shape, r)) == 0]


def classify():
    counts = Counter()
    for basis in combinations(ROWS, 3):
        cols = {min(j, tuple(-x for x in j)) for j in zip(*basis) if any(j)}
        if len(cols) == 4:
            shape = kernel(basis)
            if shape:
                counts[shape] += 1
    assert len(ROWS) == 24 and set(counts) == KERNELS
    assert {s: len(directions(s)) for s in KERNELS} == {
        "0111": 6,
        "0112": 5,
        "1111": 3,
        "1112": 3,
        "1122": 4,
        "1123": 3,
        "1223": 3,
        "1234": 3,
    }
    print("Unordered separated bases:", sorted(counts.items()))


def check_comparisons():
    # At a corner exception all three other offsets agree up to signs.
    # At an edge exception only the two corners must agree up to sign.
    for shape in ("1112", "1123"):
        rows = directions(shape)
        cols = list(zip(*rows))
        surviving = set()
        for corners in combinations(range(4), 2):
            for r in rows:
                z = r.index(0)
                choices = [j for j in range(4) if j != z] if z in corners else corners

                def ok(i, j, r=r, cols=cols):
                    return all(
                        abs(r[i] * a - r[j] * b) <= 1 for a, b in zip(cols[i], cols[j])
                    )

                if not any(ok(i, j) for i, j in combinations(choices, 2)):
                    surviving.add(corners)
        expected = set() if shape == "1112" else {(0, 2), (1, 2)}
        assert surviving == expected
        print(
            shape,
            "corner pairs left by product bound (one-based):",
            sorted((i + 1, j + 1) for i, j in surviving),
        )


# Polynomials in ascending degree. No numeric approximation or factoring.
def trim(a):
    while a and not a[-1]:
        a.pop()
    return a


def mul(f, g):
    out = [0] * (len(f) + len(g) - 1)
    for i, a in enumerate(f):
        for j, b in enumerate(g):
            out[i + j] += a * b
    return trim(out)


def evaluate(f, t):
    out = 0
    for x in reversed(f):
        out = t * out + x
    return out


def strip_boundary(f):
    for r in (0, 1, -1):
        while len(f) > 1 and evaluate(f, r) == 0:
            q = [0] * (len(f) - 1)
            acc = 0
            for j in reversed(range(len(q))):
                acc = f[j + 1] + r * acc
                q[j] = acc
            assert mul(q, [-r, 1]) == f
            f = q
    return f


def polynomial_sets():
    d = ([1], [0, 1], [1, 1], [1, -1])
    families = {}
    for shape in sorted(KERNELS):
        fs = set()
        for weights in set(permutations(map(int, shape))):
            for signs in product((-1, 1), repeat=4):
                v = [x * y for x, y in zip(weights, signs)]
                if sum(v) != 0:
                    continue
                left, right = [1], [1]
                for w, b in zip(v, d):
                    for _ in range(abs(w)):
                        if w > 0:
                            left = mul(left, b)
                        else:
                            right = mul(right, b)
                for eps in (-1, 1):
                    out = [0] * max(len(left), len(right))
                    for i, x in enumerate(left):
                        out[i] += x
                    for i, x in enumerate(right):
                        out[i] += eps * x
                    f = strip_boundary(trim(out))
                    assert f and all(
                        v % 13 for v in [f[-1], *(evaluate(f, j) for j in (0, 1, -1))]
                    )
                    if f[-1] < 0:
                        f = [-x for x in f]
                    fs.add(tuple(f))
        if fs:
            families[shape] = fs
    assert set(families) == {"0112", "1111", "1122", "1223", "1234"}
    print(
        "Distinct polynomials per shape, including constants:",
        {s: len(fs) for s, fs in families.items()},
    )
    return families


def check_primes(families):
    def eligible(p):
        squares = {k * k % p for k in range(1, p)}
        ratios = [
            t for t in squares if (1 + t) % p in squares and (1 - t) % p in squares
        ]
        return {
            s
            for s, fs in families.items()
            if any(evaluate(f, t) % p == 0 for t in ratios for f in fs)
        }

    bad = []
    for p in range(5, 501, 4):
        if any(p % d == 0 for d in range(2, isqrt(p) + 1)):
            continue
        ok = eligible(p)
        if "1122" not in ok:
            bad.append(p)
    assert bad == [5, 13, 17, 37, 41, 73, 97, 113, 353, 433]
    print("Full rows impossible for 1122 through 500:", bad)
    assert not eligible(13) and not eligible(5)
    assert eligible(37) == eligible(2269) == {"0112"}
    assert all(2269 % d for d in range(2, isqrt(2269) + 1))
    print("At 37 and 2269 only 0112 passes the full-row test.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled.")
    classify()
    check_comparisons()
    check_primes(polynomial_sets())
