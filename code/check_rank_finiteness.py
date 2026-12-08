"""Exact Laurent-polynomial and residue checks for the 1234 exclusion."""

from collections import Counter
from itertools import product


def times_bar(f, g):
    # Exponents of (y,z) index the coefficients. Bar inverts both variables.
    ans = Counter()
    for (a, b), m in f.items():
        for (c, d), n in g.items():
            ans[a - c, b - d] += m * n
    return ans


def nonzero(f):
    return {k: v for k, v in f.items() if v}


def check():
    for e, r, s in product([-1, 1], repeat=3):
        f = {(1, 1): 1, (-1, 1): e, (0, -1): -r}
        g = {(1, 1): 1, (-1, 1): -e, (-1, 0): -s}
        delta = times_bar(f, g)
        delta.subtract(times_bar(g, f))
        assert max(a for a, b in nonzero(delta)) == 2
        assert {b: v for (a, b), v in nonzero(delta).items() if a == 2} == {
            0: -2 * e,
            1: -s,
        }
        h = {(0, 0): 2 * e, (0, 1): s}
        assert nonzero(times_bar(h, h)) == {
            (0, 0): 5,
            (0, 1): 2 * e * s,
            (0, -1): 2 * e * s,
        }
        assert {a: v for (a, b), v in g.items() if b == 1} == {1: 1, -1: -e}
    for a, b in product(range(16), repeat=2):
        if (a * a + b * b) % 8 == 1:
            assert (a**4 - 6 * a * a * b * b + b**4) % 16 == 1
            assert (4 * a * b * (a * a - b * b)) % 16 == 0
            assert ((a * a + b * b) ** 2) % 16 == 1
    assert [j for j in range(-8, 9) if j and j % 16 in (0, 1)] == [1]
    print(
        "All eight phase signs, norm products, fourth powers and quotient residues passed."
    )


if __name__ == "__main__":
    check()
