"""Exact checks of the valuation formula. Python 3, standard library only.
Synthetic progressions are inputs to an identity about x-coordinates.
No magic square of squares is presumed or produced.
"""

from fractions import Fraction as Q
from itertools import combinations, product


def v2(q):
    if not q:
        raise ValueError("zero has infinite valuation")

    def order(n):
        return (n & -n).bit_length() - 1

    return order(q.numerator) - order(q.denominator)


def coords(t, a, limit):
    """x(nP) via the addition law for x((n+1)P) + x((n-1)P)."""
    x = Q(t)
    u = x
    v = (x * x + a * a) ** 2 / (4 * x * (x * x - a * a))
    for n in range(2, limit + 1):
        yield n * n * v
        if n < limit:
            u, v = v, 2 * (v + x) * (v * x - a * a) / (v - x) ** 2 - u


def check(a, b, c, limit):
    assert a and b and a % 2 == b % 2 == 0 and c % 2
    triple = (c - b, c, c + b)
    for n, out in enumerate(zip(*(coords(t, a, limit) for t in triple)), 2):
        for i, j in combinations(range(3), 2):
            assert v2(out[i] - out[j]) == v2(triple[i] - triple[j])
        diff = out[0] + out[2] - 2 * out[1]
        assert v2(diff) == 1 + v2(n**4 - 1) + 2 * v2(a) + 2 * v2(b)
        assert all(sum(out) != 3 * x for x in out)
    return limit - 1


if __name__ == "__main__":
    cases = product([2, 4, 8, 24, 64], [2, 8, 16, 40], [113, 129, 225, 1001])
    count = sum(check(a, b, c, 18) for a, b, c in cases)
    print(f"Passed {count} exact tests, including all choices of middle term.")
