"""Checks for notes/diagonal-sign.md, using only the seven indicated cells.

./edge_local | python3 code/seven_progressions.py
"""
from collections import Counter
from itertools import product
from math import gcd, isqrt, prod

from check_edge_descent import factor, leg, passes, table
from diagonal_tangent import brute, contradiction, system


def local(limit):
    tests = 0
    # Columns minus and plus, then center. The two other cells are absent.
    cells = [(-1, -1), (0, -1), (1, -1), (-1, 1), (0, 1), (1, 1), (0, 0)]
    lines = [(1, 6, 4), (0, 6, 5), (2, 6, 3), (0, 1, 2), (3, 4, 5)]
    for p in range(3, limit+1, 2):
        if factor(p) != {p: 1}:
            continue
        roots = {r*r % p: r for r in range(p)}
        for k, (i, j, t) in enumerate(lines):
            a, b = cells[t][1]-cells[j][1], cells[j][0]-cells[t][0]
            E = -a*cells[j][0]-b*cells[j][1]
            vals = [(E+a*r+b*s) % p for r, s in cells]
            assert {h for h, v in enumerate(vals) if v == 0} == {i, j, t}
            unit = next(v for v in vals if v)
            vals = [v*pow(unit, -1, p) % p for v in vals]
            if not all(v in roots for v in vals):
                continue
            for signs in product((1, -1), repeat=4):
                it = iter(signs)
                x = [roots[v]*next(it) if v else 0 for v in vals]
                chars = []
                for l, c, r in lines:
                    options = {leg(2*x[c]+s*(x[l]+x[r]), p) for s in (1, -1)}
                    options.discard(0)
                    assert len(options) <= 1
                    chars.append(next(iter(options), 0))
                assert chars.index(0) == k and chars.count(0) == 1
                B, C, D, left, right = chars
                if k == 0:
                    assert p % 4 == 1 and C*D == left*right
                elif k in (1, 2):
                    assert p % 8 == 1 and left == right
                    assert (B*pow(2, (p-1)//4, p)-(C+D)) % p == 0
                else:
                    assert leg(2, p) == 1 and B == C == D
                tests += 1
    print("Seven-cell residue checks", tests)


def signs(x, y):
    L = x*x+y*y
    f = factor(L)
    assert all(p % 8 == 1 or (p % 8 == 5 and not e % 2) for p, e in f.items())
    a = prod(p for p, e in f.items() if e % 2)
    half = sum(e//2 for p, e in f.items() if p % 8 == 5)
    q = prod(1 if pow(2, (p-1)//4, p) == 1 else -1
             for p, e in f.items() if p % 8 == 1 and e % 2)
    assert q == (-1)**(y//4+half)
    further = (half % 2 == 0 or
               any(p % 8 == 5 and leg(a, p) == 1 for p in f))
    return q == 1, further


def examples(full):
    for x, y in [(4667, 644), (4953, 196)]:
        L = x*x+y*y
        assert gcd(x, y) == 1 and passes(x, y, full)
        assert signs(x, y) == (False, True)
        assert factor(L)[5] == 4 and leg(L//625, 5) == -1
        assert contradiction(system(x, y)[0]) is None and brute(x, y)
        print("Extra exclusion", x, y, L, factor(L))

    counts = Counter()
    survivors = []
    for x in range(1, 1001, 2):
        for y in range(4, 1001, 4):
            if gcd(x, y) > 1 or not passes(x, y, full):
                continue
            L = x*x+y*y
            if any(p % 8 == 5 and v % 2 for p, v in factor(L).items()):
                continue
            first, second = signs(x, y)
            if isqrt(L)**2 == L:
                assert first and second
                continue
            linear = contradiction(system(x, y)[0]) is None
            counts[first, second, linear] += 1
            if first and second and linear:
                survivors.append((x, y))
    assert sum(counts.values()) == 84
    assert survivors == [(231, 16), (289, 320), (371, 920), (563, 920), (895, 336)]
    print("quartic, further, linear", dict(counts))
    print("remaining", survivors)


if __name__ == "__main__":
    local(10000)
    examples(table()[1])
