"""Checks for edge-local-global.md and edge-density.md. No external packages.

Run edge_local.cpp first, then pipe its standard output to this program.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from math import gcd, isqrt, lcm
import sys
from audit_edge_ratios import Q, forbidden

if not __debug__:
    raise SystemExit("Use Python without -O")


@lru_cache(20000)
def factor(n):
    assert n > 0
    result = {}
    p = 2
    while p*p <= n:
        if n % p == 0:
            result[p] = 0
            while n % p == 0:
                result[p] += 1
                n //= p
        p += 1 if p == 2 else 2
    if n > 1:
        result[n] = 1
    return result


def leg(n, p):
    a = pow(n, (p-1)//2, p)
    return a if a <= 1 else -1


def checks(x, y):
    """Rows of the F2 linear system for the diagonal squareclass."""
    assert x % 2 == 1 and not y % 2 and gcd(x, y) == 1
    variables = [p for p in factor(x*y) if p % 8 in (1, 7)]
    rows = [(p, 1) for p in factor(x*x+y*y)]
    rows.extend((p, leg(2, p)) for p in factor(abs(x*x-y*y)) if p % 4 == 1)
    return variables, rows


def survives(x, y):
    variables, rows = checks(x, y)
    pivot = {}
    for p, rhs in rows:
        mask = sum(1 << j for j, q in enumerate(variables) if leg(q, p) == -1)
        while mask:
            i = mask.bit_length()-1
            if i not in pivot:
                pivot[i] = mask, rhs
                break
            mask ^= pivot[i][0]
            rhs *= pivot[i][1]
        else:
            if rhs == -1:
                return False
    return True


def slow(x, y):
    variables, rows = checks(x, y)
    candidates = [1]
    for q in variables:
        candidates += [q*d for d in candidates]
    return any(all(leg(d, p) == a for p, a in rows) for d in candidates)


def table():
    full, diag = defaultdict(set), defaultdict(set)
    for line in sys.stdin:
        field = line.split()
        if len(field) == 3 and field[0] in ("diag", "full"):
            (diag if field[0] == "diag" else full)[int(field[1])].add(int(field[2]))
    assert diag == {7: {2, 3, 4, 5}, 23: {2, 11, 12, 21}, 47: {5, 19, 28, 42}}
    assert full == {p: forbidden(p) for p in Q}
    assert sum(map(len, full.values())) == 484
    return diag, full


def passes(x, y, bad):
    return all(y % p == 0 or x*pow(y, -1, p) % p not in r for p, r in bad.items())


def verify_examples(bad):
    for x, y in [(557, 472), (729, 104), (773, 192), (741, 1184)]:
        n = x*x+y*y
        assert isqrt(n)**2 != n and all(p % 8 == 1 for p in factor(n))
        assert not y % 8 and passes(x, y, bad)
        assert (x*x-y*y) % 5 == 0
        assert not any(q % 8 in (1, 7) for q in factor(x*y))
        assert not survives(x, y)
        print("local example", x, y, n, factor(n))
    # For x=1, y=4^j the norm condition is automatic, also for very large j.
    exponents = [j for j in range(1, 1001)
                 if all(pow(4, j, p) not in r for p, r in bad.items())]
    assert exponents == [132, 162, 408, 552, 618, 723, 735, 960]
    print("first exponents", exponents)
    assert lcm(*(q-1 for q in Q)) % 2 == 0


def local_character_check():
    """Check the two Gaussian comparisons over the split residue fields."""
    n = 0
    for p in range(5, 300, 4):
        if factor(p) != {p: 1}:
            continue
        roots = [i for i in range(1, p) if (i*i+1) % p == 0]
        assert len(roots) == 2
        for y in [1, p-1, *roots]:  # normalize x to one
            diff = (1-y*y) % p == 0
            for t in range(p+1):
                a, b = (t, 1) if t < p else (1, 0)
                ratios = []
                for i in roots:
                    alpha = (b + (-i if diff else i)*y*a) % p
                    beta = (a+i*y*b) % p
                    if alpha:
                        ratios.append(leg(alpha*beta, p))
                assert ratios and set(ratios) == {leg(2, p) if diff else 1}
                n += 1
    print("Gaussian residue checks", n)


def census(bound, diag, full):
    counts = Counter()
    for x in range(1, bound+1, 2):
        for y in range(4, bound+1, 4):
            if gcd(x, y) != 1 or not passes(x, y, diag):
                continue
            n = x*x+y*y
            if any(p % 8 == 5 and v % 2 for p, v in factor(n).items()):
                continue
            test = survives(x, y)
            assert test == slow(x, y)
            if isqrt(n)**2 == n:
                assert test  # t=1
                continue
            counts["diagonal"] += 1
            counts["diagonal rejected"] += not test
            if passes(x, y, full):
                counts["full"] += 1
                counts["full rejected"] += not test
    print("opposite parity, nonsquare norm, box", bound, dict(counts))


if __name__ == "__main__":
    diag, full = table()
    verify_examples(full)
    local_character_check()
    census(1000, diag, full)
