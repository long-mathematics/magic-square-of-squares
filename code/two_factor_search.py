"""Two-factor enumeration for notes/two-factor-search.md.

Requires SageMath 10.9. Uses exact arithmetic. This is a reference algorithm,
including a modular filter, with no cutoff on the exponents of center primes.
"""
from argparse import ArgumentParser
from collections import defaultdict
from functools import cache
from itertools import combinations, product
from math import gcd, isqrt, lcm
from sage.all import PolynomialRing, QQ

FULL = tuple((1, *t) for t in product((1, -1), repeat=3))
ZERO = tuple(t for t in product((-1, 0, 1), repeat=4)
             if t.count(0) == 1 and next(v for v in t if v) == 1)
DIR = FULL + ZERO
ONE = (1, 0)
RING = PolynomialRing(QQ, names=("X", "Y"))
X, Y = RING.gens()
AUX = (127, 191, 79, 103, 71, 167, 223, 239, 151, 271, 311, 359)


def mul(z, w):
    a, b = z
    c, d = w
    return a*c-b*d, a*d+b*c


def signed(z, u):
    return (z[0], u*z[1]) if u else ONE


def oriented(z, row):
    return [signed(z, a) for a in row]


def times(zs, ws):
    return [mul(z, w) for z, w in zip(zs, ws)]


def phase(a, b):
    # ((a+ib)/(a-ib))^2
    c = QQ(a*a+b*b)**2
    x, y = a*a-b*b, 2*a*b
    return (x*x-y*y)/c, (2*x*y)/c


def triples():
    for j, s in enumerate(ZERO, 8):
        pair = [i for i, r in enumerate(FULL)
                if abs(sum(a*b for a, b in zip(r, s))) == 3]
        assert len(pair) == 2
        # The missing full vector is 2s-r up to independent signs.
        i, k = pair
        r = FULL[i]
        sign = sum(a*b for a, b in zip(r, s))//3
        v = tuple(2*sign*b-a for a, b in zip(r, s))
        assert v in (FULL[k], tuple(-x for x in FULL[k]))
        yield i, j, k


def coset_map(r, s):
    """Return the two free coordinates, plus a parity bit when needed."""
    a = next(j for j in range(4) if r[j])
    t = tuple(u-v*s[a]*r[a] for u, v in zip(s, r))
    b = min((j for j in range(4) if t[j]), key=lambda j: abs(t[j]))
    d = abs(t[b])
    assert d in (1, 2) and all(x % d == 0 for x in t)
    c, e = (j for j in range(4) if j not in (a, b))

    def project(v, m):
        y = v[a]*r[a]
        u = v[b]-y*r[b]
        w = (u-u % d)//t[b]
        return ((v[c]-y*r[c]-w*t[c]) % m, (v[e]-y*r[e]-w*t[e]) % m, u % d)
    return project


@cache
def local_data(p):
    """Powers in the group of squares of the finite norm-one circle."""
    assert p % 4 == 3 and all(p % u for u in range(2, isqrt(p)+1))
    m = (p+1)//2
    for a in range(1, p):
        u = pow(1+a*a, -1, p)
        z = ((1-a*a)*u % p, 2*a*u % p)
        z = mul(z, z)
        v, table = ONE, {}
        while v not in table:
            table[v] = len(table)
            v = tuple(c % p for c in mul(z, v))
        if len(table) == m:
            break
    assert len(table) == m and v == ONE
    sin = defaultdict(list)
    for (_, y), j in table.items():
        sin[y].append(j)
    points = []
    for a, b in product(list(sin), repeat=2):
        points.extend(product(sin[a], sin[b], sin[(a+b) % p], sin[(a-b) % p]))
    return table, tuple(points)


@cache
def local_test(i, j, p):
    table, points = local_data(p)
    m = len(table)
    proj = coset_map(DIR[i], DIR[j])
    good = {proj(v, m) for v in points}

    def allowed(residual):
        v = tuple(table[(int(x % p), int(y % p))] for x, y in residual)
        return proj(v, m) in good
    return allowed


def linear_system(vals):
    a, b, c, d = vals
    return a+b-c, a-b-d


def polynomials(r, s, residual):
    # The parameter 0 represents +1. Actual omitted phases have real part
    # 1 modulo 4, so neither of the omitted parameters represents -1.
    vals = []
    for v, w, z in zip(r, s, residual):
        L = (1-X*X if v else 1+X*X, 2*v*X)
        M = (1-Y*Y if w else 1+Y*Y, 2*w*Y)
        vals.append(mul(mul(z, L), M)[1])
    return linear_system(vals)


def rational_zeroes(f):
    return f.univariate_polynomial().roots(QQ, multiplicities=False)


def isolated(f, g):
    """All isolated common rational zeros in the affine parameter chart."""
    if not f or not g:
        return
    h = f.gcd(g)
    f, g = f//h, g//h
    if f.is_constant() or g.is_constant():
        return
    res = f.resultant(g, Y)
    assert res
    for x in rational_zeroes(res):
        a, b = f(X=x), g(X=x)
        assert a or b
        for y in rational_zeroes(a if a else b):
            if h(x, y) and not f(x, y) and not g(x, y):
                yield x, y


def point(t):
    return (1-t*t)/(1+t*t), 2*t/(1+t*t)


def candidates(r, s, residual):
    for x, y in isolated(*polynomials(r, s, residual)):
        yield times(residual, times(oriented(point(x), r), oriented(point(y), s)))


def decode(units, bound):
    offsets = [QQ(z[1]) for z in units]
    assert not any(linear_system(offsets))
    vals = [QQ(1)] + [1+sign*x for x in offsets for sign in (1, -1)]
    if len(set(vals)) != 9 or min(vals) <= 0 or not all(v.is_square() for v in vals):
        return None
    e = lcm(*(int(v.sqrt().denominator()) for v in vals))
    if e > bound:
        return None
    return (e, *(int(e*e*d) for d in offsets[:2]))


def floor_power(b, n, d):
    lo, hi, z = 0, b+1, b**n
    while hi-lo > 1:
        mid = (hi+lo)//2
        if mid**d <= z:
            lo = mid
        else:
            hi = mid
    return lo


def factors(cap):
    yield 1, ONE
    for a in range(1, isqrt(cap)+1, 2):
        for b in range(2, isqrt(cap-a*a)+1, 2):
            if gcd(a, b) == 1:
                t = phase(a, b)
                yield a*a+b*b, t
                yield a*a+b*b, signed(t, -1)


def tuples(ids, cap, residual):
    if not ids:
        yield residual
        return
    i = ids[0]
    for n, t in factors(cap):
        new = times(residual, oriented(t, DIR[i])) if n > 1 else residual
        yield from tuples(ids[1:], cap//n, new)


def search(bound, full_only):
    limit = floor_power(bound, 3, 4) if full_only else floor_power(bound, 9, 10)
    tasks = list(triples())
    if not full_only:
        tasks.extend(combinations(range(8, 24), 2))
    counts = [0, 0, 0]
    answers = set()
    for ids in tasks:
        i, j = ids[:2]
        r, s = DIR[i], DIR[j]
        keep = [k for k in range(8 if full_only else 24) if k not in ids]
        for z in tuples(keep, limit, [ONE]*4):
            counts[0] += 1
            if not all(local_test(i, j, p)(z) for p in AUX):
                continue
            counts[1] += 1
            for units in candidates(r, s, z):
                counts[2] += 1
                hit = decode(units, bound)
                if hit:
                    answers.add(hit)
    print("residual tuples, solver calls, rational lifts", counts)
    print("primitive solutions (center root, a, b)", sorted(answers))
    return answers


def test():
    assert len(FULL) == 8 and len(ZERO) == 16
    counts = [0]*24
    for t in triples():
        for i in t:
            counts[i] += 1
    assert counts == [4]*8+[1]*16
    for k in range(1, 50):
        for j in range(-k, k+1):
            f, z = abs(j), k-abs(j)
            assert f+z == k and (1 if j >= 0 else -1)*f == j
    # Start at a genuine repeated-entry square with a=0, b=-24/25.
    # For every pair, divide out two prescribed phases. At every nonsingular
    # parameter pair the exact solve must recover this particular witness.
    u, v = phase(1, 2), phase(3, 2)
    P = [ONE, u, u, signed(u, -1)]
    assert not any(linear_system([w[1] for w in P])) and not decode(P, 100)
    x, y = u[1]/(1+u[0]), v[1]/(1+v[0])
    assert point(x) == u and point(y) == v
    recovered = pairs = 0
    for i, j in combinations(range(24), 2):
        r, s = DIR[i], DIR[j]
        z = times(P, times(oriented(signed(u, -1), r), oriented(signed(v, -1), s)))
        assert all(local_test(i, j, p)(z) for p in (7, 11, 19))
        f, g = polynomials(r, s, z)
        assert f(x, y) == g(x, y) == 0
        jac = f.derivative(X)*g.derivative(Y)-f.derivative(Y)*g.derivative(X)
        if jac(x, y):
            assert P in list(candidates(r, s, z))
            recovered += 1
        pairs += 1
    print("direction pairs", pairs, "nonsingular witness recoveries", recovered)
    assert pairs == 276 and recovered == 247
    assert list(isolated((X+Y)*(X-1), (X+Y)*(Y-2))) == [(1, 2)]
    assert floor_power(10_000_000_000, 9, 10) == 1_000_000_000
    assert floor_power(10_000, 3, 4) == 1_000


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    parser = ArgumentParser()
    parser.add_argument("--bound", type=int)
    parser.add_argument("--full-only", action="store_true")
    args = parser.parse_args()
    test()
    if args.bound is not None:
        assert args.bound >= 1
        search(args.bound, args.full_only)
