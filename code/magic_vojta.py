#!/usr/bin/env python3
"""Build the effective Vojta instance, or process an externally supplied cut.

The default audit and generators require only Python 3.10+. Processing a
cut and running the algebra tests require SageMath. No Vojta solver is here.
"""
import argparse
from fractions import Fraction
from itertools import combinations, product
from functools import reduce
from math import gcd, isqrt, lcm, prod
import json

CELLS = tuple(product((-1, 0, 1), repeat=2))
GRID = (7, 0, 5, 2, 4, 6, 3, 8, 1)
INDEX = range(9)
TRIPLES = [frozenset((u, v, w)) for u, v, w in combinations(INDEX, 3)
           if all(CELLS[u][j]+CELLS[w][j] == 2*CELLS[v][j] for j in (0, 1))]
HITS = [s for s in combinations(INDEX, 4) if all(t.intersection(s) for t in TRIPLES)]


def term(c, *indices):
    return (list(indices), [(c, 1)])


def mono(*indices):
    return [term(1, *indices)]


def recipe(outputs):
    return [(0, [], [], outputs)]


def instance(degree=1, root_discriminant=1):
    if min(degree, root_discriminant) < 1:
        raise ValueError("Both bounds must be positive integers.")
    # z_4 = 1, a = z_7^2 - 1, b = z_5^2 - 1, t = 1/(z_0 z_8).
    equations = [[term(1, 4), term(-1)], [term(1, 9, 0, 8), term(-1)]]
    for k, (i, j) in enumerate(CELLS):
        if k not in (4, 7, 5):
            equations.append([term(1, k, k), term(i+j-1),
                              term(-i, 7, 7), term(-j, 5, 5)])
    embedding = [mono(k, *s) for k in INDEX for s in HITS]
    height = (recipe([mono(k, k, k) for k in INDEX]), recipe([mono()]))
    contact = ([], True, [(recipe(embedding), [mono()])])
    patch = ((10, equations), (height, height, contact))
    field = [(0, 1), (1, 1)]  # the polynomial X for alpha = 0
    return (((field, [patch]), (degree, (1, 2))), -root_discriminant.bit_length())


def lean(x):
    if isinstance(x, tuple):
        return '(' + ', '.join(map(lean, x)) + ')'
    if isinstance(x, list):
        return '[' + ', '.join(map(lean, x)) + ']'
    return str(x).lower()


def audit():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    assert instance(4, 512)[0][1] == (4, (1, 2)) and instance(4, 512)[1] == -10
    assert len(TRIPLES) == 8 and len(HITS) == 28
    assert all(t & {0, 4, 8} for t in TRIPLES)
    # Independently find collinear triples by determinant.
    def det(u, v, w):
        (i, j), (k, m), (r, s) = (CELLS[h] for h in (u, v, w))
        return (k-i)*(s-j) - (r-i)*(m-j)
    assert [frozenset(t) for t in combinations(INDEX, 3) if not det(*t)] == TRIPLES
    for pair in combinations(INDEX, 2):
        assert any(set(pair).isdisjoint(s) for s in HITS)
    for t in TRIPLES:
        for k in t:
            assert any(t.intersection(s) == {k} for s in HITS)
    assert sorted(GRID) == list(INDEX)
    for line in TRIPLES:
        assert all(sum(CELLS[GRID[i]][j] for i in line) == 0 for j in (0, 1))
    ((field, [(chart, packet)]), params), c = instance()
    assert field == [(0, 1), (1, 1)] and params == (1, (1, 2)) and c == -1
    assert chart[0] == 10 and len(chart[1]) == 8
    assert packet[0] == packet[1] and len(packet[2][2][0][0][0][3]) == 252
    # Check all six affine identities at the level of coefficients of 1,a,b.
    for eq in chart[1][2:]:
        total = [0, 0, 0]
        for ids, [(num, den)] in eq:
            assert den == 1 and (not ids or len(ids) == 2 and ids[0] == ids[1])
            vec = (1, *CELLS[ids[0]]) if ids else (1, 0, 0)
            total = [x+num*y for x, y in zip(total, vec)]
        assert total == [0, 0, 0]
    print("Passed: 8 triples, 28 quartics, 36 pair tests, 24 node directions,"
          " 8 magic lines, 6 quadrics, 252 embedding coordinates.")


def decode(cut):
    # Match Poly.val, including dropping out-of-range variables, at alpha = 0.
    patch, polynomial = cut
    if patch != 0:
        raise ValueError("Only patch 0 exists.")
    for ids, coeff in polynomial:
        if any(type(i) is not int or i < 0 for i in ids):
            raise ValueError("Variable indices must be natural numbers.")
        if coeff and coeff[0][1] and all(i < 10 for i in ids):
            yield ids, Fraction(*coeff[0])


def sign_coefficients(cut, ring):
    a, b = ring.gens()
    forms = [1+i*a+j*b for i, j in CELLS]
    terms = list(decode(cut))
    power = max((ids.count(9) for ids, c in terms if c), default=0)
    result = {}
    for ids, c in terms:
        if not c:
            continue
        exps = [ids.count(i) for i in INDEX]
        exps[4] = 0
        for i in (0, 8):
            exps[i] += power - ids.count(9)
        mask = tuple(i for i, e in enumerate(exps) if e % 2)
        part = ring(c) * prod(f**(e//2) for e, f in zip(exps, forms))
        result[mask] = result.get(mask, ring.zero()) + part
    result = {k: v for k, v in result.items() if v}
    if not result:
        raise ValueError("Cut vanishes identically on the patch. Properness fails.")
    return result


def primitive_grid(a, b):
    vals = [1+i*a+j*b for i, j in CELLS]
    if len(set(vals)) != 9 or min(vals) <= 0:
        return None
    # Sage QQ exposes numerator and denominator as methods. Convert them
    # explicitly before using Python's integer square root.
    vals = [Fraction(int(q.numerator()), int(q.denominator()))
            if callable(q.numerator) else Fraction(q) for q in vals]
    if not all(isqrt(n)**2 == n for q in vals for n in (q.numerator, q.denominator)):
        return None
    roots = [Fraction(isqrt(q.numerator), isqrt(q.denominator)) for q in vals]
    scale = lcm(*(q.denominator for q in roots))
    ints = [int(q*scale) for q in roots]
    g = gcd(*ints)
    return tuple((ints[k]//g)**2 for k in GRID)


def invariant_equations(coeffs):
    """Descend a certified cut to s=a^2+b^2, p=a^2*b^2 on the distinct locus."""
    from sage.all import PolynomialRing, QQ
    ring = PolynomialRing(QQ, names=('s', 'p'))
    s, p = ring.gens()
    a, b = next(iter(coeffs.values())).parent().gens()
    equations = set()
    # Write X^n as u + X*v modulo X^2-s*X+p. Here X=a^2 and Y=b^2=s-X.
    powers = [(ring.one(), ring.zero())]
    for f in coeffs.values():
        q, rem = f.quo_rem(a*b)
        if rem:
            raise ValueError("Cut fails the necessary ab divisibility test.")
        parts = {}
        for (i, j), c in q.dict().items():
            m, n = i//2, j//2
            while len(powers) <= abs(m-n):
                u, v = powers[-1]
                powers.append((-p*v, u+s*v))
            u, v = powers[abs(m-n)]
            if n > m:
                u, v = u+s*v, -v
            k = (i % 2, j % 2)
            r, t = parts.get(k, (ring.zero(), ring.zero()))
            weight = c * p**min(m, n)
            parts[k] = (r+weight*u, t+weight*v)
        check = a.parent().zero()
        for (i, j), (u, v) in parts.items():
            equations.update(w for w in (u, v) if w)
            pair = (a*a+b*b, a*a*b*b)
            check += a**i * b**j * (u(*pair) + a*a*v(*pair))
        if check != q:
            raise ArithmeticError("Invariant reconstruction failed.")
    return sorted(equations)


def process(cut, *, check_axes=False):
    from sage.all import PolynomialRing, QQ
    ring = PolynomialRing(QQ, names=('a', 'b'))
    a, b = ring.gens()
    coeffs = sign_coefficients(cut, ring)
    if check_axes:
        print("Necessary equations in s,p:", invariant_equations(coeffs))
    # Signed permutations preserve the set of allowed (a,b).
    equations = {f(u, v) for f in coeffs.values()
                 for i, j in product((-1, 1), repeat=2)
                 for u, v in ((i*a, j*b), (i*b, j*a))}
    common = reduce(lambda x, y: x.gcd(y), equations)
    forms = [1+i*a+j*b for i, j in CELLS]
    excluded = forms + [x-y for x, y in combinations(forms, 2)]
    curves = [f for f, _ in common.factor() if not any(f.divides(e) for e in excluded)]
    residual = ring.ideal([f.quo_rem(common)[0] for f in equations])
    points, grids = [], set()
    if not residual.is_one():
        if residual.dimension() != 0:
            raise ArithmeticError("Expected a zero-dimensional residual ideal.")
        for x in residual.variety(ring=QQ):
            u, v = x[a], x[b]
            if common(u, v) == 0:  # already covered by the curve stage
                continue
            points.append((u, v))
            grid = primitive_grid(u, v)
            if grid:
                grids.add(grid)
    return coeffs, curves, sorted(points), sorted(grids)


def tests():
    audit()
    from sage.all import PolynomialRing, QQ
    ring = PolynomialRing(QQ, names=('a', 'b'))
    a, b = ring.gens()
    # Synthetic cuts exercise all branches. None is certified to contain solutions.
    cut = (0, [term(1, 9), term(1, 7), term(-1, 4)])
    assert sign_coefficients(cut, ring) == {(): 1, (0, 7, 8): 1, (0, 8): -1}
    assert process(cut)[1:] == ([], [], [])
    # a^2 - 1/9 and its transforms leave four rational points, all degenerate.
    cut = (0, [term(9, 7, 7, 7, 7), term(-18, 7, 7), term(8)])
    assert len(process(cut)[2]) == 4 and not process(cut)[3]
    cut = (0, [term(1, 7, 7), term(-1), term(1, 5, 5), term(-1)])
    assert process(cut)[1:] == ([], [(0, 0)], [])
    # a^2 + b^2 - 1/4 survives as a curve.
    cut = (0, [term(4, k, k, k, k) for k in (5, 7)]
           + [term(-8, k, k) for k in (5, 7)] + [term(7)])
    assert len(process(cut)[1]) == 1 and not process(cut)[2]
    # The union a*b=0 consists of repeated-entry lines.
    cut = (0, [term(1, 7, 7, 5, 5), term(-1, 7, 7), term(-1, 5, 5), term(1)])
    assert process(cut)[1:] == ([], [], [])
    assert invariant_equations(process(cut)[0]) == [1]
    # A synthetic cut with the forced axes and a full orbit of eight
    # distinct-entry candidates. None passes the rational square tests.
    # In the two sign components use 1225*(a^2+b^2)-74 and 1225*a^2*b^2-1.
    def power_terms(k, r):
        from math import comb
        return [(comb(r, j)*(-1)**(r-j), [k]*(2*j)) for j in range(r+1)]
    orbit = []
    for label, coeff, i, j in [(7, 1225, 3, 1), (7, 1225, 1, 3),
                               (7, -74, 1, 1), (5, 1225, 3, 3), (5, -1, 1, 1)]:
        for (u, x), (v, y) in product(power_terms(7, i), power_terms(5, j)):
            orbit.append(term(coeff*u*v, label, *x, *y))
    cs, curves, points, grids = process((0, orbit), check_axes=True)
    assert not curves and not grids and len(points) == 8
    assert all({abs(u), abs(v)} == {QQ(1)/7, QQ(1)/5} for u, v in points)
    s, p = PolynomialRing(QQ, names=('s', 'p')).gens()
    assert invariant_equations({(): a*b*(a*a+b*b-1)}) == [s-1]
    assert invariant_equations({(): a*b*(a**4+b**4)}) == [s*s-2*p]
    for i, j in product(range(9), repeat=2):
        assert invariant_equations({(): a**(i+1)*b**(j+1)})
    try:
        invariant_equations({(): a})
    except ValueError:
        pass
    else:
        raise AssertionError("Missing forced axis passed.")
    for eq in instance()[0][0][1][0][0][1]:
        try:
            sign_coefficients((0, eq), ring)
        except ValueError:
            continue
        raise AssertionError("An input equation did not reduce to zero.")
    print("Passed synthetic cuts and reduction of all eight patch equations.")


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--json', action='store_true', help='print (Input, C) as JSON arrays')
    group.add_argument('--lean', action='store_true', help='print Lean definition for the instance')
    group.add_argument('--test', action='store_true', help='include Sage tests on synthetic cuts')
    group.add_argument('--cut', type=argparse.FileType('r'), help='process a JSON Cut with Sage')
    parser.add_argument('--degree', type=int, default=1, help='root field degree bound for the request')
    parser.add_argument('--root-discriminant', type=int, default=1, help='integer root discriminant bound')
    args = parser.parse_args()
    if min(args.degree, args.root_discriminant) < 1:
        parser.error('Both bounds must be positive.')
    if not (args.json or args.lean) and (args.degree, args.root_discriminant) != (1, 1):
        parser.error('Field bounds are only for --lean and --json. Cut processing lists rational grids only.')
    request = instance(args.degree, args.root_discriminant)
    if args.json:
        print(json.dumps(request))
    elif args.lean:
        print('import OAI.NumberTheory.EffectiveVojta.Problem')
        print('open OAI.NumberTheory.EffectiveVojta')
        print('set_option maxRecDepth 8192 in\nset_option maxHeartbeats 2000000 in')
        print('def magicRequest : Input × ℤ :=\n  ' + lean(request))
    elif args.test:
        tests()
    elif args.cut:
        coeffs, curves, points, grids = process(json.load(args.cut), check_axes=True)
        print("Nonzero sign coefficients:", len(coeffs))
        print("Plane curves still requiring root lifts and analysis:", curves)
        print("Isolated rational plane candidates:", points)
        print("Primitive square grids from isolated points (row-major):", grids)
        print("Completeness requires a certified cut and processing all remaining curves.")
    else:
        audit()
