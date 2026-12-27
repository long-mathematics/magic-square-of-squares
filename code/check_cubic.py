"""Finite checks for notes/cubic-boundary.md. Run with Python 3 and SymPy."""

from fractions import Fraction
from itertools import combinations, product
from math import gcd

from sympy import I, Poly, QQ_I, cancel, conjugate, diff, expand, sqrt, symbols

assert __debug__, "Run without -O"
T = symbols("T", real=True)


def cubic_seeds():
    def poly(f):
        return Poly(f, T, domain=QQ_I)

    a = (1+I)/2
    seeds = [
        (T**3-I*T+1+I, -I*T**2-(1+I)*T+1, 11),
        (T**3+a*(T**2+T)+I, -I*T**2/2-(1+2*I)*T/2+(1-I)/2, 5),
    ]
    seen = set()
    for j, (f, y, w) in enumerate(seeds):
        assert poly(y**2+T**8-1).rem(poly(f)).is_zero
        g = expand(2*f).subs(I, 2)
        assert all(g.subs(T, b) % 5 != 0 for b in range(5))
        g = expand(2*f).subs(I, 4)
        assert g.subs(T, w) % 17 == 0 and diff(g, T).subs(T, w) % 17 != 0
        assert pow(1+w**4, 8, 17) == 16
        for k in range(4):
            h = f.subs(T, I**k*T)
            alt = conjugate(h) if j else cancel(T**3*h.subs(T, 1/T))
            seen.update((poly(h).monic(), poly(alt).monic()))
    assert len(seen) == 16
    print("16 distinct cubics, 32 closed points, both seed tests pass")


def maps():
    k = sqrt(2)
    r = k-1
    X = T + 2/T + 3
    for d in (-k, k):
        vv = ((T+1)**5-(T+1))*(T+d)**2/T**4
        assert cancel(vv-X*(X-1)*(X-3+2*d)) == 0
        assert cancel(diff(X, T)*T**2/(T+d)-(T-d)) == 0
    assert expand((1+r)**2-2) == expand((1-r)**2-2*r**2) == 0
    for p, root, size in [(73, 32, 72), (97, 14, 88)]:
        assert (root**2-2) % p == (p-1) % 24 == 0
        assert 1+sum((x*(x-1)*(x-(root-1)**2)-y*y) % p == 0
                     for x, y in product(range(p), repeat=2)) == size
    assert gcd(72, 88) == 8
    print("Two quotient maps and the reduction bounds over Q(zeta_24) pass")


def dyadic():
    # Residue ring of Z[sqrt(2)] modulo 8.
    def mul(x, y):
        a, b = x
        c, d = y
        return (a*c+2*b*d) % 8, (a*d+b*c) % 8

    def sub(x, y):
        return tuple((i-j) % 8 for i, j in zip(x, y))

    squares = {mul(x, x) for x in product(range(8), repeat=2)}
    products = {mul(sub(mul((3, 0), b), a), sub(a, mul((9, -6), b)))
                for a, b in product(squares, repeat=2) if a[0] % 2 or b[0] % 2}
    assert len(squares) == 8 and squares.isdisjoint(products)
    print("Dyadic obstruction passes for every primitive pair modulo 8")


def signs():
    rows = ((-1, -1, 1, 0), (-1, 1, 0, 1), (2, 0, -1, -1), (0, 2, -1, 1))
    b = (0, 1, 3, 9)
    assert [sum(x*y for x, y in zip(row, b)) for row in rows] == [2, 10, -12, 8]
    shift = sum(range(1, 9))
    shifted = [sum(x*(y-shift) for x, y in zip(row, b)) for row in rows]
    assert shifted == [38, -26, -12, -64]
    for s in product((-1, 1), repeat=4):
        edges = set()
        for row in rows:
            for j, k in combinations([m for m in range(4) if row[m]], 2):
                i, = (m for m in range(4) if row[m] and m not in (j, k))
                B = row[j]*s[j]+row[k]*s[k]
                if B == 0:
                    edges.add((j, k))
                else:
                    assert abs(row[i]*B) in {1, 2, 3, 4}
        assert {(0, 1), (2, 3)} <= edges and len(edges) >= 3
        # Coefficients in the four unit cross tests after normalizing
        # V1=1, V2=s2/s1, V4=(s4/s3)*V3, up to an overall sign.
        assert {-1, -s[3]*s[2], -s[1]*s[0], s[3]*s[2]*s[1]*s[0]} == {-1, 1}
    print("All sign rows, cross tests and cancellation graphs pass")



def connected_rows():
    # Simple paths in a connected 4-vertex graph have at most 3 edges
    # with ratios from +/-1, +/-2, +/-1/2. Check every resulting tuple.
    values = [sign * Fraction(2)**j for j in range(-3, 4) for sign in (1, -1)]
    count = 0
    for b, c, d in product(values, repeat=3):
        tests = {(0, 1): (1+b, 1-b), (2, 3): (2*(c+d), 2*(c-d)),
                 (0, 2): (1-c, 2-c), (0, 3): (1-d, 2-d),
                 (1, 2): (b-c, 2*b-c), (1, 3): (b+d, 2*b+d)}
        reached = {0}
        for _ in range(3):
            for edge, pair in tests.items():
                if 0 in pair and reached.intersection(edge):
                    reached.update(edge)
        if len(reached) != 4:
            continue
        count += 1
        assert abs(b) in (1, 2, Fraction(1, 2))
        if abs(b) == 1:
            assert abs(c) in (1, 2) and abs(d) in (1, 2)
        # 2 is square from b itself or 1 +/- b. Some test yields
        # a signed power of two times 3.
        assert any(abs(v) in {3*Fraction(2)**j for j in range(-3, 4)}
                   for pair in tests.values() for v in pair)
    assert count == 40
    print(count, "connected normalized tuples pass")


if __name__ == "__main__":
    cubic_seeds()
    maps()
    dyadic()
    signs()
    connected_rows()
