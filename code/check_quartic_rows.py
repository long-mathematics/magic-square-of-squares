"""Exact checks for notes/quartic-rows.md. Run with Python 3 and SymPy."""
from itertools import product

import sympy as sp

assert __debug__, "Run with assertions enabled"
i, k = sp.I, sp.sqrt(2)
p, s = sp.symbols("p s")


def traces():
    def sextic(c):
        return sp.expand(sp.prod(
            s-a*(1-c*p**2) if a*a == c else (s-a*(1-c*p**2))**2-8*p**2
            for a in (1, -1, i, -i)))

    f, g = sextic(1), sextic(-1)
    result = 2**26*p**8*(p**4-4)**2*(4*p**4-1)**2*(p**4+1)**6*(p**8+194*p**4+1)**2
    assert sp.expand(sp.resultant(f, g, s)-result) == 0
    assert 194**2-4 == 112**2*3
    for q in (k, i*k, k/2, i*k/2, (1+i)/k, (1-i)/k):
        a = sp.expand(q*q)
        h = sp.gcd(f.subs(p, q), g.subs(p, q), s, extension=[i, k])
        target = (s*s-a/2 if a not in (i, -i)
                  else (s*s-2*a)*(s*s+2*a)*(s*s-18*a))
        assert sp.Poly(h, s, extension=[i, k]).monic() == sp.Poly(target, s, extension=[i, k])
    print("Trace resultant and all common-root lists passed")


def torsion():
    for A in (-1, 1):
        for prime, order in [(5, 640), (13, 28800)]:
            trace = -sum(sp.legendre_symbol(x**3+A*x, prime) for x in range(prime))
            assert ((prime+1)**2-trace**2)*((prime-1)**2+trace**2) == order
    for c, sign in product((-1, 1), repeat=2):
        A = 4*c
        x2 = A*(-1+sign*2*i)/5
        assert sp.expand(5*x2**2+2*A*x2+A**2) == 0
        b = sp.cancel(16*x2/(x2+A)**2)
        assert b in (c*(1+2*i), c*(1-2*i))
    print("Torsion reductions and 5-eigenpoint coordinates passed")


def graphs():
    # Exact equality cases in the square tests when 2 is nonsquare.
    # Distinct labels 1, B and an independent parameter give signed
    # representatives for all equality patterns. Weighted cross zeros
    # and the 12 edge are impossible.
    B = 17
    seen = set()
    for C, D in product((1, -1, B, -B, 23, -23, 37), repeat=2):
        tests = {"13": 1-C, "14": 1-D, "23": B-C, "24": B+D}
        if any(v == 0 and w != 0 for v, w in (
                (1-C, C-D), (1-D, C-D), (B-C, C+D), (B+D, C+D))):
            continue
        edges = {j for j, v in tests.items() if not v}
        if C in (D, -D):
            edges.add("34")
        seen.add(tuple(sorted(edges)))
    assert seen == {(), ("34",), ("13", "14", "34"), ("23", "24", "34")}
    print("Equality patterns passed")


def family():
    t = sp.Symbol("t")
    d = [sp.S.One, 1/t, sp.S.One, sp.S.One]
    b = [0, 1, 3, 9]
    rows = [(-1, -1, 1, 0), (-1, 1, 0, 1), (2, 0, -1, -1), (0, 2, -1, 1)]
    assert 2*13**4-1 == 239**2
    rad = [1-13**4, 1+13**4, 2*13**4+1]
    for m, q in enumerate([5, 14281, 11]):
        assert sp.isprime(q)
        assert [sp.factorint(abs(r)).get(q, 0) for r in rad] == [int(j == m) for j in range(3)]
    assert sp.Rational(5, 2)**2-4 == sp.Rational(9, 4)
    n = 0
    for row in rows:
        slots = [j for j in range(4) if row[j]]
        for flip in [None]+slots:
            signs = [(-1 if j == flip else 1) for j in range(4)]
            coeff = [row[j]*signs[j] for j in range(4)]
            # Direct leading terms at infinity, then at the marked place.
            if sum(coeff) == 0:
                assert sum(row[j]*(b[j]-1) for j in slots) in (-12, 6)
            if flip is None:
                x, y = [sum(row[j]*d[j]**e for j in slots) for e in (4, -4)]
                assert sp.cancel(x*y) == [1, 1, 0, 4][rows.index(row)]
                if sp.cancel(x*y) == 0:
                    assert x == y == 0 and sum(row[j]*b[j] for j in slots) == -12
            else:
                pair = [j for j in slots if j != flip]
                z = sp.expand(coeff[flip]*sum(row[j]*d[j]**(-4) for j in pair))
                if z == 0:
                    assert sum(row[j]*d[j]**4 for j in pair) == 0
                else:
                    assert z in {sign*sp.expand(u) for sign in (1, -1)
                                 for u in (1, 4, 1+t**4, 1-t**4, 2*t**4+1, 2*t**4-1)}
            n += 1
    assert n == 16
    print("All sixteen leading tests and the degree-eight example passed")


if __name__ == "__main__":
    traces()
    torsion()
    graphs()
    family()
