#!/usr/bin/env python3
"""Local checks of notes/eight-progressions.md. Standard library only."""
from itertools import product
from math import gcd, isqrt

COORDS = list(product((-1, 0, 1), repeat=2))
# Each line lists the cell indices in COORDS, with the middle root second.
TRIPLES = {
    "A": (1, 4, 7), "B": (3, 4, 5), "C": (0, 4, 8), "D": (2, 4, 6),
    "R-": (0, 1, 2), "R+": (6, 7, 8), "S-": (0, 3, 6), "S+": (2, 5, 8)
}


def chi(x, p):
    v = pow(x, (p-1)//2, p)
    return -1 if v == p-1 else v


def character(roots, triple, p):
    u, v, w = (roots[i] for i in triple)
    assert (u*u+w*w-2*v*v) % p == 0
    # The omitted denominator 4 is square.
    left = chi(2*v+u+w, p)
    right = chi(2*v-u-w, p)
    if left and right:
        assert left == right
    return left or right


def check_local(maximum):
    tests = 0
    for p in range(3, maximum+1, 2):
        if any(p % d == 0 for d in range(2, isqrt(p)+1)):
            continue
        square_roots = {x*x % p: x for x in range(p)}
        if 2 in square_roots:
            eta = (-1)**((p*p-1)//16)
            assert chi(2+square_roots[2], p) == eta
        if p % 8 == 1:
            quartic = chi(square_roots[2], p)
            assert (quartic-pow(2, (p-1)//4, p)) % p == 0
            assert chi(1+square_roots[p-1], p) == quartic*eta
        for label, (first, middle, last) in TRIPLES.items():
            # A representative of the plane point at which this triple vanishes.
            x, y = COORDS[middle]
            u, v = COORDS[last]
            a, b = v-y, x-u
            entries = [((i-x)*a+(j-y)*b) % p for i, j in COORDS]
            assert [i for i, z in enumerate(entries) if not z] == [first, middle, last]
            # All nonzero entries square, after scaling by one nonzero entry.
            unit = next(z for z in entries if z)
            entries = [z*pow(unit, -1, p) % p for z in entries]
            if any(z not in square_roots for z in entries):
                continue
            if label in ("C", "D"):
                assert p % 8 == 1
            elif label in ("A", "B"):
                assert p % 4 == 1
            else:
                assert p % 8 in (1, 7)
            for signs in product((-1, 1), repeat=6):
                choices = iter(signs)
                roots = [next(choices)*square_roots[z] if z else 0 for z in entries]
                values = {key: character(roots, triple, p)
                          for key, triple in TRIPLES.items()}
                assert [key for key, v in values.items() if not v] == [label]
                A, B, C, D, r, t, s, u = values.values()
                if label == "A":
                    assert r*t == C*D == chi(2, p)*s*u
                    if p % 8 == 1:
                        assert r == t == B == C == D and s == u
                if label == "B":
                    assert s*u == C*D == chi(2, p)*r*t
                    if p % 8 == 1:
                        assert s == u == A == C == D and r == t
                if label in ("C", "D"):
                    assert r == t == s == u == C+D
                    assert A == B == quartic*r
                if label.startswith("R"):
                    assert A == C == D and A*B == eta
                    if p % 8 == 1:
                        assert s == u == A and r+t == B*quartic
                if label.startswith("S"):
                    assert B == C == D and A*B == eta
                    if p % 8 == 1:
                        assert r == t == B and s+u == A*quartic
                tests += 1
    print("Local sign choices checked through", maximum, "=", tests)
    return tests


def check_center(maximum):
    """Unit offsets at a prime of the center, scaling the step a to 1."""
    tested = 0
    for p in range(5, maximum+1, 4):
        if any(p % d == 0 for d in range(2, isqrt(p)+1)):
            continue
        roots = {x*x % p: x for x in range(p)}
        I = roots[p-1]
        for b in range(2, p-1):
            squares = [(i+j*b) % p for i, j in COORDS]
            if not all(n in roots for n in squares):
                continue
            for signs in product((-1, 1), repeat=8):
                choices = iter(signs)
                x = [next(choices)*roots[n] if n else 0 for n in squares]
                s = 1 if (x[0]-I*x[8]) % p == 0 else -1
                t = 1 if (x[2]-I*x[6]) % p == 0 else -1
                r = character(x, TRIPLES["R-"], p)*character(x, TRIPLES["R+"], p)
                u = character(x, TRIPLES["S-"], p)*character(x, TRIPLES["S+"], p)
                assert r*u == chi(2, p)
                assert (r, u) == ((-s*t, s*t) if p % 8 == 5 else (1, 1))
                tested += 1
    print("Unit-offset sign choices through", maximum, "=", tested)


def check_triple():
    # Every primitive Pythagorean triangle from these parameters, with both
    # signs and orders of the two legs, several nonprimitive scalings as well.
    count = 0
    for m in range(2, 50):
        for n in range(1, m):
            if gcd(m, n) > 1 or (m-n) % 2 == 0:
                continue
            for g in (1, 5, 7, 9, 13, 15, 23, 25, 49, 91):
                a, b, v = g*(m*m-n*n), 2*g*m*n, g*(m*m+n*n)
                for u, w in ((a+b, a-b), (a-b, a+b)):
                    for e, f, h in product((-1, 1), repeat=3):
                        x, y, z = e*u, f*v, h*w
                        if any(t % 4 != 1 for t in (x, y, z)):
                            continue
                        d = g if g % 4 == 1 else -g
                        assert gcd(x, y, z) == g and d*y > 0
                        for t in (2*y+x+z, 2*y-x-z):
                            assert t % (4*d) == 0
                            q = t//(4*d)
                            assert q > 0 and isqrt(q)**2 == q
                        count += 1
    print("Signed integral triples checked =", count)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    check_triple()
    check_center(257)
    assert check_local(10_000) == 270_080
    assert chi(5, 17) == chi(29, 17) == -1
    assert pow(2, 4, 17) == 16
