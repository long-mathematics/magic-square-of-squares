"""Exact finite checks for the rank notes. Python 3.9+, no dependencies."""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import gcd, isqrt, prod

SIGNS = tuple(product((-1, 1), repeat=4))


def check_cells():
    indices = (-1, 0, 1)
    cells = list(product(indices, repeat=2))
    nodes = set()
    for (i, j), (k, l) in combinations(cells, 2):
        det = i*l - k*j
        if not (i != k and j != l and det):
            continue
        assert abs(det) == 1
        r, s = (j-l)//det, (k-i)//det
        assert (r, s) not in nodes
        nodes.add((r, s))
        values = {(a, b): 1+a*r+b*s for a, b in cells}
        assert {p for p in cells if not values[p]} == {(i, j), (k, l)}
        assert {-1, 2, 3} <= set(values.values())
        t = -j-l
        assert (t and s in (t, 2*t) and abs(r) == 1) or (
            t == 0 and abs(r) == 2 and abs(s) == 1)
        assert {F(1+b*s, r) for b in (j, l)} == {-i, -k}
        assert abs(F(1+t*s, r)) in (2, 3, F(1, 2))
        assert max(map(abs, (r, s, r+s, r-s))) <= 3
    assert len(nodes) == len({(r % 5, s % 5) for r, s in nodes}) == 12
    for r, s in [(1, 0), (-1, 0), (0, 1), (0, -1)]:
        assert max(map(abs, (r, s, r+s, r-s))) == 1
        assert sum(1+a*r+b*s == 0 for a, b in cells) == 3
    print("12 two-cell specializations and 4 outer lines checked")


def add(p, q):
    """Chord and tangent addition on y^2 = x^3 - 36x."""
    if p is None or q is None:
        return p or q
    x, y = p
    u, v = q
    if x == u and y == -v:
        return None
    slope = (3*x*x-36)/(2*y) if x == u else (v-y)/(u-x)
    a = slope*slope - x - u
    b = slope*(x-a) - y
    assert b*b == a**3 - 36*a
    return a, b


def check_characters():
    cells = list(product((-1, 0, 1), repeat=2))
    cells.remove((0, 0))
    marks = []
    for j in (-1, 0, 1):
        marks.append((0, lambda x, y, j=j: y == j))
        marks.append((1, lambda x, y, j=j: x == j))
    marks.extend([(2, lambda x, y: x == y), (3, lambda x, y: x == -y)])
    chars = [(1 << (8+step)) | sum(1 << i for i, p in enumerate(cells) if test(*p))
             for step, test in marks]
    pairs = {a ^ b for a, b in combinations(chars, 2)}
    assert len(pairs) == 28 and 0 not in pairs
    print("28 distinct nontrivial pair characters checked")


def check_curve():
    start = (F(12), F(36))
    pts = [None]
    for _ in range(16):
        pts.append(add(pts[-1], start))
    orbit = {abs(add(start, t)[0]/6) for t in
             (None, (F(0), F(0)), (F(6), F(0)), (F(-6), F(0)))}
    assert orbit == {F(1, 3), F(1, 2), 2, 3}
    factors = [
        [2], [2, 2, 5, 7], [2, 3, 11, 23, 37, 47],
        [2, 2, 2, 5, 7, 1151, 1201, 1249],
        [2, 13, 17, 19, 73, 97, 139, 239, 719, 3121],
    ]
    for n, primes in enumerate(factors, 1):
        den = pts[2*n][0].denominator
        assert prod(primes)**2 == den
        assert all(p >= 2 and all(p % d for d in range(2, isqrt(p)+1))
                   for p in primes)
        admissible = prod(p for p in primes if p % 24 == 1)
        print(f"D_{n} = {isqrt(den)}, admissible divisor {admissible}")
    for i, j in product(range(1, 9), repeat=2):
        a, b, c = (pts[k][0]/6 for k in (i, j, i+j))
        assert (a*b+b*c+c*a+1)**2 == 4*(a+b+c)*a*b*c
        assert (a*a+1)**2 == (pts[2*i][0]/6)*4*a*(a*a-1)
    print("64 addition and duplication tests checked, including tangencies")


def independent(u, v, w):
    for a, b, c in combinations(range(4), 3):
        if (u[a]*(v[b]*w[c]-v[c]*w[b])
            + u[b]*(v[c]*w[a]-v[a]*w[c])
            + u[c]*(v[a]*w[b]-v[b]*w[a])):
            return True
    return False


def check_sections(limit=12):
    # Normals up to signs and permutations. Store each point as an
    # integral multiple and each mass with common denominator D.
    count = edges = vertices = whole = 0
    max_pair = F(0)
    for w in combinations_with_replacement(range(limit+1), 4):
        if gcd(*w) != 1:
            continue
        count += 1
        dot = {s: sum(x*y for x, y in zip(s, w)) for s in SIGNS}
        den = 2*sum(map(abs, dot.values()))
        points = {}
        for s, val in dot.items():
            if s[0] == 1 and val == 0:
                points[s] = 4*sum(w)
                vertices += 1
                assert 3*points[s] <= den
            for j in range(4):
                if s[j] != -1 or s[1 if j == 0 else 0] != 1:
                    continue
                other = list(s)
                other[j] = 1
                a, b = val, dot[tuple(other)]
                if a == b == 0:
                    whole += 1
                if a < 0 < b:
                    p = tuple(b*x-a*y for x, y in zip(s, other))
                    assert sum(x*y for x, y in zip(p, w)) == 0
                    assert sum(abs(x) == b-a for x in p) == 3
                    points[p] = 8*w[j]
                    edges += 1
                    assert 4*points[p] <= den
                    # Exceptional order from interpolation versus intersection.
                    S = (a+b)//2
                    assert points[p]*(b-a-abs(p[j])) == 8*(w[j]-abs(S))*(b-a)
        assert sum(points.values()) == den
        # Central heights from the weighted directions versus sign averages.
        central = []
        for j in range(4):
            avg = sum(mass*F(abs(p[j]), max(map(abs, p)))
                      for p, mass in points.items())/den
            assert avg == F(2*sum(abs(v-s[j]*w[j]) for s, v in dot.items()), den)
            central.append(avg)
        assert sum(central) >= 3
        assert all((a == 0) == (sum(w) == w[j]) for j, a in enumerate(central))
        assert all(independent(*triple) for triple in combinations(points, 3))
        max_pair = max(max_pair, F(sum(sorted(points.values())[-2:]), den))
    assert max_pair == F(2, 3) and whole > 0
    print(f"{count} primitive normals, {edges} strict crossings, "
          f"{vertices} retained vertices, {whole} contained edges")
    print(f"largest two-plane mass in sample {max_pair}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions")
    check_cells()
    check_characters()
    check_curve()
    check_sections()
