"""Exact checks for notes/fourfold.md. Python 3.10+, standard library."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, prod

signs = list(product((-1, 1), repeat=4))
slots = range(4)
pairs = list(combinations(slots, 2))
characters = pairs + [tuple(slots)]
projective = [s for s in signs if s[0] == 1]


def canon(s):
    return tuple(x * s[0] for x in s)


def chi(row, S):
    return prod(row[j] for j in S)


def check_moments():
    count = 0
    for k in range(1, 10):
        for j in slots:
            for fixed in product((-1, 1), repeat=3):
                for m in range(-k, k + 1):
                    b = fixed[:j] + (Q(m, k),) + fixed[j:]
                    weights = Counter()
                    for s in (-1, 1):
                        v = b[:j] + (s,) + b[j + 1:]
                        weights[canon(v)] += Q(k + s*m, 2*k)
                    for eta in projective:
                        P = sum(chi(eta, I)*chi(b, I) for I in pairs)
                        T = prod(eta)*prod(b)
                        assert 8*weights[eta] == 1 + P + T
                        assert 2*abs(sum(x*y for x, y in zip(eta, b))) == 3 + P - T
                        count += 1
    return count


def check_geometry(p):
    # Reconstruct the nodes from zero triples of the nine actual plane forms.
    cells = list(product((-1, 0, 1), repeat=2))
    forms = [(1, i, j) for i, j in cells]
    base = [(1, u, v) for u, v in product(range(p), repeat=2)]
    base += [(0, 1, t) for t in range(p)] + [(0, 0, 1)]
    roots = defaultdict(list)
    for z in range(p):
        roots[z*z % p].append(z)
    I = roots[p-1][0]
    profiles, conics = Counter(), []
    for E, u, v in base:
        vals = [(E + i*u + j*v) % p for _, i, j in forms]
        if vals.count(0) != 3:
            continue
        # Scale to a first nonzero value of 1.
        scale = pow(next(x for x in vals if x), -1, p)
        vals = [x*scale % p for x in vals]
        signed = list(product(*(roots[x] for x in vals)))
        signed = [x for x in signed if next(a for a in x if a) == 1]
        assert len(signed) == 32
        # Labels encode independent square classes of -1 and 2 in Q.
        masks = {pow(-1, a)*pow(2, b, p) % p: (a, b)
                 for a, b in product(range(2), repeat=2)}
        # A different choice of first unit may produce reciprocal 2.
        for a in range(2):
            masks[(-1)**a * pow(2, -1, p) % p] = (a, 1)
        masks[0] = (0, 0)
        orbits = set()
        point_class = {}
        for x in signed:
            images = []
            for i, j in product(range(2), repeat=2):
                y = tuple(z*(-1)**(i*masks[vv][0]+j*masks[vv][1]) % p
                          for z, vv in zip(x, vals))
                assert y in signed
                images.append(y)
            orbits.add(min(images))
            if E:
                continue
            lookup = dict(zip(cells, x))
            row = []
            for a, b in [(1, 0), (0, 1), (1, 1), (1, -1)]:
                X, Y = lookup[a, b], lookup[-a, -b]
                if X == 0:
                    assert Y == 0
                    row.append(0)
                else:
                    row.append(1 if (X+Y+I*(X-Y)) % p == 0 else -1)
            j = row.index(0)
            branches = tuple(tuple(s if k == j else val for k, val in enumerate(row))
                             for s in (-1, 1))
            conics.append(branches)
            edge = frozenset(map(canon, branches))
            if min(images) in point_class:
                assert point_class[min(images)] == edge
            point_class[min(images)] = edge
        kind = 'outer' if E else 'axis' if not u*v else 'diagonal'
        profiles[kind, len(orbits)] += 1
        if not E:
            assert sorted(Counter(point_class.values()).values()) == [len(orbits)//4]*4
    assert profiles == {('axis', 16): 2, ('outer', 16): 4, ('diagonal', 8): 2}
    assert len(conics) == 128
    # Intersect on the actual incidence graph, including exceptional vertices.
    degrees = Counter(v for edge in conics for v in edge)
    assert list(sorted(degrees.values())) == [16]*16
    assert sorted(Counter(conics).values()) == [4]*32
    def coeffs(S):
        return {v: chi(v, S) for v in signs}, [
            (chi(a, S)+chi(b, S))//2 for a, b in conics]
    for S, R in product(characters, repeat=2):
        x, u = coeffs(S)
        y, v = coeffs(R)
        assert sum(x.values()) == 0
        z = sum((4-degrees[a])*x[a]*y[a] for a in signs)
        for (a, b), c, d in zip(conics, u, v):
            assert x[a]+x[b] == 2*c
            z += (x[a]+x[b])*d + (y[a]+y[b])*c - 2*c*d
        assert z == (-64*(len(S)-1) if S == R else 0)
    return len(conics)


def check_sign_lifts():
    count = 0
    for p, k in [(2, 14), (3, 8), (5, 6), (7, 5)]:
        n = p**k
        for z in range(n):
            if (z*z-1) % n == 0:
                assert sum((z-s) % (n//2 if p == 2 else n) == 0
                           for s in (-1, 1)) == 1
                count += 1
    return count


def addrows(coeffs, rows):
    return [sum(a*b for a, b in zip(coeffs, column)) for column in zip(*rows)]


def check_certificates():
    U = [[3,-2,-1,0,-2], [3,-1,-1,-2,0], [5,-Q(1,2),-2,-1,0], [7,0,-1,0,0]]
    s, a = [0,0,0,-1,-1], [1,-1,0,-1,0]
    j = [3,-1,-1,-1,-1]
    rhs = [1,1,3,5,-1,0]
    for den, row, intercept, slope in [
            (21,[7,5,4,1,7,0],64,7), (41,[12,0,14,1,17,10],124,17),
            (16,[7,0,4,1,12,0],44,12)]:
        result = addrows(row, U+[s,a])
        slack = [den*x-y for x,y in zip(j,result)]
        assert slack == [0,0,0,0,10 if den == 16 else 0]
        assert sum(x*y for x,y in zip(row,rhs)) + 2*den == intercept
        assert row[4] == slope
        assert Q(sum(row[:4]), den) <= Q(17,21)
    # Independently solve for the intercept and the two parts of 28*j+f.
    def solve(rows, y):
        M = [list(map(Q,r)) + [Q(z)] for r,z in zip(rows, y)]
        for col in range(len(M)):
            pivot = next(i for i in range(col,len(M)) if M[i][col])
            M[pivot], M[col] = M[col], M[pivot]
            M[col] = [x/M[col][col] for x in M[col]]
            for i, r in enumerate(M):
                if i != col:
                    M[i] = [x-r[col]*z for x,z in zip(r,M[col])]
        return [r[-1] for r in M]
    system = U+[s]
    sol = solve(system,rhs[:5])
    assert sol == [Q(x,21) for x in [15,2,0,11,10]]
    dual = list(zip(*system))
    A = solve(dual, [28*c+b for c,b in zip(j,[-8,4,0,4,0])])
    B = solve(dual, [0,0,0,0,2])
    assert [21*x for x in A] == [182,52,176,2,224]
    assert [21*x for x in B] == [-7,16,-4,-1,-28]
    for r in [Q(14142135,10**7), Q(14142136,10**7)]:
        co = [x+r*y for x,y in zip(A,B)]
        assert min(co) > 0 and sum(co[:4])/28 < Q(17,21)
        result = sum(x*y for x,y in zip(co,rhs))+16+56-28*Q(64,21)
        assert result == (268+20*r)/21 and 199 < result**2 < 200
        assert ((44+20*r)/21)**2/20 + (Q(72,7)**2)/256 + Q(1,441) > 1
    assert 14142135**2 < 2*10**14 < 14142136**2
    assert Q(44**2,441*32)+Q(800,441*16)+Q(72**2,49*141)+Q(1,441) > 1
    # Discrete minimization using a separate cap for each type.
    best = [1000]*3
    for i,j,k in product(range(1,33),range(1,17),range(1,65)):
        free = 1 - Q(44**2,441*i) - Q(800,441*j) - Q(8**2,441*k)
        if free <= 0:
            continue
        z = Q(72**2,49)/free
        n = -(-z.numerator//z.denominator)
        if n <= 256:
            best = list(map(min,best,[i+j,n,i+j+k+n]))
    assert best == [21,142,200]
    return best


def check_supports():
    # Cover the eight bins by singleton primes and midpoint primes.
    # Enumerate supports, even allowing bias in either direction.
    v = [(i,) for i in range(8)]
    edges = list(product(range(4), range(4,8)))
    delta = Q(1,40)
    for n in range(6):
        w = 1-delta-n*(1+7*delta)/8
        assert w > 0 and 8*w*w > (5-n)*Q(9,8)
    assert 2-16*delta > 44*delta
    assert Q(5,2)/200 == Q(1,80)
    tested = 0
    for k in range(1,6):
        for support in combinations(v+edges,k):
            tested += 1
            degrees = Counter(i for s in support for i in s)
            if len(degrees) != 8:
                continue
            n = sum(len(s) == 1 for s in support)
            assert (8-n)**2 > 8*(k-n)
            for side in (range(4),range(4,8)):
                assert any(degrees[i] == 1 and (i,) not in support for i in side)
    assert tested == sum(comb(24,k) for k in range(1,6))
    for parity in (-1,1):
        rows = [v for v in projective if prod(v)==parity]
        assert all(sum(x*y for x,y in zip(a,b)) == 0 for a,b in combinations(rows,2))
    return tested


if __name__ == '__main__':
    print('Interpolated row and height tests:',check_moments())
    for prime in (97,193):
        print('Boundary conics and Gram test at',prime,check_geometry(prime))
    print('Prime-power sign lifts:', check_sign_lifts())
    print('Separate minima for center hits, common primes, total:',check_certificates())
    print('Distinct supports checked:',check_supports())
