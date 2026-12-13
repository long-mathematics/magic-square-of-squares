"""Small arithmetic tests for notes/determinant-search.md. Run with Sage Python.

Checks local Taylor lattices along a path, a lifted example, the rank of two
series matrices, and the extraction of an isolated point from a sign norm.
The large theoretical lattices in the proof are NOT constructed.
"""
from itertools import product, combinations_with_replacement
from math import comb, gcd, lcm, prod
from sage.all import GF, QQ, ZZ, PolynomialRing, identity_matrix, matrix, vector

if not __debug__:
    raise SystemExit("Assertions must be enabled")

CELLS = list(product((-1, 0, 1), repeat=2))
POS = {c: i for i, c in enumerate(CELLS)}
R = PolynomialRing(QQ, names=("x", "y"))
x, y = R.gens()

def path(p, q, target):
    a = 1
    while True:
        b = 1
        while a*b < target:
            b *= q
        yield a, b
        if b == 1:
            break
        a *= p

def truncate(f, r):
    return R({k: v for k, v in f.dict().items() if sum(k) < r})

def root_series(f, initial, r):
    """Lift a specified nonzero constant square root through total degree r-1."""
    g = R(initial)
    assert f[0, 0] == initial**2 != 0
    for _ in range(r-1):
        g += truncate(f-g*g, r)/(2*initial)
    assert not truncate(f-g*g, r)
    return g

def progression(cells, a, b):
    return (2*cells[POS[a]] + cells[POS[(a[0]-b[0], a[1]-b[1])]]
            + cells[POS[(a[0]+b[0], a[1]+b[1])]]) / 4

def chart(cover, r):
    # A repeated grid with E=25, a=0, b=24. The nonzero roots are 1,5,-7.
    values = [QQ({-1: 1, 0: 5, 1: -7}[j])/5 for i, j in CELLS]
    fs = [root_series(1+i*x+j*(QQ(24)/25+y), values[l], r)
          for l, (i, j) in enumerate(CELLS)]
    if cover:
        # The signed progression gcds of A, C and S_+ are 5, 1, -7.
        a = progression(fs, (0, 0), (1, 0))/5
        c = progression(fs, (0, 0), (1, 1))
        s = progression(fs, (0, 1), (1, 0))/(-7)
        for h in (c, s):
            fs.append(root_series(truncate(a*h, r), QQ(1)/5, r))
    return fs

def impose(L, row, modulus):
    """Basis of the sublattice of L whose dot product with row vanishes."""
    a = [int(u) % modulus for u in L*row]
    g = gcd(modulus, *a)
    if g == modulus:
        return L
    i = next(i for i, u in enumerate(a) if gcd(u, modulus) == g)
    m = modulus//g
    inv = pow(a[i]//g, -1, m)
    for j, u in enumerate(a):
        if i != j:
            L.add_multiple_of_row(j, i, -((u//g)*inv % m))
    L.rescale_row(i, m)
    return L.LLL()

def lattice(fs, powers, r):
    n = len(fs)
    L = identity_matrix(ZZ, n)
    all_rows = []
    for v in powers:
        if v == 1:
            continue
        for i in range(r):
            m = v**(r-i)
            for j in range(i+1):
                b = [f[j, i-j] for f in fs]
                row = vector(ZZ, [int(c.numerator())*pow(int(c.denominator()), -1, m) % m
                                  for c in b])
                L = impose(L, row, m)
                all_rows.append((row, m))
    for row, m in all_rows:
        assert all(z % m == 0 for z in L*row)
    M = prod(powers)
    assert M**comb(r+2, 3) % abs(L.det()) == 0
    a = L.LLL()[0]
    assert any(a) and 7*sum(abs(t) for t in a) < M**r
    # This is the actual test at the small rational point.
    assert sum(t*f[0, 0] for t, f in zip(a, fs)) == 0
    return M, int(abs(L.det()))

def check_path():
    target = 5000
    for cover in (False, True):
        r = 3 if not cover else 4
        fs = chart(cover, r)
        moduli = []
        for powers in path(3, 11, target):
            M, _ = lattice(fs, powers, r)
            if moduli:
                assert lcm(moduli[-1], M) < 3*11*target
            assert target <= M < 11*target
            moduli.append(M)
        assert moduli[0] % 11 == moduli[-1] % 3 == 0
        print("lattice rank", len(fs), "r", r, "moduli", moduli)

def ranks():
    # On b=4a the nine linear forms are distinct. The complete intersection
    # of seven quadrics has Hilbert values 9 and 38 in degrees 1 and 2.
    p = 1009
    K = GF(p)
    A = PolynomialRing(K, "t")
    t = A.gen()
    series = []
    for i, j in CELLS:
        c = i+4*j
        h = [K(1)]
        for k in range(1, 257):
            h.append(h[-1]*c*(3-2*k)/(2*k))
        f = A(h)
        assert (f*f-1-c*t) % (t**257) == 0
        series.append(f)
    for d, target in ((1, 9), (2, 38)):
        forms = [prod(m) for m in combinations_with_replacement(series, d)]
        order = 128*d
        M = matrix(K, [[f[i] for f in forms] for i in range(order+1)])
        assert M.rank() == target
        print("degree", d, "jet rank", M.rank())

def sign_norm():
    # On a=0 write u^2=1+a, v^2=1+b. The form 1-u vanishes on
    # one whole component. The product (1-u)(v-7/5) has extra zeros on
    # the other at b=24/25. Include both signs even if v is a free root.
    S = PolynomialRing(QQ, names=("Z", "u", "v"))
    z, u, v = S.gens()
    f = prod(z-(1-e*u)*(d*v-QQ(7)/5) for e, d in product((-1, 1), repeat=2))
    assert all(j % 2 == k % 2 == 0 for i, j, k in f.dict())
    rows = [R.zero() for _ in range(5)]
    for (i, j, k), c in f.dict().items():
        rows[i] += c*(1+x)**(j//2)*(1+y)**(k//2)
    base = [g(x=0) for g in rows]
    assert not base[0] and not base[1] and base[2] == 4*(QQ(24)/25-y)
    print("first nonzero norm coefficient on a=0", base[2])

if __name__ == "__main__":
    check_path()
    ranks()
    sign_norm()
