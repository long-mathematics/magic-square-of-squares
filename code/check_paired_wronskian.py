"""Arithmetic checks for paired-wronskian.md, using Python 3.10+."""
from fractions import Fraction
from itertools import permutations
from math import factorial, lcm, prod
from check_paired_intervals import require, series, squared


def margins():
    for h in (101, 102):
        require(128*h**3*6**(2*h-1) < (1 << (11*h//2)), h)
    require(103**3 * 6**4 < 101**3 * 2**11, "growth in two steps")
    for dim, div, loss in [(4, 7, 1), (3, 5, 2)]:
        period = lcm(div, 600)

        def margin(h):
            k = h//div
            j = ((12*dim+2)*h+599)//600 + dim-2
            require(h-k >= 2*(dim-1)*k and j >= dim-1, h)
            return 600*(k-loss*j) - (12*h+24*j+5)

        first = range(101, 101+period)
        steps = {margin(h+period)-margin(h) for h in first}
        require(len(steps) == 1 and min(steps) > 0, steps)
        low = min(map(margin, first))
        require(low == (175 if dim == 4 else 811), low)
        require(factorial(dim)*2**(12*dim*(dim-1)) < 2**202, dim)
        print("dimension", dim, "period", period, "minimum margin", low)
    require(prod(4*j+1 for j in range(1, 49)) > 2**300, "prime product")
    # log(2) < 7/10, log(16*95) < 8, using lower bounds for exp.
    for n, t in [(2, Fraction(7, 10)), (16*95, Fraction(8))]:
        require(sum(t**j/factorial(j) for j in range(25)) > n, (n, t))
    require(1206*7 < 8450, "joint height")
    bound = 212*256*95*8 + 8*64*2 + 20*64*420 + 50*256*2*845
    require(bound < 64_000_000, "quartic bound")
    print("upper estimate for log of the absolute logarithmic height", bound)


def add(*terms):
    out = {}
    for a, P in terms:
        for i, v in P.items():
            out[i] = out.get(i, 0)+a*v
    return {i: v for i, v in out.items() if v}


def mul(*factors):
    out = {0: 1}
    for P in factors:
        nxt = {}
        for i, v in out.items():
            for j, w in P.items():
                nxt[i+j] = nxt.get(i+j, 0)+v*w
        out = {i: v for i, v in nxt.items() if v}
    return out


def star(P):
    return {-i: v for i, v in P.items()}


def theta(P):
    return {i: i*v for i, v in P.items() if i}


def discriminants():
    # Quartic invariants I, J, with disc = (4 I^3 - J^2)/27.
    for mode in range(3):
        Z = squared(mode)
        a, b, c, d, e = [
            {j: v for (i, j), v in Z.items() if i == k} for k in range(2, -3, -1)
        ]
        I = add((12, mul(a, e)), (-3, mul(b, d)), (1, mul(c, c)))
        J = add((72, mul(a, c, e)), (9, mul(b, c, d)),
                (-27, mul(a, d, d)), (-27, mul(b, b, e)), (-2, mul(c, c, c)))
        target = mul({-6: 4096}, *([{0: 1, 2: 1}]*4), {0: 4, 2: 1}, {0: 1, 2: 4})
        require(not add((4, mul(I, I, I)), (-1, mul(J, J)), (-27, target)), mode)
    print("three quartic discriminants agree identically")


def kernel_vector(rows, n):
    """Clear denominators on one exact nonzero solution of the row equations."""
    basis = {}
    for row in rows:
        row = list(map(Fraction, row))
        for i, r in basis.items():
            if row[i]:
                row = [x-row[i]*y for x, y in zip(row, r)]
        j = next((i for i, v in enumerate(row) if v), None)
        if j is not None:
            basis[j] = [v/row[j] for v in row]
    vec = [Fraction(i+1) if i not in basis else Fraction(0) for i in range(n)]
    for j, row in reversed(basis.items()):
        vec[j] = -sum(x*y for x, y in zip(row, vec))
    require(any(vec) and all(not sum(x*y for x, y in zip(row, vec)) for row in rows),
            "sample nullspace")
    den = lcm(*(v.denominator for v in vec))
    return [int(den*v) for v in vec]


def sample(mode, h):
    """Use a logarithmic-derivative recurrence to check the transported gaps."""
    k = h//(7 if mode == 0 else 5)
    r = h-k-1
    loss = 1 if mode == 0 else 2
    n = r+1
    F, G = series(mode, 2*h+2)
    F = {i: c for i, c in enumerate(F) if c}
    G = {i: c for i, c in enumerate(G) if c}
    basis = [{i: 1, -i: 1} for i in range(n)]
    columns = []
    for Y in basis:
        AF, AG = mul(Y, F), mul(Y, G)
        col = [AF.get(i, 0) for i in range(h-k+1, h+k+1)]
        if not mode:
            col += [AG.get(i, 0) - AG.get(-i, 0) for i in range(1, k)]
            col.append(sum(AG.get(-abs(i), 0) for i in range(-r, r+1)))
        columns.append(col)
    a = kernel_vector(list(zip(*columns)), n)
    scale = 4**(2*h-1) if mode == 2 else 1
    A = add(*[(scale*v, Y) for v, Y in zip(a, basis)])
    P = {i: v for i, v in mul(A, F).items() if i <= h-k}
    Q = star(P)
    AG = mul(A, G)
    T = {}
    t = 0
    for i in range(-r, r+1):
        t += AG.get(-abs(i), 0)
        if t:
            T[i] = t
    require(not t, "T division")
    f = {i: v for (u, i), v in squared(mode).items() if u == 2}
    if not mode:
        B = mul({-1: 4}, f)
        b1, b2 = {-1: 4}, {1: 4}
    else:
        B = mul({0: 4}, f, star(f))
        b1, b2 = mul({0: 4}, star(f)), mul({0: 4}, f)
    # B * theta(V_i) / V_i for theta = s*d/ds.
    p1 = mul({0: Fraction(1, 2)}, b1, theta(f))
    p2 = mul({0: Fraction(1, 2)}, b2, theta(star(f)))
    slopes = [{}, p1, p2, add((-1, p1))]
    rows = []
    last = ((50 if not mode else 38)*h+599)//600 + (2 if not mode else 1)
    for j in range(last+1):
        U = [A, P, Q, T]
        require(all(int(v) == v for poly in U for v in poly.values()), (mode, h, j))
        A, P, Q, T = U = [{i: int(c) for i, c in poly.items()} for poly in U]
        rows.append(U)
        R = mul({0: 1, 1: -1}, T)
        for y, z, w, t in [(A, P, Q, R), (star(A), star(Q), star(P), star(R))]:
            def order(poly):
                return min(poly, default=10*h)

            require(order(y) >= -r-loss*j and order(w) >= k-h-loss*j, "supports")
            require(order(add((1, mul(y, F)), (-1, z))) >= h+k+1-loss*j, "AF")
            require(order(add((1, mul(y, G)), (-1, t))) >= k-loss*j, "AG")
        if j == last:
            break
        # B*(theta - j)*U - (j*theta(B) + B*theta(V)/V)*U, divided by j+1.
        A, P, Q, T = [
            add((Fraction(1, j+1),
                 add((1, mul(B, theta(poly))), (-j, mul(B, poly)),
                     (-j, mul(theta(B), poly)), (-1, mul(slope, poly)))))
            for poly, slope in zip(U, slopes)
        ]
    dim = 4 if not mode else 3
    # One nonzero specialization modulo an odd prime proves nonvanishing.
    modulus = 1_000_003

    def evaluate(poly):
        return sum(c*pow(2, i, modulus) for i, c in poly.items()) % modulus

    det = 0
    for perm in permutations(range(dim)):
        sign = (-1)**sum(i > j for a, i in enumerate(perm) for j in perm[a+1:])
        det += sign*prod(evaluate(rows[j][i]) for j, i in enumerate(perm))
    require(det % modulus, "sample determinant")
    print("mode", mode, "h", h, "checked rows", len(rows), "nonzero determinant")


if __name__ == "__main__":
    margins()
    discriminants()
    for test_mode in range(3):
        sample(test_mode, 28)
        sample(test_mode, 101)
