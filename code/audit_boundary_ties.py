"""Independent audit checks for notes/boundary-ties.tex and notes/zero-counting.md.

Python 3 with SymPy. Written separately from code/check_boundary_ties.py and
code/check_zero_counting.py: finite fields are built from a different modulus
search, the order-35 example is checked by exact reduction modulo the 35th
cyclotomic polynomial, and the reductions of the example are examined at every
prime where a cross edge could appear.
"""
from fractions import Fraction as Fr
from itertools import product, combinations
import sympy as sp

assert __debug__, "run with assertions enabled"

LAM = {'+': (-1, -1, 1, 0), '-': (-1, 1, 0, 1), 'u': (2, 0, -1, -1), 'v': (0, 2, -1, 1)}
TRIPLES = {k: tuple(i for i, c in enumerate(v) if c) for k, v in LAM.items()}
ROWS = [(1,) + t for t in product((1, -1), repeat=3)]


# ---------------------------------------------------------------- finite fields
class GF:
    """GF(p^f) with elements as tuples of coefficients (ascending), modulus = the
    lexicographically LAST monic irreducible (different from the repository)."""

    def __init__(self, p, f):
        self.p, self.f, self.q = p, f, p ** f
        x = sp.symbols('x')
        mod = None
        for code in range(p ** f - 1, -1, -1):
            coeffs = [(code // p ** i) % p for i in range(f)]
            poly = sp.Poly([1] + coeffs[::-1], x, modulus=p)
            if f == 1 or (coeffs[0] and poly.is_irreducible):
                mod = coeffs
                break
        self.mod = mod  # x^f = -sum mod[i] x^i
        self.elems = [tuple((c // p ** i) % p for i in range(f)) for c in range(self.q)]
        self.zero = tuple([0] * f)
        self.one = tuple([1] + [0] * (f - 1))
        self.sq = {self.mul(a, a) for a in self.elems}
        self.fourth = {self.mul(a, a) for a in self.sq if a != self.zero}

    def add(self, a, b):
        return tuple((x + y) % self.p for x, y in zip(a, b))

    def scal(self, c, a):
        return tuple((c * x) % self.p for x in a)

    def mul(self, a, b):
        p, f = self.p, self.f
        t = [0] * (2 * f - 1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    t[i + j] += x * y
        for d in range(2 * f - 2, f - 1, -1):
            c = t[d] % p
            if c:
                for i in range(f):
                    t[d - f + i] -= c * self.mod[i]
            t[d] = 0
        return tuple(v % p for v in t[:f])

    def inv(self, a):
        r, e = self.one, self.q - 2
        b = a
        while e:
            if e & 1:
                r = self.mul(r, b)
            b = self.mul(b, b)
            e >>= 1
        return r

    def pw(self, a, e):
        r, b = self.one, a
        while e:
            if e & 1:
                r = self.mul(r, b)
            b = self.mul(b, b)
            e >>= 1
        return r

    def lin(self, coeffs, vals):
        s = self.zero
        for c, v in zip(coeffs, vals):
            if c:
                s = self.add(s, self.scal(c, v))
        return s


def flip_tests(Fq, V):
    out = []
    for lam in LAM.values():
        for i, li in enumerate(lam):
            if li:
                inner = Fq.lin([lam[j] if j != i else 0 for j in range(4)], V)
                out.append(Fq.scal(li, inner))
    return out


def aligned_products(Fq, V):
    W = [Fq.inv(v) for v in V]
    return [Fq.mul(Fq.lin(lam, V), Fq.lin(lam, W)) for lam in LAM.values()]


def graph_edges(Fq, V):
    edges = set()
    for lam in LAM.values():
        for j, k in combinations(range(4), 2):
            if lam[j] and lam[k]:
                if Fq.lin([lam[t] if t in (j, k) else 0 for t in range(4)], V) == Fq.zero:
                    edges.add((j + 1, k + 1))
    return edges


def connected(edges):
    comp = {1}
    changed = True
    while changed:
        changed = False
        for a, b in edges:
            if (a in comp) != (b in comp):
                comp |= {a, b}
                changed = True
    return comp == {1, 2, 3, 4}


# ------------------------------------------------------ Lemma 2 and Theorem 4
def check_coefficients():
    for i, j in combinations(range(4), 2):
        trip = [k for k, T in TRIPLES.items() if i in T and j in T]
        assert len(trip) == 2
        for si, sj in product((1, -1), repeat=2):
            r = [Fr(LAM[k][j] * sj, LAM[k][i] * si) for k in trip]
            diff = r[0] - r[1]
            assert diff != 0
            for part in (diff.numerator, diff.denominator):
                assert sp.factorint(abs(part)).keys() <= {2}, (i, j, diff)
    # Theorem 4: binomial pair from reversing both signs; determinant of the
    # absolute coefficient matrix for the two zero slots in a triple through d.
    dets = {}
    for d in range(4):
        vals = set()
        for k, T in TRIPLES.items():
            if d in T:
                a, b = [abs(LAM[k][t]) for t in T if t != d]
                vals.add(abs(a * a - b * b))
        dets[d + 1] = vals
    assert dets[1] == {0} and dets[2] == {0}
    assert dets[3] == {0, 3} and dets[4] == {0, 3}
    print("Lemma 2 ratios distinct at every odd prime; Theorem 4 determinants", dets)


def check_exception_signs():
    # constant-field step of Theorem 4: r_ij = (lambda_i/lambda_j) a_i a_j equal
    sols = {}
    for d in (1, 2):
        others = [t for t in range(4) if t != d - 1]
        pairs = []
        for k, T in TRIPLES.items():
            if d - 1 in T:
                i, j = [t for t in T if t != d - 1]
                assert abs(LAM[k][i]) == abs(LAM[k][j])
                pairs.append((i, j, Fr(LAM[k][i], LAM[k][j])))
        found = []
        for signs in product((1, -1), repeat=2):
            a = dict(zip(others, (1,) + signs))
            vals = {c * a[i] * a[j] for i, j, c in pairs}
            if len(vals) == 1:
                found.append(tuple(a[t] for t in others))
        sols[d] = found
    assert sols[1] == [(1, 1, -1)] and sols[2] == [(1, 1, 1)]
    # the two compared sums are both -b3 - 1/b3, with c_d ratio -2
    for d, (pa, pb) in {1: ((1, 2), (2, 3)), 2: ((0, 2), (2, 3))}.items():
        a = {t: v for t, v in zip([t for t in range(4) if t != d - 1], sols[d][0])}
        b3 = sp.symbols('b3')
        b = {t: a[t] * b3 for t in a}
        k1 = next(k for k, T in TRIPLES.items() if d - 1 in T and set(pa) <= set(T))
        k2 = next(k for k, T in TRIPLES.items() if d - 1 in T and set(pb) <= set(T))
        e1 = sp.simplify(LAM[k1][pa[0]] * b[pa[0]] - LAM[k1][pa[1]] / b[pa[1]])
        e2 = sp.simplify(LAM[k2][pb[0]] * b[pb[0]] - LAM[k2][pb[1]] / b[pb[1]])
        assert sp.simplify(e1 - e2) == 0 and sp.simplify(e1 + b3 + 1 / b3) == 0
        assert Fr(LAM[k1][d - 1], LAM[k2][d - 1]) in (Fr(-1, 2), Fr(-2))
    print("Theorem 4 sign coherence: d=1 ->", sols[1], " d=2 ->", sols[2])


# --------------------------------------------------- section 6 and section 9
def section6(p):
    Fq = GF(p, 1)
    out = {}
    for s in ROWS:
        allowed = set()
        for zero in range(5):
            for vals in product(sorted(Fq.fourth), repeat=3):
                U = [Fq.one] + list(vals)
                V = [Fq.scal(e % p, u) for e, u in zip(s, U)]
                if zero:
                    V[zero - 1] = Fq.zero
                if all(t in Fq.sq for t in flip_tests(Fq, V)):
                    allowed.add(zero)
        out[s] = allowed
    return out


def check_section6():
    table = {}
    for p in (5, 13):
        res = section6(p)
        for s, allowed in res.items():
            pred = set()
            if s[0] == s[2] == s[3]:
                pred.add(2)
            if s[1] == s[2] == -s[3]:
                pred.add(1)
            assert allowed == pred, (p, s, allowed)
        table[p] = res
    print("Section 6 tables reproduced at 5 and 13")


def check_f25():
    Fq = GF(5, 2)
    sfp = set()
    for u in Fq.fourth:
        sfp |= {u, Fq.scal(4, u)}
    assert len(sfp) == 6 and all(Fq.pw(x, 6) == Fq.one for x in sfp)
    signs = {Fq.one, Fq.scal(4, Fq.one)}
    ok = lambda t: t in Fq.sq
    B = {b for b in sfp if ok(Fq.add(Fq.one, b)) and ok(Fq.add(Fq.one, Fq.scal(4, b)))}
    C = {c for c in sfp if ok(Fq.add(Fq.one, Fq.scal(4, c))) and ok(Fq.add(Fq.scal(2, Fq.one), Fq.scal(4, c)))}
    assert B == signs and C == signs
    n = 0
    for s in ROWS:
        for vals in product(sorted(Fq.fourth), repeat=3):
            V = [Fq.scal(e % 5, u) for e, u in zip(s, [Fq.one] + list(vals))]
            if all(t in Fq.sq for t in flip_tests(Fq, V)) and \
               all(t in Fq.sq for t in aligned_products(Fq, V)):
                n += 1
                assert connected(graph_edges(Fq, V))
    assert n == 64
    print("GF(25): signed fourth powers = mu_6; all 64 surviving unit rows connected")


def check_f125():
    Fq = GF(5, 3)
    counts, masks = [], {}
    for s in ROWS:
        c = 0
        for vals in product(sorted(Fq.fourth), repeat=3):
            V = [Fq.scal(e % 5, u) for e, u in zip(s, [Fq.one] + list(vals))]
            if not all(t in Fq.sq for t in flip_tests(Fq, V)):
                continue
            if not all(t in Fq.sq for t in aligned_products(Fq, V)):
                continue
            c += 1
            assert not graph_edges(Fq, V)
            W = [Fq.inv(v) for v in V]
            mask = tuple(k for k, lam in LAM.items() if Fq.lin(lam, V) == Fq.zero)
            assert all(Fq.lin(lam, W) != Fq.zero for lam in LAM.values())
            masks.setdefault(s, []).append(mask)
        counts.append(c)
    assert counts == [0, 0, 6, 6, 0, 6, 0, 6], counts
    for s, ms in masks.items():
        single = ('-',) if s[1] == 1 else ('+',)
        assert sorted(ms) == sorted([single] * 3 + [('+', '-', 'u', 'v')] * 3), (s, ms)
    print("GF(125) with modulus", Fq.mod, ": counts", counts, "and aligned cancellations confirmed")


# ------------------------------------------------------------ order-35 example
def check_order35():
    z = sp.symbols('z')
    phi = sp.cyclotomic_poly(35, z)
    assert sp.degree(phi, z) == 24
    def nonzero(expr):
        num = sp.numer(sp.together(expr))
        return sp.rem(sp.expand(num), phi, z) != 0
    U = [1, z, z ** 2, z ** 3]
    for s in ROWS:
        V = [e * u for e, u in zip(s, U)]
        for lam in LAM.values():
            for i, li in enumerate(lam):
                if li:
                    assert nonzero(li * sum(lam[j] * V[j] for j in range(4) if j != i))
            assert nonzero(sum(l * v for l, v in zip(lam, V)))
            assert nonzero(sum(l / v for l, v in zip(lam, V)))
    # Reductions: at 5 the image has order 7 and lives in GF(5^6); at 7 order 5 in GF(7^4).
    report = {}
    for p, order, f in ((5, 7, 6), (7, 5, 4)):
        Fq = GF(p, f)
        g = next(a for a in Fq.elems if a != Fq.zero and Fq.pw(a, order) == Fq.one and a != Fq.one)
        roots = [Fq.pw(g, k) for k in range(1, order)]
        stats = []
        for w in roots:
            for s in ROWS:
                V = [Fq.scal(e % p, Fq.pw(w, j)) for j, e in enumerate(s)]
                assert not graph_edges(Fq, V)
                assert all(Fq.lin(lam, V) != Fq.zero for lam in LAM.values())
                tests = flip_tests(Fq, V) + aligned_products(Fq, V)
                stats.append(sum(t in Fq.sq for t in tests))
        report[p] = (min(stats), max(stats), len(tests))
    # Every prime where a ratio of signed entries can reduce to +-2:
    # p divides Phi_35(2) or Phi_35(-2).
    bad = set(sp.factorint(int(phi.subs(z, 2)))) | set(sp.factorint(int(phi.subs(z, -2))))
    checked = []
    for p in sorted(bad):
        f = sp.n_order(p, 35)
        assert p ** f < 3 * 10 ** 5
        Fq = GF(p, f)
        checked.append(p)
        g = next(a for a in Fq.elems if a != Fq.zero and Fq.pw(a, 35) == Fq.one
                 and all(Fq.pw(a, 35 // r) != Fq.one for r in (5, 7)))
        for k in range(35):
            if sp.gcd(k, 35) != 1:
                continue
            w = Fq.pw(g, k)
            for s in ROWS:
                V = [Fq.scal(e % p, Fq.pw(w, j)) for j, e in enumerate(s)]
                E = graph_edges(Fq, V)
                assert not connected(E) and not ({(1, 2), (3, 4)} & E)
    assert checked == sorted(bad) == [71, 281, 86171, 122921]
    print("order 35: all tests nonzero in characteristic 0; at 5 and 7 edgeless with",
          "square counts", report, "; disconnected at the cross-edge primes", sorted(bad))
    return report


# -------------------------------------------------------- high-genus example
def check_old_example():
    def v(x, p):
        x = abs(x)
        e = 0
        while x.numerator % p == 0:
            x /= p; e += 1
        while x.denominator % p == 0:
            x *= p; e -= 1
        return e
    rows = sorted(ROWS, key=lambda s: tuple(-x for x in s))
    viol = {}
    for m, s in enumerate(rows, 1):
        U = []
        for j in range(4):
            u = Fr(1)
            for l, r in enumerate(rows, 1):
                if r[j] != s[j]:
                    u *= Fr(m - l, m + l) ** 4
            U.append(u)
        for p in sp.primerange(3, 60):
            b = sorted(v(u, p) for u in U)
            if b[1] != b[2]:
                viol[m] = (p, tuple(v(u, p) for u in U))
                break
    assert sorted(viol) == list(range(1, 9))
    print("high-genus example: middle tie fails at", viol)


if __name__ == "__main__":
    check_coefficients()
    check_exception_signs()
    check_section6()
    check_f25()
    check_f125()
    check_order35()
    check_old_example()
