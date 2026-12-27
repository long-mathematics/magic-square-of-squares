"""Checks for notes/disconnected-reductions.md.  Python 3 with SymPy.

1. For each pair of slots, the constant-ratio step of the characteristic-five
   argument uses the two triples through the pair.  We find every value of
   s = r + 1/r for which both constant products PQ lie in {0, 1}; for pair 12
   there is none outside characteristics 2 and 3, for pairs 13, 14, 23, 24
   there is one value and for pair 34 two, the edge values, and at these
   values both tests through the pair are identically squares.
2. At an aligned cancellation the triple-edge differential has coefficient
   vector (lambda_t V_t).  For every GF(125) row and every Frobenius orbit of
   surviving tuples, the only sum-zero vector a for which sum a_t omega_t^2 is
   forced to be regular at all three conjugate points is a = 0.
"""
from itertools import product, combinations
import sympy as sp

assert __debug__
LAM = {'+': (-1, -1, 1, 0), '-': (-1, 1, 0, 1), 'u': (2, 0, -1, -1), 'v': (0, 2, -1, 1)}
TRIPLES = {k: tuple(i for i, c in enumerate(v) if c) for k, v in LAM.items()}


def pair_analysis():
    s, r = sp.symbols('s r')
    report = {}
    for j, k in combinations(range(4), 2):
        trip = [name for name, T in TRIPLES.items() if j in T and k in T]
        bad_all = set()
        for ej, ek in product((1, -1), repeat=2):
            pqs = []
            for name in trip:
                lam = LAM[name]
                i = next(t for t in TRIPLES[name] if t not in (j, k))
                a, b, g = lam[j] * ej, lam[k] * ek, lam[i]
                pqs.append(sp.Rational(1, g * g) * (a * a + b * b + a * b * s))
            bad = set()
            for v1, v2 in product((0, 1), repeat=2):
                sol = sp.solve([pqs[0] - v1, pqs[1] - v2], s, dict=True)
                for d in sol:
                    bad.add(d[s])
            if (j, k) == (0, 1):
                # the two products sum to 4; both in {0,1} only in characteristic 2 or 3
                assert sp.simplify(pqs[0] + pqs[1] - 4) == 0 and not bad
            else:
                assert len(bad) == (2 if (j, k) == (2, 3) else 1), (j, k, bad)
                # the same in characteristic 5: both affine conditions mod 5
                bad5 = set()
                for sv in range(5):
                    vals = [int((pq.subs(s, sv) * 1).as_numer_denom()[0] *
                                pow(int(pq.subs(s, sv).as_numer_denom()[1]), -1, 5)) % 5 for pq in pqs]
                    if all(v in (0, 1) for v in vals):
                        bad5.add(sv)
                assert bad5 == {int(b) % 5 for b in bad}, (j, k, bad, bad5)
            for sval in sorted(bad):
                assert sval in (2, -2)
                rval = sp.Integer(sval) / 2  # double root of r + 1/r = sval
                # at this ratio both tests through (j,k) are identically squares
                W = sp.symbols('W1:5')
                for name in trip:
                    lam = LAM[name]
                    i = next(t for t in TRIPLES[name] if t not in (j, k))
                    for tau in (1, -1):
                        A, C = W[j] ** ej, W[i] ** tau
                        B = A / rval
                        F = lam[j] * ej * A + lam[k] * ek * B + lam[i] * tau * C
                        G = lam[j] * ej / A + lam[k] * ek / B + lam[i] * tau / C
                        prod_ = sp.factor(sp.together(F * G))
                        num, den = sp.fraction(prod_)
                        for part in (num, den):
                            for fac, mult in sp.factor_list(part)[1]:
                                if fac.free_symbols and fac not in W:
                                    # the W are squares of the Z: only other factors must be even
                                    assert mult % 2 == 0, (j, k, name, tau, prod_)
                bad_all.add((ej * ek, sval))
        report[(j + 1, k + 1)] = sorted(bad_all)
    return report


def gf125_spans():
    """For each GF(125) row and each Frobenius orbit of surviving tuples, the
    vectors a (sum zero) making sum a_t omega_t^2 regular at all three conjugate
    attachment points form the zero space."""
    from audit_boundary_ties import GF, flip_tests, aligned_products
    Fq = GF(5, 3)
    def frob(v): return Fq.pw(v, 5)
    def rank(vectors):
        M = [list(v) for v in vectors]
        r = 0
        for c in range(3):
            piv = next((i for i in range(r, len(M)) if M[i][c] != Fq.zero), None)
            if piv is None: continue
            M[r], M[piv] = M[piv], M[r]
            inv = Fq.inv(M[r][c]); M[r] = [Fq.mul(inv, x) for x in M[r]]
            for i in range(len(M)):
                if i != r and M[i][c] != Fq.zero:
                    f = M[i][c]; M[i] = [Fq.add(x, Fq.scal(4, Fq.mul(f, y))) for x, y in zip(M[i], M[r])]
            r += 1
        return r
    rows = [(1,) + x for x in product((1, -1), repeat=3)]
    results = []

    for s in rows:
        tuples = []
        for vals in product(sorted(Fq.fourth), repeat=3):
            V = [Fq.scal(e % 5, u) for e, u in zip(s, [Fq.one] + list(vals))]
            if all(x in Fq.sq for x in flip_tests(Fq, V) + aligned_products(Fq, V)):
                tuples.append(tuple(V))
        if not tuples: continue
        # Frobenius orbits
        orbits, seen = [], set()
        for V in tuples:
            if V in seen: continue
            orb = [V]; W = V
            while True:
                W = tuple(frob(x) for x in W)
                if W == V: break
                orb.append(W)
            seen |= set(orb); orbits.append(orb)
        for orb in orbits:
            spans = []
            for V in orb:
                cs = [tuple(Fq.scal(lam[t] % 5, V[t]) if lam[t] else Fq.zero for t in (1, 2, 3))
                      for lam in LAM.values() if Fq.lin(lam, V) == Fq.zero]
                spans.append(cs)
            # intersection of the spans via orthogonal complements: dim = 3 - rank(sum of complements)
            def nullspace(cs):
                # basis of {x : c.x = 0 for c in cs}
                M = [list(c) for c in cs]
                piv_cols, r = [], 0
                for c in range(3):
                    piv = next((i for i in range(r, len(M)) if M[i][c] != Fq.zero), None)
                    if piv is None: continue
                    M[r], M[piv] = M[piv], M[r]
                    inv = Fq.inv(M[r][c]); M[r] = [Fq.mul(inv, x) for x in M[r]]
                    for i in range(len(M)):
                        if i != r and M[i][c] != Fq.zero:
                            f = M[i][c]; M[i] = [Fq.add(x, Fq.scal(4, Fq.mul(f, y))) for x, y in zip(M[i], M[r])]
                    piv_cols.append(c); r += 1
                free = [c for c in range(3) if c not in piv_cols]
                basis = []
                for fcol in free:
                    x = [Fq.zero] * 3; x[fcol] = Fq.one
                    for row, pc in enumerate(piv_cols):
                        x[pc] = Fq.scal(4, M[row][fcol])
                    basis.append(tuple(x))
                return basis
            dims = [rank(cs) for cs in spans]
            comps = [v for cs in spans for v in nullspace(cs)]
            common = 3 - rank(comps) if comps else 3
            results.append((s, len(orb), dims, common))
            assert common == 0

    return True


if __name__ == "__main__":
    rep = pair_analysis()
    print("pair analysis (pair: [(e_j e_k, bad s)]):", rep)
    assert gf125_spans()
    print("GF(125): no nonzero quadratic combination is regular at all points of any Frobenius orbit")
