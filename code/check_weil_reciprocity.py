"""Exact check of the tame-symbol bookkeeping behind the reciprocity constraint.

On P^1 over K = Q(i) take sixteen Gaussian marks, one per oriented sign row,
and Z_j = kappa_j prod_s (u - p_s)^{s_j}.  For every norm factor F and every
function h among Z_1..Z_4 and the fourth roots xi = Z_i^{eps/2} Z_k^{-del/2}
(chosen so that the exponents are integers), Weil reciprocity reads

    prod_marks (F, h)_P = prod_{interior zeros rho of F} h(rho)^{ord}.

The right side is computed exactly through the values of the zero polynomial at
the marks.  The left side uses the Laurent leading coefficients of F and h.  We
also check the parity rule for ord xi on the four aligned rows.
"""
import random
from itertools import product
import sympy as sp

assert __debug__
I = sp.I
u = sp.symbols('u')
LAM = [(-1, -1, 1, 0), (-1, 1, 0, 1), (2, 0, -1, -1), (0, 2, -1, 1)]
ROWS = list(product((1, -1), repeat=4))


def leading(expr, p):
    """order and leading coefficient of a rational function at u = p"""
    num, den = sp.fraction(sp.together(expr))
    pn, pd = sp.Poly(sp.expand(num), u), sp.Poly(sp.expand(den), u)
    on = od = 0
    while pn.eval(p) == 0:
        pn = sp.Poly(sp.quo(pn.as_expr(), u - p), u); on += 1
    while pd.eval(p) == 0:
        pd = sp.Poly(sp.quo(pd.as_expr(), u - p), u); od += 1
    return on - od, sp.expand(pn.eval(p) / pd.eval(p))


def run(seed):
    rnd = random.Random(seed)
    marks = {}
    used = set()
    for s in ROWS:
        while True:
            p = rnd.randint(-9, 9) + rnd.randint(-9, 9) * I
            if p not in used:
                used.add(p); marks[s] = p; break
    kappa = [rnd.choice([1, 2, 3, 1 + I, 2 - I, 1 + 2 * I]) for _ in range(4)]
    Z = [kappa[j] * sp.prod([(u - marks[s]) ** s[j] for s in ROWS]) for j in range(4)]
    W = [z ** 2 for z in Z]
    checked = 0
    for lam in LAM:
        T = [t for t in range(4) if lam[t]]
        omit = next(t for t in range(4) if not lam[t])
        for tail in product((1, -1), repeat=2):
            sig = dict(zip(T, (1,) + tail))
            Fx = sum(lam[t] * sig[t] * W[t] ** sig[t] for t in T)
            num, den = sp.fraction(sp.together(Fx))
            # strip mark factors from the numerator to get the zero polynomial
            Ft = sp.Poly(sp.expand(num), u)
            for s, p in marks.items():
                while Ft.eval(p) == 0:
                    Ft = sp.Poly(sp.quo(Ft.as_expr(), u - p), u)
            assert Ft.degree() == 24, Ft.degree()
            lcF = Ft.LC()
            # functions h: the Z_l and two fourth roots xi through the omitted slot
            hs = [(f'Z{l+1}', Z[l], [s[l] for s in ROWS]) for l in range(4)]
            i0 = T[0]
            for eps, dl in product((1, -1), repeat=2):
                # xi^4 = W_i^eps / W_omit^dl ; xi = Z_i^{eps/2}.. use Z^(eps) Z^(-dl) square root:
                # exponent vector (eps s_i - dl s_omit)/2 at each mark
                exps = {s: (eps * s[i0] - dl * s[omit]) // 2 for s in ROWS}
                xi = sp.prod([(u - marks[s]) ** exps[s] for s in ROWS])
                hs.append((f'xi({eps},{dl})', xi, [exps[s] for s in ROWS]))
            for name, h, ords in hs:
                lhs = 1
                for s, p in marks.items():
                    oF, aF = leading(Fx, p)
                    oh, ah = leading(h, p)
                    assert oh == ords[ROWS.index(s)]
                    lhs *= sp.Integer(-1) ** (oF * oh) * aF ** oh / ah ** oF
                # right side: prod over roots rho of Ft of h(rho); h has constant
                # leading behaviour at infinity (sum of exponents zero)
                hc = sp.Poly(sp.fraction(sp.together(h))[0], u).LC() / sp.Poly(sp.fraction(sp.together(h))[1], u).LC()
                rhs = hc ** 24
                for s, p in marks.items():
                    o = ords[ROWS.index(s)]
                    if o:
                        rhs *= (Ft.eval(p) / lcF) ** o
                diff = sp.expand(sp.radsimp(sp.expand(lhs) - sp.expand(rhs)))
                assert diff == 0, (name, lam, sig, sp.N(lhs), sp.N(rhs))
                checked += 1
            # parity of ord xi on the four aligned rows
            sigma = [sig.get(t, None) for t in range(4)]
            aligned = [s for s in ROWS if all(s[t] == sigma[t] for t in T)]
            anti = [s for s in ROWS if all(s[t] == -sigma[t] for t in T)]
            for eps, dl in product((1, -1), repeat=2):
                odd = {s for s in aligned + anti if ((eps * s[i0] - dl * s[omit]) // 2) % 2}
                assert len(odd) == 2 and any(tuple(-x for x in s) in odd for s in odd)
    return checked


def corollary_parities():
    """Combinatorics behind Corollary 3: for every test, every i in T and every
    choice of (eps, del), ord xi is odd on exactly one pair {s, -s} of aligned
    or anti-aligned rows, and for a weighted triple exactly two non-aligned rows
    have the weight-two slot as special slot and odd ord xi."""
    count = 0
    for lam in LAM:
        T = [t for t in range(4) if lam[t]]
        omit = next(t for t in range(4) if not lam[t])
        heavy = [t for t in T if abs(lam[t]) == 2]
        for tail in product((1, -1), repeat=2):
            sigma = dict(zip(T, (1,) + tail))
            for i0 in T:
                for eps, dl in product((1, -1), repeat=2):
                    odd = lambda s: ((eps * s[i0] - dl * s[omit]) // 2) % 2 == 1
                    al = [s for s in ROWS if all(s[t] == sigma[t] for t in T)]
                    an = [s for s in ROWS if all(s[t] == -sigma[t] for t in T)]
                    sel = {s for s in al + an if odd(s)}
                    assert len(sel) == 2 and all(tuple(-x for x in s) in sel for s in sel)
                    if heavy:
                        h = heavy[0]
                        n_special = 0
                        for s in ROWS:
                            eps_s = {t: sigma[t] * s[t] for t in T}
                            minus = [t for t in T if eps_s[t] == -1]
                            if len(minus) in (0, 3):
                                continue
                            special = minus[0] if len(minus) == 1 else next(t for t in T if eps_s[t] == 1)
                            if special == h and odd(s):
                                n_special += 1
                        assert n_special == 2
                    count += 1
    return count


if __name__ == "__main__":
    print("Corollary 3 parity configurations checked:", corollary_parities())
    n = sum(run(seed) for seed in (1, 2))
    print("Weil reciprocity identities verified exactly:", n)
