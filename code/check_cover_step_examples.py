"""Verify fixed-step local descent and elliptic rank certificates.

Run from the repository root with sage -python code/check_cover_step_examples.py.
"""

from sage.all import EllipticCurve, GF, QQ, ZZ, kronecker_symbol, matrix


# The last sign selects the rank-zero elliptic curve on the full cover.
EXAMPLES = [
    (1, 4, 15, -1),
    (1, 10, 110, 1),
    (7, 29, 4466, -1),
    (7, 36, 8729, 1),
]


def check(ok, description):
    if not ok:
        raise ArithmeticError(description)


def curve_from_roots(r, s, t):
    return EllipticCurve(QQ, [0, -r-s-t, 0, r*s+s*t+t*r, -r*s*t]).global_minimal_model()


def local_character_matrix(a):
    A, D = a.numerator(), a.denominator()
    check(D.is_square() and (D-A).is_square() and (D+A).is_square(), "nonaxial input")
    support = set(D.prime_divisors())
    support.update(p for p, h in A.factor() if p % 8 == 1 and h % 2)
    for side in (D-A, D+A):
        support.update(p for p in side.prime_divisors() if p % 8 == 1)
    support = sorted(support)
    check(all(p % 4 == 1 for p in support), "unexpected dyadic class")

    tests = [p for p, h in A.factor() if p % 8 in (3, 5) or (p % 8 == 7 and h % 2)]
    # The dyadic character (2/d) detects d=5 mod 8 for d=1 mod 4.
    rows = [[int(kronecker_symbol(2, s) < 0) for s in support]]
    for p in tests:
        rows.append([int(kronecker_symbol(s, p) < 0) for s in support])
    return support, tests, matrix(GF(2), rows)


def positive_ranks(a, use_explicit_certificates):
    L, M = (1-a)**2, (1+a)**2
    e0 = curve_from_roots(0, 1/L, 1/M)
    e1 = curve_from_roots(1, 1/L, 1/M)
    e2 = EllipticCurve(QQ, [0, 1+L+M, 0, L+M+L*M, L*M])
    check(e2(0, 1-a*a).has_infinite_order(), "invalid universal E2 point")
    if use_explicit_certificates:
        check(e0(74762, 16452092).has_infinite_order(), "invalid E0 point")
        check(e1.conductor() == 209557857600 and e1.root_number() == -1,
              "unexpected derivative curve")
        value, error = e1.lseries().deriv_at1(1000000, prec=64)
        check(value-error > 30, "central derivative not certified")
        return ["point", "derivative", "point"]

    sources = []
    for curve in (e0, e1):
        bounds = curve.pari_curve().ellrank()
        if len(bounds[3]):
            point = curve([QQ(z) for z in bounds[3][0]])
            check(point.has_infinite_order(), "invalid Mordell-Weil witness")
            sources.append("point")
        else:
            check(bounds[1] == 1 and curve.root_number() == -1,
                  "missing corank-one certificate")
            sources.append("2-converse")
    return sources + ["point"]


def main():
    for m, n, d, sign in EXAMPLES:
        s = QQ(m)/n
        a = 4*s*(1-s*s)/(1+s*s)**2
        check((d/a).is_square(), "incorrect congruent-number squareclass")
        support, tests, characters = local_character_matrix(a)
        check(characters.rank() == len(support), "squareclass kernel survives")
        cover = curve_from_roots(0, 1, (1+sign*a)**2)
        check(cover.pari_curve().ellrank()[1] == 0, "cover rank might be positive")
        sources = positive_ranks(a, (m,n) == (1,4))
        class_curve = EllipticCurve(QQ, [-ZZ(d)**2, 0])
        class_rank = class_curve.pari_curve().ellrank()
        check(len(class_rank[3]) == class_rank[1], "class curve rank not certified")
        print(f"{s}: a={a}, d={d}, rank(E_d)={class_rank[1]}, "
              f"support={support}, odd tests={tests}, E0/E1/E2={sources}")


if __name__ == "__main__":
    main()
