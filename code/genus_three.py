"""Exact SageMath/PARI certificates for notes/genus-three.md.

Run with a Sage-enabled Python, for example python code/genus_three.py.
The finite checks complement the descent and formal logarithm arguments.
"""
from itertools import combinations
from sage.all import GF, QQ, HyperellipticCurve, Integers, PolynomialRing, pari, prod


def check(condition):
    if not condition:
        raise ArithmeticError("Genus-three certificate failed")


R = PolynomialRing(QQ, "x")
x = R.gen()
f = x**4 - 16*x**3 + 126*x**2 + 80*x + 1
h = x*f
a = x**2 - 14*x + 1
b = 38*x - 2


def descent():
    check(f.is_irreducible() and h.discriminant() == -2**25 * 3**3 * 37)
    check((h-b**2) % a == 0)
    check(f(4) == 1569 and h % (x**2+x+1) == 45 - 96*x)
    K = pari(f).bnfinit()
    check(K.bnf_get_no() == 1 and K.bnfcertify() == 1)
    check(list(K.nf_get_sign()) == [2, 1])
    primes = K.idealprimedec(2)
    check([list(q[2:4]) for q in primes] == [[2, 1], [2, 1]])
    check([list(q[2:4]) for q in K.idealprimedec(3)] == [[4, 1]])
    check(f.change_ring(GF(3)) == (x-1).change_ring(GF(3))**4)
    theta = pari.Mod(pari(x), pari(f))
    basis = [-theta, theta**2-14*theta+1, 4-theta, theta**2+theta+1]
    valuations = [sorted(K.nfeltval(z, q) for q in primes) for z in basis]
    check(valuations == [[0, 0], [4, 10], [0, 0], [0, 0]])
    for n in range(1, 5):
        for subset in combinations(basis, n):
            check(any(not K.nfislocalpower(q, prod(subset), 2) for q in primes))
    print("Class number certified. All 15 nonempty local products are nonsquares.")


def curve_count(field):
    F = h.change_ring(field)
    return 1 + sum(1 if F(c) == 0 else 2*int(F(c).is_square()) for c in field)


def sieve():
    k = GF(23)
    S = PolynomialRing(k, "x")
    X = S.gen()
    F = S(h)
    check(F.is_squarefree())
    n1, n2 = curve_count(k), curve_count(GF(23**2, "w"))
    check((n1, n2, (n1*n1+n2)//2 - 23) == (29, 549, 672))
    J = HyperellipticCurve(F).jacobian()(k)
    D, T = J([S(a), S(b)]), J([X, S(0)])
    check(not 21*D and T and not 2*T)
    allowed = []
    for t in k:
        for z in k:
            if z*z == F(t):
                image = 21*J([X-t, S(z)])
                if not image or image == T:
                    allowed.append((t, z))
    check(allowed == [(0, 0)])
    print("At 23 only (0,0) and infinity survive the Jacobian sieve.")


def logarithm():
    J = HyperellipticCurve(h).jacobian()(QQ)
    D = J([a, b])
    E = 22*D
    W = PolynomialRing(Integers(23**2), "x")
    X = W.gen()
    check(W(E[0]) == X**2 + 78*X + 70 and W(E[1]) == 383*X + 320)
    S = PolynomialRing(GF(23), "x")
    X = S.gen()
    q = S((E[0]-a)/23)
    check(q == 4*X+3 and S(E[1]) == S(b))
    check(set(S(a).roots(multiplicities=False)) == {2, 12})
    v = [sum(-q(t)*t**i/(2*S(b)(t)*S(a).derivative()(t))
             for t in (2, 12)) for i in (0, 1)]
    check(v == [11, 9])
    print("The reduced logarithm of 21D divided by 23 is (11, 9).")


if __name__ == "__main__":
    descent()
    sieve()
    logarithm()
