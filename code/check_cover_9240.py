"""Check the degree-eight cover obstruction at a = 9240/48841.

Run from the repository root with sage -python code/check_cover_9240.py.
"""

from itertools import combinations, product
from math import gcd, isqrt, prod

from sage.all import EllipticCurve, QQ, ZZ, kronecker_symbol


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def check_squareclasses(step, denominator, left, right):
    require(denominator == (13*17)**2 and step == 2**3*3*5*7*11,
            "incorrect support at the denominator or numerator")
    zeros = (-right, -left, left, right)
    collisions = {int(prime) for u, v in combinations(zeros, 2)
                  for prime in ZZ(v-u).prime_divisors()}
    require(collisions == {2, 3, 5, 7, 11, 13, 17, 199, 241},
            "unexpected prime where two corner zeros coincide")
    for prime in (3, 5, 7, 11):
        require(-1 in (kronecker_symbol(-1, prime), kronecker_symbol(2, prime)),
                "both local square requirements hold at a numerator prime")
    require(left == 199**2 and kronecker_symbol(-1, 199) == -1,
            "incorrect obstruction at 199")

    support, tests = (13, 17, 241), (3, 5, 7)
    symbols = [[int(kronecker_symbol(s, p)) for s in support] for p in tests]
    require(symbols == [[1, -1, 1], [-1, -1, 1], [-1, -1, -1]],
            "incorrect local squareclass characters")
    classes = [prod(s**e for s, e in zip(support, exponents))
               for exponents in product(range(2), repeat=3)]
    survivors = [c for c in classes if all(kronecker_symbol(c, p) == 1 for p in tests)]
    require(survivors == [1], "a nontrivial positive corner class survives")


def main():
    step, denominator = 9240, 48841
    left, right = denominator-step, denominator+step
    require((left, denominator, right) == (199**2, 221**2, 241**2),
            "incorrect constants in the six radicands")
    check_squareclasses(step, denominator, left, right)

    # The quartic w² = (x²−L)(x²−M) maps by (X,Y) = (x²,xw).
    L, M = denominator**2, right**2
    curve = EllipticCurve(QQ, [0, -(L+M), 0, L*M, 0])
    minimal = curve.global_minimal_model()
    require(minimal.a_invariants() == (1, 0, 0, -187981750253828355,
                                       20312373735023537525985000),
            "unexpected minimal model")
    require(minimal.conductor() == 3288731200755 and minimal.root_number() == 1,
            "unexpected conductor or root number")

    descent = curve.pari_curve().ellrank()
    require(tuple(map(int, descent[:3])) == (0, 0, 2),
            "PARI descent failed to certify rank zero")

    # Sage includes series truncation and numerical errors in its returned bound.
    value, error = minimal.lseries().at1(4000000, prec=64)
    require(value-error > QQ(9)/5, "central L-value not certified positive")

    # The two good reductions bound the rational torsion order by eight.
    orders = []
    for prime in (19, 23):
        require(len({0, L % prime, M % prime}) == 3, "bad reduction prime")
        squares = {k*k % prime for k in range(prime)}
        count = 1
        for x in range(prime):
            rhs = x*(x-L)*(x-M) % prime
            count += 1 if rhs == 0 else 2 * (rhs in squares)
        orders.append(count)
    require(orders == [24, 16] and gcd(*orders) == 8,
            "unexpected torsion bound")
    require(isqrt(M-L)**2 != M-L, "the upper two-torsion point might be a double")

    print("PARI descent:", descent)
    print("Central L-value and absolute error bound:", value, error)
    print("Good reduction orders at 19 and 23:", orders)
    print("Rational elliptic group: (Z/2)^2.")
    print("Finite quartic abscissas:", (0, -denominator, denominator, -right, right))
    print("Full cover: 64 rational points, all above b=0.")
    print("Corner classes surviving at 3, 5, 7: [1].")
    print("Genus-seven curve: 8 rational points, all above b=0.")


if __name__ == "__main__":
    main()
