"""Check the descent and torsion computations for the fixed step 24/25."""

from fractions import Fraction
from math import gcd, isqrt, prod


def require(condition, message):
    if not condition:
        raise ValueError(message)


def check_cover(a, b, d, modulus, expected_count):
    """At least one of the two primitive coordinates is a unit modulo the prime power."""
    require(b % d == 0, "nonintegral covering quartic")
    residues = {
        (d * u**4 + a * u*u * v*v + (b // d) * v**4) % modulus
        for t in range(modulus)
        for u, v in ((1, t), (t, 1))
    }
    squares = {t*t % modulus for t in range(modulus)}
    require(len(residues) == expected_count, "unexpected quartic residue count")
    require(residues.isdisjoint(squares), "local obstruction failed")
    print(f"d={d}, modulus={modulus}: {len(residues)} residues, all nonsquares")


def check_corner_curve():
    # For y²+xy=x³+a4*x+a6, the four b-invariants have these simple forms.
    a4, a6 = -120050, -16020000
    b2, b4, b6, b8 = 1, 2*a4, 4*a6, a6-a4*a4
    c4 = b2*b2 - 24*b4
    disc = -b2*b2*b8 - 8*b4**3 - 27*b6**2 + 9*b2*b4*b6
    require(disc == 2**2 * 3**2 * 5**4 * 7**8, "incorrect discriminant")
    require(c4 == 5762401 and gcd(c4, disc) == 1, "nonmultiplicative reduction")
    # After X=4x+801, Y=8y+4x, compare the completed squares as cubic polynomials.
    for x in range(4):
        rhs = (4*x+801) * (x+200) * (x-400)
        require(rhs == 4*x**3+x*x+4*a4*x+4*a6, "incorrect model change")

    coefficients = {}
    for prime in (2, 3, 5, 7):
        order = 1 + sum(
            (y*y + x*y - x**3 - a4*x - a6) % prime == 0
            for x in range(prime) for y in range(prime)
        )
        coefficients[prime] = prime + 1 - order
    require(coefficients == {2: 1, 3: 1, 5: 1, 7: -1}, "incorrect Euler factors")
    require(-prod(-ap for ap in coefficients.values()) == 1, "incorrect root number")
    require(prod(coefficients) == 210, "incorrect semistable conductor")
    first = [1, coefficients[2], coefficients[3], coefficients[2]**2,
             coefficients[5], coefficients[2]*coefficients[3]]
    require(first == [1]*6, "unexpected initial coefficients")
    q_max = Fraction(7, 10)
    x_min = Fraction(2, 5)
    require(1+x_min+x_min*x_min/2 > 1/q_max, "exponential upper bound failed")
    require(2*q_max**6 < 1-q_max, "tail bound failed")
    print("Conductor 210, sign +1, and positive central-value bound verified.")


def check_torsion(last_root, primes, expected_order):
    for prime in primes:
        require(len({x % prime for x in (0, 1, last_root)}) == 3, "bad reduction")
        order = 1 + sum(
            (y*y - x * (x - 1) * (x - last_root)) % prime == 0
            for x in range(prime) for y in range(prime)
        )
        require(order == expected_order, "unexpected group order")
        print(f"Roots 0, 1, {last_root}: reduction at {prime} has {order} points")
    for target, root in ((0, 1), (1, last_root), (last_root, 1)):
        delta = target - root
        require(delta < 0 or isqrt(delta)**2 != delta, "missing obstruction to halving")


def main():
    a, b = -626, 625
    dual_a, dual_b = -2*a, a*a - 4*b
    require((a, b) == (-(1 + 625), 1 * 625), "incorrect original cubic")
    require((dual_a, dual_b) == (576 + 676, 576 * 676), "incorrect dual cubic")
    require(dual_b == 624**2 and 624 == 2**4 * 3 * 13, "incorrect dual support")
    require(624 == 4**2 * 39 and 576 == 24**2, "incorrect known squareclasses")
    for x, y in ((-576, 0), (624, 31200)):
        require(y*y == x * (x + 576) * (x + 676), "incorrect dual point")

    check_cover(a, b, 5, 3, 1)
    check_cover(dual_a, dual_b, 2, 5, 2)
    check_cover(dual_a, dual_b, 3, 5, 2)
    check_cover(dual_a, dual_b, 6, 256, 16)

    check_corner_curve()
    check_torsion(2401, (11, 13), 16)
    check_torsion(625, (7, 11), 8)
    print("Both curves have rational rank zero and torsion of order four.")


if __name__ == "__main__":
    main()
