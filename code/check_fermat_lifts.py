"""Independent lift audit via Ishitsuka-Ito-Ohshita, Thm 7.3 (Python 3).

Coordinates x,y on x^4+y^4=1. The three noncuspidal families have
48, 32, 96 points. Their x^4 values form cross-ratio orbits of size
3, 2, 6 respectively. Each of the 16 choices of fourth roots per
value must fail the necessary condition that 1+x^2 be square.
"""
from itertools import product
from math import isqrt

assert __debug__, "Run with assertions enabled"


def verify(p, family, expected):
    assert all(p % d for d in range(2, isqrt(p)+1)) and p % 8 == 1
    if family == 2:
        assert pow(2, (p-1)//4, p) == 1
        b = -1
    elif family == 3:
        b = -next(a for a in range(p) if (a*a+a+1) % p == 0)
    else:
        assert family == 7
        a = next(a for a in range(p) if (a*a-a+2) % p == 0)
        assert (a**4+(1-a)**4-1) % p == 0
        b = pow(a, 4, p)
    orbit = {v % p for v in (b, 1-b, pow(b, -1, p), pow(1-b, -1, p),
                              b*pow(b-1, -1, p), (b-1)*pow(b, -1, p))}
    assert orbit == expected
    points = [(x, y) for x, y in product(range(p), repeat=2)
              if pow(x, 4, p) in orbit and (x**4+y**4-1) % p == 0]
    squares = {z*z % p for z in range(p)}
    assert len(points) == 16*len(expected)
    assert all((1+x*x) % p not in squares for x, _ in points)
    print(p, len(points), "noncuspidal reductions rejected")
    return len(points)


if __name__ == "__main__":
    n = verify(73, 2, {2, 37, 72})
    n += verify(97, 3, {36, 62})
    n += verify(113, 7, {8, 15, 16, 98, 99, 106})
    assert n == 176
