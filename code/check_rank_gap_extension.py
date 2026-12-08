"""Check the equal-pair gap extension in the Chebyshev basis."""

from fractions import Fraction as Q
from itertools import product
from math import gcd

from check_rank_gap import T, add, mul, scale


def verify(n, m):
    g = n - m
    for a, b in [(1, 4), (2, 1)]:
        beta = Q(b, 2 * a)
        gamma = -(beta**2) / (2 * a)
        r = add(T(n, a), T(n - 2 * g, beta), T(n - 4 * g, gamma))
        f = add(scale(a * a, mul(T(n), T(n))), scale(b, mul(T(m), T(m))), T(0, -1))
        h = add(f, scale(-1, mul(r, r)))
        u, v = 2 * n - 6 * g, 4 * g
        d = max(u, v)
        assert max(h) == d < n
        assert h[d] == -(beta * (d == u) + a * (d == v)) * gamma

    for s, t in product([-1, 1], repeat=2):
        x, y = T(n, s), T(m, t)
        z = add(x, scale(-1, y), T(0))
        f = add(mul(z, z), scale(4, mul(add(x, T(0)), add(T(0), scale(-1, y)))))
        r = add(
            x,
            scale(-3, y),
            T(0, 3),
            T(n - 2 * g, -4 * s),
            T(n - 3 * g, -12 * t),
            T(n - 4 * g, -44 * s),
        )
        if n == 5 * g:
            r = add(r, T(0, -90 * t))
        elif n > 5 * g:
            r = add(r, T(n - 5 * g, -180 * t))
        h = add(f, scale(-1, mul(r, r)))
        if n == 5 * g:
            assert n == 5 and max(h) == 4 and h[4] == -744 + 12 * t
        else:
            if n < 5 * g:
                u, v, cu, cv = 2 * n - 5 * g, 4 * g, -180 * s * t, 44
            else:
                u, v, cu, cv = 2 * n - 6 * g, 5 * g, -788, 180 * s * t
            d = max(u, v)
            assert max(h) == d < n
            assert h[d] == cu * (d == u) + cv * (d == v)
        if n % 2 == 0 and max(h) == n - 1:
            assert h[n - 1] % 5 == 0


def check_cubic():
    coeff = [1, -3, -4, -12]
    # Squared modulus on the circle, using cos((i-j)theta) = T_|i-j|(c).
    squared = add(
        *(
            T(abs(i - j), a * b)
            for i, a in enumerate(coeff)
            for j, b in enumerate(coeff)
        )
    )
    bound = scale(
        2,
        mul(add(T(0), T(1, -1)), add(T(0, 109), T(1, 16), scale(-48, mul(T(1), T(1))))),
    )
    assert add(T(0, 18**2), scale(-1, squared)) == bound


def check_series():
    # Test the coefficient construction for varying weights. Include both
    # extreme remainders on dividing n by the gap as well as interior ones.
    count = 0
    for a, u, v in [(1, 0, 4), (2, 0, 1)] + [
        (s, -6*s*t, 1) for s, t in product((-1, 1), repeat=2)
    ]:
        coeff = [Q(a)]
        for j in range(1, 21):
            convolution = sum(coeff[i]*coeff[j-i] for i in range(1, j))
            target = {1: u, 2: v}.get(j, 0)
            coeff.append(Q(target-convolution, 2*a))
        if u:
            assert abs(coeff[3]/2) == 6
        for k in (6, 7, 8, 9, 12, 17, 20):
            for g, rem in [(2, 1), (5, 1), (5, 2), (5, 4)]:
                n = k*g + rem
                m = n-g
                r = add(*(T(n-i*g, coeff[i]) for i in range(k+1)))
                if u:
                    x, y = T(n, a), T(m, -u//(6*a))
                    z = add(x, scale(-1, y), T(0))
                    f = add(mul(z, z), scale(4, mul(add(x, T(0)), add(T(0), scale(-1, y)))))
                    r = add(r, T(0, 3))
                else:
                    f = add(scale(a*a, mul(T(n), T(n))), scale(v, mul(T(m), T(m))), T(0, -1))
                h = add(f, scale(-1, mul(r, r)))
                assert h and max(h) < n
                count += 1
    return count


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check_cubic()
    print("Varying-weight expansions:", check_series())
    count = 0
    for n in range(2, 151):
        for m in range(1, n):
            if gcd(n, m) == 1 and 3 * n < 4 * m and 5 * n > 6 * m:
                verify(n, m)
                count += 1
    print(
        f"Cubic modulus identity and all gap tests passed for {count} coprime ratios."
    )
