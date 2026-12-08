"""Local tests of the corner identity and the Gaussian valuation spectrum."""

from math import isqrt


def v(n, p):
    assert n
    r = 0
    while n % p == 0:
        n //= p
        r += 1
    return r


def lift(n, p, precision, x):
    """Lift the chosen nonzero root, one base-p digit at a time."""
    assert (x * x - n) % p == 0 and x % p
    q, inv = p, pow(2 * x, -1, p)
    for _ in range(1, precision):
        x += ((n - x * x) // q * inv % p) * q
        q *= p
    assert (x * x - n) % q == 0
    return x


def corner_checks():
    count = 0
    for p in (5, 13, 17, 29, 37, 41, 53, 61, 73, 89):
        i = next(t for t in range(p) if (t * t + 1) % p == 0)
        for k in range(1, 4):
            for r in range(1, 8):
                for seed in range(1, 11):
                    h = 2 * k + 4 * r
                    # A local model of the six cells only, not an integer solution.
                    u, w = 1 + seed * p, 2 + seed * p
                    root = 1 + seed % (p - 1)
                    e, a, b = p**k * u, p**r * w, root**2 + seed * p
                    x = [lift(e * e + b + j * a, p, h + 1, root) for j in (-1, 0, 1)]
                    y = [
                        lift(e * e - b - j * a, p, h + 1, (-i * root) % p)
                        for j in (-1, 0, 1)
                    ]
                    dx, dy = (z[0] - 2 * z[1] + z[2] for z in (x, y))
                    norm = dx * dx + dy * dy
                    assert v(norm, p) == h
                    assert (8 * root**8 * (norm // p**h) + 3 * u * u * w**4) % p == 0
                    count += 1
    return count


def gaussian_checks(limit=500):
    count = 0
    for e in range(3, limit + 1, 2):
        for u in range(1, e):
            t = isqrt(e * e - u * u)
            if u >= t or u * u + t * t != e * e:
                continue
            d = 2 * u * t
            for p in range(5, e + 1, 4):
                if e % p or any(p % j == 0 for j in range(2, isqrt(p) + 1)):
                    continue
                x = next(
                    j
                    for j in range(1, isqrt(p) + 1)
                    if isqrt(p - j * j) ** 2 == p - j * j
                )
                y = isqrt(p - x * x)

                def gauss_val(a, b):
                    h = 0
                    while (a * x + b * y) % p == (b * x - a * y) % p == 0:
                        a, b = (a * x + b * y) // p, (b * x - a * y) // p
                        h += 1
                    return h

                m, n = gauss_val(u, t), gauss_val(u, -t)
                assert m + n == 2 * v(e, p)
                assert v(d, p) >= 2 * m if m == n else v(d, p) == 2 * min(m, n)
                count += 1
    return count


if __name__ == "__main__":
    print("Gaussian pair/prime tests:", gaussian_checks())
    print("Local second-difference tests:", corner_checks())
    for p in (5, 13):
        squares = {j * j % p for j in range(1, p)}
        assert 2 not in squares
        assert not any(
            (1 + t) % p in squares and (1 - t) % p in squares for t in squares
        )
        print("Corner forced for p =", p)
