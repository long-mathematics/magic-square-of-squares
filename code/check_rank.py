"""Sample the row lemma and check the final arithmetic in valuation-rank.md."""

from itertools import combinations, product


def rows(k):
    for row in product(range(-k, k + 1), repeat=4):
        if sum(abs(x) == k for x in row) >= 3 and next(x for x in row if x) > 0:
            yield row


def check_rows():
    tested = 0
    for v, w in combinations([row for k in (1, 2, 3) for row in rows(k)], 2):
        cols = list(zip(v, w))
        if len({min((x, y), (-x, -y)) for x, y in cols}) < 4:
            continue
        for r in (-2, -1, 1, 2):
            for s in (1, 2):
                vals = [abs(r * x + s * y) for x, y in cols]
                assert vals.count(max(vals)) == 1
                tested += 1
    return tested


def check_arithmetic():
    # The elimination polynomial, cross term and the quadratic in T.
    for T, D, mu in product(range(-5, 6), range(-5, 6), (-3, -1, 1, 3)):
        q = T + 4 * D - 1
        lhs = q * q - 4 * D * (T - mu * mu + mu * q)
        assert lhs == (T - 1) ** 2 - 4 * (mu - 1) * D * (4 * D + T - mu - 2)
        if mu == 3:
            b, c = -2 - 8 * D, 1 - 32 * D * D + 40 * D
            assert lhs == T * T + b * T + c
            assert b * b - 4 * c == 64 * D * (3 * D - 2)
    squares = {x * x % 9 for x in range(9)}
    for r, s in product(range(9), repeat=2):
        if r % 3 or s % 3:
            assert (3 * r**4 + 2 * r * r * s * s + 3 * s**4) % 9 not in squares
    for p in (5, 7):
        assert (
            1
            + sum(
                (y * y - x * (x - 2) * (x + 1)) % p == 0
                for x, y in product(range(p), repeat=2)
            )
            == 4
        )


if __name__ == "__main__":
    print(f"Checked {check_rows()} combinations of pairs of exponent rows.")
    check_arithmetic()
    print("Elimination, discriminant, mod 9 obstruction and point counts passed.")
