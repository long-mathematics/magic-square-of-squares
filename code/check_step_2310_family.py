"""Certify the fixed congruent-number rank and the local twists for four steps.

Run from the repository root with sage -python code/check_step_2310_family.py.
"""

from itertools import product
from math import prod

from sage.all import EllipticCurve, QQ

from check_cover_step_examples import check, local_character_matrix


def corner_patterns(a, p):
    """Signs allowed for the four corner classes at an odd prime away from support."""
    squares = {x*x % p for x in range(p)}
    # At a pole of b, both axial squares dominate the step. Each corner has
    # the class of an axial square, and the two axial signs require -1 square.
    allowed = {0} if p-1 in squares else set()
    residue = int(a.numerator()) * pow(int(a.denominator()), -1, p) % p
    for b in range(p):
        if (1+b) % p not in squares or (1-b) % p not in squares:
            continue
        corners = ((1-residue-b) % p, (1-residue+b) % p,
                   (1+residue-b) % p, (1+residue+b) % p)
        # Zero residues impose no sign condition. Their valuation and leading
        # unit would need higher precision, so retaining all signs is safe.
        for pattern in range(16):
            if all(not c or (c not in squares) == bool(pattern & (1 << i))
                   for i, c in enumerate(corners)):
                allowed.add(pattern)
    return allowed


def twist_counts(a, primes):
    support, _, characters = local_character_matrix(a)
    generators = [prod(p for p, bit in zip(support, vector) if bit)
                  for vector in characters.right_kernel().basis()]
    classes = [prod(g for i, g in enumerate(generators) if mask & (1 << i))
               for mask in range(1 << len(generators))]
    # The product of all four corner classes is trivial, so the first three
    # determine the fourth by vector addition in the squareclass group.
    twists = [(i, j, k, i ^ j ^ k) for i, j, k in product(range(len(classes)), repeat=3)]
    counts = [len(twists)]
    for p in primes:
        check(a.denominator() % p and p not in support, "invalid sieve prime")
        allowed = corner_patterns(a, p)
        squares = {x*x % p for x in range(p)}
        signs = [int(c % p not in squares) for c in classes]
        twists = [row for row in twists
                  if sum(signs[k] << i for i, k in enumerate(row)) in allowed]
        counts.append(len(twists))
    check(twists == [(0, 0, 0, 0)], "a nontrivial twist survived")
    return counts


def main():
    d = 2310
    curve = EllipticCurve(QQ, [-d*d, 0])
    point = curve(-2100, 44100)
    rank = curve.pari_curve().ellrank()
    check(rank[1] == 1 and point.has_infinite_order(), "rank-one certificate failed")
    check(curve.discriminant() == curve.global_minimal_model().discriminant(),
          "congruent-number model is not minimal")
    initial = d/(2*point)[0]
    check(initial == QQ(9240)/48841, "incorrect starting step")
    cases = [
        (1, (), [1]),
        (2, (19, 23, 29, 31, 41, 53), [512, 128, 48, 24, 6, 2, 1]),
        (3, (), [1]),
        (4, (19, 23, 29, 31, 37, 41, 43, 53, 61, 79, 173, 241),
         [4096, 1024, 384, 192, 144, 108, 70, 18, 8, 7, 5, 3, 1]),
    ]
    for n, primes, expected in cases:
        a = d/((2*n)*point)[0]
        check(0 < a < 1 and (a/d).is_square(), "incorrect step class")
        check((1-a).is_square() and (1+a).is_square(), "nonaxial step")
        check(4*a*(1-a*a)/(1+a*a)**2 == d/((4*n)*point)[0], "doubling identity failed")
        counts = twist_counts(a, primes)
        check(counts == expected, "sieve counts changed")
        print(f"Step from {2*n}Q: twist counts {counts}")
    print("Rank(E_2310) = 1. For the four steps tested all rational points lift.")


if __name__ == "__main__":
    main()
