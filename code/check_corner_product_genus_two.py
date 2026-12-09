"""Replay the split 2-descent for the fixed axial offset 840/1369 (Python 3.9+)."""

from math import isqrt, lcm, prod

from check_slope_descent import BinaryBasis, rank_bound, require, square_class


def local_kummer_at_two(roots, x):
    """Return four dyadic squareclasses for [(x,y) - infinity]."""
    values = [x - root for root in roots]
    if x in roots:
        index = roots.index(x)
        values[index] = prod(value for value in values if value)
    return sum(square_class(value, 2) << (3 * i)
               for i, value in enumerate(values[:4]))


def main():
    a, d = 840, 1369
    require(isqrt(d)**2 == d, "the original quintic has a nontrivial twist")
    roots = tuple(sorted((-d, -d-a, -d+a, d-a, d+a)))
    f0 = prod(-root for root in roots)
    require(isqrt(f0)**2 == f0, "inversion gives a nontrivial sextic twist")

    # x = scale / z moves quintic infinity to the branch z = 0.
    scale = lcm(*(abs(root) for root in roots))
    branches = (0, *(scale // root for root in roots))
    generators, constraints, upper = rank_bound(branches)
    require((generators, constraints, upper) == (44, 39, 1),
            "unexpected global descent dimensions")

    # The first four roots are rational Weierstrass points. The fifth class
    # comes from the rational point (0, sqrt(f0)) on the original quintic.
    classes = [local_kummer_at_two(roots, x) for x in (*roots[:4], 0)]
    basis = BinaryBasis()
    for value in classes:
        basis.add(value)
    require(len(basis.pivots) == 5, "the rational Kummer classes are dependent")
    print("Integral quintic roots:", roots)
    print("Monic sextic branches:", branches)
    print(f"Split descent: {generators} generators, {constraints} constraints, rank <= {upper}.")
    print("Dyadic Kummer classes:", " ".join(f"{value:03x}" for value in classes))
    print("Five independent rational classes modulo 2. Jacobian rank = 1.")


if __name__ == "__main__":
    main()
