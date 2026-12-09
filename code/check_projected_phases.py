"""Check two-variable Laurent certificates for rows with a full prime group.

Run with SageMath-enabled Python. See notes/projected-phases.md. Modes p3qr,
p2q2r and p4qr restrict the calculation to the indicated center shape.
"""
import argparse
from collections import Counter, defaultdict
from itertools import product
import json
from pathlib import Path

from sage.all import PolynomialRing, QQ, QuadraticField

from check_rank_intermediate import powers

UNIVARIATE = PolynomialRing(QQ, "v")
RING = PolynomialRing(QQ, names=("x", "y"))
X, Y = RING.gens()
GAUSSIANS = QuadraticField(-1, "ii")
INERT_PRIMES = (7, 11, 19, 23, 31, 43, 47, 59, 67, 71, 79)
CIRCLES = {prime: powers(prime) for prime in INERT_PRIMES}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def projection(rows, signs):
    """Eliminate the common phase after orienting a full row."""
    full = next(i for i, row in enumerate(rows) if len(set(map(abs, row))) == 1 and all(row))
    orientation = [1 if entry > 0 else -1 for entry in rows[full]]
    columns = [tuple(direction * rows[i][j] for i in range(3) if i != full)
               for j, direction in enumerate(orientation)]
    signed = [a*b for a, b in zip(signs, orientation)]
    first = [a*b for a, b in zip(signed, (1, 1, -1, 0))]
    second = [a*b for a, b in zip(signed, (1, -1, 0, -1))]
    result = defaultdict(int)
    for i, j in product(range(4), repeat=2):
        power = tuple(a-b for a, b in zip(columns[i], columns[j]))
        result[power] += first[i]*second[j] - first[j]*second[i]
    return {u: c for u, c in result.items() if c}


def layers(poly, axis, direction):
    """Separate along signed powers of one variable."""
    grouped = {}
    for u, coeff in poly.items():
        grouped.setdefault(direction*u[axis], {})[u[1-axis]] = QQ(coeff)
    return grouped


def shifted_polynomial(layer):
    shift = min(layer)
    return shift, UNIVARIATE({j-shift: c for j, c in layer.items()})


def check_rewrites(equation, auxiliary):
    for axis, direction in product(range(2), (1, -1)):
        divisor = layers(equation, axis, direction)
        work = layers(auxiliary, axis, direction)
        top = max(divisor)
        shift, lead = shifted_polynomial(divisor[top])
        for j in range(max(work), 0, -1):
            layer = {i: c for i, c in work.get(j, {}).items() if c}
            if not layer:
                continue
            offset, numerator = shifted_polynomial(layer)
            quotient, remainder = numerator.quo_rem(lead)
            require(not remainder, "pole removal failed")
            require(all(int(c.denominator()).bit_count() == 1 for c in quotient),
                    "pole removal introduced an odd denominator")
            for degree, coefficients in divisor.items():
                target = degree + j - top
                if target <= 0:
                    continue
                layer = work.setdefault(target, {})
                for i, c in quotient.dict().items():
                    for k, d in coefficients.items():
                        index = i + offset - shift + k
                        layer[index] = layer.get(index, 0) - c*d
            require(not any(work[j].values()), "leading layer survived division")


def residue_values(equation, auxiliary):
    bound = sum(map(abs, auxiliary.values()))
    candidates = {(a, b) for a in range(-32*(bound//32), bound+1, 32)
                  for b in range(-24*(bound//24), bound+1, 24) if a*a + b*b <= bound*bound}
    for prime, circle in CIRCLES.items():
        if len(candidates) <= 1:
            break
        order = len(circle)

        def evaluate(poly, i, j):
            real = imag = 0
            for (u, v), coeff in poly.items():
                a, b = circle[(i*u + j*v) % order]
                real += coeff*a
                imag += coeff*b
            return real % prime, imag % prime

        residues = {evaluate(auxiliary, i, j) for i, j in product(range(order), repeat=2)
                    if evaluate(equation, i, j) == (0, 0)}
        candidates = {z for z in candidates if (z[0] % prime, z[1] % prime) in residues}
    require((0, 0) in candidates, "identity point missing")
    return candidates


def clear_laurent(poly):
    shift = tuple(-min(0, min(u[k] for u in poly)) for k in range(2))
    factor = X**shift[0] * Y**shift[1]
    return RING({(i + shift[0], j + shift[1]): c for (i, j), c in poly.items()}), factor


def verify(rows, signs, terms):
    require(all(len(term) == 3 and all(type(v) is int for v in term) for term in terms),
            "invalid certificate term")
    auxiliary = {(i, j): c for i, j, c in terms}
    require(len(terms) == len(auxiliary) and sum(auxiliary.values()) == 0, "invalid certificate")
    equation = projection(rows, signs)
    require(equation, "identically zero projection")
    check_rewrites(equation, auxiliary)
    values = {(a, abs(b)) for a, b in residue_values(equation, auxiliary)}
    H, _ = clear_laurent(equation)
    max_degree = 0
    for a, b in values:
        difference = auxiliary.copy()
        difference[(0, 0)] = difference.get((0, 0), 0) - a
        f, monomial = clear_laurent(difference)
        if b:
            f = f**2 + (b*monomial)**2
        resultant = H.resultant(f, Y)
        require(resultant, "resultant vanished")
        if resultant.is_constant():
            continue
        elim = resultant.univariate_polynomial()
        max_degree = max(max_degree, elim.degree())
        for factor, _ in elim.factor():
            if factor.degree() > 2:
                continue
            for root in factor.roots(GAUSSIANS, multiplicities=False):
                require(root.norm() != 1 or root**4 == 1, "admissible Gaussian root")
    return len(values), max_degree


def records(mode):
    path = Path(__file__).with_name("projected_phase_certificates.json")
    result = {}
    for row_list, sign_list, terms in json.loads(path.read_text())[mode]:
        key = tuple(map(tuple, row_list)), tuple(sign_list)
        require(key not in result and terms, "missing or duplicate certificate")
        result[key] = terms
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", nargs="?", choices=("p3qr", "p2q2r", "p4qr"))
    args = parser.parse_args()
    for mode in ((args.mode,) if args.mode else ("p3qr", "p2q2r", "p4qr")):
        cases = records(mode)
        signs = {(1,) + tail for tail in product((-1, 1), repeat=3)}
        by_matrix = Counter(rows for rows, sign in cases)
        require(all({s for rows, s in cases if rows == m} == signs for m in by_matrix),
                "incomplete sign coverage")
        if mode in ("p3qr", "p4qr"):
            from check_p3qr import weighted_signatures, unsigned_bounds
            from audit_schwarz_p2qr import impossible

            width, magnitudes, counts = ((3, (1, 2), (5, 13)) if mode == "p3qr"
                                         else (4, (1, 3), (4, 19)))
            expected = set()
            for magnitude, expected_count in zip(magnitudes, counts):
                initial = weighted_signatures(magnitude, width)
                require(len(initial) == 134, "unexpected unsigned census")
                kept = {m for m in initial if not impossible(unsigned_bounds(m, (width, 1, 1)))}
                require(len(kept) == expected_count, "unexpected unsigned reduction")
                expected.update(m for m in kept if any(0 in row for row in m[1:]))
            require(set(by_matrix) == expected, f"{mode} coverage")
        total = max_degree = 0
        for (rows, sign), terms in cases.items():
            count, degree = verify(rows, sign, terms)
            total += count
            max_degree = max(degree, max_degree)
        print(f"{mode}: {len(by_matrix)} matrices, {len(cases)} signs, "
              f"{total} resultant checks, maximum degree {max_degree}", flush=True)


if __name__ == "__main__":
    main()
