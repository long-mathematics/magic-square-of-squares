"""The level-two curve of one unit norm test: an exact check.

For a unit triple, after scaling the two fourth-root coordinates x, y by eighth
roots of unity, one norm test reads

    F G = (1 + x^4 + y^4)(1 + x^-4 + y^-4).

On the genus-one curve E: (1+x+y)(x+y+xy) = 2xy this product equals
2((z^2-4z+8)/z)^2 with z = (1+x+y)^3/(xy), so it is a square over Q(sqrt2).
The script verifies the identity, smoothness and genus of E, the six boundary
points and their directions, the absence of boundary cancellation, and that the
two factors have the same twelve simple zeros on E.  Python 3 with SymPy.
"""
import sympy as sp

assert __debug__
x, y, t = sp.symbols('x y t')
C = sp.expand((1 + x + y) * (x + y + x * y) - 2 * x * y)

# 1. the square identity on E
S, P = 1 + x + y, x * y
z = S ** 3 / P
F = 1 + x ** 4 + y ** 4
G = 1 + x ** -4 + y ** -4
lhs_minus_rhs = sp.together(F * G - 2 * ((z ** 2 - 4 * z + 8) / z) ** 2)
num = sp.expand(sp.numer(lhs_minus_rhs))
q, r = sp.div(sp.Poly(num, x, y), sp.Poly(C, x, y))
assert r.is_zero, "identity fails"
# F/G is (xy(1+x+y))^2/2 on E: the factors share all zeros with equal orders
ratio = sp.expand(sp.numer(sp.together(F - G * (x * y * (1 + x + y)) ** 2 / 2)))
assert sp.div(sp.Poly(ratio, x, y), sp.Poly(C, x, y))[1].is_zero

# 2. E is a smooth curve of bidegree (2,2) in P^1 x P^1, hence of genus one
X0, X1, Y0, Y1 = sp.symbols('X0 X1 Y0 Y1')
H = sp.expand(X0 ** 2 * Y0 ** 2 * C.subs({x: X1 / X0, y: Y1 / Y0}))
for chart in [(X0, Y0), (X0, Y1), (X1, Y0), (X1, Y1)]:
    h = H.subs({chart[0]: 1, chart[1]: 1})
    vars_ = [v for v in (X0, X1, Y0, Y1) if v not in chart]
    sing = sp.solve([h] + [sp.diff(h, v) for v in vars_], vars_, dict=True)
    assert sing == [], (chart, sing)

# 3. boundary of the torus: six points, one per hexagon direction.  In each
#    chart (a,b) with x = a or 1/a, y = b or 1/b, the point is smooth; when both
#    chart coordinates vanish the tangent is transversal to both axes, and when
#    one coordinate is a unit the curve is a graph over the vanishing one.
a, b = sp.symbols('a b')
charts = {
    (1, 1): ((a, b), (0, 0)),
    (1, 0): ((a, b), (0, -1)),
    (0, 1): ((a, b), (-1, 0)),
    (-1, -1): ((1 / a, 1 / b), (0, 0)),
    (-1, 0): ((1 / a, b), (0, -1)),
    (0, -1): ((a, 1 / b), (-1, 0)),
}
directions = set()
for d, ((xa, yb), (pa, pb)) in charts.items():
    h = sp.expand(sp.numer(sp.together(C.subs({x: xa, y: yb}))))
    assert h.subs({a: pa, b: pb}) == 0
    ga, gb = [sp.diff(h, v).subs({a: pa, b: pb}) for v in (a, b)]
    if d in ((1, 1), (-1, -1)):
        assert ga != 0 and gb != 0          # transversal to both axes: simple zeros of a and b
    elif d[1] == 0:
        assert gb != 0                       # graph over a: ord a = 1, b a unit
    else:
        assert ga != 0                       # graph over b
    directions.add(d)
# no other boundary points: on x = 0 the curve gives y(1+y) = 0, etc.
assert sp.factor(C.subs(x, 0)) == sp.factor(y * (y + 1))
assert sp.factor(C.subs(y, 0)) == sp.factor(x * (x + 1))
assert directions == {(1, 1), (1, 0), (0, 1), (-1, -1), (-1, 0), (0, -1)}

# 4. zeros of F on E: 2 points over each root of (x^2+x+1)(x^4-x^2+1), all
#    transversal intersections, so F has 12 simple zeros (and G the same ones)
R = sp.Poly(sp.resultant(C, sp.expand(F), y), x)
assert sp.factor(R.as_expr()) == 2 * (x ** 2 + x + 1) ** 2 * (x ** 4 - x ** 2 + 1) ** 2
Ff = sp.expand(F)
jac = sp.Matrix([[sp.diff(C, x), sp.diff(C, y)], [sp.diff(Ff, x), sp.diff(Ff, y)]]).det()
npts = 0
for x0 in sp.Poly((x ** 2 + x + 1) * (x ** 4 - x ** 2 + 1), x).nroots(n=40):
    ys = sp.Poly(C.subs(x, x0), y).nroots(n=40)
    assert len(ys) == 2 and abs(ys[0] - ys[1]) > 1e-20
    for y0 in ys:
        assert abs(sp.N(Ff.subs({x: x0, y: y0}), 40)) < 1e-25
        assert abs(sp.N(jac.subs({x: x0, y: y0}), 40)) > 1e-10
        npts += 1
assert npts == 12
print("E: smooth genus one, six boundary directions", sorted(directions))
print("FG = 2((z^2-4z+8)/z)^2 on E; F/G = (xy(1+x+y))^2/2; F has 12 simple zeros, all shared with G")
print("hence #Supp(D_F + D_G) = 12 = 24n with 2n = 1 boundary point per direction")
