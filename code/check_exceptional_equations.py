"""Independent checks of the filtration and zero-center example. Run in Sage Python."""
from itertools import product
from math import comb
from sage.all import QQ, matrix, PolynomialRing, NumberField

def nullity(points, exponents):
    if not points:
        return len(exponents)
    return len(exponents) - matrix(QQ, [[u**i * v**j for i,j in exponents]
                                       for u,v in points]).rank()

def dimensions(seeds, limit=24):
    # These test orbits in the coefficient plane need not lift over Q.
    # Take all root signs over the algebraic closure. A nonzero product
    # of roots is a row scaling in each sign block.
    points = {(i*QQ(x)/32, j*QQ(y)/32) for a,b in seeds for x,y in [(a,b),(b,a)]
              for i,j in product([-1,1], repeat=2)}
    assert len(points) == 8*len(seeds)
    for a,b in points:
        entries = {1+i*a+j*b for i,j in product(range(-1,2),repeat=2)}
        assert len(entries) == 9 and 0 not in entries
    inv = {(a*a+b*b,a*a*b*b) for a,b in points}
    # Direct evaluation after imposing both axes by omitting pure powers.
    raw = {n:nullity(points, [(i,j) for i in range(1,n+1) for j in range(1,n-i+1)])
           for n in range(limit//2+1)}
    weighted = {n:nullity(inv, [(i,j) for i in range(n+1) for j in range((n-i)//2+1)])
                for n in range(limit//4+1)}
    first = None
    for d in range(limit+1):
        actual = sum(comb(8,l)*raw.get((d-l)//2,0) for l in range(9))
        predicted = sum(comb(8,l)*weighted.get((d-l-4-2*i-2*j-4*k)//4,0)
                        for l in range(9) for i,j,k in product(range(2), repeat=3))
        assert actual == predicted, (seeds,d,actual,predicted)
        if actual and first is None:
            first = d
    delta = min(m for m,w in weighted.items() if w)
    assert first == 4+4*delta
    return first

def check_fields():
    # The zero-center example in the text, with rational parameter u.
    R = PolynomialRing(QQ,'X')
    X = R.gen()
    K = NumberField(X**4-12*X**2+64,'w')  # w = sqrt(7)+i
    assert K(-1).is_square() and K(7).is_square()
    u = QQ(9)/16
    for n in range(5):
        assert u.valuation(2) == (-4 if n == 0 else 4+2*n)
        values = {K(i+j*u) for i,j in product(range(-1,2), repeat=2)}
        assert len(values) == 9 and all(v.is_square() for v in values)
        u = 4*u*(1-u*u)/(1+u*u)**2
    # A nonzero center with an off-center zero, including a missing
    # patch coordinate: a=1/4, b=3/4, so z_0=0. The nonzero
    # numerators have prime divisors among 2,3,5,7.
    from sage.all import QQbar
    a,b = QQ(1)/4, QQ(3)/4
    values = {1+i*a+j*b for i,j in product(range(-1,2),repeat=2)}
    assert len(values) == 9 and min(values)==0
    roots = [QQbar(v).sqrt() for v in values]
    assert {r**2 for r in roots} == {QQbar(v) for v in values}
    assert all(all(p in (2,3,5,7) for p in q.support()) for q in values if q)

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions.')
    seeds = [(1,3),(2,5),(4,7),(3,8),(2,9),(4,9)]
    cases = [seeds[:n] for n in range(len(seeds)+1)]
    # An extra pair of orbits on the same circle, s=65/1024.
    cases.append([(1,8),(4,7)])
    result = [dimensions(case) for case in cases]
    print('200 dimension comparisons passed. First degrees:', result)
    check_fields()
    print('Five zero-center grids and a distinct grid outside the affine patch passed.')
