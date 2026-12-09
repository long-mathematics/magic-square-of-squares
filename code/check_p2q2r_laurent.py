"""Verify the forty final p^2 q^2 r signed systems with SageMath."""

import json
from pathlib import Path

from sage.all import PolynomialRing, QQ, QuadraticField

from check_p2q2r import census
from check_rank_intermediate import check, equations, values
from check_rank_p2qrs import AXES, integrality

RING = PolynomialRing(QQ, names=('x','y'), order='degrevlex')
X,Y = RING.gens()
GAUSSIANS = QuadraticField(-1,'ii')


def gaussian_root_check(resultant):
    check(resultant != 0,'identically zero resultant')
    if resultant.is_constant():
        return 0
    univariate = resultant.univariate_polynomial()
    for factor, _ in univariate.factor():
        if factor.degree()<=2:
            for root in factor.roots(GAUSSIANS,multiplicities=False):
                check(root.norm()!=1 or root**4==1,'admissible Gaussian phase')
    return int(univariate.degree())


def possible_factors(poly):
    # Monomials are units and nonconstant binomials with coefficients ±1
    # would impose a torsion relation on phases of distinct prime supports.
    check(poly!=0,'zero polynomial in plane model')
    result = []
    for factor,_ in poly.factor():
        coeffs = factor.coefficients()
        if len(coeffs)==1 or (len(coeffs)==2 and abs(coeffs[0])==abs(coeffs[1])):
            continue
        result.append(factor)
    return result


def plane_model(rows,signs):
    triples=[]
    for coefficients in ((1,1,-1,0),(1,-1,0,-1)):
        layers=[{} for _ in range(3)]
        for (a,b,c),large,s in zip(zip(*rows),coefficients,signs):
            if not large:
                continue
            for t in (-1,1):
                layer=layers[1+c*t]
                key=(2+a*t,2+b*t)
                layer[key]=layer.get(key,0)+s*large*t
        triples.append([RING(layer) for layer in layers])
    (C,B,A),(F,E,D)=triples
    numerator=C*D-A*F
    denominator=A*E-B*D
    projection=numerator**2-denominator*(B*F-C*E)
    factors=possible_factors(projection)
    check(len(factors)==1,'plane projection does not give a unique possible component')
    common=numerator.gcd(denominator)
    check(not possible_factors(common),'denominator gcd may vanish')
    numerator=numerator//common
    denominator=denominator//common
    gaussian_root_check(numerator.resultant(denominator,Y))
    return factors[0],numerator,denominator


def reduced_numerator(auxiliary,constant,numerator,denominator):
    coefficients=auxiliary.copy()
    coefficients[0,0,0]=coefficients.get((0,0,0),0)-constant
    low=[min(0,min(m[j] for m in coefficients)) for j in range(3)]
    high=max(0,max(m[2] for m in coefficients))
    return sum(c*X**(a-low[0])*Y**(b-low[1])
               *numerator**(k-low[2])*denominator**(high-k)
               for (a,b,k),c in coefficients.items())


def check_case(matrix,signs,widths,terms):
    check(len(widths)==3 and all(type(w) is int and 1<=w<=6 for w in widths),'bad box')
    check(all(len(t)==4 and all(type(n) is int for n in t) for t in terms),'bad term')
    auxiliary={(a,b,c):v for a,b,c,v in terms}
    check(terms and len(auxiliary)==len(terms) and sum(auxiliary.values())==0,'bad polynomial')
    cols=list(zip(*matrix))
    eqs=equations(cols,signs)
    check(all(len(f)==6 for f in eqs),'colliding phase equations')
    integrality(eqs,[auxiliary],AXES,widths)
    projection,numerator,denominator=plane_model(matrix,signs)
    constants=values(cols,signs,[auxiliary])
    degrees=[]
    for (c,) in constants:
        polynomial=reduced_numerator(auxiliary,c,numerator,denominator)
        remainder=polynomial.reduce([projection])
        degrees.append(gaussian_root_check(projection.resultant(remainder,Y)))
    return len(constants), max(degrees)


def main():
    cases=census()
    path=Path(__file__).with_name('p2q2r_laurent.json')
    records=json.loads(path.read_text())
    data={(i,tuple(s)):(w,terms) for i,s,w,terms in records}
    check(len(records)==len(data)==len(cases),'unexpected certificate count')
    count=max_degree=0
    for i,m,s in cases:
        w,terms=data.pop((i,s))
        systems,degree=check_case(m,s,w,terms)
        count+=systems
        max_degree=max(max_degree,degree)
    check(not data,'unused certificate')
    print(f'{len(cases)} signed systems passed, {count} resultant checks, maximum degree {max_degree}.')


if __name__=='__main__':
    main()
