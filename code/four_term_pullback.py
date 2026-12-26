"""Pull back a supplied four-term exceptional equation, not its height constant.

Python 3.10+ and SymPy. Input JSON is a list of [i,j,n,d] representing
sum (n/d) Y^i Z^j on the chart [1:Y:Z:-1-Y-Z]. For example
    python3 code/four_term_pullback.py --self-test
    python3 code/four_term_pullback.py equation.json --rank-only
Output prints a product as a list of factors in U=u/E,V=v/E, one per row.
The universal exceptional polynomial is not bundled or derived here.
"""
import argparse
import json
from itertools import product
import sympy as sp

U,V,X,Y,Z=sp.symbols("U V X Y Z")
P,M=U+V,U-V
ROWS=((U,V,M,1),(P,U,V,1),(U,M,V,1),(P,V,U,1),
      (M,-V,U,1),(P,M,V,2),(U,-V,P,1))

def decode(data):
    coeff={}
    for i,j,n,d in data:
        if any(type(x) is not int for x in (i,j,n,d)) or min(i,j)<0 or d==0:
            raise ValueError("Expected nonnegative exponents and rational coefficients")
        coeff[i,j]=coeff.get((i,j),0)+sp.Rational(n,d)
    coeff={key:c for key,c in coeff.items() if c}
    if not coeff:
        raise ValueError("The polynomial must be nonzero")
    return coeff

def norm_step(expr,symbol,square):
    # Reduce to even + symbol * odd, then multiply by the conjugate.
    parts=[sp.S.Zero,sp.S.Zero]
    for (power,),c in sp.Poly(expr,symbol).terms():
        parts[power%2]+=c*square**(power//2)
    return sp.expand(parts[0]**2-square*parts[1]**2)

def pullback(coeff,row):
    r,s,t,m=row
    assert sp.expand(r-s-m*t)==0
    n=max(i+j for i,j in coeff)
    A=X-Y+sp.I*(r-s)
    B=Y-X+sp.I*(r-s)
    C=-m*(Z+sp.I*t)
    expr=sp.expand(sum(c*A**(n-i-j)*B**i*C**j for (i,j),c in coeff.items()))
    for variable,offset in [(Z,t),(Y,s),(X,r)]:
        expr=norm_step(expr,variable,1-offset**2)
    result=sp.Poly(expr,U,V,domain=sp.QQ)
    if result.is_zero or result.total_degree()>8*n:
        raise ArithmeticError("Unexpected norm or degree")
    return result

def self_test():
    trial=decode([[0,0,2,1],[1,0,3,1],[0,1,5,1]])
    for row in ROWS:
        r,s,t,m=row
        assert pullback(decode([[0,0,1,1],[1,0,1,1]]),row).as_expr()==sp.expand((2*m*t)**8)
        # A+B+C is the negative fourth coordinate, a scalar times a unit.
        assert pullback(decode([[0,0,1,1],[1,0,1,1],[0,1,1,1]]),row).as_expr()==m**8
        poly=pullback(trial,row)
        # Independent direct evaluation of all eight choices at a point
        # with no zero step. Work modulo 97 with split square roots.
        p=97
        roots={a*a%p:a for a in range(p)}
        ii=roots[p-1]
        u,v=next((a,b) for a in range(1,p) for b in range(1,a)
                 if len({(a*i+b*j)%p for i,j in product((-1,0,1),repeat=2)})==9
                 and all((1-(w%p)**2)%p in roots and (1-w*w)%p
                         for w in (a,b,a+b,a-b)))
        R,S,T=[int(w.subs({U:u,V:v}))%p for w in (r,s,t)]
        vals=[roots[(1-w*w)%p] for w in (R,S,T)]
        check=1
        for signs in product((-1,1),repeat=3):
            a,c,b=[(sign*x+ii*w)%p for sign,x,w in zip(signs,vals,(R,S,T))]
            A=a-c
            B=pow(c,-1,p)-pow(a,-1,p)
            C=-m*b
            assert (A+B+C+m*pow(b,-1,p))%p==0
            check=check*(2*A+3*B+5*C)%p
        assert check==int(poly.as_expr().subs({U:u,V:v}))%p
    # Check a genuinely quadratic input, with a nonintegral coefficient.
    trial=decode([[0,0,1,3],[2,0,1,1],[0,1,2,1]])
    assert pullback(trial,ROWS[0]).total_degree()<=16
    print("All seven norm maps passed. Test inputs only.")

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input",nargs="?")
    parser.add_argument("--rank-only",action="store_true")
    parser.add_argument("--self-test",action="store_true")
    args=parser.parse_args()
    if args.self_test:
        self_test()
    elif args.input:
        with open(args.input,encoding="utf-8") as file:
            coefficients=decode(json.load(file))
        for i,row in enumerate(ROWS[:6] if args.rank_only else ROWS,1):
            print(i,pullback(coefficients,row).as_expr())
    else:
        parser.error("Supply a polynomial or --self-test")
