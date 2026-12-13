"""Checks for notes/angular-progression.md, using only standard Python."""
from itertools import product
from math import gcd, isqrt

if not __debug__:
    raise SystemExit("Assertions must be enabled")

def val(x, p=2):
    assert x
    k=0
    while x%p==0:
        x//=p
        k+=1
    return k

def primes(n):
    n=abs(n)
    assert n
    p=2
    while p*p<=n:
        if n%p==0:
            yield p
            while n%p==0:
                n//=p
        p+=1
    if n>1:
        yield n

def chi2(t):
    assert t%2
    return (-1)**((t*t-1)//8)

def tau(t):
    assert t%8 in (1,7)
    return (-1)**((t*t-1)//16)

def symbol(t,p):
    c=pow(t,(p-1)//2,p)
    return c-p if c>1 else c

def character_test(a,b,chi_D,g=1):
    assert a and b and a+b and gcd(a,b)==1
    assert g>0 and chi_D in (-1,1)
    if (a-b)%(64*g*g):
        return False
    l=(a+b)//2
    for p in primes(a*b*l):
        if p%8 not in (1,7):
            return False
        left=1
        for r in primes(g):
            left*=symbol(p,r)**val(g,r)
        if left!=tau(p)*chi_D**((p-1)//2):
            return False
    return True

def small(a_sign,chi_D,bound=200):
    # Normalize b>0, b>|a|.  For a>0, restrict (a+b)/2 <= bound.
    # For a<0, restrict b to bound.  In this range 64*g^2 <= 400 forces g=1.
    for b in range(1,(bound if a_sign<0 else 2*bound)+1,2):
        for d in range(1,b,2):
            a=a_sign*d
            if (a+b)//2>bound or gcd(a,b)!=1:
                continue
            if character_test(a,b,chi_D):
                yield ((a+b)//2 if a>0 else b,a,b)

def mul(u,v,p):
    return ((u[0]*v[0]-u[1]*v[1])%p,(u[0]*v[1]+u[1]*v[0])%p)

def pw(z,n,p):
    if n<0:
        return pw((z[0],-z[1]),-n,p)
    t=(1,0)
    while n:
        if n&1:
            t=mul(t,z,p)
        z=mul(z,z,p)
        n//=2
    return t

def circle(p):
    yield (-1%p,0)
    for t in range(p):
        if (1+t*t)%p:
            v=pow(1+t*t,-1,p)
            yield (((1-t*t)*v)%p,(2*t*v)%p)

def check_local():
    cases=0
    for p in range(3,350,2):
        if list(primes(p))!=[p]:
            continue
        n=p-symbol(-1,p)
        C=set(circle(p))
        assert len(C)==n
        for z in C:
            ch=pw(z,n//2,p)
            if z[0]!=p-1:
                assert ch==(symbol(2+2*z[0],p)%p,0)
            if pw(z,4,p)==(1,0) and n%8==0:
                assert ch==(1,0)
            if pw(z,4*(n//(2**val(n))),p)==(p-1,0):
                assert n%8==0 and ch==(tau(p)%p,0)
            cases+=1
    print("finite-field circle elements",cases)

def check_lucas():
    count=0
    for r in range(1,40,2):
        for s in range(2,40,2):
            if gcd(r,s)!=1:
                continue
            x,y,D=r*r-s*s,2*r*s,r*r+s*s
            a,b=1,0
            for j in range(1,40):
                a,b=x*a-y*b,x*b+y*a
                if j%2:
                    t=b//y
                    assert (t-j*D**(j-1))%16==0 and gcd(t,D)==1
                    if j%8 in (1,7):
                        assert tau(t)==tau(j)*chi2(D)**((j-1)//2)
                    for p in primes(y):
                        assert (t-j*D**(j-1))%p==0
                    count+=1
    print("Lucas congruences",count)

def check_dyadic():
    # In Z/2^27 take the unique square root congruent to 1 mod 4,
    # at precision 2^26.  These are local points only.
    n=1<<26
    def phase(t):
        r=1
        for j in range(2,26):
            if (r*r+t*t-1)%(1<<(j+2)):
                r+=1<<j
        assert (r*r+t*t-1)%(2*n)==0
        return r,t%n
    count=0
    for a,b in product(range(-256,257,8),repeat=2):
        if 0 in (a,b,a+b,a-b):
            continue
        A,B,C,D=(phase(t) for t in (a,b,a+b,a-b))
        def order(z):
            return val(gcd(n,z[0]-1,z[1]))
        R,S=(mul(z,(A[0],-A[1]),n) for z in (C,D))
        assert order(R)==order(S)==val(b)
        assert order(mul(R,S,n))==val(a)+2*val(b)
        assert order(mul(mul(A,B,n),(C[0],-C[1]),n))==val(a)+val(b)+val(a+b)-1
        count+=1
    print("dyadic phase triples",count)

if __name__=="__main__":
    check_local()
    check_lucas()
    check_dyadic()
    for s,t in [(1,1),(1,-1),(-1,1)]:
        first=min(small(s,t))
        assert first==((97,1,193) if s==1 else (113,-79,113))
        print("sign(a)",s,"chi2(D)",t,"first permitted (index, a, b)",first)
