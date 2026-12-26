"""Independent small search, dyadic signature count and quartic symbol checks."""
from itertools import combinations, product
from math import isqrt
from subprocess import check_output
from sys import argv

def primes(n):
    sieve = bytearray([1])*(n+1)
    for i in range(2,n+1):
        if sieve[i]:
            yield i
            for j in range(i*i,n+1,i):
                sieve[j] = 0

def eligible(p):
    return any(all(pow(t,(p-1)//4,p)==1 for t in (x,1+x,1-x))
               for x in range(2,p-1))

def coords(p):
    return next((a,b) for b in range(4,isqrt(p)+1,4)
                for a in [isqrt(p-b*b)] if a*a+b*b==p)

def canonical(p,terms):
    t=sorted(terms)
    return p,tuple((a,b,c*t[0][2]) for a,b,c in t)

def direct(pool,mode):
    answer=set()
    for p in pool:
        m=p**4
        A,B=coords(p)
        # Newton lift a root obtained from the representation of p.
        i=A*pow(B,-1,p)%p
        for h in (p*p,m):
            i=(i-(1+i*i)*pow(2*i,-1,h))%h
        assert (i*i+1)%m==0
        w={}
        for q in pool:
            if (q==p or (mode!='free' and q>p) or (mode=='twice' and 2*q<p)
                or (mode=='tight' and 5*q<4*p)):
                continue
            a,b=coords(q)
            for s in (-1,1):
                w[s*q]=pow(a+s*b*i,8,m)*pow(q,-4,m)%m
        pairs=[(a,b,w[a]*w[b]%m) for a,b in combinations(w,2) if abs(a)!=abs(b)]
        lookup={}
        for a,b,x in pairs:
            for s in (-1,1):
                lookup.setdefault(s*x%m,[]).append((a,b,s))
        # The first coefficient may be fixed positive. Keep all possible
        # third terms, without sorting by residue or folding at m/2.
        for (a,b,x),(c,d,y) in combinations(pairs,2):
            for s,r in ((1,(-x-y)%m),(-1,(y-x)%m)):
                for f,g,t in lookup.get(r,()):
                    if len({abs(k) for k in (a,b,c,d,f,g)})==6:
                        answer.add(canonical(p,[(a,b,1),(c,d,s),(f,g,t)]))
    return answer

def compare(binary):
    X=1800
    pool=[p for p in primes(X) if p%16==1 and eligible(p)]
    assert min(pool)==113
    for mode in ('free','largest','twice','tight'):
        actual=[]
        for row in check_output([binary,str(X),mode,'2']).splitlines():
            p,*cols=map(int,row.split())
            actual.append(canonical(p,list(zip(*[iter(cols)]*3))))
        assert len(actual)==len(set(actual))
        assert set(actual)==direct(pool,mode)
        print(mode,len(actual),'disjoint records agree')

def dyadic():
    V=[(1,)+v for v in product((-1,1),repeat=3)]
    groups={}
    for i,(a,b,c,d) in enumerate(V):
        key=(0,a*c) if c==d else (1,b*c)
        groups.setdefault(key,[]).append(i)
    assert sorted(map(len,groups.values()))==[2]*4
    good=matched=0
    # U = rho(1+4i)^2. Compute its powers directly in Z[i]/64.
    u,v=(-15* -15-8*8)*pow(17,-2,64)%64,(-30*8)*pow(17,-2,64)%64
    x,y=1,0
    imag=[]
    for j in range(4):
        imag.append(y)
        x,y=(x*u-y*v)%64,(x*v+y*u)%64
    assert (x,y)==(1,0) and imag==[0,16,32,48]
    for bits in product((0,1),repeat=8):
        h=[sum(b*t for b,t in zip(bits,col)) for col in zip(*V)]
        works=False
        for z in (0,2):
            a,b,c,d=[imag[(t+z)%4] for t in h]
            works |= (a+b-c)%64==(a-b-d)%64==0
        assert works==all(sum(b for b,s in zip(bits,V) if s[2]*s[3]==t)%2==0
                          for t in (-1,1))
        good+=works
        if all(bits[i]==bits[j] for i,j in groups.values()):
            assert works
            matched+=1
    assert (good,matched)==(64,16)
    print('dyadic',good,'matched',matched)

def symbols():
    tests=[0,0]
    flips=[0,0]
    for p in primes(40000):
        if p%8!=1:
            continue
        x,y=coords(p)
        assert pow(2,(p-1)//4,p)==(-1)**(y//4)%p
        # If rho(beta)^4=1 mod q then q divides x*y*(x-y)*(x+y).
        # With prime norm and q = +/-1 mod 16, q must be quartic mod p.
        for n in (x,y,x-y,x+y):
            for q in primes(abs(n)):
                if q%16 in (1,15) and n%q==0:
                    assert pow(q,(p-1)//4,p)==1
                    tests[q%16==1]+=1
        # rho^4 = -1 iff the real part of beta^4 vanishes mod q.
        for q in primes(400):
            if q%16 not in (1,15) or (x**4-6*x*x*y*y+y**4)%q:
                continue
            assert pow(q,(p-1)//4,p)==(-1)**((q+1)//16)%p
            flips[q%16==1]+=1
    print('inert, split symbol tests',*tests,'flips',*flips)

if __name__=='__main__':
    dyadic()
    symbols()
    compare(argv[1])
