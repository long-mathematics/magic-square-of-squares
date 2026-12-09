"""Check the finite weighted classification of center roots p^2 q^2 r.

Ordinary Python 3 suffices for the census and all inequalities. The additional
Laurent certificates use SageMath. See notes/p2q2r.md.
"""

from fractions import Fraction
from functools import cache
from itertools import combinations, product
import json
from math import gcd, isqrt
from pathlib import Path

from audit_schwarz_p2qr import bounds_for, impossible, normrow

WIDTHS = (2, 2, 1)
SIGNS = tuple((1,) + tail for tail in product((1, -1), repeat=3))
MULTIPLIERS = ((0,1,1,-1), (1,0,1,1), (1,-1,0,2), (1,1,2,0))


def determinant(a, b, c):
    return sum(a[j]*(b[(j+1)%3]*c[(j+2)%3] - b[(j+2)%3]*c[(j+1)%3])
               for j in range(3))


def canonical(rows):
    images = []
    for first, second in (rows[:2], rows[1::-1]):
        for x, y in product(range(2), repeat=2):
            cols = (x, 1-x, 2+y, 3-y)
            orientation = [1 if first[j] < 0 else -1 for j in cols]
            images.append(tuple(normrow([row[j]*s for j,s in zip(cols,orientation)])
                                for row in (first,second,rows[2])))
    return min(images)


def signatures():
    small = {normrow(v) for v in product((-1,0,1),repeat=4) if v.count(0)<=1}
    large = {v for v in product((-2,-1,1,2), repeat=4)
             if sum(abs(x)==1 for x in v)==1 and v[0]<0}
    result = set()
    for o, second, third in product(range(4),large,small):
        first = tuple(-1 if j==o else -2 for j in range(4))
        rows = (first,second,third)
        cols = list(zip(*rows))
        if len(set(cols))==4 and any(determinant(*triple) for triple in combinations(cols,3)):
            result.add(canonical(rows))
    return sorted(result)


def common_triples(rows):
    for o in range(4):
        cols = [j for j in range(4) if j!=o]
        for i,k in combinations(range(3),2):
            if all(abs(rows[i][j])==WIDTHS[i] and abs(rows[k][j])==WIDTHS[k] for j in cols):
                if len({rows[i][j]*rows[k][j] for j in cols})==1:
                    return True
    return False


def corner_bounds(rows):
    result = set()
    for o in range(2):
        cols = [j for j in range(4) if j!=o]
        for tail in product((-1,1),repeat=2):
            exponents = []
            for row,k in zip(rows,WIDTHS):
                triple = [s*row[j] for j,s in zip(cols,(1,)+tail)]
                n = 2*max(min(triple),-max(triple))
                if abs(row[o])<k and len(set(triple))==1:
                    n += 4*(k-abs(row[o]))
                exponents.append(n)
            result.add((tuple(exponents),Fraction(2),True))
    return result


def prime(n):
    return n>1 and all(n%a for a in range(2,isqrt(n)+1))


@cache
def prime_floor(e,w,sign,edge):
    p,step = (17,8) if edge else (5,4)
    while not (prime(p) and pow(sign*2**w,(p-1)//gcd(p-1,2*e),p)==1):
        p += step
    return p


def local_bounds(rows,signs):
    result = set()
    for i,(row,k) in enumerate(zip(rows,WIDTHS)):
        o = next((j for j in range(4) if abs(row[j])<k),None)
        if o is None:
            continue
        h = k-abs(row[o])
        cols = [j for j in range(4) if j!=o]
        orient = [row[j]//k for j in cols]
        scalar = [MULTIPLIERS[o][j]*signs[j]*s for j,s in zip(cols,orient)]
        for u,v in product(range(-6,7),repeat=2):
            if gcd(u,v)!=1 or (u,v)<(0,0) or abs(u+v)>6:
                continue
            t = (u,v,-u-v)
            d = [sum(a*s*r[j] for j,a,s in zip(cols,t,orient)) for r in rows]
            e = gcd(*d)
            w = abs(sum(a for a,c in zip(t,scalar) if abs(c)==2))
            sign = (-1)**(sum(a for a,c in zip(t,scalar) if c<0)%2)
            if not e:
                n = abs(sign*2**w - 1)
                if 0<n<5**(2*h):
                    return None
                continue

            def add(power,degree,divide,rhs):
                assert all(n%divide==0 for n in d)
                vector = tuple(power if j==i else -degree*abs(n)//divide for j,n in enumerate(d))
                result.add((vector,Fraction(rhs),True))

            if w==0:
                add(4*h,1,1,2)
                if sign==1:
                    add(4*h,1,1,1)
                    if e%2==0:
                        add(8*h,1,1,4)
                if e%3==0:
                    add(2*h,1,3,3)
            elif w==1:
                add(2*h,2,1,Fraction(9,73))
            elif w%2==0:
                add(2*h,1,1,(1+2**(w//2))**2)
            floor = prime_floor(e,w,sign,o>=2)
            result.add((tuple(-int(j==i) for j in range(3)),Fraction(1,floor),False))
    return result


def fixed_prime_test(rows,signs):
    """Check phase equations exactly modulo the inert prime 10007."""
    def possible_bases(limit):
        result=[]
        for p in range(5,limit,4):
            if prime(p):
                exponent=1
                while p**exponent < limit:
                    result.append((p,exponent))
                    exponent+=1
        return result

    prime_lists = [possible_bases(limit) for limit in (41,13,323)]
    assert list(map(len,prime_lists))==[6,1,35]
    modulus = 10007

    def multiply(z,w):
        a,b=z
        c,d=w
        return (a*c-b*d)%modulus, (a*d+b*c)%modulus

    def power(z,n):
        if n<0:
            z=(z[0],-z[1])
        result=(1,0)
        for _ in range(abs(n)):
            result=multiply(result,z)
        return result

    def phases(p,exponent):
        a=next(a for a in range(1,isqrt(p)+1) if isqrt(p-a*a)**2==p-a*a)
        b=isqrt(p-a*a)
        x,y=power((a,b),4)
        inv=pow(p*p,-1,modulus)
        phase=(x*inv%modulus,y*inv%modulus)
        unit=power(phase,exponent)
        return unit,(unit[0],-unit[1]%modulus)

    for primes in product(*prime_lists):
        if len({p for p,exponent in primes})<3:
            continue
        for choice in product(*(phases(*base) for base in primes)):
            offsets=[]
            for c,sg in zip(zip(*rows),signs):
                z=(1,0)
                for unit,n in zip(choice,c):
                    z=multiply(z,power(unit,n))
                offsets.append(sg*z[1])
            a,b,c,d=offsets
            assert (a+b-c)%modulus or (a-b-d)%modulus


def read_certificates():
    data = json.loads(Path(__file__).with_name('p2q2r_bounds.json').read_text())
    return {(i,tuple(signs)):record for i,signs,record in data}


def verify_subset(record, available):
    selected = {(tuple(v),Fraction(n,d),strict) for v,n,d,strict in record}
    assert selected<=available and impossible(selected)


def census(verbose=False):
    forms = signatures()
    mixed = [m for m in forms if not common_triples(m)]
    surviving = [m for m in mixed if not impossible(bounds_for(m,WIDTHS))]
    assert (len(forms),len(mixed),len(surviving))==(312,272,41)
    path=Path(__file__).with_name('projected_phase_certificates.json')
    projected={(tuple(map(tuple,m)),tuple(s)) for m,s,_ in json.loads(path.read_text())['p2q2r']}
    expected={(m,s) for m in surviving if 0 not in m[2] for s in SIGNS}
    assert len(expected)==104 and projected==expected
    witnesses=read_certificates()
    pending=[]
    totals={'inequality':0,'congruence':0,'finite':0}
    for i,m in enumerate(surviving):
        if 0 not in m[2]:
            continue
        base=bounds_for(m,WIDTHS)|corner_bounds(m)
        for signs in SIGNS:
            record=witnesses.pop((i,signs),None)
            if record is None:
                pending.append((i,m,signs))
                continue
            extra=local_bounds(m,signs)
            if record=='congruence':
                assert extra is None
                totals['congruence']+=1
                continue
            available=base|extra
            if record[0]=='finite':
                assert len(record[1])==3
                for j,(limit,selected) in enumerate(zip((41,13,323),record[1])):
                    cap=(tuple(-int(k==j) for k in range(3)),Fraction(1,limit),False)
                    verify_subset(selected,available|{cap})
                fixed_prime_test(m,signs)
                totals['finite']+=1
            else:
                verify_subset(record,available)
                totals['inequality']+=1
    assert not witnesses and totals=={'inequality':174,'congruence':8,'finite':2}
    assert len(pending)==40 and len({i for i,_,_ in pending})==7
    if verbose:
        print('312 matrices, 40 aligned-triple exclusions, 231 height exclusions.')
        print('13 full-row projections cover 104 signs. On 28 remaining matrices:', totals)
        print('Integral-polynomial stage:',len(pending),'signs on',len({i for i,_,_ in pending}),'matrices.')
    return pending


if __name__=='__main__':
    census(True)
