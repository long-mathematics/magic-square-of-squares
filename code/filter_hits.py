"""Verify block_sieve output and test the exact norm square. No dependencies."""
from functools import lru_cache
from math import isqrt
from sys import stdin
from collections import Counter

def prime(n):
    return n>2 and all(n%k for k in range(2,isqrt(n)+1))


@lru_cache(None)
def gaussian(p):
    assert prime(abs(p)) and abs(p)%16==1
    for y in range(2,isqrt(abs(p))+1,2):
        x=isqrt(abs(p)-y*y)
        if x*x+y*y==abs(p):
            return x,y if p>0 else -y
    raise ValueError(p)


def prod(z,w):
    x,y=z
    a,b=w
    return x*a-y*b,x*b+y*a


def conj(z):
    return z[0],-z[1]


def fourth(z):
    t=prod(z,z)
    return prod(t,t)


@lru_cache(None)
def pair(a,b):
    return fourth(prod(gaussian(a),gaussian(b)))


def test(row):
    assert len(row)==10
    p,*cols=row
    gaussian(p)
    assert len({abs(x) for x in [p]+[x for i,x in enumerate(cols) if i%3<2]})==7
    coeffs=cols[2::3]
    assert all(c in (-1,1) for c in coeffs)
    terms=[pair(*cols[j:j+2]) for j in (0,3,6)]
    # H=sum c_j * conjugate(beta_j)^4 * product of the other beta_k^4.
    vectors=[prod(conj(z),prod(terms[i-1],terms[i-2])) for i,z in enumerate(terms)]
    x,y=[sum(c*t for c,t in zip(coeffs,r)) for r in zip(*vectors)]
    norm=x*x+y*y
    assert norm>0 and norm%p**4==0
    # Since p^4 is a rational square, strip it before testing.
    v=norm//p**4
    return v==isqrt(v)**2

if __name__=='__main__':
    count=Counter()
    for line in stdin:
        row=list(map(int,line.split()))
        count[row[0]]+=1
        if test(row):
            raise ValueError(('square survivor',row))
    print(sum(count.values()),'verified hits, zero square norms')
