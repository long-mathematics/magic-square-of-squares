"""Check each output by the cosine expansion, with exact integers only."""
from functools import cache
from math import isqrt, prod
from sys import stdin

@cache
def factor(q):
    n=abs(q)
    for x in range(1,isqrt(n)+1,2):
        y=isqrt(n-x*x)
        if x*x+y*y==n:
            return x,y if q>0 else -y
    raise ValueError(q)

@cache
def vector(a,b):
    x,y=factor(a)
    u,v=factor(b)
    r,s=x*u-y*v,x*v+y*u
    for _ in range(3):
        r,s=r*r-s*s,2*r*s
    return r,s,(a*b)**4

def check(record):
    p,*t=record
    items=[vector(a,b) for a,b in zip(t[::3],t[1::3])]
    signs=t[2::3]
    h=3*prod(z[2] for z in items)
    for i in range(3):
        r,s,_=items[i-1]
        u,v,_=items[i-2]
        h+=2*items[i][2]*signs[i-1]*signs[i-2]*(r*u+s*v)
    root=isqrt(h)
    assert h%p**4==0 and root*root<h<(root+1)**2

count=0
for line in stdin:
    check(list(map(int,line.split())))
    count+=1
print(count,'nonsquares confirmed')
