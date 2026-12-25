"""Exact arithmetic spotlights for the 105 reconstruction. No producer imports."""
from pathlib import Path
from itertools import permutations,product
from collections import Counter
from math import isqrt,prod
import json
P=Path(__file__).resolve().parent
data=json.loads((P/'FULL.json').read_bytes())
def det(M):
    n=len(M)
    return sum((-1)**sum(i>j for t,i in enumerate(p)for j in p[t+1:])*prod(row[i]for row,i in zip(M,p))for p in permutations(range(n)))
def dot(M,x,y):
    return sum(s*t*u for s,a in zip(x,M)for t,u in zip(a,y))
def pull(M,T):
    return [[dot(M,x,y)for x in T]for y in T]
def join(A,w):
    return [[sum(x*y for x,y in zip(w,t))for t in zip(*r)]for r in zip(*A)]
def coeff(M,B):
    d=det(M)
    assert d>0
    b=[isqrt(B*det([v[:i]+v[i+1:] for v in M[:i]+M[i+1:]])//d)for i in range(4)]
    out=Counter()
    for u in product(*(range(-x,x+1)for x in b)):
        n=dot(M,u,u)
        assert n>=0
        if n<=B:out[n]+=1
    return out
assert __debug__
roots=[data['M'],data['N']]
for R,H,j,T in data['symbolic']:
    assert abs(det(T))==1 and [pull(G,T)for G in roots[j]]==H
for p,T in data['isometries']:
    assert abs(det(T))==1 and pull(join(roots[0],p),T)==join(roots[1],p)
total=Counter()
for w,stats,items in data['scalar']:
    total.update(stats)
    for j,G,T in items:
        assert abs(det(T))==1 and pull(join(roots[j],w),T)==G
w=[1,3];G=[[8,2,4,2],[2,12,2,0],[4,2,16,-6],[2,0,-6,24]]
A,B=[join(M,w)for M in roots]
assert det(G)==det(A)==det(B)
q=coeff(A,112);r=coeff(G,112)
assert q==coeff(B,112)
n=min(t for t in set(q)|set(r)if q[t]!=r[t])
print('symbolic',len(data['symbolic']),'special',len(data['scalar']),sum(len(i[2]) for i in data['scalar']),'totals',sorted(total.items()))
print('equal determinant foil',w,det(G),'first gap',n,q[n],r[n])
