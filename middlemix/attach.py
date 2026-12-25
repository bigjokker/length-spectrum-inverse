"""Gluing check. Coordinates normalized in 6P. No oracle for family membership."""
import sys,json
from pathlib import Path
from fractions import Fraction as F
from itertools import permutations,product
from collections import Counter
def plus(x,y):return (x[0]+y[0],x[1]+y[1])
def minus(x,y):return (x[0]-y[0],x[1]-y[1])
def neg(x):return (-x[0],-x[1])
def signs(x):return list(set((a*x[0],b*x[1])for a,b in product([-1,1],repeat=2)))
def in6(x):return x[0]%6==0 and (x[0]-x[1])%12==0
def eq(x,y):return in6(minus(x,y))
def inv(x,y):return eq(x,y) or eq(x,neg(y))
def images(x,A):
    for s,t in product([-1,1],repeat=2):
        u,v=x[0]*s,x[1]*t
        yield (u,v)
        if A==1:yield (v,u)
        if A==3:
            r=(u+3*v)/2;s=(u-v)/2
            yield (r,s)
            yield (r,-s)
def conv(x):
    return tuple(F(i)for i in x)
U,V,W=map(conv,[(-3,1),(1,3),(4,-2)])
def isosc(x,y,A):
    return any(eq(z,y)for z in images(x,A))
def printed(x,y,A,H):
    # enumerate the same K isometry at both arguments
    for u,v in [(U,V),((F(3),F(1)),(F(1),F(-3)))]:
        for q1,q2 in zip(images(u,A),images(v,A)):
            pp=[(q1,q2)]
            if H:pp+=[(q1,neg(plus(q1,q2))),(neg(plus(q1,q2)),q2)]
            if any((eq(x,l)and eq(y,r)) or (eq(x,r)and eq(y,l))for l,r in pp):return True
    return False
def shortest(x,A):
    return min((x[0]+i)**2+A*(x[1]+j)**2 for i,j in product(range(-18,19,6),repeat=2)if (i-j)%12==0)
def check(name,R,items):
    A=F(R[0][1],R[0][0])
    if not all(a*A==b for a,b,c in R):A=0
    H=name in ('pos','neg') and all(c==0 for a,b,c in R)
    if A==3 and not H:
        # Choose polarity with S=3 if the low plane is hexagonal.
        if name in ('top','dual') or all(c for a,b,c in R):return {"opposite":1},None
        assert name in ('pos','neg')
        H=True # only the g=0 face can have this polarity
    good=Counter()
    if not all(items):return {},['varies',items]
    def read(t):return conv(t[1:])
    if name=='dual':
        if isosc(read(items[0]),W,A):return {'rigid':1},None
        return {},['one',items]
    if name=='top':
        assert all((isosc(read(i),U,A)and isosc(read(j),V,A))or(isosc(read(j),U,A)and isosc(read(i),V,A)) for i,j in [items])
        i,j=items;lay=[(read(i),read(j),None)]
    else:
        Uo=0 if name=='pos'else 1
        lay=[tuple(map(read,tup))for tup in permutations(items)
              if H or [i[0][2]for i in tup]==[Uo,Uo,1-Uo]]
        assert lay
    for u,v,w in lay:
        for x,y in product(signs(u),signs(v)):
            z=plus(x,y)
            if w is not None and not any(eq(z,q)for q in signs(w)):
                good['wrong sum']+=1;continue
            if printed(x,y,A,H):
                good['printed']+=1;continue
            if w is None and all(shortest(z,F(t,s))<16+4*F(t,s)for s,t,_ in R):
                # a minimum of linear forms need not be convex; require one COMMON strict witness
                if any(all(s*(z[0]+i)**2+t*(z[1]+j)**2<16*s+4*t for s,t,_ in R)
                       for i,j in product(range(-18,19,6),repeat=2)if (i-j)%12==0):
                    good['low']+=1;continue
            if w is None and A==1:
                mz=shortest(z,A)
                md=shortest(minus(x,y),A)
                # If S=1 and R=1, the two axial charges tie. Otherwise S>=2
                # when R=1 in our polarity, and a high z is already decisive.
                if mz>20 and min(mz,md)<20:
                    good['square']+=1;continue
            return {},['bad',x,y,z,A,H]
    return good,None
P=Path(__file__).resolve().parent
def test(tag):
    D=json.loads((P/('CENTRES_'+tag+'.json')).read_bytes())
    allcounts=Counter();bad=[]
    for i,(R,Z,fixed,aa,bb)in enumerate(D['rows']):
        counts,msg=check(tag,R,fixed)
        if msg:
            bad.append([i,R,msg])
        else:allcounts.update(counts)
    print(tag,len(D['rows']),allcounts,'bad',len(bad),flush=True)
    for q in bad[:10]:print(q,flush=True)
    assert not bad and len(D["rows"])==dict(dual=9,top=21,pos=1186,neg=1441)[tag]
    return bad
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    assert not sys.argv[1:]
    for arg in ('dual','top','pos','neg'):test(arg)
