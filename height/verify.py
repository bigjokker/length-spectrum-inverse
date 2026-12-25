"""A closed-cone calculation for the projected height-one problem. All norms are squared."""
from itertools import product,combinations,permutations
from math import gcd,isqrt
from fractions import Fraction as F
from collections import Counter,defaultdict
from pathlib import Path
import json,sys
P=Path(__file__).resolve().parent
def dot(x,y):
    return x[0]*y[0]+x[1]*y[1]+x[2]*y[2]+x[3]*y[3]+x[4]*y[4]+x[5]*y[5]
def sub(x,y):return tuple(a-b for a,b in zip(x,y))
def primitive(r):
    d=gcd(*r)
    return tuple(a//d for a in r)
def one(i):return tuple(int(j==i)for j in range(6))
def cv(v,R):return tuple(dot(v,q)for q in R)
def inc(k,t):
    if t:return tuple(u*(u+2*h) for u,h in zip(k,(3,1,-1)))+(0,0,0)
    return tuple(x*x for x in k)+tuple(k)
def inT(k):return k[0]%2==0 and (k[1]-k[0])%6==0 and (k[2]-k[1])%6==0 and sum(k)%12==0
def alive(R):return any(q[0]for q in R)
def clip(C,f,equal=False):
    R,A=C
    val=cv(f,R);lo=[];hi=[];zero=[]
    for i,h in enumerate(val):
        (lo if h<0 else hi if h else zero).append(i)
    if not lo and(not equal or not hi):return C
    if not hi or (equal and not lo):
        return tuple(R[i]for i in zero),tuple(A[i]for i in zero)
    bit=1<<(max(A).bit_length())
    D={R[i]:A[i]|bit for i in zero}
    if not equal:D.update((R[i],A[i])for i in hi)
    for i in hi:
        for j in lo:
            b=A[i]&A[j]
            if any(k!=i and k!=j and b&a==b for k,a in enumerate(A)):continue
            q=primitive(tuple(val[i]*v-val[j]*u for u,v in zip(R[i],R[j])))
            assert q not in D
            D[q]=b|bit
    R=tuple(sorted(D))
    return R,tuple(D[q]for q in R)
def root():
    # Sorted nonnegative weights; p1 in [0,12a], two other signed intervals.
    h=[one(0),sub(one(1),one(0)),sub(one(2),one(1)),one(3)]
    for i in range(3):
        for s in ([-1]if not i else [-1,1]):
            h.append(tuple(a*12+b*s for a,b in zip(one(i),one(i+3))))
    R=set()
    for w in [(0,0,1),(0,1,1),(1,1,1)]:
        for a,b,c in product((0,12),(-12,12),(-12,12)):R.add(w+(a*w[0],b*w[1],c*w[2]))
    R=tuple(sorted(R))
    C=R,tuple(sum((dot(g,x)==0)<<i for i,g in enumerate(h))for x in R)
    for k in product(range(-12,13,2),repeat=3):
        if inT(k):C=clip(C,inc(k,False))
    return C
def offset(r):return sum((F(p*p,4*w)for w,p in zip(r,r[3:])if w),F(0))-9*r[0]-r[1]-r[2]
def axes(R):
    w=next(x for x in R if x[0])
    return [F(w[j+3],2*w[j]) if all(x[j]*w[j+3]==w[j]*x[3+j]for x in R)else None for j in range(3)]
def cloud(R):
    E=[offset(q)for q in R]
    if max(E)>0:return None
    out=set()
    for j,u in enumerate(R):
        if E[j] or not u[0]:continue
        inds=tuple(i for i,v in enumerate(R) if not E[i] and all(u[t+3]*v[t]==u[t]*v[t+3]for t in range(3)))
        if len(inds)==len(R):return None
        out.add(inds)
    return sorted(out)
def align(R):
    z=axes(R)
    if None in z or any(x.denominator>1 for x in z):return False
    for p in permutations(range(3)):
        if any(any(q[i]!=q[p[i]]for i in range(3))for q in R):continue
        for y in [(3,1,-1),(3,-1,1),(-3,1,-1),(-3,-1,1)]:
            if inT(tuple(int(z[i])-y[p[i]]for i in range(3))):return True
    return False
T=((-4,2,2),(2,-4,2),(4,4,4))
def det(x):
    (a,b,c),(d,e,f),(g,h,i)=x
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)
def coeff(t):
    return [det(T[:i]+(t,)+T[i+1:])/F(det(T))for i in range(3)]
def pair(w,x,y):return sum(i*a*b for i,a,b in zip(w,x,y))
def lookup(R):
    z=axes(R)
    if None in z:return
    w=next(r[:3]for r in R if r[0])
    dz=coeff(z)
    M=max(pair(w,t,t)for t in T)
    A=[isqrt(M//h)for h in w]
    candidates=[[]for _ in T]
    for x in product(*(range(-q,q+1,2)for q in [i-i%2 for i in A])):
        if not inT(x):continue
        for i,b in enumerate(T):
            if all(pair(r,x,x)==pair(r,b,b)for r in R):candidates[i].append(x)
    for U in product(*candidates):
        if not all(pair(r,U[i],U[j])==pair(r,T[i],T[j])for i,j in combinations(range(3),2) for r in R):continue
        assert abs(det(U))==abs(det(T))
        y=tuple(sum(a*b for a,b in zip(dz,x))for x in zip(*U))
        for s in (1,-1):
            diff=sub(y,(3,s,-s))
            if all(u.denominator==1 for u in diff) and inT(tuple(map(int,diff))):return U,s
def data(R,C1=12,C2=12):
    # Terms with fixed k2,k3. If the slope on a is integral, remove full equal lines first.
    w=axes(R)[0]
    shift=int(w)if w is not None and w.denominator==1 else None
    lines=defaultdict(list)
    for j,l in product(range(-C2,C2+1,2),repeat=2):
        if (j-l)%6:continue
        i=(-j-l)%12
        assert inT((i,j,l))
        for t in (0,1):
            q=inc((0,j,l),t);u=3 if t else shift
            if shift is None:
                key=t,j,l
            else:
                h=(i+u)%12
                a=(q[0]-u*u,)+q[1:]
                key=min(h,12-h),cv(a,R)
            lines[key].append((t,i,j,l,u))
    sums=Counter();norms={};tails=[]
    for v in lines.values():
        amount=sum(1-2*y[0]for y in v)
        if amount==0:continue
        t,i,j,l,u=v[0]
        s=u if shift is not None else 0
        first=-C1-s+((i+C1+s)%12)
        e=first
        while e<=C1-s:
            q=inc((e,j,l),t)
            f=cv(q,R);sums[f]+=amount;norms[f]=q
            e+=12
        tails.extend((inc((first-12,j,l),t),inc((e,j,l),t)))
    return {f:(n,norms[f])for f,n in sums.items()if n},tails
def strict(R,z):
    return all((y>=0 if not q[0] else y>0) for q,y in zip(R,z))
def front(R,m):
    a=[]
    for u in m:
        if any(strict(R,sub(u,f))for f in a):continue
        a=[f for f in a if not strict(R,sub(f,u))]
        a.append(u)
    return a
def check(C,N=12,M=12):
    R=C[0]
    tab,tail=data(R,N,M)
    U=front(R,tab)
    if not U:return 1,[]
    def covered(u):
        v=cv(u,R)
        return any(strict(R,sub(v,f))for f in U)
    if not covered((0,24*(M-10),0,0,0,0)):return 2,None
    if not all(covered(q)for q in tail):return 3,None
    if not covered((-9,-1,37,0,0,0)):return 4,None
    return 0,[tab[f] for f in U]
def splits(C,T):
    children={}
    for n,u in T:
        if n<0:continue
        V=C
        for _,x in T:
            V=clip(V,sub(x,u))
            if not alive(V[0]):break
        else:
            for m,v in T:
                if m>=0:continue
                X=clip(V,sub(v,u),True)
                if alive(X[0]):
                    assert X[0]!=C[0]
                    children[X[0]]=X
    return children.values()
def special(R):
    if sorted(R)!=[(0,0,1,0,0,2),(1,3,10,6,6,20)]:return False
    assert axes(R)==[3,1,1]
    # At |x3| = 1 both sides have (3,1)+6P and one further translate.
    # The isometry below exchanges the two further translates.
    def image(x):
        a,b=x
        assert (a-b)%2==0
        return ((a-3*b)//2,(-a-b)//2)
    assert image((1,1))==(-1,-1) and image((1,-1))==(2,0)
    assert image((-1,3))==(-5,-1)
    assert inT((-4,2,2)) and inT((-8,-2,-2))
    counts=[]
    for t in [(3,1,-1),(3,1,1)]:
        counts.append(sum(inT(sub(x,t))for x in product(range(-2,3),range(-1,2),[-3,3])if x[0]**2+3*x[1]**2<=4))
    assert counts==[1,0]
    return True
def initial():
    assert abs(det(T))==144 and all(inT(x)for x in T)
    assert sum(inT(k)for k in product(range(12),repeat=3))==12
    skew=((0,-1,-1,-1),(1,0,1,-1),(1,-1,0,1),(1,1,-1,0))
    for sign in (1,-1):
        member=[tuple(x)+(0,)for x in T]+[(3,-sign,sign,1)]
        for q in member:
            for i,r in enumerate(skew):
                assert sum((a+3*sign*(i==j))*h*v for j,(a,h,v)in enumerate(zip(r,(-sign,-sign,sign,1),q)))%12==0
    for n in (1,2):
        for k in product(range(-1,2),repeat=3):
            if sum(i*i for i in k)==n:assert any(sum(a*b for a,b in zip(k,v))%12 for v in T)
def run(limit=30000):
    seen=set();stats=Counter();gates=Counter();trace={}
    def go(C,level):
        R,A=C
        if not alive(R) or R in seen:return
        node=trace[R]={}
        seen.add(R);stats['nodes']+=1
        if len(seen)>limit:raise RuntimeError("limit")
        if len(seen)%2000==0:print(len(seen),stats,flush=True)
        K=cloud(R)
        if K is not None:
            stats['convex']+=1
            node.update(verdict='convex',choices=K)
            for I in K:go((tuple(R[i]for i in I),tuple(A[i]for i in I)),level+1)
            return
        if align(R):
            stats['map']+=1;node.update(verdict='permutation',z=list(map(int,axes(R))));return
        for N,M in [(12,12),(18,18)]:
            fail,T=check(C,N,M)
            if not fail:break
        if fail:
            r=lookup(R)
            if r:
                stats['uniform']+=1
                node.update(verdict='K-map',images=r)
                return
            if special(R):
                stats['last']+=1;node.update(verdict='last');return
            raise AssertionError((fail,R))
        stats['ok'+str(N)]+=1
        reach=min(max(F(dot(u,r)+9*r[0]+r[1]+r[2],r[2])for r in R)for _,u in T)
        gates[reach]+=1
        assert reach<38
        children=splits(C,T)
        if not children:stats['empty']+=1
        node.update(verdict='cut',size=N,leading=T,children=sorted(x[0]for x in children))
        for X in children:go(X,level+1)
    C=root();print('root',len(C[0]),flush=True)
    go(C,0);print('final',stats,flush=True)
    assert stats==dict(nodes=2825,ok12=2094,empty=977,convex=362,ok18=227,map=105,uniform=36,last=1)
    assert max(gates)==F(531,14)
    print('largest cutoff',max(gates))
    return dict(stats=stats,max_cutoff=str(max(gates)),tree=[[R,trace[R]]for R in sorted(trace)])
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    initial()
    out=run()
    buf=(json.dumps(out,separators=(',',':'),sort_keys=True)+'\n').encode()
    path=P/'CONE.json'
    if '--write'in sys.argv and not path.exists():path.write_bytes(buf)
    else:assert path.read_bytes()==buf
    from hashlib import sha256
    print('VERIFIED',sha256(buf).hexdigest())
