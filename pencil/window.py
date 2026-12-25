"""Ordinary inverse on the 105 pencil. All intervals closed. Standard library."""
from pathlib import Path
from itertools import product,permutations
from fractions import Fraction as F
from collections import Counter
from math import gcd,isqrt,prod
import gzip,hashlib,json,sys
P=Path(__file__).resolve().parent
def adj(M,i,j):
    R=[row[:i]+row[i+1:]for r,row in enumerate(M)if r!=j]
    return (-1)**(i+j)*det(R)
def det(M):
    return 1 if not M else sum(x*adj(M,j,0)for j,x in enumerate(M[0]))
def pair(M,x,y):return sum(sum(a*b for a,b in zip(r,y))*u for r,u in zip(M,x))
def enum(M,B):
    L=[[F(x)for x in row]for row in M]
    D=[]
    for i in range(len(M)):
        h=L[i][i]
        assert h>0
        D.append(h)
        for j in range(i+1,len(M)):
            for k in range(i+1,len(M)):L[j][k]-=L[j][i]*L[i][k]/h
        for j in range(i+1,len(M)):L[i][j]/=h
    assert prod(D)==det(M)
    x=[0]*len(M);out=[]
    def go(i,s):
        if i<0:
            v=tuple(x)
            if any(x):
                n=pair(M,v,v);assert n==s
                out.append((n,v))
            return
        h=sum((x[j]*L[i][j] for j in range(i+1,len(M))),F(0))
        d=h.denominator;p=h.numerator
        r=isqrt(int((B-s)/D[i]*d*d))
        for a in range(-((r+p)//d),(r-p)//d+1):
            x[i]=a
            go(i-1,s+D[i]*(a+h)**2)
    go(len(M)-1,0)
    return sorted(out)
A=[[8,2,1,-3],[2,12,5,-1],[1,5,16,3],[-3,-1,3,22]]
X=[[0,2,1,1],[2,4,1,-1],[1,1,0,3],[1,-1,3,6]]
R=[[0,2,0,-2],[-1,-1,1,-2],[1,-1,-1,0],[-1,1,-1,0]]
U=[[0,1,1,0],[-1,0,0,1],[0,0,0,-1],[0,0,1,0]]
V=[[-5,2,0,4],[-5,3,10,0],[-1,0,-3,2],[-4,1,-5,5]]
E=[[int(i==j)for j in range(4)]for i in range(4)]
def T(M):return list(map(list,zip(*M)))
def mul(a,b):return [[sum(x*y for x,y in zip(u,v))for v in T(b)]for u in a]
def pull(a,b):return mul(T(b),mul(a,b))
def divide(M,n):
    assert all(x%n==0 for r in M for x in r)
    return [[x//n for x in r]for r in M]
def combine(p,G):return [[p[0]*x+p[1]*y for x,y in zip(u,v)]for u,v in zip(*G)]
def initials():
    assert abs(det(R))==16
    co=[[adj(R,i,j)for j in range(4)]for i in range(4)]
    for t,h,k in [(U,(3,-5),(1,-3)),(V,(223,-585),(85,-223))]:
        assert abs(det(t))==1 and mul(t,t)==[[-x for x in r]for r in E]
        assert abs(det(divide(mul(co,mul(t,R)),det(R))))==1
        assert pull(A,t)==divide(combine(h,(A,X)),2)
        assert pull(X,t)==divide(combine(k,(A,X)),2)
    H=[[3,1],[-5,-3]];K=[[223,85],[-585,-223]]
    for Rf,r in [(H,-1),(mul(mul(H,K),H),7)]:
        assert det(Rf)<0
        assert r*(Rf[0][0]+r*Rf[0][1])==Rf[1][0]+r*Rf[1][1]
    assert all(det(combine((1,t),(A,X)))==64*(20+5*t-t*t)**2 for t in range(5))
    M=tuple(divide(combine((1,t),(A,X)),4)for t in [-1,7])
    N=tuple(divide(pull(a,R),4)for a in M)
    for P0 in M+N:
        assert all(det([z[:i]for z in P0[:i]])>0 and P0[i-1][i-1]%2==0 for i in range(1,5))
    return M,N
def dot(p,f):return p[0]*f[0]+p[1]*f[1]
def plus(f,g):return f[0]+g[0],f[1]+g[1]
def sub(f,g):return f[0]-g[0],f[1]-g[1]
def times(k,f):return k*f[0],k*f[1]
def lower(R,f):return min(dot(p,f)for p in R)
def clip(R,f):
    if not R:return ()
    a,b=[dot(p,f)for p in R]
    if min(a,b)>=0:return R
    if max(a,b)<0:return ()
    p,q=R
    if a<0:p,q,a,b=q,p,b,a
    z=sub(times(a,q),times(b,p))
    return p,times_one(z)
def times_one(z):
    h=gcd(*z);assert h
    return z[0]//h,z[1]//h
def scalarized(p,H):
    return tuple(tuple(v)for v in combine(p,H))
def B(f):return (f,f)
def add_row(M,diag,inner):
    assert len(inner)==len(M)
    return [v+[x]for v,x in zip(M,inner)]+[list(inner)+[diag]]
def dim(H):return len(H[0])
def diagonal(H,i):return tuple(M[i][i]for M in H)
def norms(H,x):return tuple(pair(M,x,x) for M in H)
def iso(M,N):
    # ordered row map from N to M, simultaneous for both generators
    if det(M[0])!=det(N[0]) or det(M[1])!=det(N[1]):return
    caps=[diagonal(N,i)for i in range(4)]
    H=combine((1,1),M); pool=[[] for _ in range(4)]
    for n,t in enum(H,max(map(sum,caps))):
        f=norms(M,t)
        for i in range(4):
            if caps[i]==f:pool[i].append(t)
    u=[]
    def go(i):
        if i==4:
            if abs(det(u))==1:return u.copy()
            return
        for t in pool[i]:
            if all(pair(m,t,x)==g[i][j] for m,g in zip(M,N) for j,x in enumerate(u)):
                u.append(t)
                z=go(i+1)
                if z:return z
                u.pop()
    return go(0)
def canonical(H):
    return tuple(tuple(tuple(x)for x in y)for y in H)
def vec(H,R,h):
    U=set()
    if dim(H):
        for p in R:
            M=combine(p,H)
            a=h*sum(p)
            for t,v in enum(M,a):
                if v>(0,)*len(v):U.add(v)
    return U
def cost(H,X):return Counter(norms(H,x)for x in X)
class Solver:
    def __init__(self,M,N,H):
        self.M,self.N=M,N
        self.cap=H
        self.stats=Counter()
        self.seen=set();self.open=[];self.points=set()
        self.placements=[]
        self.template=cost(M,vec(M,[(1,0),(0,1)],H))
        print('native through',H,'profiles',len(self.template),'pairs',sum(self.template.values()),flush=True)
    def cut(self,R,f):
        assert f!=(0,0)
        q=clip(clip(R,f),times(-1,f))
        if q:
            assert q[0]==q[1];self.points.add(q[0])
    def need(self,R,f):
        for g in self.template:
            if g!=f:self.cut(R,sub(g,f))
    def force(self,R,H):
        # Entire model through every touched profile. A test may use a subset of the rival.
        k=dim(H)
        for d in (1,2,3):
            need=Counter()
            for x in product(range(-d,d+1),repeat=k):
                if x<=(0,)*k:continue
                z=norms(H,x)
                if lower(R,sub(B(self.cap),z))>=0:need[z]+=1
            D=need-self.template
            if D:
                self.need(R,min(D,key=lambda f:(sum(f),f)));return True
            if k<4:break
        return False
    def go(self,R,H):
        if not R:return
        if R[0]==R[1]:self.points.add(R[0]);return
        k=dim(H)
        key=tuple(sorted(R)),canonical(H)
        if key in self.seen:return
        self.seen.add(key);self.stats['states'+str(k)]+=1
        if len(self.seen)>100000:raise RuntimeError('node budget')
        if k==4:
            for j,M in enumerate([self.M,self.N]):
                T0=iso(M,H)
                if T0:
                    self.stats['map']+=1
                    self.placements.append([R,H,j,T0])
                    return
        if k>=2 and self.force(R,H):self.stats['forced']+=1;return
        if k==4:raise RuntimeError(('unresolved',R,H))
        D=cost(H,vec(H,R,self.cap))
        # Only formal profiles occurring at <= cap throughout R may force a need here.
        for f in sorted(D-self.template):
            if lower(R,sub(B(self.cap),f))>=0:
                self.need(R,f);self.stats['oversupply']+=1;return
        pos=self.template-D
        rest=sorted(f for f in pos if lower(R,sub(f,B(self.cap)))<=0)
        low=[t for t in rest if not any(t!=g and lower(R,sub(t,g))>=0 for g in rest)]
        # Instead of accepting an unpaired negative below a chosen minimum, demand
        # that it either collides or stays at/above the pair bound.
        for f in sorted(D-self.template):self.need(R,f)
        last=diagonal(H,-1)if k else (0,0)
        if not low:raise RuntimeError('no residual')
        for t in low:
            V=clip(R,sub(t,last))
            for a in low:
                V=clip(V,sub(a,t))
                if not V:break
            if not V:continue
            depth=plus(t,times(2,last))
            assert lower(V,sub(B(self.cap),depth))>0,(R,V,H,t)
            for f in sorted(D-self.template):V=clip(V,sub(f,B(self.cap)))
            if V:self.assign(V,H,t,rest,[],False)
    def assign(self,R,H,t,L,row,flag):
        if R[0]==R[1]:self.points.add(R[0]);return
        i=len(row);k=dim(H)
        if i==k:
            G=tuple(add_row(m,t[u],[v[u]for v in row])for u,m in enumerate(H))
            for x in product((-1,0,1),repeat=k):
                R=clip(R,sub(norms(G,x+(1,)),t))
                if not R:return
            self.go(R,G);return
        m=plus(t,diagonal(H,i))
        for f in L:
            z=sub(m,f)
            if any(v%2 for v in z):
                # Data are measured by G[x]; every formal native pair is even.
                raise RuntimeError('unexpected odd form')
            h=tuple(v//2 for v in z)
            S=clip(clip(R,z),sub(f,t))
            if not S:continue
            g=plus(m,z)
            if g not in L:
                for a in L:self.cut(S,sub(g,a))
                continue
            for sign in [1,-1]:
                if sign<0 and (not flag or z==(0,0)):continue
                self.assign(S,H,t,L,row+[times(sign,h)],flag or z!=(0,0))
def all_isometry_events(M,N):
    # Enumerate the images of each second-member basis row at either endpoint.
    # Matching a basis norm somewhere forces the corresponding weak inequality at at least one endpoint.
    V=[];events={}
    for i in range(4):
        V.append(sorted(set(x for q,g in enumerate(M)for n,x in enum(g,N[q][i][i]))))
    u=[]
    def go(i,R):
        if i==4:
            if abs(det(u))==1:
                assert R[0]==R[1];events[R[0]]=u.copy()
            return
        for x in V[i]:
            if not i and x<(0,)*4:continue
            L=R
            for j,y in enumerate(u+[x]):
                d=tuple(pair(m,x,y)-n[i][j]for m,n in zip(M,N))
                L=clip(clip(L,d),times(-1,d))
                if not L:break
            if L:
                u.append(x)
                go(i+1,L)
                u.pop()
    go(0,((1,0),(0,1)))
    return events
def scalar(M,N,w,cap):
    P0,P1=combine(w,M),combine(w,N)
    stats=Counter();maps=[];anchors=set()
    H=cap*sum(w)
    assert det(P0)==det(P1)>0
    P=[{},{}]
    for i,Ai in enumerate([P0,P1]):
        for n,x in enum(Ai,H):
            P[i].setdefault(n,[]).append(x)
    supply=Counter({z:len(x)//2 for z,x in P[0].items()})
    assert supply==Counter({z:len(x)//2 for z,x in P[1].items()})
    def fit(G,T0):
        cur=[]
        def join(i):
            if i==4:
                if abs(det(cur))==1:return cur.copy()
                return
            for x in P[T0][G[i][i]]:
                if i==0 and x<(0,)*4:continue
                if all(pair((P0,P1)[T0],x,y)==G[i][j] for j,y in enumerate(cur)):
                    cur.append(x);r=join(i+1)
                    if r:return r
                    cur.pop()
        return join(0)
    def grow(G):
        k=len(G);stats['k'+str(k)]+=1
        if k==4:
            if det(G)!=det(P0):return
            for t in range(2):
                u=fit(G,t)
                if u:
                    maps.append((t,G,u));anchors.add(t)
                    break
            else:
                c=Counter(n for n,x in enum(G,H)if x>(0,)*4)
                gap=next((n for n in sorted(set(c)|set(supply))if c[n]!=supply[n]),None)
                if gap is None:raise AssertionError(('scalar remainder',w,G))
                stats['reject']+=1
            return
        used=Counter(n for n,x in enum(G,H)if x>(0,)*k) if k else Counter()
        if used-supply:return
        L=sorted(supply-used)
        assert L
        t=L[0]
        if k:
            if t<G[-1][-1]:return
            assert t+2*G[-1][-1]<=H,(w,t,G,H)
        options=[]
        for i in range(k):
            mid=t+G[i][i]
            options.append([(mid-y)//2 for y in L if y<=mid and 2*mid-y in L and (mid-y)%2==0])
        for opts in product(*options):
            for f in product(*[(1,-1) if x else (1,)for x in opts]):
                h=[x*y for x,y in zip(opts,f)]
                if next((x for x in h if x),0)<0:continue
                m=add_row(G,t,h)
                if det(m)>0:grow(m)
    grow([])
    assert anchors and (1 in anchors)==(not bool(fit(P0,1)))
    return [w,stats,maps]
def main():
    if not __debug__:raise SystemExit('enable assertions')
    M,N=initials()
    inst=Solver(M,N,28)
    inst.go(((1,0),(0,1)),([],[]))
    print('states',inst.stats,len(inst.points),len(inst.placements),flush=True)
    events=all_isometry_events(M,N)
    print('mergers',sorted(events),flush=True)
    assert {F(7*b-a,a+b)for a,b in events}=={-1,1,3,5,7}
    pts=sorted(inst.points|set(events))
    S=[scalar(M,N,w,28)for w in pts]
    print('reconstructed',len(S),'maps',sum(len(x[2])for x in S),flush=True)
    data=dict(M=M,N=N,generic=inst.stats,needed=sorted(inst.points),isometries=sorted(events.items()),symbolic=inst.placements,scalar=S)
    b=(json.dumps(data,sort_keys=True,separators=(',',':'))+'\n').encode()
    p=P/'FULL.json'
    if '--write'in sys.argv and not p.is_file():p.write_bytes(b)
    else:assert b==p.read_bytes()
    print('PASS',len(b),hashlib.sha256(b).hexdigest())
if __name__=='__main__':main()
