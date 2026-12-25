"""Binary shifts in four exact geometric problems. Units for X,Y are 24*a*x and 24*b*y."""
import sys,json,time
from pathlib import Path
from itertools import product,permutations,combinations
from fractions import Fraction as F
from collections import defaultdict,Counter
from math import gcd
P=Path(__file__).resolve().parent
def dot(f,v):return f[0]*v[0]+f[1]*v[1]+f[2]*v[2]
def add(x,y):return (x[0]+y[0],x[1]+y[1],x[2]+y[2])
def sub(x,y):return (x[0]-y[0],x[1]-y[1],x[2]-y[2])
def mul(x,m):return (x[0]*m,x[1]*m,x[2]*m)
def norm(x):
    h=gcd(*x)
    return (x[0]//h,x[1]//h,x[2]//h)
def turn(x,y,z):
    a,b,c=x;u,v,w=y;l,m,n=z
    return a*(v*n-m*w)-b*(u*n-l*w)+c*(u*m-l*v)
def hull(R):
    if len(R)<=2:return tuple(sorted(R))
    L=sorted(set(R),key=lambda u:(F(u[1],u[0]),F(u[2],u[0])))
    if len(L)<3:return tuple(sorted(L))
    def side(L):
        a=[]
        for q in L:
            while len(a)>=2 and turn(a[-2],a[-1],q)<=0:a.pop()
            a.append(q)
        return a[:-1]
    return tuple(sorted(side(L)+side(L[::-1])))
def clip(R,f,eq=False):
    if not R:return ()
    ar=[dot(f,r) for r in R]
    if max(ar)<0 or eq and min(ar)>0:return ()
    if min(ar)>=0 and (not eq or max(ar)==0):return R
    z=set(r for r,v in zip(R,ar)if not v or (v>0 and not eq))
    for u,x in zip(R,ar):
        if x<=0:continue
        for v,y in zip(R,ar):
            if y<0:z.add(norm(sub(mul(v,x),mul(u,y))))
    return hull(z)
def cone(R,*edges):
    for f in edges:
        R=clip(R,f)
        if not R:break
    return R
def at(R,f):return tuple(dot(f,r)for r in R)
def le(R,x,y):return all(dot(x,r)<=dot(y,r)for r in R)
def pos(R,f):return all(dot(f,r)>0 for r in R)
def some(R,x,y):return any(dot(x,r)<=dot(y,r)for r in R)
zero=(0,0,0);g=(0,0,1);a=(1,0,0);b=(0,1,0)
B36=(0,36,0);B72=(0,72,0);B108=(0,108,0)
F72=(72,72,0)
# generator (offset, total minimum, X,Y)
def total(z):
    O,t,X,Y=z
    return sub(t,O)
def fixed(R,z):
    O,t,X,Y=z
    uu=at(R,X);vv=at(R,Y)
    x=F(uu[0],24*R[0][0]);y=F(vv[0],24*R[0][1])
    if all(u==24*x*r[0] and v==24*y*r[1]for u,v,r in zip(uu,vv,R)):return O,x,y
def real(R,allz):
    # Cauchy and a supporting-plane test for X^2/a + Y^2/b - 576(t-offset)
    for z in allz:
        O,t,X,Y=z;h=total(z)
        data=[]
        for r in R:
            u,v,_=r
            i=dot(X,r);j=dot(Y,r);k=576*dot(h,r)
            data.append((u,v,i,j,k,i*i*v+j*j*u-k*u*v))
        if max(t[-1]for t in data)<0:return False
        if all(t[-1]>0 for t in data):
            for u,v,i,j,_,_ in data+[tuple(map(sum,zip(*data)))]:
                if all((2*i*ii*u-i*i*uu)*v*v+(2*j*jj*v-j*j*vv)*u*u>kk*u*u*v*v for uu,vv,ii,jj,kk,_ in data):return False
    return True
def splitD(R,allz):
    for z in allz:
        O,t,X,Y=z;h=total(z)
        U={r:dot(X,r)**2*r[1]+dot(Y,r)**2*r[0]-576*dot(h,r)*r[0]*r[1]for r in R}
        if max(U.values())>0:continue
        good=defaultdict(list)
        for r,d in U.items():
            if d==0:good[F(dot(X,r),r[0]),F(dot(Y,r),r[1])].append(r)
        if not any(len(x)==len(R)for x in good.values()):return list(map(tuple,good.values()))
def model(R,offsets,tag):
    out=[]
    controls={'dual':[(4,2)],'top':[(3,1),(1,3)]}
    S=controls.get(tag,[(3,1),(1,3),(4,2)])
    for (x,y),o in zip(S,offsets):
        for i,j in product(range(-66,67,6),range(-24,25,6)):
            if (i-j)%12:continue
            f=add(o,((i+x)**2,(j+y)**2,0))
            if some(R,f,TOP):out.append(f)
    return out
def coupled(R,V):
    # Three reduced centres, independent coordinate signs; signed sum in 6P.
    X=[v[2]for v in V];Y=[v[3]for v in V]
    def feasible(R,axis,forms):
        i,j,k=forms
        out=set()
        for f in [add(add(i,mul(j,s)),mul(k,t))for s,t in product((-1,1),repeat=2)]:
            lo=min(dot(f,r)//(144*r[axis]) for r in R)
            hi=max(dot(f,r)//(144*r[axis]) for r in R)
            for h in range(lo,hi+1):
                C=clip(R,sub(f,mul((a,b)[axis],144*h)),True)
                if C:out.add((C,h%2))
        return out
    results=set()
    for Q,i in feasible(R,0,X):
        for H,j in feasible(Q,1,Y):
            if i==j:
                if H==R:return [R]
                results.add(H)
    return sorted(results)
def candidates(R,offset,t,assigned,L):
    # h,j are two distinct compulsory term slots following t.
    # X,Y solved from projected sum and absolute difference.
    H=add(t,(36,36,0));top=add(offset,B108)
    for h in L:
        C=cone(R,sub(h,t),sub(H,h),sub(add(offset,B72),h))
        if not C:continue
        for j in L:
            D=cone(C,sub(j,h),sub(top,j),sub(H,j))
            if not D:continue
            big=sub(mul(H,2),add(h,j));sm=sub(j,h)
            for X,Y in [(big,sm),(sm,big)]:
                E=cone(D,sub((144,0,0),X),sub((0,144,0),Y))
                if E:
                    z=offset,t,X,Y
                    if real(E,(z,)+assigned):
                        for subcone in (coupled(E,assigned+(z,)) if len(assigned)==2 else [E]):yield subcone,z
def samples(z):
    O,t,X,Y=z
    # common denominator four for all increments
    for i,j in product(range(-66,67,6),range(-24,25,6)):
        if (i-j)%12:continue
        yield add(mul(add(t,(i*i,j*j,0)),4),add(mul(X,i//3),mul(Y,j//3)))
def gather(R,assigned,L):
    data={}
    for f in L:
        if not some(R,f,TOP):continue
        e=mul(f,4);k=at(R,e)
        if k not in data:data[k]=[0,e]
        data[k][0]+=1
    cap=mul(TOP,4)
    for z in assigned:
        for e in samples(z):
            if some(R,e,cap):
                k=at(R,e)
                if k not in data:data[k]=[0,e]
                data[k][0]-=1
    A=[];B=[]
    for amt,e in data.values():
        if amt>0:
            assert all(t%4==0 for t in e)
            A.append(tuple(x//4 for x in e))
        elif amt<0:B.append(e)
    return A,B
def branch(R,terms):
    out=[]
    for t in terms:
        C=R
        for v in terms:
            C=clip(C,sub(v,t))
            if not C:break
        if C:out.append((C,t))
    return out
def scan(name,lim=1200000):
    global TOP
    shifts={'dual':(zero,), 'top':(zero,zero),'pos':(zero,zero,g),'neg':(g,g,zero)}[name]
    rot=g if g in shifts else zero
    TOP=add(B108,rot)
    C=hull(set((1,y,u*y)for y in [1,14] for u in [0,108*int(g in shifts)]))
    L=sorted(model(C,shifts,name))
    stats=Counter();period=time.perf_counter()
    print(name,C,len(L),flush=True)
    seen=set();out=[]
    def visit(R,todo,assigned):
        if not R:return
        key=R,todo,tuple(sorted(tuple(at(R,q)for q in z)for z in assigned))
        if key in seen:return
        seen.add(key)
        n=len(assigned)
        stats['visit'+str(n)]+=1
        if len(seen)%10000==0:print(len(seen),stats,len(out),round(time.perf_counter()-period,2),flush=True)
        if len(seen)>lim:raise RuntimeError('node cap')
        if not real(R,assigned):stats['impossible']+=1;return
        children=splitD(R,assigned)
        if children is not None:
            stats['contact']+=1
            for q in children:visit(q,todo,assigned)
            return
        A,B=gather(R,assigned,L)
        # Remove any deficit that might precede the next unknown minimum by splitting.
        cap=mul(TOP,4) if not todo else mul(add(B36,min(todo)),4)
        opts=[]
        for v in B:
            if some(R,v,cap) and (not le(R,cap,v) or le(R,v,cap)):
                opts.append((max(at(R,sub(v,cap))),v))
        if opts:
            v=min(opts)[1]
            inside=clip(R,sub(cap,v))
            if not le(R,v,cap):visit(clip(R,sub(v,cap)),todo,assigned)
            for u in A:
                subspace=clip(inside,sub(v,mul(u,4)),True)
                if subspace:
                    assert subspace!=R
                    visit(subspace,todo,assigned)
            stats['deficit']+=1
            return
        if not todo:
            if A:
                cand=min(A,key=lambda u:max(at(R,sub(u,TOP))))
                if not le(R,TOP,cand) or le(R,cand,TOP):
                    cap=mul(TOP,4)
                    if not le(R,cand,TOP):visit(clip(R,sub(cand,TOP)),todo,assigned)
                    for v in B:
                        subspace=clip(clip(R,sub(TOP,cand)),sub(v,mul(cand,4)),True)
                        if subspace:
                            assert subspace!=R
                            visit(subspace,todo,assigned)
                    stats['mismatch']+=1;return
            stats['done']+=1
            F0=[fixed(R,z)for z in assigned]
            assert all(F0)
            for z,(_,x,y) in zip(assigned,F0):
                for r in R:
                    assert dot(total(z),r)==x*x*r[0]+y*y*r[1]
                    assert 0<=x<=6 and 0<=y<=6 and x*r[0]+y*r[1]<=3*(r[0]+r[1])
            out.append((R,assigned,F0,A,B))
            return
        # A negative term tangent to cap may interfere with a new minimum only when that minimum equals cap.
        for v in B:
            if some(R,v,cap):
                Q=clip(R,sub(cap,v),True)
                assert Q!=R
                visit(Q,todo,assigned)
        for R0,m in branch(R,A):
            R1=clip(R0,sub(add(B36,min(todo)),m))
            if not R1:continue
            for o in sorted(set(todo)):
                R2=cone(R1,sub(m,o),sub(add(o,B36),m))
                if not R2:continue
                rest=list(todo);rest.remove(o)
                for D,z in candidates(R2,o,m,assigned,L):
                    visit(D,tuple(rest),assigned+(z,))
    visit(C,shifts,())
    print('finished',name,stats,len(out),sum(not all(x[2])for x in out),time.perf_counter()-period,flush=True)
    return dict(tag=name,stats=stats,rows=out)
if __name__=='__main__':
    assert __debug__
    assert sys.argv[1:] and all(t in ('dual','top','pos','neg') for t in sys.argv[1:])
    for mode in sys.argv[1:]:
        doc=scan(mode)
        assert len(doc['rows'])==dict(dual=9,top=21,pos=1186,neg=1441)[mode]
        assert all(all(t[2])for t in doc['rows'])
        p=P/('CENTRES_'+mode+'.json')
        data=(json.dumps(doc,separators=(',',':'),sort_keys=True,default=str)+'\n').encode()
        if p.is_file():assert p.read_bytes()==data
        else:p.write_bytes(data)
