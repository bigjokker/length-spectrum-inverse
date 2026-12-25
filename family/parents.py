"""The six native third parents of the three ordinary triples."""
from pathlib import Path
from itertools import product,permutations
from fractions import Fraction as F
from collections import Counter
from math import gcd,isqrt,prod
import gzip,hashlib,json,sys
P=Path(__file__).resolve().parent
S=((0,-1,-1,-1),(1,0,1,-1),(1,-1,0,1),(1,1,-1,0))
def printed(w,s):
    B=[[v+3*s*(i==j) for j,v in enumerate(row)]for i,row in enumerate(S)]
    return [[sum(a*b*d for a,b,d in zip(x,y,w))for y in B]for x in B]
def adj(M,i,j):
    R=[row[:i]+row[i+1:]for r,row in enumerate(M)if r!=j]
    return (-1)**(i+j)*det(R)
def det(M):
    return 1 if not M else sum(x*adj(M,j,0)for j,x in enumerate(M[0]))
def pair(M,x,y):return sum(sum(a*b for a,b in zip(r,y))*u for r,u in zip(M,x))
def enum(M,B):
    L=[[F(x)for x in row]for row in M]
    D=[]
    for i in range(4):
        h=L[i][i]
        assert h>0
        D.append(h)
        for j in range(i+1,4):
            for k in range(i+1,4):L[j][k]-=L[j][i]*L[i][k]/h
        for j in range(i+1,4):L[i][j]/=h
    assert prod(D)==det(M)
    x=[0]*4;out=[]
    def go(i,s):
        if i<0:
            v=tuple(x)
            if any(x):
                n=pair(M,v,v);assert n==s
                out.append((n,v))
            return
        h=sum((x[j]*L[i][j] for j in range(i+1,4)),F(0))
        d=h.denominator;p=h.numerator
        r=isqrt(int((B-s)/D[i]*d*d))
        for a in range(-((r+p)//d),(r-p)//d+1):
            x[i]=a
            go(i-1,s+D[i]*(a+h)**2)
    go(3,0)
    return sorted(out)
def iso(M,G):
    u=[]
    H=enum(M,max(G[j][j]for j in range(4)))
    def go(i):
        if i==4:
            assert abs(det(u))==1
            return tuple(u)
        for n,x in H:
            if n==G[i][i]and all(pair(M,x,y)==G[i][j]for j,y in enumerate(u)):
                u.append(x)
                if z:=go(i+1):return z
                u.pop()
    return go(0)
def compare(M,G,B):
    a,b=(Counter(n for n,x in enum(R,B))for R in (M,G))
    for i in sorted(a.keys()|b.keys()):
        if a[i]!=b[i]:return i,a[i],b[i]
FAMILIES=[
 ((1,10,46,115),(2,5,23,230)),
 ((1,22,34,187),(2,11,17,374)),
 ((1,28,52,91),(4,7,13,364))]
def simplify(G):
    h=gcd(*(x for row in G for x in row))
    return h,[[x//h for x in r]for r in G]
def signatures(G,N):
    # Each proper binary functional on the integral coefficients gives an index-two sublattice.
    V=[(t//2,x)for t,x in enum(G,2*N)]
    assert all(t==pair(G,x,x)//2 and not pair(G,x,x)%2 for t,x in V)
    out={}
    for f in product((0,1),repeat=4):
        if any(f):
            ctr=Counter(t for t,x in V if sum(u*v for u,v in zip(f,x))%2==0)
            out[f]=[ctr[n] for n in range(1,N+1)]
    return out
def sublattice(M,f):
    i=f.index(1)
    X=[]
    for j in range(4):
        r=[int(k==j)for k in range(4)]
        r[i]=2 if j==i else -f[j]
        X.append(r)
    assert abs(det(X))==2
    assert all(sum(v*h for v,h in zip(row,f))%2==0 for row in X)
    return X,[[pair(M,x,y)for y in X]for x in X]
def aut(G):
    # Complete automorphisms in the given basis.
    v=[];out=[]
    D=[G[i][i]for i in range(4)]
    pool=enum(G,max(D));order=sorted(range(4),key=lambda i:len([1 for t,x in pool if t==D[i]]))
    def search(i):
        if i==4:
            Y=[v[order.index(k)] for k in range(4)]
            assert abs(det(Y))==1
            out.append(Y)
            return
        j=order[i]
        for n,x in pool:
            if n==D[j] and all(pair(G,x,y)==G[j][order[k]] for k,y in enumerate(v)):
                v.append(x);search(i+1);v.pop()
    search(0)
    return out
def main():
    assert __debug__
    E=[[int(i==j)for i in range(4)] for j in range(4)]
    J=[[1]*4 for it in range(4)]
    X=[[2*int(i==j)-1 for i in range(4)]for j in range(4)]
    basis=[[3*u+v for u,v in zip(e,r)]for e,r in zip(E,S)]
    opp=[[-3*u+v for u,v in zip(e,r)]for e,r in zip(E,S)]
    def tr(a):return list(map(list,zip(*a)))
    def mat(a,b):return [[sum(h*t for h,t in zip(r,l)) for l in tr(b)]for r in a]
    assert mat(opp,tr(basis))==[[6*(u-e) for u,e in zip(x,y)]for x,y in zip(S,E)]
    assert mat(X,X)==[[4*t for t in r]for r in E]
    # In C-coordinates the signed shift y+(1,1,1,1)/2 maps through X/2.
    # Check its membership in the two exclusive classes modulo D4.
    for y in product(range(4),repeat=4):
        t=mat([[2*h+1 for h in y]],X)[0]
        assert all(u%2==0 for u in t)
        pair=[u//2 for u in t] # twice the C-coordinates
        even=sum(y)%2==0
        diff=[a+int(even)for a in pair]
        assert all(a%2==0 for a in diff) and sum(diff)%4==2*int(not even)
    arr=mat(X,basis)
    assert all(u%4==0 for r in arr for u in r)
    Y=[[u//4 for u in r]for r in arr] # P basis in the ambient rows, divided by 2
    assert abs(det(Y))==9
    out=[]
    for w,v in FAMILIES:
        for r in (w,v):
            C=printed(r,1)
            G=[[sum(i*j*k for i,j,k in zip(x,y,r))for y in Y]for x in Y]
            h,A=simplify(G)
            assert det(A)*(4*h)**4==det(C)
            group=aut(A)
            assert h==3 and len(group)==2 and any(x[i]%2 for i,x in enumerate(A))
            assert enum(A,max(A[i][i]for i in range(4)))[0][0]==(3,6,3,6,3,8)[len(out)]
            print(r,'scale',4*h,'det',det(A),'odd',any(x[i]%2 for i,x in enumerate(A)),'aut',len(group),'min',enum(A,max(A[i][i]for i in range(4)))[0][0])
            assert all(det(t['G'])!=det(A) or not iso(t['G'],A) for t in out)
            out.append(dict(w=r,content=4*h,G=A,det=det(A),aut=group))
    obj=dict(ambient_basis_half=Y,a=[1]*4,b=[1]*4,sign='F-C',parents=out)
    buf=(json.dumps(obj,indent=1,sort_keys=True)+'\n').encode()
    p=P/'PARENTS.json'
    if not p.is_file()and '--write'in sys.argv:p.write_bytes(buf)
    else:assert p.read_bytes()==buf
    print('PASS',hashlib.sha256(buf).hexdigest())
if __name__=='__main__':main()
