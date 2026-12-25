"""Direct necessary tests on every index-two placement at the positive controls."""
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
    if not __debug__:raise SystemExit('enable assertions')
    bank=json.loads((P/'POSITIVE.json').read_bytes())['families'];ans=[]
    assert len(bank)==3
    for j,data in enumerate(bank):
        H=data['grams']
        assert len(H)==3
        possible=[signatures(z,180)for z in H]
        table={};graphs=set()
        for e,f in zip(data['maps'][::2],data['maps'][1::2]):
            assert e['w']==f['w'] and e['sign']==1 and f['sign']==-1
            assert e['index']!=f['index']
            graphs.add(tuple(sorted((e['index'],f['index']))))
        assert len(graphs)==2
        for i,k in [(0,1),(1,2),(0,2)]:
            ties=[];sep=0;last=None
            for f,A in possible[i].items():
                for g,B in possible[k].items():
                    if A==B:ties.append([f,g]);continue
                    s=next(t for t,(u,v)in enumerate(zip(A,B),1)if u!=v)
                    if s>sep:sep=s;last=[f,g,A[s-1],B[s-1]]
            assert bool(ties)==((i,k)in graphs)
            table[str((i,k))]=dict(ties=ties,maxgap=sep,last=last,unequal=225-len(ties))
            if ties:
                assert len(ties)==1
                f,g=ties[0]
                X,A=sublattice(H[i],f);Y,B=sublattice(H[k],g)
                U=iso(A,B);assert U
                group=aut(A);assert len(group)==2
                table[str((i,k))]['kernel']=dict(X=X,Y=Y,U=U,aut=group)
                print(data['det'],i,k,len(ties),sep,'Aut',len(group))
            else:print(data['det'],i,k,len(ties),sep,'absent')
        ans.append(table)
    buf=(json.dumps(ans,sort_keys=True,indent=1)+'\n').encode()
    p=P/'PLACEMENTS.json'
    if '--write'in sys.argv and not p.exists():p.write_bytes(buf)
    else:assert p.read_bytes()==buf
    print('PASS',hashlib.sha256(buf).hexdigest())
if __name__=='__main__':main()
