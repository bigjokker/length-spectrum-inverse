"""Six printed parameters. Use a common lattice for every equality. Pure Python."""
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
def stable(G):
    # A non-orthogonality component of certified unsplittable vectors spans the whole space.
    for B in (50,78,105,154,210):
        L=[(n,x)for n,x in enum(G,B) if x>(0,0,0,0)]
        C=[x for n,x in L if not any(t<n and abs(pair(G,x,v))==t for t,v in L)]
        if len(C)<4:continue
        H=[C.pop()];k=0
        while k<len(H):
            for y in C[:]:
                if pair(G,H[k],y):H.append(y);C.remove(y)
            k+=1
        if len(H)>=4:
            from itertools import combinations
            for cols in combinations(H,4):
                if det(list(cols)):return B,H,list(cols)
    raise AssertionError('need a larger connected component')
def symmetry():
    found=[]
    for perm in permutations(range(4)):
        for factor in (-1,1):
            for signs in product([-1,1],repeat=4):
                if all(sum(signs[k]*(S[i][perm[k]]+3*e*(perm[k]==i))*(S[j][k]+3*e*factor*(j==k))for k in range(4))%12==0
                  for i,j in product(range(4),repeat=2)for e in (-1,1)):
                    assert factor==(-1)**sum(a>b for i,a in enumerate(perm) for b in perm[i+1:])
                    found.append((perm,signs,factor))
                    break
            else:continue
            break
    assert len(found)==24
    return found
def actual():
    data={};nums=[];maps=[]
    for j,(w,v) in enumerate(FAMILIES):
        assert all(w[i]*v[-1-i]==w[0]*v[-1]for i in range(4))
        classes=[];joins={}
        for r in w,v:
            indices=[]
            for e in (1,-1):
                h,G=simplify(printed(r,e))
                assert det(G)*h**4==144**2*prod(r)
                assert all(G[i][i]%2==0 for i in range(4))
                choices=[(i,iso(M,G))for i,M in enumerate(classes)]
                a=[z for z in choices if z[1]]
                assert len(a)<=1
                if not a:
                    i=len(classes);classes.append(G)
                    U=[[int(m==n)for m in range(4)]for n in range(4)]
                else:i,U=a[0]
                assert abs(det(list(U)))==1 and all(pair(classes[i],U[t],U[k])==G[t][k]for t,k in product(range(4),repeat=2))
                indices.append(i)
                joins[str(r),e]=dict(w=r,sign=e,content=h,index=i,rows=U)
            assert len(set(indices))==2 and joins[str(r),1]['content']==joins[str(r),-1]['content']
        assert len(classes)==3
        assert all(not iso(M,G) for i,M in enumerate(classes)for G in classes[:i])
        norm=[enum(G,24)[0][0] for G in classes];assert norm==[24]*3
        D=[det(G)for G in classes];assert len(set(D))==1
        nums.append(D[0])
        print(j,w,v,'det',D[0],[(a['content'],a['index'])for a in joins.values()],flush=True)
        indec=[stable(z) for z in classes]
        maps.append(dict(id=j,det=D[0],grams=classes,maps=list(joins.values()),connected=indec))
        for r in w,v:data[r]=(j,classes)
    assert len(set(nums))==3
    return data,maps
def bind(tag,bank):
    rows=[]
    path=P/'wide'/(tag+'_open.tsv.gz')
    for line in gzip.decompress(path.read_bytes()).splitlines():
        row=list(map(int,line.split()));assert len(row)==14
        w=tuple(row[:4]);e=iter(row[4:]);G=[[0]*4 for _ in range(4)]
        for i in range(4):
            for j in range(i+1):
                x=next(e);assert x%2==0;G[i][j]=G[j][i]=x//2
        A=printed(w,1);B=printed(w,-1)
        assert det(A)==det(B)==det(G) and all(det([r[:i]for r in G[:i]])>0 for i in range(1,5))
        assert not iso(A,G) and not iso(B,G)
        if w in bank:
            k,C=bank[w];h,U=simplify(G)
            assert h==simplify(A)[0]
            y=[(j,T)for j,H in enumerate(C)if (T:=iso(H,U))]
            assert len(y)==1
            result=dict(group=k,index=y[0][0],change=y[0][1])
        else:
            assert w in [(7,19,41,229),(1,3,45,63)]
            gap=compare(A,G,2080)
            assert gap==((2080,2,4)if w[0]==7 else (784,14,12))
            result=dict(gap=gap)
        rows.append(dict(w=w,G=G,**result))
    return rows
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    bank,maps=actual()
    tags=['cc'+str(i)for i in range(1,8)]
    extras={h:bind(h,bank)for h in tags}
    assert [len(extras[k])for k in tags]==[5,0,2,0,0,6,0]
    assert sum('gap'in q for x in extras.values()for q in x)==8
    obj=dict(families=maps,permutations=symmetry(),extra=extras)
    buf=(json.dumps(obj,sort_keys=True,indent=1)+'\n').encode()
    p=P/'POSITIVE.json'
    if '--write'in sys.argv and not p.is_file():p.write_bytes(buf)
    else:assert p.read_bytes()==buf
    print('Printed joins, nine connected witnesses, every orientation and every leaf verified',hashlib.sha256(buf).hexdigest())
