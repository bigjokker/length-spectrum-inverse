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
def marks(M,N=500):
    V=enum(M,N)
    profiles=[{} for _ in range(16)]
    for n,v in V:
        bit=sum((x%2)<<i for i,x in enumerate(v))
        t=sum(((x//2)%2)<<i for i,x in enumerate(v))
        profiles[bit].setdefault(n,[]).append(t)
    candidates=[];errors=[];results=[]
    for a,b in product(range(1,16),repeat=2):
        if (a&b).bit_count()%2:continue
        for n,row in sorted(profiles[a].items()):
            signed=sum((-1)**(y&b).bit_count()for y in row)
            if signed:
                errors.append(n);results.append([a,b,n,signed]);break
        else:candidates.append([a,b])
    assert len(results)+len(candidates)==105
    return len(V),max(errors),candidates,results
def main():
    if not __debug__:raise SystemExit('enable assertions')
    out=[]
    for z in json.loads((P/'PARENTS.json').read_bytes())['parents']:
        size,cap,keep,terms=marks(z['G'])
        assert keep==[[15,15]] and cap<=196
        print(z['w'],size,cap,len(keep),keep[:9])
        out.append(dict(w=z['w'],eligible=keep,terms=terms))
    buf=(json.dumps(out,separators=(',',':'))+'\n').encode()
    p=P/'SIGNS.json'
    if not p.is_file()and '--write'in sys.argv:p.write_bytes(buf)
    else:assert p.read_bytes()==buf
    print('PASS',hashlib.sha256(buf).hexdigest())
if __name__=='__main__':main()
