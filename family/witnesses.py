"""Small cross-check of the three triples by 2-vector data, direct boxes only."""
from pathlib import Path
from itertools import product,permutations
from collections import Counter
from math import isqrt,prod
import json,re,sys,hashlib
P=Path(__file__).resolve().parent
I=range(4)
def det(M):
    n=len(M)
    return sum((-1)**sum(i>j for t,i in enumerate(p)for j in p[t+1:])*prod(row[i]for row,i in zip(M,p))for p in permutations(range(n)))
def dot(G,x,y):
    return sum(a*b*c for a,r in zip(x,G)for b,c in zip(r,y))
def pull(G,X):
    return [[dot(G,x,y)for y in X]for x in X]
def window(M,B):
    d=det(M);assert d>0
    b=[isqrt(B*det([v[:i]+v[i+1:]for v in M[:i]+M[i+1:]])//d)for i in I]
    out={}
    for u in product(*(range(-x,x+1)for x in b)):
        q=dot(M,u,u);assert q>=0
        if 0<q<=B:out.setdefault(q,[]).append(u)
    return out
def test(C):
    pools=[window(G,72) for G in C]
    assert len(C)==3
    for V in pools:
        assert min(V)==24 and {k:len(t)for k,t in V.items()}=={k:len(t)for k,t in pools[0].items()}
    ranges=sorted((a+b,a,b)for a,b in product(pools[0],repeat=2)if a<=b)
    remain=set([(0,1),(0,2),(1,2)])
    out=[]
    for _,a,b in ranges:
        spectra=[sorted(Counter(abs(dot(M,x,y))for x in V[a]for y in V[b]).items())for M,V in zip(C,pools)]
        scores=[sum(n*n*k for n,k in T)for T in spectra]
        remove=sorted((u,v)for u,v in remain if scores[u]!=scores[v])
        if remove:
            out.append(dict(norms=[a,b],dist=spectra,second=scores,disjoint=remove))
            remain.difference_update(remove)
        if not remain:return out
    raise ValueError(remain)
def join(M,N):
    V=window(M,max(N[i][i]for i in I))
    H=[]
    def go(i):
        if i==4:
            assert abs(det(H))==1 and pull(M,H)==N
            return H.copy()
        for u in V.get(N[i][i],()):
            if all(dot(M,u,x)==N[i][j]for j,x in enumerate(H)):
                H.append(u)
                q=go(i+1)
                if q:return q
                H.pop()
    return go(0)
def main():
    if not __debug__:raise SystemExit('enable assertions')
    root=json.loads((P/'POSITIVE.json').read_bytes())
    S=[[0,-1,-1,-1],[1,0,1,-1],[1,-1,0,1],[1,1,-1,0]]
    bank={};proof=[]
    path=P/'second'
    code=(path/'scalar.h').read_text()
    def raw(s):
        return s.split('bank={',1)[1].split('};',1)[0].strip().splitlines()
    assert raw((path/'wide_scalar.h').read_text())==raw(code)
    for line in raw(code):
        v=list(map(int,re.findall(r'-?\d+',line)))
        assert len(v)==52
        h=tuple(v[:4]);assert h not in bank
        bank[h]=[[v[i:i+4]for i in range(j,j+16,4)]for j in (4,20,36)]
    assert len(bank)==6
    for k,r in enumerate(root['families']):
        grams=r['grams']
        assert all(det(M)==r['det'] for M in grams)
        for m in r['maps']:
            w,s,U=m['w'],m['sign'],m['rows']
            G=grams[m['index']]
            B=[[a+3*s*(i==j)for j,a in enumerate(z)]for i,z in enumerate(S)]
            assert m['content']==6 and abs(det(U))==1
            assert [[6*t for t in f]for f in pull(G,U)]==pull([[x*int(i==j)for j in I]for i,x in enumerate(w)],B)
        for e in (0,2):
            w=tuple(r['maps'][e]['w']);H=bank.pop(w);rows=[]
            for a,M in enumerate(H):
                matches=[(j,t)for j,N in enumerate(grams)if(t:=join(N,M))]
                assert len(matches)==1
                rows.append(matches[0])
            assert len(set(j for j,T in rows))==3
            proof.append(dict(weights=w,from_printed=rows))
        tests=test(grams)
        print(k,r['det'],tests)
        proof.append(dict(group=k,events=tests))
    assert not bank
    buf=(json.dumps(proof,indent=1,sort_keys=True)+'\n').encode()
    t=P/'WITNESSES.json'
    if '--write'in sys.argv and not t.exists():t.write_bytes(buf)
    else:assert t.read_bytes()==buf
    print('Joined 18 inline models at six inputs',hashlib.sha256(buf).hexdigest())
if __name__=='__main__':main()
