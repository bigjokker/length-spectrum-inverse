"""Read primitive weights from whitespace-separated inputs. Compare a supplied isometry count when present."""
from pathlib import Path
from tempfile import TemporaryDirectory
import os,sys,gzip,subprocess,hashlib,math,itertools
base=Path(__file__).resolve().parent
threads=int(sys.argv[1])
assert 1<=threads<=16
with TemporaryDirectory() as d:
    p=Path(d)
    subprocess.run(['g++','-O3','-Werror','-D_GLIBCXX_ASSERTIONS','-Wall','-Wextra','-fopenmp','-std=c++17',str(base/'isolated.cpp'),'-o',str(p/'e')],check=True)
    for tag in sys.argv[2:]:
        assert tag.isalnum()
        source=base/(tag+'.txt.gz')
        if not source.exists():source=base.parent/'wide'/(tag+'_rays.tsv.gz')
        ids=p/'ids';result=p/'result'
        n=0
        with gzip.open(source,'rb') as f,ids.open('wb') as g:
            for line in f:
                z=line.split()
                assert len(z) in (4,12)
                g.write(b' '.join(z[:4])+b'\n')
                n+=1
        assert n
        print(tag,n,flush=True)
        subprocess.run([str(p/'e'),str(threads),str(ids),str(result)],check=True)
        dig=hashlib.sha256()
        with gzip.open(source,'rb') as f,result.open('rb') as g:
            for l,r in itertools.zip_longest(f,g):
                assert l and r
                dig.update(r)
                z=l.split()
                a,b,c,d=map(int,z[:4]);assert 0<a<=b<=c<=d and math.gcd(a,b,c,d)==1
                numbers=list(map(int,r.split()))
                assert len(numbers)==5 and numbers[2]>0
                if len(z)==12:assert int(z[9])==numbers[2],(l,r)
        print(tag,'ok',dig.hexdigest(),flush=True)
