"""Alternate seven-box verification by convex hulls. All workload decisions are fixed."""
import argparse,subprocess,json,hashlib,gzip,sys,tempfile,shutil,time
from concurrent.futures import ThreadPoolExecutor,as_completed
from pathlib import Path
P=Path(__file__).resolve().parent
bounds={
    1:[1,1,1,1,8,5,144,1],
    2:[8,1,8,1,62,5,62,1],
    3:[2,9,2,2,48,6,48,1],
    4:[1,6,1,1,36,9,36,1],
    5:[1,9,1,1,24,12,24,1],
    6:[1,12,1,1,18,36,18,1],
    7:[1,1,1,1,2,108,2,1]}
def replace(s,a,b):
    assert s.count(a)==1
    return s.replace(a,b)
def digest(f):
    h=hashlib.sha256()
    with f.open('rb') as g:
        while b:=g.read(2**20):h.update(b)
    return h.hexdigest()
def again(p,v):
    if p.exists():assert json.loads(p.read_bytes())==v,p
    elif args.save:p.write_bytes((json.dumps(v,sort_keys=True,indent=2)+'\n').encode())
    else:raise FileNotFoundError(p)
def generate(d):
    for name in ('hull.cpp','plane.h'):
        shutil.copyfile(P/name,d/name)
    # A point on a forced rank-4 collision, with all entries assigned, can be
    # discharged immediately if the Gram determinant disagrees modulo 2^64.
    original=(P/'reader.h').read_text()
    a='if(r.size()==1){point(r[0]);return;}'
    b="""if(r.size()==1){
        if(k==4){
            Matrix g=specialize(u,r[0]);
            using Wide=uint64_t;
            Wide z=0,t=331776;
            for(J h:r[0])t*=Wide(h);
            array<int,4> p{0,1,2,3};
            do{
                Wide h=1;
                for(int i=0;i<4;i++){
                    h*=Wide(g[i][p[i]]);
                    for(int j=0;j<i;j++)if(p[j]>p[i])h=0-h;
                }
                z+=h;
            }while(next_permutation(p.begin(),p.end()));
            if(z!=t)return;
        }
        point(r[0]);return;
    }"""
    (d/'reader.h').write_text(replace(original,a,b))
    subprocess.run(['g++','-O3','-Wall','-Wextra','-Werror','-std=c++17','-D_GLIBCXX_ASSERTIONS','-fopenmp',str(d/'hull.cpp'),'-o',str(d/'h')],check=True)
def one(index,d):
    z=d/str(index);z.mkdir()
    t=time.monotonic()
    p=subprocess.run([str(d/'h'),'1','130000000','4','-2',*map(str,bounds[index])],cwd=z,capture_output=True,text=True)
    print('region',index,'status',p.returncode,'elapsed',round(time.monotonic()-t,2),p.stdout,p.stderr,flush=True)
    p.check_returncode()
    lines=p.stdout.splitlines()[1:]
    raw=z/'list.txt'
    v=dict(key=index,interval=bounds[index],summary=lines,bytes=raw.stat().st_size,sha256=digest(raw))
    if args.save:
        path=P/('redo'+str(index)+'.txt.gz')
        if not path.exists():
            with raw.open('rb') as f,gzip.GzipFile(str(path),'xb',compresslevel=2,mtime=0) as g:
                shutil.copyfileobj(f,g,2**20)
        h=hashlib.sha256()
        with gzip.open(path,'rb') as f:
            while b:=f.read(2**20):h.update(b)
        assert h.hexdigest()==v['sha256']
    again(P/('cone'+str(index)+'.json'),v)
    return v
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--save',action='store_true');a.add_argument('--jobs',type=int,default=2)
    a.add_argument('ids',nargs='*',type=int)
    args=a.parse_args()
    assert __debug__ and 1<=args.jobs<=7
    indices=args.ids or list(bounds)
    assert sorted(set(indices))==sorted(indices) and all(i in bounds for i in indices)
    with tempfile.TemporaryDirectory() as folder:
        d=Path(folder)
        generate(d)
        with ThreadPoolExecutor(max_workers=args.jobs)as w:
            cases=[w.submit(one,i,d)for i in indices]
            answers=[x.result()for x in as_completed(cases)]
        assert len(answers)==len(indices)
        print('Verified',sorted(indices))
