"""Compact Conway-Sloane replay. Generate every ray register in fresh scratch."""
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess,sys,argparse,hashlib,gzip,shutil,json,re
P=Path(__file__).resolve().parent
bounds=[[1,1,1,1,8,5,144,1],[8,1,8,1,62,5,62,1],[2,9,2,2,48,6,48,1],
        [1,6,1,1,36,9,36,1],[1,9,1,1,24,12,24,1],[1,12,1,1,18,36,18,1],[1,1,1,1,2,108,2,1]]
def digest_gz(p):
    h=hashlib.sha256()
    with gzip.open(p,'rb')as f:
        while b:=f.read(2**20):h.update(b)
    return h.hexdigest()
def cmd(z,*a):
    r=subprocess.run([sys.executable,'-I','-B',*map(str,a)],cwd=z,text=True,stdout=subprocess.PIPE)
    if r.returncode:print(r.stdout,file=sys.stderr)
    r.check_returncode()
    return r.stdout.splitlines()
def cp(z,d,names):
    (z/d).mkdir(exist_ok=True)
    for n in names.split():shutil.copyfile(P/d/n,z/d/n)
def targets():
    rows=json.loads((P/'REGIONS.json').read_bytes())
    assert [r['n']for r in rows]==list(range(1,8))and[r['region']for r in rows]==bounds
    a=b=c=d=e=0
    for row in rows:
        i=row['n']
        assert row['alternate']==json.loads((P/'second'/('cone%d.json'%i)).read_bytes())
        assert row['alternate']['interval']==row['region']
        assert digest_gz(P/'wide'/('cc%d_open.tsv.gz'%i))==row['raw']['open']
        for s in row['counts']:
            if s.startswith('entered_4.'):a+=int(s.split()[-1])
            if s.startswith('layer_'):b+=int(s.split()[-1])
            if s.startswith('rays '):c+=int(s.split()[1])
            if s.startswith('iso '):d+=int(s.split()[1])
        e+=int(row['altCheck']['counts'].split()[1])
    assert [a,b,c,d,e]==[60684573,4833,3816942,11628007,4663407]
    return rows
def replay():
    if not __debug__:raise SystemExit('enable assertions')
    ap=argparse.ArgumentParser()
    ap.add_argument('test',choices=['tables','primary','second','both'])
    ap.add_argument('--threads',type=int,default=1,choices=range(1,17))
    ap.add_argument('--sanitize',action='store_true',help='enable undefined-behaviour sanitizer on the primary solver')
    ap.add_argument('--only',type=int,choices=range(1,8),nargs='+')
    a=ap.parse_args()
    rows=targets()
    if a.only:
        assert a.test!='tables'and len(set(a.only))==len(a.only)
        rows=[r for r in rows if r['n']in a.only]
    if a.sanitize:assert a.test in ('primary','both')
    print('Regions', [r['n']for r in rows],a.test,flush=True)
    if a.test=='tables':
        for n in ['positive','witnesses','placements','parents','signs']:
            print(*cmd(P,n+'.py'),sep='\n')
        print('Printed-family tables OK. For the finite cover run primary or both.')
        return
    with TemporaryDirectory()as t:
        z=Path(t)
        cp(z,'second','test_points.py scalar.h isolated.cpp simplex.h')
        def points(key,tag):
            args=[tag+str(r['n'])for r in rows]
            reply=cmd(z,'second/test_points.py',a.threads,*args)
            for r in rows:
                mark=tag+str(r['n'])
                result=r[key]
                j=reply.index(mark+' ok '+result['sha'])
                assert reply[j-1]==result['counts']
                print(mark,reply[j-1],'digest OK',flush=True)
        if a.test in ('primary','both'):
            cp(z,'wide','core.h box.h point.h tails.h tails.cpp tails.py')
            for r in rows:
                tag='cc'+str(r['n']);name=('safe'+tag if a.sanitize else tag)
                print('Starting primary',tag,flush=True)
                reply=cmd(z,'wide/tails.py',name,a.threads,30000000,4,1,*r['region'],0)
                stat=[s for s in reply if re.match(r'^(?:entered_|layer_|iso |rays \d+ max|visits )',s)]
                assert stat==r['counts'],(stat,r['counts'])
                for label in ['rays','open']:
                    p=z/'wide'/(name+'_'+label+'.tsv.gz')
                    assert digest_gz(p)==r['raw'][label],label
                    if a.sanitize:p.rename(z/'wide'/(tag+'_'+label+'.tsv.gz'))
                print(tag,stat[-1],'raw exports OK',flush=True)
            points('primaryCheck','cc')
        if a.test in ('second','both'):
            cp(z,'second','redo.py plane.h reader.h hull.cpp')
            for r in rows:cp(z,'second','cone%d.json'%r['n'])
            print('Starting polygon reconstruction',flush=True)
            print(*cmd(z,'second/redo.py','--save','--jobs',min(a.threads,7),*(r['n']for r in rows)),sep='\n')
            for r in rows:
                assert digest_gz(z/'second'/('redo%d.txt.gz'%r['n']))==r['alternate']['sha256']
            points('altCheck','redo')
        print('Replay OK',a.test,len(rows),'of 7 regions',flush=True)
if __name__=='__main__':replay()
