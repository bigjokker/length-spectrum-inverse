"""Closed ratio box pilot or six independently known positive calibrations. No inference from mere survival."""
from pathlib import Path
from tempfile import TemporaryDirectory
import gzip,hashlib,subprocess,sys
P=Path(__file__).resolve().parent
def main():
    name=sys.argv[1]
    params=[int(x) for x in sys.argv[2:]]
    assert __debug__ and len(params)==13 and name.isalnum()
    assert params[2] in (-1,2,3,4) and params[3] in (0,1) and params[12] in (0,1)
    assert params[2]<0 or all(x*params[11]<=y*params[7] and x>=params[7]>0 and params[11]>0 for x,y in zip(params[4:7],params[8:11]))
    with TemporaryDirectory() as z:
        root=Path(z)
        flags=['-O3','-std=c++17','-Wall','-Wextra','-Werror','-fopenmp','-D_GLIBCXX_ASSERTIONS']
        if name.startswith('safe'):flags+=['-O2','-fsanitize=undefined','-fno-sanitize-recover=all']
        exe=root/'sector'
        subprocess.run(['g++',*flags,str(P/'tails.cpp'),'-lgmpxx','-lgmp','-o',str(exe)],check=True,cwd=root)
        subprocess.run([str(exe),*map(str,params)],cwd=root,check=True)
        if params[3]:
            for base in ['rays','open']:
                f=root/(base+'.tsv')
                raw=f.read_bytes()
                print(base,len(raw),hashlib.sha256(raw).hexdigest())
                if base=='open': print(raw[:500].decode())
                dst=P/(name+'_'+base+'.tsv.gz')
                if dst.exists():
                    assert gzip.decompress(dst.read_bytes())==raw
                else:
                    with dst.open('xb') as h:h.write(gzip.compress(raw,4,mtime=0))
if __name__=='__main__':main()
