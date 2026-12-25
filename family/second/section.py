from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess,sys,hashlib,gzip,time
base=Path(__file__).resolve().parent
tag,*args=sys.argv[1:]
assert tag.isalnum()
with TemporaryDirectory() as root:
    r=Path(root)
    subprocess.run(['g++','-O3','-std=c++17','-Wall','-Wextra','-Werror','-fopenmp','-D_GLIBCXX_ASSERTIONS',str(base/'hull.cpp'),'-o',str(r/'e')],check=True)
    t=time.monotonic()
    subprocess.run([str(r/'e')]+args,cwd=r,check=True)
    raw=(r/'list.txt').read_bytes()
    print('raw bytes',len(raw),hashlib.sha256(raw).hexdigest(),'seconds',time.monotonic()-t)
    if tag!='skip':
        path=base/(tag+'.txt.gz')
        if not path.is_file():path.write_bytes(gzip.compress(raw,3,mtime=0))
        else:assert gzip.decompress(path.read_bytes())==raw
