"""Replay from the provider-based ISPRS run. Only the new, empty output directory is written."""
import argparse,hashlib,subprocess,os,json,sys,shutil,math
from pathlib import Path
if not __debug__:raise SystemExit('Run without -O')
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent))
import compare
def filehash(p):
    with p.open('rb') as f:
        h=hashlib.sha256()
        for b in iter(lambda:f.read(2**20),b''):h.update(b)
        return h.hexdigest()
def check(ref,replay,at=''):
    if type(ref)==dict:
        assert set(ref)==set(replay),at
        for k,v in ref.items():
            if k!='sha256':check(v,replay[k],at+'/'+k)
    elif type(ref)==list:
        assert len(ref)==len(replay),at
        for i,(u,v) in enumerate(zip(ref,replay)):check(u,v,at+'/'+str(i))
    elif type(ref)==float:assert math.isclose(ref,replay,rel_tol=1e-9,abs_tol=1e-8),at
    else:assert ref==replay,at
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('work',type=Path,help='Previously generated isprs/replay.py work area')
    p.add_argument('aux',type=Path,help='Pinned upstream Cloud2BIM aux_functions.py')
    p.add_argument('output',type=Path,help='New directory outside S1')
    p.add_argument('cases',nargs='+',type=int,choices=range(1,7))
    a=p.parse_args()
    work=a.work.resolve()/'external';aux=a.aux.resolve();out=a.output.resolve()
    assert not out.is_relative_to(here.parent) and not out.exists()
    assert filehash(aux)=='04261632641ca6afd17caeb836bec29d46cf5dcd0a50bad3e0818993a746110c'
    src=out/'inputs';src.mkdir(parents=True)
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONHASHSEED='0',VECLIB_MAXIMUM_THREADS='1',MPLBACKEND='Agg',PYTHONDONTWRITEBYTECODE='1')
    def call(*args):subprocess.run(args,cwd=out,env=env,check=True)
    lib=out/'clip.so'
    call('clang++','-std=c++17','-O3','-fPIC','-shared',here/'clip.cpp','-o',lib)
    call(sys.executable,'-B',here/'region.py',lib)
    prev=compare.records()
    sources=json.loads((compare.data/'isprs_records.json').read_text())
    for j in dict.fromkeys(a.cases):
        rec=prev[j-1]
        s=rec['site'];assert s==sources[j-1]['site']
        fold=work/'results'/s
        assert filehash(fold/'vox.npy')==rec['vox_sha']
        (src/s).symlink_to(fold,target_is_directory=True)
        v=sources[j-1]['input']['files'][1]
        f=work/'raw'/v['name'];assert filehash(f)==v['sha256']
        (src/f.name).symlink_to(f)
        call(sys.executable,'-B',here/'baseline.py',aux,src,out/'results',str(j))
        call(sys.executable,'-B',here/'measure.py',src,out/'results',lib,str(j))
        check(rec,json.loads((out/'results'/s/'comparison.json').read_text()))
        print('PASS comparison replay',s,flush=True)
if __name__=='__main__':main()
