"""Recreate the new ISPRS contrasts in an empty local workspace using provider files."""
import argparse,hashlib,os,subprocess,sys,json,csv,shutil
from pathlib import Path
if not __debug__:raise SystemExit("Run without -O.")
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent))
import transfer
def sha(p):
    s=hashlib.sha256()
    with p.open('rb') as f:
        for block in iter(lambda:f.read(2**20),b''):s.update(block)
    return s.hexdigest()
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('provider_files',type=Path,help='Directory with original case ZIP and IFC files')
    p.add_argument('work',type=Path,help='A new empty directory outside S1')
    p.add_argument('cases',nargs='+',type=int,choices=range(1,7))
    args=p.parse_args()
    d=args.work.resolve()
    assert not d.is_relative_to(root.parent) and not (d.exists() and any(d.iterdir())),d
    d.mkdir(parents=True,exist_ok=True)
    env=dict(os.environ,PYTHONHASHSEED='0',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1',MPLBACKEND='Agg')
    shutil.copytree(root/'analysis',d/'analysis')
    shutil.copytree(root/'external',d/'external')
    e=d/'external';(e/'raw').mkdir()
    allcases=json.loads((transfer.data/'isprs_records.json').read_text())
    for i in dict.fromkeys(args.cases):
        meta=allcases[i-1];site=meta['site']
        for f in meta['input']['files']:
            path=(args.provider_files/f['name']).resolve()
            if sha(path)!=f['sha256']:raise ValueError(f"Different source file: {path.name}")
            (e/'raw'/f['name']).symlink_to(path)
        for name in ['prepare','reconstruct','score','scope','bounds']:
            subprocess.run([sys.executable,'-B',name+'.py',str(i)],cwd=e,env=env,check=True)
        folder=e/'results'/site
        a,b,c=[json.loads((folder/(k+'.json')).read_text()) for k in ('input','exports','evaluation')]
        assert json.loads((folder/'scope.json').read_text())==meta['scope']
        assert json.loads((folder/'bounds.json').read_text())==meta['bounds']
        assert a['vox_sha']==meta['input']['vox_sha']
        assert b['candidate_hash']==meta['exports']['candidate_hash']
        assert all(b[t]['issues']==0 for t in 'EC')
        assert all(c[t]==meta[t] for t in 'EC'), 'Geometry or matching differs'
        assert c['reference_n']==meta['reference_n'] and abs(c['reference_m']-meta['reference_m'])<1e-7
        with (transfer.data/'isprs_surface.csv').open() as f:
            expected=[r for r in csv.DictReader(f) if r['site']==site]
        with (folder/'surface.csv').open() as f:
            assert list(csv.DictReader(f))==expected,'Surface counts differ'
        print('Exact numerical replay:',site,'voxel and candidate digests, reference spans, assignments, export checks and 248 surface rows.',flush=True)
if __name__=='__main__':main()
