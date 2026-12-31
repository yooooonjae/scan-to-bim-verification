"""Read provider IFCs and a completed, local S1/isprs replay. Copy inputs to a separate run directory."""
import json,sys,shutil,hashlib,subprocess
from pathlib import Path
if not __debug__:raise SystemExit('Enable assertions')
provider,out=map(Path,sys.argv[1:])
s1=Path('work/S1')
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
for entry in json.loads((s1/'data/comparison.json').read_text()):
    site=entry['site'];r=out/'external/results'/site
    d=Path('inputs')/site
    d.mkdir(parents=True,exist_ok=False)
    meta=json.loads((r/'input.json').read_text())
    src=provider/meta['files'][1]['name']
    assert sha(r/'vox.npy')==entry['vox_sha'] and sha(src)==meta['files'][1]['sha256']
    shutil.copyfile(src,d/'ref.ifc')
    for name in ('vox.npy','E.ifc','C.ifc'):shutil.copyfile(r/name,d/name)
    (Path('work')/site).mkdir(exist_ok=True)
subprocess.run(['clang++','-std=c++17','-O3','-fPIC','-shared',str(s1/'comparison/clip.cpp'),'-o','work/clip.so'],check=True)
subprocess.run([sys.executable,'-B',str(s1/'comparison/region.py'),'work/clip.so'],check=True)
