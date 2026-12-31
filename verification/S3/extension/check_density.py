"""Cross-check each recorded network input against the two upstream density functions."""
import numpy as np,ast,json,hashlib,subprocess
from pathlib import Path
root=Path('external/RoomFormer')
for t in ['RS','RC']:
    info=json.loads(Path('extension/'+t+'.json').read_text())
    assert subprocess.check_output(['git','-C',str(root),'rev-parse','HEAD'],text=True).strip()==info['code']
    kind=info['training'];p=root/'data_preprocess'/kind/(kind+'_utils.py')
    node,=[n for n in ast.parse(p.read_text()).body if isinstance(n,ast.FunctionDef) and n.name=='generate_density']
    ns={'np':np};exec(compile(ast.Module([node],type_ignores=[]),str(p),'exec'),ns)
    for z in info['outputs']:
        cloud=np.load('inputs/'+z['site']+'/vox.npy').astype(float)
        l,h=np.percentile(cloud[:,2],[1,99]);edges=np.linspace(l,h,max(1,round((h-l)/3))+1)
        for lo,hi,b in zip(edges[:-1],edges[1:],z['bands'],strict=True):
            x=cloud[(cloud[:,2]>=lo)&(cloud[:,2]<hi)]
            d=ns['generate_density'](x)[0]
            assert b['pixels_sha']==hashlib.sha256((d*255).astype('u1').tobytes()).hexdigest()
        print(t,z['site'],len(z['bands']),'density checks passed',flush=True)
