"""Evaluate only P and assert identity of S1 grid and references."""
from common import *
sys.path.insert(0,'work/S1/comparison')
from measure import region,wall,get,soup,refclasses
from score import load as sload
def run(site):
    i=Path('inputs')/site
    log=json.loads(Path('addition/'+site+'_P_input.json').read_text())
    compare=next(x for x in json.loads(Path('work/S1/data/comparison.json').read_text()) if x['site']==site)
    assert shafile(i/'vox.npy')==log['vox_sha']==compare['vox_sha']
    if not log['kept']:
        print(site,'No walls');return
    f=Path('work')/site/'P.ifc'
    assert shafile(f)==log['ifc_sha']
    pr=load(f)
    gt=sload(i/'ref.ifc',refclasses)[0]
    lib=region.library('work/clip.so')
    parts=region.partition(lib,gt,1,0)
    cells,_,_=region.shared(parts,np.load(i/'vox.npy').astype(float),1,0)
    mask=hashlib.sha256(cells.astype('<i8').tobytes()).hexdigest()
    assert mask==compare['support']['m1']['digest']
    results=[]
    for vol in ['full','m1']:
        if vol=='full':g=wall(gt);p=pr;gm=sum(map(span,g));pm=sum(map(span,p))
        else:
            gr,gm,_=region.restrict(parts,cells,1,0)
            g=wall(gr)
            p,pm,_=region.restrict(region.partition(lib,pr,1,0),cells,1,0)
        r=compare['views'][vol]['R']
        assert len(g)==r['n'] and abs(gm-r['span'])<1e-6
        item=dict(site=site,volume=vol,ref_n=len(g),n=len(p),ref_m=gm,m=pm,mask=mask if vol=='m1' else '')
        if p:
            pairs,positive=assignment(g,p)
            a,b,c,d=get(soup(p),soup(g),42)
            item.update(tp=len(pairs),wall=200*a*c/(a*d+b*c) if a+c else 0,instance=200*len(pairs)/(len(g)+len(p)),error=100*abs(pm/gm-1),counts=[a,b,c,d],pairs=pairs,positive=positive)
        print(site,vol,{k:item[k] for k in ('n','tp','wall','instance','error') if k in item},flush=True)
        results.append(item)
    Path('addition/'+site+'_P_results.json').write_text(json.dumps(results,allow_nan=False))
if __name__=='__main__':run(sys.argv[1])
