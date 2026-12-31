"""Full geometry and jointly supported regions. Run after reconstruction."""
from pathlib import Path
import sys,json,hashlib,numpy as np
import region
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'isprs/external'))
from prepare import digest,sites,stamp
from score import load,refclasses,predclasses,span,points,dist,match,soup
def wall(obj):return [o for o in obj if o['ifc_class']=='IfcWall']
def area(obj):return sum(float(region.areas(o['verts'][o['faces']]).sum()) for o in obj)
def read(p):return json.loads(p.read_text())
def get(pair1,pair2,k):
    p,q=points(pair1,k),points(pair2,k)
    return [int((dist(p,pair2)<=.1).sum()),len(p),int((dist(q,pair1)<=.1).sum()),len(q)]
def record(mask,groups,labels):
    result={}
    for t,(obj,m,a) in groups.items():
        result[t]=dict(n=len(wall(obj)),span=m,area=a,wall_area=area(wall(obj)))
    for scope,tags in [('wall',labels),('model','EC')]:
        subset={t:wall(g[0]) if scope=='wall' else g[0] for t,g in groups.items()}
        for t in tags:
            if not subset[t] or not subset['R']:continue
            row=result[t]
            u,v=soup(subset[t]),soup(subset['R'])
            row[scope]={str(k):get(u,v,k) for k in ([42,0,1,2,3,4] if mask=='m1' else [42])}
            if mask in ('full','m1') and scope=='wall':
                m=match(subset['R'],subset[t])
                row['positive']=m['positive']
                row['pairs']=m['25']['pairs']
    return result
def run(site,base,out,lib):
    d=base/site
    info=read(d/'input.json')
    assert info['site']==site and digest(d/'vox.npy')==info['vox_sha']
    cloud=np.load(d/'vox.npy').astype(float)
    path=base/info['files'][1]['name']
    assert digest(path)==info['files'][1]['sha256']
    r=load(path,refclasses)[0]
    exports=read(d/'exports.json')
    extra=read(out/'baseline.json')
    models={'R':r}
    for t in 'ECNB':
        if t in extra and not extra[t]['n']:continue
        meta=(exports if t in 'EC' else extra)[t]
        f=(d if t in 'EC' else out)/(t+'.ifc')
        assert digest(f)==meta['sha256'] and meta['issues']==0
        models[t],check=load(f,predclasses)
        assert check['schema']=='IFC4' and not check['failed']
        if t in extra:assert len(wall(models[t]))==extra[t]['n']
    labels=list(models)[1:]
    log=dict(site=site,vox_sha=info['vox_sha'],baseline=extra,views={},support={})
    full={t:(g,sum(map(span,wall(g))),area(g)) for t,g in models.items()}
    for key,h,off in [('full',None,None),('m1',1.,0.),('m05',.5,0.),('m2',2.,0.),('shift',1.,.5)]:
        print(stamp(),site,key,flush=True)
        if h is None:groups=full
        else:
            ref=region.partition(lib,r,h,off)
            cells,nr,ns=region.shared(ref,cloud,h,off)
            log['support'][key]=dict(width=h,offset_fraction=off,reference=nr,scan=ns,both=len(cells),digest=hashlib.sha256(cells.astype('<i8').tobytes()).hexdigest())
            groups={'R':region.restrict(ref,cells,h,off)}
            for t in labels:
                g=region.partition(lib,models[t],h,off)
                groups[t]=region.restrict(g,cells,h,off)
            for k,(_,s,a) in groups.items():
                assert 0<=s<=full[k][1]+1.e-6 and 0<=a<=full[k][2]+1.e-6
        log['views'][key]=record(key,groups,labels)
        (out/'progress.json').write_text(json.dumps(log))
    (out/'comparison.json').write_text(json.dumps(log,allow_nan=False))
    print(stamp(),site,'COMPLETE',flush=True)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable checks')
    base,out=map(Path,sys.argv[1:3])
    lib=region.library(sys.argv[3])
    for i in sys.argv[4:]:
        s=sites[int(i)-1]
        run(s,base,out/s,lib)
