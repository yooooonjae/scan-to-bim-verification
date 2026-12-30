"""Paired checks of whole-model score, plane fits and per-wall match samples."""
from repair import *
sys.path.insert(0,'work/S1/isprs/external')
import score
from scipy.spatial import cKDTree
def matches(g,p,k):
    src=inspect.getsource(h.strict_hungarian_instance_eval)
    assert src.count('seed=42')==2
    ns=dict(vars(h));exec(src.replace('seed=42','seed='+str(k)),ns)
    return int(ns['strict_hungarian_instance_eval'](p,g)[0]['tp'])
def f1(a,b,c,d):
    return 200*a*c/(a*d+b*c) if a+c else 0.
def prepare_case(site):
    cache=Path('work/cras_gt_cache.pkl')
    if site=='CRAS' and cache.exists():
        assert shafile(cache)=='36208c6c8d9c001ba6a316449bfe057b60e214f7ff03479ca868f7dea9289708'
        _,v,f=pickle.loads(cache.read_bytes())
    else:
        v,f=score.soup(score.load(Path('inputs')/site/'ref.ifc',score.refclasses)[0])
    if site=='CRAS':
        mat=np.loadtxt('inputs/CRAS/cras_icp.txt')
        v=v@mat[:3,:3].T+mat[:3,3]
    mesh=(v,f)
    g=ref(site);gm=sum(map(span,g))
    pts=score.points(mesh,42)
    vis=cKDTree(np.load('inputs/'+site+'/vox.npy')).query(pts)[0]<=.15
    return mesh,g,gm,pts,vis
def repeat(site,k,context):
    mesh,g,gm,pts,vis=context
    folder=Path('work')/site
    raw=pickle.loads((Path('work/'+site+'.pkl') if k==42 else folder/str(k)/'raw.pkl').read_bytes())
    rows=[]
    for tag,module in [('E',e),('C',c)]:
        f=Path('inputs')/site/(tag+'.ifc')
        if k!=42:
            f=folder/str(k)/(tag+'_all.ifc')
            obj=module.merge_shared_walls(copy.deepcopy(raw))[0]
            obj=c.unify_storey_slabs(obj,z_tol_m=.22,wall_bridge_m=.14)[0]
            assert not export_building_ifc4(obj,site+'_'+tag,f)['schema_validation_issues']
        p=load(f)
        other=score.soup(score.load(f,score.predclasses)[0])
        a=score.dist(score.points(other,42),mesh)<=.10;b=score.dist(pts,other)<=.10
        counts=[int(a.sum()),len(a),int(b[vis].sum()),int(vis.sum())]
        row=dict(site=site,plane_seed=k,model=tag,reference=len(g),n=len(p),ref_m=gm,m=sum(map(span,p)),hp=counts[0],np=counts[1],hr=counts[2],nr=counts[3],observed=f1(*counts),all_hits=int(b.sum()),all_n=len(b),unrestricted=f1(counts[0],counts[1],int(b.sum()),len(b)))
        row.update({'tp'+str(j):matches(g,p,j) for j in [42,0,1,2,3,4]})
        row['mesh']=fingerprint(p)
        rows.append(row)
        print(row,flush=True)
    dump('extension/'+site+'_repeats'+str(k)+'.csv',rows)
if __name__=='__main__':
    for s in ['CRAS','TUB1']:
        context=prepare_case(s)
        for k in map(int,sys.argv[1:]):repeat(s,k,context)
