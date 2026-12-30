"""Repeat the same sensitivity check across the complete paired panel. No model refitting."""
from fixed_checks import *
def run():
    pts=np.load(I/'cras_25mm_cache.npy').astype(float)
    kd=cKDTree(pts);T=np.loadtxt(I/'cras_icp.txt')
    _,v,f=q.load_cras_gt_components(I/'craslabbim.ifc')
    v=v@T[:3,:3].T+T[:3,3]
    inputs=['Original','Random','Fast','Light','Arch','Bisection','RD']
    files=[r for k in ('cras_paired','bridge_ifc') for r in map(json.loads,(E/(k+'.jsonl')).read_text().splitlines())]
    control=list(csv.DictReader(open(O/'surface_resampling.csv')))
    def sample(a,b,s):return x._sample_mesh_with_normals(a,b,pts_per_m2=120,min_pts=8000,max_pts=30000,seed=s)[0]
    def dist(z,a,b):
        d,k=x.exact_global_point_to_mesh_distance(z,a,b)
        assert k=='open3d_raycasting_local_f32' and np.isfinite(d).all()
        return d
    print('Reference cache SHA256',sha(I/'cras_gt_cache.pkl'))
    outputs={}
    for m in inputs:
        for tag in tags:
            path='cras_'+tag+'/cras_ifc4_'+m.lower()+'.ifc'
            ip=(O if m in inputs[-2:] else I)/path
            assert sha(ip)==schema[path]['sha256']
            outputs[m,tag]=soup(ip)
    results=[]
    for seed in [42]+list(range(30)):
        ref=sample(v,f,seed);obs=ref[kd.query(ref)[0]<=.15]
        for (method,tag),(pv,pf) in outputs.items():
            pred=sample(pv,pf,seed)
            d1,d2=dist(pred,v,f),dist(obs,pv,pf)
            for mm in [50,100]:
                hp,hr=int((d1<=mm/1000).sum()),int((d2<=mm/1000).sum())
                f1=200*hp*hr/(hp*len(obs)+hr*len(pred))
                row=dict(seed=seed,tag=tag,mm=mm,hp=hp,np=len(pred),hr=hr,nr=len(obs),ref_total=len(ref),f1=f1)
                if seed==42:
                    rec,=[r for r in files if r['method']==method and r['tag']==tag]
                    assert round(f1,2)==rec[f'obs_f1_{mm}mm'],(method,tag,mm,f1)
                if method=='Original':assert {k:str(v) for k,v in row.items()} in control,row
                results.append(dict(method=method,**row))
        print(now(),'seed',seed,len(results),'records',flush=True)
        save('surface_panel.csv',results)
    assert len(results)==868
if __name__=='__main__': print(now(),'START');run();print(now(),'DONE')
