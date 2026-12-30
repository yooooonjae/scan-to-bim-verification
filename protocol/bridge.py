"""Run both new samplers on a common CRAS tile lattice. Reuse the archived rigid transform."""
import numpy as np, json, copy, inspect,hashlib,sys,datetime
from pathlib import Path
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base/'code'))
from spatial_ai import phase31_32_point_budget_and_efficiency as d
from spatial_ai import phase38_cras_lab_external_eval as q
from spatial_ai import phase42_per_method_ifc_and_workload as x
from spatial_ai import phase24_bim_object_merger as current
import merger_557f029 as legacy
from scipy.optimize import linear_sum_assignment
def stamp():return datetime.datetime.now(datetime.timezone.utc).isoformat()
I=base/'inputs'; O=base/'output'
p=np.load(I/'cras_25mm_cache.npy').astype(np.float64)
assert p.shape==(3372215,3)
k=round(len(p)*.35); assert k==1180275
sha=lambda arr:hashlib.sha256(arr.tobytes()).hexdigest()
for m in ('Bisection','RD'):
    path=O/(m+'.npy')
    if path.exists():continue
    print(stamp(),'sampling',m,flush=True)
    if m=='Bisection': a=d._uniform_exact_n(p,k,seed=42)[0]
    else:
        c=d.compute_multiscale_complexity(p)[0]
        table=d._precompute_cell_rd_table(p-p.min(0),c,cell_size=.4)
        raw=d.solve_rd_mcaq_points(p,table,.35)[0]
        a=d._match_exact_count(raw,p,k,priority_scores=c,seed=42)
        del table,c,raw
    assert a.shape==(k,3) and np.isfinite(a).all()
    assert len(np.unique(np.ascontiguousarray(np.round(a,6)+0.).view('V24').ravel()))==k
    np.save(path,a); print(m,sha(a),flush=True)
inst,gv,gf=q.load_cras_gt_components(I/'craslabbim.ifc')
T=np.loadtxt(I/'cras_icp.txt')
def align(v):return v@T[:3,:3].T+T[:3,3]
for g in inst:
    g['verts']=v=align(g['verts']);g['gt_pts']=align(g['gt_pts'])
    g.update(bbox_min=v.min(0),bbox_max=v.max(0),center=.5*(v.min(0)+v.max(0)),extent=v.max(0)-v.min(0))
gt_v=align(gv)
surf=x._sample_mesh_with_normals(gt_v,gf,pts_per_m2=120.,min_pts=8000,max_pts=30000,seed=42)[0]
mask=x.cKDTree(p).query(surf,k=1)[0]<=.15
length,areas,slab=x._wall_length_and_area(inst)
assert abs(length-228.754929162)<1e-6
groups=q.build_cras_eval_groups(p,inst)
validation=q.eval_cloud_on_cras_groups(p,groups)
prev=next(r for r in map(json.loads,(base.parent/'review/data/cras_scores.jsonl').read_text().splitlines()) if r['method']=='Original')
for key in ['complex_f1_20mm','complex_f1_50mm','planar_f1_20mm']:
    print('control',key,validation[key],prev[key])
    assert abs(validation[key]-prev[key])<1e-6
src=inspect.getsource(x._reconstruct_and_eval_cras_method)
cut=src.index('    merged_w, _ =')
pre=src[src.index('    t0 = time.perf_counter()'):cut]
assert pre.count('pts_method[:, :2]')==2
pre=pre.replace('pts_method[:, :2]','full_input[:, :2]')
post=src[cut:src.index('    return row')]
for m in ('Bisection','RD'):
    a=np.load(O/(m+'.npy'))
    score=dict(method=m,seed=42,n=len(a),input_sha256=sha(a),**q.eval_cloud_on_cras_groups(a,groups))
    (O/(m+'_score.json')).write_text(json.dumps(score,indent=2))
    env=dict(vars(x),pts_method=a,full_input=p,method_name=m,gt_v=gt_v,gt_f=gf,gt_surf_pts=surf,
             obs_mask=mask,gt_w_len=length,gt_w_area=areas,gt_s_area=slab,gt_instances=inst)
    exec('if True:\n'+pre,env)
    raw=env['raw_insts']
    for tag,mod in [('legacy',legacy),('current',current)]:
        out=O/('cras_'+tag);out.mkdir(exist_ok=True)
        def capture(a,**kw):
            w,stats=mod.merge_shared_walls(a,**kw)
            env['stats']=stats
            return w,stats
        env.update(out_dir=out,merge_shared_walls=capture,raw_insts=copy.deepcopy(raw))
        exec('if True:\n'+post,env)
        row=env['row'];row.pop('recon_time_s')
        r=np.array([i['center'][:2] for i in inst if i['ifc_class']=='IfcWall'])
        b=np.array([.5*(i['verts'].min(0)+i['verts'].max(0))[:2] for i in env['merged_all'] if i['ifc_class']=='IfcWall'])
        cost=np.linalg.norm(r[:,None,:]-b[None,:,:],axis=2)
        i,j=linear_sum_assignment(cost)
        assert int((cost[i,j]<=.80).sum())==row['wall_tp'] and len(b)==row['wall_pred']
        row.update(tag=tag,seed=42,input_sha256=sha(a),wall_sum=env['pred_w_len'],gt_sum=length,merger=env['stats'],center_assignment=[[int(u),int(v),float(cost[u,v]),bool(cost[u,v]<=.80)] for u,v in zip(i,j)],grid_origin=p.min(0)[:2].tolist(),grid_shape=[env['nx'],env['ny']])
        (out/(m+'.json')).write_text(json.dumps(row,indent=1))
        print(stamp(),m,tag,row['express_errors'])
print(stamp(),'DONE')
