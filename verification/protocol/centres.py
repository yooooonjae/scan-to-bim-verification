"""Recheck centre diagnostics after export, using the same Euclidean assignment threshold."""
from pathlib import Path
import json, numpy as np
import ifcopenshell,ifcopenshell.geom as geom
from scipy.optimize import linear_sum_assignment
A=Path(__file__).resolve().parent;I=A/'inputs';O=A/'output';T=np.loadtxt(I/'cras_icp.txt')
def centres(p,ref=False):
    m=ifcopenshell.open(str(p));cfg=geom.settings();cfg.set(cfg.USE_WORLD_COORDS,True)
    rows=[]
    for e in m.by_type('IfcWall'):
        tri=geom.create_shape(cfg,e);v=np.array(tri.geometry.verts).reshape(-1,3)
        if ref:v=v@T[:3,:3].T+T[:3,3]
        rows.append((v.min(0)[:2]+v.max(0)[:2])/2)
    return np.array(rows)
g=centres(I/'craslabbim.ifc',True)
res=[]
for m in ['Original','Random','Fast','Light','Arch','Bisection','RD']:
    for tag in ['legacy','current']:
        folder=O if m in ['Bisection','RD'] else I
        p=centres(folder/('cras_'+tag)/('cras_ifc4_'+m.lower()+'.ifc'))
        cost=np.linalg.norm(g[:,None,:]-p[None,:,:],axis=2)
        i,j=linear_sum_assignment(cost)
        res.append(dict(method=m,tag=tag,cost_m=cost.tolist(),pairs=[[int(a),int(b)] for a,b in zip(i,j)],tp=int((cost[i,j]<=.8).sum())))
        print(m,tag,len(p),res[-1]['tp'])
(O/'centres.jsonl').write_text(''.join(json.dumps(a)+'\n' for a in res))
