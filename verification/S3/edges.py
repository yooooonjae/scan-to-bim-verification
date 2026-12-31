"""Sensitivity of edge incidence to rounding only. No repairs, no imputed volume."""
from common import *
def edges(obj,digits):
    v=obj['verts'] if digits is None else np.round(obj['verts'],digits)
    u,i=np.unique(v,axis=0,return_inverse=True)
    f=i.reshape(-1)[obj['faces']]
    edges=np.vstack([f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]])
    degenerate=int(np.sum(edges[:,0]==edges[:,1]))
    _,counts=np.unique(np.sort(edges,axis=1),axis=0,return_counts=True)
    return int(np.sum(counts==1)),int(np.sum(counts>2)),degenerate
out=[]
for site in ['CRAS','TUB1','TUB2','Fire-Brigade','UVigo','UoM','GM']:
    for tag in 'REC':
        pr=ref(site) if tag=='R' else load('inputs/'+site+'/'+tag+'.ifc')
        for d in [None,6,4]:
            x=np.array([edges(o,d) for o in pr])
            out.append(dict(site=site,model=tag,grid=['exact','1um','0.1mm'][[None,6,4].index(d)],n=len(pr),open=int((x[:,0]>0).sum()),over=int((x[:,1]>0).sum()),collapsed=int((x[:,2]>0).sum()),any_failure=int((x.sum(1)>0).sum())))
    print(site,flush=True)
dump('addition/edge_checks.csv',out)
