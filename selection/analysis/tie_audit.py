"""Explore alternative *optimal* wall lists by a second objective on the cut model."""
from pathlib import Path
from scipy.sparse import coo_matrix
from scipy.optimize import milp, Bounds, LinearConstraint
import numpy as np
from study import get,save,sys
from budget import plan,network,minimum
from intervals import compare
from verify import read

def alternate(net,k,goal,cost):
    u,v,i,r,p=net
    w,m,n=int(i.max())+1,len(u),len(v)
    # y<=z, y<=t, exactly k walls, cut deficiency >= verified optimum
    t=np.arange(m+len(r))
    a=np.r_[w+np.arange(m),w+r]
    b=np.r_[i,w+m+p]
    A=coo_matrix((np.r_[np.ones(len(t)),-np.ones(len(t)),np.ones(w),u,-v],
                  (np.r_[t,t,np.full(w,len(t)),np.full(m+n,len(t)+1)],
                   np.r_[a,b,np.arange(w+m+n)])),
                  shape=(len(t)+2,w+m+n)).tocsr()
    upper=np.r_[np.zeros(len(t)),k,np.inf]
    lower=np.r_[np.full(len(t),-np.inf),k,goal]
    opt=milp(np.r_[cost,np.zeros(m+n)],integrality=np.r_[np.ones(w),np.zeros(m+n)],
             bounds=Bounds(0.,1.),constraints=LinearConstraint(A,lower,upper),
             options={'mip_rel_gap':0.,'time_limit':120})
    assert opt.success, opt.message
    sel=tuple(int(j) for j in np.flatnonzero(opt.x[:w]>.5))
    assert len(sel)==k and minimum(net,sel)==goal
    assert abs(opt.fun-opt.mip_dual_bound)<1e-5 and abs(sum(cost[j] for j in sel)-opt.fun)<1e-5
    return sel

def run(base,patch,band,out):
    B=read('budgets')
    rec=[]
    for site in ('TUB1','Fire-Brigade','UVigo','UoM','GM'):
        a=get(base/site/'ref.ifc',site,'R',[])
        for name,root in [('E',base),('C',base),('B',band),('P',patch)]:
            path=root/site/(name+'.ifc')
            b=get(path,site,name,[])
            prior=next(t for t in B if (t['site'],t['model'],t['budget'],t['rule'])==(site,name,'ten','joint'))
            g=network(b,a)
            k=prior['k']
            q,d,x=compare(a,b)
            v,S=plan(g,x,k)[0][k]
            assert v==prior['floor']
            alt=alternate(g,k,v,np.isin(np.arange(len(b)),S).astype(float))
            replaced=len(set(S)-set(alt))
            lo=hi=area=float(prior['surface_100'])
            if replaced:
                from mesh_check import areas,target
                ids,val=areas(path,target(base/site/'ref.ifc'))
                assert ids==[w.gid for w in b]
                cost=val[:,2]
                assert abs(area-cost[list(S)].sum())<1e-5
                lo,hi=[cost[list(alternate(g,k,v,sgn*cost))].sum() for sgn in (1,-1)]
            print(site,name,k,replaced,lo,area,hi,flush=True)
            rec.append(dict(site=site,model=name,k=k,floor=v,replaced=replaced,
                            area_min=round(lo,7),area=area,area_max=round(hi,7)))
            save(out/'ties.csv',rec)
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
