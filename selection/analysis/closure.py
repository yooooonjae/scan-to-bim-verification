"""Check list optima with a second formulation combining selection and a cut."""
import numpy as np
from scipy.optimize import LinearConstraint,Bounds,milp
from scipy.sparse import coo_matrix
from budget import network
from study import get,save,Path,sys,SITES

def cut(net,k):
    u,v,i,r,p=net
    W=int(i.max())+1
    m,n=len(u),len(v)
    # Columns: wall selector z, candidate bin y, opposite bin t.
    # y_j <= z_owner(j), y_r <= t_p for every compatible pair r,p.
    # Minimize the negative cut deficiency with exactly k selected walls.
    rows=np.arange(m+len(r))
    a=np.r_[W+np.arange(m),W+r]
    b=np.r_[i,W+m+p]
    A=coo_matrix((np.r_[np.ones(len(rows)),-np.ones(len(rows)),np.ones(W)],
                  (np.r_[rows,rows,np.full(W,len(rows))],np.r_[a,b,np.arange(W)])),
                  shape=(len(rows)+1,W+m+n)).tocsr()
    lim=np.r_[np.zeros(len(rows)),k]
    lo=np.r_[np.full(len(rows),-np.inf),k]
    ans=milp(np.r_[np.zeros(W),-u,v],integrality=np.r_[np.ones(W),np.zeros(m+n)],
             bounds=Bounds(0.,1.),constraints=LinearConstraint(A,lo,lim),
             options={'mip_rel_gap':0.,'time_limit':100})
    assert ans.success and abs(ans.fun-ans.mip_dual_bound)<1e-4,ans.message
    assert abs(ans.fun-round(ans.fun))<1e-4
    return round(-ans.fun),int(ans.mip_node_count)

if __name__=='__main__':
    from verify import read
    base,patch,band,out=map(Path,sys.argv[1:])
    rows=[]
    B=read('budgets')
    for site in SITES:
        a=get(base/site/'ref.ifc',site,'R',[])
        for name,root in [('E',base),('C',base),('B',band),('P',patch)]:
            b=get(root/site/(name+'.ifc'),site,name,[])
            g=network(b,a)
            for record in B:
                if (record['site'],record['model'],record['rule'],record['budget'])!=(site,name,'joint','ten'):continue
                k=record['k']
                value,nodes=cut(g,k)
                assert value==record['floor']
                rows.append(dict(site=site,model=name,k=k,floor=value,nodes=nodes))
                print(site,name,k,value,nodes,flush=True)
                save(out/'cut.csv',rows)
    assert len(rows)==24
