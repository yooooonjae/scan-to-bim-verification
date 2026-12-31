"""Evaluate frozen review lists on graph residuals, changed radii and mesh distances."""
from time import perf_counter_ns
from study import Path,sys,np,SITES,get,compare,save,audit
from budget import network,minimum,plan,rank,intervals_for_list
from math import ceil

def min_distance(net,b,a,M):
    """A single maximum-credit solution minimizing the first spatial moment."""
    from scipy.sparse import coo_matrix
    from scipy.optimize import linprog
    from axes import bins
    u,v,owner,r,p=net
    cap=np.bincount(owner,weights=u).astype(int)
    if M==0: return cap
    cost=np.rint(1e6*np.linalg.norm(bins(b,100)[0][r]-bins(a,100)[0][p],axis=1))
    t=np.arange(len(r))
    A=coo_matrix((np.ones(2*len(t)),(np.r_[r,p+len(u)],np.r_[t,t])),
                 shape=(len(u)+len(v),len(r))).tocsr()
    sol=linprog(cost,A_ub=A,b_ub=np.r_[u,v],A_eq=np.ones((1,len(t))),b_eq=[M],method='highs-ds')
    assert sol.success,sol.message
    x=np.rint(sol.x).astype(int)
    assert max(abs(x-sol.x))<1e-5 and x.sum()==M and (x>=0).all() and (A@x<=np.r_[u,v]).all()
    return cap-np.bincount(owner[r],weights=x,minlength=len(cap)).astype(int)

def run(base,patch,band,mesh,out):
    data=[]
    for site in SITES:
        a=get(base/site/'ref.ifc',site,'R',[])
        for name,root in [('E',base),('C',base),('B',band),('P',patch)]:
            b=get(root/site/(name+'.ifc'),site,name,[])
            n=len(b)
            q,d,x=compare(a,b)
            rev,_,r,_,_=audit(a[::-1],b[::-1])
            _,_,_,_,near=audit(a,b)
            assert rev['X']==q['X']
            sizes={'ten':ceil(.1*n),'five':ceil(.05*n),'twenty':ceil(.2*n),'pair':min(2,n)}
            mx=max(i['size'] for i in x)
            print(site,name,'n',n,'maximum group',mx,flush=True)
            nets={rad:network(b,a,rad) for rad in (100,150,200)}
            g=nets[150]
            assert minimum(g,range(n))==q['X']
            start=perf_counter_ns()
            best,solves=plan(g,x,max(sizes.values()))
            elapsed=round((perf_counter_ns()-start)/1e6,4)
            metrics={key:np.array([z[key] for z in x]) for key in ('one','lower','upper','wall_mm')}
            metrics.update(reverse=r[::-1],near=near,distance=min_distance(g,b,a,q['M']))
            assert (metrics['distance']>=metrics['lower']).all() and (metrics['distance']<=metrics['upper']).all()
            with np.load(mesh/(site+'_'+name+'.npz')) as f:
                assert list(f['ids'])==[t.gid for t in b]
                vals=f['areas']
                replicate=f['replicate']
            total=vals.sum(0)
            for label,k in sizes.items():
                V,chosen=best[k]
                choices={tag:rank(v,k) for tag,v in metrics.items()}
                choices['joint']=chosen
                for tag,S in choices.items():
                    assert len(S)==len(set(S))==k
                    lo,hi=intervals_for_list(g,S,q['X'])
                    one=sum(x[i]['one'] for i in S)
                    assert lo<=one<=hi and lo<=V and (tag!='joint' or lo==V)
                    support=vals[list(S)].sum(0)
                    row=dict(site=site,model=name,rule=tag,budget=label,k=k,n=n,largest=mx,
                             X=q['X'],floor=lo,ceiling=hi,one=one,matched_slots=len(set(S)&set(chosen)),
                             additive=sum(x[i]['lower'] for i in S),extra_solves=solves,
                             radius100=minimum(nets[100],S),radius200=minimum(nets[200],S))
                    for j,idx in enumerate(['all','50','100','200']):
                        row['surface_'+idx]=round(support[j],7)
                        row['total_'+idx]=round(total[j],7)
                    row['replicate']=round(replicate[list(S),2].sum(),7)
                    data.append(row)
            save(out/'budgets.csv',data)
            print('subset solves',solves,'time ms',elapsed,flush=True)
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
