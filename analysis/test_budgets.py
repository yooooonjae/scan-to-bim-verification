"""Independent LP oracles for all lists, including optima tied by file position."""
import numpy as np
from itertools import combinations
from scipy.optimize import linprog
from intervals import endpoints
from budget import plan, intervals_for_list

def check(seed):
    rng=np.random.default_rng(seed)
    n=int(rng.integers(2,8))
    m=n+int(rng.integers(0,5))
    p=int(rng.integers(1,10))
    owner=rng.permutation(np.r_[np.arange(n),rng.integers(n,size=m-n)])
    u,v=rng.integers(1,101,m),rng.integers(1,101,p)
    adj=rng.random((m,p))<rng.uniform(.03,.78)
    adj[0,0]=True
    r,s=np.nonzero(adj)
    A=np.vstack([np.eye(m)[r].T,np.eye(p)[s].T])
    b=np.r_[u,v]
    ones=np.ones(len(s))
    res=linprog(-ones,A_ub=A,b_ub=b)
    assert res.success
    M=round(-res.fun)
    cap=np.bincount(owner,weights=u)
    credit=np.bincount(owner[r],weights=res.x,minlength=n)
    rows=endpoints(u,v,owner,r,s,np.rint(cap-credit).astype(int))
    graph=(u,v,owner,r,s)
    oracle={}
    count=0
    for k in range(n+1):
        vals=[]
        for sel in combinations(range(n),k):
            count+=1
            c=np.isin(owner[r],sel).astype(float)
            bounds=[]
            for sign in [-1,1]:
                sol=linprog(sign*c,A_ub=A,b_ub=b,A_eq=ones[None,:],b_eq=[M])
                assert sol.success
                val=sum(cap[j] for j in sel)-sign*sol.fun
                assert abs(val-round(val))<1e-6
                bounds.append(round(val))
            assert tuple(bounds)==intervals_for_list(graph,sel,int(sum(u))-M)
            vals.append((-bounds[0],sel))
        neg,sel=min(vals)
        oracle[k]=(-neg,sel)
    from screen import screen
    for k in range(n+1):
        chosen,test=screen(graph,rows,k)
        assert test['greedy']<=oracle[k][0]<=test['upper']
        if test['certified']:
            assert test['greedy']==oracle[k][0]
    for cutoff in (1,8):
        actual,_=plan(graph,rows,n,cutoff)
        assert oracle==actual,(seed,actual,oracle)
        capk=seed%(n+1)
        assert {i:oracle[i] for i in range(capk+1)}==plan(graph,rows,capk,cutoff)[0]
    return count

if __name__=='__main__':
    if not __debug__: raise SystemExit('Run without -O')
    g=tuple(np.array(a) for a in ([4000,4000,3000],[4000],[0,1,2],[0,1],[0,0]))
    rows=endpoints(*g,np.array([0,4000,3000]))
    assert plan(g,rows,2)[0]=={0:(0,()),1:(3000,(2,)),2:(4000,(0,1))}
    assert intervals_for_list(g,(1,2),7000)==(3000,7000)
    print('Example and 100 LP networks passed:',sum(check(seed) for seed in range(100)),'subsets')
