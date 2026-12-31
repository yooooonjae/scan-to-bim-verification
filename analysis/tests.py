"""Unit and randomized checks on geometry and flow, independent of IFC files."""
from axes import Axis,replace,bins
from flow import audit
import numpy as np
from itertools import product
from scipy.optimize import linprog
def axis(x=0,y=0,length=4000,z=0,dx=1,dy=0):
    return Axis(np.array([x,y],dtype=float),np.array([dx,dy],dtype=float),length,z,z+3,'example')
a=axis()
assert audit([a],[a])[0]['M']==4000
assert audit([a],[axis(dx=-1)])[0]['M']==4000
assert audit([a],list(a.split()))[0]['gross']==0
assert audit([a],[a,a])[0]['X']==4000
assert audit([a],[axis(y=.15)])[0]['M']==4000
assert audit([a],[axis(y=.151)])[0]['M']==0
assert audit([a],[axis(z=2)])[0]['M']==0
assert audit([a],[axis(z=1.5)])[0]['M']==4000
assert audit([a],[axis(dx=0,dy=1)])[0]['M']==0
assert audit([a,axis(y=1)],[a,a])[0]['H']==4000
# Build 100 small independent transport LPs on horizontal single-bin wall fragments.
for seed in range(100):
    rand=np.random.default_rng(seed)
    def sample():
        return [axis(*rand.uniform(-.17,.17,size=2),length=int(rand.integers(1,101))) for _ in range(rand.integers(1,8))]
    u,v=sample(),sample()
    links=[(i,j) for i,t in enumerate(u) for j,w in enumerate(v) if np.linalg.norm(t.center-w.center)<=.15]
    if links:
        A=np.zeros((len(u+v),len(links)))
        for col,(i,j) in enumerate(links):A[i,col]=A[len(u)+j,col]=1
        solution=linprog(-np.ones(len(links)),A_ub=A,b_ub=[x.length for x in u+v],method='highs')
        assert solution.success
        expected=-solution.fun
    else: expected=0
    assert abs(audit(u,v)[0]['M']-expected)<1.e-6
print('10 geometry cases and 100 independent LP checks passed')

from intervals import compare,compare_reversed,endpoints,restricted,summarize
from scipy.optimize import linprog
q,d,x=compare([a,a],[a])
assert all(r['lower']==0 and r['upper']==4000 and r['shared']==4000 for r in d)
assert summarize(d)['shared']==4000 and summarize(x)['shared']==0
q,d,x=compare([a],[axis(y=.151)])
assert d[0]['lower']==d[0]['upper']==x[0]['lower']==4000
# Random bipartite networks with arbitrary positive integer bin lengths and multi-bin walls.
solves=0
for seed in range(200):
    rng=np.random.default_rng(seed)
    m,n=map(int,rng.integers(2,11,size=2))
    cap=rng.integers(1,101,size=m+n)
    owners=[np.unique(rng.integers(0,k,size=k),return_inverse=True)[1] for k in (m,n)]
    edges=rng.random((m,n))<rng.uniform(.05,.85)
    edges[0,0]=True
    i,j=np.nonzero(edges)
    A=np.zeros((m+n,len(i)))
    A[i,np.arange(len(i))]=1
    A[j+m,np.arange(len(i))]=1
    obj=np.ones(len(i))
    sol=linprog(-obj,A_ub=A,b_ub=cap,method='highs')
    assert sol.success
    M=round(-sol.fun)
    assert M==restricted(cap[:m],cap[m:],i,j)
    for own,start,stop,r,p,u,v in [(owners[0],0,m,i,j,cap[:m],cap[m:]),(owners[1],m,m+n,j,i,cap[m:],cap[:m])]:
        used=np.bincount(own,weights=(A@sol.x)[start:stop])
        length=np.bincount(own,weights=u)
        z=endpoints(u,v,own,r,p,np.rint(length-used).astype(int))
        summarize(z)
        for w,row in enumerate(z):
            objw=A[start:stop][own==w].sum(axis=0)
            for direction,k in ((1,'upper'),(-1,'lower')):
                opt=linprog(direction*objw,A_ub=A,b_ub=cap,A_eq=[obj],b_eq=[M],method='highs')
                assert opt.success and abs(length[w]-direction*opt.fun-row[k])<1.e-6
                solves+=1
print('200 independent networks, %d LP endpoint checks and redundant/no-edge cases passed'%solves)
