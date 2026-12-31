"""Maximum compatible length subject to both sets of available spans."""
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_flow
from scipy.spatial import cKDTree
import numpy as np
from axes import bins

def audit(reference, predicted, radius=150, step=100, angle=10):
    x,d,l,h,u,i=bins(reference,step)
    y,e,b,t,v,j=bins(predicted,step)
    r,p=neighbours(x,y,radius)
    ok=(np.abs(np.sum(d[r]*e[p],axis=1))+1.e-12>=np.cos(np.deg2rad(angle)))
    ok&=np.minimum(h[r],t[p])-np.maximum(l[r],b[p])+1.e-12>=.5*np.minimum(h[r]-l[r],t[p]-b[p])
    r,p=r[ok],p[ok]
    nr,npred=len(u),len(v)
    src=nr+npred
    sink=src+1
    row=np.r_[np.full(nr,src),r,np.arange(nr,src)]
    col=np.r_[np.arange(nr),p+nr,np.full(npred,sink)]
    capacities=np.r_[u,np.minimum(u[r],v[p]),v]
    g=csr_matrix((capacities,(row,col)),shape=(sink+1,sink+1),dtype=np.int32)
    answer=maximum_flow(g,src,sink,method="dinic")
    m=int(answer.flow_value)
    used_r=answer.flow.getrow(src).toarray().ravel()[:nr]
    used_p=-answer.flow.getrow(sink).toarray().ravel()[nr:src]
    assert (used_r>=0).all() and (used_r<=u).all() and (used_p>=0).all() and (used_p<=v).all()
    assert used_r.sum()==used_p.sum()==m
    deficit=np.bincount(i,weights=u-used_r).astype(int)
    excess=np.bincount(j,weights=v-used_p).astype(int)
    missed=np.bincount(i,weights=u*(np.bincount(r,minlength=nr)==0)).astype(int)
    extra=np.bincount(j,weights=v*(np.bincount(p,minlength=npred)==0)).astype(int)
    R,P=int(sum(u)),int(sum(v))
    D,X=int(deficit.sum()),int(excess.sum())
    assert D==R-m and X==P-m and D+X==abs(R-P)+2*min(D,X)
    assert (deficit>=missed).all() and (excess>=extra).all()
    result=dict(R=R,P=P,M=m,D=D,X=X,H=min(D,X),net=abs(R-P),gross=D+X,
                D_near=int(missed.sum()),X_near=int(extra.sum()),H_near=min(missed.sum(),extra.sum()))
    return result,deficit,excess,missed,extra

def neighbours(x,y,radius):
    # COO indices preserve exact coincidences (distance zero).
    near=cKDTree(x).sparse_distance_matrix(cKDTree(y),radius/1000+1.e-10,output_type="coo_matrix")
    return near.row,near.col
