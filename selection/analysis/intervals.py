"""Exact marginal residual intervals for either side of a wall matching network."""
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_flow, connected_components
from flow import audit, neighbours
from axes import bins

def restricted(u,v,r,p):
    """Only active bin endpoints need graph nodes."""
    if not len(r): return 0
    a,i=np.unique(r,return_inverse=True)
    b,j=np.unique(p,return_inverse=True)
    m,n=len(a),len(b)
    s=m+n
    t=s+1
    row=np.r_[np.full(m,s),i,np.arange(m,s)]
    col=np.r_[np.arange(m),j+m,np.full(n,t)]
    values=np.r_[u[a],np.minimum(u[r],v[p]),v[b]]
    g=csr_matrix((values,(row,col)),shape=(t+1,t+1),dtype=np.int32)
    return int(maximum_flow(g,s,t,method='dinic').flow_value)

def endpoints(u,v,owner,r,p,assigned):
    """Parallel graph components: wall indices on the left, opposite bins on the right."""
    n=len(assigned)
    cap=np.bincount(owner,weights=u).astype(np.int64)
    w=owner[r]
    graph=csr_matrix((np.ones(len(w),dtype=np.int32),(w,p+n)),shape=(n+len(v),)*2)
    _,labels=connected_components(graph,directed=False)
    ids=labels[:n]
    groups={}
    links={}
    for i,c in enumerate(ids): groups.setdefault(c,[]).append(i)
    for k,c in enumerate(ids[w]): links.setdefault(c,[]).append(k)
    out=[None]*n
    for c,g in groups.items():
        total=int(assigned[g].sum())
        length=int(cap[g].sum())
        match=length-total
        if len(g)==1 or total==0 or match==0:
            ranges=[(int(assigned[i]),)*2 for i in g]
        else:
            edges=np.asarray(links[c])
            a,b,k=r[edges],p[edges],w[edges]
            ranges=[]
            for i in g:
                take=k==i
                F=restricted(u,v,a[take],b[take])
                Fc=restricted(u,v,a[~take],b[~take])
                ranges.append((int(cap[i])-F,int(cap[i])-match+Fc))
        shared=total-sum(z[0] for z in ranges)
        assert shared>=0
        for i,(lower,upper) in zip(g,ranges):
            assert 0<=lower<=assigned[i]<=upper<=min(total,cap[i])
            out[i]=dict(index=i,group=g[0],size=len(g),wall_mm=int(cap[i]),
                        lower=lower,one=int(assigned[i]),upper=upper,
                        group_mm=total,shared=shared)
    return out

def compare(ref,test,radius=150,step=100,angle=10):
    if not ref or not test or step<1 or radius<0 or not 0<=angle<=90:
        raise ValueError('Invalid data or matching parameters')
    q,D,X,_,_=audit(ref,test,radius,step,angle)
    x,d,l,h,u,i=bins(ref,step)
    y,e,b,t,v,j=bins(test,step)
    r,p=neighbours(x,y,radius)
    ok=(np.abs(np.sum(d[r]*e[p],axis=1))+1.e-12>=np.cos(np.deg2rad(angle)))
    ok&=np.minimum(h[r],t[p])-np.maximum(l[r],b[p])+1.e-12>=.5*np.minimum(h[r]-l[r],t[p]-b[p])
    r,p=r[ok],p[ok]
    q.pop('H_near')
    q['pooled']=min(q['R'],q['P'])-min(q['R']-q['D_near'],q['P']-q['X_near'])
    return q,endpoints(u,v,i,r,p,D),endpoints(v,u,j,p,r,X)

def summarize(rows):
    groups=[a for a in rows if a['index']==a['group']]
    t=sum(a['one'] for a in rows)
    b=sum(a['lower'] for a in rows)
    assert t==sum(a['group_mm'] for a in groups)
    assert t-b==sum(a['shared'] for a in groups)
    return dict(walls=len(rows),variable=sum(a['upper']>a['lower'] for a in rows),
                switch=sum(a['upper']>0==a['lower'] for a in rows),
                forced=sum(a['lower']>0 for a in rows),positive=sum(a['one']>0 for a in rows),
                optional=sum(a['one']>0==a['lower'] for a in rows),
                residual=t,individual=b,shared=t-b,groups=len(groups),
                contested=sum(a['shared']>0 for a in groups),
                largest=max(a['upper']-a['lower'] for a in rows))

def compare_reversed(rows,alt):
    for a,b in zip(rows,alt[::-1],strict=True):
        for key in ('lower','upper','group_mm','size','shared','wall_mm'):
            assert a[key]==b[key],(key,a,b)
    return dict(changed=sum(a['one']!=b['one'] for a,b in zip(rows,alt[::-1])),
                flips=sum((a['one']>0)!=(b['one']>0) for a,b in zip(rows,alt[::-1])))

if __name__=='__main__':
    from axes import read_axes
    from pathlib import Path
    import csv,json,argparse
    parser=argparse.ArgumentParser(description='Compare two co-registered IFCs. All output lengths in mm.')
    parser.add_argument('reference')
    parser.add_argument('candidate')
    parser.add_argument('out',type=Path)
    parser.add_argument('--radius',type=int,default=150)
    parser.add_argument('--step',type=int,default=100)
    parser.add_argument('--angle',type=float,default=10)
    args=parser.parse_args()
    a,ea,ha=read_axes(args.reference)
    b,eb,hb=read_axes(args.candidate)
    if ea or eb: raise SystemExit('Excluded walls: '+str([ea,eb]))
    q,r,p=compare(a,b,args.radius,args.step,args.angle)
    args.out.mkdir(parents=True,exist_ok=False)
    for tag,rows,axes in [('reference',r,a),('candidate',p,b)]:
        q[tag]=summarize(rows)
        with (args.out/(tag+'.csv')).open('w',newline='') as stream:
            writer=csv.DictWriter(stream,fieldnames=['GlobalId',*rows[0]])
            writer.writeheader()
            for ax,row in zip(axes,rows): writer.writerow(dict(GlobalId=ax.gid,**row))
    q.update(radius=args.radius,step=args.step,angle=args.angle,sha256=[ha,hb])
    (args.out/'summary.json').write_text(json.dumps(q,indent=2)+'\n')
    print(json.dumps(q,indent=2))
