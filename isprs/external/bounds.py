"""Secondary view of survey and model extents. The scores and inclusion rules are unchanged."""
from score import load,refclasses,predclasses
from prepare import paths,sites,np,json,sys
def measure(i):
    _,f,d=paths(i)
    def bounds(p):
        walls,_=load(p,('IfcWall',))
        return np.array([w['bbox_min'] for w in walls]),np.array([w['bbox_max'] for w in walls])
    l,h=bounds(f)
    lo=l.min(0)-.15;hi=h.max(0)+.15
    pts=np.load(d/'vox.npy',mmap_mode='r')
    n=0
    for k in range(0,len(pts),200000):
        p=pts[k:k+200000].astype(float)
        n+=int(((p<lo)|(p>hi)).any(1).sum())
    a=json.loads((d/'evaluation.json').read_text())
    out=dict(site=sites[i-1],voxels=len(pts),outside=n)
    from score import span
    for t in 'EC':
        p=d/(t+'.ifc');walls,_=load(p,('IfcWall',))
        u=[j for j,w in enumerate(walls) if np.any((w['bbox_min']>hi)|(w['bbox_max']<lo))]
        assert all(not set(u).intersection(j for _,j in a[t][s]['pairs']) for s in ['10','25','50'])
        out[t+'outside_n']=len(u);out[t+'outside_m']=sum(span(walls[j]) for j in u)
    (d/'bounds.json').write_text(json.dumps(out,indent=1)+'\n')
    print(out,flush=True)
if __name__=='__main__':
    for i in map(int,sys.argv[1:]):measure(i)
