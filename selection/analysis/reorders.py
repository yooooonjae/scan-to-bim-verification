"""Coordinate-free aggregate summaries. Reorder whole walls, preserving bin order inside each wall."""
from study import SITES,save,get,compare,audit,np,sys,Path
def run(base,patch,band,out):
    rows=[]
    cases=[]
    profile=np.zeros((4,3001),dtype=int)
    for site in SITES[:5]:
        a=get(base/site/'ref.ifc',site,'R',[])
        for m,root in [('E',base),('C',base),('B',band),('P',patch)]:
            b=get(root/site/(m+'.ifc'),site,m,[])
            q,d,x=compare(a,b)
            for tag,z in [('ref',d),('pred',x)]:
                for g in {r['group'] for r in z if r['shared']>0}:
                    group=[r for r in z if r['group']==g]
                    if len(group)==2:
                        cases.append((group[0]['shared'],site,m,tag,group))
            sets=[[np.array([r['one'] for r in arr])] for arr in (d,x)]
            for seed in range(-1,20):
                rng=np.random.default_rng(max(seed,0))
                i,j=[rng.permutation(len(ar)) if seed>=0 else np.arange(len(ar))[::-1] for ar in (a,b)]
                qr,dr,xr,_,_=audit([a[k] for k in i],[b[k] for k in j])
                assert qr['M']==q['M']
                for outputs,inds,arr in zip(sets,(i,j),(dr,xr)): outputs.append(arr[np.argsort(inds)])
            for tag,z,s in zip(('ref','pred'),(d,x),sets):
                L=np.array([r['lower'] for r in z])
                U=np.array([r['upper'] for r in z])
                samples=np.array(s)
                assert np.all(L<=samples) and np.all(samples<=U)
                if tag=='pred':
                    for k,vals in enumerate((L,U,samples.min(0),samples.max(0))):
                        profile[k]+=len(vals)-np.searchsorted(np.sort(vals),np.arange(3001),side='right')
                for tau in (0,100,500,1000):
                    rows.append(dict(site=site,model=m,side=tag,tau=tau,
                       always=int((L>tau).sum()),sometimes=int(((L<=tau)&(U>tau)).sum()),
                       one=int((s[0]>tau).sum()),optional=int(((s[0]>tau)&(L<=tau)).sum()),
                       flip_two=int(((s[0]>tau)!=(s[1]>tau)).sum()),
                       flip_all=int(((samples.min(0)<=tau)&(samples.max(0)>tau)).sum()),
                       unequal=int((samples.min(0)!=samples.max(0)).sum()),
                       full_range=int(((samples.min(0)==L)&(samples.max(0)==U)&(L<U)).sum())))
        print(site,flush=True)
    save(out/'profile.csv',[dict(tau=i,always=v[0],possible=v[1],sample_min_count=v[2],sample_max_count=v[3]) for i,v in enumerate(profile.T)])
    examples=[]
    for tag in ('ref','pred'):
        _,site,m,side,g=max((c for c in cases if c[3]==tag),key=lambda x:x[0])
        for code,row in zip('AB',g):
            examples.append(dict(site=site,model=m,side=side,code=code,**{k:row[k] for k in ('lower','one','upper','group_mm','shared')}))
    save(out/'pairs.csv',examples)
    save(out/'reorders.csv',rows)
if __name__=='__main__': run(*map(Path,sys.argv[1:]))
