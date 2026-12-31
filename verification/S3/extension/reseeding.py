"""Independent plane seeds 0,1,2 in each previous factorial case, all 32 switches per seed."""
from factorial import *
import candidates
def create(site,seed):
    out=Path('work')/site/str(seed);out.mkdir(parents=True,exist_ok=True)
    path=out/'raw.pkl'
    if seed==42:return Path('work/'+site+'.pkl')
    src=inspect.getsource(candidates.run)
    assert src.count('seed=42')==1
    scope=dict(vars(candidates),rng=seed,destination=path)
    src=src.replace('seed=42','seed=rng').replace("if name=='TUB1':","if rng==42 and name=='TUB1':").replace("Path('work/'+name+'.pkl')","destination")
    exec(src,scope);scope['run'](site)
    return path
def factors(site,seed):
    path=Path('work')/site/str(seed)
    raw=pickle.loads((path/'raw.pkl').read_bytes())
    gt=ref(site);total=sum(map(span,gt))
    cache={};rows=[];details={}
    for bits in [''.join(x) for x in product('01',repeat=5)]:
        merged=make(bits)(deepcopy(raw))[0]
        if bits in ('00000','11111'):
            lib=e if bits=='00000' else c
            assert fingerprint(merged)==fingerprint(lib.merge_shared_walls(deepcopy(raw))[0])
        w=[o for o in merged if o['ifc_class']=='IfcWall']
        digest=fingerprint(w)
        if digest not in cache:
            file=path/(bits+'.ifc')
            assert export_building_ifc4(w,site+'_'+bits,file)['schema_validation_issues']==0
            pr=load(file);assert len(pr)==len(w)
            spans=list(map(span,pr));pairs,positive=assignment(gt,pr)
            cache[digest]=dict(file=bits,n=len(w),ref_n=len(gt),tp=len(pairs),instance=200*len(pairs)/(len(gt)+len(w)),m=sum(spans),ref_m=total,error=100*abs(sum(spans)/total-1))
            details[bits]=dict(spans=spans,pairs=pairs,positive=positive,reload=fingerprint(pr))
        rows.append(dict(site=site,seed=seed,bits=bits,**cache[digest]))
    dump(f'extension/{site}_s{seed}.csv',rows)
    Path(f'extension/{site}_s{seed}.json').write_text(json.dumps(dict(candidate=fingerprint(raw),outputs=details)))
    print('complete',site,seed,len(cache),flush=True)
if __name__=='__main__':
    site=sys.argv[1]
    for k in (0,1,2):
        create(site,k)
        factors(site,k)
