"""Deliberate duplicate injection into otherwise reference-derived geometry."""
from common import *
from quantities import measures
import math
sys.path.insert(0,'work/S1/comparison')
from measure import get,soup
def signature(o):
    # Unordered triangle multiset in world coordinates, invariant to indexing and winding.
    v=np.round(o['verts'],6);v[v==0.]=0.
    return tuple(sorted(tuple(sorted(tuple(v[i]) for i in face)) for face in o['faces']))
def audit(pr):
    seen=set();first=[]
    for i,o in enumerate(pr):
        key=signature(o)
        if key not in seen:first.append(i)
        seen.add(key)
    return first
def run(site):
    g=ref(site)
    assert len(audit(g))==len(g)
    source=[dict(name=f'Wall_{i}',ifc_class='IfcWall',verts=w['verts'],faces=w['faces']) for i,w in enumerate(g)]
    rows=[];out={}
    for n in (0,math.ceil(.10*len(g)),math.ceil(.25*len(g))):
        dest=Path('work')/site/f'control{n}.ifc'
        ids=sorted(range(len(g)),key=lambda i:(-span(g[i]),i))[:n]
        copies=[dict(source[i],name=f'Extra_{i}') for i in ids]
        assert not export_building_ifc4(source+copies,site+'_copy',dest)['schema_validation_issues']
        pr=load(dest)
        first=audit(pr)
        assert first==list(range(len(g)))
        if n==0:base=[signature(o) for o in pr]
        assert [signature(pr[i]) for i in first]==base
        v=[measures(o)[2] for o in pr]
        assert all(v)
        a,b,c,d=get(soup(pr),soup(g),42)
        pairs,ov=assignment(g,pr)
        gm=sum(map(span,g));m=sum(map(span,pr))
        V=sum(v);G=sum(measures(o)[2] for o in g)
        row=dict(site=site,extra=n,flagged=len(pr)-len(first),ref_n=len(g),tp=len(pairs),wall=200*a*c/(a*d+b*c),instance=200*len(pairs)/(len(g)+len(pr)),ref_m=gm,m=m,error=100*abs(m/gm-1),ref_v=G,v=V,volume_error=100*abs(V/G-1))
        print(row,flush=True);rows.append(row)
        out[str(n)]=dict(ids=ids,pairs=pairs,positive=ov,counts=[a,b,c,d],spans=list(map(span,pr)),volumes=v)
    dump('extension/'+site+'_control.csv',rows)
    Path('extension/'+site+'_control.json').write_text(json.dumps(out))
if __name__=='__main__':
    for site in ['TUB1','CRAS']:run(site)
    rows=[]
    for site in ['CRAS','TUB1','TUB2','Fire-Brigade','UVigo','UoM','GM']:
        for tag in 'EC':
            p=load(Path('inputs')/site/(tag+'.ifc'))
            rows.append(dict(site=site,model=tag,n=len(p),flagged=len(p)-len(audit(p))))
    dump('extension/flagged.csv',rows)
