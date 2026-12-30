"""Recombine geometric tests on archived S1 code. Run only with the pinned S1 copy and self-generated candidate caches."""
from common import *
from candidates import fingerprint
from spatial_ai import phase24_bim_object_merger as c
import merger_557f029 as e
from itertools import product
from copy import deepcopy
import pickle,datetime
assert shafile(e.__file__)=='2492254e23bc95f4d3a89a72b13ee9bff855eea80b55ca8d5dfa1affc35aba4f'
assert shafile(c.__file__)=='0e232920e65b1d87aef7089d49a3047f8e01ce955dc7f169b6f6076b2fb7437e'
def lines(m,a,b):return ''.join(Path(m.__file__).read_text().splitlines(True)[a-1:b])
def make(bits):
    offset,tangent,group,opening,shape=map(int,bits)
    # All hybrid cells use the C floating-point tolerances. Test both endpoints separately.
    pair=lines(c,172,194)
    if not tangent:pair+='    t_avg=fi["t_xy"]\n'
    pair+=lines(c,195,211)
    if offset:pair+=lines(c,212,231)
    else:pair+='    off_diff=abs(fi["offset"]-(1 if dot>=0 else -1)*fj["offset"])\n'
    pair+=lines(c,232,237)
    if opening:pair+=lines(c,238,256)
    pair+=lines(c,257,258)
    merger=lines(c,260,293)
    if group:merger+=lines(c,294,309)
    else:merger+="""
    from scipy.sparse.csgraph import connected_components
    n,labels=connected_components(compat,directed=False)
    group_list=[np.where(labels==k)[0].tolist() for k in range(n)]
    group_list.sort(key=lambda g:g[0])
"""
    if shape:merger+=lines(c,310,388)
    else:
        old=inspect.getsource(e.merge_shared_walls)
        merger+=old[old.index('    merged_walls:'):].replace('enumerate(groups.values())','enumerate(group_list)')
    ns=dict(vars(c))
    if not shape:ns['_polygon_to_extruded_mesh_3d']=e._polygon_to_extruded_mesh_3d
    exec('from __future__ import annotations\n'+pair+merger,ns)
    return ns['merge_shared_walls']
def run(site):
    raw=pickle.loads(Path('work/'+site+'.pkl').read_bytes())
    candidate=fingerprint(raw)
    gt=ref(site); refm=sum(map(span,gt))
    out=Path('work')/site;out.mkdir(exist_ok=True)
    seen={};rows=[];checks={};data={}
    anchors={'00000':('E',e),'11111':('C',c)}
    for bits in list(anchors)+[''.join(x) for x in product('01',repeat=5) if ''.join(x) not in anchors]:
        merged,_=make(bits)(deepcopy(raw))
        walls=[i for i in merged if i['ifc_class']=='IfcWall']
        key=fingerprint(walls)
        if bits in anchors:
            tag,lib=anchors[bits]
            original=lib.merge_shared_walls(deepcopy(raw))[0]
            assert fingerprint(original)==fingerprint(merged)
        if key not in seen:
            # Only walls enter these metrics. Slab unification does not mutate walls.
            path=out/(bits+'.ifc')
            res=export_building_ifc4(walls,site+'_'+bits,path)
            assert res['schema_validation_issues']==0
            pr=load(path)
            assert len(walls)==len(pr)
            if bits in anchors:
                stored=load(Path('inputs')/site/(tag+'.ifc'))
                print(site,tag,'stored/recreated',len(stored),len(pr),fingerprint(stored),fingerprint(pr),flush=True)
                assert fingerprint(stored)==fingerprint(pr)
                checks[tag]=dict(candidate=candidate,wall_mesh=fingerprint(pr),ref_n=len(gt),n=len(pr))
            spans=[span(o) for o in pr];m=sum(spans)
            pairs,ov=assignment(gt,pr)
            tp=len(pairs)
            seen[key]=dict(file_id=bits,n=len(pr),ref_n=len(gt),tp=tp,unmatched=len(pr)-tp,f1=200*tp/(len(pr)+len(gt)),span_m=m,ref_m=refm,error=100*abs(m-refm)/refm)
            data[bits]=dict(mesh=fingerprint(pr),spans=spans,pairs=pairs,positive=ov)
        rows.append(dict(site=site,bits=bits,**seen[key]))
        print(datetime.datetime.now(datetime.timezone.utc),site,bits,seen[key],flush=True)
    assert fingerprint(raw)==candidate
    dump('addition/'+site+'_factors.csv',sorted(rows,key=lambda z:z['bits']))
    Path('addition/'+site+'_scores.json').write_text(json.dumps(dict(checks=checks,ref_spans=list(map(span,gt)),outputs=data)))
if __name__=='__main__':
    for site in sys.argv[1:]:run(site)
