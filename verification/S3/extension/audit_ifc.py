"""Read-only IFC comparison. Rerun after staging provider files and recomputing the transfers and repaired IFCs."""
from repair import *
from ifcopenshell.util.unit import calculate_unit_scale
def inspect_case(site):
    r=[];bad=[]
    for i,(w,pr) in enumerate(zip(ifc.open('inputs/'+site+'/ref.ifc').by_type('IfcWall'),ref(site),strict=True)):
        status=measures(pr)[3]
        if status=='ok':continue
        bodies=[item for b in w.Representation.Representations if b.RepresentationIdentifier=='Body' for item in b.Items]
        bad.append(dict(site=site,index=i,status=status,items=len(bodies),types='|'.join(sorted(set(k.is_a() for k in bodies))),openings=len(w.HasOpenings)))
    for tag in 'EC':
        path=Path('work')/site/(tag+'_final.ifc')
        out=load(path);units=calculate_unit_scale(ifc.open(str(path)))
        metadata=json.loads(Path(f'extension/{site}_{tag}_geometry.json').read_text())
        assert metadata['archived']==fingerprint(load(Path('inputs')/site/(tag+'.ifc')))
        assert metadata['solid']==fingerprint(out)
        audit=list(csv.DictReader(open(f'extension/{site}_{tag}_audit.csv')))
        original=list(native(Path('inputs')/site/(tag+'.ifc')))
        for i,((u,f),w,d,pair) in enumerate(zip(native(path),out,audit,original,strict=True)):
            assert incidence(*pair)==[int(d[k]) for k in ['pre_b','pre_over','pre_collapsed']]
            assert not any(incidence(u,f))
            # Every directed edge has a single reverse, before geometric reorientation.
            edges=Counter((a,b) for tri in f for a,b in zip(tri,np.roll(tri,-1)))
            assert all(n==1 and edges[(b,a)]==1 for (a,b),n in edges.items())
            a,b,c=((u-u.mean(0))*units)[f].transpose(1,0,2)
            signed=float(np.einsum('ij,ij->',a,np.cross(b,c))/6)
            V=measures(w)[2]
            assert signed>0 and abs(signed-float(d['analytic']))<1e-7 and abs(V-signed)<1e-7
            r.append(dict(site=site,model=tag,index=i,directed_edges=len(edges),native_signed=signed,reloaded=V))
    if site!='CRAS':
        for tag in ['RS','RC']:
            entry=next(x for x in json.loads(Path(f'extension/{tag}.json').read_text())['outputs'] if x['site']==site)
            assert entry['reload']==fingerprint(load(Path('work')/site/(tag+'.ifc')))
    print(site,len(r),len(bad),flush=True)
    return r,bad
if __name__=='__main__':
    rows=[];fail=[]
    for site in sites:
        a,b=inspect_case(site);rows+=a;fail+=b
    assert len(rows)==1141 and len(fail)==14
    dump('extension/signed_check.csv',rows);dump('extension/reference_exclusions.csv',fail)
