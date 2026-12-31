"""Repair only the final tessellation, with membership, depth and reference fixed."""
from common import *
from quantities import measures, Polygon, shapely
from candidates import fingerprint
from spatial_ai import phase24_bim_object_merger as c
import merger_557f029 as e
import pickle,datetime,copy
from collections import Counter
sites=['CRAS','TUB1','TUB2','Fire-Brigade','UVigo','UoM','GM']
def incidence(v,f):
    idx=np.unique(v,axis=0,return_inverse=True)[1].reshape(-1)[f]
    edges=Counter(tuple(sorted([a,b])) for face in idx for a,b in zip(face,np.roll(face,1)))
    return [sum(n==1 for n in edges.values()),sum(n>2 for n in edges.values()),sum(a==b for a,b in edges)]
def native(p):
    m=ifc.open(str(p))
    for w in m.by_type('IfcWall'):
        t=w.Representation.Representations[0].Items[0]
        assert t.is_a('IfcPolygonalFaceSet') and not t.PnIndex
        yield np.array(t.Coordinates.CoordList),np.array([f.CoordIndex for f in t.Faces],int)-1
def recover(o):
    # Unmerged candidates and exterior-only path. Original sides are sequential.
    v=o['verts'];n=len(v)//2
    assert n*2==len(v) and np.allclose(v[n:]-v[:n],v[n]-v[0],atol=1e-10,rtol=0)
    side=o['faces'][-2*n::2]
    assert np.array_equal(side[:,0],np.arange(n)) and np.array_equal(side[:,1],(np.arange(n)+1)%n)
    z=v[n]-v[0];t=np.linalg.norm(z);z=z/t
    x=v[np.argmax(np.linalg.norm(v[:n]-v[0],axis=1))]-v[0];x/=np.linalg.norm(x)
    y=np.cross(z,x);center=(v[0]+v[n])/2
    xy=(v[:n]-center)@np.stack([x,y],axis=1)
    assert np.max(np.abs(xy@np.array([x,y])+v[0]-v[:n]))<1e-9
    return (Polygon(xy),center,x,y,z,t)
def generate(raw,lib):
    orig=lib._polygon_to_extruded_mesh_3d;trace={}
    def capture(*args):
        v,f=orig(*args)
        if len(v):trace[id(v)]=args
        return v,f
    lib._polygon_to_extruded_mesh_3d=capture
    try:ws=[o for o in lib.merge_shared_walls(copy.deepcopy(raw))[0] if o['ifc_class']=='IfcWall']
    finally:lib._polygon_to_extruded_mesh_3d=orig
    for o in ws:
        if id(o['verts']) in trace and lib is c:
            profile=trace[id(o['verts'])]
            yield o,profile,'ring' if len(profile[0].interiors) else 'simple'
        else:yield o,recover(o),'simple'
def build(profile,poly,name):
    _,origin,x,y,z,t=profile
    assert abs(np.linalg.det([x,y,z])-1)<1e-8 or abs(np.linalg.det([x,y,z])+1)<1e-8
    poly=shapely.orient_polygons(poly)
    assert poly.geom_type=='Polygon' and poly.is_valid and poly.area>0
    rings=[list(r.coords)[:-1] for r in [poly.exterior,*poly.interiors]]
    coords=[p for r in rings for p in r]
    lookup={v:i for i,v in enumerate(coords)}
    assert len(lookup)==len(coords)
    n=len(coords);f=[]
    for tri in shapely.constrained_delaunay_triangles(poly).geoms:
        a,b,d=[lookup[p] for p in list(shapely.orient_polygons(tri).exterior.coords)[:-1]]
        f.extend([(a,d,b),(a+n,b+n,d+n)])
    for r in rings:
        for p,q in zip(r,r[1:]+r[:1]):
            i,j=lookup[p],lookup[q]
            f.extend([(i,j,j+n),(i,j+n,i+n)])
    mid=np.asarray(coords)@np.array([x,y])+origin
    v=np.vstack([mid-.5*t*z,mid+.5*t*z]);f=np.array(f,dtype='i4')
    if np.linalg.det([x,y,z])<0:f=f[:,::-1].copy()
    return dict(name=name,ifc_class='IfcWall',verts=v,faces=f)
def fix(profile,name,level=0):
    p=profile[0]
    if not p.is_valid:p=shapely.make_valid(p)
    for k in range(level,13):
        try:
            if k==0:q=p
            else:
                g=[1e-5,1e-4,2.5e-4,5e-4][(k-1)//3]
                if k%3==1:q=shapely.set_precision(shapely.set_precision(p,g),0)
                elif k%3==2:q=p.buffer(g,quad_segs=1).buffer(-g*.5,quad_segs=1)
                else:q=p.buffer(g,join_style='mitre',mitre_limit=1)
                q=q.simplify(1.5*g,preserve_topology=True)
            if q.geom_type!='Polygon' or q.is_empty:continue
            obj=build(profile,q,name)
            if any(incidence(obj['verts'],obj['faces'])):continue
            l,a,V,status=measures(obj)
            if status=='ok' and abs(V-q.area*profile[-1])<1e-7:return k,obj,q,V
        except (AssertionError,shapely.errors.GEOSException,KeyError):
            continue
    raise ValueError((name,p.geom_type,p.is_valid,p.minimum_clearance,p.area,p.wkt[:200]))
def run(site,tag):
    folder=Path('work')/site;folder.mkdir(exist_ok=True)
    raw=pickle.loads(Path('work/'+site+'.pkl').read_bytes())
    seq=list(generate(raw,{'E':e,'C':c}[tag]))
    old=[o for o,pr,kind in seq]
    archived=Path('inputs')/site/(tag+'.ifc')
    reproduced=folder/(tag+'_baseline.ifc')
    assert export_building_ifc4(old,site+'_baseline',reproduced)['schema_validation_issues']==0
    original=load(archived)
    assert fingerprint(load(reproduced))==fingerprint(original)
    # The two GM branches retained the same collapsed candidate. Use only the
    # measured pre-snap polygon of this exact source wall. Never inflate a line.
    for i,(o,profile,kind) in enumerate(seq):
        if profile[0].area>=1e-6:continue
        log=json.loads(Path('extension/trace.json').read_text())
        assert site=='GM' and fingerprint([o])==log['candidate'] and o['name']==log['wall']
        data=np.load('work/pre_snap.npz');p=Polygon(data['raw'])
        assert p.is_valid and abs(p.area-log['before']['area'])<1e-9
        assert abs(float(data['depth'])-profile[-1])<1e-9
        seq[i]=(o,(p,data['origin'],*data['basis'].T,float(data['depth'])),kind)
    prior=list(native(archived));oldrows=[];fixed=[]
    failed=[]
    for i,(o,profile,kind) in enumerate(seq):
        p,_,x,y,z,t=profile
        old_inc=incidence(o['verts'],o['faces'])
        assert old_inc==incidence(*prior[i])
        v,f=o['verts'],o['faces'];n=len(v)//2
        cap=f[(f<n).all(axis=1)]
        ed=Counter(tuple(sorted([u,w])) for tri in cap for u,w in zip(tri,np.roll(tri,1)))
        side=f[(f<n).sum(1)==2]
        sd=Counter(tuple(sorted(r[r<n])) for r in side)
        diff=sum(abs((ed[k]%2)-sd[k]) for k in ed.keys()|sd.keys())
        oldrows.append(dict(site=site,model=tag,index=i,kind=kind,pre_b=old_inc[0],pre_over=old_inc[1],pre_collapsed=old_inc[2],cap_side_diff=diff,original=measures(original[i])[3],depth=t,profile=p.area,holes=len(p.interiors),clearance=p.minimum_clearance))
        try:fixed.append(fix(profile,o['name']))
        except ValueError as err:
            print('profile failed',site,tag,i,err,flush=True);failed.append(i);fixed.append(None)
    assert not failed,failed
    outfile=folder/(tag+'_final.ifc')
    for attempt in range(13):
        result=export_building_ifc4([r[1] for r in fixed],site+'_'+tag+'_solid',outfile)
        assert result['schema_validation_issues']==0
        reloaded=load(outfile);assert len(reloaded)==len(seq)
        rows=[];redo=[]
        for i,((k,obj,q,V),(o,profile,kind),r,wall,(nv,nf)) in enumerate(zip(fixed,seq,oldrows,reloaded,native(outfile),strict=True)):
            p=profile[0]
            assert not any(incidence(nv,nf))
            l,a,vol,status=measures(wall)
            delta=abs(vol-V) if vol else None
            if status!='ok' or delta>1e-7 or any(incidence(wall['verts'],wall['faces'])):
                print('retry',site,tag,i,k,status,delta,flush=True)
                redo.append(i);continue
            rows.append(dict(**r,level=k,net=q.area,inner=len(q.interiors),sym_area=shapely.set_precision(q,0).symmetric_difference(p if p.is_valid else shapely.make_valid(p)).area,minimum=q.minimum_clearance,analytic=q.area*profile[-1],mesh=V,reload=vol,status=status,span=l,elevation=a))
        if not redo:break
        for i in redo:fixed[i]=fix(seq[i][1],seq[i][0]['name'],fixed[i][0]+1)
    assert not redo
    dump('extension/'+site+'_'+tag+'_audit.csv',rows)
    record=dict(site=site,model=tag,n=len(seq),candidate=fingerprint(raw),archived=fingerprint(original),solid=fingerprint(reloaded),issues=result['schema_validation_issues'],volume=sum(r['reload'] for r in rows))
    Path('extension/'+site+'_'+tag+'_geometry.json').write_text(json.dumps(record))
    print(datetime.datetime.now(datetime.timezone.utc),site,tag,len(rows),Counter(r['level'] for r in rows),record['volume'],flush=True)
if __name__=='__main__':
    for site in sys.argv[1:] or sites:
        for tag in 'EC':run(site,tag)

