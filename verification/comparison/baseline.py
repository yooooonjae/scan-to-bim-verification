"""Wall stages of Cloud2BIM. Obtain aux_functions.py separately. Reads only scan data."""
import ast, math, os, hashlib, json, sys, traceback
from pathlib import Path
import numpy as np
import cv2
from skimage.morphology import closing, footprint_rectangle
from matplotlib.patches import Polygon
from tqdm import tqdm
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'isprs/external'))
from prepare import digest, sites, stamp
from spatial_ai.phase20_external_buildings_and_instance_eval import export_building_ifc4
from score import load,span
cv2.setNumThreads(1)
source_sha='04261632641ca6afd17caeb836bec29d46cf5dcd0a50bad3e0818993a746110c'
def implementation(src):
    assert digest(src)==source_sha
    t=src.read_text()
    # Same 3 columns and binary64 values, without millions of Python tuples.
    t=t.replace('x_coords, y_coords, z_coords = zip(*pointcloud)','x_coords, y_coords, z_coords = pointcloud.T')
    tree=ast.parse(t)
    tree.body=[f for f in tree.body if isinstance(f,ast.FunctionDef) and
               (184<=f.lineno<=384 or 473<=f.lineno<=806 or 859<=f.lineno<=889 or 1165<=f.lineno<=1176)]
    def noop(*a,**k): pass
    def finish(x,y,z,axes,groups,*args):
        return [],[ns['compute_wall_thickness'](g) for g in groups]
    ns=dict(np=np,os=os,math=math,cv2=cv2,Polygon=Polygon,tqdm=tqdm,closing=closing,
            footprint_rectangle=footprint_rectangle,save_xyz=noop,assign_points_to_walls=finish)
    for x in ast.walk(tree):
        if isinstance(x,ast.Name) and x.id.startswith('plot_'):ns[x.id]=noop
    exec(compile(tree,str(src),'exec'),ns)
    return ns
class Ring:
    def __init__(self,p):
        a=p.get_xy()
        if np.array_equal(a[0],a[-1]):a=a[:-1]
        self.xy=a[np.any(a!=np.roll(a,1,axis=0),axis=1)]
        assert len(self.xy)>=3
    def get_xy(self):return self.xy
def prism(a,b,w,lo,hi,name):
    a,b=np.asarray(a),np.asarray(b)
    d=b-a
    if not np.isfinite([*a,*b,w,lo,hi]).all() or min(np.linalg.norm(d),w,hi-lo)<=1e-8:return None
    q=np.array([-d[1],d[0]])*w/(2*np.linalg.norm(d))
    v=np.array([[*p,z] for z in (lo,hi) for p in (a-q,b-q,b+q,a+q)])
    f=[[0,2,1],[0,3,2],[4,5,6],[4,6,7]]
    for i in range(4):
        j=(i+1)%4
        f.extend([[i,j,j+4],[i,j+4,i+4]])
    return dict(name=name,ifc_class='IfcWall',verts=v,faces=np.array(f,dtype='i4'))
def sections(x,kind,m,log):
    if kind=='N':
        slabs,_=m['identify_slabs'](x,None,.3,.4,.15,.025,False)
        parts=m['split_pointcloud_to_storeys'](x,slabs)
        log.update(slabs=len(slabs),bands=len(parts))
        for i,y in enumerate(parts):
            lo=slabs[i]['slab_bottom_z_coord']+(0 if i==0 else slabs[i]['thickness'])
            top=slabs[i+1]['slab_bottom_z_coord']
            hi=top+(.4 if i==len(parts)-1 else 0 if i==0 else slabs[i+1]['thickness'])
            yield y,lo,hi,top,5,slabs[i+1]['polygon']
    else:
        low,high=np.percentile(x[:,2],[1,99])
        n=max(1,round((high-low)/3))
        edges=np.linspace(low,high,n+1)
        log.update(bands=n)
        for lo,hi in zip(edges[:-1],edges[1:]):
            z=x[:,2]
            y=x[(z>=lo+.25)&(z<hi-.25)]
            roof=x[(z>=hi-.3)&(z<=hi)]
            polygon=m['create_hull_from_histogram'](roof,.025,5,False,1.5,1.5)[2]
            yield y,lo,hi,hi,2,polygon
def run(site,base,d,m):
    meta=json.loads((base/site/'input.json').read_text())
    vox=base/site/'vox.npy'
    assert meta['site']==site and digest(vox)==meta['vox_sha']
    x=np.load(vox).astype('float64')
    d.mkdir(parents=True,exist_ok=False)
    os.chdir(d)
    report={}
    for kind in ('N','B'):
        print(stamp(),site,kind,flush=True)
        rec=report[kind]=dict(bands=0,counts=[],omitted=0,errors=[])
        items=[]
        try:
            for index,(p,lo,hi,top,k,poly) in enumerate(sections(x,kind,m,rec)):
                try:
                    axes=m['identify_walls'](p,.025,.1,.05,.75,lo,top,k,Ring(poly),False,.45)
                    a,b,w=axes[:3]
                    assert len(a)==len(b)==len(w)
                    rec['counts'].append(len(w))
                    for j,terms in enumerate(zip(a,b,w)):
                        part=prism(*terms,lo,hi,f'{kind}_{index}_{j}')
                        if part is None:rec['omitted']+=1
                        else:items.append(part)
                except ValueError as e:
                    if 'not enough values to unpack' not in str(e):raise
                    rec['counts'].append(0)
                    rec['errors'].append([index,'no axes',str(e)])
                    traceback.print_exc()
        except Exception as e:
            traceback.print_exc()
            raise
        rec['n']=len(items)
        if items:
            path=d/(kind+'.ifc')
            result=export_building_ifc4(items,kind,path)
            walls,info=load(path,('IfcWall',))
            assert len(items)==len(walls) and info['schema']=='IFC4'
            assert np.allclose(list(map(span,walls)),list(map(span,items)),atol=1e-6)
            rec.update(issues=result['schema_validation_issues'],sha256=digest(path))
        print(stamp(),site,kind,rec,flush=True)
        (d/'baseline.json').write_text(json.dumps(report,indent=2))
if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable checks')
    src,base,out=map(lambda k:Path(k).resolve(),sys.argv[1:4])
    m=implementation(src)
    for i in sys.argv[4:]:run(sites[int(i)-1],base,out/sites[int(i)-1],m)
