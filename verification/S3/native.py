"""Check triangle edge incidence directly on the IFC4 coordinate lists, without retessellation."""
from common import *
from collections import Counter
out=[]
for site in ['CRAS','TUB1','TUB2','Fire-Brigade','UVigo','UoM','GM']:
    for tag in 'EC':
        for i,w in enumerate(ifc.open('inputs/'+site+'/'+tag+'.ifc').by_type('IfcWall')):
            reps=w.Representation.Representations
            assert len(reps)==len(reps[0].Items)==1
            f=reps[0].Items[0]
            assert f.is_a('IfcPolygonalFaceSet') and not f.PnIndex
            pts=np.array(f.Coordinates.CoordList)
            vs=np.unique(pts,axis=0,return_inverse=True)[1].reshape(-1)
            counter=Counter()
            for face in f.Faces:
                assert len(face.CoordIndex)==3
                ids=[int(vs[j-1]) for j in face.CoordIndex]
                counter.update(tuple(sorted(t)) for t in zip(ids,ids[1:]+ids[:1]))
            out.append(dict(site=site,model=tag,index=i,boundary=sum(a==1 for a in counter.values()),over_two=sum(a>2 for a in counter.values()),collapsed=sum(u==v for u,v in counter)))
dump('addition/native.csv',out)
print('native',len(out),sum(bool(r['boundary'] or r['over_two'] or r['collapsed']) for r in out))

