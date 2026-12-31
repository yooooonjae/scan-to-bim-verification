"""Rerun experiments from legitimately obtained IFC inputs."""
from axes import read_axes,replace
from intervals import compare,compare_reversed,summarize,restricted,bins,neighbours
import csv,sys
from pathlib import Path
import numpy as np
from flow import audit
SITES=['TUB1','Fire-Brigade','UVigo','UoM','GM','TUB2']
PROFILES=dict(base={},near100=dict(radius=100),near200=dict(radius=200),
              step50=dict(step=50),angle5=dict(angle=5),angle20=dict(angle=20))

def save(path,rows):
    with path.open('w',newline='') as s:
        w=csv.DictWriter(s,fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)
def get(path,site,model,manifest):
    axes,excluded,sha=read_axes(path)
    if excluded: raise ValueError((site,model,excluded))
    manifest.append(dict(site=site,model=model,file=path.name,n=len(axes),sha256=sha))
    return axes

def controls(folder,out):
    data=[]
    inputs=[]
    for site in ('Anoeta','Jolastokieta','Longyearbyen'):
        a=get(folder/(site+'.ifc'),site,'R',inputs)
        order=sorted(range(len(a)),key=lambda i:a[i].length)
        for i,j in zip(order,order[1:]):
            origin,host=a[i],a[j]
            L=origin.length
            clone=replace(host,length=L)
            shift=np.array([-host.direction[1],host.direction[0]])*.05
            omit=a[:i]+a[i+1:]
            split=audit(a,omit+list(origin.split()))[0]
            assert split['gross']==0
            for name,c in [('balanced',clone),('offset',replace(clone,center=clone.center+shift))]:
                b=omit+[c]
                q,d,x=compare(a,b)
                rev,dr,xr=compare(a[::-1],b[::-1])
                assert rev==q and q['net']==0 and q['H']<=L
                compare_reversed(d,dr)
                compare_reversed(x,xr)
                h=j-int(i<j)
                assert x[h]['group']==x[-1]['group']
                row=dict(site=site,edit=name,source=i,host=j,L=L,split=split['gross'],**q)
                for tag,normal,reverse in [('source',d[i],dr[-1-i]),('clone',x[-1],xr[0]),('host',x[h],xr[-1-h])]:
                    for k in ('lower','one','upper','group_mm','size','shared'):
                        row[tag+'_'+k]=normal[k]
                    row[tag+'_reverse']=reverse['one']
                data.append(row)
        print(site,len(a),flush=True)
    save(out/'controls.csv',data)
    save(out/'control_inputs.csv',inputs)

def field(base,patch,band,out):
    data=[]
    inputs=[]
    for site in SITES:
        a=get(base/site/'ref.ifc',site,'R',inputs)
        for name,root in [('E',base),('C',base),('B',band),('P',patch)]:
            b=get(root/site/(name+'.ifc'),site,name,inputs)
            for setting,options in PROFILES.items():
                q,d,x=compare(a,b,**options)
                rev,dr,xr=compare(a[::-1],b[::-1],**options)
                assert q==rev
                for tag,rows,alt in [('ref',d,dr),('pred',x,xr)]:
                    summary=summarize(rows)
                    data.append(dict(site=site,model=name,setting=setting,side=tag,**q,
                                     **summary,**compare_reversed(rows,alt)))
            print(site,name,flush=True)
    save(out/'field.csv',data)
    save(out/'field_inputs.csv',inputs)
if __name__=='__main__':
    if not __debug__: raise SystemExit('Enable assertions')
    name,*paths=sys.argv[1:]
    p=list(map(Path,paths))
    p[-1].mkdir(exist_ok=True,parents=True)
    {'controls':controls,'field':field}[name](*p)
