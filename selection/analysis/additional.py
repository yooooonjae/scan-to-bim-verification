"""Run the supplementary sites, holding original alignment and exports fixed."""
from pathlib import Path
from math import ceil
import csv,sys,numpy as np
from study import save
from axes import read_axes
from budget import network,plan,rank,intervals_for_list
from budget_study import min_distance
from intervals import compare
from closure import cut

def sites(cras,hl,apt):
    for site in ('CRAS','ApartmentC','ApartmentD'):
        if site=='CRAS':
            R=cras/'ref.ifc'
            T=np.loadtxt(cras/'cras_icp.txt')
            exports=[(t,cras/(t+'.ifc')) for t in ('E','C')]
        else:
            R=hl/('apartment'+site[-1]+'_HL2_reference.ifc')
            T=np.eye(4)
            T[:2,3]=dict(ApartmentC=(5.91194743,6.63125043),
                         ApartmentD=(4.97913793,5.81237847))[site]
            exports=[(tag,apt/(site+'_'+s+'.ifc')) for tag,s in [('Room','Baseline_PerRoom'),('Merged','Phase24B_Merged')]]
        yield site,R,T,exports

def run(cras,hl,apt,out):
    rec=[]
    manifest=[]
    out.mkdir(exist_ok=True,parents=True)
    for site,R,T,exports in sites(cras,hl,apt):
        a,e,h=read_axes(R,T)
        print(site,'reference',len(a),'excluded',len(e),flush=True)
        assert not e
        manifest.append(dict(site=site,model='ref',file=R.name,walls=len(a),sha256=h))
        for tag,path in exports:
            b,e,h=read_axes(path)
            assert not e
            manifest.append(dict(site=site,model=tag,file=path.name,walls=len(b),sha256=h))
            n=len(b)
            k=ceil(n*.10)
            scores,_,rows=compare(a,b)
            graph=network(b,a)
            print(site,tag,n,k,'matched',scores['M'],'size',max(x['size'] for x in rows),flush=True)
            opt,nsolve=plan(graph,rows,k)
            val,S=opt[k]
            check,_=cut(graph,k)
            assert check==val
            quantities={key:[x[key] for x in rows] for key in ['one','lower']}
            quantities['distance']=min_distance(graph,b,a,scores['M'])
            record=dict(site=site,model=tag,n=n,k=k,M=scores['M'],X=scores['X'],joint=val,cut=check)
            for rule,v in quantities.items():
                sel=rank(v,k)
                z,_=intervals_for_list(graph,sel,scores['X'])
                assert z<=val
                record[rule]=z
                record[rule+'_changed']=len(set(S)-set(sel))
            rec.append(record)
            print(record,flush=True)
            save(out/'additional.csv',rec)
    save(out/'additional_inputs.csv',manifest)
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
