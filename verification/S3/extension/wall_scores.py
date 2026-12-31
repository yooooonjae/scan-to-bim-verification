"""Wall-only comparisons for the corrected exports and two transfer models."""
from common import *
from candidates import fingerprint
sys.path.insert(0,'work/S1/comparison')
from measure import region,wall,get,soup,refclasses
from score import load as sload
from quantities import measures
cases=['CRAS','TUB1','TUB2','Fire-Brigade','UVigo','UoM','GM']
def score(site,group):
    d=Path('inputs')/site
    lib=region.library('work/clip.so')
    if site!='CRAS':
        meta=next(i for i in json.loads(Path('work/S1/data/comparison.json').read_text()) if i['site']==site)
        assert meta['vox_sha']==shafile(d/'vox.npy')
        gt=sload(d/'ref.ifc',refclasses)[0]
        parts=region.partition(lib,gt,1,0)
        cells,_,_=region.shared(parts,np.load(d/'vox.npy').astype(float),1,0)
        mask=hashlib.sha256(cells.astype('<i8').tobytes()).hexdigest()
        assert mask==meta['support']['m1']['digest']
        gr,gm,_=region.restrict(parts,cells,1,0)
    else:gt=ref(site)
    rows=[];details={}
    for tag in (['RS','RC'] if group=='transfer' else ['E','C','E_final','C_final']):
        if tag in ('E','C'):pr=load(d/(tag+'.ifc'))
        else:
            if tag.startswith('R'):
                log=next(i for i in json.loads(Path(f'extension/{tag}.json').read_text())['outputs'] if i['site']==site)
                expected=log['reload']
            else:expected=json.loads(Path(f'extension/{site}_{tag[0]}_geometry.json').read_text())['solid']
            pr=load(Path('work')/site/(tag+'.ifc')) if expected else []
            assert not pr or fingerprint(pr)==expected
        for extent in (['full'] if site=='CRAS' else ['full','m1']):
            if extent=='full':
                p=pr;g=wall(gt);r=sum(map(span,g));m=sum(map(span,p))
            else:
                g=wall(gr);r=gm;p=[];m=0.
                if pr:p,m,_=region.restrict(region.partition(lib,pr,1,0),cells,1,0)
            if site!='CRAS':
                bench=meta['views'][extent]['R']
                assert len(g)==bench['n'] and abs(r-bench['span'])<1e-6
            if p:
                pairs,positive=assignment(g,p);counts=get(soup(p),soup(g),42)
                a,b,c,dn=counts
                surface=200*a*c/(a*dn+b*c) if a+c else 0.
            else:pairs=[];positive=[];counts=[];surface=None
            row=dict(site=site,model=tag,extent=extent,n=len(p),ref_n=len(g),tp=len(pairs),wall=surface,instance=200*len(pairs)/(len(g)+len(p)),m=m,ref_m=r,error=100*abs(m/r-1))
            rows.append(row);print(site,tag,extent,len(p),len(pairs),*[round(v,2) if v!=None else None for v in [surface,row['instance'],row['error']]],flush=True)
            details[tag+'_'+extent]=dict(pairs=pairs,positive=positive,counts=counts,mask=mask if extent=='m1' else '')
    dump(f'extension/{site}_{group}.csv',rows)
    Path(f'extension/{site}_{group}.json').write_text(json.dumps(details))
if __name__=='__main__':
    group=sys.argv[1]
    for s in sys.argv[2:] or cases[int(group=='transfer'):]:score(s,group)
