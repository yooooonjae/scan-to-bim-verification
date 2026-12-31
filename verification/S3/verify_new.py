"""Offline checks for the revised article. No provider files needed."""
import argparse,csv,hashlib,json,sys,re,subprocess,tempfile,math,itertools
from pathlib import Path
from scipy.optimize import linear_sum_assignment
import numpy as np
if not __debug__:raise SystemExit('Enable assertions.')
d=Path(__file__).resolve().parent
parser=argparse.ArgumentParser()
parser.add_argument('s1',type=Path,help='Extracted S1 directory')
parser.add_argument('--article',type=Path,help='Article source, together with --methods')
parser.add_argument('--methods',type=Path)
a=parser.parse_args()
s=a.s1.resolve()
if (d/'SHA256SUMS').exists():
    for row in (d/'SHA256SUMS').read_text().splitlines():
        h,f=row.split('  ',1)
        assert hashlib.sha256((d/f).read_bytes()).hexdigest()==h,f
def rows(name):
    with (d/name).open() as f:return list(csv.DictReader(f))
def read(name):return json.loads((d/name).read_text())
def one(tab,**kw):
    x,=[r for r in tab if all(r[k]==v for k,v in kw.items())]
    return x
def near(x,y):assert math.isclose(float(x),float(y),rel_tol=1e-9,abs_tol=1e-8),(x,y)
def match(r,ng,n):
    m=np.zeros((ng,n))
    for i,j,v in r['positive']:m[i,j]=v
    i,j=linear_sum_assignment(np.where(m>=25,100-m,1e6))
    pairs=[[int(h),int(k)] for h,k in zip(i,j) if m[h,k]>=25]
    assert pairs==r['pairs']
    return pairs
old=rows(s/'data/comparison_scores.csv')
com=json.loads((s/'data/comparison.json').read_text())
labs=[json.loads(x) for x in (s/'data/wall_mesh.jsonl').read_text().splitlines()]
sat=rows('switches.csv');inter=rows('interactions.csv')
for site in ['CRAS','TUB1']:
    result=read(site+'_scores.json')
    obs=rows(site+'_factors.csv');assert len(obs)==32
    assert set(o['bits'] for o in obs)=={f'{i:05b}' for i in range(32)}
    assert len(result['outputs'])==16
    ref=result['ref_spans']
    for key,z in result['outputs'].items():
        match(z,len(ref),len(z['spans']))
    for r in obs:
        z=result['outputs'][r['file_id']]
        n=len(z['spans']);t=len(z['pairs']);err=100*abs(sum(z['spans'])/sum(ref)-1)
        for k,v in dict(n=n,tp=t,unmatched=n-t,f1=200*t/(n+len(ref)),error=err,span_m=sum(z['spans']),ref_m=sum(ref)).items():near(r[k],v)
    for key,tag in [('00000','E'),('11111','C')]:
        assert result['outputs'][key]['mesh']==result['checks'][tag]['wall_mesh']
        r=one(obs,bits=key)
        if site=='CRAS':
            w=one(labs,method='Original',tag={'E':'legacy','C':'current'}[tag])
            near(r['span_m'],sum(e['oriented'] for e in w['spans']))
            assert result['outputs'][key]['pairs']==w['assignment']['25']['pairs']
        else:
            for k in ['n','tp','error']:near(r[k],one(old,site=site,volume='full',method=tag)[k])
    for metric in ['error','tp','unmatched','n','span_m','f1']:
        x=np.array([float(one(obs,bits=f'{i:05b}')[metric]) for i in range(32)]).reshape([2]*5)
        factors=['Offset','Tangent','Grouping','Openings','Shape']
        for i,f in enumerate(factors):
            v=np.diff(x,axis=i);u=one(sat,site=site,metric=metric,factor=f)
            for k,w in dict(avg=v.mean(),lo=v.min(),hi=v.max(),from_E=v.flat[0],to_C=v.flat[-1],n_nonzero=(abs(v)>1e-9).sum()).items():near(u[k],w)
            for j in range(i+1,5):
                z=np.diff(v,axis=j)
                w=one(inter,site=site,metric=metric,first=f,second=factors[j])
                near(w['avg'],z.mean());near(w['lo'],z.min());near(w['hi'],z.max())
print('PASS: 64 configurations, 32 distinct outputs, four endpoints, all conditional averages and pair interactions.')
sites=['CRAS','TUB1','TUB2','Fire-Brigade','UVigo','UoM','GM']
pp=rows('patch.csv')
for site in sites[1:]:
    src=one(com,site=site)
    info=read(site+'_P_input.json')
    assert info['vox_sha']==src['vox_sha']
    assert not info['issues'] and info['patches']==info['kept']+info['orientation_removed']+info['size_removed']
    for v in ['full','m1']:
        p=one(read(site+'_P_results.json'),volume=v);r=one(pp,site=site,volume=v)
        if v=='m1':assert p['mask']==src['support'][v]['digest']
        else:assert info['kept']==p['n']
        rr=src['views'][v]['R']
        near(p['ref_m'],rr['span']);near(p['ref_n'],rr['n'])
        xy=match(p,p['ref_n'],p['n'])
        h,j,k,l=p['counts']
        expected=dict(n=p['n'],tp=len(xy),instance=200*len(xy)/(p['n']+p['ref_n']),error=100*abs(p['m']/p['ref_m']-1),wall=200*h*k/(h*l+j*k) if h+k else 0)
        for field,val in expected.items():
            near(val,r[field]);near(val,p[field])
        for field in ['wall','instance','error']:
            near(r[field+'_C'],one(old,site=site,volume=v,method='C')[field])
            near(r[field+'_PminusC'],float(r[field])-float(r[field+'_C']))
for v in ['full','m1']:
    group=[r for r in pp if r['volume']==v and r['site']!='TUB2']
    assert len(group)==5 and sum(float(r['wall_PminusC'])*float(r['error_PminusC'])>0 for r in group)==2
    assert sum(float(r['instance_PminusC'])>0 for r in group)==(4 if v=='full' else 5)
    assert sum(float(r['error_PminusC'])<0 for r in group)==4
print('PASS: detector P, 12 site-volume observations, masks, assignments and rankings.')
totals=rows('totals.csv');obj=rows('object_measures.csv');bal=rows('balance.csv');ass=read('assignments.json')
assert len(obj)==1587 and len(totals)==21
for site in sites:
    for model in 'REC':
        z=one(totals,site=site,model=model)
        objects=[r for r in obj if r['model']==model and r['site']==site]
        near(z['n'],len(objects));near(z['area'],sum(float(r['area']) for r in objects))
        near(z['valid'],sum(r['status']=='ok' for r in objects))
        L=np.array([float(r['span']) for r in objects]);near(z['span'],sum(L))
        if z['volume']:near(z['volume'],sum(float(r['volume']) for r in objects))
        if model=='R':ref=L;refA=float(z['area']);continue
        near(z['span_err'],100*abs(sum(L)/sum(ref)-1));near(z['area_err'],100*abs(float(z['area'])/refA-1))
        assert int(z['valid'])<len(L) and z['volume']==''
        pairs=match(ass[site+'_'+model],len(ref),len(L))
        i,j=map(list,zip(*pairs));b=one(bal,site=site,model=model)
        if site!='CRAS':
            c=one(old,site=site,volume='full',method=model)
            near(c['tp'],len(i));near(c['m'],sum(L));near(c['error'],z['span_err'])
        else:
            assert pairs==read('CRAS_scores.json')['outputs']['00000' if model=='E' else '11111']['pairs']
        near(len(i),b['tp']);near(b['diff_matched'],L[j].sum()-ref[i].sum())
        near(b['unmatched_pred'],np.delete(L,j).sum());near(b['unmatched_ref'],np.delete(ref,i).sum())
        near(float(b['diff_matched'])+float(b['unmatched_pred'])-float(b['unmatched_ref']),b['total'])
        near(b['total'],L.sum()-ref.sum())
native=rows('native.csv');edge=rows('edge_checks.csv')
assert len(native)==1141 and sum(any(int(z[k]) for k in ('boundary','over_two','collapsed')) for z in native)==717
assert [sum(int(z['any_failure']) for z in edge if z['grid']==g and z['model']!='R') for g in ['exact','1um','0.1mm']]==[709,709,711]
for site,tag in itertools.product(sites,'EC'):
    assert any(int(x['boundary'])+int(x['over_two']) for x in native if x['site']==site and x['model']==tag)
    z=one(totals,site=site,model=tag)
    near(int(z['n'])-int(z['valid']),one(edge,site=site,model=tag,grid='exact')['any_failure'])
print('PASS: 1587 object measurements, 14 signed span balances, volume exclusions and edge diagnostics.')
if a.article:
    assert a.methods
    tx=a.article.read_text()+'\n'+a.methods.read_text()
    tables={}
    for b in re.findall(r'\\begin\{table\}.*?\\end\{table\}',tx,flags=re.S):
        key=re.search(r'\\label\{tab:([^}]+)\}',b)[1]
        assert key not in tables
        # Normalize only the verbal method names for the original S1 exact-string comparison.
        if key in ['mesh','apt']:
            b=b.replace('Transitive &','Earlier &').replace('All-pairs &','Current &')
        tables[key]=b
    assert len(tables)==25
    # S1 checks the historical cohort split across article Table 1 and Table S1.
    tables['data']=tables['data'].replace(r'\end{table}',tables['extras'].split(r'\begin{table}')[1])
    for q in rows(s/'data/isprs_summary.csv'):
        site=q['site'].replace('Fire-Brigade','Fire Brigade')
        assert site+' & ISPRS & '+format(int(q['voxels']),',')+' & ' in tables['data']
    for site in sites:
        rr=[one(totals,site=site,model=t) for t in 'REC']
        label=site.replace('Fire-Brigade','Fire Brigade')
        assert ' & '.join([label]+['%.2f'%float(i['area']) for i in rr]+['%.2f'%float(i['area_err']) for i in rr[1:]]+[i['valid']+'/'+i['n'] for i in rr]) in tables['quant']
        if site=='CRAS':continue
        cells=[label]
        for vol in ('full','m1'):
            r=one(pp,site=site,volume=vol)
            cells+=[r['n'],r['tp']]+['%.2f'%float(r[k]) for k in ['wall','instance','error']]
        assert ' & '.join(cells) in tables['patch']
    order='data storage points devdiff apt lab mesh link labcpu transfer screen post mobile rules repeats artifact details region externalwalls'.split()
    with tempfile.TemporaryDirectory() as tmp:
        src=Path(tmp)/'archived_order.tex'
        src.write_text('\n'.join(tables[k] for k in order))
        subprocess.run([sys.executable,'-B',str(s/'verify.py'),'--solve','--tex',str(src)],check=True)
    print('PASS: revised Tables 4 and 6. Earlier rows verified by label in S1 order. S1 messages use archived numbering.')


extra=[sys.executable,'-B',str(d/'extension'/'verify_extension.py'),str(s),str(d)]
if a.article:extra.extend(['--tex',str(a.article)])
subprocess.run(extra,check=True)
