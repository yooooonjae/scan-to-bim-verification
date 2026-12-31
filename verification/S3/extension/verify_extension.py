"""Offline checks from the numerical evidence. Does not require scans or a GPU."""
import numpy as np, argparse, csv, json, math, hashlib, re
from scipy.optimize import linear_sum_assignment
from collections import Counter
from pathlib import Path
if not __debug__:raise SystemExit('Enable assertions')
here=Path(__file__).resolve().parent
parser=argparse.ArgumentParser()
parser.add_argument('s1',type=Path)
parser.add_argument('s3',type=Path)
parser.add_argument('--tex',type=Path)
parser.add_argument('--rows',type=Path)
args=parser.parse_args()
def rd(file):return list(csv.DictReader(open(file)))
def js(file):return json.loads(file.read_text())
def near(x,y):assert math.isclose(float(x),float(y),rel_tol=1e-9,abs_tol=1e-7),(x,y)
def check(a,n,m):
    x=np.zeros((n,m))
    for i,j,v in a['positive']:x[i,j]=v
    ij=linear_sum_assignment(np.where(x>=25,100-x,1e6))
    pairs=[[int(i),int(j)] for i,j in zip(*ij) if x[i,j]>=25]
    assert pairs==a['pairs']
    return len(pairs)
def ratio(v,r):return 100*abs(float(v)/float(r)-1)
def f1(a,b,c,d):return 200*a*c/(a*d+b*c) if a+c else 0.
def key(i):return (i['site'],i['model'],i['index'])
def one(items,**q):
    z,=[i for i in items if all(i[k]==v for k,v in q.items())]
    return z
def row(name,*cols):
    return ' & '.join([name.replace('Fire-Brigade','Fire Brigade')]+[v if isinstance(v,str) else f'{v:.2f}' for v in cols])+r' \\'
s1=args.s1.resolve()/'data';s3=args.s3.resolve()
sites=['CRAS','TUB1','TUB2','Fire-Brigade','UVigo','UoM','GM']
native={key(r):r for r in rd(s3/'native.csv')}
objects={key(r):r for r in rd(s3/'object_measures.csv')}
bmarks=rd(s1/'comparison_scores.csv')
summ=rd(s3/'totals.csv')
log={i['site']:i for i in js(s1/'isprs_records.json')}
support={i['site']:i['support']['m1']['digest'] for i in js(s1/'comparison.json')}
t=js(here/'trace.json')
assert t['before']['valid'] and not t['after']['valid'] and t['after']['buffer_area']<1e-12
near(t['before']['area'],15.2488)
allw=[];indices=set();errors=[];deltas=[];cases=0
tables={'corrected':[],'learned':[],'seedcheck':[]}
for site in sites:
    reference=one(summ,site=site,model='R')
    total=reference['volume']
    ref=[o for o in objects.values() if o['site']==site and o['model']=='R']
    assert bool(total)==all(i['status']=='ok' for i in ref)
    if total:near(total,sum(float(i['volume']) for i in ref))
    volumes=[];valid=[];maxdiff=[]
    for tag in 'EC':
        q=js(here/f'{site}_{tag}_geometry.json')
        rows=rd(here/f'{site}_{tag}_audit.csv')
        expected=log[site]['exports']['candidate_hash'] if site!='CRAS' else js(s3/'CRAS_scores.json')['checks'][tag]['candidate']
        assert q['candidate']==expected and len(rows)==q['n'] and q['issues']==0
        for r in rows:
            assert key(r) not in indices
            indices.add(key(r))
            orig=native[key(r)]
            for col,prev in zip(('pre_b','pre_over','pre_collapsed'),('boundary','over_two','collapsed')):near(r[col],orig[prev])
            assert r['original']==objects[key(r)]['status'] and r['status']=='ok'
            assert float(r['profile'])>1e-6 and float(r['reload'])>0
            near(float(r['net'])*float(r['depth']),r['mesh']);near(r['mesh'],r['reload'])
            maxdiff.append(abs(float(r['analytic'])-float(r['reload'])))
        allw+=rows
        near(sum(float(r['reload']) for r in rows),q['volume'])
        volumes.append(q['volume']);valid.append(str(len(rows)))
    errs=[ratio(v,total) if total else '--' for v in volumes]
    tables['corrected'].append(row(site,*valid,float(total) if total else '--',*volumes,*errs))
    for mode in (['repair'] if site=='CRAS' else ['repair','transfer']):
        metrics=rd(here/f'{site}_{mode}.csv');diag=js(here/f'{site}_{mode}.json')
        assert len(metrics)==(4 if mode=='transfer' or site=='CRAS' else 8)
        for z in metrics:
            detail=diag[z['model']+'_'+z['extent']]
            n,m=int(z['ref_n']),int(z['n'])
            assert detail['mask']==(support[site] if z['extent']=='m1' else '')
            k=check(detail,n,m);near(k,z['tp']);near(200*k/(n+m),z['instance'])
            near(ratio(z['m'],z['ref_m']),z['error'])
            if m:near(f1(*detail['counts']),z['wall'])
            if mode=='repair' and site!='CRAS' and len(z['model'])==1:
                b=one(bmarks,site=site,volume=z['extent'],method=z['model'])
                for field in ['wall','instance','error']:near(z[field],b[field])
            if mode=='repair' and z['extent']=='full' and len(z['model'])>1:
                o=one(metrics,model=z['model'][0],extent='full')
                near(z['m'],sum(float(r['span']) for r in allw if r['site']==site and r['model']==o['model']))
                deltas.append([float(z[key])-float(o[key]) for key in ['wall','instance','error']])
            cases+=1
        if mode=='transfer':
            cells=[]
            for tag in ['RS','RC']:
                x=js(here/(tag+'.json'));assert x['state_tensors']==612
                it=one(x['outputs'],site=site)
                assert it['issues']==0 and it['n']==sum(t['walls'] for t in it['bands'])
                assert it['vox_sha']==log[site]['input']['vox_sha']
                j=one(metrics,model=tag,extent='full')
                assert int(j['n'])==it['n']
                y=one(metrics,model=tag,extent='m1')
                cells+=[j['n'],j['tp']]+[float(j[k]) for k in ['wall','instance','error']]+[float(y['instance'])]
            tables['learned'].append(row(site,*cells))
assert set(native)==indices and len(indices)==1141
def incidence(r):return any(int(r[k]) for k in ['pre_b','pre_over','pre_collapsed'])
assert sum(map(incidence,allw))==717
assert sum(int(r['cap_side_diff'])>0 for r in allw)==716
assert sum(r['original']!='ok' for r in allw)==709
assert sum(r['original']!='ok' and incidence(r) for r in allw)==701
assert sum(r['kind']=='simple' and incidence(r) for r in allw)==663
assert sum(r['level']=='0' for r in allw)==772
assert sum(int(r['holes']) for r in allw)==345 and sum(int(r['inner']) for r in allw)==166
assert sum(r['holes']!=r['inner'] for r in allw)==55
assert max(abs(float(r['analytic'])-float(r['reload'])) for r in allw)<1e-7
print('Wall checks',cases,'assignments and hit ratios. Fixed shells',len(allw),'levels',Counter(r['level'] for r in allw))
print('Symmetric difference',sum(float(i['sym_area']) for i in allw),'max fraction',max(float(i['sym_area'])/float(i['profile']) for i in allw))
print('Max absolute full-extent changes',np.max(np.abs(deltas),axis=0))
for site in ['CRAS','TUB1']:
    for k in [42,0,1,2]:
        r=rd(here/f'{site}_repeats{k}.csv')
        designs=rd(s3/f'{site}_factors.csv' if k==42 else here/f'{site}_s{k}.csv')
        scores=js(s3/f'{site}_scores.json' if k==42 else here/f'{site}_s{k}.json')['outputs']
        assert len(designs)==32 and len(set(t['bits'] for t in designs))==32
        bits={i['bits']:float(i['error']) for i in designs}
        for w in designs:
            o=scores[w.get('file',w.get('file_id'))]
            near(check(o,int(w['ref_n']),int(w['n'])),w['tp'])
            near(len(o['spans']),w['n']);near(w['error'],ratio(sum(o['spans']),w['ref_m']))
            near(w.get('instance',w.get('f1')),200*int(w['tp'])/(int(w['ref_n'])+int(w['n'])))
        for j,z in enumerate(r):
            w=one(designs,bits=str(j)*5)
            near(z['tp42'],w['tp']);near(z['n'],w['n']);near(z['m'],w.get('m',w.get('span_m')))
            if k!=42:assert z['mesh']==scores[w['file']]['reload']
            near(f1(*[int(z[i]) for i in ['hp','np','hr','nr']]),z['observed'])
        change=[]
        for j in [42,0,1,2,3,4]:
            we=[200*int(z['tp'+str(j)])/(int(z['n'])+int(z['reference'])) for z in r]
            change.append(we[1]-we[0])
        fac=[]
        for j in [2,3]:
            paired=[bits[u[:j]+'1'+u[j+1:]]-bits[u] for u in bits if u[j]=='0']
            assert len(paired)==16 and min(paired)>0
            fac.append(np.mean(paired))
        tables['seedcheck'].append(row(site,str(k),float(r[1]['observed'])-float(r[0]['observed']),bits['11111']-bits['00000'],change[0],min(change),max(change),*fac))
    for z in rd(here/f'{site}_control.csv'):
        details=js(here/f'{site}_control.json')[z['extra']]
        n=int(z['ref_n']);m=n+int(z['extra'])
        assert int(z['flagged'])==m-n and check(details,n,m)==n
        near(f1(*details['counts']),100);near(z['instance'],200*n/(m+n))
        near(z['error'],ratio(sum(details['spans']),z['ref_m']))
        near(z['volume_error'],ratio(sum(details['volumes']),z['ref_v']))
assert sum(int(z['flagged']) for z in rd(here/'flagged.csv'))==0
for tag in 'EC':
    vals=[float(i['metres']) for i in rd(here/'uvigo_grid.csv') if i['model']==tag]
    near(sum(vals),one(rd(s3/'balance.csv'),site='UVigo',model=tag)['unmatched_pred'])
print('PASS 256 factorial cells and eight endpoint pairs, six duplication controls and UVigo map.')
if args.rows:args.rows.write_text(json.dumps(tables,indent=2))
if args.tex:
    s=args.tex.read_text()
    for tab,lines in tables.items():
        table=s.split(r'\label{tab:'+tab+'}',1)[1].split(r'\end{table}',1)[0]
        for line in lines:assert line in table,(tab,line)
    print('PASS three additional tables.')

signed=rd(here/'signed_check.csv')
assert len(signed)==1141 and {key(i) for i in signed}==indices
for w in signed:
    assert float(w['native_signed'])>0 and int(w['directed_edges'])%2==0
    near(w['native_signed'],w['reloaded'])
veto=rd(here/'reference_exclusions.csv')
assert {(x['site'],x['index'],x['status']) for x in veto}=={(x['site'],x['index'],x['status']) for x in objects.values() if x['model']=='R' and x['status']!='ok'}
for volume,count in [('full',2),('m1',3)]:
    q=[z for z in rd(s3/'patch.csv') if z['site']!='TUB2' and z['volume']==volume]
    assert len(q)==5 and sum(float(z['wall_PminusC'])>0 and float(z['instance_PminusC'])>0 and float(z['error_PminusC'])<0 for z in q)==count
print('PASS signed volumes, reference exclusions and three-measure decisions.')
