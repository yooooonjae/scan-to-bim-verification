"""Paired ISPRS checks. No survey data or model geometry are read by this module."""
import csv,json,math,statistics as st,hashlib
from pathlib import Path
root=Path(__file__).resolve().parent
data=root/'data'
sites=['TUB1','TUB2','Fire-Brigade','UVigo','UoM','GM']
labels=['TUB1','TUB2','Fire Brigade','UVigo','UoM','GM']
primary=[0,2,3,4,5]
def f1(r,allref=False):
    s='_all' if allref else ''
    p,q=r['hp']/r['np'],r['hr'+s]/r['nr'+s]
    return 200*p*q/(p+q) if p+q else 0.
def reductions(records,surfaces,solve=False):
    rows={}
    for line in surfaces:
        x={k:int(v) if k not in ['site','scope','tag'] else v for k,v in line.items()}
        key=tuple(x[k] for k in ('site','scope','seed','tag','mm'))
        assert key not in rows
        assert 0<x['nr']<=x['nr_all'] and 0<=x['hp']<=x['np'] and 0<=x['hr']<=x['nr'] and x['hr']<=x['hr_all']<=x['nr_all']
        rows[key]=x
    assert len(rows)==248*len(records)
    summary=[]
    for rec in records:
        site=rec['site']; a=rec['input']; b=rec['exports']; n=rec['reference_n'];L=rec['reference_m']
        assert rec['geometry']['R']['counts']['IfcWall']==n
        assert a['records']>a['voxels']>0 and a['site']==site
        assert rec['geometry']['R']['schema']=='IFC2X3'
        z=dict(site=site,records=a['records'],voxels=a['voxels'],ref_n=n,ref_m=L,visible=100*rec['model']['visible']/rec['model']['total'],med_mm=1000*rec['model']['median'],p95_mm=1000*rec['model']['p95'])
        for t in 'EC':
            w=rec[t];m=w['n']
            assert b[t]['issues']==0 and b[t]['classes']['IfcWall']==m and b[t]['candidate_hash']==b['candidate_hash']
            assert rec['geometry'][t]['schema']=='IFC4' and rec['geometry'][t]['counts']['IfcWall']==m
            z[t+'n']=m;z[t+'m']=w['total'];z[t+'err']=100*abs(w['total']/L-1)
            z[t+'unmatched']=w['25']['unmatched_m']
            lookup={(i,j):v for i,j,v in w['positive']}
            assert all(0<=i<n and 0<=j<m and 0<v<=100.00001 for (i,j),v in lookup.items())
            for s in ['10','25','50']:
                q=w[s];p=q['pairs']
                assert q['tp']==len(p)==len(set(i for i,j in p))==len(set(j for i,j in p))
                assert all(lookup[i,j]>=int(s) for i,j in p)
                assert abs(q['f1']-200*len(p)/(m+n))<1e-9 and abs(q['matched_m']+q['unmatched_m']-w['total'])<1e-7
                z[t+'tp'+s]=len(p);z[t+'w'+s]=q['f1']
                if solve:
                    import numpy as np
                    from scipy.optimize import linear_sum_assignment
                    mat=np.zeros((n,m))
                    for (i,j),v in lookup.items():mat[i,j]=v
                    ii,jj=linear_sum_assignment(np.where(mat>=int(s),100-mat,1e6))
                    assert [[int(i),int(j)] for i,j in zip(ii,jj) if mat[i,j]>=int(s)]==p
        for k in ('err','w10','w25','w50','m','unmatched'):
            z['d'+k]=z['C'+k]-z['E'+k]
        for scope in ['model','wall']:
            for mm in [50,100]:
                for allref in [False,True]:
                    prefix=scope+str(mm)+('_all' if allref else '')
                    deltas=[]
                    for seed in [42]+list(range(30)):
                        x,y=[rows[site,scope,seed,t,mm] for t in 'EC']
                        assert x['nr']==y['nr'] and x['nr_all']==y['nr_all']
                        e,c=f1(x,allref),f1(y,allref)
                        if seed==42:
                            assert x['nr']==rec[scope]['visible'] and x['nr_all']==rec[scope]['total']
                            z['E'+prefix]=e;z['C'+prefix]=c;z['d'+prefix]=c-e
                        else:deltas.append(c-e)
                    for k,op in [('lo',min),('hi',max),('mean',st.mean),('sd',st.stdev),('pos',lambda v:sum(x>0 for x in v)),('zero',lambda v:sum(x==0 for x in v))]:
                        z[k+prefix]=op(deltas)
        if rec.get('scope'):
            g=rec['scope']
            assert g['site']==site and 0<=g['outside']<=g['voxels']==a['voxels']
            z['outside']=g['outside']
            for t in 'EC':
                assert 0<=g[t+'outside_n']<=rec[t]['n']-rec[t]['25']['tp']
                assert 0<=g[t+'outside_m']<=z[t+'unmatched']+1e-8
                for k in ['outside_n','outside_m']:z[t+k]=g[t+k]
        if rec.get('bounds') and rec.get('scope'):
            g=rec['bounds']
            assert z['outside']<=g['outside']<=z['voxels'] and g['site']==site
            z['box_outside']=g['outside']
            for t in 'EC':
                assert z[t+'outside_n']<=g[t+'outside_n']<=rec[t]['n']-rec[t]['25']['tp']
                assert z[t+'outside_m']<=g[t+'outside_m']<=z[t+'unmatched']+1e-8
                for k in ('outside_m','outside_n'):z[t+'box_'+k]=g[t+k]
        summary.append(z)
    return summary
def load(solve=False):
    return reductions(json.loads((data/'isprs_records.json').read_text()),list(csv.DictReader(open(data/'isprs_surface.csv'))),solve)
def tables(z):
    main=[];detail=[]
    for r,name in zip(z,labels):
        f=lambda k: f"{r[k]:.2f}"
        a=[name,f"{r['voxels']:,}",str(r['ref_n']),str(r['En']),str(r['Cn'])]+[f(t+k) for k in ('model100','err','w25') for t in 'EC']
        b=[name,f"{r['records']:,}",f"{r['visible']:.1f}",f"{r['med_mm']:.0f}",f"{r['p95_mm']:.0f}"]+[f(k) for k in ('ref_m','Em','Cm','Eunmatched','Cunmatched')]+[str(r[x+'tp25']) for x in 'EC']
        main.append(' & '.join(a)+r' \\')
        detail.append(' & '.join(b)+r' \\')
    return '\n'.join(main),'\n'.join(detail)
def direction(z):
    for i,r in enumerate(z):
        print(r['site'],*(f"{k} {r[k]:.2f}" for k in ['dmodel100','derr','dw25'] if k in r),r['posmodel100'])
    for k in ['dmodel100','derr','dw25','dwall100','dmodel100_all']:
        first=[z[i][k] for i in primary]
        avg=[st.mean([z[0][k],z[1][k]])]+first[1:]
        print(k,'primary, equal site weights with both TUB surveys',round(st.mean(first),3),round(st.mean(avg),3))
def verify(solve=False,tex=None):
    z=load(solve)
    assert len(z)==6 and [r['site'] for r in z]==sites
    assert all('box_outside' in r for r in z)
    entries=json.loads((data/'isprs_records.json').read_text())
    inventory=list(csv.DictReader(open(data/'isprs_files.csv')))
    assert inventory==[dict(site=r['site'],name=f['name'],bytes=str(f['bytes']),sha256=f['sha256']) for r in entries for f in r['input']['files']]
    with (data/'isprs_summary.csv').open() as f:
        saved=list(csv.DictReader(f))
    assert len(saved)==len(z)
    for r,s in zip(z,saved):
        assert r.keys()==s.keys() and s['site']==r['site']
        for k in list(r)[1:]:assert math.isclose(r[k],float(s[k]),abs_tol=1e-9,rel_tol=1e-10),(r['site'],k)
    for s in (root/'isprs/external/drivers.sha256').read_text().splitlines():
        h,p=s.split('  ');assert hashlib.sha256((root/'isprs/external'/p).read_bytes()).hexdigest()==h
    with (data/'isprs_buildings.csv').open() as f:
        grouped=list(csv.DictReader(f))
    assert len(grouped)==14
    for u,v in zip(grouped,summaries(z)):
        for key in v:
            if isinstance(v[key],str):assert u[key]==v[key]
            else:assert math.isclose(float(u[key]),v[key],abs_tol=1e-9)
    if tex is not None:
        for l,rows in zip(('transfer','details'),tables(z)):
            block=tex.split(r'\label{tab:'+l+'}')[1].split(r'\end{table}')[0]
            assert rows in block, 'ISPRS '+l
    main = [z[i] for i in primary]
    n = len(main)
    print(f"ISPRS, {n} buildings with TUB1 representing Braunschweig. Changes are current minus earlier.")
    for metric, label in [('dmodel100', 'observed surface F1 at 100 mm'),
                          ('dmodel100_all', 'unrestricted surface F1 at 100 mm'),
                          ('derr', 'absolute relative error in summed wall spans')]:
        delta = [r[metric] for r in main]
        print(f"  {label} rose in {sum(d > 0 for d in delta)}/{n}. Median change {st.median(delta):+.2f} pp.")
    worse = sum(r['dw25'] < 0 for r in main)
    print(f"  Wall instance F1 at 25% overlap fell in {worse}/{n}.")
    print('ISPRS: 6 surveys, 12 exports, 1488 surface count rows, 36 overlap assignments'+(' re-solved' if solve else ' checked'))


def summaries(z):
    """Unweighted five-building estimates, TUB sensitivity, and post-hoc influence diagnostics."""
    result=[]
    for mode in ['TUB1','TUB mean']:
        for k in ['dmodel100','dmodel100_all','dwall100','derr','dw10','dw25','dw50']:
            x=[z[i][k] for i in primary]
            a=[z[i]['derr'] for i in primary]
            if mode=='TUB mean':
                x[0]=st.mean([z[0][k],z[1][k]])
                a[0]=st.mean([z[0]['derr'],z[1]['derr']])
            leave=[st.mean(x[:j]+x[j+1:]) for j in range(5)]
            result.append(dict(group=mode,change=k,n=5,positive=sum(v>0 for v in x),
                        opposite_preferences=sum(u*v>0 for u,v in zip(x,a)) if k!='derr' else '',
                        mean=st.mean(x),median=st.median(x),omit_one_min=min(leave),omit_one_max=max(leave)))
    return result

if __name__=='__main__':verify();direction(load())
