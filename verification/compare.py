"""Check the Cloud2BIM contrast and the scan/reference intersection from saved counts."""
import csv,math,json,sys,statistics,io,hashlib
from pathlib import Path
root=Path(__file__).resolve().parent
data=root/'data'
names=['TUB1','TUB2','Fire-Brigade','UVigo','UoM','GM']
def show(s):return s.replace('-',' ')
def f1(h):
    a,b,c,d=h
    assert 0<=a<=b and 0<=c<=d and b*d>0
    return 200*a*c/(a*d+b*c) if a*c else 0.
def records():return json.loads((data/'comparison.json').read_text())
def scores(z):
    out=[]
    for run in z:
        for k,v in run['views'].items():
            r=v['R']
            for t,x in v.items():
                if t=='R':continue
                row=dict(site=run['site'],volume=k,method=t,ref_n=r['n'],n=x['n'],
                         ref_m=r['span'],m=x['span'],error=100*abs(x['span']/r['span']-1),
                         ref_wall_area=r['wall_area'],wall_area=x['wall_area'],
                         wall=f1(x['wall']['42']),model=f1(x['model']['42']) if 'model' in x else '',
                         tp=len(x['pairs']) if 'pairs' in x else '',
                         instance=200*len(x['pairs'])/(x['n']+r['n']) if 'pairs' in x else '')
                out.append(row)
    return out
def tocsv(rows):
    f=io.StringIO(newline='')
    wr=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
    wr.writeheader();wr.writerows(rows)
    return f.getvalue()
def lookup(z):return {(r['site'],r['volume'],r['method']):r for r in scores(z)}
def changes(z):
    book=lookup(z)
    rows=[]
    for (s,k,t),r in book.items():
        for u in (('E',) if t=='C' else ('E','C') if t in ('N','B') else ()):
            a=book[s,k,u]
            vals={c:r[c]-a[c] if r[c]!='' else '' for c in ['wall','model','error','instance']}
            rows.append(dict(site=s,volume=k,contrast=t+'-'+u,**vals))
    return rows
def summaries(z):
    from statistics import mean,median
    c=changes(z)
    result=[]
    for mode in ('TUB1','TUB mean'):
        for k in ('full','m1','m05','m2','shift'):
            for comp in ['C-E','B-E','B-C','N-E','N-C']:
                g={w['site']:w for w in c if w['volume']==k and w['contrast']==comp}
                if not g:continue
                for measure in ['model','wall','error','instance']:
                    if any(a[measure]=='' for a in g.values()):continue
                    def vals(f):
                        w={s:r[f] for s,r in g.items()}
                        if mode=='TUB mean' and 'TUB2' in w and 'TUB1' in w:w['TUB1']=mean([w['TUB1'],w['TUB2']])
                        return [v for s,v in w.items() if s!='TUB2']
                    d=vals(measure);e=vals('error')
                    if not d:continue
                    result.append(dict(group=mode,volume=k,contrast=comp,change=measure,n=len(d),
                        increases=sum(x>0 for x in d),decreases=sum(x<0 for x in d),
                        opposite_preferences=sum(x*y>0 for x,y in zip(d,e)) if measure!='error' else '',
                        mean=mean(d),median=median(d)))
    return result
def tables(z):
    b=lookup(z);regions=[];walls=[]
    for item in z:
        name=item['site']
        m=item['support']['m1']
        def at(t,k,p):return b[name,p,t][k]
        def change(k,p):return at('C',k,p)-at('E',k,p)
        regions.append(' & '.join([show(name),f"{m['both']:,}",f"{m['reference']:,}",
            f"{at('E','ref_m','m1'):.2f}",*[f"{at(t,'m','m1'):.2f}" for t in 'EC'],
            *[f"{change('model',p):+.2f}" for p in ['full','m1']],
            *[f"{change('error',p):+.2f}" for p in ['full','m1']]])+r' \\')
        for j,t in enumerate('ECNB'):
            row=[show(name) if j==0 else '',t]
            if (name,'full',t) in b:
                for p in ['full','m1']:
                    r=b[name,p,t]
                    row.extend([str(r['n']),str(r['tp'])]+[f'{r[k]:.2f}' for k in ['wall','instance','error']])
            else:row+=['--']*10
            walls.append(' & '.join(row)+r' \\')
            if t=='B' and name!='GM':walls[-1]+='[2pt]'
    return '\n'.join(regions),'\n'.join(walls)
def verify(solve=False,tex=None):
    z=records()
    assert [x['site'] for x in z]==names
    old=json.loads((data/'isprs_records.json').read_text())
    src={(r['site'],r['tag'],r['scope']):[int(r[k]) for k in ['hp','np','hr_all','nr_all']] for r in
         csv.DictReader((data/'isprs_surface.csv').open()) if r['seed']=='42' and r['mm']=='100'}
    reused=additional=surface=0
    for x,y in zip(z,old):
        s=x['site']
        assert s==y['site'] and x['vox_sha']==y['input']['vox_sha']
        assert set(x['baseline'])=={'N','B'}
        active=set('REC')
        for t,h in x['baseline'].items():
            assert sum(h['counts'])==h['n']+h['omitted'] and len(h['counts'])==h['bands']
            if h['n']:
                assert h['issues']==0 and len(h['sha256'])==64
                active.add(t)
        full=x['views']['full']
        assert full['R']['n']==y['reference_n'] and math.isclose(full['R']['span'],y['reference_m'])
        assert set(x['views'])=={'full','m05','m1','m2','shift'}
        for k,row in x['views'].items():
            assert set(row)==active
            if k!='full':
                a=x['support'][k]
                assert 0<a['both']<=min(a['scan'],a['reference']) and len(a['digest'])==64
            for t,b in row.items():
                ref=row['R']
                assert 0<b['n']<=full[t]['n'] and 0<=b['span']<=full[t]['span']+1e-6
                assert 0<b['wall_area']<=b['area']+1e-6 and b['area']<=full[t]['area']+1e-6
                if t=='R':continue
                if t in 'NB':assert x['baseline'][t]['n']==full[t]['n']
                for sc in (['wall','model'] if t in 'EC' else ['wall']):
                    assert set(b[sc])==({'42','0','1','2','3','4'} if k=='m1' else {'42'})
                    for key,h in b[sc].items():
                        surface+=1
                        assert 0<=f1(h)<=100
                        if k=='full' and t in 'EC':assert src[s,t,sc]==h
                if k not in ('m1','full'):continue
                if k=='full' and t in 'EC':
                    assert b['pairs']==y[t]['25']['pairs'] and b['positive']==y[t]['positive']
                    assert math.isclose(b['span'],y[t]['total'])
                    reused+=1
                else:additional+=1
                matrix={(i,j):u for i,j,u in b['positive']}
                p=b['pairs'];n=ref['n'];m=b['n']
                assert len(matrix)==len(b['positive']) and all(0<=i<n and 0<=j<m and 0<u<=100.000001 for (i,j),u in matrix.items())
                assert all(matrix[i,j]>=25 for i,j in p) and all(len({r[idx] for r in p})==len(p) for idx in (0,1))
                if solve:
                    from scipy.optimize import linear_sum_assignment
                    cost=[[100-matrix[i,j] if matrix.get((i,j),0)>=25 else 1e6 for j in range(m)] for i in range(n)]
                    ii,jj=linear_sum_assignment(cost)
                    assert [[int(i),int(j)] for i,j in zip(ii,jj) if cost[i][j]<1e6]==p,(s,t,k)
    for file,rows in [('comparison_scores',scores(z)),('comparison_changes',changes(z)),('comparison_buildings',summaries(z))]:
        assert (data/(file+'.csv')).read_text()==tocsv(rows)
    assert (surface,additional,reused)==(340,32,12)
    assert [r['site'] for r in z if not r['baseline']['N']['n']]==['Fire-Brigade','GM']
    for t,discarded,built in [('N',2,80),('B',34,202)]:
        assert sum(x['baseline'][t]['omitted'] for x in z)==discarded
        assert sum(x['baseline'][t]['n'] for x in z)==built
    for r in z:
        v=r['views']['m1']
        ds=[f1(v['C']['model'][str(i)])-f1(v['E']['model'][str(i)]) for i in [42,0,1,2,3,4]]
        assert all(d*ds[0]>0 for d in ds)
    for f in ['baseline','measurement','plan']:
        for ln in (root/'comparison'/(f+'.sha256')).read_text().splitlines():
            sha,p=ln.split('  ')
            assert hashlib.sha256((root/'comparison'/p).read_bytes()).hexdigest()==sha
    if tex is not None:
        for key,v in zip(['region','externalwalls'],tables(z)):
            assert v in tex.split(r'\label{tab:'+key+'}')[1].split(r'\end{table}')[0],key
    print('Full and shared-region checks:',surface,'surface records,',additional,'additional assignments,',reused,'repeated controls.', 'SciPy solve.' if solve else 'Stored pairs.')
    for row in summaries(z):
        if row['group']=='TUB1' and row['volume']=='m1' and row['contrast']=='C-E':
            print(row['change'],'median change',round(row['median'],3),'increases',row['increases'],'of',row['n'])
if __name__=='__main__':
    if not __debug__:raise SystemExit('Checks require ordinary Python without -O')
    verify('--solve' in sys.argv)
