"""Recalculate the reported quantities from exported numeric summaries, without survey access."""
from pathlib import Path
import csv,statistics as st,hashlib
here=Path(__file__).resolve().parent
def read(stem):
    with (here/'results'/(stem+'.csv')).open() as fp:
        return [{k:int(v) if v.isdigit() else v for k,v in r.items()} for r in csv.DictReader(fp)]
def totals(rows,keys):
    return [sum(r[k] for r in rows) for k in keys.split()]
def check():
    if not __debug__: raise SystemExit('Run without -O')
    control,field,orders,stress,profile,pairs,timing=map(read,['controls','field','reorders','stress','profile','pairs','timing'])
    assert list(map(len,(control,field,orders,stress,profile,pairs,timing)))==[298,288,160,189,3001,4,120]
    assert len(read('control_inputs'))==3 and len(read('field_inputs'))==30
    for r in control+field+stress:
        R,P,M,D,X,H=map(r.get,'RPMDXH')
        assert D==R-M and X==P-M and H==min(D,X)
        assert r['net']==abs(P-R) and D+X==r['gross']==r['net']+2*H
        pooled=min(R,P)-min(R-r['D_near'],P-r['X_near'])
        assert 0<=pooled<=H and r.get('pooled',pooled)==pooled
        r['pooled']=pooled
    for edit in ('balanced','offset'):
        a=[r for r in control if r['edit']==edit]
        assert len({(r['site'],r['source']) for r in a})==149
        for r in a:
            assert r['split']==r['net']==r['clone_lower']==r['clone_reverse']==0
            assert r['clone_one']==r['X']==r['clone_group_mm']==r['clone_shared']>0
            assert 0<r['source_lower']<=r['source_one']<=r['source_upper']<=r['L']
        for site,expected in zip(('Anoeta','Jolastokieta','Longyearbyen'),([77,42,74,42,50,74,74],[11,8,11,8,10,11,11],[61,53,61,53,57,61,61])):
            subset=[r for r in a if r['site']==site]
            assert [sum(r[k]==r['L'] for r in subset) for k in 'L pooled H source_lower source_one source_upper clone_group_mm'.split()]==expected
        assert sum(r['source_one']!=r['source_reverse'] for r in a)==42
        assert sum(r['source_reverse']==r['L'] for r in a)==118
        if edit=='balanced': assert sum(r['clone_size']==2 for r in a)==103
        assert sorted(r['L']-r['H'] for r in a if r['L']!=r['H'])==[100,100,291]
    print('Table 1 and control allocations passed')
    for shift,target in zip((0,100,200),([47,426],[64,837],[194965,194819])):
        a=[r for r in stress if r['shift']==shift and r['intervention']=='multiple']
        assert len(a)==60
        assert [round(st.mean(abs(r[k]-r['true_H']) for r in a)) for k in ['H','pooled']]==target
    assert any(r['site']=='Anoeta' and r['intervention']=='identity' and r['shift']==200 and r['H']==371960 for r in stress)
    for r in field:
        assert r['residual']==r['individual']+r['shared']==r['D' if r['side']=='ref' else 'X']
        assert r['flips']<=r['switch']<=r['variable']<=r['walls']
        assert r['positive']==r['forced']+r['optional']
    primary=[r for r in field if r['site']!='TUB2' and r['setting']=='base']
    a=[r for r in primary if r['side']=='pred']
    assert len(a)==20 and all(r['gross']>r['R'] for r in a)
    assert [sum(r[k]>0 for r in a) for k in ['variable','switch']]==[17,14]
    assert sum(r['H']>r['pooled'] for r in a)==19
    assert round(st.median(100*(r['H']-r['pooled'])/r['R'] for r in a),2)==.16
    assert round(st.median(100*r['shared']/r['residual'] for r in a),1)==4.1
    for site,target in zip(['TUB1','Fire-Brigade','UVigo','UoM','GM'],[
          [216,32,6,15,611497,34010],[386,99,18,36,1255223,191468],[319,81,21,18,1602652,246432],
          [233,46,19,18,753974,72599],[519,68,9,25,1642236,60105]]):
        assert totals([r for r in a if r['site']==site],'walls variable switch contested X shared')==target
    assert totals(a,'walls variable switch groups contested X shared individual positive optional changed')==[1673,326,73,1453,112,5865582,604614,5260968,1578,58,312]
    assert totals([r for r in primary if r['side']=='ref'],'walls variable switch D shared')==[1256,27,12,2478495,9708]
    assert [totals([r for r in a if r['model']==k],'walls variable') for k in 'ECBP']==[[372,92],[511,171],[157,4],[633,59]]
    for key,target in zip(['base','near100','near200','step50','angle5','angle20'],[
        [326,73,33,5865582,604614],[188,30,12,6319540,369748],[429,114,60,5486828,785013],
        [330,78,31,5840836,615953],[279,65,31,5910976,575507],[371,80,36,5827300,629707]]):
        assert totals([r for r in field if r['site']!='TUB2' and r['setting']==key and r['side']=='pred'],'variable switch flips X shared')==target
    assert totals([r for r in field if r['site']=='TUB2' and r['setting']=='base' and r['side']=='pred'],'walls variable switch')==[400,91,34]
    print('Tables 2 and 3, translations and field totals passed')
    for i,j in zip(pairs[::2],pairs[1::2]):
        assert i['lower']+j['upper']==i['group_mm']==i['upper']+j['lower']
        assert i['shared']==i['group_mm']-i['lower']-j['lower']
    for t,r in enumerate(profile):
        assert t==r['tau'] and 0<=r['always']<=r['sample_min_count']<=r['sample_max_count']<=r['possible']<=1673
    for t,target in zip([0,100,500,1000],[[1520,73,46],[1460,97,88],[1325,135,133],[1149,133,129]]):
        subset=[r for r in orders if r['side']=='pred' and r['tau']==t]
        r=profile[t]
        assert totals(subset,'always sometimes flip_all')==target==[r['always'],r['possible']-r['always'],r['sample_max_count']-r['sample_min_count']]
        assert totals(subset,'unequal full_range')==[324,173]
    print('Figures 3 and 4, order sampling and decision thresholds passed')
    for key,expected in [('base_ms',4.49),('interval_ms',12.76)]:
        groups={(r['site'],r['model']) for r in timing}
        ms=[st.median(float(r[key]) for r in timing if (r['site'],r['model'])==g) for g in groups]
        assert len(groups)==20 and round(st.median(ms),2)==expected
        print(key,'median min max',*[round(x,2) for x in (st.median(ms),min(ms),max(ms))])
    from verify_extension import verify_extension
    verify_extension(read)
    from verify7 import check7
    check7(read)
    group=read('vigo_group')
    assert len(group)==5 and [r['role'] for r in group]==['retained']+['added']*4
    assert {(r['five_floor_mm'],r['five_credit_mm'],r['reference_count']) for r in group}=={(67818,12398,1)}
    assert totals(group,'span_mm lower_mm')==[80216,29487]
    assert 80216-12398==67818
    V={r['rule']:r for r in read('budgets') if (r['site'],r['model'],r['budget'])==('UVigo','C','ten')}
    assert V['joint']['floor']-V['joint']['additive']==67818-29487
    assert V['joint']['floor']-V['lower']['floor']==18811
    print('Five-wall example verified against the 14-wall totals')
    if (here/'SHA256SUMS').exists():
        for line in (here/'SHA256SUMS').read_text().splitlines():
            h,path=line.split('  ',1)
            assert hashlib.sha256((here/path).read_bytes()).hexdigest()==h,path
        print('Archive checksums passed')
if __name__=='__main__': check()
