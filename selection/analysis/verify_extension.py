"""Verification of list optima, secondary quantities and BIM-Edit outcomes."""
from collections import Counter
from math import ceil

def verify_extension(read):
    B,E,I,C=map(read,('budgets','external','external_inputs','cut'))
    assert [len(q) for q in (B,E,I,C)]==[768,24,37,24]
    rules=['joint','lower','near','distance','one','reverse','upper','wall_mm']
    by=lambda r:(r['site'],r['model'])
    keys=sorted(set(map(by,B)))
    assert len(keys)==24
    lookup={(by(r),r['budget'],r['rule']):r for r in B}
    assert len(lookup)==len(B)
    cuts={by(c):c for c in C}
    for m in keys:
        for budget in ('ten','five','twenty','pair'):
            j=lookup[m,budget,'joint']
            n=j['n']
            expected={'ten':ceil(.1*n),'five':ceil(.05*n),'twenty':ceil(.2*n),'pair':2}
            if budget=='ten':
                assert (j['floor'],j['k'])==(cuts[m]['floor'],cuts[m]['k'])
            for method in rules:
                r=lookup[m,budget,method]
                assert n==r['n'] and r['k']==expected[budget] and r['X']==j['X']
                assert 0<=r['matched_slots']<=r['k']
                assert r['additive']<=r['floor']<=r['one']<=r['ceiling']<=r['X']
                assert r['radius100']>=r['floor']>=r['radius200']
                assert j['floor']>=r['floor']
                for tag in ['total_','surface_']:
                    vals=[float(r[tag+x]) for x in ['all','50','100','200']]
                    assert vals==sorted(vals,reverse=True) and vals[-1]>=0
                if r['matched_slots']==r['k']:
                    assert all(j[k]==r[k] for k in ('floor','ceiling','surface_100','replicate'))
    def sample(rule,budget='ten',secondary=False):
        return [lookup[m,budget,rule] for m in keys if (m[0]=='TUB2')==secondary]
    def diff(other,budget='ten',field='floor',secondary=False):
        d=[round(float(x[field])-float(y[field]),6) for x,y in
           zip(sample('joint',budget,secondary),sample(other,budget,secondary),strict=True)]
        return (round(sum(d),1),sum(x>0 for x in d),sum(x==0 for x in d),sum(x<0 for x in d))
    expected=[
      (1890853,1934824,0,13159.4,0,20,0),
      (1871846,1907497,2,13169.2,1,18,1),
      (1871800,1907158,3,13075.7,2,17,1),
      (1834281,1964214,7,12921.4,6,13,1),
      (1828623,1941779,7,12813.1,6,13,1),
      (1827671,1972650,8,12935.7,6,12,2),
      (1825242,1967042,9,12899.2,7,11,2),
      (1537690,1690404,18,12934.5,13,2,5)]
    for method,target in zip(rules,expected,strict=True):
        q=sample(method)
        assert len(q)==20 and sum(r['k'] for r in q)==178 and sum(r['n'] for r in q)==1673
        a,b=[sum(t[k] for t in q) for k in ('floor','ceiling')]
        area=round(sum(float(r['surface_100']) for r in q),1)
        assert (a,b,diff(method)[1],area,*diff(method,field='surface_100')[1:])==target
    assert sum(r['one'] for r in sample('one'))==1924755
    assert sum(a['one']==b['floor'] for a,b in zip(sample('one'),sample('lower')))==7
    assert sum(a['k']==a['matched_slots'] for a in sample('lower'))==18
    assert diff('one')==(62230,7,13,0) and diff('distance')[0]==56572
    assert [diff('one',field=k)[0] for k in ('radius100','radius200','surface_100')]==[66171,60475,346.3]
    assert diff('one',field='radius100')[-1]==1
    assert [diff('lower',field=k)[0] for k in ('surface_50','surface_100','surface_200','replicate')]==[24.5,-9.8,-72.7,-9.3]
    assert [diff('lower',k)[0] for k in ('pair','five','ten','twenty')]==[0,147,19007,47058]
    assert diff('lower',secondary=True)==(0,0,4,0)
    for site,delta,area in [('UVigo',18811,-41.4),('GM',196,31.6)]:
        a,b=[lookup[(site,'C'),'ten',s] for s in ('joint','lower')]
        assert a['floor']-b['floor']==delta
        assert round(float(a['surface_100'])-float(b['surface_100']),1)==area
        if site=='UVigo':
            assert [a[k] for k in ('k','floor','additive','largest','extra_solves')]==[14,193179,154848,22,408]
    print('Table 4, Fig. 5, budget sensitivity, independent cut optima and mesh results passed')
    assert len(set(r['file'] for r in I))==37 and sum(r['measured'] for r in I)==1205
    assert not any(r['excluded'] for r in I)
    pairs={(r['old_file'],r['new_file']) for r in E}
    assert len(pairs)==24 and len({a for a,b in pairs})==20 and len({tuple(sorted(p)) for p in pairs})==22
    assert Counter(r['scene'] for r in E)=={'A':12,'R':12}
    assert Counter(r['kind'] for r in E)==dict(create=8,delete=8,length=4,thickness=2,rotate=2)
    assert Counter(r['span_status'] for r in E)==dict(miss=23,tied=1)
    assert sum(r['kind']=='delete' and r['added']==1 for r in E)==1
    for r in E:
        for side in ('old','new'): assert I[r[side+'_file']]['measured']==r[side+'_n']
        for v in ('one','lower','upper','near'):
            expected={'rotate':'tied','thickness':'none'}.get(r['kind'],'unique')
            assert r[v+'_status']==expected
            if expected=='tied':assert r[v+'_top_targets']==r[v+'_ties']==2
            if expected=='none':assert r[v+'_max_mm']==0
    print('External pairs, identifiers by file index and localization outcomes passed')
