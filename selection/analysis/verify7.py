"""Check the supplementary sites, leave-one-building-out ranges and list uniqueness."""
def check7(read):
    a,m,t,s=[read(f) for f in ('additional','additional_inputs','ties','screen')]
    assert (len(a),len(m),len(t),len(s))==(6,9,20,30)
    key=lambda r:(r['site'],r['model'])
    manifest={key(r):r['walls'] for r in m}
    assert len(manifest)==9 and len({r['sha256'] for r in m})==9
    expected=[(3,43075,43075,43075,43075),(6,54505,54575,62108,62108),
              (5,13036,12682,20562,20562),(5,17022,17022,20562,20562),
              (8,23461,21657,27283,27572),(8,21657,22560,27283,27283)]
    keys=['k','one','distance','lower','joint']
    assert [tuple(r[k] for k in keys) for r in a]==expected
    assert [sum(r[k] for r in a) for k in ['n']+keys]==[327,35,172756,171571,200873,201162]
    assert sum(r['joint']>r['one'] for r in a)==5
    assert sum(r['joint']>r['lower'] for r in a)==1
    assert all(r['n']==manifest[key(r)] and r['k']==(r['n']+9)//10 and r['joint']==r['cut'] for r in a)
    z=[r for r in read('budgets') if r['budget']=='ten']
    table={(key(r),r['rule']):r for r in z}
    assert len(set(map(key,s)))==30 and len(set(map(key,t)))==20
    for r in t:
        j=table[key(r),'joint']
        assert r['site']!='TUB2' and r['k']==j['k'] and r['floor']==j['floor'] and not r['replaced']
        assert float(r['area_min'])==float(r['area'])==float(r['area_max'])==float(j['surface_100'])
    add={key(r):r for r in a}
    primary=[r for r in s if r['site']!='TUB2' and key(r) not in add]
    for r in s:
        if key(r) in add:
            row=add[key(r)]
            assert (row['joint'],row['lower'])==(r['opt'],r['greedy'])
        else:
            assert (table[key(r),'joint']['floor'],table[key(r),'lower']['floor'])==(r['opt'],r['greedy'])
        assert 0<=r['sumlo']<=r['greedy']<=r['opt']<=r['upper']
        assert r['certified']==(r['greedy']==r['upper']) and r['no_solve']==(r['sumlo']==r['upper'])
    assert sum(r['no_solve'] for r in primary)==sum(r['certified'] for r in primary)==13
    assert sum(r['certified'] for r in s if r['site']=='TUB2')==3
    assert sum(r['certified'] for r in s if key(r) in add)==sum(r['certified'] for r in s if r['site']=='CRAS')==2
    for site,d1,d2 in [('TUB1',51154,19007),('Fire-Brigade',52439,19007),('UVigo',48958,196),('UoM',41710,19007),('GM',54659,18811)]:
        kept=[r for r in primary if r['site']!=site]
        assert len(kept)==16
        assert [sum(r['opt']-table[key(r),rule]['floor'] for r in kept) for rule in ('one','lower')]==[d1,d2]
    print('All six supplementary exports, 20 list uniqueness checks, 30 screening outcomes and five building omissions passed')
