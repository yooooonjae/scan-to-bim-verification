"""Factorial contrasts in percentage points, including every conditional switch."""
from common import *
from itertools import combinations
def calculate(rows):
    outcomes={r['bits']:r for r in rows}
    assert len(outcomes)==32
    fs=['Offset','Tangent','Grouping','Openings','Shape']
    main=[];two=[]
    for metric in ['error','unmatched','tp','n','span_m','f1']:
        def value(b):return float(outcomes[b][metric])
        def on(b,i):return b[:i]+'1'+b[i+1:]
        for i,f in enumerate(fs):
            d=[value(on(b,i))-value(b) for b in outcomes if b[i]=='0']
            main.append(dict(site=rows[0]['site'],metric=metric,factor=f,from_E=d[0],to_C=d[-1],avg=sum(d)/16,lo=min(d),hi=max(d),n_nonzero=sum(abs(x)>1e-9 for x in d)))
        for i,j in combinations(range(5),2):
            d=[value(on(on(b,i),j))-value(on(b,i))-value(on(b,j))+value(b) for b in outcomes if b[i]==b[j]=='0']
            two.append(dict(site=rows[0]['site'],metric=metric,first=fs[i],second=fs[j],avg=sum(d)/8,lo=min(d),hi=max(d)))
    return main,two
if __name__=='__main__':
    ma=[];pairs=[]
    for name in ['CRAS','TUB1']:
        rows=list(csv.DictReader(open('addition/'+name+'_factors.csv')))
        m,p=calculate(rows)
        ma.extend(m);pairs.extend(p)
        for row in m[:5]:print(row)
        print(sorted(p[:10],key=lambda r:-abs(r['avg']))[:2])
    dump('addition/switches.csv',ma);dump('addition/interactions.csv',pairs)
