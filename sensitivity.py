"""Recompute the supplementary sensitivity analyses using only the Python standard library."""
from pathlib import Path
from statistics import mean,stdev
import math,json,csv
import aggregate as a

def split(r,threshold=25):
    accepted={j for i,j in r['assignment'][str(threshold)]['pairs']}
    eligible={j for i,j,value in r['positive_overlaps'] if value>=threshold}
    allj=set(range(len(r['spans'])))
    assert accepted<=eligible<=allj
    groups={'assigned':accepted, 'eligible_unassigned':eligible-accepted,
            'no_candidate':allj-eligible,'unassigned':allj-accepted,'all':allj}
    parts={}
    for name,idx in groups.items():
        parts[name+'_n']=len(idx)
        parts[name+'_m']=math.fsum(r['spans'][j]['oriented'] for j in sorted(idx))
    assert math.isclose(parts['assigned_m']+parts['unassigned_m'],parts['all_m'])
    assert math.isclose(parts['eligible_unassigned_m']+parts['no_candidate_m'],parts['unassigned_m'])
    return parts

def detail():
    out=[]
    for r in a.lines('wall_mesh.jsonl'):
        for k in (10,25,50):
            b=split(r,k)
            f=200*b['assigned_n']/(61+b['all_n'])
            assert round(f,2)==r['assignment'][str(k)]['f1']
            out.append(dict(method=r['method'],tag=r['tag'],cutoff_pct=k,mesh_f1_pct=a.fmt(f),
                            **{n:round(v,9) for n,v in b.items()}))
    return out

def apartments():
    items=a.read(a.E/'apartment_spans.csv')
    schema=a.read(a.E/'ifc_schema.csv')
    def group(b,t,mode):
        rows=a.filt(items,building=b,tag=t,mode=mode)
        assert [int(i['index']) for i in rows]==list(range(len(rows)))
        assert all(float(i['span_m'])>0 for i in rows)
        assert len({i['ifc_sha256'] for i in rows})==1
        if t!='reference':
            p=f'apt_{t}/ifc/{b}_{mode}.ifc'
            info=a.first(schema,path=p)
            assert info['sha256']==rows[0]['ifc_sha256'] and len(rows)==int(info['IfcWall'])
        return [float(i['span_m']) for i in rows]
    out=[]
    for b in ['ApartmentC','ApartmentD']:
        ref=group(b,'reference','reference')
        assert len(ref)==a.apartment(b,'Input')['gt_count']
        assert group(b,'legacy','Baseline_PerRoom')==group(b,'current','Baseline_PerRoom')
        for v in ['Input','Legacy','Current']:
            spans=group(b,'current' if v=='Input' else v.lower(),'Baseline_PerRoom' if v=='Input' else 'Phase24B_Merged')
            assert len(spans)==a.apartment(b,v)['pred_count']
            out.append(dict(building=b,variant=v,reference=math.fsum(ref),span=math.fsum(spans),
                            error=100*abs(math.fsum(spans)/math.fsum(ref)-1)))
    return out

def surface():
    records=a.read(a.E/'surface_resampling.csv')
    assert len(records)==124
    out=[]
    for seed in [42]+list(range(30)):
        for mm in [50,100]:
            sums=[];sizes=set()
            for tag in ['legacy','current']:
                entry,=a.filt(records,seed=str(seed),tag=tag,mm=str(mm))
                p,P,r,R,g=[int(entry[k]) for k in ('hp','np','hr','nr','ref_total')]
                assert 0<p<=P<=30000 and 0<r<=R<=g<=30000
                sizes.add((R,g))
                f=200*p*r/(p*R+r*P)
                assert abs(f-float(entry['f1']))<1e-9
                if seed==42:assert round(f,2)==a.cr('Original',tag)[f'obs_f1_{mm}mm']
                sums.append(f)
            assert len(sizes)==1
            out.append(dict(seed=seed,mm=mm,earlier=sums[0],current=sums[1],delta=sums[1]-sums[0]))
    return out

def stats():
    methods=a.cr_methods+['Bisection','RD']
    data=a.read(a.E/'surface_panel.csv')
    assert len(data)==868
    index={(r['method'],int(r['seed']),r['tag'],int(r['mm'])):r for r in data}
    assert len(index)==len(data)
    for item in a.read(a.E/'surface_resampling.csv'):
        assert dict(method='Original',**item)==index['Original',int(item['seed']),item['tag'],int(item['mm'])]
    surface()
    inputs=a.cm+a.lines('bridge_ifc.jsonl')
    out=[]
    for m in methods:
        for mm in [50,100]:
            ds=[]
            for seed in [42]+list(range(30)):
                vals=[]
                for t in ['legacy','current']:
                    row=index[m,seed,t,mm]
                    hit,n,found,num,full=[int(row[k]) for k in ('hp','np','hr','nr','ref_total')]
                    assert 0<hit<=n<=30000 and 0<found<=num<=full<=30000
                    assert row['nr']==index['Original',seed,'legacy',50]['nr']
                    if mm==100:
                        other=index[m,seed,t,50]
                        assert int(other['hp'])<=hit and int(other['hr'])<=found
                        assert other['np']==row['np']
                    f=200*hit*found/(hit*num+n*found)
                    assert abs(f-float(row['f1']))<1e-9
                    if seed==42:assert round(f,2)==a.first(inputs,method=m,tag=t)[f'obs_f1_{mm}mm']
                    vals.append(f)
                if seed!=42:ds.append(vals[1]-vals[0])
            assert len(ds)==30
            out.append(dict(method=m,mm=mm,mean=mean(ds),sd=stdev(ds),lo=min(ds),hi=max(ds),positive=sum(x>0 for x in ds)))
    return out

def tables():
    d=detail()
    parts=[]
    for t,label in [('legacy','Earlier'),('current','Current')]:
        z=a.first(d,method='Original',tag=t,cutoff_pct=25)
        row=[label]
        for n in ['assigned','eligible_unassigned','no_candidate','unassigned','all']:
            row.extend([z[n+'_n'],a.fmt(z[n+'_m'])])
        parts.append(row)
    sr=[]
    ss=stats()
    for m in a.cr_methods+['Bisection','RD']:
        row=[a.display[m]]
        for mm in [50,100]:
            r=a.first(ss,method=m,mm=mm)
            row.extend([a.fmt(r[k]) for k in ['mean','sd','lo','hi']]+[r['positive']])
        sr.append(row)
    return dict(PARTROWS=a.table(parts),SENSROWS=a.table(sr))

def verify():
    summary=detail()
    with open(a.E/'span_partition.csv') as src:
        assert list(csv.DictReader(src))==[{k:str(v) for k,v in r.items()} for r in summary]
    e,c=[a.first(summary,method='Original',tag=t,cutoff_pct=25)for t in ['legacy','current']]
    assert abs(c['assigned_m']-e['assigned_m'])<1
    assert [a.fmt(c[k+'_m']-e[k+'_m']) for k in ['no_candidate','unassigned','all']]==['135.52','173.53','172.90']
    assert c['no_candidate_n']==33 and c['eligible_unassigned_n']==6
    assert [(i['mm'],i['positive']) for i in stats() if i['method']=='Original']==[(50,22),(100,25)]
    for k in [10,25,50]:
        for t in ['legacy','current']:
            b,r=[float(a.first(summary,method=m,tag=t,cutoff_pct=k)['mesh_f1_pct']) for m in ['Bisection','RD']]
            assert (r>b if k==10 else b>r)
            print('Overlap',k,t,'Bisection',b,'RD-MCAQ',r)
    print('42 span partitions, eight apartment exports and two apartment references checked.')
    print('Verified 868 rows at two distances across 14 fixed models. Seed 42 and 30 repeat draws per model.')
    for b in apartments():print(b)
    print(tables()['PARTROWS'])
if __name__=='__main__':verify()
