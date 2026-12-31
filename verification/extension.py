"""Paired downstream study, computed from stored assignment inputs and outcomes."""
import aggregate as a
from statistics import mean
from collections import Counter
mesh=a.lines('wall_mesh.jsonl')
dist=a.lines('centres.jsonl')
models=a.lines('bridge_ifc.jsonl')
cloud=a.lines('bridge_cloud.jsonl')
ref=a.js(a.E/'wall_reference.json')
tags=['legacy','current']
new=['Bisection','RD']
def get(rows,m,t):return a.first(rows,method=m,tag=t)
def oriented(r):return sum(s['oriented'] for s in r['spans'])
def err(r):return 100*abs(oriented(r)/oriented(ref)-1)
def match(r,t=25):return r['assignment'][str(t)]
def tables():
    body=[]; obj=[]; link=[]
    for m in a.cr_methods:
        e,c=(a.cr(m,t) for t in tags)
        body.append([a.display[m],e['wall_pred'],c['wall_pred'],e['wall_tp'],c['wall_tp']]+
             [a.fmt(r[k]) for k in ['wall_f1_pct','obs_f1_50mm','obs_f1_100mm','total_wall_len_err_pct'] for r in [e,c]])
        w=[get(mesh,m,t) for t in tags]
        obj.append([a.display[m]]+[match(r)[k] for k in ['tp','excess'] for r in w]+
             [a.fmt(match(r)['f1']) for r in w]+[a.fmt(r['wall_surface']['100']['f1']) for r in w]+[a.fmt(err(r)) for r in w])
    for m in new:
        s=a.first(cloud,method=m)
        for t,lab in zip(tags,['E','C']):
            w=get(mesh,m,t);e=get(models,m,t)
            link.append([a.display[m],lab]+[a.fmt(s[k]) for k in [a.mainf,a.f50,a.planf]]+
               [e['wall_pred'],match(w)['tp'],*[a.fmt(match(w,k)['f1']) for k in [10,25,50]],a.fmt(e['obs_f1_50mm']),a.fmt(e['obs_f1_100mm']),a.fmt(err(w))])
    return dict(CRASROWS=a.table(body),MESHROWS=a.table(obj),LINKROWS=a.table(link))
def verify(exact=False):
    if exact:
        from scipy.optimize import linear_sum_assignment
    assert len(mesh)==len(dist)==14 and len(cloud)==2 and len(models)==4 and len(ref['spans'])==61
    def near(x,y,t=.005001):assert abs(x-y)<=t,(x,y)
    schema=a.read(a.E/'ifc_schema.csv')
    assert len(set(i['path'] for i in schema))==len(schema)==24 and all(i['issues']=='0' for i in schema)
    for t in tags:
        for r in a.js(a.E/('apt_'+t+'.json'))['instances']:
            item=a.first(schema,path='apt_'+t+'/ifc/'+r['building']+'_'+r['mode']+'.ifc')
            assert int(item[r['ifc_class']])==r['pred_count']
            near(200*r['tp']/(r['pred_count']+r['gt_count']),r['f1_pct'])
    for s in cloud:
        assert s['n']==1180275 and s['seed']==42
        for mm in (20,50):
            for typ,classes in [('complex',['IfcColumn','IfcStairFlight','IfcDoor','IfcWindow']),('planar',['IfcWall','IfcSlab'])]:
                k=f'f1_{mm}mm'
                near(mean(s['per_class'][c][k] for c in classes),s[typ+'_'+k],1e-9)
    assert len({tuple(r['grid_origin']) for r in models})==1
    for m in a.cr_methods+new:
        for t in tags:
            r=get(mesh,m,t);e=get(a.cm+models,m,t);g=get(dist,m,t);n=len(r['spans'])
            assert e['input_sha256']==r['input_sha256']==get(mesh,m,'current')['input_sha256']
            if m in new:assert e['input_sha256']==a.first(cloud,method=m)['input_sha256']
            item=a.first(schema,path='cras_'+t+'/cras_ifc4_'+m.lower()+'.ifc')
            assert n==e['wall_pred']==int(item['IfcWall']) and r['sha256']==item['sha256']
            near(sum(i['xy'] for i in r['spans']),e['wall_sum'],.01)
            near(100*abs(e['wall_sum']/e['gt_sum']-1),e['total_wall_len_err_pct'])
            assert len(g['cost_m'])==61 and all(len(row)==n for row in g['cost_m'])
            assert len(g['pairs'])==min(61,n)
            assert sum(g['cost_m'][i][j]<=.80 for i,j in g['pairs'])==g['tp']==e['wall_tp']
            near(200*g['tp']/(61+n),e['wall_f1_pct'])
            if exact:
                ii,jj=linear_sum_assignment(g['cost_m'])
                assert list(map(list,zip(ii,jj)))==g['pairs']
            score={(i,j):v for i,j,v in r['positive_overlaps']}
            for cutoff in [10,25,50]:
                u=match(r,cutoff);p=u['pairs']
                assert all(score[i,j]>=cutoff for i,j in p)
                assert len({i for i,j in p})==len(p)==len({j for i,j in p})==u['tp']
                assert u['fn']==61-len(p) and u['fp']==n-len(p)
                near(200*len(p)/(61+n),u['f1'])
                hits=Counter(i for (i,j),v in score.items() if v>=cutoff)
                assert sum(x-1 for x in hits.values())==u['excess']
                if exact:
                    cost=[[100-score[i,j] if score.get((i,j),0)>=cutoff else 1e6 for j in range(n)] for i in range(61)]
                    ii,jj=linear_sum_assignment(cost)
                    assert [[x,y] for x,y in zip(ii,jj) if cost[x][y]<1e6]==p
            for w in r['wall_surface'].values():
                near(200*w['hp']*w['hr']/(w['hp']*w['nr']+w['hr']*w['np']),w['f1'])
    for typ,n in [(a.comp,11),(a.plan,7)]:
        sd=a.filt(a.storage,codec=a.standard,group_type=typ)
        assert len(sd)==n
        assert all(float(i['f1_20mm'])>float(a.first(a.storage,scene=i['scene'],codec=a.hybrid,ifc_class=i['ifc_class'])['f1_20mm']) for i in sd)
    print("CRAS Lab, one building. The next five counts compare mergers across five input variants.")
    for name in ['obs_f1_50mm','obs_f1_100mm']:
        print(name,'increases out of 5:',sum(a.cr(m)[name]>a.cr(m,'legacy')[name] for m in a.cr_methods))
    for k in (10,25,50):
        print('Mesh F1 increases out of 5 at',k,sum(match(get(mesh,m,'current'),k)['f1']>match(get(mesh,m,'legacy'),k)['f1'] for m in a.cr_methods))
    assert all(err(get(mesh,m,'legacy'))<err(get(mesh,m,'current')) for m in a.cr_methods+new)
    print('CRAS Lab records checked for reloaded IFCs, point scores, wall surfaces and matching decisions.', '56 assignment problems solved again.' if exact else 'Use --solve for Hungarian replay.')
