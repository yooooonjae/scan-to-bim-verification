from pathlib import Path
import csv,json
def read(p):return list(csv.DictReader(open(p)))
old={(r['site'],r['volume']):r for r in read('work/S1/data/comparison_scores.csv') if r['method']=='C'}
out=[]
for s in ['TUB1','TUB2','Fire-Brigade','UVigo','UoM','GM']:
    for row in json.loads(Path('addition/'+s+'_P_results.json').read_text()):
        prior=old[s,row['volume']]
        rec={k:row[k] for k in ['site','volume','n','ref_n','tp','wall','instance','error']}
        for k in ['wall','instance','error']:rec[k+'_C']=float(prior[k]);rec[k+'_PminusC']=row[k]-rec[k+'_C']
        out.append(rec)
        print(s,row['volume'],*(f'{rec[k]:.2f}' for k in ['wall','instance','error','wall_PminusC','instance_PminusC','error_PminusC']))
for vol in ['full','m1']:
    r=[z for z in out if z['volume']==vol and z['site']!='TUB2']
    for k in ['wall','instance','error']:print(vol,k,'higher P:',sum(z[k+'_PminusC']>0 for z in r))
    print('discordant',sum(z['wall_PminusC']*z['error_PminusC']>0 for z in r))
with open('addition/patch.csv','w') as f:
    w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
for r in read('addition/totals.csv'):
    print(r['site'],r['model'],r['n'],r['valid'],*['%.2f'%float(r[k]) for k in ['area','area_err','span_err']])

