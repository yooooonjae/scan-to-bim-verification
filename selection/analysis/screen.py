"""Sufficient test for optimality of ranking individual minima."""
from budget import minimum,rank
from collections import defaultdict

def bound(rows,k):
    groups=defaultdict(list)
    for w in rows: groups[w['group']].append(w)
    dp=[0]
    for group in groups.values():
        a=group[0]['shared']
        lo=sorted((z['lower'] for z in group),reverse=True)
        hi=sorted((z['upper'] for z in group),reverse=True)
        low=high=0
        local=[0]
        for j in range(min(k,len(lo))):
            low+=lo[j]
            high+=hi[j]
            local.append(low if j==0 else min(low+a,high))
        new=[-1]*min(k+1,len(dp)+len(local)-1)
        for left,val in enumerate(dp):
            for right,item in enumerate(local):
                if left+right>k:break
                new[left+right]=max(new[left+right],val+item)
        dp=new
    return dp[k]

def screen(net,rows,k):
    S=rank([x['lower'] for x in rows],k)
    sumlo=sum(rows[j]['lower'] for j in S)
    upper=bound(rows,k)
    exact=sumlo if sumlo==upper else minimum(net,S)
    assert sumlo<=exact<=upper
    return S,dict(sumlo=sumlo,greedy=exact,upper=upper,
                  certified=int(exact==upper),no_solve=int(sumlo==upper))

def run(base,patch,band,hl,apt,out):
    from study import get,save,SITES,compare,read_axes,np
    from budget import network
    from verify import read
    from additional import sites
    records=[]
    def data():
        B=read('budgets')
        for site in SITES:
            a=get(base/site/'ref.ifc',site,'R',[])
            for tag,root in [('E',base),('C',base),('B',band),('P',patch)]:
                b=get(root/site/(tag+'.ifc'),site,tag,[])
                known={r['rule']:r for r in B if (r['site'],r['model'],r['budget'])==(site,tag,'ten')}
                yield site,tag,a,b,known['joint']['k'],known['joint']['floor'],known['lower']['floor']
        for site,R,T,exports in sites(base/'CRAS',hl,apt):
            a,ex,_=read_axes(R,T)
            assert not ex
            for tag,path in exports:
                b=get(path,site,tag,[])
                d=next(r for r in read('additional') if (r['site'],r['model'])==(site,tag))
                yield site,tag,a,b,d['k'],d['joint'],d['lower']
    for site,tag,a,b,k,opt,greedy in data():
        _,_,x=compare(a,b)
        S,r=screen(network(b,a),x,k)
        assert greedy==r['greedy']<=opt<=r['upper']
        records.append(dict(site=site,model=tag,k=k,opt=opt,**r))
        print(site,tag,k,greedy,opt,r['upper'],r['certified'],r['no_solve'],flush=True)
        save(out/'screen.csv',records)
if __name__=='__main__':
    import sys
    from pathlib import Path
    run(*map(Path,sys.argv[1:]))
