"""Exact budgeted residual coverage by component enumeration and dynamic programming."""
from itertools import combinations
import argparse,csv,json
from pathlib import Path
from intervals import restricted,compare,bins,neighbours
from axes import read_axes
import numpy as np

def network(a,b,radius=150,step=100,angle=10):
    """Direct the supply side from a (the selectable objects) to b."""
    x,d,l,h,u,i=bins(a,step)
    y,e,z,t,v,j=bins(b,step)
    r,p=neighbours(x,y,radius)
    keep=np.abs(np.sum(d[r]*e[p],axis=1))+1.e-12>=np.cos(np.deg2rad(angle))
    keep&=np.minimum(h[r],t[p])-np.maximum(l[r],z[p])+1.e-12>=.5*np.minimum(h[r]-l[r],t[p]-z[p])
    return u,v,i,r[keep],p[keep]

def minimum(net,S):
    u,v,i,r,p=net
    mark=np.zeros(int(i.max())+1,dtype=bool)
    mark[list(S)]=True
    active=mark[i[r]]
    return int(u[mark[i]].sum())-restricted(u,v,r[active],p[active])

def intervals_for_list(net,S,total):
    all_idx=set(range(int(net[2].max())+1))
    return minimum(net,S),total-minimum(net,all_idx-set(S))

def retain(catalog,k,value,members):
    old=catalog.get(k)
    if old is None or old[0]<value or (old[0]==value and old[1]>members):
        catalog[k]=(value,members)

def component(g,rows,top,u,v,a,b,owners,cutoff):
    """Exact best subsets. A prefix chain gives a feasible bound on every sublist."""
    from functools import lru_cache
    h=len(g)
    total=rows[g[0]]['group_mm']
    checked=0
    @lru_cache(maxsize=8192)
    def floor(S):
        nonlocal checked
        if not S: return 0
        if len(S)==1: return rows[S[0]]['lower']
        if len(S)==h: return total
        if len(S)==h-1: return total-rows[next(iter(set(g)-set(S)))]['upper']
        checked+=1
        active=np.isin(owners,S)
        return sum(rows[j]['wall_mm'] for j in S)-restricted(u,v,a[active],b[active])
    local={0:(0,())}
    if h<=cutoff:
        for k in range(1,top+1):
            for S in combinations(g,k): retain(local,k,floor(S),S)
        return local,checked

    # A maximum flow on a prefix extends to the next prefix without reducing
    # previously assigned credit. Thus each vector upper-bounds any list floor.
    order=sorted(g,key=lambda j:(-rows[j]['lower']-rows[j]['upper'],j))
    cuts=[{j:rows[j]['one'] for j in g}]
    orders=[order,g]+[sorted(g,key=lambda j:(-rows[j][key],j)) for key in ('lower','one','upper')]
    for seq in orders:
        for perm in (seq,seq[::-1]):
            c={}
            before=0
            for k,j in enumerate(perm,1):
                S=tuple(sorted(perm[:k]))
                val=floor(S)
                if k<=top: retain(local,k,val,S)
                c[j]=val-before
                before=val
            if c not in cuts: cuts.append(c)
    # For each branch, relax the remaining choice independently in each cut.
    suffix={}
    for pos in range(h+1):
        best=[sorted((c[j] for j in order[pos:]),reverse=True) for c in cuts]
        for left in range(min(top,h-pos)+1):
            suffix[pos,left]=tuple(sum(s[:left]) for s in best)
    def visit(k,pos,left,chosen,partial):
        bound=min(x+y for x,y in zip(partial,suffix[pos,left]))
        val,ties=local[k]
        if bound<val: return
        if bound==val and tuple(sorted(chosen+tuple(sorted(order[pos:])[:left])))>=ties: return
        if left==0 or left==h-pos:
            S=tuple(sorted(chosen+tuple(order[pos:pos+left])))
            retain(local,k,floor(S),S)
            return
        j=order[pos]
        visit(k,pos+1,left-1,chosen+(j,),tuple(x+c[j] for x,c in zip(partial,cuts)))
        visit(k,pos+1,left,chosen,partial)
    for k in range(2,min(top+1,h-1)):
        visit(k,0,k,(),(0,)*len(cuts))
    # For h-1, omit the largest index among walls with the smallest upper bound.
    if h-1<=top:
        for S in combinations(g,h-1): retain(local,h-1,floor(S),S)
    if top>=1:
        for j in g: retain(local,1,floor((j,)),(j,))
    return local,checked

def plan(net,rows,kmax,cutoff=8):
    """Best exact-k sublist for all k in [0,kmax]. Ties use sorted IFC enumeration indices."""
    if not 0<=kmax<=len(rows):raise ValueError('Check requested wall budget')
    u,v,i,r,p=net
    groups={}
    for idx,w in enumerate(rows): groups.setdefault(w['group'],[]).append(idx)
    incident={}
    for e,owner in enumerate(i[r]):incident.setdefault(rows[owner]['group'],[]).append(e)
    dp={0:(0,())}
    checks=0
    for root,g in groups.items():
        h=len(g)
        top=min(kmax,h)
        local={0:(0,())}
        if rows[root]['shared']==0:
            # If the minima add to the compulsory sum, all group members are fixed.
            assert all(rows[j]['lower']==rows[j]['upper'] for j in g)
            order=sorted(g,key=lambda w:(-rows[w]['lower'],w))
            for k in range(1,top+1):
                S=tuple(sorted(order[:k]))
                local[k]=(sum(rows[j]['lower'] for j in S),S)
        else:
            edges=incident[root]
            a,b=r[edges],p[edges]
            owners=i[a]
            local,nsolves=component(g,rows,top,u,v,a,b,owners,cutoff)
            checks+=nsolves
        merged={}
        for count,(value,chosen) in dp.items():
            for k,(score,S) in local.items():
                if count+k<=kmax:
                    retain(merged,count+k,value+score,tuple(sorted(chosen+S)))
        dp=merged
    return dp,checks

def rank(values,k):
    return tuple(sorted(sorted(range(len(values)),key=lambda w:(-int(values[w]),w))[:k]))

def main():
    parser=argparse.ArgumentParser(description='Rank candidate IFC walls for joint review. Output lengths in mm.')
    parser.add_argument('reference')
    parser.add_argument('candidate')
    parser.add_argument('slots',type=int)
    parser.add_argument('output',type=Path)
    parser.add_argument('--radius',type=int,default=150)
    parser.add_argument('--screen',action='store_true',
             help='Return the individual-minima list when certified optimal. Otherwise solve exactly.')
    args=parser.parse_args()
    a,ea,ha=read_axes(args.reference)
    b,eb,hb=read_axes(args.candidate)
    if ea or eb: raise ValueError('Some walls cannot be measured')
    q,d,x=compare(a,b,radius=args.radius)
    g=network(b,a,args.radius)
    if not 1<=args.slots<=len(b): raise ValueError('Slot count must lie between one and the number of candidate walls')
    certificate=None
    if args.screen:
        from screen import screen
        S,certificate=screen(g,x,args.slots)
    if certificate and certificate['certified']:
        val,n=certificate['greedy'],0
    else:
        best,n=plan(g,x,args.slots)
        val,S=best[args.slots]
    L,U=intervals_for_list(g,S,q['X'])
    assert L==val
    args.output.mkdir(exist_ok=False,parents=True)
    with (args.output/'inspect.csv').open('w',newline='') as fh:
        wr=csv.DictWriter(fh,fieldnames=['GlobalId','selected',*x[0]])
        wr.writeheader()
        for j,row in enumerate(x):wr.writerow(dict(GlobalId=b[j].gid,selected=int(j in S),**row))
    card=dict(slots=args.slots,radius_mm=args.radius,input_hashes=[ha,hb],floor_mm=L,ceiling_mm=U,
              excess_mm=q['X'],extra_group_solves=n,largest_group=max(w['size'] for w in x))
    if certificate: card['screen']=certificate
    (args.output/'summary.json').write_text(json.dumps(card,indent=2)+'\n')
    print(json.dumps(card))
if __name__=='__main__':main()
