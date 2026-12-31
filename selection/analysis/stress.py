"""Misregistration and concurrent edits. All lengths in millimetres."""
from study import get as read, save as dump, np, replace, audit, sys, Path
def perturb(base,out):
    rows=[]
    for name in ('Anoeta','Jolastokieta','Longyearbyen'):
        axes=read(base/(name+'.ifc'),name,'R',[])

        for shift in (0,100,200):
            move=np.array([shift/1000.,0.])
            def shift_test(a):
                return [replace(x,center=x.center+move) for x in a]
            q,*_=audit(axes,shift_test(axes))
            rows.append(dict(site=name,shift=shift,intervention='identity',repeat=0,k=0,true_H=0,**q))
            for seed in range(20):
                # Fixed upper/lower pairs chosen by the order of randomly drawn indices.
                k=max(1,len(axes)//10)
                ids=np.random.default_rng(seed).choice(len(axes),2*k,replace=False).reshape(k,2)
                chosen=[sorted(pair,key=lambda i:axes[i].length) for pair in ids]
                delete={i for i,j in chosen}
                kept=[x for i,x in enumerate(axes) if i not in delete]
                added=[replace(axes[j],length=axes[i].length) for i,j in chosen]
                truth=sum(x.length for x in added)
                q,*_=audit(axes,shift_test(kept+added))
                assert q['net']==0
                rows.append(dict(site=name,shift=shift,intervention='multiple',repeat=seed,k=k,true_H=truth,**q))
    dump(out/'stress.csv',rows)
if __name__=='__main__': perturb(Path(sys.argv[1]),Path(sys.argv[2]))
