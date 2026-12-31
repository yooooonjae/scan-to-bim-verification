"""Geometric localization on 24 distinct directed BIM-Edit wall pairs."""
from fetch_external import pairs
from study import save,sys,np,Path,read_axes,audit,compare

def outcome(scores,hit):
    best=int(max(scores))
    n=int(np.sum(scores==best))
    top=int(max(scores[hit])) if hit.any() else -1
    return ('none' if best==0 else 'miss' if top!=best else
            'unique' if n==1 else 'tied'),n,best,top

def run(base,out):
    paths=pairs(base)
    data=[]
    manifest=[]
    axes={}
    out.mkdir(exist_ok=True,parents=True)
    files=sorted({p for (a,b),t in paths for p in (a,b)},key=lambda p:(base/p).stat().st_size)
    files=sorted(files)
    for file in files:
        ax,excluded,sha=read_axes(base/file)
        gids={x.gid for x in ax}
        print(file,len(ax),len(gids),len(excluded),flush=True)
        assert len(ax)==len(gids)
        axes[file]=ax
        manifest.append(dict(file=file,sha256=sha,measured=len(ax),excluded=len(excluded)))
    save(out/'external_inputs.csv',manifest)
    for (old,new),task in paths:
        t=task['task_id']
        u,v=axes[old],axes[new]
        d0={a.gid for a in u};d1={a.gid for a in v}
        # Compute geometry scores before consulting the provider's edit labels.
        q,d,x=compare(u,v)
        _,_,_,a,b=audit(u,v)
        z=d+x
        scores={k:np.array([w[k] for w in z]) for k in ['one','lower','upper']}
        scores['near']=np.r_[a,b]
        scores['span']=np.array([x.length for x in u+v])
        ids=set(task['target']['guids']) if task['operation']!='create' else d1-d0
        tag=task['operation']
        hit=np.array([(w.gid in ids) for w in u+v])
        print(t,len(d0-d1),len(d1-d0),len(ids),hit.sum(),q['D'],q['X'],flush=True)
        assert len(ids)==1 and int(hit.sum())==(2 if tag=='update' else 1)
        if tag=='delete': assert ids==d0-d1
        if tag=='update':assert ids.issubset(d0&d1)
        row=dict(task=t,scene=t.split('-')[3],operation=tag,old_file=files.index(old),new_file=files.index(new),old_n=len(u),new_n=len(v),
                 removed=len(d0-d1),added=len(d1-d0),D=q['D'],X=q['X'])
        row['kind']=tag if tag!='update' else next(x for x in ('length','thickness','rotate') if x in task['prompt'].lower())
        for k,s in scores.items():
            row[k+'_top_targets']=int(((s==s.max())&hit&(s>0)).sum())
            for col,val in zip(['status','ties','max_mm','target_mm'],outcome(s,hit)):row[k+'_'+col]=val
        data.append(row)
    save(out/'external.csv',data)
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
