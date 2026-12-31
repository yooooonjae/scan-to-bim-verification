"""Exploratory single-process elapsed times. Excludes IFC loading and axis fitting."""
from time import perf_counter_ns
from study import SITES,save,get,audit,compare,sys,Path

def run(base,patch,band,out):
    times=[]
    for site in SITES[:5]:
        a=get(base/site/'ref.ifc',site,'R',[])
        for m,root in [('E',base),('C',base),('B',band),('P',patch)]:
            b=get(root/site/(m+'.ifc'),site,m,[])
            optimum=audit(a,b)[0]['M']
            assert compare(a,b)[0]['M']==optimum
            for repeat in range(6):
                row=dict(site=site,model=m,repeat=repeat)
                jobs=[('base_ms',audit),('interval_ms',compare)]
                for key,fn in (jobs[::-1] if repeat%2 else jobs):
                    start=perf_counter_ns()
                    r=fn(a,b)
                    elapsed=(perf_counter_ns()-start)/1e6
                    assert r[0]['M']==optimum
                    row[key]=elapsed
                times.append(row)
    save(out/'timing.csv',times)
if __name__=='__main__': run(*map(Path,sys.argv[1:]))
