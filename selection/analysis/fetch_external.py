"""Fetch only the CC BY 4.0 IFC files used for external wall tasks. No remote code."""
import hashlib, json, sys, subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
MODELS='0ae510bd21865def4e2c6145c1244f01a1e3bcb9'
TASKS='2dc6462bfab145ddf81b43e9954322855b8443dc'
def local(path):
    root={'realistic':'complex','artificial':'simple'}[path.split('/')[1]]
    return root+'/'+Path(path).name
def pairs(base):
    records=[json.loads(line) for line in (base/'tasks.jsonl').read_text().splitlines()]
    groups={}
    for t in records:
        if not t['task_id'].startswith('WAL-'): continue
        k=tuple(local(t[m]) for m in ['input_ifc','ground_truth_ifc'])
        groups.setdefault(k,[]).append(t)
    assert len(groups)==24 and all(len(g)==3 for g in groups.values())
    return [(k,next(u for u in v if u['category']=='direct')) for k,v in groups.items()]
def load(url,dest,n=None,digest=None):
    dest.parent.mkdir(parents=True,exist_ok=True)
    def valid(p):
        if n is None or not p.exists() or p.stat().st_size!=n:return False
        if not digest:return True
        with p.open('rb') as src: return hashlib.file_digest(src,'sha256').hexdigest()==digest
    if valid(dest):return
    part=dest.with_suffix(dest.suffix+'.part')
    subprocess.run(['curl','-fsSL','--retry','3','--max-time','280','--proto','=https',url,'-o',str(part)],check=True)
    if n is not None and not valid(part):raise ValueError(dest)
    part.replace(dest)
def main(base):
    url='https://huggingface.co/datasets/BIM-Edit/'
    load(url+'BIM-Edit-Tasks/resolve/'+TASKS+'/tasks.jsonl',base/'tasks.jsonl')
    load('https://huggingface.co/api/datasets/BIM-Edit/BIM-Edit/tree/'+MODELS+'?recursive=true',base/'sizes.json')
    sizes={q['path']:q for q in json.loads((base/'sizes.json').read_text())}
    files=sorted({x for paths,t in pairs(base) for x in paths},key=lambda x:sizes[x]['size'])
    def get(path):
        z=sizes[path]
        load(url+'BIM-Edit/resolve/'+MODELS+'/'+path,base/path,z['size'],z.get('lfs',{}).get('oid'))
        print(path,z['size'],flush=True)
    with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(get,files))
if __name__=='__main__':main(Path(sys.argv[1]))
