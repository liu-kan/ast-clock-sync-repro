"""Replay all of S20 with the original public tasks and resumable per-task checkpoints."""
import json,sys,subprocess,time
from concurrent.futures import ProcessPoolExecutor,as_completed
from service import PKG,PROC,RAW,NAV,rp,Path,pd,np,hashlib,argparse
def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
def tasks():
    for batch,a in rp.BATCHES.items():
        for day in a['dates']:
            for variant in a['variants']:
                for sc in a['scenarios']:
                    for r in range(rp.REPS):
                        yield batch,(day,'galileo',variant,sc,r,a['networks'],a['methods'] or rp.FREEZE['methods'])
def run():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,required=True,help='New folder for the independent S20 replay')
    p.add_argument('--workers',type=int,default=6)
    p.add_argument('--resume',action='store_true')
    args=p.parse_args()
    dest=args.out.resolve()
    assert PKG not in dest.parents and dest!=PKG
    work=dest/'work'
    work.mkdir(exist_ok=True,parents=True)
    alljobs=list(tasks())
    tick=time.monotonic()
    def handle(job):return work/(hashlib.sha256(json.dumps(job).encode()).hexdigest()+'.json')
    jobs=[k for k in alljobs if not(args.resume and handle(k).is_file())]
    print(len(jobs),'pending of',len(alljobs),flush=True)
    with ProcessPoolExecutor(args.workers,initializer=rp.init_worker,initargs=(PROC,RAW,NAV,'stable',False)) as pool:
        pending={pool.submit(rp.task,job[1]):job for job in jobs}
        for j,f in enumerate(as_completed(pending),1):
            rows=f.result()
            destfile=handle(pending[f])
            destfile.with_suffix('.tmp').write_text(json.dumps(rows,default=lambda y:y.item()))
            destfile.with_suffix('.tmp').replace(destfile)
            if j%25==0 or j==len(jobs):
                print(j,'out of',len(jobs),'in',round(time.monotonic()-tick),'s',flush=True)
    pub=PKG/'prior_sensitivity'
    info={}
    keys='date system variant scenario network repetition method'.split()
    for b in rp.BATCHES:
        entries=[row for job in alljobs if job[0]==b for row in json.loads(handle(job).read_text())]
        path=dest/(b+'.csv')
        rp.write_csv(path,entries)
        old=pub/'results'/path.name
        read=lambda f:pd.read_csv(f,float_precision='round_trip').set_index(keys).sort_index()
        x,y=map(read,(path,old))
        assert x.index.is_unique and x.index.equals(y.index) and x.isna().equals(y.isna())
        delta=(x-y).abs().fillna(0).max()
        assert delta.max()<1.e-9,delta
        info[b]=dict(rows=len(entries),base_sha256=sha(old),replay_sha256=sha(path),
            max_abs_delta=delta.to_dict(),exact_numeric_rows=int(((x-y).fillna(0)==0).all(axis=1).sum()))
    assert sum(s['rows'] for s in info.values())==77154
    args=[sys.executable,'-B']
    subprocess.run(args+[str(pub/'src/residual_contrast.py'),'--proc-dir',str(PROC),'--raw-dir',str(RAW),
                        '--nav-dir',str(NAV),'--out-dir',str(dest)],check=True)
    subprocess.run(args+[str(pub/'src/summarize_prior_sensitivity.py'),'--dir',str(dest),
                    '--compare',str(pub/'results')],check=True)
    (dest/'prior_verification.json').write_text(json.dumps(info,indent=2)+'\n')
    print(info,flush=True)
if __name__=='__main__':run()
