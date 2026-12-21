"""Repeat the event-day product comparison and, optionally, the observer replay."""
from __future__ import annotations

import argparse
import csv
import gzip
import itertools
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import audit
import compare
import products
import verify

HERE = Path(__file__).resolve().parent
REFERENCE = HERE/'results'


def match_csv(actual, reference):
    """Compare every printed field, including leading-zero IDs and explicit gaps."""
    opener = gzip.open if reference.suffix=='.gz' else open
    cells=0
    with opener(actual,'rt',encoding='utf-8-sig',newline='') as a, \
         opener(reference,'rt',encoding='utf-8-sig',newline='') as b:
        left,right = csv.reader(a),csv.reader(b)
        headers=next(left)
        if headers!=next(right):
            raise ValueError('Column mismatch for '+str(actual))
        for j,(x,y) in enumerate(itertools.zip_longest(left,right),2):
            if x is None or y is None or len(x)!=len(y) or len(x)!=len(headers):
                raise ValueError((actual.name,j,'row length'))
            for k,(v,w) in enumerate(zip(x,y)):
                cells+=1
                if v==w:
                    continue
                try:
                    if math.isclose(float(v),float(w),rel_tol=1.e-10,abs_tol=1.e-9):
                        continue
                except ValueError:
                    pass
                raise ValueError((actual.name,j,headers[k],v,w))
    return cells


def main():
    if not __debug__:
        raise RuntimeError('Run without -O')
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--inputs',required=True,type=Path,help='External directory for the original products')
    p.add_argument('--data',type=Path,help='Prepared study data with raw and processed subdirectories')
    p.add_argument('--out',required=True,type=Path,help='New or empty output directory')
    p.add_argument('--fetch',action='store_true',help='Download missing event files only')
    p.add_argument('--replay',action='store_true',help='Also run 18,000 observer outputs')
    p.add_argument('--workers',type=int,default=4)
    p.add_argument('--resume',action='store_true',help='Resume an interrupted --replay with the same inputs')
    args=p.parse_args()
    if args.replay and not args.data:
        p.error('--replay requires --data')
    out=args.out.resolve()
    out.mkdir(parents=True,exist_ok=True)
    if args.resume and (not args.replay or not (out/'replay/work/context.json').is_file()
                        or (out/'comparison.json').exists()):
        p.error('Resume an interrupted observer replay only. For a completed run use verify.py.')
    if (not args.resume and any(out.iterdir())) or args.workers<1:
        p.error('Use an empty output directory and a positive worker count.')
    paths=products.files(args.inputs,args.data,args.fetch)
    clocks={k:paths[k] for k in compare.PROVIDERS}
    if args.resume:
        with tempfile.TemporaryDirectory() as tmp:
            check=Path(tmp)
            compare.compare(compare.load(clocks),check)
            for name in check.glob('*.csv'):
                match_csv(name,out/name.name)
            if (check/'sources.json').read_bytes()!=(out/'sources.json').read_bytes():
                raise ValueError('The product sources differ from the interrupted analysis.')
    else:
        compare.compare(compare.load(clocks),out)
    if json.loads((out/'sources.json').read_text()) != json.loads((REFERENCE/'sources.json').read_text()):
        raise ValueError('The input digest or header audit differs.')
    independent=audit.verify(paths,out)
    if args.resume:
        if json.loads((out/'decimal_check.json').read_text()) != independent:
            raise ValueError('The decimal audit differs from the interrupted analysis.')
    else:
        (out/'decimal_check.json').write_text(json.dumps(independent,indent=2)+'\n',encoding='utf-8')
    verify.check_clocks(out)
    results={f.name:match_csv(out/f.name,f) for f in sorted(REFERENCE.glob('*.csv'))}
    print('Product comparison and independent decimal checks passed.',flush=True)
    record={'clock_fields':results}
    if args.replay:
        env=dict(os.environ,AST_PUBLIC=str(HERE.parents[1]),AST_DATA=str(args.data.resolve()),
                 AST_NAV=str(args.data.resolve()/'raw/broadcast_navigation'),
                 OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1')
        cmd=[sys.executable,'-B',str(HERE/'replay.py')]
        for k,path in clocks.items():
            cmd.extend(['--'+k.lower(),str(path)])
        cmd.extend(['--out',str(out/'replay')])
        flags=['--workers',str(args.workers)]
        if args.resume:
            flags.append('--resume')
        subprocess.run(cmd+flags,check=True,env=env)
        cmd[2]=str(HERE/'trajectories.py')
        if not (args.resume and (out/'replay/paths.csv.gz').is_file()):
            subprocess.run(cmd,check=True,env=env)
        record['replay_fields']={name:match_csv(out/'replay'/name,REFERENCE/'replay'/name)
                                 for name in ('inputs.csv','runs.csv.gz','summary.csv','pairs.csv','paths.csv.gz')}
        record['observer_check']=verify.verify(out)
    (out/'comparison.json').write_text(json.dumps(record,indent=2)+'\n',encoding='utf-8')
    print('All requested comparisons passed.',out/'comparison.json')


if __name__=='__main__':
    main()
