"""Compare the unmodified 2026 run against all eight original summary tables.
The corrected compound results are deliberately evaluated in a different directory.
"""
from pathlib import Path
import argparse,json,hashlib
import numpy as np
import pandas as pd

FILES={'core_summary':'network scenario method','by_date':'date network scenario method',
 'random_fault_summary':'network scenario method','rand_compound_by_date':'date',
 '24h_summary':'network scenario method','matched_gfz_summary':'center network scenario method',
 'oosm_sensitivity':'network scenario method','hierarchical_bootstrap_holm':'network scenario method comparator metric'}
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def compare(pub,run):
    pkg=pub/'results_summary'
    ver=json.loads((run/'external_2026_verification.json').read_text())
    assert ver['all_finite'] and ver['total_trajectories']==78660
    assert ver['freeze_sha256']==sha(pub/'configs/external_2026_freeze.json')
    assert ver['counts_by_suite']==dict(core_4h=49500,rand_4h=23760,matched_gfz=3168,oosm_4h=1440,long_24h=792)
    tables={}
    errors=[]
    for tag,cols in FILES.items():
        f='external_2026_'+tag+'.csv'
        x,y=(pd.read_csv(d/f,float_precision='round_trip',low_memory=False).set_index(cols.split()).sort_index() for d in [pkg,run])
        assert x.index.is_unique and x.index.equals(y.index) and set(x)==set(y),f
        y=y[x.columns]
        assert x.isna().equals(y.isna()),f
        delta=(x-y).abs().fillna(0.)
        exact_cols=[n for n in x if n in {'records','attained_count','n_pairs','independent_dates'}]
        limits=np.abs(x.fillna(0.))*1.e-12+(1.e-12 if tag=='hierarchical_bootstrap_holm' else 1.e-9)
        if exact_cols:limits[exact_cols]=0.
        mismatch=delta>limits
        if np.any(mismatch):
            errors.append(f)
            print(f,'Mismatch',delta.where(mismatch).max().dropna().to_dict())
        tables[f]=dict(rows=len(x),unique_keys=cols,numeric_columns=len(x.columns),
            exact_rows=int((delta==0.).all(axis=1).sum()),different_cells=int(mismatch.sum().sum()),
            max_abs_delta_by_field=delta.max().to_dict(),reference_sha256=sha(pkg/f),replay_sha256=sha(run/f))
    assert not errors,errors
    return dict(protocol=ver,criterion='Exact labels, record counts, attainment counts and missing-value mask. Absolute tolerance 1e-9 plus relative tolerance 1e-12 for floating summaries. Absolute tolerance 1e-12 plus relative tolerance 1e-12 for bootstrap summaries.',tables=tables)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions are required')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--public',required=True,type=Path)
    p.add_argument('--replay',required=True,type=Path)
    p.add_argument('--save',type=Path)
    arg=p.parse_args()
    if (arg.public/'results_summary').resolve()==arg.replay.resolve():raise ValueError('Specify a separate replay.')
    report=compare(arg.public,arg.replay)
    print('Checked',len(report['tables']),'tables with',sum(a['rows'] for a in report['tables'].values()),'rows')
    if arg.save:arg.save.write_text(json.dumps(report,indent=2)+'\n')
