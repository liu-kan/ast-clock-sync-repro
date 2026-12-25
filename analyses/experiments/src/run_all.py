"""Replay the post-freeze analyses without writing to the reference package or bundled results.
Run on the documented checkout and external data. Use a fresh output directory.
"""
import argparse,os,sys,hashlib,shutil,subprocess,time,json
from pathlib import Path
from collections import OrderedDict

HERE=Path(__file__).resolve().parent
E=HERE.parent
REF=E/'results'
# A stage produces these CSV files. Leading * denotes a .csv.gz file.
STAGES=OrderedDict(
 service="service_dates service_records",
 event="event_records event_steps event_windows",
 cross_check="control_centres",
 static_schedule="static_schedule",
 validate_theory="ten_nodes phase2_theory_verification reset_candidates DKCF_product",
 intervention="diagnostic",
 mechanism="graph_excitation weight_probe",
 direction="history_trajectory rayleigh_probe",
 mass="mass_cap",
 run_panels="*service *ramp *link",
 planning="*planning",
 feedback="*feedback feedback_summary",
 summarize_panels=("service_summary link_summary "
   "direction_summary direction_evaluation mass_summary ramp_summary ramp_signed ramp_pooled ramp_days "
   "ramp_H1_minus_full ramp_graph observed_graph"),
 slot="*slot slot_summary",
 increments="*increments increment_summary",
 spacing_prior="*spacing_prior spacing_prior_summary",
 transport="*transport transport_summary transport_system",
 replay_compound="*compound_and_fixed",
 summarize_repair=("repair_by_regime contrast_differences_by_date S18_recomputed overlay/external_2026_by_date "
    "overlay/external_2026_24h_summary overlay/external_2026_hierarchical_bootstrap_holm "
    "overlay/external_2026_rand_compound_by_date overlay/external_2026_random_fault_summary"),
 quality_probe="quality_probe",
 sweeps="*sensitivity *gain gain_summary",
 release_audit="*cached_releases *release_paths",
 oosm="oosm_packets oosm_limits",
 switch_tracks=("*switch_tracks switch_tracks_summary switch_track_checks switching_distributed_quorum_audit "
    "switching_experiment_ledger switching_transients_audit switching_transients_raw"),
 finite_window="*finite_window finite_summary",
 prior_replay=""
)
FIRST=list(STAGES)[:9]
POST=['summarize_panels','summarize_repair']
RESUMABLE='run_panels planning feedback increments spacing_prior transport sweeps release_audit finite_window prior_replay'.split()
SERIAL='service event cross_check static_schedule validate_theory summarize_panels summarize_repair'.split()
def names(stage):
    for key in STAGES[stage].split():
        yield key[1:]+'.csv.gz' if key.startswith('*') else key+'.csv'
def digest(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def catalogue(mode):
    expected=[n for stage in STAGES for n in names(stage)]
    actual=[f.relative_to(REF).as_posix() for f in REF.rglob('*.csv*') if f.is_file()]
    local={'event_records.csv','event_steps.csv','service_records.csv'}
    if mode=='summaries' and not local.intersection(actual):
        # Summary stages do not consume the local reconstruction tables.
        expected=[x for x in expected if x not in local]
        print('Summary-only check. Three locally reconstructed tables are outside its scope.')
    assert len(expected)==len(set(expected)) and sorted(actual)==sorted(expected),set(actual)^set(expected)
def compare(stage,out):
    """Compare every CSV column by position. Run labels and integers must agree exactly."""
    import pandas as pd
    import numpy as np
    result={}
    for name in names(stage):
        a,b=[pd.read_csv(root/name,float_precision='round_trip',low_memory=False) for root in (REF,out)]
        if name=='service_dates.csv':
            # ZIP container metadata may differ after local preparation of NPZ archives.
            for df in [a,b]:df.drop(columns=['npz_sha256'],inplace=True)
        assert a.columns.equals(b.columns) and a.shape==b.shape,(name,a.shape,b.shape)
        assert a.isna().equals(b.isna()),name
        exact=0
        maxdiff=0.
        for col in a:
            lhs,rhs=a[col],b[col]
            if lhs.equals(rhs):
                exact+=1
                continue
            if pd.api.types.is_float_dtype(lhs) or pd.api.types.is_float_dtype(rhs):
                np.testing.assert_allclose(lhs,rhs,atol=1e-9,rtol=1e-10,equal_nan=True,err_msg=f'{name} {col}')
                diff=(lhs-rhs).abs().fillna(0.)
                maxdiff=max(maxdiff,float(diff.max()))
            else:
                pd.testing.assert_series_equal(lhs,rhs,check_dtype=False,check_exact=True,obj=f'{name}/{col}')
        result[name]=dict(rows=len(a),columns=len(a.columns),identical_columns=exact,max_abs_difference=maxdiff)
    if stage=='prior_replay':
        x=json.loads((out/'prior/prior_verification.json').read_text())
        assert sum(p['rows'] for p in x.values())==77154
        result['prior_verification.json']=x
    return result

def parser():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--out',required=True,type=Path,help='Fresh work area, separate from experiments and the public checkout')
    a.add_argument('--mode',choices=['diagnostics','summaries','full','prior'],default='diagnostics',
                   help='Full excludes the separate 77,154-row prior replay.')
    a.add_argument('--workers',type=int,default=6)
    a.add_argument('--resume',action='store_true',help='Continue an identical execution after interruption')
    return a
def main():
    args=parser().parse_args()
    if not __debug__:raise RuntimeError('Please enable assertions by running without -O.')
    catalogue(args.mode)
    env=os.environ.copy()
    for x in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
        env[x]=os.environ[x]='1'
    env['PYTHONDONTWRITEBYTECODE']='1'
    if args.workers<1:raise ValueError('workers must be positive')
    project=E.parents[1]
    public=Path(env.get('AST_PUBLIC',project)).resolve()
    data=Path(env.get('AST_DATA',project/'data')).resolve()
    default_nav=data/'raw/broadcast_navigation'
    nav=Path(env.get('AST_NAV',default_nav)).resolve()
    paths={'AST_PUBLIC':public,'AST_DATA':data,'AST_NAV':nav}
    env.update({k:str(p) for k,p in paths.items()})
    out=args.out.resolve()
    for p in (E,*paths.values()):
        if p==out or p in out.parents or out in p.parents:
            raise ValueError(f'Choose a separate output tree outside {p}')
    required=['AST_PUBLIC'] if args.mode=='summaries' else list(paths)
    for name in required:
        if not paths[name].is_dir():raise FileNotFoundError(f'Set {name}. Missing {paths[name]}')
    if not (public/'prior_sensitivity/src/run_prior_sensitivity.py').is_file():
        raise FileNotFoundError('Incomplete or incompatible AST_PUBLIC')
    out.mkdir(exist_ok=True,parents=True)
    state=out/'run.json'
    if any(out.iterdir()) and not (args.resume and state.exists()):
        raise FileExistsError('Use an empty output directory or --resume on a previous run')
    signature=dict(mode=args.mode,code={str(f.relative_to(HERE)):digest(f) for f in sorted(HERE.rglob('*.py'))},
        inputs={k:str(p) for k,p in paths.items()},freeze=digest(public/'configs/external_2026_freeze.json'),
        observer=digest(public/'src/constructive_observers.py'))
    if state.is_file():
        if json.loads(state.read_text())!=signature:raise RuntimeError('Changed source, mode or input. Start in a new directory.')
    else:state.write_text(json.dumps(signature,indent=2)+'\n')
    log=out/'logs'
    log.mkdir(exist_ok=True)
    jobs={'full':list(STAGES)[:-1],'diagnostics':FIRST,'prior':['prior_replay'],'summaries':POST}[args.mode]
    if args.mode=='summaries':
        for key in 'run_panels planning direction mass mechanism replay_compound'.split():
            for f in names(key):shutil.copyfile(REF/f,out/f)
    checks={}
    start=time.monotonic()
    for stage in jobs:
        print(stage,'at',round(time.monotonic()-start),'s',flush=True)
        done=log/(stage+'.ok')
        if not (args.resume and done.is_file()):
            dest=out/'prior' if stage=='prior_replay' else out
            cmd=[sys.executable,'-B',str(HERE/(stage+'.py')),'--out',str(dest)]
            if stage not in SERIAL:cmd+=['--workers',str(args.workers)]
            if stage in RESUMABLE and args.resume:cmd+=['--resume']
            file=log/(stage+'.txt')
            with file.open('w',encoding='utf8') as f:
                status=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,env=env)
            if status.returncode:
                print(file.read_text()[-1400:],file=sys.stderr)
                status.check_returncode()
        checks[stage]=compare(stage,out)
        done.write_text('compared\n')
        (out/'comparison.json').write_text(json.dumps(checks,indent=2)+'\n')
    print('Verified',sum(len(c) for c in checks.values()),'result files across',len(jobs),'stages.',flush=True)

if __name__=='__main__':main()
