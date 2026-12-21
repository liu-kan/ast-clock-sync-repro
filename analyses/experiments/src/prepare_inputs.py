"""Build study inputs in isolated directories using the unmodified public programs.
Pass existing downloads or explicitly select --fetch. Run once in a fresh workspace.
"""
import argparse,os,json,subprocess,sys,shutil
from pathlib import Path
from verify_inputs import csvrows,sha
HERE=Path(__file__).resolve().parent

def cp(src,dst):
    dst.parent.mkdir(exist_ok=True,parents=True)
    shutil.copyfile(src,dst)
    assert sha(src.read_bytes())==sha(dst.read_bytes())

def stage(base,dest):
    for k in ('src','configs','reports','baseline/experiment/src','baseline/experiment/config'):
        shutil.copytree(base/k,dest/k,dirs_exist_ok=True,ignore=shutil.ignore_patterns('__pycache__','*.pyc'))
    for name in ('data/raw/code_matched_prior_provenance.json','data/raw/code_candidate_provenance.json',
                 'data/raw/code_mgex_qc_sample/provider_metadata.json','results/matched_center_availability.csv',
                 'results/validation_selection/selection.json',
                 'results/validation_selection/verification.json'):
        cp(base/name,dest/name)

def main():
    if not __debug__:raise RuntimeError('Do not disable assertions')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--public',type=Path,required=True)
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--from25',type=Path,help='Root of verified data/raw/ and baseline/experiment/... 2025 files')
    ap.add_argument('--from26',type=Path,help='2026 raw directory with 53 files')
    ap.add_argument('--nav',type=Path,help='Directory with 64 navigation files')
    ap.add_argument('--fetch',action='store_true',help='Allow the original download utilities to retrieve missing files')
    ap.add_argument('--resume',action='store_true',help='Resume preparation or downloads in this same workspace')
    a=ap.parse_args()
    if not a.fetch and not (a.from25 and a.from26 and a.nav):
        ap.error('Supply the three local data paths or explicitly enable --fetch.')
    out,pub=a.out.resolve(),a.public.resolve()
    raw25=out/'study'
    raw26=raw25/'data/raw/external_2026'
    nav=raw25/'data/raw/broadcast_navigation'
    dev=out/'dev'
    for other in (pub,HERE.parent,a.from25,a.from26,a.nav):
        if other and (out==other.resolve() or other.resolve() in out.parents or out in other.resolve().parents):
            ap.error('Choose a separate output folder.')
    out.mkdir(exist_ok=True,parents=True)
    flag=out/'preparation.json'
    if any(out.iterdir()) and not (a.resume and flag.is_file()):
        ap.error('Use a fresh folder or resume the same job.')
    sig={k:str(v.resolve()) for k,v in vars(a).items() if isinstance(v,Path)}
    sig['protocol']=sha((pub/'configs/final_study_design.json').read_bytes())
    if flag.is_file():assert json.loads(flag.read_text())==sig
    else:flag.write_text(json.dumps(sig,indent=2))
    def run(path,*args):
        print('Running',path.name,*args,flush=True)
        subprocess.run([sys.executable,'-B',str(path),*map(str,args)],check=True)
    stage(pub,raw25)
    stage(pub,dev)
    files=[r for r in csvrows(pub/'reports/Data_Manifest.csv') if not r['file'].endswith('.npz')]
    assert len(files)==49
    def existing(items,source,dest):
        if not source:return
        for item in items:
            name=item['file']
            if not (source/name).is_file() and a.fetch:continue
            if sha((source/name).read_bytes())!=item['sha256']:raise ValueError('Wrong local input '+name)
            cp(source/name,dest/name)
    existing(files,a.from25,raw25)
    existing(json.loads((pub/'configs/external_2026_provenance.json').read_text(encoding='utf-8-sig')),a.from26,raw26)
    existing(csvrows(pub/'prior_sensitivity/broadcast_navigation_files.csv'),a.nav,nav)
    for script,opts in [(pub/'src/download_manifest_inputs.py',['--scope','all','--dest-root',raw25]),
                        (pub/'src/download_external_2026_products.py',['--raw-dir',raw26]),
                        (pub/'prior_sensitivity/src/download_broadcast_navigation.py',['--nav-dir',nav])]:
        if a.fetch:run(script,*opts)
        run(script,*opts,'--check')
    for r in files:
        if r['file'].startswith('data/'):cp(raw25/r['file'],dev/r['file'])
    for path,k in [(raw25,'final'),(raw25,'matched'),(dev,'development'),(dev,'validation')]:
        run(path/f'src/prepare_{k}_products.py')
    for folder in ('code_development','code_validation'):
        shutil.copytree(dev/'data/processed'/folder,raw25/'data/processed'/folder,dirs_exist_ok=True)
    run(pub/'src/prepare_external_2026_products.py','--raw-dir',raw26,'--proc-dir',raw25/'data/processed',
        '--manifest-out',out/'local_manifest_2026.csv')
    run(HERE/'verify_inputs.py','--public',pub,'--root25',raw25,'--data',raw25/'data','--nav',nav,
        '--save',out/'input_sources.json')
    print('AST_DATA =',raw25/'data')
    print('AST_NAV =',nav)

if __name__=='__main__':main()
