"""Authenticate raw inputs and check every uncompressed NPY member of prepared data.

No products or manifest paths are changed. The reference registry contains digests
only. It is generated against the historical NPZ files and the public manifests.
"""
import argparse,csv,hashlib,json,zipfile,struct
from pathlib import Path
from collections import Counter

REGISTRY=Path(__file__).resolve().parents[1]/'sources/member_sha256.json'

def csvrows(f):
    with f.open(encoding='utf-8-sig',newline='') as stream:return list(csv.DictReader(stream))

def sha(b):return hashlib.sha256(b).hexdigest()

def inside(f):
    with zipfile.ZipFile(f) as store:
        assert len(store.namelist())==len(set(store.namelist())) and store.testzip() is None
        return {k:sha(store.read(k)) for k in store.namelist()}

def zip_host_equivalent(f,expected):
    """Change the central directory host identifier in memory only. Never used for acceptance."""
    stream=bytearray(f.read_bytes())
    with zipfile.ZipFile(f) as z:
        off=z.start_dir
        for _ in z.infolist():
            if stream[off:off+4]!=b'PK\x01\x02' or stream[off+5]!=3:return False
            stream[off+5]=0
            off+=46+sum(struct.unpack_from('<HHH',stream,off+28))
    return sha(stream)==expected

FIELDS={
    'code_reserved':('final_design_sha256','configs/final_study_design.json'),
    'code_validation':('validation_protocol_sha256','configs/validation_selection_protocol.json'),
    'matched_centers':('source_sha256','src/prepare_matched_products.py')}
def metadata_digest(path,field):
    import numpy as np
    with np.load(path,allow_pickle=False) as z:
        raw=str(z['metadata_json'])
    clean=raw.replace('baseline/实验/','baseline/experiment/')
    doc=json.loads(clean)
    old=doc.pop(field)
    digest=sha(json.dumps(doc,sort_keys=True,ensure_ascii=True).encode())
    return dict(fields_sha256=digest,provenance=old,historical_path=clean!=raw)

def registry(archive,items):
    rec={}
    for key,entry in items.items():
        path=archive/key
        assert sha(path.read_bytes())==entry['sha256'],key
        rec[key]=dict(container=entry['sha256'],members=inside(path))
    return rec

def check(args):
    pkg=args.public
    entries25=csvrows(pkg/'reports/Data_Manifest.csv')
    entries26=csvrows(pkg/'configs/external_2026_products.csv')
    raw26=json.loads((pkg/'configs/external_2026_provenance.json').read_text(encoding='utf-8-sig'))
    nav=csvrows(pkg/'prior_sensitivity/broadcast_navigation_files.csv')
    jobs={k['file'].split('processed/')[-1]:k for k in entries25+entries26 if k['file'].endswith('.npz')}
    assert len(jobs)==134
    if args.archive:
        rec=registry(args.archive,jobs)
        if args.registry.exists():assert rec==json.loads(args.registry.read_text())
        else:args.registry.write_text(json.dumps(rec,indent=2,sort_keys=True)+'\n')
    rec=json.loads(args.registry.read_text())
    assert set(rec)==set(jobs)
    meta_file=args.registry.with_name('metadata_sha256.json')
    if args.archive:
        old={k:metadata_digest(args.archive/k,FIELDS[k.split('/')[0]][0]) for k in jobs if k.split('/')[0] in FIELDS}
        if meta_file.exists():assert old==json.loads(meta_file.read_text())
        else:meta_file.write_text(json.dumps(old,indent=2,sort_keys=True)+'\n')
    meta=json.loads(meta_file.read_text())
    assert len(meta)==32
    summary={}
    for kind,folder,group,expected in [
           ('raw25',args.root25,[k for k in entries25 if not k['file'].endswith('.npz')],49),
           ('raw26',args.data/'raw/external_2026',raw26,53),('navigation',args.nav,nav,64)]:
        assert len(group)==len(set(k['file'] for k in group))==expected
        for entry in group:
            f=folder/entry['file']
            assert sha(f.read_bytes())==entry['sha256'],f
        summary[kind]=len(group)
    stats={}
    details={}
    for key in sorted(jobs):
        year='2026' if key.startswith('external_2026_') else '2025'
        f=args.data/'processed'/key
        cur=inside(f)
        reg=rec[key]
        assert reg['container']==jobs[key]['sha256'] and set(cur)==set(reg['members'])
        other=[k for k in cur if cur[k]!=reg['members'][k]]
        assert not other or (year=='2025' and other==['metadata_json.npy'] and
            key.split('/')[0] in ('code_reserved','code_validation','matched_centers')),(key,other)
        c=stats.setdefault(year,Counter())
        fields=[]
        if other:
            field,source=FIELDS[key.split('/')[0]]
            current=metadata_digest(f,field)
            assert current['fields_sha256']==meta[key]['fields_sha256'],key
            assert current['provenance']==sha((pkg/source).read_bytes()),key
            assert not current['historical_path'],key
            if current['provenance']!=meta[key]['provenance']:fields.append(field)
            if current['historical_path']!=meta[key]['historical_path']:fields.append('GFZ input path spelling')
            assert fields,key
        c['products']+=1
        c['members']+=len(cur)
        c['members_identical']+=len(cur)-len(other)
        c['arrays_excluding_metadata_identical']+=len(cur)-int('metadata_json.npy' in cur)
        c['metadata_files_changed']+=len(other)
        digest=sha(f.read_bytes())
        if digest==reg['container']:reason='byte_match'
        elif other:reason='metadata_differs'
        elif zip_host_equivalent(f,reg['container']):reason='zip_host_only'
        else:reason='container_differs'
        c[reason]+=1
        details[key]=dict(rebuilt_sha256=digest,container=reason,changed_members=other,provenance_changes=fields)
    return dict(raw_verified=summary,registry_sha256=sha(args.registry.read_bytes()),prepared=stats,details=details)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Do not disable assertions')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--public',type=Path,required=True)
    p.add_argument('--root25',type=Path,required=True,help='Root containing the original data/raw and baseline/experiment 2025 downloads')
    p.add_argument('--data',type=Path,required=True,help='Directory containing raw/external_2026 and all processed/ subdirectories')
    p.add_argument('--nav',type=Path,required=True)
    p.add_argument('--registry',type=Path,default=REGISTRY)
    p.add_argument('--archive',type=Path,help='Optional original processed/ directory for independently validating the registry')
    p.add_argument('--save',type=Path)
    a=p.parse_args()
    report=check(a)
    print(json.dumps({k:v for k,v in report.items() if k!='details'},indent=2))
    if a.save:a.save.write_text(json.dumps(report,indent=2)+'\n')
