"""Download and verify the 64 IGS merged broadcast navigation files used in Section S20.

The files (BRDC00WRD_S, RINEX 3.05; BRDC00IGS_R, RINEX 3.04, for 2026-10-09 and 2026-10-10)
are third-party IGS products and are not redistributed in this package. This script fetches them
from the public BKG IGS data centre and verifies each against the byte length and SHA-256 digest
recorded in prior_sensitivity/broadcast_navigation_files.csv. A study date needs its own day and
the previous day (aged broadcast variant).

  python prior_sensitivity/src/download_broadcast_navigation.py            # download missing files, verify all
  python prior_sensitivity/src/download_broadcast_navigation.py --check    # verify only, no network access
"""
import argparse
import csv
import hashlib
import sys
import time
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
MANIFEST = HERE.parent / 'broadcast_navigation_files.csv'


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def verify(path, row):
    return path.exists() and path.stat().st_size == int(row['bytes']) and sha256(path) == row['sha256']


def fetch(url, dest, tries=3):
    part = dest.with_name(dest.name + '.part')
    for attempt in range(1, tries + 1):
        try:
            req = urllib.request.Request(url, headers={'User-Agent': 'ast-repro-downloader'})
            with urllib.request.urlopen(req, timeout=300) as r, open(part, 'wb') as f:
                while True:
                    block = r.read(1 << 20)
                    if not block:
                        break
                    f.write(block)
            part.replace(dest)
            return True
        except OSError as e:
            print(f'  attempt {attempt} failed: {e}', flush=True)
            time.sleep(5)
    part.unlink(missing_ok=True)
    return False


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--nav-dir', default=str(ROOT / 'data/raw/broadcast_navigation'))
    ap.add_argument('--check', action='store_true', help='verify local files only')
    a = ap.parse_args()
    out = Path(a.nav_dir)
    out.mkdir(parents=True, exist_ok=True)
    rows = list(csv.DictReader(open(MANIFEST, encoding='utf-8')))
    bad = []
    for row in rows:
        dest = out / row['file']
        if not a.check and not verify(dest, row):
            print(f"downloading {row['file']}", flush=True)
            fetch(row['url'], dest)
        if not verify(dest, row):
            bad.append(row['file'])
            print(f"MISSING OR MISMATCHED {row['file']}", flush=True)
    print(f'{len(rows) - len(bad)}/{len(rows)} files verified in {out}')
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
