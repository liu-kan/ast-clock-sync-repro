"""Verify (or explicitly fetch) the event-day files outside the repository.

The GRG final clock was retrieved through the public IGS data centre at Wuhan
University using anonymous FTP. Every input is checked against the published
size, SHA-256 and gzip integrity before use. A same-name local file with a
different digest is never replaced.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
from pathlib import Path
import tempfile
import urllib.request

HERE = Path(__file__).resolve().parent
FILES = json.loads((HERE/'products.json').read_text(encoding='utf-8'))


def check(file: Path, row):
    if file.stat().st_size != row['bytes']:
        raise ValueError('Unexpected size: '+str(file))
    with file.open('rb') as f:
        if hashlib.file_digest(f, 'sha256').hexdigest() != row['sha256']:
            raise ValueError('Wrong product digest: '+str(file))
    with gzip.open(file, 'rb') as f:
        while f.read(1 << 20):
            pass


def obtain(label, folder, fetch=False):
    item = FILES[label]
    path = folder / item['file']
    if not path.is_file() and fetch:
        folder.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=folder) as tmp:
            candidate = Path(tmp)/item['file']
            with urllib.request.urlopen(item['url'], timeout=120) as reply:
                candidate.write_bytes(reply.read(item['bytes']+1))
            check(candidate, item)
            with path.open('xb') as dst:
                dst.write(candidate.read_bytes())
    check(path, item)
    return path


def files(inputs, data, fetch=False):
    inputs = inputs.resolve()
    expected = {k:inputs for k in FILES}
    if data:
        # Use a matching existing CODE product without modifying AST_DATA.
        raw = data.resolve()/'raw/external_2026'
        if (raw/FILES['CODE']['file']).is_file():
            expected['CODE'] = raw
    if fetch and HERE.parents[1] in (inputs, *inputs.parents):
        raise ValueError('Store the original GNSS files outside this checkout.')
    return {k:obtain(k, folder, fetch) for k,folder in expected.items()}


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--inputs', type=Path, required=True)
    p.add_argument('--data', type=Path, help='Use the existing CODE product under AST_DATA')
    p.add_argument('--fetch', action='store_true', help='Request missing files from the listed providers')
    a = p.parse_args()
    for key, name in files(a.inputs, a.data, a.fetch).items():
        print(key, name.name, 'verified')
