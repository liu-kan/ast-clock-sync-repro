"""Verify the event-day files outside the repository.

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

HERE = Path(__file__).resolve().parent


def check(file: Path, row):
    if file.stat().st_size != row['bytes']:
        raise ValueError('Unexpected size: '+str(file))
    with file.open('rb') as f:
        if hashlib.file_digest(f, 'sha256').hexdigest() != row['sha256']:
            raise ValueError('Wrong product digest: '+str(file))
    with gzip.open(file, 'rb') as f:
        while f.read(1 << 20):
            pass


def files(inputs, data):
    catalog = HERE / "products.json"
    if not catalog.is_file():
        raise FileNotFoundError("Missing event catalog. Run the data record's --workspace or --prepare-study first.")
    records = json.loads(catalog.read_text(encoding="utf-8"))
    paths = {}
    for label, item in records.items():
        path = inputs.resolve() / item["file"]
        if label == "CODE" and data:
            # A complete study already has this clock. The event-only workflow uses the separate copy.
            existing = data.resolve() / "raw/external_2026" / item["file"]
            if existing.is_file():
                path = existing
        check(path, item)
        paths[label] = path
    return paths


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--inputs', type=Path, required=True)
    p.add_argument('--data', type=Path, help='Use the existing CODE product under AST_DATA')
    a = p.parse_args()
    for key, name in files(a.inputs, a.data).items():
        print(key, name.name, 'verified')
