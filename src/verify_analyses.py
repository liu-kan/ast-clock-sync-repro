"""Read-only verification of the reproducibility package with Python 3.11+.

Run at any location. The file list binds the distributed checkout, including the
historical material. Unlisted local files (virtual environments, downloaded data
or outputs in separate directories) are ignored. A successful check establishes
consistency with this manifest; it does not authenticate a publication venue.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path, PurePosixPath
import re

ROOT = Path(__file__).resolve().parents[1]
INDEX = ROOT / 'analyses/SHA256SUMS'


def sha256(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def check_list(index, directory):
    result = {}
    for line in index.read_text(encoding='utf-8').splitlines():
        match = re.fullmatch(r'([a-f0-9]{64})  (.+)', line)
        if not match:
            raise ValueError('Invalid record in ' + str(index))
        expected, name = match.groups()
        relative = PurePosixPath(name)
        target = directory / relative
        if (relative.is_absolute() or '..' in relative.parts or '\\' in name or
                name in result or not target.resolve().is_relative_to(directory.resolve())):
            raise ValueError('Unexpected manifest path: ' + name)
        if not target.is_file() or sha256(target) != expected:
            raise ValueError('Missing file or different bytes: ' + str(target))
        result[name] = expected
    if not result:
        raise ValueError('Empty manifest: ' + str(index))
    return result


def verify():
    sha = check_list(INDEX, ROOT)
    prior_dir = ROOT / 'prior_sensitivity/results'
    prior = check_list(prior_dir / 'SHA256SUMS', prior_dir)
    pages = {k: sha['docs/' + k + '.html'] for k in ('index', 'hold', 'recovery')}
    for name in ('index', 'hold', 'recovery'):
        html = (ROOT / 'docs' / f'{name}.html').read_text(encoding='utf-8')
        if re.search(r'(?i)<script\b[^>]*\ssrc=', html) or 'Plotly' not in html:
            raise ValueError('Unexpected HTML bundle content: docs/' + name + '.html')
    photos = {k for k in sha if re.fullmatch(r'figures/Fig\d+\.pdf', k)}
    if photos != {f'figures/Fig{i}.pdf' for i in range(1, 11)}:
        raise ValueError('Incomplete figure PDF set')
    for path in photos:
        data = (ROOT / path).read_bytes()
        if not data.startswith(b'%PDF-') or b'/Subtype /Image' in data or b'/FontFile2' not in data:
            raise ValueError('Unexpected vector PDF content: ' + path)
    sources = json.loads((ROOT / 'analyses/checks/figure_sources.json').read_text(encoding='utf-8'))
    if len(sources) != 28 or any(sha.get(k) != v for k, v in sources.items()):
        raise ValueError('The renderer inputs differ from the recorded figure sources')
    if any(name.lower().endswith(('.clk.gz', '.sp3.gz', '.rnx.gz', '.snx', '.npz', '.rpm', '.m'))
           for name in sha):
        raise ValueError('A file outside the intended distribution appears in the index')
    required = {
        'analyses/event_day/results/replay/runs.csv.gz',
        'analyses/event_day/results/replay/paths.csv.gz',
        'analyses/event_day/verify.py',
        'analyses/event_day/reference_sensitivity.py',
        'analyses/event_day/results/references/reference_choices.csv',
        'analyses/event_day/results/references/reference_sensitivity.json',
        'analyses/experiments/src/run_all.py',
        'analyses/audit/validate_contrasts.py',
        'src/render_figures.py',
        'src/verify_analyses.py',
        'configs/external_2026_freeze.json',
    }
    if not required.issubset(sha):
        raise ValueError('Incomplete distribution: ' + str(required - set(sha)))
    return dict(
        manifest=sha256(INDEX),
        checked=len(sha),
        prior_files=len(prior),
        figures=len(photos),
        figure_inputs=len(sources),
        pages=pages,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--save', type=Path, help='Write a new JSON receipt')
    args = parser.parse_args()
    result = verify()
    print(json.dumps(result, indent=2))
    if args.save:
        with args.save.open('x', encoding='utf-8') as f:
            json.dump(result, f, indent=2)
            f.write('\n')


if __name__ == '__main__':
    main()
