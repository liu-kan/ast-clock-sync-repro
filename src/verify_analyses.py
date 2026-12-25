"""Verify the checkout or an assembled study with Python 3.11+.

The code index covers the published checkout. The data record contributes two
separately pinned indexes in a workspace. Require all six locally reconstructed
tables with --require-data. GNSS originals and NPZ members are checked by
verify_inputs.py during study preparation, outside the checkout.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import re

from build_site import PAGES, verify_site

ROOT = Path(__file__).resolve().parents[1]
INDEX = ROOT / "analyses/SHA256SUMS"
REFERENCE = "02_Study_Reference/SHA256SUMS"
LOCAL = "LOCAL_REBUILD.sha256"


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read_list(index):
    result = {}
    for line in index.read_text(encoding="utf-8").splitlines():
        match = re.fullmatch(r"([a-f0-9]{64})  (.+)", line)
        if not match:
            raise ValueError("Invalid record in " + str(index))
        expected, name = match.groups()
        path = PurePosixPath(name)
        if (path.is_absolute() or ".." in path.parts or "\\" in name or ":" in name
                or name != path.as_posix() or name in result):
            raise ValueError("Unexpected manifest path: " + name)
        result[name] = expected
    if not result:
        raise ValueError("Empty manifest: " + str(index))
    return result


def checked(entries, directory=ROOT):
    for name, expected in entries.items():
        target = directory / name
        if target.resolve() != target or not target.is_file() or sha256(target) != expected:
            raise ValueError("Missing, linked or different bytes: " + str(target))
    return entries


def materials(need_reference, need_all):
    anchors = read_list(ROOT / "analyses/DATA.sha256")
    if set(anchors) != {REFERENCE, LOCAL}:
        raise ValueError("Unexpected study indexes")
    ref = ROOT / "analyses/reference.sha256"
    local = ROOT / "analyses/rebuild.sha256"
    if not any(p.exists() or p.is_symlink() for p in (ref, local)):
        if need_reference or need_all:
            raise ValueError("Run the data record's verify_data_package.py with --workspace or --prepare-study.")
        return {}, {}, "code and published graphics"
    checked({"analyses/reference.sha256": anchors[REFERENCE], "analyses/rebuild.sha256": anchors[LOCAL]})
    reference = checked(read_list(ref))
    generated = read_list(local)
    if len(reference) != 233 or len(generated) != 6 or reference.keys() & generated.keys():
        raise ValueError("Unexpected reference inventory")
    if need_all or any((ROOT / name).exists() or (ROOT / name).is_symlink() for name in generated):
        return reference, checked(generated), "code, public reference and reconstructed tables"
    return reference, {}, "code and public reference only"


def verify(need_reference=False, need_all=False):
    code = checked(read_list(INDEX))
    if any(name.lower().endswith((".csv", ".gz", ".xz", ".snx", ".npz", ".npy", ".rpm", ".m"))
           or Path(name).name.startswith("download_") for name in code):
        raise ValueError("Unexpected data or retrieval utility in the code index")
    keys = {"analyses/DATA.sha256", "analyses/event_day/verify.py",
            "analyses/event_day/reference_sensitivity.py", "analyses/experiments/src/run_all.py",
            "analyses/audit/validate_contrasts.py", "src/render_figures.py", "src/verify_analyses.py",
            "src/rebuild_local_tables.py", "configs/external_2026_freeze.json",
            "src/build_site.py", "src/site_plots.py", "src/ast_companions.py"}
    if not keys.issubset(code):
        raise ValueError("Incomplete code distribution: " + str(keys - set(code)))
    website = verify_site(ROOT / "docs")
    if {"docs/" + k: v for k, v in website.items()} != {k: v for k, v in code.items() if k.startswith("docs/")}:
        raise ValueError("Website assets do not match the release index.")
    pages = {Path(page).stem: website[page] for page in PAGES}
    photos = {k for k in code if re.fullmatch(r"figures/Fig\d+\.pdf", k)}
    if photos != {f"figures/Fig{i}.pdf" for i in range(1, 11)}:
        raise ValueError("Incomplete figure PDF set")
    for path in photos:
        data = (ROOT / path).read_bytes()
        if not data.startswith(b"%PDF-") or b"/Subtype /Image" in data or b"/FontFile2" not in data:
            raise ValueError("Unexpected vector PDF content: " + path)
    ref, local, scope = materials(need_reference, need_all)
    prior, inputs = {}, 0
    if ref:
        required = {"analyses/event_day/results/replay/runs.csv.gz",
                    "analyses/event_day/results/replay/paths.csv.gz",
                    "analyses/event_day/results/references/reference_choices.csv",
                    "analyses/event_day/results/references/reference_sensitivity.json"}
        if not required.issubset(ref) or code.keys() & (ref.keys() | local.keys()):
            raise ValueError("Missing or overlapping study files")
        prior_dir = ROOT / "prior_sensitivity/results"
        prior = checked(read_list(prior_dir / "SHA256SUMS"), prior_dir)
        sources = json.loads((ROOT / "analyses/checks/figure_sources.json").read_text(encoding="utf-8"))
        expected = ref | read_list(ROOT / "analyses/rebuild.sha256")
        if len(sources) != 28 or any(expected.get(k) != v for k, v in sources.items()):
            raise ValueError("The renderer inputs differ from the recorded figure sources")
        inputs = len(sources.keys() & (ref.keys() | local.keys()))
        if inputs != (28 if local else 27):
            raise ValueError("Incomplete figure source set")
    return dict(scope=scope, manifest=sha256(INDEX), checked=len(code)+len(ref)+len(local),
                code_files=len(code), reference_files=len(ref), reconstructed_files=len(local),
                prior_files=len(prior), figures=len(photos), figure_inputs=inputs, pages=pages,
                website_files=len(website))


def check_clean():
    """Require a release tree with no unindexed material. Ignore Git and local tool caches."""
    names = set(read_list(INDEX)) | {"analyses/SHA256SUMS"}
    ignored = {".git", ".venv", "__pycache__", ".pytest_cache", ".mypy_cache", ".ruff_cache"}
    for root, folders, files in os.walk(ROOT):
        folders[:] = [n for n in folders if n not in ignored]
        for name in folders + files:
            path = Path(root) / name
            rel = path.relative_to(ROOT).as_posix()
            if path.is_symlink() or (name in files and rel != ".git" and rel not in names):
                raise ValueError("Unlisted file or link in the code release: " + rel)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-clean", action="store_true", help="Reject unlisted files in a code release.")
    parser.add_argument("--require-reference", action="store_true", help="Require the public reference tables.")
    parser.add_argument("--require-data", action="store_true", help="Also require all six reconstructed tables.")
    parser.add_argument("--save", type=Path, help="Write a new JSON receipt")
    args = parser.parse_args()
    if args.check_clean and (args.require_reference or args.require_data):
        parser.error("--check-clean applies to the original code release only.")
    try:
        result = verify(args.require_reference, args.require_data)
        if args.check_clean:
            check_clean()
            result["clean_code_release"] = True
        message = json.dumps(result, indent=2)
        if args.save:
            with args.save.open("x", encoding="utf-8") as f:
                f.write(message + "\n")
    except (OSError, ValueError, KeyError) as exc:
        parser.exit(1, f"[ERROR] {exc}\n")
    print(message)


if __name__ == "__main__":
    main()
