"""Reconstruct six local reference tables from verified products, outside the checkout.

The two study selection files retain the authors' QC decisions. Insert the exact
header fields from the local CLK and SP3 originals before preparing NPZ files.
The final three tables use the same event and service routines as the replay.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tempfile

from classify_sample_satellites import classify

ROOT = Path(__file__).resolve().parents[1]


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def excerpt(path, mode):
    values = []
    with gzip.open(path, "rt", encoding="ascii") as f:
        for line in f:
            if "END OF HEADER" in line or line.startswith("* "):
                break
            if mode == "orbit":
                keep = line.startswith(("#", "%c"))
            else:
                keep = ("ANALYSIS CLK REF" in line or "TIME SYSTEM ID" in line
                        or "broadcast GPS time" in line
                        or (mode == "quality" and "clock interpolation" in line))
            if keep:
                values.append(line.strip())
    if not values:
        raise ValueError(f"No matching header fields in {path}")
    return " | ".join(values)


def headers(out):
    out.mkdir(parents=True)
    sources = {(r["date"], r["provider"], r["kind"]): ROOT / r["file"]
               for r in rows(ROOT / "reports/Data_Manifest.csv") if r["kind"] in ("clock", "orbit")}
    for stem, before, extras in [
        ("matched_center_availability", "scope", ["gfz_clock_header", "code_clock_header"]),
        ("code_mgex_candidate_quality", "qualification", ["clock_metadata", "orbit_metadata"]),
    ]:
        records = rows(ROOT / "results" / (stem + "_selection.csv"))
        keys = list(records[0])
        at = keys.index(before)
        with (out / (stem + ".csv")).open("x", encoding="utf-8-sig", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=keys[:at] + extras + keys[at:], lineterminator="\n")
            writer.writeheader()
            for row in records:
                date = row["date"]
                clock = sources[date, "CODE", "clock"]
                if before == "scope":
                    row[extras[0]] = excerpt(sources[date, "GFZ", "clock"], "matched")
                    row[extras[1]] = excerpt(clock, "matched")
                else:
                    row[extras[0]] = excerpt(clock, "quality")
                    row[extras[1]] = excerpt(sources[date, "CODE", "orbit"], "orbit")
                writer.writerow(row)
    classify(ROOT, out / "code_mgex_sample_beidou_classification.csv")


def observations(out):
    env = dict(os.environ, AST_PUBLIC=str(ROOT), AST_DATA=str(ROOT / "data"),
               AST_NAV=str(ROOT / "data/raw/broadcast_navigation"))
    for script in ("event", "service"):
        subprocess.run([sys.executable, "-B", str(ROOT / "analyses/experiments/src" / (script + ".py")),
                        "--out", str(out)], env=env, stdout=subprocess.DEVNULL, check=True)


def rebuild(phase):
    if not __debug__:
        raise ValueError("Run without -O.")
    index = ROOT / "analyses/rebuild.sha256"
    if not index.is_file() or (ROOT / ".git").exists():
        raise ValueError("Use --prepare-study in the companion data record to create an isolated workspace.")
    target = Path("results" if phase == "headers" else "analyses/experiments/results")
    expected = {}
    for line in index.read_text(encoding="utf-8").splitlines():
        digest, rel = line.split("  ", 1)
        if Path(rel).parent == target:
            expected[Path(rel).name] = digest
    if len(expected) != 3 or any(not n.endswith(".csv") for n in expected):
        raise ValueError(f"Invalid local table index for {phase}")
    missing = []
    for name, digest in expected.items():
        path = ROOT / target / name
        if path.is_symlink() or (path.exists() and hashlib.sha256(path.read_bytes()).hexdigest() != digest):
            raise ValueError(f"Conflicting local file {path}")
        if not path.exists():
            missing.append(name)
    if missing:
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "tables"
            (headers if phase == "headers" else observations)(out)
            files = {n: (out / n).read_bytes().replace(b"\r\n", b"\n") for n in expected}
            for name, digest in expected.items():
                if hashlib.sha256(files[name]).hexdigest() != digest:
                    raise ValueError(f"Reconstructed table differs from the historical bytes: {name}")
            for name in missing:
                with (ROOT / target / name).open("xb") as f:
                    f.write(files[name])
    print(f"[PASS] {phase}: verified 3 local tables, {len(missing)} rebuilt.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("headers", "observations"))
    rebuild(parser.parse_args().phase)
