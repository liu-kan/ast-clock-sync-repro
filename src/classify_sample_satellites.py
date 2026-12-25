"""Classify exploratory BeiDou PRNs using the local, dated IGS metadata."""
from pathlib import Path
import argparse
import csv
import hashlib

ROOT = Path(__file__).resolve().parents[1]


def classify(study: Path, output: Path) -> None:
    with (study / "reports/Data_Manifest.csv").open(encoding="utf-8-sig", newline="") as f:
        row, = (r for r in csv.DictReader(f) if r["role"] == "satellite_identification")
    payload = (study / row["file"]).read_bytes()
    if not payload.startswith(b"%=SNX") or hashlib.sha256(payload).hexdigest() != row["sha256"]:
        raise ValueError("Expected the study's verified 2025 SINEX metadata.")
    ident, assignments, block = {}, [], None
    for line in payload.decode("ascii", errors="replace").splitlines():
        if line.startswith("+"):
            block = line[1:].strip()
            continue
        if line.startswith("-"):
            block = None
            continue
        if not line.strip() or line.lstrip().startswith("*"):
            continue
        fields = line.split()
        if block == "SATELLITE/IDENTIFIER" and len(fields) >= 4:
            ident[fields[0]] = fields[3]
        if block == "SATELLITE/PRN" and len(fields) >= 4:
            assignments.append(fields[:4])
    start, end = "2025:205:43200", "2025:205:57600"
    with (study / "results/code_mgex_sample_availability.csv").open(encoding="utf-8-sig", newline="") as f:
        sample, = (r for r in csv.DictReader(f) if r["system"] == "C")
    with output.open("x", encoding="utf-8-sig", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["prn", "svn", "igs_satellite_block", "classification"])
        for prn in sample["common_satellites"].split(";"):
            matches = [svn for svn, a, b, p in assignments
                       if p == prn and a <= start and (b == "0000:000:00000" or b >= end)]
            if len(matches) != 1:
                writer.writerow([prn, "", "", "AMBIGUOUS OR UNRESOLVED"])
                continue
            svn = matches[0]
            kind = ident.get(svn, "")
            family = next((x for x in ("BDS-3", "BDS-2") if kind.startswith(x)), "OTHER OR UNRESOLVED")
            writer.writerow([prn, svn, kind, family])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", type=Path, default=ROOT)
    parser.add_argument("--out", type=Path, required=True, help="New local CSV file")
    args = parser.parse_args()
    classify(args.study, args.out)
