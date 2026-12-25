"""Prepare only the plotted quantities for the two companion experiments."""

import csv
from pathlib import Path

from ast_data import require
from site_plots import SCORE_GROUPS, write_plot

DATA = Path(__file__).resolve().parents[1] / "analyses/experiments"


def read_rows(path):
    with (DATA / path).open(encoding="utf-8", newline="") as source:
        return list(csv.DictReader(source))


def critical_ranges():
    """Keep endpoint strings, including trailing zeroes and the open upper bound."""
    designs = {}
    for row in read_rows("regular/critical.csv"):
        within, across = int(row["internal"]), int(row["cross"])
        key = f"{within}-{across}"
        design = designs.setdefault(key, {"n_in": within, "n_out": across})
        setting = {"1": "on", "0": "off"}[row["history"]]
        require(setting not in design, f"Duplicate history setting for {key}")
        design[setting] = [row["last_pass"], row["first_fail"]]
    require(len(designs) == 6 and all("on" in x and "off" in x for x in designs.values()),
            "Expected six paired two-group designs")
    return designs


def write_companions(dest):
    """Partition the existing interactive display by comparison, without raw products."""
    write_plot(dest, "recovery", critical_ranges())
    rows = read_rows("criteria/scores.csv")
    days = sorted({row["date"] for row in rows})
    require(len(days) == 32 and len(rows) == 8256, "Incomplete hold scores")
    date_index = {day: i for i, day in enumerate(days)}
    values, identities = {}, {}
    for row in rows:
        arm = row["arm"]
        date = date_index[row["date"]]
        identity = (date, int(row["rep"]), row["pattern"], int(row["A"]))
        identities.setdefault(arm, []).append(identity)
        peaks = [float(row[f"peak_{hold}"]) for hold in (5, 15, 30)]
        values.setdefault(arm, []).append([date, *peaks])

    require(set(values) == {arm for group in SCORE_GROUPS.values() for arm in group},
            "Unexpected comparison arms")
    write_plot(dest, "days", days)
    for group, arms in SCORE_GROUPS.items():
        # All arms displayed together must use the very same row order, including
        # repetitions with equal dates. Day counts alone cannot establish pairing.
        baseline = identities[arms[0]]
        require(len(baseline) == len(set(baseline)), f"Duplicate paired run in {group}")
        require(all(identities[arm] == baseline for arm in arms), f"Unpaired runs in {group}")
        write_plot(dest, group, {arm: values[arm] for arm in arms})
