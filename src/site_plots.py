"""Read and write the viewer's local JSON snapshots wrapped in classic scripts.

The assignment wrapper permits file:// viewing without fetch or an HTTP server.
No code is evaluated when checking the snapshots in Python.
"""
import json
import math
from pathlib import Path

FIGURES = tuple(f"Fig{i}" for i in range(1, 11))
SCORE_GROUPS = {
    "priors": ("raw", "raw_H1", "E14", "E11", "frozen", "frozen_H1"),
    "contacts": ("screen", "T1", "T2_normal", "long_normal", "T2_clock_jump",
                 "long_clock_jump", "T2_storm_100", "long_storm_100"),
    **{f"ramp{a}": (f"ramp{a}", f"ramp{a}_H1") for a in (4, 8, 12, 16, 20, 24)},
}
PLOTS = (*FIGURES, "days", "recovery", *SCORE_GROUPS)


def formatted(value, indent=0):
    """One score per line, named fields for traces, no rounding of numeric values."""
    flat = json.dumps(value, ensure_ascii=False, allow_nan=False)
    if len(flat) + indent <= 108 or not isinstance(value, (dict, list)):
        return flat
    pad = " " * (indent + 2)
    if isinstance(value, dict):
        start, end = "{", "}"
        lines = [json.dumps(key) + ": " + formatted(v, indent + 2) for key, v in value.items()]
    else:
        start, end = "[", "]"
        lines = [formatted(v, indent + 2) for v in value]
    return start + "\n" + pad + (",\n" + pad).join(lines) + "\n" + " " * indent + end


def assignment(key):
    if key not in PLOTS:
        raise ValueError(f"Unknown plot: {key}")
    return f'studyPlots["{key}"] = '


def write_plot(dest: Path, key, value):
    source = assignment(key) + formatted(value) + ";\n"
    (dest / f"{key}.js").write_text(source, encoding="utf-8", newline="\n")


def read_plot(directory: Path, key):
    prefix = assignment(key)
    source = (directory / f"{key}.js").read_text(encoding="utf-8")
    if not source.startswith(prefix) or not source.endswith(";\n"):
        raise ValueError(f"Unexpected plot wrapper: {key}")
    return json.loads(source[len(prefix):-2])


def check_plots(directory: Path):
    for name in FIGURES:
        graph = read_plot(directory, name)
        if not graph["layout"]["annotations"] or (name != "Fig1" and not graph["data"]):
            raise ValueError(f"Incomplete {name}")
        for trace in graph["data"]:
            if trace["type"] != "scatter" or len(trace["x"]) != len(trace["y"]):
                raise ValueError(f"Unmatched trace coordinates in {name}")
    designs = read_plot(directory, "recovery")
    if len(designs) != 6 or "3-1" not in designs or "2-2" not in designs:
        raise ValueError("Incomplete recovery designs")
    days = read_plot(directory, "days")
    if len(days) != 32 or days != sorted(set(days)):
        raise ValueError("Expected 32 distinct, ordered dates")
    for group, arms in SCORE_GROUPS.items():
        scores = read_plot(directory, group)
        if set(scores) != set(arms):
            raise ValueError(f"Unexpected arms in {group}")
        reference = [row[0] for row in scores[arms[0]]]
        per_day = 18 if group.startswith("ramp") else 3
        if sorted(reference) != [i for i in range(32) for _ in range(per_day)]:
            raise ValueError(f"Unexpected number of samples in {group}")
        for arm, rows in scores.items():
            if [row[0] for row in rows] != reference or any(
                    len(row) != 4 or not all(math.isfinite(x) and x >= 0 for x in row[1:])
                    for row in rows):
                raise ValueError(f"Invalid or unpaired display values: {arm}")
