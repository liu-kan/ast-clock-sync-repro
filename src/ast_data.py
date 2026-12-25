"""Read only aggregate and diagnostic tables released with the AST study.

Panel arrays follow the printed row order. The renderer uses numeric inputs
only and does not load raw clock products or previously rendered images.
"""
from collections import defaultdict
import csv
import hashlib
import json
from pathlib import Path

import numpy as np

T0, T14, T11, T24, T21 = NETS = ("T0_geometry", "T1_cap4", "T1_cap1", "T2_cap4", "T2_cap1")
NETWORK_NAMES = ("T0", "T1/4", "T1/1", "T2/4", "T2/1")
NORMAL, HET, STEP, FREQ, BIAS, BURST, BLOCK, MIX = SCENARIOS = (
    "normal", "heterogeneous_5", "clock_jump", "frequency_010",
    "bias_5sigma", "node_burst_only", "block_70", "storm_100")
SCENARIO_NAMES = ("Normal", "Het-5", "Step", "Freq.", "Bias-5σ", "Burst", "Blk-70%", "Mixed")
FULL, HUBER, REC = "ea_adts", "robust", "recovery_huber"
STUD, GAUSS = "student_t_q0.001_a0.5", "kalman_q0.001_a0.5"
BDSR, ASYNC, PLUS = "bdsr", "bdsr_async", "bdsr_async_plus"
DKCF, RDIF = "dkcf", "rdif"
MAIN = ("fixed", HUBER, REC, FULL, GAUSS, STUD, DKCF, RDIF, BDSR, ASYNC, PLUS)
FIVE = (FULL, DKCF, RDIF, STUD, PLUS)
AERO = (FULL, REC, DKCF, RDIF, STUD, BDSR, ASYNC, PLUS)
NET_METHODS = (FULL, DKCF, RDIF, STUD, ASYNC, PLUS)
FAULTS = ("rand_jump", "rand_freq", "rand_compound")
SWITCHES = ("fixed_bdsr_async", "static_initial_select", "fixed_student_t",
            "fixed_rdif", "dynamic_bdsr_async_plus", "lww_bitset_async_plus",
            "bumpless_handoff_async_plus")
OOSM = (STUD, "student_t_oosm", PLUS, "bdsr_async_plus_oosm")
VARIANTS = ("V0_recovery_huber", "V1_add_decoupled_drift", "V2_add_precision_center",
            "V3_full_bdsr", "V4_full_bdsr_async", "LOO1_no_decoupled_drift",
            "LOO2_no_precision_center", "LOO3_no_drift_reset")
NOMINAL = {"drift_scale_ratio": .5, "drift_gate_mult": 1.5, "slope_tol_floor": 6.,
           "async_window": 8., "async_drift_prop_sd": .25}
TAUS = (30, 60, 120, 300, 600, 1200, 3600, 7200)
OLD = ("fixed", HUBER, REC, FULL, "no_history", "chr", "chr_one_round", GAUSS, STUD)
DIST = ("fixed", HUBER, REC, FULL, "chr", GAUSS, STUD)
CENTERS = (HUBER, REC, FULL, "no_history", "chr", GAUSS, STUD)
GRID = ("consensus", *OLD[:4], "quality_huber", *OLD[4:])
DYNAMIC = (FULL, "no_history", "no_robust", "no_coupling", "no_recovery",
           "no_quality_floor", "no_error", HUBER, REC, "fixed")
# Order by units and contrast identity. Sorting the CSV must not change the plot.
CONTRASTS = (
    (T0, NORMAL, PLUS, FULL, "tail_mean_rmse_ns"),
    (T0, MIX, PLUS, REC, "tail_mean_rmse_ns"),
    (T0, MIX, PLUS, RDIF, "post_fault_mean_rmse_ns"),
    (T0, FAULTS[2], PLUS, DKCF, "tail_mean_rmse_ns"),
    (T14, MIX, PLUS, STUD, "tail_mean_rmse_ns"),
    (T11, MIX, PLUS, ASYNC, "offline_attained"),
    (T24, MIX, PLUS, ASYNC, "offline_attained"),
    (T21, STEP, PLUS, ASYNC, "offline_attained"),
    (T0, STEP, BDSR, HUBER, "restricted_confirmation_s"),
)


def require(test, reason):
    if not test:
        raise ValueError(reason)


def index(rows, *fields):
    result = {}
    for row in rows:
        key = tuple(row[k] for k in fields)
        require(key not in result, f"Duplicate {fields}: {key}")
        result[key] = row
    return result


def matrix(rows, columns):
    arr = np.array([[float(r[k]) for k in columns] for r in rows])
    require(arr.size > 0 and np.all(np.isfinite(arr)), f"Missing or invalid {columns}")
    return arr


def vector(table, network, scenario, methods, key="tail_mean_ns"):
    return matrix((table[network, scenario, m] for m in methods), [key])[:, 0]


def curve(rows, x, *ys):
    arr = matrix(rows, (x, *ys))
    arr = arr[np.argsort(arr[:, 0])]
    require(np.all(np.diff(arr[:, 0]) > 0), f"Repeated {x}")
    return arr.T


# Bind the repaired burst-chain tables explicitly. Missing files must fail,
# even when a historical table of the same name exists.
ANALYSES = "analyses/experiments/results/"
CORRECTED = {
    "results_summary/external_2026_24h_summary.csv",
    "results_summary/external_2026_by_date.csv",
    "results_summary/external_2026_hierarchical_bootstrap_holm.csv",
    "results_summary/external_2026_random_fault_summary.csv",
}


class Study:
    def __init__(self, root):
        self.root = Path(root)
        self.sources = {}

    def file(self, path):
        if path in CORRECTED:
            path = ANALYSES + "overlay/" + Path(path).name
        f = self.root / path
        if not f.is_file():
            raise FileNotFoundError(
                f"Missing {path}. Use the companion data record's --prepare-study and render from that workspace."
            )
        with f.open("rb") as stream:
            self.sources[path] = hashlib.file_digest(stream, "sha256").hexdigest()
        return f

    def rows(self, name):
        path = (name if "/" in name else "results_summary/" + name) + ".csv"
        with self.file(path).open(encoding="utf-8-sig", newline="") as stream:
            yield from csv.DictReader(stream)

    def table(self, name, *keys):
        return index(self.rows(name), *(keys or ("network", "scenario", "method")))

    def traces(self):
        rows = [r for r in self.rows("results/dynamic_development/galileo_diagnostic_plot")
                if r["day"] == "20250710"]
        meta = self.table("results/dynamic_development/galileo_normal_diagnosis", "day", "method")
        traces = {}
        for m in (FULL, HUBER):
            subset = [r for r in rows if r["method"] == m]
            t, e, w = curve(subset, "time_s", "phase_error_ns", "incoming_weight")
            sampled = [r for r in subset if float(r["sampled_lambda2"] or "nan") > 0]
            ts, lam = curve(sampled, "time_s", "sampled_lambda2")
            check = meta["20250710", m]
            require(check["satellite"] == "E16" and len(t) == 480 and
                    np.isclose(e[-1], float(check["final_phase_error_ns"]), atol=1e-10, rtol=0),
                    "Trace identity or length changed")
            traces[m] = dict(hours=t/3600, phase=e, weight=w, sampled_hours=ts/3600,
                             connectivity=lam)
        return traces

    def current(self):
        d = {"Fig1": {}}
        phys = list(self.rows("clock_trajectory_physics_12dates"))
        require(len(phys) == 36, "Expected 12 dates × 3 systems")
        systems = {}
        for system, fail in [("gps", False), ("bds3", False),
                             ("galileo", False), ("galileo", True)]:
            key = system + ("_fail" if fail else "")
            systems[key] = matrix((r for r in phys if r["system"] == system and
                                   r["omco_fail"] == str(fail)),
                                  ("lpinv_d_rms_0_15_ns", "fiedler_d_proj_0_60"))
        require(sum(map(len, systems.values())) == len(phys), "Unexpected failure label")
        intervention = list(self.rows("galileo_causal_intervention"))
        values, counts = [], []
        for role, test in [("failing_reserved", "neutralize_E14_E11"),
                           ("passing_reserved", "inject_dipole_on_normal_pair")]:
            for op in ("baseline", test):
                rows = [r for r in intervention if r["date_role"] == role and r["intervention"] == op]
                require(len(set(r["date"] for r in rows)) == len(rows) == 2 and
                        all(int(r["realizations"]) == 10 for r in rows), "Intervention design changed")
                values.append(np.mean([float(r["omco_tail_mean_ns"]) for r in rows]))
                counts.append(sum(int(r["realizations"]) for r in rows))
        d["Fig2"] = dict(regimes=systems, traces=self.traces(), means=np.array(values),
                         counts=counts, all_runs=sum(int(r["realizations"]) for r in intervention))

        t, *rmse = curve(self.rows("phase2_error_trace"), "time_s", "ea_phase_rmse_ns",
                         "bdsr_phase_rmse_ns", "ea_drift_rmse_ps_s", "bdsr_drift_rmse_ps_s")
        lag = curve(self.rows("phase2_thm2_by_tau"), "tau", "count", "emp_mean_ns", "bnd_mean_ns",
                    "emp_q95_ns", "bnd_q95_ns", "violations")
        require(np.array_equal(lag[0], np.arange(9)) and lag[1, -1] == 1, "Unexpected lag support")
        require(np.all(np.array(rmse)[:, 0] == 0) and np.all(np.array(rmse)[:, 1:] > 0),
                "Expected one zero at the origin of each log trace")
        d["Fig3"] = dict(hours=t/3600, rmse=np.array(rmse), lag=lag)

        base = []
        for source in ("results/final_study/summary", "results/extension_study/summary"):
            for r in self.rows(source):
                base.append(dict(r, attained_pct=100*(1-float(r["nonattainment_fraction"]))))
        base.extend(self.rows("reserved_2025_extended_methods"))
        reserved = index(base, "network", "scenario", "method")
        require(len(reserved) == 640, "Expected 640 distinct 2025 records")
        mixed = vector(reserved, T0, MIX, MAIN)
        d["Fig4"] = dict(step=vector(reserved, T0, STEP, MAIN, "restricted_confirmation_s"),
                         mixed=mixed, heat=np.array([vector(reserved, T0, s, MAIN) for s in SCENARIOS]).T,
                         attained=vector(reserved, T14, MIX, MAIN, "attained_pct"))
        abl = list(self.rows("bdsr_ablation_dev_val"))
        sens = list(self.rows("bdsr_sensitivity_dev_val"))
        means = [matrix((r for r in abl if r["variant"] == v),
                        ("tail_mean_rmse_ns", "post_fault_mean_rmse_ns")).mean(0) for v in VARIANTS]
        kappa = curve((r for r in sens if r["parameter"] == "huber_kappa"),
                      "value", "tail_mean_ns", "attained_pct")
        sweep = {}
        for key, nominal in NOMINAL.items():
            x, y = curve((r for r in sens if r["parameter"] == key), "value", "tail_mean_ns")
            if key == "slope_tol_floor":
                # The implementation saturates below the floor. Confirm the
                # plateau before hiding repeated points on this axis.
                require(np.any(x == nominal) and np.all(y[x <= nominal] == y[x == nominal][0]),
                        "Unexpected response below the slope floor")
                x, y = x[x >= nominal], y[x >= nominal]
            sweep[key] = (x/nominal, y)
        d["Fig5"] = dict(ablation=np.array(means), kappa=kappa, sweep=sweep)

        switch = self.table("switching_regime_results", "transition", "scenario", "strategy")
        pairs = (("T0_to_T2_cap1", STEP), ("T2_cap1_to_T0", MIX))
        oosm = self.table("external_2026_oosm_sensitivity")
        d["Fig6"] = dict(
            networks=np.array([vector(reserved, n, MIX, NET_METHODS, "attained_pct") for n in NETS]).T,
            sparse=np.array([vector(reserved, T21, s, (FULL, ASYNC, STUD, PLUS), "attained_pct")
                             for s in (NORMAL, STEP, FREQ, BIAS)]).T,
            switching=np.array([matrix((switch[t, s, m] for m in SWITCHES),
                                       ("post_mean_ns", "attained_pct")) for t, s in pairs]),
            oosm=np.array([vector(oosm, n, MIX, OOSM, "attained_pct") for n in (T24, T21)]).T)

        core = self.table("external_2026_core_summary")
        daily = self.table("external_2026_by_date", "date", "network", "scenario", "method")
        dates = sorted(set(k[0] for k in daily))
        require(len(dates) == 20, "Expected 20 dates")
        timeline = matrix((daily[day, T0, MIX, m] for m in (FULL, RDIF, STUD, PLUS)
                           for day in dates), ["tail_mean_ns"]).reshape(4, len(dates))
        random = self.table("external_2026_random_fault_summary")
        inference = self.table("external_2026_hierarchical_bootstrap_holm", "network", "scenario",
                               "method", "comparator", "metric")
        require(set(inference) == set(CONTRASTS) and all(int(r["independent_dates"]) == 20
                for r in inference.values()), "Unexpected contrast family")
        ci = matrix((inference[k] for k in CONTRASTS), ("mean_diff", "ci95_low", "ci95_high", "p_holm"))
        ci[5:8, :3] *= 100  # attainment fractions -> percentage points, never rescale the p-values
        d["Fig7"] = dict(dates=dates, timeline=timeline, ci=ci,
                         faults=np.array([vector(random, T0, s, FIVE) for s in FAULTS]),
                         years=np.array([mixed, vector(core, T0, MIX, MAIN)]))
        full_day = self.table("external_2026_24h_summary")
        matched = self.table("external_2026_matched_gfz_summary", "center", "network", "scenario", "method")
        centers = matrix((matched[c, T0, MIX, m] for c in ("CODE", "GFZ") for m in FIVE),
                         ["tail_mean_ns"]).reshape(2, -1)
        d["Fig8"] = dict(day=np.array([vector(full_day, T0, s, FIVE) for s in (NORMAL, FAULTS[2])]),
                         tdev=matrix((full_day[T0, NORMAL, m] for m in FIVE),
                                     [f"tdev_tau{tau}s_ns" for tau in TAUS]),
                         centers=centers, delta_ps=1000*(centers[0]-centers[1]))
        cost = self.table("v2_computational_cost", "method")
        d["Fig9"] = dict(tail=vector(core, T0, MIX, AERO),
                         worst=vector(core, T0, MIX, AERO, "worst_node_post_p95_ns"),
                         outage=vector(core, T14, MIX, AERO, "total_outage_s"),
                         relapse=vector(core, T14, MIX, AERO, "re_loss_pct"),
                         drift=1000*vector(core, T0, MIX, AERO, "drift_tail_ns_s"),
                         cost=matrix((cost[m,] for m in AERO), ("ms_per_epoch", "peak_memory_kb")))
        d["Fig10"] = self.interventions()
        return d

    def interventions(self):
        import pandas as pd

        names = ("event_steps", "diagnostic", "history_trajectory", "mass_cap",
                 "direction_evaluation", "ramp_pooled", "increment_summary",
                 "spacing_prior_summary")
        tables = {k: pd.read_csv(self.file(ANALYSES + k + ".csv")) for k in names}
        clock = tables["event_steps"]
        epochs = pd.date_range("2026-02-10", periods=2880, freq="30s")
        require(np.array_equal(pd.to_datetime(clock.end_GPST), epochs),
                "Expected a complete day in GPST")
        require(np.isfinite(clock[["E14", "E11", "prior"]].iloc[1:]).all().all(),
                "Missing Galileo increment")
        return tables

    def dynamic(self):
        rows = self.table("results/dynamic_development/galileo_component_attribution", "method", "day")
        dates = sorted({k[1] for k in rows})
        require(dates == ["20250710", "20250724", "20250810", "20250824"], "Unexpected study dates")
        grid = matrix((rows[m, day] for m in DYNAMIC for day in dates),
                      ("tail_mean_rmse_ns",)).reshape(10, 4)
        return {"Dynamic_Attribution": dict(heat=grid, traces=self.traces())}

    def legacy(self):
        s = self.table("results/final_study/summary")
        by_day = self.table("results/final_study/by_date_system", "network", "scenario",
                            "method", "day", "system")
        receipt = json.loads(self.file("results/final_study/verification.json").read_text("utf-8-sig"))
        distributions = defaultdict(list)
        packets = {n: np.zeros(5, dtype=np.int64) for n in NETS}
        fields = ("fresh_packets", "late_rejected_packets", "expired_packets",
                  "pending_packets", "captured_packets")
        n = 0
        for row in self.rows("results/final_study/metrics"):
            n += 1
            if row["scenario"] != MIX:
                continue
            if row["network"] == T0 and row["method"] in DIST:
                distributions[row["method"]].append(float(row["tail_mean_rmse_ns"]))
            if row["method"] == FULL:
                packets[row["network"]] += [int(row[k]) for k in fields]
        require(receipt["status"] == "PASS" and n == receipt["outputs"] == 66000,
                "Unexpected final-study receipt or record count")
        for v in packets.values():
            require(sum(v[:4]) == v[4] and v[4] > 0, "Packets do not balance")
        require(all(len(distributions[m]) == 360 for m in DIST), "Incomplete ECDFs")
        d = {"Fig1_Study": {}}
        d["Fig2_Tradeoffs"] = dict(
            step=vector(s, T0, STEP, OLD, "restricted_confirmation_s"),
            mixed=vector(s, T0, MIX, OLD),
            cdf={m: np.sort(distributions[m]) for m in DIST},
            missed=100*np.array([vector(s, T0, v, OLD, "nonattainment_fraction") for v in (STEP, MIX)]))
        days = ("20251110", "20251124", "20251210", "20251224")
        systems = ("gps", "galileo", "bds3")
        heat = matrix((by_day[T0, v, m, day, sys] for v in (NORMAL, MIX) for day in days
                       for sys in systems for m in DIST[:-1]), ("tail_mean_ns",)).reshape(2, 12, 6)
        d["Fig3_ReservedDays"] = dict(heat=heat)
        d["Fig4_Networks"] = dict(
            support=100*matrix((s[net, MIX, FULL] for net in NETS),
                               ("fresh_support_fraction", "legal_support_fraction")),
            tracking=np.array([vector(s, net, MIX, DIST) for net in NETS]),
            missed=100*np.array([vector(s, net, MIX, DIST, "nonattainment_fraction") for net in NETS]),
            accepted=np.array([100*v[0]/v[4] for v in packets.values()]))
        d["Fig6_ScenarioGrid"] = dict(heat=np.array([vector(s, T0, v, GRID) for v in SCENARIOS]).T)
        t = self.table("results/matched_centers/summary", "center", "scenario", "method")
        p = list(self.rows("results/matched_centers/paired_center_differences"))
        data = matrix((t[c, MIX, m] for c in ("CODE", "GFZ") for m in CENTERS),
                      ["tail_mean_ns"]).reshape(2, 7)
        pairs = np.array([[float(r["tail_mean_rmse_ns_CODE_minus_GFZ"]) for r in p
                           if r["scenario"] == MIX and r["method"] == m] for m in CENTERS])
        require(pairs.shape == (7, 40) and np.allclose(pairs.mean(1), data[0]-data[1], atol=1e-12),
                "Paired record mismatch")
        d["Fig7_CenterSensitivity"] = dict(centers=data, pairs=pairs)
        return d
