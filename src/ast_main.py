"""Ten publication-size figures for the current submission."""
import numpy as np

from ast_data import (AERO, ASYNC, BDSR, DKCF, FIVE, FULL, HUBER, MAIN, NET_METHODS,
                      NETWORK_NAMES, PLUS, RDIF, SCENARIO_NAMES, STUD, TAUS, require)
from ast_layout import NAMES, Sheet, SYMBOLS, percent, short, shade


def block(p, x, y, w, h, title, body, color, *, size=8, title_size=9, center=False):
    p.rect(x, y, w, h, shade(["#FFFFFF", color], .064 if p.plotly else .052))
    p.rect(x, y, w, 1.8, color)
    align = "center" if center else "left"
    x0 = x+w/2 if center else x+7
    p.text(x0, y+12, title, title_size, color=color, bold=True, align=align)
    spacing = (h-19)/len(body)
    for j, line in enumerate(body):
        p.text(x0, y+18+(j+.5)*spacing, line, size, align=align)


def fig1(p, d):
    c = p.c
    for j, (name, a, b, e, color) in enumerate([
        ("2025  ·  CODE MGEX", "GPS, Galileo and BDS-3", "12 dates, 30 s sampling",
         "4 development, 4 validation,", c.blue),
        ("Protocol freeze", "25 baseline files (SHA-256)", "Estimator settings and",
         "nine contrasts fixed", c.green),
        ("2026  ·  External tests", "20 dates, January to October", "Random faults and OOSM",
         "24 h runs and 6 dates", c.violet)]):
        last = ["4 reserved", "before the 2026 tests", "matched to GFZ"][j]
        block(p, 5+155*j, 5, 145, 65, name, [a, b, e, last], color, title_size=8.9)
    for x in (151, 306):
        p.arrow(x, 37, x+8, 37)
    p.arrow(232, 71, 232, 81)
    block(p, 5, 83, 455, 47, "Shared causal observation interface",
          ["Visibility  →  link capacity  →  hold and acquisition  →  fresh observations",
           "Late packets are masked. Online estimators receive no truth, fault labels or future packets."],
          c.ink, center=True)
    for x in (115, 350):
        p.arrow(x, 131, x, 142)
    block(p, 5, 144, 222, 71, "Track A   ·   BDSR / BDSR-Async",
          ["Separate offset scale and coupled gate",
           "Precision-weighted quarantine and reset",
           "Three-point secant at quarantine release",
           "Async buffer of fresh peer data (W = 8)"], c.blue)
    block(p, 238, 144, 222, 71, "Track B   ·   Student-t edge filter",
          ["Edge state and covariance retained across gaps",
           "Process-noise parameter q = 0.001",
           "Runs in parallel with Track A",
           "Both tracks use the same packet stream"], c.orange)
    for x in (115, 350):
        p.arrow(x, 216, x, 227)
    block(p, 5, 229, 455, 48, "BDSR-Async+   ·   Coordinated output selection",
          ["Smooth the fraction with ≥ 3 fresh peers also seen in the preceding two epochs.",
           "Select A for k < 30 or EMA ≥ 0.50. Otherwise select B."], c.green, center=True)
    p.arrow(232, 278, 232, 289)
    block(p, 5, 291, 455, 56, "Evaluation",
          ["Directional correction, conditional tracking, secant and buffer bounds",
           "20-date bootstrap, Holm adjustment, 2^{20} sign flips, residual TDEV and host CPU / memory",
           "Post hoc tests of history, clock priors, controlled offsets, contacts and handoff"],
          c.ink, center=True)


def fig2(p, d):
    c = p.c
    p.title(5, 10, "a", "Offset patterns across 12 dates")
    p.title(235, 10, "b", "Galileo E16 on 10 July 2025")
    a = p.graph((39, 42, 179, 125), (.28, 12.5), (.028, 7.6), xlog=True, ylog=True,
                xt=[.3, .5, 1, 2, 5, 10], yt=[.05, .1, .2, .5, 1, 2, 5],
                xlabel="RMS of L^{+}d, epochs 0–14 (ns)", ylabel="Fiedler projection, epochs 0–59",
                grid="xy", ylabelpad=28)
    for (system, color, marker, label, x, y, hollow) in (
            ("gps", c.blue, "o", "GPS", 32, 23, False),
            ("bds3", c.green, "s", "BDS-3", 32, 34, True),
            ("galileo", c.orange, "o", "Galileo · pass", 107, 23, True),
            ("galileo_fail", c.red, "^", "Galileo · OMCO failure", 107, 34, False)):
        dat = d["regimes"][system]
        p.key(x, y, label, color, marker, "", hollow=hollow, size=7.5)
        a.plot(*dat.T, color, label, lw=0, marker=marker, ms=4.7, hollow=hollow)
    b = p.graph((276, 42, 180, 125), (0, 4), (.0007, 95), ylog=True, xt=range(5),
                yt=[.001, .01, .1, 1, 10, 50], xlabel="Elapsed time (h)",
                ylabel="|Phase error| (ns) + 0.001", ylabelpad=34)
    for x, m, color, label, ls in [(285, FULL, c.red, "Full OMCO", "solid"),
                                    (365, HUBER, c.blue, "Huber only", "dash")]:
        r = d["traces"][m]
        b.plot(r["hours"], np.abs(r["phase"])+.001, color, label, lw=1, ls=ls)
        p.key(x, 28, label, color, ls=ls)
    p.rule(201)
    p.title(5, 213, "c", "Galileo interventions on reserved dates")
    p.text(459, 213, f"{d['counts'][0]} runs per mean", 8, align="right", color=c.mid)
    p.key(147, 228, "Baseline", c.mid, "o", "", hollow=True)
    p.key(224, 228, "After intervention", c.blue, "D", "")
    a = p.graph((145, 238, 307, 51), (.012, 65), (-.5, 1.5),
                xt=[.02, .05, .1, .2, .5, 1, 2, 5, 10, 20, 50], xlog=True, grid="x",
                frame="x", xlabel="Full OMCO late-window RMSE (ns)")
    for i, (role, test) in enumerate([("Failing dates", "Neutralize E14/E11"),
                                       ("Passing dates", "Inject on another pair")]):
        row = 1-i
        base, post = d["means"][2*i:2*i+2]
        p.text(8, a.y(row)-5, role, 8.2, bold=True)
        p.text(8, a.y(row)+5, test, 7.7, color=c.mid)
        a.plot([base, post], [row, row], c.mid, "", lw=1)
        for x, lab, col, m in ((base, "Baseline", c.mid, "o"), (post, test, c.blue, "D")):
            a.plot(x, row, col, lab, lw=0, marker=m, ms=5, hollow=m == "o",
                   hover=[f"{lab}: {x:.6g} ns"])
            label = f"{x:.4f}" if x < .1 else f"{x:.2f}"
            p.text(a.x(x), a.y(row)-8.5, label, 7.6, color=col, align="center", bold=True)


def fig3(p, d):
    c = p.c
    p.title(5, 10, "a", "Phase RMSE (ns)")
    p.title(226, 10, "b", "Offset RMSE (ps/s)")
    p.key(352, 10, "Full OMCO", c.red)
    p.key(417, 10, "BDSR", c.blue, ls="dash")
    for i, (yr, ticks) in enumerate([((.01, 70), [.02, .1, 1, 10, 50]),
                                     ((.38, 110), [.5, 2, 10, 50])]):
        x0 = [32, 265][i]
        ax = p.graph((x0, 23, 192, 58), (0, 4), yr, xt=range(5), yt=ticks,
                     ylog=True, xlabel="Elapsed time (h)", xlabelpad=19)
        ax.event_dots(2, color="#B57814", diameter=.64, pitch=1.6)
        for j, (m, col, ls) in enumerate(((FULL, c.red, "solid"), (BDSR, c.blue, "dash"))):
            # The initial error is zero and has no logarithmic coordinate.
            ax.plot(d["hours"][1:], d["rmse"][2*i+j, 1:], col, NAMES[m], ls=ls, lw=1.04)
    p.rule(109)
    age, n, *lines, violations = d["lag"]
    p.title(5, 120, "c", "BDSR-Async propagation error and Theorem 3 bounds (ns)", size=8.7)
    p.text(459, 120, f"{int(sum(violations))} violations in {int(sum(n)):,} cases",
           7.7, align="right", color=c.green, bold=True)
    ax = p.graph((45, 144, 296, 53), (-.36, 7.36), (6, 61), ylog=True, yt=[8, 12, 20, 35, 55],
                 xt=range(8), grid="y", xpad=8)
    p.rect(352, 144, 107, 77, p.c.faint)
    p.text(360, 155, "Age 8  ·  1 case", 8.3, color=c.red, bold=True)
    p.text(360, 170, "Mean = 95th pct.", 7.6, color=c.mid)
    keys = [(c.blue, "o", "Mean error", "solid"), (c.orange, "s", "Mean bound", "dash"),
            (c.green, "^", "95th pct. error", "solid"), (c.red, "D", "95th pct. bound", "dot")]
    for j, (v, (color, marker, label, ls)) in enumerate(zip(lines, keys)):
        p.key([46, 133, 224, 329][j], 134, label, color, marker, ls, hollow=j % 2 == 1)
        ax.plot(age[:-1], v[:-1], color, label, ls=ls, marker=marker, ms=3.55,
                hollow=j % 2 == 1, lw=1)
    # With one sample the mean and q95 are identical. Show one mark for each pair.
    for j in (0, 1):
        require(lines[j][-1] == lines[j+2][-1], "Mean and p95 must agree at n=1")
        p.text(360, 187+j*16, ("Error", "Bound")[j], 7.8)
        p.text(452, 187+j*16, f"{lines[j][-1]:.3f} ns", 7.8, align="right", bold=True)
    p.text(39, 205, "Age τ", 7.6, align="right", bold=True)
    p.text(39, 216, "Count", 7.6, align="right", bold=True)
    for i, count in enumerate(n[:-1]):
        p.text(ax.x(i), 216, f"{int(count):,}", 7.6, align="center")
    p.text(45, 229, "Age is measured in 30 s epochs. The vertical dotted lines in (a) and (b) mark the jump at 2 h.",
           7.6, color=c.mid)


def dot_rows(p, box, methods, values, limits, ticks, *, xlog=False, digits=3,
             unit="", size=7.5, light=True, labels=None, annotate=True):
    x, y, w, h = box
    n = len(methods)
    ax = p.graph(box, limits, (n-.5, -.5), xt=ticks, xlog=xlog, grid="x", frame="x")
    for i, (m, v) in enumerate(zip(methods, values)):
        label = NAMES[m] if labels is None else labels[i]
        if label:
            p.text(x-5, ax.y(i), label, size, align="right")
        if light:
            p.line(x, ax.y(i), ax.x(v), ax.y(i), shade(["#FFFFFF", p.c[m]], .45), 1.25)
        ax.method(v, i, m, lw=0, ms=4.4, hover=[f"{NAMES[m]}: {v:.7g} {unit}"])
        if annotate:
            label = f"{v:.{digits}f}" if unit != "%" else percent(v)
            p.text(x+w+6, ax.y(i), label, size, color=p.c.ink)
    return ax


def fig4(p, d):
    c = p.c
    p.title(5, 10, "a", "T0 recovery and precision")
    p.title(251, 10, "b", "T0 mixed stress (360 records)")
    ax = p.graph((35, 29, 206, 127), (180, 2200), (.041, 22), ylog=True,
                 xt=[500, 1000, 1500, 2000], yt=[.05, .1, .2, .5, 1, 2, 5, 10],
                 xlabel="Capped step confirmation (s)", ylabel="Mixed-stress RMSE (ns)",
                 ylabelpad=29, grid="xy")
    require(np.allclose(d["step"][9:], d["step"][9]) and
            np.allclose(d["mixed"][9:], d["mixed"][9]), "Async methods no longer coincide")
    offsets = {0:(7,-1), 1:(12,-4), 2:(-9,-14), 3:(-9,-6), 4:(-9,-6), 5:(7,-8),
               6:(-9,6), 7:(12,2), 8:(-11,4), 10:(4,15)}
    for i, m in enumerate(MAIN):
        x, y = d["step"][i], d["mixed"][i]
        ax.method(x, y, m, lw=0, ms=4, hover=[f"{NAMES[m]}: {x:.2f} s, {y:.6f} ns"])
        if i in offsets:
            label = "A / A+" if m == PLUS else NAMES[m]
            ax.label(x, y, *offsets[i], label, size=7.5,
                     align="right" if offsets[i][0] < 0 else "left")
    dot_rows(p, (306, 25, 117, 131), MAIN, d["mixed"], (.05, 16),
             [.1, .3, 1, 3, 10], xlog=True, unit="ns")
    p.text(365, 177, "Late-window RMSE (ns)", 8, align="center")
    p.rule(189)
    p.title(5, 201, "c", "T0 late-window RMSE (ns)")
    p.title(321, 201, "d", "T1/4 attainment (%)", size=8.7)
    p.matrix((56, 225, 261, 134), d["heat"], [NAMES[m] for m in MAIN],
             SCENARIO_NAMES, size=7.5, colsize=7.3)
    p.text(389, 217.5, "Mixed stress", 7.7, align="center", bold=True)
    dot_rows(p, (332, 225, 98, 134), MAIN, d["attained"], (80, 101.5), [80, 85, 90, 95, 100],
             unit="%", labels=[""]*11)
    p.text(5, 371, "Darker cells indicate higher RMSE on a logarithmic scale.", 7.6, color=c.mid)
    p.text(5, 383, "R+H = recovery with Huber weighting. A = BDSR-Async. A+ = BDSR-Async+.", 7.6, color=c.mid)


def fig5(p, d):
    c = p.c
    p.title(5, 10, "a", "Development and validation")
    p.title(251, 10, "b", "Huber threshold κ")
    p.key(77, 25, "Late window", c.blue, "o", "")
    p.key(159, 25, "Post-fault", c.orange, "s", "", hollow=True)
    labels = ("V0   R+H", "V1   + offset scale", "V2   + precision", "V3   BDSR",
              "V4   BDSR-A", "No offset scale", "No precision", "No offset reset")
    ax = p.graph((76, 35, 157, 107), (0, 1), (7.5, -.5), xt=[0, .2, .4, .6, .8, 1],
                 grid="x", frame="x", xlabel="Mean RMSE (ns)", xlabelpad=20)
    for i, (label, v) in enumerate(zip(labels, d["ablation"])):
        p.text(71, ax.y(i), label, 7.6, align="right")
        ax.plot(v, [i, i], c.rule, "", lw=1.4)
        for j, col in enumerate((c.blue, c.orange)):
            ax.plot(v[j], i, col, label, marker=("o", "s")[j], lw=0, hollow=j == 1,
                    hover=[f"{label}: {v[j]:.6f} ns"])
    p.line(5, ax.y(4.5), 233, ax.y(4.5), c.rule, .9, "dash")
    k, rmse, attainment = d["kappa"]
    for j, (y, lim, yt, desc, col) in enumerate([
            (rmse, (.14, 9), [.2, 1, 5], "Late-window RMSE (ns)", c.blue),
            (attainment, (39, 71), [40, 50, 60, 70], "Attainment (%)", c.orange)]):
        p.text(281, 25+j*64, desc, 7.8, color=col, bold=True)
        a = p.graph((281, 34+j*64, 174, 44), (1.35, 5.15), lim,
                    xt=k if j else (), yt=yt, ylog=j == 0, xlabel="κ" if j else "", xlabelpad=20)
        a.vert(2.5, c.mid, .75)
        a.plot(k, y, col, desc, marker="o" if not j else "s", ms=4.2, hollow=j == 1)
    p.rule(173)
    p.title(5, 185, "c", "Five parameter sweeps")
    p.text(459, 185, "Vertical dashed lines mark nominal settings", 7.6, color=c.mid, align="right")
    a = p.graph((45, 211, 405, 56), (.222, 4.55), (.224, .2365), xlog=True,
                xt={.25:"0.25×", .5:"0.5×", 1:"1×", 2:"2×", 4:"4×"},
                yt=[.225, .228, .231, .234, .236], xlabel="Parameter value / nominal value",
                ylabel="RMSE (ns)", ylabelpad=36)
    a.vert(1)
    colors = (c.blue, c.orange, c.green, c.violet, c.red)
    keys = ("Offset scale", "Gate multiplier", "Slope tolerance", "Window W", "Offset noise")
    for i, ((x, y), lab, color, mark) in enumerate(zip(d["sweep"].values(), keys, colors, "os^Dv")):
        ls = ("solid", "dash", "dot", "solid", "dashdot")[i]
        p.key([20, 93, 189, 285, 367][i], 199, lab, color, mark, ls, hollow=i % 2 == 1)
        a.plot(x, y, color, lab, marker=mark, ls=ls, ms=4, hollow=i % 2 == 1)


def fig6(p, d):
    c = p.c
    p.title(5, 10, "a", "2025 mixed stress (%)")
    p.title(253, 10, "b", "2025 sparse network T2/1 (%)")
    p.matrix((57, 34, 181, 94), d["networks"], [NAMES[m] for m in NET_METHODS],
             NETWORK_NAMES, pct=True, bars=p.plotly)
    p.matrix((306, 34, 154, 64), d["sparse"], [NAMES[m] for m in (FULL, ASYNC, STUD, PLUS)],
             ["Normal", "Step", "Freq.", "Bias-5σ"], pct=True, bars=p.plotly)
    p.text(256, 111, "Values in (a) and (b) are sustained", 7.8, color=c.mid)
    p.text(256, 122, "attainment rates. Zero denotes no successes.", 7.8, color=c.mid)
    p.rule(138)
    p.title(5, 150, "c", "2025 switching within a record")
    p.text(459, 150, "Post-fault RMSE (ns) and attainment (%)", 7.7, color=c.mid, align="right")
    strategy = ["Fixed BDSR-A", "Static initial choice", "Fixed Student-t", "Fixed RDIF",
                "Coordinated", "LWW-Bitset", "Bumpless handoff"]
    for j, (values, x, lab, col) in enumerate(zip(d["switching"], (96, 284),
                    ("T0 → T2/1    ·    Step", "T2/1 → T0    ·    Mixed"), (c.blue, c.violet))):
        p.text(x, 166, lab, 8.1, bold=True, color=col)
        p.text(x+135, 166, "ns", 7.5, bold=True, align="right")
        p.text(x+172, 166, "%", 7.5, bold=True, align="right")
        a = p.graph((x, 174, 101, 94), (0, 2.6), (6.5, -.5), xt=[0, 1, 2], grid="x", frame="x")
        for i, (e, rate) in enumerate(values):
            y = a.y(i)
            if j == 0:
                p.text(90, y, strategy[i], 7.7, align="right")
            p.line(x, y, a.x(e), y, shade(["#FFFFFF", col], .5), 2.2)
            a.plot(e, i, col, strategy[i], lw=0, marker="o" if not j else "s",
                   ms=4, hover=[f"{strategy[i]}: {e:.6f} ns · {rate:.2f}%"])
            p.text(x+135, y, short(e), 7.6, align="right")
            p.text(x+172, y, percent(rate), 7.6, align="right",
                   color=c.red if not rate else c.ink, bold=not bool(rate))
    p.rule(286)
    p.title(5, 298, "d", "2026 mixed stress with out-of-sequence measurements (%)")
    p.matrix((62, 322, 398, 32), d["oosm"].T, ("T2/4", "T2/1"),
             ("Student-t", "Student-t (OOSM)", "BDSR-A+", "BDSR-A+ (OOSM)"),
             pct=True, bars=p.plotly, size=8, colsize=7.6)
    p.text(5, 365, "OOSM uses the extended observation interface. A = Async. A+ = Async+.", 7.6, color=c.mid)


def fig7(p, d):
    c = p.c
    p.title(5, 10, "a", "2026 T0 mixed stress by date (ns)")
    p.title(255, 10, "b", "T0 randomized faults (ns)")
    methods = (FULL, RDIF, STUD, PLUS)
    for x, y, m in zip([35, 35, 138, 138], [24, 35, 24, 35], methods):
        p.method_key(x, y, m)
    months = ("Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct")
    require(d["dates"] == [f"2026-{m:02d}-{day}" for m in range(1, 11) for day in (10, 24)],
            "Unexpected external calendar")
    ax = p.graph((29, 45, 211, 66), (.5, 20.5), (.045, 55), ylog=True,
                 xt={2*i+1.5: m for i, m in enumerate(months)}, yt=[.1, .3, 1, 3, 10, 30])
    for m, vals in zip(methods, d["timeline"]):
        ax.method(np.arange(1, 21), vals, m, ms=3.25, lw=.95,
                  hover=[f"{NAMES[m]}, {day}: {v:.7g} ns" for day, v in zip(d["dates"], vals)])
    p.matrix((305, 45, 154, 66), d["faults"].T, [NAMES[m] for m in FIVE],
             ["Step", "Frequency", "Compound"], limits=(-1.8, 2.1), size=7.6,
             fmt=lambda v: short(v, 4 if v < .1 else 3))
    p.text(305, 119, "Compound uses the repaired chain.", 7.6, color=c.mid)
    p.rule(130)
    p.title(5, 141, "c", "Paired contrasts across 20 dates")
    p.text(459, 141, "A+ = BDSR-Async+      A = BDSR-Async", 7.5, align="right", color=c.mid)
    for x, title, align in [(6, "Network / case", "left"), (82, "Difference", "left"),
                            (163, "Measure", "left"), (255, "95% CI", "center"),
                            (320, "Mean", "right"), (366, "95% interval", "center"),
                            (459, "Holm p", "right")]:
        p.text(x, 155, title, 7.6, bold=True, align=align)
    rows = [("T0  Normal", "A+ − OMCO", "Tail (ns)"), ("T0  Mixed", "A+ − R+H", "Tail (ns)"),
            ("T0  Mixed", "A+ − RDIF", "Post (ns)"), ("T0  Compound", "A+ − DKCF", "Tail (ns)"),
            ("T1/4  Mixed", "A+ − Student-t", "Tail (ns)"), ("T1/1  Mixed", "A+ − A", "Att. (pp)"),
            ("T2/4  Mixed", "A+ − A", "Att. (pp)"), ("T2/1  Step", "A+ − A", "Att. (pp)"),
            ("T0  Step", "BDSR − Huber", "Conf. (s)")]
    for start, end, lim, color, prec in [(0, 5, (-7.1, 2.2), c.blue, 4),
                                         (5, 8, (-5, 105), c.green, 1),
                                         (8, 9, (-460, 20), c.violet, 1)]:
        top, step = 162+start*12, 12
        p.rect(5, top, 455, (end-start)*step, shade(["#FFFFFF", color], .053))
        ci = p.graph((217, top, 74, (end-start)*step), lim, (end-.5, start-.5),
                     grid="", frame="")
        ci.vert(0, c.mid, .7, "solid")
        for i in range(start, end):
            mean, lo, hi, adj = d["ci"][i]
            cy = ci.y(i)
            for x, txt in zip((6, 82, 163), rows[i]):
                p.text(x, cy, txt, 7.5)
            ci.plot([lo, hi], [i, i], color, "", lw=1.5)
            ci.plot(mean, i, color, rows[i][1], marker="D", lw=0, ms=3.35,
                    hover=[f"{rows[i][1]}: {mean:.6g} [{lo:.6g}, {hi:.6g}]"])
            p.text(323, cy, short(mean, prec), 7.5, align="right")
            p.text(369, cy, f"[{short(lo, prec)}, {short(hi, prec)}]", 7.5, align="center")
            p.text(459, cy, f"{adj:.4f}", 7.5, align="right")
    p.text(5, 279, "Each unit has its own scale. Vertical lines mark zero. Attainment is in percentage points (pp).",
           7.6, color=c.mid)
    p.rule(289)
    p.title(5, 300, "d", "T0 mixed-stress RMSE by year (ns)")
    p.key(279, 300, "2025 reserved", c.mid, "o", "", hollow=True)
    p.key(376, 300, "2026 external", c.green, "D", "")
    labs = ("Uniform", "Huber", "R+H", "OMCO", "Gauss.", "Student-t", "DKCF", "RDIF", "BDSR", "A", "A+")
    a = p.graph((29, 313, 429, 57), (-.5, 10.5), (.05, 15), ylog=True,
                xt=dict(enumerate(labs)), yt=[.1, .3, 1, 3, 10], frame="y")
    for i, pair in enumerate(d["years"].T):
        a.plot([i-.09, i+.09], pair, c.mid, "", lw=.72)
    for j, (y, col, name) in enumerate(zip(d["years"], (c.mid, c.green), ("2025", "2026"))):
        a.plot(np.arange(len(y))+.18*(j-.5), y, col, name, marker=("o", "D")[j], lw=0,
               hollow=j == 0, ms=4.3,
               hover=[f"{NAMES[m]} · {name}: {v:.7g} ns" for m, v in zip(MAIN, y)])


def fig8(p, d):
    c = p.c
    p.title(5, 10, "a", "24 h tracking on six dates")
    p.title(224, 10, "b", "Nominal TDEV of relative errors")
    p.text(5, 26, "T0 late-window RMSE (ns)", 7.8, color=c.mid)
    p.matrix((61, 52, 144, 84), d["day"].T, [NAMES[m] for m in FIVE],
             ("Normal", "Compound"), limits=(-1.7, 2.4), size=8.1, colsize=7.8,
             fmt=lambda v: short(v, 4 if v < 1 else 3))
    p.text(5, 148, "Compound uses the repaired burst chain.", 7.5, color=c.mid)
    for i, m in enumerate(FIVE):
        p.method_key([248, 329, 398, 248, 329][i], 25+(i//3)*12, m)
    b = p.graph((265, 52, 190, 84), (24, 9100), (.0024, .039), xlog=True, ylog=True,
                xt=[30, 120, 600, 1800, 7200], yt=[.003, .005, .01, .02, .03],
                xlabel="Averaging time τ (s)", ylabel="TDEV (ns)", ylabelpad=34, grid="xy")
    for m, vals in zip(FIVE, d["tdev"]):
        b.method(TAUS, vals, m, ms=4, lw=1.05, hover=[
            f"{NAMES[m]} · {t} s: {v:.7g} ns" for t, v in zip(TAUS, vals)])
    p.text(5, 171, "TDEV uses the last 12 h. Only two non-overlapping 3τ intervals fit at τ = 7,200 s.",
           7.8, color=c.mid)
    p.rule(182)
    p.title(5, 193, "c", "Matched clock products on six dates")
    p.text(459, 193, "T0 mixed stress", 7.8, color=c.mid, align="right")
    for x, txt in [(5, "Estimator"), (81, "CODE (ns)"), (152, "GFZ (ns)"),
                   (232, "CODE − GFZ (ps)"), (409, "Δ (ps)")]:
        p.text(x, 209, txt, 7.8, bold=True)
    a = p.graph((232, 217, 155, 70), (-.3, 3.1), (4.5, -.5),
                xt=[0, 1, 2, 3], grid="x", frame="x")
    a.vert(0, c.mid, .85, "solid")
    for i, (m, v) in enumerate(zip(FIVE, d["delta_ps"])):
        y = a.y(i)
        p.text(5, y, NAMES[m], 8)
        for j, x in enumerate([129, 197]):
            p.text(x, y, short(d["centers"][j, i], 6), 8, align="right")
        p.line(a.x(0), y, a.x(v), y, c.blue, 1.4)
        a.plot(v, i, c.blue if v >= 0 else c.orange, NAMES[m], lw=0,
               marker="o" if v >= 0 else "s", ms=4.5,
               hover=[f"{NAMES[m]}: {v:+.7g} ps"])
        p.text(450, y, f"{v:+.4f}".replace("-", "−"), 8, align="right", bold=True,
               color=c.blue if v >= 0 else c.orange)
        if i < 4:
            p.line(5, y+7, 204, y+7, c.rule, .45)


def fig9(p, d):
    c = p.c
    p.title(5, 10, "a", "2026 T0 worst-node error")
    p.title(240, 10, "b", "2026 T1/4 outage and exceedance")
    a = p.graph((37, 30, 185, 113), (.043, 14), (4.0, 52), xlog=True, ylog=True,
                xt=[.05, .1, .3, 1, 3, 10], yt=[5, 10, 20, 40], grid="xy",
                xlabel="Late-window RMSE (ns)", ylabel="Post-fault p95 (ns)", ylabelpad=27)
    require(np.isclose(d["worst"][-2], d["worst"][-1]) and
            np.isclose(d["tail"][-2], d["tail"][-1]), "Separate asynchronous points required")
    offsets = {0:(-8,-7), 1:(6,-22), 2:(-8,-10), 3:(9,6), 4:(11,-5), 5:(15,8), 7:(-8,-12)}
    for i, (m, x, y) in enumerate(zip(AERO, d["tail"], d["worst"])):
        a.method(x, y, m, lw=0, ms=4.5, hover=[f"{NAMES[m]}: {x:.6g} ns, p95 {y:.6g} ns"])
        if i in offsets:
            dx, dy = offsets[i]
            a.label(x, y, dx, dy, NAMES[m] if i != 7 else "A / A+",
                    align="right" if dx < 0 else "left")
    p.text(296, 25, "Outage (s)", 7.8, bold=True, color=c.blue)
    p.text(382, 25, "Exceed. (%)", 7.8, bold=True, color=c.orange)
    for j, (v, x, lim, xt, color) in enumerate([
            (d["outage"], 296, (0, 6200), [0, 3000, 6000], c.blue),
            (d["relapse"], 385, (0, 60), [0, 30, 60], c.orange)]):
        b = p.graph((x, 34, 50, 109), lim, (7.5, -.5), xt=xt, grid="x", frame="x")
        for i, (m, val) in enumerate(zip(AERO, v)):
            y = b.y(i)
            if not j:
                p.text(290, y, NAMES[m], 7.6, align="right")
            p.line(x, y, b.x(val), y, color, 1.3)
            b.plot(val, i, color, NAMES[m], lw=0, marker=("o", "s")[j], ms=3.3,
                   hover=[f"{NAMES[m]}: {val:.7g} "+("s" if not j else "%")])
            p.text(x+75, y, f"{val:.{j}f}", 7.5, align="right")
    p.text(247, 166, "Later exceedance as a fraction of all runs.", 7.6, color=c.mid)
    p.rule(179)
    p.title(5, 191, "c", "2026 T0 frequency offset")
    p.title(240, 191, "d", "2025 host CPU and memory")
    dot_rows(p, (61, 207, 131, 108), AERO, d["drift"], (0, 4.1),
             [0, 1, 2, 3, 4], unit="ps/s", digits=3)
    p.text(126, 336, "Tail frequency-offset RMSE (ps/s)", 8, align="center")
    cost = p.graph((277, 207, 180, 108), (.08, .87), (0, 1900),
                   xt=[.1, .3, .5, .7], yt=[0, 500, 1000, 1500],
                   ylabel="Peak traced memory (KiB)", xlabel="Runtime per epoch (ms)", grid="xy",
                   ylabelpad=32)
    shifts = ((9,14), (9,25), (1,-22), (8,-7), (11,-8), (-9,-10), (7,-9), (-11,-4))
    for i, (m, (x, y)) in enumerate(zip(AERO, d["cost"])):
        cost.method(x, y, m, ms=4.2, lw=0, hover=[f"{NAMES[m]}: {x:.7g} ms, {y:.7g} KiB"])
        dx, dy = shifts[i]
        label = f"{NAMES[m]} {x:.3f}" if i < 2 else NAMES[m]
        cost.label(x, y, dx, dy, label, align="right" if dx < 0 else "left")
    p.text(5, 349, "Panels (a)–(c) use mixed stress. A = BDSR-Async. A+ = BDSR-Async+. Panel (d) uses host CPython.",
           7.5, color=c.mid)


def fig10(p, d):
    """Case, interventions, imposed offsets, repeat spacing and incomplete priors."""
    c = p.c
    def frame(name):
        return d[name].copy()

    p.title(5,10,'a','E14 on 10 February 2026')
    p.title(237,10,'b','Full-roster interventions')
    p.key(20,26,'E14',c.blue)
    p.key(74,26,'E11',c.violet,ls='dot')
    p.key(121,26,'Fixed prior for E14',c.orange,ls='dash')
    df=frame('event_steps')
    df['h']=np.arange(len(df))/120.
    df=df[(df.h>=7)&(df.h<=16)]
    g=p.graph((40,41,179,96),(7,16),(-17,18),xt=[7,9,12,14,16],yt=[-15,-10,-5,0,5,10,15],
              xlabel='GPS time (h)',ylabel='Increment (ns per 30 s)',ylabelpad=31)
    g.event_dots(12,color=c.mid,diameter=.68,pitch=2.1)
    for name,target,col,ls,width in [('E14','E14',c.blue,'solid',1.08),('E11','E11',c.violet,'dot',1.2),('prior','Fixed prior for E14',c.orange,'dash',1.35)]:
        a=df[df.h>12] if name=='prior' else df
        g.plot(a.h,a[name],col,target,lw=width,ls=ls,hover=[f'{target}, {s[11:]} GPST<br>{y:+.5f} ns per 30 s' for s,y in zip(a.end_GPST,a[name])])
    event = df[df.end_GPST == "2026-02-10 09:13:00"]
    require(len(event) == 1, "Missing E14 transition epoch")
    g.label(round(9+13/60, 4),round(float(event.E14.iloc[0]), 5),10,10,'09:13',size=7.5,color=c.blue)
    p.text(g.x(14),g.y(-6.65),'Test window',7.55,align='center',color=c.mid)
    p.text(242,26,'Nominal T0  ·  32 dates × 3 repeats',7.6,color=c.mid)
    x=frame('diagnostic')
    y=frame('history_trajectory')
    w=frame('mass_cap')
    g=p.graph((334,38,108,99),(-1,36),(-.6,5.6),xt=[0,10,20,30],grid='x',frame='x',xlabel='Misses out of 96')
    rows=[('Original','original',c.blue),('E11 prior','frozen_E11',c.blue),('E14 prior','frozen_E14',c.blue),
          ('All satellites','frozen_all',c.blue),('History off',None,c.green),('Off, capped','cap',c.green)]
    for j,(title,k,col) in enumerate(rows):
        if k=='cap':
            data=w[w.variant=='raw'].limited_hit
        elif k is None:
            data=y[(y.variant=='raw')&(y.method=='H1')].attained
        else:
            data=x[(x.variant==k)&(x.center=='CODE')].attained
        require(len(data) == 96, 'Expected 32 dates by 3 repeats')
        misses=int(96-data.sum())
        yy=5-j
        p.text(326,g.y(yy),title,7.7,align='right')
        p.line(g.x(0),g.y(yy),g.x(misses),g.y(yy),col,1.3)
        g.plot(misses,yy,col,title,lw=0,marker='o' if j<4 else 's',ms=4.2,
               hover=[f'{title}<br>{misses} of 96 missed the criterion'])
        p.text(g.x(misses)+6,g.y(yy),str(misses),7.9,bold=True,color=col)
    p.rule(169)
    p.title(5,182,'c','Correction at the same prediction')
    p.title(237,182,'d','Offsets on the screened roster')
    p.key(30,198,'Attained',c.green,'o','',hollow=True)
    p.key(107,198,'Missed',c.red,'s','')
    a=frame('direction_evaluation')
    a=a[a.variant=='raw']
    g=p.graph((40,213,179,99),(.986,1.154),(0,1.075),xt={1:'1.00',1.05:'1.05',1.1:'1.10',1.15:'1.15'},
              yt=[0,.25,.5,.75,1],xlabel='Total weight ratio',ylabel='Rayleigh quotient ratio',ylabelpad=31)
    g.event_dots(1,color=c.mid,diameter=.65,pitch=2.1)
    for state,title,col in [(1,'Attained',c.green),(0,'Missed',c.red)]:
        q=a[a.attained==state]
        g.plot(q.mass_ratio,q.rho_ratio,col,title,lw=0,marker='o' if state else 's',ms=3.4,hollow=bool(state),
               hover=[f'{x.date}, repeat {x.rep+1} · {title}<br>Total weight ratio {x.mass_ratio:.4f}<br>Rayleigh quotient ratio {x.rho_ratio:.4f}' for x in q.itertuples()])
    require(len(a) == 96 and a.attained.isin([0, 1]).all(), 'Invalid history sample')
    hits = int(a.attained.sum())
    p.text(211,232,f'{hits} attained',7.55,align='right',color=c.green)
    p.text(211,257,f'{len(a)-hits} missed',7.55,align='right',color=c.red)
    p.key(242,198,'T0',c.blue,'o')
    p.key(292,198,'T1/4',c.green,'^',ls='dash',hollow=True)
    p.key(350,198,'T2/4',c.orange,'s',ls='dashdot')
    p.key(399,198,'T0, H = 1',c.violet,'D',ls='dot',hollow=True)
    g=p.graph((272,213,180,99),(3,25),(-5,106),xt=[4,8,12,16,20,24],yt=[0,25,50,75,100],
              xlabel='Absolute primary increment (ns per 30 s)',ylabel='Attainment (%)',ylabelpad=29)
    df=frame('ramp_pooled')
    for n,m,name,col,symbol,ls,ms,hollow in [
         ('T0_geometry','H1','T0, history off',c.violet,'D','dot',6.5,True),
         ('T1_cap4','ea_adts','T1/4',c.green,'^','dash',5.7,True),
         ('T2_cap4','ea_adts','T2/4',c.orange,'s','dashdot',4.0,False),
         ('T0_geometry','ea_adts','T0',c.blue,'o','solid',3.1,False)]:
        u=df[(df.network==n)&(df.method==m)].sort_values('amplitude')
        require(len(u) == 6 and (u.runs == 576).all(), 'Invalid offset grid')
        g.plot(u.amplitude,100*u.attained/u.runs,col,name,lw=1.12,marker=symbol,ms=ms,hollow=hollow,ls=ls,
               hover=[f'{name}<br>Injected increment ±{x.amplitude:g} ns per 30 s<br>{x.attained}/{x.runs} attained' for x in u.itertuples()])
    p.rule(344)
    p.title(5,357,'e','Single contacts with a fixed prior')
    p.title(237,357,'f','Incomplete priors on T2/1')
    p.key(23,373,'Original',c.blue,'o','')
    p.key(111,373,'Restricted',c.green,'s','',hollow=True)
    g=p.graph((69,388,150,99),(.05,1.40),(-.6,3.6),xlog=True,
              xt={.06:'0.06',.1:'0.1',.2:'0.2',.5:'0.5',1:'1'},grid='x',frame='x',
              xlabel='Mean tail RMSE (ns, log scale)')
    inc=frame('increment_summary')
    inc=inc[inc.scenario=='normal'].set_index(['network','variant'])
    arms=[('hold1','T1/1'),('hold1_matched','Matched'),('hold3','Hold 3'),('hold3_setup_loss','T2/1')]
    for yy,(net,label) in enumerate(reversed(arms)):
        a,b=[inc.loc[net,j] for j in ('original','long_only')]
        p.line(g.x(a['tail']),g.y(yy),g.x(b['tail']),g.y(yy),c.mid,.92)
        p.text(62,g.y(yy),label,7.7,align='right')
        for z,name,col,sym in [(a,'Original',c.blue,'o'),(b,'Restricted',c.green,'s')]:
            g.plot(z['tail'],yy,col,name,lw=0,marker=sym,ms=4.1,hollow=z is b,
               hover=[f'{label} · {name}<br>Tail RMSE {z["tail"]:.4f} ns<br>{int(z.attained)}/96 attained'])
    p.key(243,373,'Original',c.blue,'o')
    p.key(310,373,'Restricted',c.green,'s',ls='dash',hollow=True)
    p.key(388,373,'Oracle',c.violet,'D',ls='dot',hollow=True)
    g=p.graph((272,388,180,99),(-.04,1.04),(-5,106),xt=[0,.2,.4,.6,.8,1],yt=[0,25,50,75,100],
              xlabel='Uncompensated fraction, λ',ylabel='Attainment (%)',ylabelpad=29)
    vals=frame('spacing_prior_summary')
    for kind,label,col,ms,ls,sym in [('oracle_short','Oracle',c.violet,6.5,'dot','D'),
                                   ('long_only','Restricted',c.green,3.3,'dash','s'),
                                   ('original','Original',c.blue,3.4,'solid','o')]:
        z=vals[(vals.scenario=='normal')&(vals.variant==kind)].sort_values('retained')
        require(len(z) == 11 and (z.n == 96).all(), 'Invalid prior grid')
        g.plot(z.retained,100*z.attained/z.n,col,label,lw=1.1,marker=sym,ms=ms,ls=ls,hollow=kind!='original',
           hover=[f'{label} · uncompensated {x.retained:.0%}<br>{x.attained}/96 attained<br>Tail RMSE {x.tail:.4f} ns' for x in z.itertuples()])


def draw(data, plotly=False):
    pages = {}
    for i, fn in enumerate((fig1, fig2, fig3, fig4, fig5, fig6, fig7, fig8, fig9, fig10), 1):
        name = f"Fig{i}"
        p = Sheet(i, plotly, height=522 if i == 10 else None)
        fn(p, data[name])
        pages[name] = p
    return pages
