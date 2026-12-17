"""Earlier study and development figures. Kept separate from the nine main PDFs."""
import numpy as np

from ast_data import (CENTERS, DIST, FULL, GRID, HUBER, NETWORK_NAMES, OLD, SCENARIO_NAMES)
from ast_layout import NAMES, Sheet, shade, short
from ast_main import block, dot_rows

HEIGHTS = (330, 349, 300, 334, 245, 222, 302)
FILES = ("Fig1_Study", "Fig2_Tradeoffs", "Fig3_ReservedDays", "Fig4_Networks",
         "Fig6_ScenarioGrid", "Fig7_CenterSensitivity", "Dynamic_Attribution")


def fig1(p, d):
    c = p.c
    for i, (title, body, color) in enumerate([
            ("CODE MGEX products", ["GPS, Galileo and BDS-3", "12 dates at 30 s intervals"], c.blue),
            ("Time-based split", ["4 dates per study phase", "Freeze before reserved tests"], c.green),
            ("Paired reserved tests", ["8 scenarios and 5 networks", "1,200 inputs, 66,000 outputs"], c.violet)]):
        block(p, 5+i*155, 6, 145, 50, title, body, color, size=7.9, title_size=8.5)
    for x in (151, 306):
        p.arrow(x, 31, x+8, 31)
    p.arrow(232, 57, 232, 71)
    block(p, 5, 73, 455, 43, "Transport and admission",
          ["Visibility  →  capacity  →  acquisition  →  time-stamped delivery",
           "Use only information available at the current epoch and reject late observations."],
          c.ink, center=True)
    p.arrow(232, 117, 232, 131)
    block(p, 5, 133, 455, 40, "Freeze the phase and drift prediction",
          ["Temporal vote  →  spatial confirmation  →  quarantine snapshot"], c.ink, center=True)
    for x in (115, 350):
        p.arrow(x, 174, x, 188)
        p.arrow(x, 248, x, 262)
    block(p, 5, 190, 222, 57, "Observation management",
          ["Admission and probation", "History and Huber weighting",
           "Quality scaling and bounded coupling"], c.blue)
    block(p, 238, 190, 222, 57, "Supported recovery",
          ["Three legal peers over three rounds", "Simultaneous phase reset",
           "Preserve the predicted drift"], c.orange)
    block(p, 5, 264, 455, 60, "Commit estimates and update causal memory",
          ["Evaluate phase error, threshold attainment and correction mechanisms.",
           "Reference trajectories and injected fault labels enter evaluation only."], c.green, center=True)


def fig2(p, d):
    c = p.c
    p.title(5, 11, "a", "Step confirmation (120 records)")
    p.title(239, 11, "b", "Mixed stress (360 records)")
    dot_rows(p, (62, 25, 122, 113), OLD, d["step"], (0, 2150), [0, 500, 1000, 1500, 2000],
             unit="s", digits=2)
    dot_rows(p, (299, 25, 121, 113), OLD, d["mixed"], (.1, 17), [.1, .3, 1, 3, 10],
             xlog=True, unit="ns")
    p.text(123, 160, "Capped duration (s)", 8, align="center")
    p.text(359, 160, "Late-window RMSE (ns)", 8, align="center")
    p.rule(173)
    p.title(5, 186, "c", "Mixed-stress distributions")
    p.title(256, 186, "d", "Threshold nonattainment (%)")
    a = p.graph((38, 202, 202, 86), (.05, 235), (0, 1.03), xlog=True,
                xt=[.1, .3, 1, 3, 10, 30, 100], yt=[0, .25, .5, .75, 1],
                xlabel="Record late-window RMSE (ns)", ylabel="Cumulative fraction", ylabelpad=28)
    for i, m in enumerate(DIST):
        values = d["cdf"][m]
        y = np.arange(1, len(values)+1)/len(values)
        # Post-step ECDF: the value at x[k] is maintained until x[k+1].
        ls = ("solid", "dash", "dashdot", "solid", "dot", "dash", "solid")[i]
        a.plot(np.repeat(values, 2)[1:], np.repeat(y, 2)[:-1], c[m], NAMES[m], ls=ls, lw=1.15)
        p.key(9+61*(i%4), 323+13*(i//4), NAMES[m], c[m], ls=ls, size=7.5)
    p.matrix((317, 214, 140, 121), d["missed"].T, [NAMES[m] for m in OLD],
             ["Step", "Mixed"], pct=True, bars=p.plotly)


def fig3(p, d):
    c = p.c
    p.title(5, 11, "a", "No added fault")
    p.title(267, 11, "b", "Mixed stress")
    p.text(5, 28, "T0 late-window RMSE (ns) by date and constellation", 8.1, color=c.mid)
    days = [f"{day}  {sys}" for day in ("10 Nov", "24 Nov", "10 Dec", "24 Dec")
            for sys in ("GPS", "Galileo", "BDS-3")]
    headers = ("Unif.", "Huber", "R+H", "OMCO", "CHR", "Gauss.")
    for j, left in enumerate([69, 269]):
        p.matrix((left, 54, 191, 207), d["heat"][j], days if not j else [""]*12, headers,
                 limits=(-2, 2), size=7.6, colsize=7.5, fmt=lambda v: short(v, 3 if v < 1 else 2))
        for k in (1, 2, 3):
            p.line(left, 54+k*207/4, left+191, 54+k*207/4, c.mid, .72)
    p.text(5, 276, "Both panels use the same logarithmic color scale. Darker cells indicate higher RMSE.",
           7.8, color=c.mid)
    p.text(5, 289, "The four reserved dates are in 2025. R+H = recovery with Huber weighting.", 7.8, color=c.mid)


def fig4(p, d):
    c = p.c
    p.title(5, 10, "a", "Recovery support (%)")
    p.title(226, 10, "b", "Mixed-stress tracking (ns)")
    p.matrix((47, 38, 154, 91), d["support"], NETWORK_NAMES,
             ("Fresh peers", "Legal peers"), pct=True, bars=p.plotly, size=8)
    p.text(5, 142, "Node epochs with at least three peers", 7.7, color=c.mid)
    ax = p.graph((254, 28, 197, 91), (-.15, 4.15), (.09, 65), ylog=True, yt=[.1, .3, 1, 3, 10, 30],
                 xt=dict(enumerate(NETWORK_NAMES)))
    for i, m in enumerate(DIST):
        ax.method(np.arange(5), d["tracking"][:, i], m, ms=3.7, lw=1)
        p.method_key(220+61*(i%4), 143+12*(i//4), m, size=7.5)
    p.rule(167)
    p.title(5, 180, "c", "Threshold nonattainment (%)")
    p.title(296, 180, "d", "Fresh packets (%)")
    hdr = ("Unif.", "Huber", "R+H", "OMCO", "CHR", "Gauss.", "Stud-t")
    p.matrix((38, 208, 244, 87), d["missed"], NETWORK_NAMES, hdr, pct=True, bars=p.plotly)
    a = p.graph((326, 208, 91, 87), (0, 105), (4.5, -.5),
                xt=[0, 25, 50, 75, 100], grid="x", frame="x")
    for i, v in enumerate(d["accepted"]):
        p.text(321, a.y(i), NETWORK_NAMES[i], 7.7, align="right")
        p.line(326, a.y(i), a.x(v), a.y(i), c.blue, 2.2)
        a.plot(v, i, c.blue, NETWORK_NAMES[i], lw=0, marker="o", ms=4,
               hover=[f"{NETWORK_NAMES[i]}: {v:.6f}%"])
        p.text(459, a.y(i), short(v, 2), 7.8, align="right")
    p.text(5, 323, "Panels (a) and (d) use full OMCO. Fresh acceptance is the share of captured packets accepted on time.",
           7.6, color=c.mid)


def fig5(p, d):
    p.text(5, 12, "T0 late-window RMSE across all reserved scenarios (ns)", 9.6, bold=True)
    p.matrix((73, 40, 387, 175), d["heat"], [NAMES[m] for m in GRID],
             SCENARIO_NAMES, limits=(-2, 2), size=8.1, colsize=8)
    p.text(5, 231, "Darker cells indicate higher RMSE on a logarithmic scale. R+H = recovery with Huber weighting.",
           7.8, color=p.c.mid)


def fig6(p, d):
    c = p.c
    p.title(5, 11, "a", "Matched mixed-stress RMSE")
    p.title(244, 11, "b", "Paired differences")
    p.key(64, 28, "CODE", c.blue, "o", "")
    p.key(138, 28, "GFZ", c.orange, "s", "", hollow=True)
    p.key(290, 28, "Record", c.mid, "o", "", hollow=True)
    p.key(366, 28, "Mean", c.blue, "D", "")
    labels = dict(enumerate(NAMES[m] for m in CENTERS))
    a = p.graph((61, 42, 163, 131), (0, 1), (6.5, -.5), xt=[0, .2, .4, .6, .8, 1], yt=labels,
                grid="x", frame="x", xlabel="Late-window RMSE (ns)")
    b = p.graph((295, 42, 159, 131), (-.82, 1.09), (6.5, -.5), xt=[-.5, 0, .5, 1], yt=labels,
                grid="x", frame="x", xlabel="CODE − GFZ (ns)")
    b.vert(0, c.mid, .7, "solid")
    for i, m in enumerate(CENTERS):
        for j, (color, center) in enumerate(((c.blue, "CODE"), (c.orange, "GFZ"))):
            v = d["centers"][j, i]
            a.plot(v, i+.26*(j-.5), color, center, lw=0, marker=("o", "s")[j],
                   hollow=j == 1, ms=4.2, hover=[f"{NAMES[m]} · {center}: {v:.7g} ns"])
        delta = d["pairs"][i]
        b.plot(delta, i+np.linspace(-.21, .21, len(delta)), c.mid, NAMES[m], lw=0,
               marker="o", ms=2.1, hollow=True,
               hover=[f"{NAMES[m]}: {v:+.6g} ns" for v in delta])
        b.plot(delta.mean(), i, c.blue, NAMES[m], lw=0, marker="D", ms=5,
               hover=[f"{NAMES[m]} mean: {delta.mean():+.6g} ns"])
    p.text(5, 211, "Each estimate uses 40 matched records. Vertical offsets separate marks within a method.",
           7.7, color=c.mid)


def fig7(p, d):
    c = p.c
    p.title(5, 10, "a", "Late-window phase RMSE (ns)")
    p.title(250, 10, "b", "E16 phase error (ns)")
    p.text(5, 26, "Galileo development dates in 2025", 7.9, color=c.mid)
    labs = ("Full OMCO", "No history", "No current Huber", "No base norm.", "No recovery",
            "No quality floor", "No quality factor", "Huber only", "Recovery + Huber", "Uniform fusion")
    p.matrix((83, 51, 157, 184), d["heat"], labs, ("10 Jul", "24 Jul", "10 Aug", "24 Aug"),
             limits=(-2, 2.2), fmt=lambda v: short(v, 4 if v < .1 else 2))
    p.text(5, 251, "Darker cells indicate higher RMSE.", 7.7, color=c.mid)
    p.text(5, 265, "Panels (b) and (c) show 10 July 2025.", 7.7, color=c.mid)
    p.text(5, 279, "Connectivity uses positive spectral samples.", 7.7, color=c.mid)
    p.key(283, 25, "Full OMCO", c.red)
    p.key(367, 25, "Huber only", c.blue, ls="dash")
    p.title(250, 124, "c", "Weight and connectivity")
    p.text(287, 139, "Total incoming weight at E16", 7.7, color=c.mid)
    p.text(287, 212, "Weighted algebraic connectivity", 7.7, color=c.mid)
    for i, (box, lim, yt, col) in enumerate([
            ((287, 38, 169, 60), (-57, 4), [-50, -25, 0], "phase"),
            ((287, 149, 169, 44), (-.045, 1.04), [0, .5, 1], "weight"),
            ((287, 222, 169, 48), (.0005, .25), [.001, .01, .1], "connectivity")]):
        ax = p.graph(box, (0, 4), lim, xt=range(5), yt=yt, ylog=i == 2,
                     xlabel="Elapsed time (h)" if i == 2 else "")
        for m, color, ls in ((FULL, c.red, "solid"), (HUBER, c.blue, "dash")):
            r = d["traces"][m]
            ax.plot(r["sampled_hours" if i == 2 else "hours"], r[col], color,
                    NAMES[m], ls=ls, lw=.85 if i == 1 else 1.1)


def draw(data, plotly=False):
    pages = {}
    for name, height, fn in zip(FILES, HEIGHTS, (fig1, fig2, fig3, fig4, fig5, fig6, fig7)):
        if name in data:
            p = Sheet(0, plotly, height)
            fn(p, data[name])
            pages[name] = p
    return pages
