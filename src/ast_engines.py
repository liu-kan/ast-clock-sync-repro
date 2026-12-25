"""Two independent vector renderers for the same checked study data."""
from html import escape
from pathlib import Path
import json
import shutil
import re
import numpy as np

MPL_DASH = {"solid": "-", "dash": (0, (4, 2.5)), "dot": (0, (1.1, 1.9)),
            "dashdot": (0, (4, 1.7, 1, 1.7))}
SYMBOL = {"o": "circle", "^": "triangle-up", "v": "triangle-down", "s": "square",
          "d": "diamond-tall", "D": "diamond", "p": "pentagon", "P": "cross",
          "h": "hexagon", "x": "x", "+": "cross", "*": "star"}
FONT = "DejaVu Sans"
WEB_FONT = FONT + ", Arial, sans-serif"
# Superscript digits from separate Unicode blocks need not share a baseline.
# Use one exponent group, e.g. 2^{20}, in the shared label instead.
POWER = re.compile(r"([A-Za-z0-9])\^\{([0-9+\-]+)\}")


def plotly_text(value):
    """Escape ordinary text first. Only the renderer can introduce markup."""
    return POWER.sub(r"\1<sup>\2</sup>", escape(value)).replace("\n", "<br>")


def paper_text(value):
    """Only labels with an exponent need Matplotlib's internal MathText."""
    return POWER.sub(r"$\\mathrm{\1}^{\2}$", value)


def mpl_render(p, name, dest, formats, dpi):
    import matplotlib as mpl
    mpl.use("Agg")
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.lines import Line2D
    from matplotlib.patches import Circle, Rectangle
    from matplotlib import font_manager
    mpl.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42,
                         "font.family": FONT, "svg.fonttype": "none",
                         "svg.hashsalt": "AST-figures", "text.usetex": False,
                         "mathtext.fontset": "dejavusans",
                         "path.simplify": False, "text.hinting": "none",
                         "savefig.facecolor": "white", "savefig.bbox": None})
    font_dir = Path(mpl.get_data_path()) / "fonts/ttf"
    fonts = [font_manager.FontProperties(fname=str(font_dir / n)) for n in
             ("DejaVuSans.ttf", "DejaVuSans-Bold.ttf")]
    f = Figure(figsize=(p.w/72, p.h/72), dpi=144)
    canvas = FigureCanvasAgg(f)
    # A separate page layer holds physical-size axes, keys and reference rules.
    paper = f.add_axes((0, 0, 1, 1), frameon=False)
    paper.set(xlim=(0, p.w), ylim=(p.h, 0))
    paper.set_axis_off()
    for index, (kind, coords, color, lw, ls) in enumerate(p.shapes):
        x, y, a, b = coords
        z = 1 + index*.0001
        if kind == "rect":
            paper.add_patch(Rectangle((x, y), a-x, b-y, fc=color, ec="none", zorder=z))
        elif kind == "circle":
            paper.add_patch(Circle(((x+a)/2, (y+b)/2), (a-x)/2,
                                   fc=color, ec="none", zorder=z))
        elif kind == "marker":
            paper.add_line(Line2D([x], [y], marker=a, mec=color, mew=.85, ms=lw,
                                  mfc="white" if b else color, ls="none", zorder=z))
        else:
            paper.add_line(Line2D([x, a], [y, b], color=color, lw=lw, linestyle=MPL_DASH[ls],
                                  solid_capstyle="butt", zorder=z))
    for g in p.graphs:
        x, y, w, h = g.box
        ax = f.add_axes([x/p.w, 1-(y+h)/p.h, w/p.w, h/p.h], frameon=False)
        if g.xlog:
            ax.set_xscale("log")
        if g.ylog:
            ax.set_yscale("log")
        ax.set(xlim=g.xlim, ylim=g.ylim)
        ax.set_axis_off()
        for s in g.series:
            ax.plot(s.x, s.y, color=s.color, lw=s.lw,
                    ls=MPL_DASH[s.ls] if s.lw else "none", marker=s.marker,
                    ms=s.ms, mew=.78, mec=s.color, mfc=s.fill, label=s.name,
                    solid_capstyle="round", solid_joinstyle="round")
    labels = []
    for x, y, value, size, color, bold, align, vertical, _ in p.labels:
        formatted = paper_text(value)
        label = f.text(x/p.w, 1-y/p.h, formatted, ha=align, va="center", color=color,
                       fontproperties=fonts[int(bold)], fontsize=size, linespacing=1.17,
                       rotation=90 if vertical else 0, parse_math=formatted != value)
        labels.append(label)
    canvas.draw()
    boxes = []
    issues = []
    for txt in labels:
        box = txt.get_window_extent(canvas.get_renderer()).extents * 72/f.dpi
        if min(box[:2]) < 0 or box[2] > p.w or box[3] > p.h:
            issues.append(f"Page edge: {txt.get_text()!r}")
        for old, other in boxes:
            delta = np.minimum(box[2:], old[2:]) - np.maximum(box[:2], old[:2])
            if delta.min() > .1:
                issues.append(f"Overlap {delta.round(1).tolist()}: {other!r}, {txt.get_text()!r}")
        boxes.append((box, txt.get_text()))
    dest.mkdir(parents=True, exist_ok=True)
    for fmt in formats:
        options = {"dpi": dpi}
        if fmt == "pdf":
            options["metadata"] = {"CreationDate": None, "ModDate": None, "Title": name,
                                   "Creator": "AST study / Matplotlib"}
        if fmt == "svg":
            options["metadata"] = {"Date": None, "Title": name}
        if fmt in ("tif", "tiff"):
            options["pil_kwargs"] = {"compression": "tiff_lzw"}
        f.savefig(dest/f"{name}.{fmt}", **options)
    f.clear()
    return issues


def plotly_figure(p, width=620):
    """Real SVG Scatter traces with numeric axes. No static images in the HTML."""
    import plotly.graph_objects as go
    height = round(width*p.h/p.w)
    z = width/p.w
    layout = dict(template="none", width=width, height=height, autosize=False,
                  margin=dict(l=0, r=0, b=0, t=0, pad=0, autoexpand=False),
                  plot_bgcolor="rgba(0,0,0,0)", paper_bgcolor="#FFFFFF",
                  showlegend=False, dragmode=False, hovermode="closest",
                  hoverlabel=dict(font_family=WEB_FONT), font=dict(family=WEB_FONT, color=p.c.ink))
    def axis(domain, limits, log=False, anchor="free"):
        return dict(domain=domain, range=np.log10(limits).tolist() if log else list(limits),
                    type="log" if log else "linear", anchor=anchor,
                    visible=False, fixedrange=True, zeroline=False, showgrid=False)
    layout["xaxis"] = axis([0, 1], [0, p.w], anchor="y")
    layout["yaxis"] = axis([0, 1], [p.h, 0], anchor="x")
    shapes, annotations, traces = [], [], []
    for kind, coords, color, lw, ls in p.shapes:
        x, y, a, b = coords
        if kind == "marker":
            traces.append(dict(type="scatter", mode="markers", x=[x], y=[y], hoverinfo="skip",
                               marker=dict(symbol=SYMBOL[a], size=lw*z, color="white" if b else color,
                                           line=dict(color=color, width=.8*z))))
            continue
        shapes.append(dict(type=kind, xref="paper", yref="paper", layer="below",
                           x0=x/p.w, x1=a/p.w, y0=1-y/p.h, y1=1-b/p.h,
                           line=dict(color=color, width=lw*z, dash=ls),
                           fillcolor=color if kind in ("rect", "circle") else "rgba(0,0,0,0)"))
    for i, g in enumerate(p.graphs, 2):
        x, y, w, h = g.box
        layout[f"xaxis{i}"] = axis([x/p.w, (x+w)/p.w], g.xlim, g.xlog, f"y{i}")
        layout[f"yaxis{i}"] = axis([1-(y+h)/p.h, 1-y/p.h], g.ylim, g.ylog, f"x{i}")
        for s in g.series:
            mode = "lines+markers" if s.lw and s.marker else ("lines" if s.lw else "markers")
            trace = dict(type="scatter", mode=mode, xaxis=f"x{i}", yaxis=f"y{i}",
                         x=s.x.tolist(), y=s.y.tolist(), name=s.name, cliponaxis=True,
                         line=dict(color=s.color, width=s.lw*z, dash=s.ls, simplify=False))
            if s.marker:
                trace["marker"] = dict(symbol=SYMBOL[s.marker], size=s.ms*z, color=s.fill,
                                       line=dict(color=s.color, width=.78*z))
            if s.hover is not None:
                trace.update(text=s.hover, hovertemplate="%{text}<extra></extra>")
            elif s.name:
                trace["hovertemplate"] = escape(s.name) + "<br>%{x:.6g}, %{y:.6g}<extra></extra>"
            else:
                trace["hoverinfo"] = "skip"
            traces.append(trace)
    for x, y, value, size, color, bold, align, vertical, hover in p.labels:
        item = dict(xref="paper", yref="paper", x=x/p.w, y=1-y/p.h, showarrow=False,
                    align=align, xanchor=align, yanchor="middle", borderpad=0,
                    text=plotly_text(value), textangle=-90 if vertical else 0,
                    font=dict(family=WEB_FONT, size=size*z, color=color, weight=700 if bold else 400))
        if hover:
            item.update(hovertext=escape(hover), captureevents=True)
        annotations.append(item)
    layout.update(annotations=annotations, shapes=shapes)
    return go.Figure(data=traces, layout=layout)


def web_fonts(specs):
    """Keep both font subsets in one stylesheet, including for file:// browsers."""
    import base64
    from io import BytesIO
    import matplotlib
    from fontTools import subset
    from fontTools.ttLib import TTFont

    chart_text = json.dumps(specs, ensure_ascii=False)
    # Include punctuation and the zero-width space used by Plotly's SVG tspans.
    glyphs = set(range(32, 127)) | set(map(ord, chart_text + "\u00a0\u200b−×"))
    font_dir = Path(matplotlib.get_data_path()) / "fonts/ttf"
    styles = []
    for weight, file in [(400, "DejaVuSans.ttf"), (700, "DejaVuSans-Bold.ttf")]:
        with TTFont(font_dir/file, recalcTimestamp=False) as font:
            missing = glyphs.difference(font.getBestCmap())
            if missing:
                raise ValueError(f"Missing glyphs in {file}: {sorted(missing)}")
            options = subset.Options()
            options.drop_tables.append("FFTM")
            cut = subset.Subsetter(options=options)
            cut.populate(unicodes=sorted(glyphs))
            cut.subset(font)
            font.flavor = "woff"
            buf = BytesIO()
            font.save(buf)
        data = base64.b64encode(buf.getvalue()).decode("ascii")
        styles.append(f"@font-face{{font-family:'{FONT}';font-weight:{weight};"
                      f"font-display:block;src:url(data:font/woff;base64,{data}) format('woff')}}")
    return "\n".join(styles)


def html_book(pages, dest):
    """Regenerate display values and vendor files, preserving the editable site."""
    from plotly.offline import get_plotlyjs

    from ast_companions import write_companions
    from site_plots import FIGURES, check_plots, write_plot

    root = Path(__file__).resolve().parents[1]
    source = root / "docs"
    if tuple(pages) != FIGURES:
        raise ValueError("The interactive companion requires Figs. 1–10 in order.")

    # The editable pages remain the single source of all text, styles and controls.
    dest.mkdir(exist_ok=True, parents=True)
    for name in ("index.html", "recovery.html", "hold.html", "README.md", ".nojekyll"):
        shutil.copyfile(source / name, dest / name)
    for name in ("scripts", "styles"):
        shutil.copytree(source / name, dest / name, dirs_exist_ok=True)

    plots = dest / "plots"
    plots.mkdir(exist_ok=True)
    specs = {key: json.loads(plotly_figure(page, 1024).to_json()) for key, page in pages.items()}
    for key, spec in specs.items():
        write_plot(plots, key, spec)
    write_companions(plots)
    check_plots(plots)

    vendor = dest / "vendor"
    vendor.mkdir(exist_ok=True)
    for notice in ("Plotly-js-MIT.txt", "DejaVu-Sans.txt"):
        shutil.copyfile(root / "licenses" / notice, vendor / notice)
    (vendor / "chart-fonts.css").write_text(web_fonts(specs) + "\n", encoding="utf-8", newline="\n")
    (vendor / "plotly.min.js").write_bytes(get_plotlyjs().encode("utf-8"))
