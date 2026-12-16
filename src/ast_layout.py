"""Small, backend-neutral layout helpers. Geometry is in physical points.

Data coordinates and logarithmic scaling stay native to Matplotlib and Plotly.
Explicit label positions keep the same paper size in both rendering engines.
"""
from dataclasses import dataclass
import math
import numpy as np

from ast_data import (MAIN, ASYNC, BDSR, DKCF, FULL, GAUSS, HUBER, PLUS, RDIF,
                      REC, STUD, require)

WIDTH = 164 * 72 / 25.4
# From inline drawing extents in the supplied submission manuscript.
HEIGHT_MM = (124.0633, 113.5476, 83.5875, 138.1679, 105.3676, 131.2812,
             136.7234, 108.0524, 125.9734)
NAMES = dict(zip(MAIN, ("Uniform", "Huber", "R+H", "Full OMCO", "Gaussian",
                        "Student-t", "DKCF", "RDIF", "BDSR", "BDSR-A", "BDSR-A+")))
NAMES.update(no_history="No history", chr="CHR", chr_one_round="CHR1",
             consensus="Consensus", quality_huber="Quality Huber")
SYMBOLS = dict(zip(MAIN, ("d", "v", "s", "^", "p", "D", "s", "o", "v", "P", "h")))
SYMBOLS.update(no_history="v", chr="p", chr_one_round="h")
DASH = {FULL: "solid", DKCF: "dashdot", RDIF: "dash", STUD: "dot", PLUS: "solid",
        HUBER: "dash", ASYNC: "dash", GAUSS: "dashdot", "chr": "dot", REC: "dashdot"}


class Palette:
    def __init__(self, plotly):
        if plotly:
            self.ink, self.mid, self.rule = "#23213E", "#555A76", "#CDD4E7"
            self.blue, self.orange, self.green = "#3454C4", "#BD520C", "#007469"
            self.red, self.violet, self.cyan = "#B33154", "#7752BE", "#206C94"
            self.faint, self.bg = "#F2F3FB", "#F7F8FD"
            self.cold = ["#F3F5FF", "#C7D6FC", "#8299E1", "#4754AE", "#282053"]
            self.good = ["#F2F5FA", "#C9E8E8", "#7BC1C6", "#278585", "#005253"]
        else:
            self.ink, self.mid, self.rule = "#142E41", "#496173", "#CFDBE1"
            self.blue, self.orange, self.green = "#1764A1", "#BC5900", "#007965"
            self.red, self.violet, self.cyan = "#BA392D", "#755194", "#167B95"
            self.faint, self.bg = "#F0F5F8", "#FFFFFF"
            self.cold = ["#F3F8FA", "#C9E2EB", "#75AFCA", "#356B94", "#12304D"]
            self.good = ["#F2F7F7", "#CFE9DE", "#8BCABA", "#368E7D", "#07544D"]
        self.methods = dict(zip(MAIN, (self.mid, self.cyan, self.blue, self.red, "#855228",
                                       self.orange, self.violet, self.blue, self.blue,
                                       self.cyan, self.green)))
        self.methods.update(no_history=self.violet, chr=self.green, chr_one_round=self.cyan)

    def __getitem__(self, name):
        return self.methods.get(name, self.ink)


def shade(stops, fraction):
    z = np.clip(fraction, 0, 1) * (len(stops)-1)
    i = min(int(z), len(stops)-2)
    a, b = [np.array(list(bytes.fromhex(s[1:]))) for s in stops[i:i+2]]
    u = np.rint((1-z+i)*a + (z-i)*b).astype(int)
    return "#" + bytes(u.tolist()).hex().upper()


def foreground(hexcolor):
    chan = np.array(list(bytes.fromhex(hexcolor[1:]))) / 255.
    lum = np.where(chan <= .04045, chan/12.92, ((chan+.055)/1.055)**2.4)
    return "#FFFFFF" if np.dot(lum, [.2126, .7152, .0722]) < .18 else "#081C2A"


def ticks(seq):
    if isinstance(seq, dict):
        return list(seq.items())
    return [(v, f"{v:g}".replace("-", "−")) for v in seq]


def short(v, digits=3):
    return f"{v:.{digits}f}".replace("-", "−")


def percent(v):
    return str(round(v)) if abs(v-round(v)) < 1e-8 else f"{v:.1f}"


@dataclass
class Series:
    x: np.ndarray
    y: np.ndarray
    color: str
    name: str
    lw: float
    ls: str
    marker: str
    ms: float
    fill: str
    hover: list | None


class Chart:
    def __init__(self, p, box, xlim, ylim, *, xlog=False, ylog=False,
                 xt=(), yt=(), xlabel="", ylabel="", grid="y", frame="xy",
                 size=7.5, xpad=8, ypad=4, xlabelpad=21, ylabelpad=29):
        self.page, self.box = p, box
        self.xlim, self.ylim = xlim, ylim
        self.xlog, self.ylog = xlog, ylog
        self.series = []
        left, top, width, height = box
        right, bottom = left+width, top+height
        if p.plotly and frame:
            p.rect(*box, p.c.bg)
        for v, label in ticks(xt):
            x = self.x(v)
            if "x" in grid:
                p.line(x, top, x, bottom, p.c.rule, .48)
            if "x" in frame:
                p.line(x, bottom, x, bottom+2, p.c.mid, .6)
            if label:
                p.text(x, bottom+xpad, label, size, align="center")
        for v, label in ticks(yt):
            y = self.y(v)
            if "y" in grid:
                p.line(left, y, right, y, p.c.rule, .48)
            if "y" in frame:
                p.line(left-2, y, left, y, p.c.mid, .6)
            if label:
                p.text(left-ypad, y, label, size, align="right")
        if "x" in frame:
            p.line(left, bottom, right, bottom, p.c.mid, .65)
        if "y" in frame:
            p.line(left, top, left, bottom, p.c.mid, .65)
        if xlabel:
            p.text((left+right)/2, bottom+xlabelpad, xlabel, 8, align="center")
        if ylabel:
            p.text(left-ylabelpad, (bottom+top)/2, ylabel, 8, align="center", vertical=True)

    @staticmethod
    def fraction(v, lim, log):
        a, b = lim
        if log:
            a, b, v = math.log10(a), math.log10(b), math.log10(v)
        return (v-a)/(b-a)

    def x(self, v):
        return self.box[0]+self.box[2]*self.fraction(v, self.xlim, self.xlog)

    def y(self, v):
        return self.box[1]+self.box[3]*(1-self.fraction(v, self.ylim, self.ylog))

    def vert(self, v, color=None, lw=.8, ls="dash"):
        self.page.line(self.x(v), self.box[1], self.x(v), self.box[1]+self.box[3],
                       color or self.page.c.mid, lw, ls)

    def event_dots(self, v, *, color, diameter, pitch):
        """Place round event marks behind data. Sizes are in print points."""
        x, top, height = self.x(v), self.box[1], self.box[3]
        radius = diameter / 2
        count = max(1, round(height / pitch))
        for i in range(count):
            y = top + (i+.5)*height/count
            bounds = (x-radius, y-radius, x+radius, y+radius)
            self.page.shapes.append(("circle", bounds, color, 0, "solid"))

    def plot(self, x, y, color, name, *, lw=1.12, ls="solid", marker="", ms=4,
             hollow=False, hover=None):
        x, y = np.atleast_1d(x).astype(float), np.atleast_1d(y).astype(float)
        require(x.shape == y.shape and x.ndim == 1 and len(x), f"Shape error: {name}")
        for arr, lim in ((x, self.xlim), (y, self.ylim)):
            require(np.all(np.isfinite(arr)) and min(lim)-1e-8 <= arr.min() and
                    arr.max() <= max(lim)+1e-8, f"Points outside {lim}: {name} {arr.min()} {arr.max()}")
        if hover is not None:
            require(len(hover) == len(x), "Hover records do not match")
        self.series.append(Series(x, y, color, name, lw, ls, marker, ms,
                                  "#FFFFFF" if hollow else color, hover))

    def method(self, x, y, m, **kwargs):
        options = dict(marker=SYMBOLS.get(m, "o"), ls=DASH.get(m, "solid"),
                       hollow=m in (RDIF, DKCF, ASYNC, REC, HUBER))
        self.plot(x, y, self.page.c[m], NAMES[m], **{**options, **kwargs})

    def label(self, x, y, dx, dy, text, align="left", size=7.5, color=None, leader=True):
        px, py = self.x(x), self.y(y)
        if leader:
            offset = {"left": -2, "right": 2, "center": 0}[align]
            self.page.line(px, py, px+dx+offset, py+dy, self.page.c.mid, .52)
        self.page.text(px+dx, py+dy, text, size, color=color, align=align)


class Sheet:
    def __init__(self, number, plotly, height=None):
        self.w = WIDTH
        self.h = height if height else HEIGHT_MM[number-1] * 72 / 25.4
        self.plotly = plotly
        self.c = Palette(plotly)
        self.shapes, self.labels, self.graphs = [], [], []

    def text(self, x, y, label, size=8, *, color=None, bold=False, align="left",
             vertical=False, hover=None):
        self.labels.append((x, y, str(label), size, color or self.c.ink, bold, align, vertical, hover))

    def title(self, x, y, letter, title, size=9):
        self.text(x, y, f"({letter})", size, color=self.c.blue, bold=True)
        self.text(x+18, y, title, size, bold=True)

    def line(self, x1, y1, x2, y2, color=None, lw=.6, ls="solid"):
        self.shapes.append(("line", (x1, y1, x2, y2), color or self.c.rule, lw, ls))

    def rect(self, x, y, w, h, fill):
        self.shapes.append(("rect", (x, y, x+w, y+h), fill, 0, "solid"))

    def arrow(self, x1, y1, x2, y2, color=None):
        color = color or self.c.mid
        self.line(x1, y1, x2, y2, color, .9)
        a = math.atan2(y2-y1, x2-x1)
        for theta in (a+.54, a-.54):
            self.line(x2-4*math.cos(theta), y2-4*math.sin(theta), x2, y2, color, .9)

    def graph(self, *args, **kwargs):
        a = Chart(self, *args, **kwargs)
        self.graphs.append(a)
        return a

    def key(self, x, y, label, color, marker="", ls="solid", *, hollow=False, size=7.6):
        if ls:
            self.line(x, y, x+14, y, color, 1.3, ls)
        if marker:
            # A point key is drawn by the same marker renderer as its series.
            self.shapes.append(("marker", (x+7, y, marker, hollow), color, 4.3, "solid"))
        self.text(x+17, y, label, size)

    def method_key(self, x, y, m, *, dots=False, name=None, size=7.6):
        self.key(x, y, name or NAMES[m], self.c[m], SYMBOLS.get(m, "o"),
                 "" if dots else DASH.get(m, "solid"), hollow=m in (RDIF, DKCF, ASYNC, REC, HUBER),
                 size=size)

    def rule(self, y, x0=5, x1=460):
        self.line(x0, y, x1, y, self.c.rule, .7)

    def matrix(self, box, values, row_names, column_names, *, pct=False,
               limits=(-1.8, 1.5), fmt=None, size=7.6, colsize=7.5, bars=False):
        left, top, w, h = box
        height, width = values.shape
        cw, ch = w/width, h/height
        require(len(column_names) == width and len(row_names) == height, "Matrix labels")
        for j, col in enumerate(column_names):
            self.text(left+(j+.5)*cw, top-7.5, col, colsize, align="center", bold=True)
        for i, row in enumerate(row_names):
            cy = top+(i+.5)*ch
            self.text(left-5, cy, row, size, align="right")
            for j, v in enumerate(values[i]):
                require(np.isfinite(v) and (0 <= v <= 100 if pct else v > 0), "Invalid heatmap value")
                fraction = v/100 if pct else (math.log10(v)-limits[0])/(limits[1]-limits[0])
                fill = shade(self.c.good if pct else self.c.cold, fraction)
                x, y = left+j*cw, top+i*ch
                self.rect(x+.45, y+.45, cw-.9, ch-.9, self.c.faint if bars else fill)
                if bars:
                    self.rect(x+.45, y+ch-2.4, (cw-.9)*fraction, 1.9, self.c.green)
                label = (fmt or (percent if pct else short))(v)
                self.text(x+cw/2, cy-(.6 if bars else 0), label, size, align="center",
                          color=self.c.ink if bars else foreground(fill),
                          hover=f"{row} · {column_names[j]}: {v:.7g}" + ("%" if pct else " ns"))
