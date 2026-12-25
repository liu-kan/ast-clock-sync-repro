"""Build the paper's Matplotlib figures and the offline Plotly site.

Run in a prepared study. Rebuild the site alone with build_site.py.
"""
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

import ast_legacy
import ast_main
from ast_data import Study, require
from ast_engines import html_book, mpl_render

ROOT = Path(__file__).resolve().parents[1]


def make_pages(study, suite):
    data = {}
    if suite in ("current", "all"):
        data.update(study.current())
    if suite in ("study", "all"):
        data.update(study.legacy())
    if suite in ("dynamic", "all"):
        data.update(study.dynamic())

    def draw(online):
        pages = ast_main.draw(data, online) if "Fig1" in data else {}
        pages.update(ast_legacy.draw(data, online))
        return pages

    paper, web = draw(False), draw(True)
    require(data.keys() == paper.keys() == web.keys(), "Missing figure")
    for name, page in paper.items():
        other = web[name]
        require((page.w, page.h) == (other.w, other.h), f"Page size mismatch in {name}")
        require([v[2] for v in page.labels] == [v[2] for v in other.labels],
                f"Label mismatch in {name}")
        for a, b in zip(page.graphs, other.graphs, strict=True):
            require((a.box, a.xlim, a.ylim, a.xlog, a.ylog) ==
                    (b.box, b.xlim, b.ylim, b.xlog, b.ylog), f"Axis mismatch in {name}")
            for s, t in zip(a.series, b.series, strict=True):
                require(s.name == t.name and np.array_equal(s.x, t.x) and np.array_equal(s.y, t.y),
                        f"Trace mismatch in {name} / {s.name}")
    return paper, web


def render(out, suite="current", engine="matplotlib", formats=("pdf",), dpi=600):
    study = Study(ROOT)
    paper, web = make_pages(study, suite)
    print(f"{len(paper)} figures from {len(study.sources)} files. Trace and label checks passed.")
    if engine == "check":
        return
    # Keep the published PDFs and HTML intact if input or layout validation fails.
    out.mkdir(exist_ok=True, parents=True)
    with TemporaryDirectory(dir=out) as temp:
        work = Path(temp)
        if engine in ("matplotlib", "both"):
            for name, page in paper.items():
                folder = work/"figures"
                if name in ast_legacy.FILES:
                    folder = folder/"diagnostics"
                issues = mpl_render(page, name, folder, formats, dpi)
                require(not issues, f"{name} layout errors: {issues}")
        if engine in ("html", "both"):
            # Additional diagnostic suites must never replace the ten-figure website.
            current = {k: v for k, v in web.items() if k not in ast_legacy.FILES}
            if current:
                html_book(current, work/"docs")
        for source in sorted(work.rglob("*")):
            if source.is_file():
                target = out/source.relative_to(work)
                # A direct refresh must never rewrite hand-edited source files.
                if out == ROOT and target.is_relative_to(ROOT / "docs"):
                    if not target.is_relative_to(ROOT / "docs/plots") and not target.is_relative_to(ROOT / "docs/vendor"):
                        continue
                target.parent.mkdir(parents=True, exist_ok=True)
                source.replace(target)
                print(target.relative_to(out))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--engine", choices=["matplotlib", "html", "both", "check"],
                    default="matplotlib", help="Default: Matplotlib. Use html for the three Plotly pages.")
    ap.add_argument("--suite", choices=["current", "study", "dynamic", "all"], default="current",
                    help="Ten paper figures (default), six study plots, one diagnostic, or all 17.")
    ap.add_argument("--out", type=Path, default=ROOT,
                    help="Output root for figures/ and docs/. Defaults to the repository root.")
    ap.add_argument("--formats", nargs="+", choices=["pdf", "png", "svg", "tif"], default=["pdf"],
                    help="Matplotlib file types. PDF is the publication format.")
    ap.add_argument("--dpi", type=int, default=600, help="Resolution for raster exports.")
    args = ap.parse_args()
    if args.dpi < 72:
        ap.error("Raster resolution must be at least 72 dpi.")
    if args.suite in ("study", "dynamic") and args.engine in ("html", "both"):
        ap.error("The Plotly page covers the manuscript only. Use --suite current or all.")
    render(args.out.resolve(), args.suite, args.engine, args.formats, args.dpi)


if __name__ == "__main__":
    main()
