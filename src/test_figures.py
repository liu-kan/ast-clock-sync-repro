"""Check the shipped manuscript figures against the public input tables."""
from pathlib import Path
import re
import unittest
from tempfile import TemporaryDirectory

import numpy as np

from ast_data import Study, CORRECTED, ANALYSES
from ast_engines import paper_text, plotly_text
from render_figures import make_pages
from ast_companions import write_companions
from build_site import verify_site
from site_plots import FIGURES, read_plot

ROOT = Path(__file__).resolve().parents[1]


class FigureTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.study = Study(ROOT)
        cls.paper, cls.web = make_pages(cls.study, "current")
        cls.html = (ROOT/"docs/index.html").read_text(encoding="utf-8")
        cls.specs = {key: read_plot(ROOT / "docs/plots", key) for key in FIGURES}

    def test_public_edition(self):
        expected = [f"Fig{i}" for i in range(1, 11)]
        self.assertEqual(list(self.specs), expected)
        self.assertEqual(list(self.web), expected)
        files = verify_site()
        self.assertIn("vendor/plotly.min.js", files)
        self.assertIn("DejaVu Sans license", self.html)
        fonts = (ROOT / "docs/vendor/chart-fonts.css").read_text(encoding="utf-8")
        self.assertEqual(fonts.count("data:font/woff;base64,"), 2)
        for name, page in self.paper.items():
            with self.subTest(figure=name):
                pdf = (ROOT/"figures"/f"{name}.pdf").read_bytes()
                self.assertTrue(pdf.startswith(b"%PDF-"))
                self.assertIn(b"AST study / Matplotlib", pdf)
                self.assertIn(b"/FontFile2", pdf)
                self.assertNotIn(b"/Subtype /Image", pdf)
                box = re.search(rb"/MediaBox\s*\[\s*0\s+0\s+([\d.]+)\s+([\d.]+)", pdf)
                self.assertIsNotNone(box)
                self.assertAlmostEqual(float(box[1])*25.4/72, 164, places=4)
                self.assertAlmostEqual(float(box[2]), page.h, places=4)

    def test_online_traces(self):
        for name, page in self.web.items():
            with self.subTest(figure=name):
                spec = self.specs[name]
                traces = [t for t in spec["data"] if "xaxis" in t]
                series = [s for g in page.graphs for s in g.series]
                self.assertEqual(len(series), len(traces))
                self.assertEqual(len(spec["layout"]["annotations"]), len(page.labels))
                for trace, source in zip(traces, series, strict=True):
                    self.assertEqual(trace.get("name", ""), source.name)
                    np.testing.assert_allclose(trace["x"], source.x, atol=1e-11, rtol=1e-12)
                    np.testing.assert_allclose(trace["y"], source.y, atol=1e-11, rtol=1e-12)

    def test_exponents_and_labels(self):
        for key, value, web, paper in [
            ("Fig1", "2^{20}", "2<sup>20</sup> sign flips", r"$\mathrm{2}^{20}$"),
            ("Fig2", "L^{+}d", "L<sup>+</sup>d", r"$\mathrm{L}^{+}$d"),
        ]:
            self.assertEqual(paper_text(value), paper)
            self.assertTrue(any(value in label[2] for label in self.paper[key].labels))
            self.assertTrue(any(web in a["text"] for a in self.specs[key]["layout"]["annotations"]))
        for name, page in self.web.items():
            self.assertEqual([plotly_text(label[2]) for label in page.labels],
                             [a["text"] for a in self.specs[name]["layout"]["annotations"]])
        self.assertEqual(plotly_text("x < y & z"), "x &lt; y &amp; z")

    def test_jump_and_singleton(self):
        fig = self.specs["Fig3"]
        dots = [s for s in fig["layout"]["shapes"] if s["type"] == "circle"]
        page = self.paper["Fig3"]
        for g in page.graphs[:2]:
            x = g.x(2)
            column = [s for s in dots if abs((s["x0"] + s["x1"])*page.w/2 - x) < 1e-6]
            self.assertEqual(len(column), 36)
            for s in column:
                self.assertEqual(s["fillcolor"], "#B57814")
                self.assertEqual(s["layer"], "below")
                self.assertAlmostEqual((s["x1"] - s["x0"])*page.w, .64)
        lag = [t for t in fig["data"] if t.get("xaxis") == "x4"]
        self.assertEqual(len(lag), 4)
        for trace in lag:
            self.assertEqual(trace["x"], list(range(8)))
        last = list(self.study.rows("phase2_thm2_by_tau"))[-1]
        self.assertEqual((int(last["tau"]), int(last["count"])), (8, 1))
        labels = [item["text"] for item in fig["layout"]["annotations"]]
        self.assertIn("Age 8  ·  1 case", labels)
        for field in ["emp", "bnd"]:
            value = float(last[field + "_mean_ns"])
            self.assertEqual(value, float(last[field + "_q95_ns"]))
            self.assertIn(f"{value:.3f} ns", labels)

    def test_analysis_inputs(self):
        expected = {ANALYSES+"overlay/"+Path(name).name for name in CORRECTED}
        sources = set(self.study.sources)
        self.assertEqual(len(sources), 28)
        self.assertEqual(len(expected), 4)
        self.assertTrue(expected <= sources)
        self.assertTrue(CORRECTED.isdisjoint(sources))
        self.assertIn(ANALYSES+"event_steps.csv", sources)
        self.assertTrue(all((ROOT/k).is_file() for k in sources))
        contrasts = " ".join(a["text"] for a in self.specs["Fig7"]["layout"]["annotations"])
        self.assertIn("0.0615", contrasts)
        self.assertIn("0.0395", contrasts)
        self.assertNotIn("1.1188", contrasts)

    def test_offset_interventions(self):
        traces = self.specs["Fig10"]["data"]
        def panel(n):
            return [v for v in traces if v.get("xaxis")=="x"+str(n)]
        self.assertEqual([len(panel(i)) for i in range(2, 8)], [3,6,2,4,8,3])
        self.assertEqual([int(v["x"][0]) for v in panel(3)], [33,30,3,3,0,0])
        self.assertEqual(sum(len(v["x"]) for v in panel(4)), 96)
        self.assertAlmostEqual(float(panel(5)[0]["y"][-1]), 100.)
        self.assertAlmostEqual(float(panel(5)[3]["y"][-1]), 100*48/576)
        for page in ("index","recovery","hold"):
            s=(ROOT/"docs"/(page+".html")).read_text(encoding="utf-8")
            self.assertIn("© 2027 WUST", s)
            self.assertNotIn("2026 The Authors", s)
            self.assertIn('src="vendor/plotly.min.js"', s)
            self.assertNotIn("data:font", s)

    def test_companion_snapshots(self):
        with TemporaryDirectory() as tmp:
            restored = Path(tmp)
            write_companions(restored)
            files = list(restored.glob("*.js"))
            self.assertEqual(len(files), 10)
            for path in files:
                self.assertEqual(path.read_bytes(), (ROOT / "docs/plots" / path.name).read_bytes(), path.name)

    def test_diagnostic_suites(self):
        pages, _ = make_pages(Study(ROOT), "all")
        self.assertEqual(len(pages), 17)
        for page in pages.values():
            for label in page.labels:
                self.assertNotRegex(label[2], r"[\u00b2\u00b3\u00b9\u2070-\u209f]")


if __name__ == "__main__":
    unittest.main()
