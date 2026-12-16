"""Check the shipped manuscript figures against the public input tables."""
import json
from pathlib import Path
import re
import unittest

import numpy as np

from ast_data import Study
from ast_engines import paper_text, plotly_text
from render_figures import make_pages

ROOT = Path(__file__).resolve().parents[1]


class FigureTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.study = Study(ROOT)
        cls.paper, cls.web = make_pages(cls.study, "current")
        cls.html = (ROOT/"docs/index.html").read_text(encoding="utf-8")
        cls.specs, _ = json.JSONDecoder().raw_decode(cls.html.split("\nconst data=", 1)[1])

    def test_public_edition(self):
        expected = [f"Fig{i}" for i in range(1, 10)]
        self.assertEqual(list(self.specs), expected)
        self.assertEqual(list(self.web), expected)
        self.assertNotRegex(self.html, r"(?i)<script\b[^>]*\ssrc=")
        self.assertIn("Licensed under the MIT license", self.html)
        self.assertIn("Plotly.newPlot(", self.html)
        self.assertIn("DejaVu Sans license", self.html)
        self.assertEqual(self.html.count("data:font/woff;base64,"), 2)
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
        self.assertIn("Age 8  ·  n = 1", labels)
        for field in ["emp", "bnd"]:
            value = float(last[field + "_mean_ns"])
            self.assertEqual(value, float(last[field + "_q95_ns"]))
            self.assertIn(f"{value:.3f} ns", labels)

    def test_diagnostic_suites(self):
        pages, _ = make_pages(Study(ROOT), "all")
        self.assertEqual(len(pages), 16)
        for page in pages.values():
            for label in page.labels:
                self.assertNotRegex(label[2], r"[\u00b2\u00b3\u00b9\u2070-\u209f]")


if __name__ == "__main__":
    unittest.main()
