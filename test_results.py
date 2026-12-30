"""Offline checks for the release, data boundaries and negative cases."""

import json, re, unittest, tempfile
from fetch import ROOT, INDEX, verify
from reproduce import compare
from build_page import results
import numpy as np

evidence = json.loads((ROOT / "docs/evidence.json").read_text())


class TestRelease(unittest.TestCase):
    def test_integer_signatures(self):
        from counts import labels_for, EARLY, EXPERIENCED, LINEAGE

        values = {k: np.ones(4, dtype=np.int32) for k in LINEAGE}
        counts = np.array([[1, 2, 3, 0], [1, 1, 0, 0], [0, 0, 2, 0], [1, 1, 0, 0]])
        other = np.array([[3, 0, 1, 2], [0, 0, 9, 0], [0, 1, 0, 1], [0, 0, 1, 1]])
        values.update(dict(zip(EARLY, counts.T)))
        values.update(dict(zip(EXPERIENCED, other.T)))
        states = labels_for("CD8", values, np.array([9231, 550, 740, 105601]), "CD7")
        np.testing.assert_array_equal(states, [-1, 0, 1, -1])

    def test_render(self):
        html = (ROOT / "docs/index.html").read_text(encoding="utf8")
        self.assertNotIn("@@", html)
        for k in re.findall(r'href="#([^"]+)"', html):
            self.assertIn('id="' + k + '"', html)
        for field in results()[0].values():
            self.assertIn(field, html)
        for k in [
            "estimates.csv",
            "evidence.json",
            "METHODS.md",
            "README.md",
            "inputs.json",
        ]:
            self.assertIn(k, html)

    def test_change_detection(self):
        with self.assertRaises(ValueError):
            compare({"mean": 0.5}, {"mean": 0.4})
        with self.assertRaisesRegex(ValueError, "results.n"):
            compare({"n": 17}, {"n": 18})
        with tempfile.TemporaryDirectory() as directory:
            f = ROOT.__class__(directory) / "example"
            f.write_bytes(b"short")
            with self.assertRaises(ValueError):
                verify(f, {"bytes": 5, "sha256": "0" * 64})

    def test_overlap_gates(self):
        from model import calculate_cell_rows

        state = np.repeat([0, 1], 20)
        x = np.ones(40, dtype=int)
        ok = lambda a, b: calculate_cell_rows(state, a, b, x * 500, x * 30, x > 0)
        self.assertIsNotNone(ok(x, x))
        self.assertIsNone(ok(x * 0, x))
        self.assertIsNone(ok(state + 1, x))
        self.assertIsNone(ok(x, np.tile([1] * 4 + [0] * 16, 2)))

    def test_model(self):
        from model import estimate

        state = np.tile([0.0, 1.0], 20)
        depth = np.repeat(np.arange(20), 2)
        self.assertAlmostEqual(estimate(state, depth, depth, 3 - 2 * state), -1.0)
        self.assertIsNone(estimate(state, state, depth, state))

    def test_joint(self):
        from scipy.stats import t

        raw = json.loads((ROOT / "coefficients.json").read_text())
        groups = [
            [x["adjusted"] for x in raw[k]["rows"]] for k in ("GSE314416", "Mule")
        ]
        z = evidence["joint"]["adjusted"]
        v = [len(x) * np.var(x, ddof=1) / 36**2 for x in groups]
        df = sum(v) ** 2 / (v[0] ** 2 / 16 + v[1] ** 2 / 18)
        interval = t.interval(
            0.95, df, loc=np.mean(sum(groups, [])), scale=np.sqrt(sum(v))
        )
        np.testing.assert_allclose(interval, [z["low"], z["high"]], rtol=1e-8)
        self.assertEqual(z["negative"], 36)
        self.assertLess(z["high"], -0.3)

    def test_third(self):
        d = evidence["Stephenson"]["adjusted"]
        self.assertEqual((d["negative"], d["n"], d["belowMargin"]), (19, 21, 10))
        self.assertLess(d["low"], -0.3)
        self.assertGreater(d["high"], -0.3)
        self.assertEqual(evidence["matched"]["moreNegative"], 14)
        self.assertEqual(evidence["decision"]["third"], "inconclusive")
