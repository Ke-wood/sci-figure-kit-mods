"""Check contrast-region counts, masks, directions and missing tests."""

from pathlib import Path
import runpy
import unittest


STATS = (
    Path(__file__).resolve().parents[1]
    / "mods/sci-figure/templates/contrast_sets_stats.py"
)
ANALYZE = runpy.run_path(str(STATS))["analyze"]
NAMES = ["A", "B", "C"]
TOP = 10
FOCUS = "EDGE_PASS"
MASK = "110"
MISSING = [None, None, None, None, "all_zero"]


def stat(log2fc, q):
    return [log2fc, q, log2fc - 1, log2fc + 1, "tested"]


def feature(name, *values):
    cells = [MISSING if value is None else stat(*value) for value in values]
    return [name, *cells]


ROWS = [
    feature("UP_AB", (2, 0.01), (2, 0.01), (0.2, 0.01)),
    feature("DOWN_AB", (-2, 0.01), (-2, 0.01), (-0.2, 0.01)),
    feature("UP_ABC", (2, 0.01), (2, 0.01), (2, 0.01)),
    feature("DOWN_ABC", (-2, 0.01), (-2, 0.01), (-2, 0.01)),
    feature("MIX_AB", (2, 0.01), (-2, 0.01), (0.2, 0.01)),
    feature("EDGE_PASS", (1, 0.049), (-1, 0.049), (2, 0.05)),
    feature("EDGE_FAIL", (2, 0.05), (0.999, 0.01), (-0.999, 0.01)),
    feature("C_ONLY", (0.2, 0.01), (0.2, 0.01), (2, 0.01)),
    feature("UNTESTED_C", (2, 0.01), (2, 0.01), None),
    feature("UNTESTED_A", None, (2, 0.01), (2, 0.01)),
]


class ContrastSetsTests(unittest.TestCase):
    def call_analyze(self, direction, exact=True):
        return ANALYZE(NAMES, ROWS, direction, TOP, FOCUS, MASK, exact)

    def test_both_regions_boundaries_and_untested_rows(self):
        result = self.call_analyze("Both", exact=True)
        self.assertEqual(result["regions"], {"110": 4, "111": 2, "001": 1})
        self.assertEqual(result["summary"]["excluded"], 2)
        self.assertCountEqual(result["selected"],
                              ["UP_AB", "DOWN_AB", "MIX_AB", "EDGE_PASS"])
        self.assertIn("EDGE_PASS", result["selected"])
        self.assertNotIn("EDGE_FAIL", result["selected"])
        self.assertNotIn("000", result["regions"])

    def test_inexact_mask_includes_shared_three_group_region(self):
        result = self.call_analyze("Both", exact=False)
        self.assertEqual(result["regions"], {"110": 4, "111": 2, "001": 1})
        self.assertCountEqual(result["selected"], [
            "UP_AB", "DOWN_AB", "MIX_AB", "EDGE_PASS",
            "UP_ABC", "DOWN_ABC",
        ])
        self.assertNotIn("C_ONLY", result["selected"])

    def test_up_and_down_reverse_membership(self):
        up = self.call_analyze("Up")
        down = self.call_analyze("Down")
        self.assertEqual(up["regions"], {"110": 1, "111": 1, "100": 2, "001": 1})
        self.assertEqual(down["regions"], {"110": 1, "111": 1, "010": 2})
        self.assertCountEqual(up["selected"], ["UP_AB"])
        self.assertCountEqual(down["selected"], ["DOWN_AB"])
        self.assertNotIn("DOWN_AB", up["selected"])
        self.assertNotIn("UP_AB", down["selected"])


    def test_empty_and_no_ci(self):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        plot = runpy.run_path(str(STATS.with_name("contrast_sets_plot.py")))["plot"]
        cell = [0,.7,None,None,"tested"]
        result = ANALYZE(["A","B"],[["zero",cell,cell]],"Both",5)
        self.assertEqual(result["selected"],[])
        self.assertEqual(result["summary"]["missing_CI"],2)
        for view in ("effects","upset","venn","joint_heat"):
            fig = plot(result,view=view)
            fig.canvas.draw()
            if view=="effects":
                self.assertIn("unavailable",fig._supxlabel.get_text())
            if view=="venn":
                self.assertEqual(sum(t.get_text()=="0" for t in fig.axes[0].texts),3)
            plt.close(fig)

    def test_upset_limit_preserves_regions(self):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        plot = runpy.run_path(str(STATS.with_name("contrast_sets_plot.py")))["plot"]
        rows = [feature(str(k),*[(2 if k & (1<<i) else 0,.01) for i in range(8)]) for k in range(1,256)]
        result = ANALYZE(list("ABCDEFGH"),rows,"Both",12)
        fig = plot(result,view="upset")
        self.assertEqual(len(fig.axes[0].patches),15)
        self.assertEqual(len(result["regions"]),255)
        self.assertEqual(result["selected"],["255"])
        plt.close(fig)
        with self.assertRaises(ValueError):
            plot(result,view="venn")
        plt.close("all")


if __name__ == "__main__":
    unittest.main()
