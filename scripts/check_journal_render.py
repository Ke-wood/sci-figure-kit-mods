"""Check that styling preserves chart values and user overrides."""
import json
from pathlib import Path
import runpy
import unittest
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

root = Path(__file__).resolve().parents[1]/"mods/sci-figure/templates"
profiles = json.loads((root/"journal_profiles.json").read_text("utf8"))
arrange = runpy.run_path(str(root/"journal_render.py"))["arrange"]


class Journal(unittest.TestCase):
    def tearDown(self):
        plt.close("all")

    def test_layout(self):
        fig,ax = plt.subplots(figsize=(3.5,4),layout="constrained")
        line, = ax.plot(range(4),[1,2,1,4],color="#0072B2",label="Signal")
        ax.set_xticks(range(4),["Extended label "+str(i) for i in range(4)])
        ax.legend()
        arrange(fig,dict(smart=True,legend="right"),profiles["nature"],{})
        fig.canvas.draw()
        self.assertTrue(ax.get_xticklabels()[0].get_rotation()>0)
        self.assertGreater(ax.get_legend().get_window_extent().xmin,ax.bbox.xmax)
        self.assertEqual(matplotlib.colors.to_hex(line.get_color()),profiles["nature"]["palette"][0].lower())
        np.testing.assert_equal(line.get_ydata(),[1,2,1,4])

    def test_stacking(self):
        fig,ax = plt.subplots()
        ax.set_ylim(0,1)
        for i in range(2):
            ax.plot([.1,.7],[.8,.8],gid=f"sig-bracket-{i}",color="#0072B2")
            ax.text(.4,.81,"p < .01",gid=f"sig-label-{i}")
        arrange(fig,dict(smart=True,legend="auto"),profiles["cell"],dict(colors={"A":"#0072B2"}))
        fig.canvas.draw()
        a,b = ax.texts
        self.assertFalse(a.get_window_extent().overlaps(b.get_window_extent()))
        self.assertAlmostEqual(b.get_position()[1]-ax.lines[1].get_ydata()[0],.01)
        self.assertEqual(matplotlib.colors.to_hex(ax.lines[0].get_color()),"#0072b2")


if __name__=="__main__":
    unittest.main()
