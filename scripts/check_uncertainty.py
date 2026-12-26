"""Check actual rendered artists, interval endpoints and vector captions."""
from pathlib import Path
import os
import runpy
import tempfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import statsmodels.api as sm

templates = Path(__file__).resolve().parents[1] / "mods/sci-figure/templates"


def render(name, data):
    Path("data.csv").write_text(data, encoding="utf8")
    ctx = runpy.run_path(str(templates / (name + ".py")))
    plt.close(ctx["fig"])
    return ctx["ax"], Path("out.svg").read_text(encoding="utf8")


def check():
    ax, svg = render("bar-with-points", "group,value\nA,1\nA,3\nB,4\n")
    assert "SEM" in svg and "n=1 无法估计误差" in svg and "n=2" in svg
    np.testing.assert_allclose(ax.containers[1].lines[2][0].get_segments(), [[[0,1],[0,3]]])
    ax, svg = render("bar-with-points", "group,value\nA,1\nB,4\n")
    assert len(ax.containers) == 1 and "SEM" not in svg
    data = "x,y,group\n0,1,A\n1,4,A\n2,4,A\n3,6,A\n1,2,B\n1,4,B\n1,5,B\n0,1,C\n1,2,C\n2,3,C\n0,1,D\n"
    ax, svg = render("scatter-groups", data)
    assert "均值逐点 95% CI" in svg and "残差近零" in svg and svg.count("仅原始点") == 2
    assert len(ax.lines) == 2
    curve = ax.collections[0].get_paths()[0].vertices
    x = ax.lines[0].get_xdata()
    model = sm.OLS([1,4,4,6], sm.add_constant(np.arange(4))).fit()
    ci = model.get_prediction(sm.add_constant(x)).conf_int()
    for value, bounds in zip(x, ci):
        y = curve[curve[:, 0] == value, 1]
        np.testing.assert_allclose([y.min(), y.max()], bounds, atol=1e-10)
    for bad in ["A,", "A,inf", ",1"]:
        try:
            render("bar-with-points", "group,value\n" + bad)
        except ValueError:
            continue
        raise AssertionError(bad)


if __name__ == "__main__":
    cwd = Path.cwd()
    with tempfile.TemporaryDirectory() as tmp:
        try:
            os.chdir(tmp)
            check()
        finally:
            os.chdir(cwd)
    print("SEM, singletons, missing values, pointwise OLS intervals and SVG labels OK")
