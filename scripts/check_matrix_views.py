"""Run with the scientific Python interpreter, independent of Figure Studio."""
import json
from pathlib import Path
import runpy
import tempfile
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

folder = Path(__file__).resolve().parents[1]/"mods/sci-figure/templates"
analyze = runpy.run_path(str(folder/"matrix_stats.py"))["analyze"]
plot = runpy.run_path(str(folder/"matrix_plot.py"))["plot"]


def check(root):
    x = np.random.default_rng(41).normal(size=(16,5))
    x[:,1] = -.75*x[:,0]+.3*x[:,1]
    headers = ["ID","Alpha","Beta","Gamma","Delta","Epsilon"]
    rows = [[f"S{i+1:02}",*r] for i,r in enumerate(x)]
    for key,views in (("pearson",["matrix","coefficients"]),("spearman",["matrix"]),
                      ("cluster",["original"]),("pca",["scores","loadings","scree"])):
        result = analyze(key,headers,rows)
        frozen = json.dumps(result,allow_nan=False)
        if key=="cluster":
            assert len(result["support"])==4 and result["support"][-1] is None
        if key=="spearman":
            assert all(0<p["p_perm"]<=p["q_perm"]<=1 for p in result["pairs"])
        if key=="pca":
            assert result["valid_boot"]==1000
        for view in views:
            fig = plot(result,view=view)
            fig.canvas.draw()
            if key=="cluster":
                hm,bar,col,row = fig.axes
                np.testing.assert_allclose(hm.bbox.intervalx,col.bbox.intervalx,atol=1)
                np.testing.assert_allclose(hm.bbox.intervaly,row.bbox.intervaly,atol=1)
            fig.savefig(root/(key+"-"+view+".png"),dpi=110)
            plt.close(fig)
        assert frozen==json.dumps(result,allow_nan=False)
        print(key,"OK")
    for r in (rows[:3],rows+[rows[0]],[[s,a,a,a,a,a] for s,a,*_ in rows],
              [[s,0,*v[1:]] for s,*v in rows],[[s,None,*v[1:]] for s,*v in rows]):
        try:
            analyze("pca",headers,r)
        except ValueError:
            continue
        raise AssertionError("invalid input accepted")


if __name__=="__main__":
    with tempfile.TemporaryDirectory() as tmp:
        check(Path(tmp))
