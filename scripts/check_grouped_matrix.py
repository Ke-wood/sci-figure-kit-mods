"""Check metadata isolation, Hotelling geometry and clustered annotations."""
from pathlib import Path
import runpy

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import f

root = Path(__file__).resolve().parents[1]/"mods/sci-figure/templates"
stats = runpy.run_path(str(root/"matrix_stats.py"))
analyze = stats["analyze"]
plot = runpy.run_path(str(root/"matrix_plot.py"))["plot"]


def check():
    x = np.random.default_rng(6).normal(size=(16,5))
    rows = [[str(i),"AB"[i%2],*map(str,v)] for i,v in enumerate(x)]
    headers = ["Sample","Group",*"abcde"]
    for method,key in (("pca","scores"),("cluster","row_order")):
        result = analyze(method,headers,rows,grouped=True)
        plain = analyze(method,headers[:1]+headers[2:],[r[:1]+r[2:] for r in rows])
        np.testing.assert_allclose(result[key],plain[key])
        fig = plot(result,colors={"B":"#AABBCC"})
        fig.canvas.draw()
        assert fig.group_palette["B"]=="#AABBCC"
        if method=="cluster":
            strip = fig.axes[4].images[0]
            np.testing.assert_equal(np.asarray(strip.get_array())[:,0],np.array(result[key])%2)
            assert strip.cmap.colors[1]=="#AABBCC"
            continue
        assert len(fig.axes[0].patches)==2
        for i,g in enumerate(result["ellipses"]):
            data = np.asarray(result[key])[i::2,:2]
            np.testing.assert_allclose([g["pc1"],g["pc2"]],data.mean(axis=0))
            for angle,radius in [(g["angle"],g["radius1"]),(g["angle"]+90,g["radius2"])]:
                a = np.deg2rad(angle)
                delta = radius*np.array([np.cos(a),np.sin(a)])
                t2 = 8*delta@np.linalg.solve(np.cov(data.T),delta)
                np.testing.assert_allclose(f.cdf(t2*6/14,2,6),.95)
        assert not plot(result,view="score_points").axes[0].patches
        for source in (plain,result):
            ax = plot(source,view="biplot").axes[0]
            assert set(headers[2:]) <= {t.get_text() for t in ax.texts}
    skipped = stats["group_regions"]([[i,i] for i in range(5)],list("AABBB"))
    assert [s["status"] for s in skipped]==["n < 3","Singular covariance"]
    for groups in ([""]*16,list(map(str,range(16)))):
        bad = [[r[0],g,*r[2:]] for r,g in zip(rows,groups)]
        with np.testing.assert_raises(ValueError):
            analyze("pca",headers,bad,grouped=True)
    plt.close("all")
    print("Grouped matrix checks passed")


if __name__=="__main__":
    check()
