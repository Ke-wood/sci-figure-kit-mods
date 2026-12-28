"""Check edge cases and render plots without desktop, Prism or SPSS."""
from pathlib import Path
import json
import runpy
from tempfile import TemporaryDirectory
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

base = Path(__file__).resolve().parents[1]/"mods/sci-figure/templates"
analyze = runpy.run_path(str(base/"evidence_stats.py"))["analyze"]
plot = runpy.run_path(str(base/"evidence_plot.py"))["plot"]


def reject(*args):
    try:
        analyze(*args)
    except ValueError:
        return
    raise AssertionError(args)


if __name__=="__main__":
    vh = ["ID","log2FoldChange","pvalue","lfcSE"]
    v = analyze("volcano",vh,[["x",1.2,0,.2],["y",-2,.45,""]])
    assert v["items"][1]["lower95"] is None and v["items"][0]["q"]==0
    reject("volcano",vh,[["x",1,1.1,.5]])
    fh = ["Study","Effect","SE"]
    f = analyze("forest",fh,[["a",.1,.2],["b",.1,.4]])
    assert f["summary"]["tau2"]==f["summary"]["I2"]==0
    reject("forest",fh,[["a",.1,0],["b",.1,.4]])
    eh = ["ID","GeneRatio","BgRatio"]
    e = analyze("enrich",eh,[["a","0/10","3/100"],["b","7/10","20/100"]])
    assert e["items"][0]["p"]==1
    reject("enrich",eh,[["x","1/10","99/100"]])
    reject("enrich",eh,[["x","1/10","10/100"],["y","2/12","10/100"]])
    with TemporaryDirectory() as tmp:
        for result,view in ((v,"plain"),(f,"fixed"),(e,"bars")):
            frozen = json.dumps(result,allow_nan=False)
            for variant in ("original",view):
                fig = plot(result,view=variant)
                fig.savefig(Path(tmp)/"figure.svg")
                plt.close(fig)
            assert frozen==json.dumps(result)
    print("OK missing SE, zero q, homogeneous effects, ratios, counts, six views")
