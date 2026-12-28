"""Publication artist checks independent of Qt and commercial applications."""
from pathlib import Path
from tempfile import TemporaryDirectory
import runpy
import numpy as np
from matplotlib.container import ErrorbarContainer

ROOT = Path(__file__).resolve().parents[1]/"mods/sci-figure/templates"
plot = runpy.run_path(str(ROOT/"design_plot.py"))["plot"]
analyze = runpy.run_path(str(ROOT/"design_stats.py"))["analyze"]


def check():
    rng = np.random.default_rng(89)
    y = rng.normal(size=(18,4))+rng.normal(0,3,(18,1))
    matched = [[str(j),float(v),str(i)] for i,row in enumerate(y) for j,v in enumerate(row)]
    grouped = [[str(i),str(j),str(k),float(rng.normal()+i*j-k)]
               for i,j,k in np.ndindex(2,2,2) for _ in range(4)]
    with TemporaryDirectory() as tmp:
        for method,rows in [("rm",matched),("mixed",matched[:1]+matched[2:]),
                            ("three",grouped),("two_post",[[a,b,v] for a,b,c,v in grouped])]:
            result = analyze(method,rows)
            for theme in ("color","muted","mono"):
                fig = plot(result,theme,{"0":"#123456"})
                assert fig.design_colors["0"]=="#123456"
                widths = []
                for ax in fig.axes:
                    bars = [b for b in ax.containers if isinstance(b,ErrorbarContainer)]
                    xs = []
                    for bar in bars:
                        seg = bar.lines[2][0].get_segments()[0]
                        widths.append(seg[1,1]-seg[0,1])
                        xs.append(seg[0,0])
                    assert len(set(xs))==len(xs)
                assert min(widths)>0 and len(widths)==len(result["groups"])
                if method=="mixed":
                    assert any(np.isnan(line.get_ydata()).any() for line in fig.axes[0].lines)
                fig.savefig(Path(tmp)/"plot.svg")
                fig.clear()
            print(method,"OK",flush=True)


if __name__=="__main__":
    check()
