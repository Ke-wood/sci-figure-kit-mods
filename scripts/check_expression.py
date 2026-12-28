"""Exercise actual Bioconductor packages with deterministic synthetic counts."""
import math
from pathlib import Path
import runpy
from fixture_expression import sample

base = Path(__file__).resolve().parents[1]/"mods/sci-figure/templates"
analyze = runpy.run_path(str(base/"expression_stats.py"))["analyze"]
headers,rows = sample()
for method in ("edger","limma","deseq2","limma_log"):
    data = rows if method!="limma_log" else [[r[0],*[str(math.log2(int(x)+1)) for x in r[1:]]] for r in rows[:-2]]
    result = analyze(method,headers,data)
    print(method,result["summary"],flush=True)
    from scipy.stats import false_discovery_control
    import numpy as np
    tested = [v for v in result["items"] if v["status"]=="tested"]
    np.testing.assert_allclose(false_discovery_control([v["p"] for v in tested]),
                               [v["q"] for v in tested],rtol=1e-8)
    import matplotlib
    matplotlib.use("Agg")
    fig = runpy.run_path(str(base/"evidence_plot.py"))["plot"](result)
    fig.canvas.draw()
    assert result["summary"]["engine"] in fig._suptitle.get_text()
    items = result["items"]
    assert len(items)==len(data)
    assert sum(v["direction"]=="Up" for v in items[:30])>=20
    assert sum(v["direction"]=="Down" for v in items[30:60])>=20
    if method!="limma_log":
        assert all(v["status"]=="all_zero" and v["q"] is None for v in items[-2:])
    for v in items:
        if v["status"]!="tested":
            continue
        assert 0<=v["p"]<=v["q"]+1e-12 and v["q"]<=1
        if method=="edger":
            assert v["SE"] is None
        else:
            assert v["lower95"]<=v["log2FC"]<=v["upper95"]
