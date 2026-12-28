"""Verify actual contrast coefficients, signs, precision and adjustment."""
from pathlib import Path
import runpy
import numpy as np
from scipy.stats import false_discovery_control
from fixture_multigroup import sample

analyze = runpy.run_path(str(Path(__file__).resolve().parents[1]/"mods/sci-figure/templates/expression_stats.py"))["analyze"]
h,rows,meta = sample()
lookup = {r[0]:r[1:] for r in meta[1:]}
samples = [[s,lookup[s][0]] for s in h[1:]]
weights = dict(Control=-1.,Low=.5,High=.5)
design = dict(samples=samples,weights=weights)
for engine in ("edger","limma","limma_log","deseq2"):
    log = np.log2(1+np.array([r[1:] for r in rows[:-2]],float))
    data = [[r[0],*v] for r,v in zip(rows,log)] if engine=="limma_log" else rows
    a = analyze(engine,h,data,design=design)
    reverse = dict(design,weights={k:-v for k,v in weights.items()})
    b = analyze(engine,h,data,design=reverse)
    valid = [i for i,t in enumerate(a["items"]) if t["status"]=="tested"]
    def column(result,key):
        return np.array([result["items"][i][key] for i in valid])
    np.testing.assert_allclose(column(a,"log2FC"),-column(b,"log2FC"),atol=1e-7)
    np.testing.assert_allclose(column(a,"p"),column(b,"p"),atol=1e-7)
    np.testing.assert_allclose(column(a,"q"),false_discovery_control(column(a,"p")),atol=1e-10)
    assert len(valid)>50 and sum(v["direction"]=="Up" for v in a["items"][:25])>=15
    if engine=="limma_log":
        expected = sum(w*log[:,[g==name for _,g in samples]].mean(axis=1) for name,w in weights.items())
        np.testing.assert_allclose(column(a,"log2FC"),expected[valid],atol=1e-10)
    print(engine,len(valid),"OK",flush=True)
