"""Check paired, batch and continuous adjustment against independent linear algebra."""
from pathlib import Path
import runpy
import numpy as np
from fixture_multigroup import sample

module = runpy.run_path(str(Path(__file__).resolve().parents[1]/"mods/sci-figure/templates/expression_stats.py"))
h,rows,meta = sample()
records = {r[0]:dict(zip(meta[0],r)) for r in meta[1:]}
aligned = [records[s] for s in h[1:]]
design = dict(samples=[[r["Sample"],r["Group"]] for r in aligned],
              weights=dict(Control=-1.,Low=.5,High=.5),
              adjust={k:[r[k] for r in aligned] for k in ("Subject","Batch","AgeScore")})
for bad in [dict(Batch=[r["Group"] for r in aligned]),dict(Subject=["P1"]*17+["P2"]),
            dict(AgeScore=[0.]*18),dict(Batch=[""]*18),dict(AgeScore=["nan"]*18),
            dict(AgeScore=list(range(18)),Duplicate=list(range(18)))]:
    with np.testing.assert_raises(ValueError):
        module["model"](h,dict(design,adjust=bad))
log = np.log2(1+np.array([r[1:] for r in rows[:-2]],float))
# Independently parameterized design: intercept and Control reference.
x = np.array([[1,r["Group"]=="Low",r["Group"]=="High",
               *[r["Subject"]=="P"+str(i) for i in range(2,7)],
               r["Batch"]=="B2",float(r["AgeScore"])] for r in aligned],float)
assert np.linalg.matrix_rank(x)==10
for engine in ("limma_log","edger","limma","deseq2"):
    data = [[r[0],*v] for r,v in zip(rows,log)] if engine=="limma_log" else rows
    result = module["analyze"](engine,h,data,design=design)
    assert result["summary"]["residual_df"]==8
    assert len(result["model"]["contrast"])==10
    assert all(t["log2FC"]>0 for t in result["items"][:25])
    if engine=="limma_log":
        beta = np.linalg.lstsq(x,log.T,rcond=None)[0]
        np.testing.assert_allclose([t["log2FC"] for t in result["items"]],.5*(beta[1]+beta[2]),atol=1e-10)
    print(engine,result["summary"]["adjusted_for"],"OK",flush=True)
