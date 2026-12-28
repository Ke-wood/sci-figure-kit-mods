"""Guard invalid designs and missing observations without a commercial runtime."""
import runpy
from pathlib import Path
import numpy as np

folder = Path(__file__).resolve().parents[1]/"mods/sci-figure/templates"
analyze = runpy.run_path(str(folder/"design_stats.py"))["analyze"]


def reject(method,rows):
    try:
        analyze(method,rows)
    except ValueError:
        return
    raise AssertionError(method)


if __name__=="__main__":
    y = np.random.default_rng(751).normal(size=(20,4))
    y += 3*y[:,:1].copy()
    rows = [[str(j),v,str(i)] for i,r in enumerate(y) for j,v in enumerate(r)]
    reject("rm",rows[1:])
    reject("rm",rows+rows[:1])
    reject("mixed",rows+rows[:1])
    reject("mixed",[[a,0,b] for a,v,b in rows])
    reject("two_post",[[a,b,v] for a,v,b in rows])
    full = analyze("mixed",rows)
    np.testing.assert_allclose([g["mean"] for g in full["groups"]],y.mean(axis=0),atol=1e-7)
    partial = analyze("mixed",rows[:-1])
    assert partial["subjects"][-1][-1] is None and partial["missing"]==1
    assert partial["groups"][-1]["n"]==19
    assert all(g["low"]<g["mean"]<g["high"] for g in partial["groups"])
    assert all(p["p"]<=p["p_holm"]<=1 for p in partial["pairs"])
    print("OK missing, duplicates, invalid designs, means, intervals and Holm")
