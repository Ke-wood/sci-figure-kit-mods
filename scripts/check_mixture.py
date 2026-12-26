"""Analytic references plus a full CSV fit. Run in the figkit environment."""
import math
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd

script = Path(__file__).resolve().parents[1] / "mods/mixture-tox/templates/mixture_ca_ia.py"
m = runpy.run_path(str(script))
params = {"A": (0., 1., 1., 1.), "B": (0., 1., 4., 1.)}
for f in [0, .1, .5, .9, 1]:
    fractions = {"A": f, "B": 1 - f}
    a, b = f, (1 - f) / 4
    for effect in [.1, .5, .9]:
        # (1+aC)(1+bC) = 1/(1-effect)
        odds = effect / (1 - effect)
        ia = 2 * odds / (a + b + math.sqrt((a + b)**2 + 4*a*b*odds))
        ca = odds / (a+b)
        np.testing.assert_allclose(m["ia_ec"](effect, params, fractions), ia)
        np.testing.assert_allclose(m["ca_curve"](params, fractions, [effect]), [ca])
    print(f, m["ia_ec"](.5, params, fractions))
for p in [(0.2, 0.8, 1., 1.), (0.6, 0.8, 1., 1.)]:
    np.testing.assert_allclose(m["ia_ec"](.5, {"A": p}, {"A": 1., "B": 0.}),
                               m["ecx"](p, .5), equal_nan=True)
with tempfile.TemporaryDirectory() as tmp:
    d = Path(tmp)
    x = np.geomspace(.001, 1000, 60)
    pd.DataFrame([(n, c, 1 / (1+c/k)) for n, k in [("A",1),("B",4)] for c in x],
                 columns=["compound","conc","response"]).to_csv(d/"s.csv",index=False)
    for rows in ["A,0.5\nx,B,0.5", "A,-0.1\nx,B,1.1", "A,0.8", "A,0.5\nx,A,0.5"]:
        (d/"m.csv").write_text("mixture,compound,fraction\nx,"+rows)
        r = subprocess.run([sys.executable,str(script),"--singles","s.csv","--mixtures",
                            "m.csv","--out","out"],cwd=d,capture_output=True)
        if rows.startswith("A,0.5\nx,B"):
            assert r.returncode == 0, r.stderr
            row = pd.read_csv(d/"out/ec50.csv").iloc[0]
            np.testing.assert_allclose([row.ca_ec50,row.ia_ec50],[1.6, math.sqrt(41)-5],rtol=.001)
        else:
            assert r.returncode != 0
print("CA and IA references and CSV tests OK")
