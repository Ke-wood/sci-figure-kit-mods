"""Offline synthetic checks. Pass python and the core run_r.py as arguments."""
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import numpy as np
import pandas as pd

base = Path(__file__).resolve().parents[1]/"mods"


def call(mid, script, out, *args, fail=False):
    cmd = (sys.argv[1:] or ["Rscript"]) + [str(base/mid/"templates"/(script+".R")),
                                          "--out", str(out), *map(str,args)]
    p = subprocess.run(cmd,capture_output=True,timeout=240)
    if fail:
        assert p.returncode != 0
    else:
        assert p.returncode == 0, p.stderr.decode(errors="replace")[-1500:]


with tempfile.TemporaryDirectory() as tmp:
    d = Path(tmp)
    x = np.geomspace(.01,100,40)
    pd.DataFrame(dict(conc=x,resp=100/(1+x/3)+np.sin(np.arange(len(x)))*.1)).to_csv(d/"curve.csv",index=False)
    call("drc","dose_response",d/"curve","--data",d/"curve.csv","--unit","a.u.")
    ed = pd.read_csv(d/"curve/ed50.csv")
    assert list(ed.level.str.split(":").str[-1]) == ["10","50","90"]
    assert abs(ed.Estimate.iloc[1]-3)<.01
    assert pd.read_csv(d/"curve/params.csv").term.is_unique
    assert (d/"curve/dose_response.pdf").read_bytes().startswith(b"%PDF")
    assert json.loads((d/"curve/stats.json").read_text())["input_sha256"] == hashlib.sha256((d/"curve.csv").read_bytes()).hexdigest()
    call("drc","dose_response",d/"studio","--data",d/"curve.csv","--studio")
    curve = pd.read_csv(d/"studio/curve.csv")
    assert len(curve)==150 and (curve.lower <= curve["mean"]).all() and (curve["mean"] <= curve.upper).all()
    assert np.max(np.abs(curve["mean"] - 100/(1+curve.x/3))) < .1
    pd.testing.assert_frame_equal(ed,pd.read_csv(d/"studio/ed50.csv"))
    print("drc OK", ed.Estimate.iloc[1],flush=True)
    pd.DataFrame(dict(species=[f"item{i}" for i in range(18)],
                      Conc=np.exp(np.random.default_rng(1).normal(size=18)))).to_csv(d/"rank.csv",index=False)
    call("ssdtools","ssd_hc5",d/"invalid","--data",d/"rank.csv","--af","0",fail=True)
    for mid,script,args,file in [("ssdtools","ssd_hc5",["--data",d/"rank.csv","--unit","a.u."],"stats.json"),
                                 ("rms","nomogram",["--demo","--boot","30"],"calibration.csv")]:
        for i in ("one","two"):
            call(mid,script,d/mid/i,*args,"--seed",37)
        a = (d/mid/"one"/file).read_bytes()
        b = (d/mid/"two"/file).read_bytes()
        assert a == b and len(a)>50, mid
        if mid == "ssdtools":
            meta=json.loads(a)
            assert meta["unit"]=="a.u." and meta["seed"]==37 and abs(meta["hc5"]/10-meta["pnec"])<1e-9
            assert meta["input_sha256"] == hashlib.sha256((d/"rank.csv").read_bytes()).hexdigest()
        print(mid,"seeded repeats OK",flush=True)
