"""Usage: python scripts/check_growth.py python ../core/scripts/run_r.py"""
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

script = Path(__file__).resolve().parents[1] / "mods/growthcurver/templates/growth_curve.R"
with tempfile.TemporaryDirectory() as tmp:
    d = Path(tmp)
    data = d / "test.csv"
    args = (sys.argv[1:] or ["Rscript"]) + [str(script), "--data", str(data), "--out", tmp]
    for model in ("logistic", "gompertz"):
        with data.open("w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["time","od","sample"])
            for sample, k in [("a", 2), ("b", 3)]:
                for t in range(41):
                    z = math.exp(-.24 * (t-12))
                    y = k/(1+z) if model == "logistic" else k*math.exp(-z)
                    w.writerow([t,y+1e-6*math.sin(t),sample])
        cmd = args if model == "logistic" else args+["--model", model]
        subprocess.run(cmd,check=True)
        stats = json.loads((d/"stats.json").read_text("utf8"))
        assert stats["input_sha256"] == hashlib.sha256(data.read_bytes()).hexdigest()
        assert stats["model"] == model and stats["failed_samples"] == 0
        assert len(stats["params"]) == 2
        for row, k in zip(stats["params"], [2,3]):
            assert row["converged"] and row["model"] == model
            assert abs(row["r"] - .24) < .001 and abs(row["k"] - k) < .001
            assert row["sigma"] < .001
    assert subprocess.run(args+["--model","unknown"],capture_output=True).returncode != 0
    data.write_text("time,od\n0,1\n1,1\n2,1\n3,1\n")
    assert subprocess.run(args,capture_output=True).returncode != 0
    assert json.loads((d/"stats.json").read_text("utf8"))["failed_samples"] == 1
print("Growth models, parameter recovery, invalid model and failed fits OK")
