"""Run with the figkit interpreter and pass the Rscript executable as argument."""
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SCI = ROOT/"mods/sci-figure"
R = [sys.argv[1] if len(sys.argv)>1 else "Rscript", "--vanilla"]
PAIRED = [[sys.executable, SCI/"templates/paired_effect.py"],
          R+[ROOT/"mods/ggpubfigs/templates/paired-effect.R"]]
GROUP = [sys.executable, SCI/"templates/group_effects.py"]
groups = SCI/"examples/groups.csv"
pairs = SCI/"examples/pairs.csv"


def reject(command):
    result = subprocess.run(command,capture_output=True)
    assert result.returncode != 0, command


def check(tmp):
    ref = subprocess.check_output(R+[ROOT/"scripts/reference_groups.R", groups],text=True)
    rows = iter(ref.strip().splitlines())
    for mode in ([], ["--equal-var"]):
        out = tmp/("pooled" if mode else "welch")
        subprocess.run(GROUP+[groups,out]+mode,check=True)
        stats = json.loads((out/"stats.json").read_text("utf8"))
        assert [g["n"] for g in stats["groups"]] == [6,5,7]
        for obj, keys in [(stats, ["F","p","df1","df2"])] + [
                (pair, ["difference","low","high","p_adjusted"]) for pair in stats["pairs"]]:
            expected = np.fromstring(next(rows),sep=" ")
            assert len(expected) == len(keys)
            for key, value in zip(keys, expected):
                # R qtukey and SciPy's inverse studentized range use different
                # numerical solvers. Limit endpoint tolerance to 1e-7 response units.
                tol = 1e-7 if key in ("low","high") else 1e-8 if key=="p_adjusted" else 1e-12
                np.testing.assert_allclose(obj[key], value, rtol=1e-12, atol=tol)
        assert all((out/("groups."+ext)).stat().st_size>1000 for ext in ["pdf","svg","png"])
        reject(GROUP+[groups,out])
    assert next(rows,None) is None
    out = tmp/"pair"
    for cmd in PAIRED:
        subprocess.run(cmd+[pairs,out],check=True)
        original = {p:p.read_bytes() for p in out.iterdir()}
        reject(cmd+[pairs,out])
        assert all(p.read_bytes()==raw for p,raw in original.items())
    stats = json.loads((out/"stats.json").read_text("utf8"))
    with (out/"paired-effect-stats.csv").open(encoding="utf-8-sig") as fh:
        ref = next(csv.DictReader(fh))
    for key in ("n","mean_difference","ci_lower","ci_upper","p_value","t_statistic","df"):
        np.testing.assert_allclose(stats[key],float(ref[key]),rtol=1e-12)
    bad = tmp/"bad.csv"
    for commands, header, cases in [
        (PAIRED,"id,before,after",["a,1,2\na,3,5","a,1,2\nb,2,3","a,1,2\nb,3,NaN"]),
        ([GROUP],"group,value",["A,1\nA,2\nB,2","A,1\nA,2\nB,3\nB,inf","A,1\nA,1\nB,1\nB,3"])
    ]:
        for case in cases:
            bad.write_text(header+"\n"+case+"\n",encoding="utf8")
            for cmd in commands:
                reject(cmd+[bad,tmp/"invalid"])
                assert not (tmp/"invalid").exists()


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        check(Path(tmp))
    print("OK: R and Python agree, invalid inputs rejected, existing outputs preserved")
