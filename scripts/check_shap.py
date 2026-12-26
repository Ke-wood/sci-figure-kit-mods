"""Template smoke tests for explicit output selection and held-out rows."""
from pathlib import Path
import json
import subprocess
import sys
import tempfile
import numpy as np
import pandas as pd

script = Path(__file__).resolve().parents[1]/"mods/shap/templates/shap_explain.py"
with tempfile.TemporaryDirectory() as td:
    d=Path(td)
    X=np.random.default_rng(1).normal(size=(90,4))
    df=pd.DataFrame(X, columns=list("abcd"))
    df["y"]=np.choose(np.arange(90)%3, ["red","green","blue"])
    data=d/"input.csv"
    df.to_csv(data,index=False)
    cmd=[sys.executable,str(script),"--data",str(data),"--out",str(d),"--holdout","0.2"]
    bad=subprocess.run(cmd,capture_output=True)
    assert bad.returncode and b"--class-label" in bad.stderr
    for args in [["--class-label","red"],["--task","regression"]]:
        if args[1]=="regression":
            df["y"]=np.arange(90)%3
            df.to_csv(data,index=False)
        subprocess.run(cmd+args,check=True)
        info=json.loads((d/"stats.json").read_text("utf8"))
        assert not set(info["train_rows"]) & set(info["explained_rows"])
        assert info["scope"]=="holdout" and len(info["explained_rows"])==18
        assert info["class_label"]==("red" if args[1]=="red" else None)
        assert info["max_additivity_error"] < 1e-5
        assert "<text" in (d/"shap_bar.svg").read_text("utf8")
        print(info["task"],info["class_label"],info["max_additivity_error"])
