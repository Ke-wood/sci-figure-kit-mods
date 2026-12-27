"""Offline integration checks for the five locally authored adapters."""
import json
import hashlib
from pathlib import Path
import runpy
import sys
import tempfile
from unittest.mock import patch

import numpy as np
import pandas as pd

mods = Path(__file__).resolve().parents[1]/"mods"


def run(mid, name, *args):
    script = mods/mid/"templates"/(name+".py")
    main = runpy.run_path(str(script))["main"]
    with patch.object(sys, "argv", [str(script), *map(str,args)]):
        assert main() in (None,0), name


def check(root):
    def fixture(name, text):
        p = root/name
        p.write_text(text,encoding="utf8")
        return p

    def draw(path, name):
        run("sci-figure","interval_plot",path,root/name)
        assert (root/name/"intervals-001.pdf").stat().st_size>1000
        return pd.read_csv(path)

    pair = dict(sample1={"id":{"col":{"idx":0}}},sample2={"id":{"col":{"idx":1}}},
                meansDifference=2,meansDifferenceCI={"lower":1,"upper":3},pValueAdjusted={"value":.02})
    data = {"content":{"ordinaryAnovaModel":{"multipleComparisons":[pair]}}}
    run("prism","prism_analyze","--from-results",fixture("pr.json",json.dumps(data)),
        "--intervals",root/"pr.csv")
    assert draw(root/"pr.csv","prism").estimate.tolist()==[2]

    cells = "".join(f'<category text="{k}"><cell number="{v}"/></category>'
                    for k,v in [("Lower",2),("Estimate",4),("Upper",6)])
    xml = ('<output><pivotTable subType="Confidence Limits"><dimension>'
           '<category number="0.5"><dimension><category text="dose 95% confidence limits">'
           f'<dimension>{cells}</dimension></category></dimension></category></dimension>'
           '</pivotTable></output>')
    run("spss","spss_ooxml","--xml",fixture("test.xml",xml),"--lc","0.5","--intervals",root/"sp.csv")
    assert draw(root/"sp.csv","spss").estimate.tolist()==[4]

    run("network-tox","ppi_network","--edges",fixture("edges.csv",
        "node1,node2,score\nA,B,0.5\nB,A,0.9\nB,C,0.6\nD,D,1\n"),
        "--sensitivity",".8","--out",root/"net")
    net=draw(root/"net/intervals.csv","network").set_index("label")
    assert json.loads((root/"net/stats.json").read_text("utf8"))["input_sha256"] == hashlib.sha256(
        (root/"edges.csv").read_bytes()).hexdigest()
    assert net.loc["B","low"]==1 and net.loc["B","high"]==2 and net.loc["D","high"]==0

    run("enrichment-gseapy","ora","--genes",fixture("genes.txt","A\nB\nC\n"),
        "--background",fixture("background.txt","A\nB\nC\nD\nE\nF\nG\nH\nI\nJ\n"),
        "--sets",fixture("sets.gmt","x\ttest\tA\tB\tC\tD\ny\ttest\tC\tF\tG\n"),
        "--out",root/"enrich","--intervals")
    ora=draw(root/"enrich/intervals.csv","ora").set_index("label")
    assert np.isinf(ora.loc["x","high"]) and ora.loc["y","low"]<1<ora.loc["y","high"]

    x = np.geomspace(.001,1000,60)
    pd.DataFrame([(n,c,1/(1+c/k)) for n,k in [("A",1),("B",4)] for c in x],
                 columns=["compound","conc","response"]).to_csv(root/"single.csv",index=False)
    run("mixture-tox","mixture_ca_ia","--singles",root/"single.csv",
        "--mixtures",fixture("mix.csv","mixture,compound,fraction\nx,A,0.5\nx,B,0.5\n"),
        "--replicates",fixture("reps.csv","mixture,id,ec50_observed\nx,1,1\nx,2,2\nx,3,4\n"),
        "--out",root/"mix")
    mix=draw(root/"mix/intervals.csv","mixture").iloc[0]
    np.testing.assert_allclose([mix.estimate,mix.low*mix.high],[2,4])
    load=runpy.run_path(str(mods/"sci-figure/templates/interval_plot.py"))["load"]
    for rows in ("a,1,2,3,CI","a,nan,0,2,CI","a,1,0,2,CI\nb,1,0,2,range"):
        try:
            load(("label,estimate,low,high,interval\n"+rows).encode())
        except ValueError:
            continue
        raise AssertionError("Accepted invalid intervals")
    print("OK: all five offline adapters and interval figures")


if __name__=="__main__":
    if len(sys.argv)>1:
        root=Path(sys.argv[1])
        root.mkdir(parents=True)
        check(root)
    else:
        with tempfile.TemporaryDirectory() as tmp:
            check(Path(tmp))
