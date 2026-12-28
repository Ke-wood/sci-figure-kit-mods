"""Optional independent reference run. Only deterministic synthetic inputs go to SPSS."""
import argparse
from pathlib import Path
import runpy
import subprocess
from tempfile import TemporaryDirectory
import numpy as np

ROOT = Path(__file__).resolve().parents[1]/"mods"
analyze = runpy.run_path(str(ROOT/"sci-figure/templates/design_stats.py"))["analyze"]
ox = runpy.run_path(str(ROOT/"spss/templates/spss_ooxml.py"))


def syntax(names,rows):
    body = "\n".join(" ".join(map(str,row)) for row in rows)
    return f"DATA LIST FREE / {names}.\nBEGIN DATA\n{body}\nEND DATA.\n"


def check(exe):
    rng = np.random.default_rng(81)
    y = np.round(rng.normal(0,3,(24,1))+rng.normal(size=(24,3))+[0,1,2],5)
    repeated = [[str(j),v,str(i)] for i,row in enumerate(y) for j,v in enumerate(row)]
    mixed = [r for r in repeated if r[0]!="1" or int(r[2])%5]
    full = [[str(i),str(j),str(k),round(float(rng.normal()+i+j+i*k),5)]
            for i,j,k in np.ndindex(2,3,2) for _ in range(5)]
    two = [[a,b,v] for a,b,c,v in full if c=="0"]
    program = "SET OLANG=ENGLISH.\n"
    program += syntax("a b response",two)+"UNIANOVA response BY a b /DESIGN=a b a*b.\n"
    program += syntax("a b c response",full)+"UNIANOVA response BY a b c /DESIGN=a b c a*b a*c b*c a*b*c.\n"
    program += syntax("y1 y2 y3",y)+"GLM y1 y2 y3 /WSFACTOR=cond 3 /WSDESIGN=cond.\n"
    program += syntax("cond response subject",mixed)+(
        "MIXED response BY cond /FIXED=cond /METHOD=REML /RANDOM=INTERCEPT | SUBJECT(subject) COVTYPE(VC) /EMMEANS=TABLES(cond).\n")
    with TemporaryDirectory() as tmp:
        p = Path(tmp)
        (p/"reference.sps").write_text(program,"ascii")
        run = subprocess.run([exe,"-B",str(ROOT/"spss/templates/spss_py.py"),"--sps","reference.sps",
                              "--oXML","reference.xml"],cwd=p,timeout=100,capture_output=True)
        if run.returncode:
            raise RuntimeError((run.stdout+run.stderr).decode(errors="replace")[-1200:])
        tables = list(ox["all_tables"](ox["load_ooxml"](str(p/"reference.xml"))))
    def records(subtype,i=0):
        t = [t for t in tables if t["subType"]==subtype][i]
        return {r["col"]:float(r["number"]) for r in ox["table_to_rows"](t) if r["number"]}

    def same(x,y,rtol=1e-10):
        np.testing.assert_allclose(x,y,rtol=rtol,atol=0)
    for i,(method,rows) in enumerate((("two_post",two),("three",full))):
        values = records("Test of Between Subjects Fixed Effects",i)
        for test in analyze(method,rows)["anova"]:
            effect = test["effect"].lower().replace(":"," * ")
            same(test["F"],values["A | "+effect+" | F"])
        print(method,"all main and interaction F statistics match")
    test = analyze("rm",repeated)["anova"][0]
    values = records("Tests of Within Subjects Effects")
    same(test["F"],values["cond | Greenhouse-Geisser | F"])
    same(test["p_GG"],values["cond | Greenhouse-Geisser | Sig."])
    print("Repeated F and Greenhouse-Geisser p match")
    result = analyze("mixed",mixed)
    values = records("Estimated Marginal Means")
    for g in result["groups"]:
        key = format(float(g["group"]),".2f").lstrip("0")
        same(g["mean"],values[key+" | Mean"],1e-7)
    values = records("Covariance Parameter Estimates")
    same(result["random_variance"],values["Intercept [subject = subject] | Variance | Estimate"],1e-6)
    same(result["residual_variance"],values["Residual | Estimate"],1e-6)
    print("Mixed REML means and both variance components match")


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("spss_python")
    check(parser.parse_args().spss_python)
