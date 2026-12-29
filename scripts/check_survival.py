"""Verify risk sets and compare Cox estimates with a direct partial likelihood."""
from pathlib import Path
import json
import runpy
import unittest
import numpy as np
from scipy.optimize import minimize_scalar
from statsmodels.duration.survfunc import survdiff

analyze = runpy.run_path(str(Path(__file__).resolve().parents[1]/"mods/sci-figure/templates/survival_stats.py"))["analyze"]


def run(method,rows):
    names = ["ID","Time","Status","Arm"][:len(rows[0])+1]
    out = analyze(method,names,[[str(i),*r] for i,r in enumerate(rows)])
    return json.loads(json.dumps(out,allow_nan=False))["tables"]


class SurvivalTests(unittest.TestCase):
    def test_same_time(self):
        tables = run("km",[[1,1],[1,0],[2,1],[5,0]])
        a,b,c = tables["Survival"][1:]
        self.assertEqual(a[2:6],[4,1,1,.75])
        self.assertEqual(b[2:6],[2,1,0,.375])
        self.assertTrue(b[6]<b[5]<b[7])
        self.assertEqual(tables["Groups"][1][-1],2)
        self.assertEqual(tables["At risk"][1][1:],[4,4,2,1,1,1])
        self.assertEqual(c[5],.375)

    def test_logrank(self):
        rows = [[1,1,0],[2,1,0],[4,0,0],[2,0,1],[3,1,1],[5,1,1],[4,1,2],[5,0,2]]
        result = run("km",rows)["Log-rank"][1]
        stat,p = survdiff(*np.asarray(rows).T)
        self.assertAlmostEqual(stat,result[0])
        self.assertAlmostEqual(p,result[2])
        self.assertEqual(result[1],2)

    def test_censored(self):
        result = run("km",[[k,0,k%2] for k in range(1,7)])
        self.assertIsNone(result["Groups"][1][-1])
        self.assertIsNone(result["Log-rank"][1][-1])
        self.assertTrue(all(row[5:]==[1,None,None] for row in result["Survival"][1:]))

    def test_cox(self):
        rows = [[1,1,1],[1,1,0],[2,0,1],[3,1,0],[4,1,1],[5,0,0],[6,1,1],[7,1,0]]
        t,e,x = np.asarray(rows).T
        def nll(b):
            weights = np.exp(x*b)
            ll = b*(x@e)
            for k in np.unique(t[e==1]):
                deaths = weights[(t==k)&(e==1)]
                for j in range(len(deaths)):
                    ll -= np.log(weights[t>=k].sum()-j*deaths.mean())
            return -ll
        result = run("cox",rows)["Hazard ratios"][1]
        self.assertAlmostEqual(result[1],np.exp(minimize_scalar(nll).x),places=6)
        self.assertTrue(result[2]<result[1]<result[3])

    def test_invalid(self):
        for data in [[[0,1],[2,1]],[[1,2],[2,0]]]:
            with self.assertRaises(ValueError):
                run("km",data)
        with self.assertRaises(ValueError):
            run("cox",[[i,1,2] for i in range(1,10)])


if __name__=="__main__":
    unittest.main()
