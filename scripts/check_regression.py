"""Independent numeric checks for the regression templates."""
from pathlib import Path
import json
import runpy
import unittest
import numpy as np
from scipy.stats import t

analyze = runpy.run_path(str(Path(__file__).resolve().parents[1]/"mods/sci-figure/templates/regression_stats.py"))["analyze"]


def fit(key,y,*x):
    rows = [[str(i),*row] for i,row in enumerate(zip(y,*x))]
    return json.loads(json.dumps(analyze(key,["ID","Y",*list("XZ")[:len(x)]],rows),allow_nan=False))


class Models(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(144)
        self.x,self.z,e = rng.normal(size=(3,60))
        self.y = self.x+.3*self.z+e

    def test_bands_and_leverage(self):
        r = fit("ols",self.y,self.x,self.z)["tables"]
        X = np.column_stack([np.ones(60),self.x,self.z])
        cov = np.linalg.inv(X.T@X)
        beta = cov@X.T@self.y
        sigma = np.linalg.norm(self.y-X@beta)/np.sqrt(57)
        np.testing.assert_allclose([row[1] for row in r["Coefficients"][1:]],beta)
        for x,mu,lo,hi,pl,ph in r["Predictions"][1:]:
            v = np.array([1,x,self.z.mean()])
            h = v@cov@v
            c = t.ppf(.975,57)*sigma
            self.assertAlmostEqual(mu,v@beta)
            self.assertAlmostEqual(hi-mu,c*np.sqrt(h))
            self.assertAlmostEqual(mu-pl,c*np.sqrt(1+h))
            self.assertLess(pl,lo)
            self.assertLess(hi,ph)
        self.assertAlmostEqual(sum(row[4] for row in r["Diagnostics"][1:]),3.)

    def test_partial(self):
        a,b,c = np.corrcoef([self.x,self.y,self.z])[np.triu_indices(3,1)]
        r = fit("partial",self.y,self.x,self.z)["tables"]["Correlation"][1]
        self.assertAlmostEqual(r[2],(a-b*c)/np.sqrt((1-b*b)*(1-c*c)))
        self.assertEqual(r[6],57)

    def test_binary(self):
        y = [0]*8+[1]*2+[0]*4+[1]*6
        r = fit("logistic",y,[0]*10+[1]*10)["tables"]
        self.assertAlmostEqual(r["Coefficients"][2][1],6)
        for _,mu,lo,hi in r["Predictions"][1:]:
            self.assertTrue(0<=lo<mu<hi<=1)

    def test_invalid(self):
        for args in [("logistic",self.y,self.x),("logistic",(self.x>0).astype(int),self.x),
                     ("ols",self.y,self.x,self.x),("ols",self.x,self.x)]:
            with self.assertRaises(ValueError):
                fit(*args)


if __name__=="__main__":
    unittest.main()
