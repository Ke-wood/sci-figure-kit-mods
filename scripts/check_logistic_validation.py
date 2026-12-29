"""Verify fold exclusion by refitting each training set with a separate optimizer."""
from pathlib import Path
import runpy
import unittest
import numpy as np
from scipy.special import expit
from statsmodels.discrete.discrete_model import Logit

root = Path(__file__).resolve().parents[1]/"mods/sci-figure/templates"
fit = runpy.run_path(str(root/"regression_stats.py"))["analyze"]
predict = runpy.run_path(str(root/"logistic_validation.py"))["cross_predict"]


class Validation(unittest.TestCase):
    def test_exclusion(self):
        rng = np.random.default_rng(32)
        x = rng.normal(size=160)
        g = np.arange(len(x))%2
        y = rng.binomial(1,expit(.5*x+.2*g-.3*x*g))
        rows = [[str(i),str(y[i]),str(x[i]),("A","B")[g[i]]] for i in range(len(y))]
        options = dict(references={"G":"A"},interactions=[["X","G"]],folds=5,seed=200,reps=200)
        tables = fit("logistic",["ID","Event","X","G"],rows,options)["tables"]
        scores = tables["Scores"][1:]
        X = np.column_stack([np.ones(len(y)),x,g,x*g])
        folds = np.array([r[3] for r in scores])
        p = np.array([r[2] for r in scores])
        for i in range(1,6):
            train = folds!=i
            fitted = Logit(y[train],X[train]).fit(disp=False)
            np.testing.assert_allclose(p[~train],fitted.predict(X[~train]),atol=1e-8)
        self.assertAlmostEqual(np.mean((y-p)**2),tables["Validation"][2][1])
        self.assertAlmostEqual(tables["AUC"][1][1],tables["Validation"][1][1])
        self.assertEqual(len(y),sum(row[1] for row in tables["Calibration"][1:]))
        self.assertFalse(np.allclose(p,[r[4] for r in scores]))
        repeat = fit("logistic",["ID","Event","X","G"],rows,options)["tables"]
        for key in ("Scores","Calibration","Validation"):
            self.assertEqual(tables[key],repeat[key])

    def test_fail_closed(self):
        y = np.array([0,1]*10)
        x = np.column_stack([np.ones(20),np.arange(20)==3])
        with self.assertRaises(ValueError):
            predict(y,x,5,42)
        with self.assertRaises(ValueError):
            predict(y[:6],x[:6],4,42)


if __name__=="__main__":
    unittest.main()
