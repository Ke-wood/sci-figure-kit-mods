"""Independent reference calculations for model options and PH scores."""
import unittest
from pathlib import Path
import runpy
import numpy as np
from scipy.optimize import minimize_scalar
from statsmodels.tools.numdiff import approx_hess,approx_fprime

root = Path(__file__).resolve().parents[1]/"mods/sci-figure/templates"
reg = runpy.run_path(str(root/"regression_stats.py"))["analyze"]
surv = runpy.run_path(str(root/"survival_stats.py"))["analyze"]


class Design(unittest.TestCase):
    def test_robust(self):
        rng = np.random.default_rng(51)
        x = rng.normal(size=120)
        b = np.arange(len(x))%2
        y = x+b+2*b*x+rng.normal(size=len(x))*np.exp(x/3)
        rows = [[str(i),v,u,("red","blue")[g]] for i,(v,u,g) in enumerate(zip(y,x,b))]
        cfg = dict(robust=True,references={"G":"red"},interactions=[["X","G"]])
        tables = reg("ols",["ID","Y","X","G"],rows,cfg)["tables"]
        X = np.column_stack([np.ones(len(x)),x,b,x*b])
        proj = np.linalg.inv(X.T@X)@X.T
        err = y-X@proj@y
        hc3 = proj*(err/(1-np.diag(X@proj)))
        np.testing.assert_allclose([r[-1] for r in tables["Coefficients"][1:]],np.sqrt(np.diag(hc3@hc3.T)))
        np.testing.assert_allclose([r[1] for r in tables["VIF"][1:]],np.diag(np.linalg.inv(np.corrcoef(X[:,1:].T))))
        self.assertAlmostEqual(tables["Heteroscedasticity"][1][1],len(y)*(1-np.var(err**2-X@proj@(err**2))/np.var(err**2)))
        self.assertEqual(len(tables["Predictions"][0]),4)
        u,mu,*_ = tables["Predictions"][1]
        self.assertAlmostEqual(mu,np.array([1,u,0,0])@proj@y)

    def test_ph(self):
        t = np.arange(1,31).repeat(2)
        x = np.random.default_rng(42).normal(size=len(t))
        e = (np.arange(len(t))%5!=0).astype(int)
        result = surv("cox",["ID","T","Event","X"],[[str(i),*r] for i,r in enumerate(zip(t,e,x))])
        def neglog(theta):
            value = 0.
            for moment in np.unique(t):
                eta = (theta[0]+theta[1]*np.log(moment))*x
                died = (t==moment)&(e==1)
                value -= eta[died].sum()
                for j in range(died.sum()):
                    value += np.log(np.exp(eta[t>=moment]).sum()-j*np.exp(eta[died]).mean())
            return value
        beta = minimize_scalar(lambda b:neglog([b,0])).x
        theta = np.array([beta,0.])
        score = approx_fprime(theta,neglog,epsilon=1e-5,centered=True)
        hess = approx_hess(theta,neglog,epsilon=1e-4)
        self.assertAlmostEqual(result["tables"]["PH test"][1][1],score@np.linalg.solve(hess,score),places=5)


if __name__=="__main__":
    unittest.main()
