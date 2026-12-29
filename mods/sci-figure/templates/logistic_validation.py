"""Use one probability per original ID. Never replace a failed fold with training scores."""
from pathlib import Path
import runpy
import warnings

import numpy as np
import statsmodels.api as sm
from scipy.optimize import linprog


def validate_fit(y,X,fitted):
    signed = (2*y-1)[:,None]*X
    sep = linprog(-signed.sum(axis=0),A_ub=-signed,b_ub=np.zeros(len(y)),bounds=(-1,1))
    if not fitted.converged or not sep.success or sep.fun < -1e-7 or not np.isfinite(fitted.params).all():
        raise ValueError("Logistic 未收敛或发生完全/准完全分离，不能报告有限 OR")


def cross_predict(y,X,k,seed):
    rng = np.random.default_rng(seed)
    fold = np.zeros(len(y),dtype=int)
    for label in (0,1):
        indices = np.flatnonzero(y==label)
        if len(indices)<k:
            raise ValueError("每类样本数须不少于折数，请减少折数")
        fold[rng.permutation(indices)] = np.arange(len(indices))%k+1
    scores = np.empty(len(y))
    for f in range(1,k+1):
        train = fold!=f
        x,t = X[train],y[train]
        if len(t)<=x.shape[1] or np.linalg.matrix_rank(x)<x.shape[1]:
            raise ValueError(f"第 {f} 折训练集不可估计，请检查稀少类别与交互项")
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("error",RuntimeWarning)
                warnings.simplefilter("error",sm.tools.sm_exceptions.PerfectSeparationWarning)
                fit = sm.GLM(t,x,family=sm.families.Binomial()).fit()
                validate_fit(t,x,fit)
                scores[~train] = fit.predict(X[~train])
        except (ValueError,Warning,np.linalg.LinAlgError) as exc:
            raise ValueError(f"第 {f} 折 Logistic 训练失败，请检查分离或样本量。{exc}") from exc
    return fold,scores


def evaluate_model(ids,y,X,apparent,options):
    root = Path(__file__).parent
    evaluate = runpy.run_path(str(root/"validation_metrics.py"))["evaluate"]
    roc = runpy.run_path(str(root/"roc_stats.py"))["analyze"]
    k,reps,seed = (options.get(key,default) for key,default in (("folds",0),("reps",500),("seed",42)))
    if (type(k)!=int or k not in (0,*range(2,11)) or type(reps)!=int or not 200<=reps<=5000
            or type(seed)!=int or not 0<=seed<=2147483647):
        raise ValueError("交叉验证折数、Bootstrap 次数或种子不合法")
    fold,prob = cross_predict(y,X,k,seed) if k else ([None]*len(y),apparent)
    mode = f"{k}-fold out-of-fold" if k else "In-sample"
    tables = evaluate(y,prob,reps,seed+1)
    scores = [[sid,int(label),float(value)] for sid,label,value in zip(ids,y,prob)]
    result = roc("roc",["ID","Truth",mode],scores)
    tables.update(result["tables"])
    tables["Scores"] = [["ID","Truth","Validation probability","Fold","Full fit"]]+[
        row+[None if f is None else int(f),float(v)] for row,f,v in zip(scores,fold,apparent)]
    note = ("使用分层折外预测。" if k else "使用拟合样本，指标可能偏乐观。")
    note += f"固定预测分数分层 Bootstrap {reps} 次，未重新拟合。校准为等宽分箱与 Wilson 95% CI。"
    note += " AUC 表为 DeLong 近似，Validation 为条件百分位区间，均未计入训练或分折不确定性。"
    return tables,mode,note
