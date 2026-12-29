"""Right-censored independent observations with follow-up from a common origin."""
import warnings
import numpy as np
from scipy.stats import chi2,norm
from statsmodels.duration.hazard_regression import PHReg


def analyze(method,cols,rows):
    ids = [r[0] for r in rows]
    data = np.asarray([r[1:] for r in rows],float)
    if (not ids or not all(ids) or len(set(ids))!=len(ids) or len(cols)<3
            or data.shape!=(len(ids),len(cols)-1) or not np.isfinite(data).all()):
        raise ValueError("请检查样本 ID 和缺失值")
    time,status,*variables = data.T
    if np.any(time<=0) or not set(status)<={0.,1.}:
        raise ValueError("随访时间须为正，事件列必须为 0（右删失）或 1（事件）")
    if method=="km" and len(variables)<=1:
        return km(cols,time,status,variables[0] if variables else np.zeros(len(time)))
    if method!="cox" or not variables:
        raise ValueError("KM 最多一个分组列，Cox 至少一个预测变量")
    X = np.column_stack(variables)
    if np.linalg.matrix_rank(X-X.mean(axis=0))<X.shape[1] or status.sum()<=X.shape[1]:
        raise ValueError("Cox 事件过少、变量为常量或存在共线性")
    model = PHReg(time,X,status=status,ties="efron")
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("error",RuntimeWarning)
            from statsmodels.tools.sm_exceptions import ConvergenceWarning
            warnings.simplefilter("error",ConvergenceWarning)
            fit = model.fit(disp=False,maxiter=150)
            bounds = fit.conf_int()
            if (not np.isfinite(bounds).all() or np.any(np.abs(bounds)>700) or
                    not np.isfinite(fit.pvalues).all() or not np.isfinite(fit.llf)):
                raise ValueError("Hazard ratio 不可估计")
    except (np.linalg.LinAlgError,Warning,ValueError) as exc:
        raise ValueError("Cox 未收敛或区间不稳定，请检查分离、事件数和变量尺度") from exc
    terms = [["Variable","HR","lower95","upper95","p","Beta","SE"]]
    for j,name in enumerate(cols[3:]):
        terms.append([name,np.exp(fit.params[j]),*np.exp(bounds[j]),fit.pvalues[j],fit.params[j],fit.bse[j]])
    summary = [["Metric","Value"],["N",len(ids)],["Events",int(status.sum())],
               ["Censored",int(len(ids)-status.sum())],["Partial log likelihood",fit.llf],["Ties","Efron"]]
    note = "右删失，Cox PH，Efron 并列事件，HR 为每单位变化，Wald 95% CI。需独立删失和比例风险假设，未自动检验比例风险。"
    if status.sum()<10*X.shape[1]:
        note += " 每个变量的事件数偏少，请谨慎解释。"
    return dict(method=method,tables={"Summary":summary,"Hazard ratios":terms},note=note)


def logrank(time,event,group,levels):
    score = np.zeros(len(levels))
    variance = np.zeros((len(levels),len(levels)))
    for t in np.unique(time[event==1]):
        risk = np.array([np.sum((group==g)&(time>=t)) for g in levels])
        observed = np.array([np.sum((group==g)&(time==t)&(event==1)) for g in levels])
        n,d = risk.sum(),observed.sum()
        prob = risk/n
        score += observed-d*prob
        if n>1:
            variance += d*(n-d)/(n-1)*(np.diag(prob)-np.outer(prob,prob))
    df = len(levels)-1
    if np.linalg.matrix_rank(variance[:-1,:-1])<df:
        return [None,df,None]
    stat = float(score[:-1]@np.linalg.solve(variance[:-1,:-1],score[:-1]))
    return [stat,df,chi2.sf(stat,df)]


def km(cols,time,status,group):
    levels = np.unique(group)
    if len(levels)>6:
        raise ValueError("KM 分组列最多 6 个组")
    ticks = [float(f"{t:.6g}") for t in np.linspace(0,time.max(),6)]
    risk = [["Group",*[f"{t:g}" for t in ticks]]]
    curves = [["Group","Time","At risk","Events","Censored","Survival","lower95","upper95"]]
    summary = [["Group","N","Events","Censored","Median time"]]
    z = norm.ppf(.975)
    for level in levels:
        label = cols[3]+" = "+str(float(level)).removesuffix(".0") if len(cols)>3 else "All"
        t,e = time[group==level],status[group==level]
        risk.append([label,*[int(np.sum(t>=point)) for point in ticks]])
        s,g = 1.,0.
        median = None
        for point in np.unique(t):
            n,d = int(np.sum(t>=point)),int(e[t==point].sum())
            c = int(np.sum(t==point))-d
            s *= 1-d/n
            if median is None and s<=.5:
                median = float(point)
            if n>d:
                g += d/(n*(n-d))
            lo = hi = None
            if 0<s<1:
                half = z*np.sqrt(g)/abs(np.log(s))
                lo,hi = np.exp(-np.exp(np.log(-np.log(s))+np.array([half,-half])))
            curves.append([label,point,n,d,c,s,lo,hi])
        summary.append([label,len(t),int(e.sum()),int(len(t)-e.sum()),median])
    tables = {"Groups":summary,"Survival":curves,"At risk":risk}
    note = "右删失，独立删失假设。风险人数为该时刻事件与删失之前的人数。同一时刻先事件后删失。Greenwood log–log 逐点 95% CI 在生存率为 0 或 1 时留空。中位时间未达到时留空。"
    if len(levels)>1:
        test = logrank(time,status,group,levels)
        tables["Log-rank"] = [["Chi-square","df","p"],test]
        if test[0] is None:
            note += " 风险集不足以估计整体 Log-rank。"
    return dict(method="km",tables=tables,ticks=ticks,time=cols[1],note=note)
