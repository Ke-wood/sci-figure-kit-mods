"""Independent numeric observations. Confidence limits are pointwise."""
import warnings
import numpy as np
from scipy import stats
import statsmodels.api as sm


def analyze(method,cols,rows,options=None,design=None):
    options = options or {}
    robust = options.get("robust",False)
    if method in ("ols","logistic"):
        if design is None:
            import runpy
            from pathlib import Path
            design = runpy.run_path(str(Path(__file__).with_name("model_design.py")))
        cols,rows,context = design["encode"](method,cols,rows,options)
    if method not in ("ols","logistic","partial"):
        raise ValueError("Unknown model")
    ids = [row[0] for row in rows]
    data = np.asarray([row[1:] for row in rows],float)
    n,p = data.shape
    if (not 2<=p<=33 or n<max(6,p+3) or len(set(ids))!=n or not all(ids)
            or not np.isfinite(data).all() or len(cols)!=p+1):
        raise ValueError("需唯一 ID、完整数值和足够独立样本（至少 6 行，残差自由度至少 3）")
    y,x = data[:,0],data[:,1:]
    X = sm.add_constant(x,has_constant="add")
    if np.linalg.matrix_rank(X)!=p or np.ptp(y)==0:
        raise ValueError("结局为常量或预测变量完全共线，请重新选列")
    logistic = method=="logistic"
    if logistic and set(y)!={0.,1.}:
        raise ValueError("Logistic 结局须同时包含 0 和 1")
    if method=="partial":
        return partial(cols,ids,y,X)
    with warnings.catch_warnings():
        warnings.simplefilter("error",sm.tools.sm_exceptions.PerfectSeparationWarning)
        try:
            fit = (sm.GLM(y,X,family=sm.families.Binomial()).fit() if logistic else sm.OLS(y,X).fit())
        except (Warning,np.linalg.LinAlgError,ValueError) as exc:
            raise ValueError("模型不可估计，请检查完全分离、共线性或数值范围") from exc
    if logistic:
        import runpy
        from pathlib import Path
        validation = runpy.run_path(str(Path(__file__).with_name("logistic_validation.py")))
        validation["validate_fit"](y,X,fit)
    elif fit.ssr<=np.finfo(float).eps*fit.centered_tss:
        raise ValueError("残差方差近于零，无法可靠估计区间")
    influence = fit.get_influence()
    leverage = influence.hat_matrix_diag
    if np.any(leverage>=1-1e-10):
        raise ValueError("存在杠杆值为 1 的样本，无法估计诊断量")
    residual = influence.resid_studentized if logistic else influence.resid_studentized_internal
    cooks = influence.cooks_distance[0]
    if robust:
        fit = (fit.model.fit(cov_type="HC0") if logistic else fit.get_robustcov_results(cov_type="HC3",use_t=True))
    limits = fit.conf_int()
    estimate = fit.params
    effect = "OR" if logistic else "Beta"
    if logistic:
        if np.abs(limits).max()>700:
            raise ValueError("OR 区间过宽，模型估计不稳定")
        estimate,limits = np.exp(estimate),np.exp(limits)
    coefficients = [["Term",effect,"lower95","upper95","p","Beta (link)","SE (link)"]]
    for i,name in enumerate(["Intercept",*cols[2:]]):
        coefficients.append([name,estimate[i],*limits[i],fit.pvalues[i],fit.params[i],fit.bse[i]])
    diag = [["ID","Observed","Fitted","Standardized residual","Leverage","Cook D",cols[2]]]
    diag.extend([sid,*vals] for sid,*vals in zip(ids,y,fit.fittedvalues,residual,leverage,cooks,x[:,0]))
    grid = np.column_stack([np.ones(len(context["axis"])),context["grid"]])
    ci = fit.get_prediction(grid).summary_frame(alpha=.05)
    show_pi = not logistic and not robust
    curve = [[context["first"],"Fit","lower95","upper95"]+([] if not show_pi else ["PI lower95","PI upper95"])]
    fields = ["mean","mean_ci_lower","mean_ci_upper"]+([] if not show_pi else ["obs_ci_lower","obs_ci_upper"])
    curve.extend([v,*row] for v,row in zip(context["axis"],ci[fields].to_numpy()))
    summary = [["Metric","Value"],["N",n],["Outcome",cols[1]],["AIC",fit.aic],["Residual df",int(fit.df_resid)]]
    summary.append(["Covariance",fit.cov_type])
    note = "其他数值变量固定在均值，分类变量固定在参照组。95% 区间为逐点区间。"
    if logistic:
        summary.extend([["Events",int(y.sum())],["Deviance",fit.deviance],["Brier (in sample)",np.mean((fit.fittedvalues-y)**2)]])
        note += "OR 采用 Wald 区间。概率带不表示个体二元结局预测区间。残差为标准化 Pearson 残差。"
        if min(y.sum(),n-y.sum())<10*(p-1):
            note += " 少数类别样本相对参数较少，估计可能不稳定。"
    else:
        summary.extend([["R²",fit.rsquared],["Adjusted R²",fit.rsquared_adj],["F",fit.fvalue],["F p",fit.f_pvalue],
                        ["Residual SD",np.sqrt(fit.mse_resid)]])
        note += "HC3 不假设同方差，仅报告均值区间。" if robust else "均值置信带与新个体预测区间假定线性、独立、同方差及正态误差。"
        note += "残差为内部学生化残差。"
    tables = {"Summary":summary,"Coefficients":coefficients,"Diagnostics":diag,"Predictions":curve}
    tables.update(design["diagnostics"](x,cols[2:],None if logistic else fit))
    if len(context["encoding"])>1:
        tables["Encoding"] = context["encoding"]
    if context["fixed"]:
        tables["At means"] = [["Variable","Value"],*context["fixed"]]
    if robust:
        note += " 稳健标准误 "+fit.cov_type+"。"
    if max(row[1] for row in tables["VIF"][1:])>=5:
        note += " 部分展开项 VIF ≥ 5，建议检查共线性及交互项。"
    if any(not np.isfinite(v) for rows in tables.values() for row in rows for v in row if not isinstance(v,str)):
        raise ValueError("诊断或区间出现非有限值，请检查数据")
    if logistic:
        extra,mode,caution = validation["evaluate_model"](ids,y,X,fit.fittedvalues,options)
        tables.update(extra)
        summary.extend([["Validation",mode],["Bootstrap",options.get("reps",500)],
                        ["Seed",options.get("seed",42)],["Bootstrap seed",options.get("seed",42)+1]])
        note += " "+caution
    return dict(method=method,tables=tables,note=note,categorical=context["categorical"],robust=robust)


def partial(cols,ids,y,X):
    z = X[:,[0,*range(2,X.shape[1])]]
    a,b = np.column_stack((X[:,1],y)).T
    u,v = [t-z@np.linalg.lstsq(z,t,rcond=None)[0] for t in (a,b)]
    df = len(y)-X.shape[1]
    if np.linalg.norm(v)<1e-12*np.linalg.norm(b-b.mean()):
        raise ValueError("控制变量已完全解释结局")
    r = float(np.corrcoef(u,v)[0,1])
    if not np.isfinite(r) or abs(r)>=1-1e-14:
        raise ValueError("残差完全相关，无法估计常规区间")
    p = 2*stats.t.sf(abs(r)*np.sqrt(df/(1-r*r)),df)
    lo,hi = np.tanh(np.arctanh(r)+np.array([-1,1])*stats.norm.ppf(.975)/np.sqrt(df-1))
    summary = [["X","Y","Partial r","lower95","upper95","p","df","Controls"],
               [cols[2],cols[1],r,lo,hi,p,df,", ".join(cols[3:]) or "None"]]
    slope = (u@v)/(u@u)
    x = np.linspace(u.min(),u.max(),101)
    delta = stats.t.ppf(.975,df)*np.sqrt(np.sum((v-slope*u)**2)/df*(1/len(y)+x*x/(u@u)))
    curve = [["X residual","Fit","lower95","upper95"],*[list(row) for row in zip(x,x*slope,x*slope-delta,x*slope+delta)]]
    return dict(method="partial",tables={"Correlation":summary,"Residuals":[["ID","X residual","Y residual"],
                *[list(row) for row in zip(ids,u,v)]],"Predictions":curve},
                note="偏 Pearson 相关，控制所选协变量。双侧 t 检验，近似 Fisher z 区间。图中显示调整后的残差和逐点均值置信带。")
