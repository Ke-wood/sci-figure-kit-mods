"""Balanced fixed effects, one-factor within-subject and random-intercept designs."""
from itertools import combinations, product
from math import isfinite, sqrt
import warnings
import numpy as np
from scipy import stats


def contrast(first, second, delta, se, df=None):
    if se <= 0 or not isfinite(se):
        raise ValueError("对比的标准误不可估计，请检查重复和恒定差值")
    dist = stats.norm if df is None else stats.t(df)
    half = dist.ppf(.975)*se
    return dict(first=first, second=second, difference=delta, se=se,
                df=df if df is not None else "asymptotic", lower95=delta-half, upper95=delta+half,
                p=2*dist.sf(abs(delta/se)))


def holm(pairs):
    maximum = 0.
    for k,pair in enumerate(sorted(pairs,key=lambda x:x["p"])):
        maximum = max(maximum,min(1.,(len(pairs)-k)*pair["p"]))
        pair["p_holm"] = maximum


def group(label,n,mean,half,levels=("", "", "")):
    a,b,c = levels
    return dict(group=label,n=n,mean=mean,low=mean-half,high=mean+half,a=a,b=b,c=c)


def factorial(rows,d):
    levels = [list(dict.fromkeys(r[j] for r in rows)) for j in range(d)]
    dims = [len(v) for v in levels]
    if min(dims)<2 or max(dims)>6 or np.prod(dims)>24 or (d==3 and dims[2]>4):
        raise ValueError("每因素需 2–6 个水平，最多 24 个组合，因素 C 最多 4 个水平")
    cells = {key:[] for key in product(*levels)}
    for r in rows:
        cells[tuple(r[:-1])].append(float(r[-1]))
    counts = set(map(len,cells.values()))
    if len(counts)!=1 or min(counts)<2:
        raise ValueError("需要完整平衡设计，每个组合至少两个独立观测，且重复数相同")
    n = counts.pop()
    y = np.array(list(cells.values()))
    means = y.mean(axis=1)
    df = len(cells)*(n-1)
    mse = np.square(y-means[:,None]).sum()/df
    if mse<=0:
        raise ValueError("格内残差方差为零，无法进行 F 检验")
    # In balanced designs each effect is an orthogonal projection of the cell means.
    tests = []
    for order in range(1,d+1):
        for term in combinations(range(d),order):
            part = means.reshape(dims)
            num = 1
            for j in range(d):
                marginal = part.mean(axis=j,keepdims=True)
                if j in term:
                    part = part-marginal
                    num *= dims[j]-1
                else:
                    part = marginal
            ss = np.mean(part**2)*y.size
            f = ss/num/mse
            tests.append(dict(effect=":".join("ABC"[j] for j in term),df1=num,df2=df,
                              SS=ss,F=f,p=stats.f.sf(f,num,df)))
    half = stats.t.ppf(.975,df)*sqrt(mse/n)
    groups = [group(" · ".join(k),n,m,half,(*k,"") if d==2 else k)
              for k,m in zip(cells,means)]
    if len({g["group"] for g in groups})!=len(groups):
        raise ValueError("组合标签重复，请更换水平名称")
    pairs = []
    for (k,g),(l,h) in combinations(zip(cells,groups),2):
        if sum(a!=b for a,b in zip(k,l))==1:
            pairs.append(contrast(g["group"],h["group"],h["mean"]-g["mean"],sqrt(2*mse/n),df))
    return dict(groups=groups,pairs=pairs,anova=tests,subjects=[],mse=mse,
                title=("Two" if d==2 else "Three")+"-way ANOVA",
                note="独立平衡设计，格均值使用合并残差的逐格 95% t CI。总体 F 检验未校正。仅比较其余因素固定时的简单效应。")


def repeated(names,y):
    n,k = y.shape
    if np.isnan(y).any():
        raise ValueError("重复测量 ANOVA 需要完整受试者，请补齐数据或考虑混合模型")
    m = y.mean(axis=0)
    centered = y-y.mean(axis=1,keepdims=True)
    scatter = np.cov(centered,rowvar=False)
    residual = centered-centered.mean(axis=0)
    ss = (residual**2).sum()
    if ss<=0:
        raise ValueError("重复测量残差为零")
    df1,df2 = k-1,(n-1)*(k-1)
    f = n*((m-m.mean())**2).sum()*(n-1)/ss
    scatter /= np.trace(scatter)
    eps = float(np.clip(1/df1/np.square(scatter).sum(),1/df1,1))
    test = dict(effect="Condition",df1=df1,df2=df2,F=f,p=stats.f.sf(f,df1,df2),
                epsilon_GG=eps,df1_GG=df1*eps,df2_GG=df2*eps,p_GG=stats.f.sf(f,df1*eps,df2*eps))
    half = stats.t.ppf(.975,n-1)*y.std(axis=0,ddof=1)/sqrt(n)
    groups = [group(name,n,m[i],half[i]) for i,name in enumerate(names)]
    pairs = []
    for i,j in combinations(range(k),2):
        diff = y[:,j]-y[:,i]
        pairs.append(contrast(names[i],names[j],diff.mean(),diff.std(ddof=1)/sqrt(n),n-1))
    return dict(groups=groups,pairs=pairs,anova=[test],title="Repeated-measures ANOVA",
                note="优先查阅 Greenhouse–Geisser 校正 p_GG。图示逐条件均值 95% t CI，配对差值区间见比较表。")


def mixed(names,y):
    from statsmodels.regression.mixed_linear_model import MixedLM
    from statsmodels.tools.sm_exceptions import ConvergenceWarning
    ids,idx = np.where(np.isfinite(y))
    k = len(names)
    counts = np.bincount(idx,minlength=k)
    if min(counts)<3 or sum(np.sum(np.isfinite(y),axis=1)>=2)<4:
        raise ValueError("混合模型每条件至少 3 个观测，至少 4 个受试者具有重复观测")
    x = np.eye(k)[idx]
    values = y[ids,idx]
    scale = values.std()
    if scale<=0:
        raise ValueError("响应没有变异")
    model = MixedLM((values-values.mean())/scale,x,groups=ids)
    try:
        with warnings.catch_warnings(record=True) as messages:
            warnings.simplefilter("always",ConvergenceWarning)
            fit = model.fit(reml=True,method="powell",disp=False)
        if not fit.converged or any("positive definite" in str(w.message) for w in messages):
            raise ValueError("混合模型未可靠收敛，请检查随机效应")
        variance = float(fit.cov_re[0,0])
        if variance<1e-6 or fit.scale<1e-8:
            raise ValueError("随机截距或残差方差接近边界，请检查模型")
        m = fit.fe_params*scale+values.mean()
        cov = fit.cov_params()[:k,:k]*scale**2
        np.linalg.cholesky(cov)
        L = np.eye(k)[1:]-np.eye(k)[0]
        v = L@m
        chi = v@np.linalg.solve(L@cov@L.T,v)
    except (np.linalg.LinAlgError,ZeroDivisionError) as exc:
        raise ValueError("混合模型奇异，无法可靠估计") from exc
    test = dict(effect="Condition",Wald_chi2=chi,df=k-1,p=stats.chi2.sf(chi,k-1))
    groups = [group(name,int(counts[i]),m[i],stats.norm.ppf(.975)*sqrt(cov[i,i]))
              for i,name in enumerate(names)]
    pairs = [contrast(names[i],names[j],m[j]-m[i],sqrt(cov[i,i]+cov[j,j]-2*cov[i,j]))
             for i,j in combinations(range(k),2)]
    return dict(groups=groups,pairs=pairs,anova=[test],title="Random-intercept model",
                random_variance=variance*scale**2,residual_variance=fit.scale*scale**2,
                missing=int(np.isnan(y).sum()),converged=True,
                note=f"REML 随机截距，条件为固定效应。缺测 {np.isnan(y).sum()} 格，按 MAR 使用已有观测。Wald 渐近检验与逐条件 95% CI，小样本谨慎解释。")


def analyze(method,rows):
    size = {"rm":3,"mixed":3,"two_post":3,"three":4}[method]
    if not rows or any(len(r)!=size for r in rows):
        raise ValueError("设计表列数错误")
    for r in rows:
        j = 1 if method in ("rm","mixed") else size-1
        if not isfinite(float(r[j])) or any(not isinstance(s,str) or not s.strip() or
                not s.isprintable() or len(s)>100 for s in r[:j]+r[j+1:]):
            raise ValueError("因素水平、受试者标识或观测值无效")
    if method in ("rm","mixed"):
        names = list(dict.fromkeys(r[0] for r in rows))
        ids = list(dict.fromkeys(r[2] for r in rows))
        if not 2<=len(names)<=8 or len(ids)<4:
            raise ValueError("请使用 2–8 个条件及至少 4 个独立受试者")
        observed = {(s,c):float(v) for c,v,s in rows}
        if len(observed)!=len(rows):
            raise ValueError("受试者和条件组合重复")
        subjects = [[observed.get((s,c)) for c in names] for s in ids]
        result = (mixed if method=="mixed" else repeated)(names,np.asarray(subjects,dtype=float))
        result.update(subjects=subjects,ids=ids)
    else:
        result = factorial(rows,size-1)
    if any(not isfinite(float(x)) for key in ("anova","groups","pairs") for row in result[key]
           for x in row.values() if not isinstance(x,str)):
        raise ValueError("计算超出数值范围，请检查量纲与数据变异")
    holm(result["pairs"])
    result.update(method=method,direction="second - first",adjustment="Holm",
                  interval="Pointwise 95% CI",family_size=len(result["pairs"]))
    return result
