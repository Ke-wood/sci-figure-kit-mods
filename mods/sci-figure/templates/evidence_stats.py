"""Standalone summary-data analyses. Input rows define the tested family."""
from math import isfinite
import numpy as np
from scipy import stats

Z = float(stats.norm.ppf(.975))


def number(value):
    if isinstance(value,bool):
        raise ValueError("不能使用布尔值")
    try:
        v = float(value)
    except (TypeError,ValueError,OverflowError):
        raise ValueError("缺测或数值格式无效") from None
    if not isfinite(v) or abs(v)>1e50:
        raise ValueError("超出数值范围")
    return v


def count(value):
    v = number(value)
    if not 0<=v<=1e9 or not v.is_integer():
        raise ValueError("需要非负整数计数")
    return int(v)


def columns(headers,*options):
    names = [str(v).strip().casefold() for v in headers]
    for name in options:
        if name.casefold() in names:
            return names.index(name.casefold())
    raise ValueError("缺少列 "+options[0])


def lookup(headers,row):
    def get(*names):
        return row[columns(headers,*names)]
    return get


def feature(headers,row):
    get = lookup(headers,row)
    x = number(get("log2FC","log2FoldChange","logFC"))
    p = number(get("p","pvalue","P.Value","P-value"))
    if not 0<=p<=1:
        raise ValueError("原始 p 应在 0 到 1 之间")
    try:
        value = get("SE","lfcSE")
    except ValueError:
        value = ""
    se = None if value in ("",None,"NA") else number(value)
    if se is not None and se<=0:
        raise ValueError("SE 必须为正")
    return dict(log2FC=x,p=p,SE=se,lower95=None if se is None else x-Z*se,
                upper95=None if se is None else x+Z*se)


def study(headers,row):
    get = lookup(headers,row)
    x = number(get("Effect"))
    se = number(get("SE"))
    if se<1e-30 or se>1e30:
        raise ValueError("SE 需要正值且量纲合理")
    return dict(effect=x,SE=se,lower95=x-Z*se,upper95=x+Z*se)


def ratio(value):
    parts = str(value).split("/")
    if len(parts)!=2:
        raise ValueError("比例应为分子/分母")
    return tuple(map(count,parts))


def term(headers,row):
    get = lookup(headers,row)
    if "generatio" in headers:
        k,n = ratio(get("GeneRatio"))
        m,N = ratio(get("BgRatio"))
    else:
        if "overlap" in headers:
            k,m = ratio(get("Overlap"))
        else:
            k,m = count(get("Hits")),count(get("SetSize"))
        n,N = count(get("Selected")),count(get("Background"))
    if not (0<n<N and 0<m<N and max(0,n+m-N)<=k<=min(m,n)):
        raise ValueError("计数不构成有效的 2×2 列联表")
    ci = stats.binomtest(k,n).proportion_ci(method="wilson")
    return dict(hits=k,selected=n,set_size=m,background=N,ratio=k/n,fold=k*N/(n*m),
                lower95=float(ci.low),upper95=float(ci.high),p=float(stats.hypergeom.sf(k-1,N,m,n)))


def meta(items):
    y = np.array([r["effect"] for r in items])
    var = np.array([r["SE"]**2 for r in items])
    w = 1/var
    df = len(y)-1
    fixed = np.average(y,weights=w)
    q = w@((y-fixed)**2)
    c = w.sum()-w@w/w.sum()
    if c<=np.finfo(float).eps*w.sum():
        raise ValueError("权重失衡，无法可靠估计异质性")
    tau = max(0.,(q-df)/c)
    wr = 1/(var+tau)
    random = np.average(y,weights=wr)
    for row,a,b in zip(items,w/w.sum(),wr/wr.sum()):
        row.update(weight_fixed=float(a),weight_random=float(b))
    result = dict(k=len(items),Q=q,df=df,p_Q=stats.chi2.sf(q,df),I2=100*max(0.,1-df/q) if q else 0.,
                  tau2=tau)
    for key,value,weights in (("fixed",fixed,w),("random",random,wr)):
        se = 1/np.sqrt(weights.sum())
        result.update({key:value,key+"_low":value-Z*se,key+"_high":value+Z*se,
                       key+"_p":2*stats.norm.sf(abs(value/se))})
    return result


def analyze(method,headers,rows):
    if method not in ("volcano","forest","enrich"):
        raise ValueError("未知结果表")
    keys = [str(v).strip().casefold() for v in headers]
    if len(keys)!=len(set(keys)) or "" in keys:
        raise ValueError("列名必须非空且唯一")
    if not rows or len(rows)>5000 or (method=="forest" and not 2<=len(rows)<=35):
        raise ValueError("森林图需 2–35 个研究，其他方法需 1–5000 项")
    aliases = dict(volcano=("Feature","Gene","ID","Symbol"),forest=("Study",),enrich=("Term","ID"))
    index = columns(keys,*aliases[method])
    convert = dict(volcano=feature,forest=study,enrich=term)[method]
    seen,items = set(),[]
    for i,row in enumerate(rows,1):
        if len(row)!=len(keys):
            raise ValueError(f"行 {i} 与列数不符")
        name = str(row[index]).strip()
        if not name or name in seen or len(name)>100 or not name.isprintable():
            raise ValueError(f"行 {i} 名称为空、重复或过长")
        seen.add(name)
        try:
            items.append(dict(label=name,**convert(keys,row)))
        except ValueError as exc:
            raise ValueError(f"行 {i} · {exc}") from exc
    if method=="forest":
        summary = meta(items)
        note = "输入为同一尺度上的独立效应与 SE。逆方差固定效应和 DL 随机效应，正态近似 95% CI。比值请先取自然对数。研究数较少时谨慎解释。"
    else:
        for item,q in zip(items,stats.false_discovery_control([v["p"] for v in items])):
            item["q"] = float(q)
        if method=="volcano":
            for v in items:
                v["direction"] = ("Up" if v["log2FC"]>0 else "Down") if v["q"]<.05 and abs(v["log2FC"])>=1 else "Other"
            summary = dict(tested=len(rows),up=sum(v["direction"]=="Up" for v in items),
                           down=sum(v["direction"]=="Down" for v in items),
                           missing_SE=sum(v["SE"] is None for v in items),
                           zero_q=sum(v["q"]==0 for v in items))
            note = ("按全部输入原始 p 重算 BH。q < 0.05 且 |log2FC| ≥ 1。横线为 SE 推导的逐项正态 95% CI。"
                    f"未提供 SE 的 {summary['missing_SE']} 项不画区间。零 q 只在图中截顶。")
        else:
            if len({(v["selected"],v["background"]) for v in items})!=1:
                raise ValueError("每个集合须使用同一入选列表和背景")
            summary = dict(tested=len(rows),significant=sum(v["q"]<.05 for v in items),
                           selected=items[0]["selected"],background=items[0]["background"])
            note = ("单侧超几何过度富集，按全部输入集合 BH 校正，含零命中。图示前 15 项。"
                    "误差线为命中比例的描述性 Wilson 95% 区间，不是富集倍数或 p 的区间。")
    return dict(method=method,items=items,summary=summary,note=note)
