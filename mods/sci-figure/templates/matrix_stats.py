"""Independent complete-case matrix analyses. No desktop or commercial runtime."""

from collections import Counter
import numpy as np
from scipy import stats
from scipy.cluster.hierarchy import linkage, leaves_list

SEED = 27319
BOOT = 1000
PERM = 9999


def standardize(x):
    sd = x.std(axis=0,ddof=1)
    if np.any(sd<=np.max(np.abs(x),axis=0)*np.finfo(float).eps*10):
        return None
    return (x-x.mean(axis=0))/sd


def resamples(x,rng):
    for _ in range(BOOT):
        yield x[rng.integers(len(x),size=len(x))]


def correlations(result,x,rng):
    n,p = x.shape
    names = result["variables"]
    rank = result["method"]=="spearman"
    def transform(a):
        return stats.rankdata(a,axis=0) if rank else a
    z = standardize(transform(x))
    i,j = np.triu_indices(p,1)
    r = np.clip(z.T@z/(n-1),-1,1)
    np.fill_diagonal(r,1.)
    result["correlation"] = r.tolist()
    if rank:
        # Re-rank in each resampled data set, preserving ties and paired rows.
        boot = []
        for sample in resamples(x,rng):
            a = transform(sample)
            a -= a.mean(axis=0)
            scale = np.linalg.norm(a,axis=0)
            a /= np.where(scale>0,scale,np.nan)
            boot.append((a.T@a)[i,j])
        boot = np.clip(boot,-1,1)
        result.update(seed=SEED,bootstrap=BOOT)
    pairs = []
    for k,(u,v) in enumerate(zip(i,j)):
        row = dict(first=names[u],second=names[v],n=n,r=float(r[u,v]))
        if rank:
            valid = boot[:,k][np.isfinite(boot[:,k])]
            row["valid_boot"] = len(valid)
            if len(valid)>=.9*BOOT:
                lo,hi = np.quantile(valid,[.025,.975])
            else:
                lo=hi=None
            row["p"] = float(stats.spearmanr(x[:,u],x[:,v]).pvalue)
        else:
            test = stats.pearsonr(x[:,u],x[:,v])
            row["p"] = float(test.pvalue)
            lo,hi = test.confidence_interval()
        row.update(lower95=lo,upper95=hi)
        pairs.append(row)
    for row,q in zip(pairs,stats.false_discovery_control([a["p"] for a in pairs])):
        row["q"] = float(q)
    if rank and n<500:
        # Each null pair has one permuted margin. Reuse permutation indices across pairs.
        hits = np.zeros(len(i),dtype=int)
        for _ in range(PERM):
            null = (z.T@z[rng.permutation(n)])[i,j]/(n-1)
            hits += np.abs(null)>=np.abs(r[i,j])-1e-12
        pv = (hits+1)/(PERM+1)
        result["permutations"] = PERM
        for row,a,b in zip(pairs,pv,stats.false_discovery_control(pv)):
            row.update(p_perm=float(a),q_perm=float(b))
    result["pairs"] = pairs
    result["note"] = ("Spearman 逐对行重采样百分位区间，少于 90% 有效重复时不报区间。"
                      if rank else "Pearson 使用 Fisher z 逐对区间，假定独立样本且近似二元正态。")
    result["note"] += "双侧检验，所有非重复变量对共同做 BH 校正。"
    if "permutations" in result:
        result["note"] += "优先使用 9999 次置换 p_perm、q_perm。p、q 为渐近参考。"
    elif rank:
        result["note"] += "p、q 为渐近近似。"


def branches(tree):
    sets = [frozenset([i]) for i in range(len(tree)+1)]
    for a,b,_,_ in tree:
        sets.append(sets[int(a)]|sets[int(b)])
        yield sets[-1]


def cluster(result,x,z,rng):
    for key,values in (("row",z),("col",z.T)):
        tree = linkage(values,method="average",metric="euclidean",optimal_ordering=True)
        result[key+"_linkage"] = tree.tolist()
        result[key+"_order"] = leaves_list(tree).tolist()
    counts = Counter()
    valid = 0
    for sample in resamples(x,rng):
        b = standardize(sample)
        if b is not None:
            counts.update(branches(linkage(b.T,method="average")))
            valid += 1
    result.update(seed=SEED,bootstrap=BOOT,valid_boot=valid)
    result["support"] = [counts[s]/valid if valid>=BOOT*.9 and len(s)<x.shape[1] else None
                         for s in branches(result["col_linkage"])]
    result["note"] = (f"按列 z 标准化，欧氏距离，平均连接。重采样行，变量分支完全复现率，"
                      f"有效 {valid}/{BOOT} 次。根节点与样本树不标支持率。复现率不是 p 值或置信区间。")
    if valid<BOOT*.9:
        result["note"] += "有效重复不足，所有支持率均不报告。"


def pca(result,x,z,rng):
    u,s,vt = np.linalg.svd(z,full_matrices=False)
    rank = int(np.sum(s>max(z.shape)*np.finfo(float).eps*s[0]))
    if rank<2:
        raise ValueError("矩阵秩不足 2，无法显示两个独立主成分")
    s,vt = s[:rank],vt[:rank]
    signs = np.sign(vt[np.arange(rank),np.abs(vt).argmax(axis=1)])
    vt *= signs[:,None]
    ratio = s**2/np.sum(s**2)
    boot = []
    for sample in resamples(x,rng):
        b = standardize(sample)
        if b is not None:
            vals = np.linalg.eigvalsh(b.T@b)[::-1].clip(min=0)
            boot.append(vals[:rank]/vals.sum())
    lo,hi = ([None]*rank,[None]*rank)
    if len(boot)>=.9*BOOT:
        lo,hi = np.quantile(boot,[.025,.975],axis=0).tolist()
    result.update(seed=SEED,bootstrap=BOOT,valid_boot=len(boot),rank=rank,
                  scores=(z@vt.T).tolist(),loadings=vt.T.tolist(),
                  eigenvalues=(s**2/(len(x)-1)).tolist(),variance_ratio=ratio.tolist(),
                  cumulative=ratio.cumsum().tolist(),lower95=lo,upper95=hi)
    result["note"] = (f"按列 z 标准化，SVD。载荷为单位方向向量。按解释率从高到低，"
                      f"各阶解释率使用行重采样百分位区间，有效 {len(boot)}/{BOOT} 次。区间不适用于单个样本得分。")
    if lo[0] is None:
        result["note"] += "有效重复不足，不报告区间。"
    if np.any(np.isclose(s[1:],s[:-1],rtol=1e-5,atol=0)):
        result["note"] += "存在相近特征值，相关主成分方向可能不稳定。"


def group_regions(scores,groups):
    """Pointwise Hotelling regions conditional on the fitted PC axes."""
    points = np.asarray(scores)[:,:2]
    regions = []
    for name in dict.fromkeys(groups):
        sample = points[np.array(groups)==name]
        n = len(sample)
        center = sample.mean(axis=0)
        region = dict(group=name,n=n,pc1=float(center[0]),pc2=float(center[1]),
                      radius1=None,radius2=None,angle=None,status="n < 3")
        if n>=3:
            vals,vecs = np.linalg.eigh(np.cov(sample,rowvar=False,ddof=1))
            if vals[0]<=max(vals[1]*1e-12,0.):
                region["status"] = "Singular covariance"
            else:
                factor = 2*(n-1)*stats.f.ppf(.95,2,n-2)/(n*(n-2))
                major,minor = np.sqrt(vals[::-1]*factor)
                region.update(radius1=float(major),radius2=float(minor),
                              angle=float(np.degrees(np.arctan2(*vecs[::-1,1]))%180),status="OK")
        regions.append(region)
    return regions


def analyze(method,headers,rows,grouped=False):
    if grouped:
        if method not in ("cluster","pca") or len(headers)<4 or any(len(r)!=len(headers) for r in rows):
            raise ValueError("分组矩阵需要 ID、组名及至少两个变量")
        groups = [r[1] for r in rows]
        if any(not isinstance(g,str) or not g.strip() or g!=g.strip() or not g.isprintable()
               or len(g)>60 for g in groups) or not 1<=len(set(groups))<=8:
            raise ValueError("需 1–8 个非空组，组名最长 60 字符")
        headers = [headers[0],*headers[2:]]
        rows = [[r[0],*r[2:]] for r in rows]
    if method not in ("pearson","spearman","cluster","pca"):
        raise ValueError("未知矩阵方法")
    n,p = len(rows),len(headers)-1
    limit = 150 if method=="cluster" else 2000
    if not 4<=n<=limit or not 2<=p<=24:
        raise ValueError(f"需 4–{limit} 个样本、2–24 个变量，请先筛选数据")
    if any(len(row)!=p+1 for row in rows):
        raise ValueError("行列数不匹配")
    ids = [row[0] for row in rows]
    for names in (ids,headers):
        if any(not isinstance(s,str) or not s.strip() or not s.isprintable() or len(s)>100 for s in names):
            raise ValueError("样本或变量名须为不超过 100 字符的可打印文本")
        if len(set(names))!=len(names):
            raise ValueError("样本编号或变量名重复")
    try:
        x = np.array([r[1:] for r in rows],dtype=float)
    except (ValueError,TypeError,OverflowError):
        raise ValueError("请检查空格、缺测和非数值单元格") from None
    if not np.isfinite(x).all() or np.any(np.abs(x)>1e100) or np.any((x!=0)&(np.abs(x)<1e-100)):
        raise ValueError("存在缺测或超出数值范围的单元格")
    z = standardize(x)
    if z is None:
        raise ValueError("存在常量或近常量列，请移除后重试")
    result = dict(method=method,ids=ids,variables=list(headers[1:]),n=n,
                  center=x.mean(axis=0).tolist(),scale=x.std(axis=0,ddof=1).tolist())
    rng = np.random.default_rng(SEED)
    if method in ("pearson","spearman"):
        correlations(result,x,rng)
    elif method=="cluster":
        result["z"] = z.tolist()
        cluster(result,x,z,rng)
    else:
        pca(result,x,z,rng)
    if grouped:
        result["sample_groups"] = groups
        if method=="pca":
            regions = group_regions(result["scores"],groups)
            result["ellipses"] = regions
            result["note"] += " 组均值 95% Hotelling 椭圆以已拟合的 PC 坐标为条件，未计入选轴不确定性。"
            skipped = [v["group"] for v in regions if v["status"]!="OK"]
            if skipped:
                result["note"] += " 未绘制椭圆（n < 3 或协方差奇异） · "+"、".join(skipped)
    return result
