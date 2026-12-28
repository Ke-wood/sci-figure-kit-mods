"""Sample diagnostics and selected heatmap from one immutable fitted contrast."""
import numpy as np
from scipy.cluster.hierarchy import linkage, leaves_list


def tree(x):
    if len(x)<2:
        return list(range(len(x))),[]
    links = linkage(x,method="average",metric="euclidean",optimal_ordering=True)
    return leaves_list(links).tolist(),links.tolist()


def analyze(rows,samples,engine,top,direction):
    if direction not in ("Both","Up","Down") or type(top)!=int or not 2<=top<=150:
        raise ValueError("请检查 Top N 和方向")
    x = np.asarray([r[4:] for r in rows],float)
    factors = np.asarray([s[2] for s in samples],float)
    if (x.shape!=(len(rows),len(samples)) or len(samples)<4 or
            not np.isfinite(x).all() or not np.isfinite(factors).all() or np.any(factors<=0)):
        raise ValueError("样本与归一化因子无效")
    tested = np.array([r[3]=="tested" for r in rows])
    library = [None]*len(samples)
    if engine=="limma":
        scale = "Input log2"
    elif np.any(x<0) or np.any(x!=np.floor(x)):
        raise ValueError("需要非负整数计数")
    elif engine=="DESeq2":
        x = np.log2(1+x/factors)
        scale = "log2(normalized count + 1)"
    elif engine in ("limma-voom","edgeR QL"):
        retained = [r[3] not in ("low_expression","all_zero") for r in rows]
        effective = x[retained].sum(axis=0)*factors
        if np.any(effective<=0):
            raise ValueError("有效文库大小为零")
        library = effective.tolist()
        if engine=="limma-voom":
            x = np.log2((x+.5)*1e6/(effective+1))
            scale = "voom log2 CPM"
        else:
            x = np.log2(1+x*1e6/effective)
            scale = "log2(TMM CPM + 1)"
    else:
        raise ValueError("不支持的表达模型")
    sd = x.std(axis=1,ddof=1)
    mask = tested & (sd>1e-12)
    data = x[mask]
    if len(data)<2 or np.any(data.std(axis=0)<1e-12):
        raise ValueError("样本相关性需要每个样本至少两个不同的有效表达值")
    correlation = np.corrcoef(data.T)
    distribution = np.percentile(x[tested],[0,25,50,75,100],axis=0).T
    centered = data-data.mean(axis=1,keepdims=True)
    vals,basis = np.linalg.eigh(centered.T@centered)
    vals = np.maximum(0,vals[::-1])
    scores = basis[:,::-1][:,:2]*np.sqrt(vals[:2])
    for col in scores.T:
        if col[np.argmax(abs(col))]<0:
            col *= -1
    hits = [i for i in np.flatnonzero(mask).tolist()
            if rows[i][2]<.05 and abs(rows[i][1])>=1 and
            direction in ("Both","Up" if rows[i][1]>0 else "Down")]
    hits.sort(key=lambda i:(rows[i][2],-abs(rows[i][1]),rows[i][0]))
    chosen = hits[:top]
    values = x[chosen]
    z = (values-values.mean(axis=1,keepdims=True))/sd[chosen,None] if chosen else values
    a,ra = tree(z)
    b,rb = tree(z.T) if chosen else (list(range(len(samples))),[])
    summary = dict(engine=engine,scale=scale,tested=int(tested.sum()),variable=len(data),
                   direction=direction,requested=top,eligible=len(hits),displayed=len(chosen),
                   PC1=float(vals[0]/vals.sum()),PC2=float(vals[1]/vals.sum()))
    note = ("热图按 q 升序、绝对 log2FC 降序和 ID 排序，逐行样本标准差标准化。"
            "相关性与中心化 PCA 使用全部非恒定已检验特征，分布使用全部已检验特征。"
            "热图聚类仅描述筛选后的模式。")
    if not chosen:
        note += " 当前筛选无差异基因，可查看样本质量图。"
    return dict(method="expr_qc",summary=summary,note=note,genes=[rows[i][0] for i in chosen],
                effects=[[rows[i][1],rows[i][2]] for i in chosen],samples=samples,library=library,
                sample_groups=[s[1] for s in samples],values=values.tolist(),z=z.tolist(),
                row_order=a,col_order=b,row_linkage=ra,col_linkage=rb,
                correlation=correlation.tolist(),distribution=distribution.tolist(),scores=scores.tolist())
