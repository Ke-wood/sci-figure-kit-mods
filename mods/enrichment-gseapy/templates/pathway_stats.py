"""Offline ORA and weighted preranked GSEA on frozen expression results."""
import math
from scipy import stats


def analyze(method,rows,sets,direction):
    tested = [r for r in rows if r[4]=="tested"]
    if method=="gsea":
        tested.extend(r for r in rows if r[4]=="independent_filter" and r[3] is not None)
    universe = {r[0] for r in tested}
    n = len(tested)
    values = (r[3] for r in tested) if method=="gsea" else (v for r in tested for v in r[1:3])
    if len(universe)!=n or n<2 or any(v is None or not math.isfinite(float(v)) for v in values):
        raise ValueError("需要唯一、有效的已检验特征")
    terms = {name:universe.intersection(ids) for name,ids in sets.items()}
    summary = dict(background=n,matched=len(set().union(*terms.values())),input_terms=len(sets))
    if method=="ora":
        if direction not in ("Both","Up","Down"):
            raise ValueError("方向无效")
        chosen = {gene for gene,fc,q,_,_ in tested if q<.05 and abs(fc)>=1
                  and direction in ("Both","Up" if fc>0 else "Down")}
        s = len(chosen)
        if not 0<s<n:
            raise ValueError("入选集需为非空且小于所有已检验特征，请检查方向或阈值")
        items = []
        for name,members in terms.items():
            size = len(members)
            if not 0<size<n:
                continue
            hit = sorted(chosen & members)
            k = len(hit)
            ci = stats.binomtest(k,s).proportion_ci(method="wilson")
            items.append(dict(label=name,hits=k,selected=s,set_size=size,background=n,
                              ratio=k/s,fold=k*n/(s*size),lower95=float(ci.low),upper95=float(ci.high),
                              p=float(stats.hypergeom.sf(k-1,n,size,s)),genes=";".join(hit)))
        if not items:
            raise ValueError("没有可检验的集合，请核对物种及 ID 类型")
        for item,q in zip(items,stats.false_discovery_control([t["p"] for t in items])):
            item["q"] = float(q)
        items.sort(key=lambda t:(t["q"],t["p"],t["label"]))
        summary.update(direction=direction,selected=s,terms=len(items),significant=sum(t["q"]<.05 for t in items))
        return dict(method=method,items=items,summary=summary,
                    note="全部已检验特征作背景，BH q < 0.05 且 |log2FC| ≥ 1 入选。单侧超几何，含零命中集合一起做 BH。Wilson 95% CI 描述入选列表中的命中比例。")
    if method!="gsea":
        raise ValueError("未知分析")
    import gseapy as gp
    import pandas as pd
    ranked = sorted(tested,key=lambda r:(-float(r[3]),r[0]))
    weights = [float(r[3]) for r in ranked]
    if not all(math.isfinite(v) for v in weights) or min(weights)>=0 or max(weights)<=0:
        raise ValueError("GSEA 需要有效且包含正负方向的排序统计量")
    ids = {r[0]:f"G{i}" for i,r in enumerate(ranked)}
    labels = [key for key,v in terms.items() if 15<=len(v)<=500 and len(v)<n]
    if not labels:
        raise ValueError("没有匹配 15–500 个特征且小于背景的集合，请核对物种和 ID")
    if n*len(labels)>15000000:
        raise ValueError("排序特征数 × 集合数超过 1500 万，请按预定义的功能库分开分析")
    # Opaque IDs prevent case conversion or delimiter handling from changing matches.
    library = {f"T{i}":sorted(ids[x] for x in terms[k]) for i,k in enumerate(labels)}
    if any(not any(weights[int(x[1:])] for x in members) for members in library.values()):
        raise ValueError("有集合的全部排序权重为零")
    result = gp.prerank(rnk=pd.Series(weights,index=list(ids.values())),gene_sets=library,
                        min_size=15,max_size=500,weight=1,permutation_num=1000,
                        threads=1,seed=27319,ascending=None,outdir=None,no_plot=True)
    items = []
    for i,label in enumerate(labels):
        record = result.results[f"T{i}"]
        leading = [ranked[int(v[1:])][0] for v in record["lead_genes"].split(";") if v]
        values = [float(record[k]) for k in ("es","nes","pval","fdr")]
        if not all(map(math.isfinite,values)):
            raise ValueError("置换统计量无效，请检查排名和集合大小")
        items.append(dict(label=label,set_size=len(terms[label]),ES=values[0],NES=values[1],
                          p=values[2],FDR=values[3],leading_edge=";".join(leading)))
    items.sort(key=lambda v:(v["FDR"],-abs(v["NES"]),v["label"]))
    top = result.results["T"+str(labels.index(items[0]["label"]))]
    summary.update(terms=len(items),ties=n-len(set(weights)),seed=27319,permutations=1000,
                   gseapy=gp.__version__,significant=sum(v["FDR"]<.05 for v in items))
    return dict(method=method,items=items,summary=summary,curve=list(map(float,top["RES"])),
                positions=list(map(int,top["hits"])),
                note="所有有效检验（含独立过滤）的特征按带符号统计量降序，等分按 ID 排序。1000 次基因集置换，FDR 为 GSEA 估计，零值受置换分辨率限制。NES 不绘制均值误差线。")
