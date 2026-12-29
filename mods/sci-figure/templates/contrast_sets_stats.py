"""Compare fitted contrasts on one shared, explicitly tested feature universe."""
from collections import Counter
from math import isfinite


def analyze(names,rows,direction,top,focus="",mask=None,exact=False):
    n = len(names)
    if not 2<=n<=8 or len(set(names))!=n:
        raise ValueError("请选择 2–8 个不同对比")
    if direction not in ("Both","Up","Down") or type(top)!=int or not 1<=top<=100:
        raise ValueError("方向或展示行数无效")
    mask = "1"*n if mask is None else mask
    if len(mask)!=n or set(mask)-set("01") or "1" not in mask:
        raise ValueError("请指定交集成员")
    seen,regions,selected,table = set(),Counter(),[],[]
    effects = {}
    counts = [[0,0] for _ in names]
    excluded = discordant = 0
    for gene,*cells in rows:
        if not gene or gene in seen or len(cells)!=n:
            raise ValueError("特征 ID 重复或对比列数不符")
        seen.add(gene)
        flags = []
        for fc,q,lo,hi,status in cells:
            if status!="tested":
                flags.append(None)
                continue
            if not isfinite(fc) or not 0<=q<=1 or ((lo is None)!=(hi is None)) or (
                    lo is not None and not (isfinite(lo) and isfinite(hi) and lo<=fc<=hi)):
                raise ValueError("效应量、校正值或区间无效")
            flags.append((1 if fc>0 else -1) if abs(fc)>=1 and q<.05 else 0)
        complete = None not in flags
        code = None
        if complete:
            code = "".join("1" if v and (direction=="Both" or (v>0)==(direction=="Up")) else "0" for v in flags)
            for i,v in enumerate(flags):
                if v:
                    counts[i][int(v<0)] += 1
            discordant += int(1 in flags and -1 in flags)
            if "1" in code:
                regions[code] += 1
                if (code==mask if exact else all(m=="0" or v=="1" for m,v in zip(mask,code))):
                    selected.append(gene)
        else:
            excluded += 1
        table.append([gene,code,*[value for fc,q,lo,hi,status in cells for value in (fc,q,status)]])
        if complete:
            effects[gene] = (code,cells)
    if not effects:
        raise ValueError("所选比较没有共同有效检验的特征")
    union = [g for g,(c,_) in effects.items() if "1" in c]
    union.sort(key=lambda g:(-effects[g][0].count("1"),min(v[1] for v in effects[g][1]),g))
    if not focus:
        focus = union[0] if union else min(effects,key=lambda g:min(v[1] for v in effects[g][1]))
    if focus not in effects:
        raise ValueError("森林图需输入所有对比都有效检验的特征 ID")
    forest = effects[focus][1]
    summary = dict(complete=len(effects),excluded=excluded,direction=direction,union=len(union),
                   opposite_significant=discordant,focus=focus,missing_CI=sum(c[2] is None for c in forest),
                   mask=mask,exact=exact,selected=len(selected))
    return dict(method="joint",names=names,table=table,counts=counts,summary=summary,
                selected=selected,regions=dict(regions),forest=forest,
                heat=[[g,*[v[0] for v in effects[g][1]]] for g in union[:top]],
                note="仅共同有效检验的特征参与比较。各对比独立 BH，q < 0.05 且 |log2FC| ≥ 1。热图展示未标准化的 log2FC。森林图按原模型逐项报告，共享样本不做合并。")
