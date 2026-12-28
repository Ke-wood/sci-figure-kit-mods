"""Fit a named contrast while preserving adjustment and feature order."""
import csv
import math
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

ENGINES = {"deseq2":"DESeq2", "edger":"edgeR QL", "limma":"limma-voom", "limma_log":"limma"}


def model(headers,design):
    pairs = design["samples"]
    ids = [s for s,g in pairs]
    groups = [g for s,g in pairs]
    names = list(dict.fromkeys(groups))
    if (len(set(ids))!=len(ids) or len(ids)!=len(headers)-1 or
            any(h not in (s,g+":"+s) for h,(s,g) in zip(headers[1:],pairs))):
        raise ValueError("样本信息与表达列不一致")
    if not 2<=len(names)<=8 or min(groups.count(g) for g in names)<2:
        raise ValueError("需 2–8 组，每组至少两个样本")
    weights = design["weights"]
    if set(weights)!=set(names):
        raise ValueError("Contrast 与分组不一致")
    contrast = [float(weights[g]) for g in names]
    if (not all(math.isfinite(v) for v in contrast) or abs(sum(contrast))>1e-9
            or min(contrast)>=0 or max(contrast)<=0):
        raise ValueError("Contrast 需正负权重且总和为零")
    def side(sign):
        return " + ".join((g if abs(v)==1 else f"{abs(v):.5g}×{g}")
                          for g,v in zip(names,contrast) if sign*v>0)
    matrix = [[int(g==level) for level in names] for g in groups]
    spec = dict(columns=["Group · "+n for n in names],matrix=matrix,contrast=contrast,groups=names)
    if design.get("adjust"):
        adjust_model(spec,design["adjust"],groups)
    return [(g,s) for s,g in pairs],[side(-1),side(1)],spec


def adjust_model(spec,adjust,groups):
    import numpy as np
    n = len(groups)
    matrix = spec["matrix"]
    spec.update(adjust=adjust,encoding={})
    for key,values in adjust.items():
        if len(values)!=n or any(not str(v).strip() for v in values):
            raise ValueError(f"{key} 存在缺失值")
        if key in ("Subject","Batch"):
            levels = list(dict.fromkeys(values))
            if len(levels)<2:
                raise ValueError(key+" 至少需要两个水平")
            if key=="Subject":
                for subject in levels:
                    cells = [g for s,g in zip(values,groups) if s==subject]
                    if sorted(cells)!=sorted(spec["groups"]):
                        raise ValueError("完整配对要求每个 Subject 在每组恰有一个样本")
            spec["encoding"][key] = {"reference":levels[0]}
            for level in levels[1:]:
                spec["columns"].append(key+" · "+level)
                for row,v in zip(matrix,values):
                    row.append(int(v==level))
        else:
            x = np.asarray(values,float)
            if not np.isfinite(x).all() or np.max(np.abs(x))>1e100:
                raise ValueError(key+" 需要完整有限数值")
            mean,sd = float(x.mean()),float(x.std(ddof=1))
            if not sd>0:
                raise ValueError(key+" 为常量，无法估计协变量")
            spec["columns"].append("z · "+key)
            spec["encoding"][key] = dict(mean=mean,sd=sd)
            for row,v in zip(matrix,(x-mean)/sd):
                row.append(float(v))
    p = len(spec["columns"])
    if p>=n:
        raise ValueError("剩余自由度不足，请减少控制项")
    if np.linalg.matrix_rank(matrix)!=p or np.linalg.cond(matrix)>1e8:
        raise ValueError("设计矩阵秩不足或严重共线，请检查组别、批次、配对和协变量")
    spec["contrast"].extend([0.]*(p-len(spec["contrast"])))


def analyze(method,headers,rows,*,rscript=None,env=None,design=None):
    engine = ENGINES[method]
    if design is not None:
        pairs,names,spec = model(headers,design)
        groups = [p[0] for p in pairs]
    else:
        pairs = [h.split(":") for h in headers[1:]]
        if any(len(p)!=2 or any(not v.strip() or v.strip()!=v for v in p) for p in pairs):
            raise ValueError("样本列名使用 组名:样本ID")
        groups = [p[0] for p in pairs]
        names = list(dict.fromkeys(groups))
        if len(names)!=2 or min(groups.count(g) for g in names)<2:
            raise ValueError("多组比较请使用 SampleInfo 和 Contrast")
    if len({p[1] for p in pairs})!=len(groups):
        raise ValueError("样本 ID 必须全表唯一")
    if not rows or len({r[0] for r in rows if r and r[0].strip()})!=len(rows):
        raise ValueError("特征 ID 须非空且唯一")
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        totals = [0]*len(groups)
        with (root/"counts.csv").open("w",newline="") as f:
            writer = csv.writer(f)
            for i,row in enumerate(rows,1):
                if len(row)!=len(headers):
                    raise ValueError("矩阵列数不符")
                values = list(map(float,row[1:]))
                if not all(math.isfinite(x) and abs(x)<=1e9 for x in values):
                    raise ValueError(f"第 {i} 行数值无效")
                if method!="limma_log":
                    if any(x<0 or not x.is_integer() for x in values):
                        raise ValueError(f"第 {i} 行需要原始非负整数 counts")
                    values = list(map(int,values))
                totals = [a+b for a,b in zip(totals,values)]
                writer.writerow(values)
        if method!="limma_log" and min(totals)==0:
            raise ValueError("存在总计数为零的样本")
        if design is not None:
            with (root/"model.csv").open("w",newline="") as f:
                csv.writer(f).writerows([spec["contrast"],*spec["matrix"]])
        cmd = [rscript or os.getenv("STUDIO_RSCRIPT","Rscript"),"--vanilla",
               str(Path(__file__).resolve().with_name("expression.R")),method,
               "".join(str((spec["groups"] if design is not None else names).index(g)) for g in groups)]
        run = subprocess.run(cmd,cwd=root,env=env,timeout=200,capture_output=True)
        if run.returncode:
            raise ValueError(engine+" 失败，请检查 R 包及输入。"+run.stderr.decode("utf8","replace")[-700:])
        version,packages,*factors = (root/"versions.txt").read_text().splitlines()
        items = []
        with (root/"features.csv").open(newline="") as f:
            for source,record in zip(rows,csv.DictReader(f),strict=True):
                status = record.pop("status")
                vals = {k:float(v) if v else None for k,v in record.items()}
                direction = "Excluded"
                if status=="tested":
                    fc = vals["log2FC"]
                    direction = ("Up" if fc>0 else "Down") if vals["q"]<.05 and abs(fc)>=1 else "Other"
                items.append(dict(label=source[0],**vals,direction=direction,status=status))
    tested = [v for v in items if v["status"]=="tested"]
    if not tested:
        raise ValueError("无有效校正 p 值，请检查表达量与样本设计")
    interval = {"deseq2":"Wald 95% CI","edger":"QL F test，无直接 SE，不绘制区间"}.get(method,"moderated t 95% CI")
    summary = dict(engine=engine,reference=names[0],comparison=names[1],total=len(items),
                   tested=len(tested),excluded=len(items)-len(tested),
                   up=sum(v["direction"]=="Up" for v in tested),down=sum(v["direction"]=="Down" for v in tested),
                   missing_SE=sum(v["SE"] is None for v in tested),zero_q=sum(v["q"]==0 for v in tested),
                   interval=interval,R=version,packages=packages,
                   normalization={"deseq2":"median ratio","limma_log":"pre-normalized log2"}.get(method,"TMM"),
                   warnings=run.stderr.decode("utf8","replace").strip()[-1000:])
    note = f"{engine} · {names[1]} vs {names[0]} · {interval}。BH q < 0.05 且 |log2FC| ≥ 1。排除 {summary['excluded']} 行，见 status。"
    extra = {}
    if design is not None:
        extra["model"] = spec
        summary.update(groups=len(spec["groups"]),residual_df=len(pairs)-len(spec["columns"]),
                       adjustment="BH within contrast")
        note += " 校正范围为当前 Contrast 的完整检验族。"
        if spec.get("adjust"):
            summary["adjusted_for"] = " + ".join(spec["adjust"])
            note += " 固定效应控制 "+summary["adjusted_for"]+"。"
    return dict(method="volcano",items=items,summary=summary,note=note,**extra,
                samples=[[s,g,float(v)] for (g,s),v in zip(pairs,factors,strict=True)])
