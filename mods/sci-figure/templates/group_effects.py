"""Independent groups, two-sided all-pairs intervals. Requires SciPy >= 1.16."""
import argparse
import csv
import hashlib
import io
import itertools
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy
from scipy import stats


def read(raw):
    data = {}
    reader = csv.reader(io.StringIO(raw.decode("utf-8-sig")), strict=True)
    if next(reader, None) != ["group", "value"]:
        raise ValueError("Expected exactly group,value")
    for i, row in enumerate(reader, 2):
        if len(row) != 2 or not row[0].strip() or not np.isfinite(float(row[1])):
            raise ValueError(f"Invalid measurement on row {i}")
        data.setdefault(row[0].strip(), []).append(float(row[1]))
    if not 2 <= len(data) <= 6:
        raise ValueError("Use 2 to 6 independent groups per panel")
    for name, values in data.items():
        if len(values) < 2 or np.ptp(values) == 0:
            raise ValueError(f"{name}: require >= 2 observations and positive variance")
    return data


def analyze(data, pooled=False):
    names = list(data)
    samples = list(data.values())
    omnibus = stats.f_oneway(*samples, equal_var=pooled)
    post = stats.tukey_hsd(*samples, equal_var=pooled)
    ci = post.confidence_interval(confidence_level=.95)
    pairs = []
    for i, j in itertools.combinations(range(len(names)), 2):
        pairs.append(dict(left=names[j], right=names[i], difference=float(post.statistic[j,i]),
                          low=float(ci.low[j,i]), high=float(ci.high[j,i]),
                          p_adjusted=float(post.pvalue[j,i])))
    groups = []
    for name, values in data.items():
        mean = float(np.mean(values))
        half = float(stats.t.ppf(.975, len(values)-1) * stats.sem(values))
        groups.append(dict(group=name, n=len(values), mean=mean, low=mean-half, high=mean+half))
    k = len(samples)
    n = np.array([len(s) for s in samples])
    if pooled:
        df2 = float(n.sum()-k)
    else:
        weights = n / np.array([np.var(s, ddof=1) for s in samples])
        df2 = float((k*k-1)/(3*np.sum((1-weights/weights.sum())**2/(n-1))))
    return dict(test="One-way ANOVA" if pooled else "Welch's ANOVA", df1=k-1, df2=df2,
                F=float(omnibus.statistic), p=float(omnibus.pvalue),
                posthoc="Tukey HSD / Kramer" if pooled else "Games-Howell",
                groups=groups, pairs=pairs, scipy=scipy.__version__)


def plot(data, result, out, ylabel):
    plt.rcParams.update({"font.size":8, "axes.spines.top":False, "axes.spines.right":False,
                         "pdf.fonttype":42, "svg.fonttype":"none", "axes.unicode_minus":False,
                         "font.sans-serif":["Microsoft YaHei","Noto Sans CJK SC","DejaVu Sans"],
                         "text.parse_math":False})
    height = max(86, 36 + 7*len(result["pairs"]))
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(183/25.4, height/25.4), layout="constrained")
    colors = ["#0072B2","#D55E00","#008365","#995486","#866800","#48556C"]
    for i, (g, values) in enumerate(zip(result["groups"], data.values())):
        offsets = np.random.default_rng(i).permutation(np.linspace(-.19,.19,len(values)))
        ax.scatter(i+offsets, values, s=16, color=colors[i], alpha=.68, edgecolors="none")
        ax.errorbar(i,g["mean"],yerr=[[g["mean"]-g["low"]],[g["high"]-g["mean"]]],
                    fmt="D", color="#192931", mfc="white", ms=5, capsize=4, lw=1.4)
    ax.set_xticks(range(len(data)), [f"{g['group']}\n(n={g['n']})" for g in result["groups"]],
                  rotation=30 if max(map(len,data)) > 8 or len(data)>4 else 0)
    ax.set_xlim(-.5,len(data)-.5)
    ax.set_ylabel(ylabel)
    ax.set_title("A   Observations and mean (95% t CI)", loc="left", fontsize=9)
    ax.set_xlabel(f"{result['test']}    F({result['df1']}, {result['df2']:.4g}) = "
                  f"{result['F']:.3g}    p = {result['p']:.3g}")
    bx.axvline(0, color="#8A969E", lw=.9, ls="--")
    labels = []
    for i, pair in enumerate(result["pairs"]):
        labels.append(f"{pair['left']} - {pair['right']}")
        bx.plot([pair["low"], pair["high"]], [i,i], lw=1.6, color="#007966")
        bx.plot(pair["difference"], i, "o", color="#004C44", ms=5)
    bx.set_yticks(range(len(labels)), labels)
    bx.set_ylim(len(labels)-.5, -.5)
    bx.set_title("B   Mean differences (95% CI)", loc="left", fontsize=9)
    bx.set_xlabel(result["posthoc"]+"   /   all pairs")
    for ext in ("png","pdf","svg"):
        fig.savefig(out/("groups."+ext), dpi=300)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("csv", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--equal-var", action="store_true", help="Assume a shared population variance")
    ap.add_argument("--ylabel", default="Response")
    args = ap.parse_args()
    raw = args.csv.read_bytes()
    data = read(raw)
    result = analyze(data,args.equal_var)
    result["input_sha256"] = hashlib.sha256(raw).hexdigest()
    result["ylabel"] = args.ylabel
    receipt = json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False)
    args.out.mkdir(parents=True, exist_ok=False)
    (args.out/"stats.json").write_text(receipt,encoding="utf8")
    plot(data,result,args.out,args.ylabel)


if __name__ == "__main__":
    main()
