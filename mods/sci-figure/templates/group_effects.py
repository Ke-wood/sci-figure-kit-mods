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


VIEWS = {"points":"Raw data","box":"Box plot","violin":"Violin","raincloud":"Raincloud"}
THEMES = {
    "color": ["#0072B2","#D55E00","#008365","#995486","#866800","#48556C"],
    "muted": ["#365D78","#B05542","#31746A","#866888","#89652F","#626672"],
    "mono": ["#31363A"]*6,
}


def distribution(ax, x, values, color, view, points=True, layers=None, placement=None):
    start = len(ax._children)
    """Separate the distribution, individual observations and mean interval."""
    custom = layers is not None
    if custom:
        points = "points" in layers
        view = "raincloud" if "half" in layers else "violin"
    box = "box" in layers if custom else view in ("box","raincloud")
    cloud = "density" in layers if custom else view in ("raincloud","violin")
    if cloud and len(values)>=5 and np.ptp(values)>0:
        y = np.linspace(min(values),max(values),160)
        density = stats.gaussian_kde(values)(y)
        width = density/density.max()*(.32 if view=="raincloud" else .33)
        wing = (placement or {}).get("density",{}).get("wing")
        left = x if wing=="right" else x-width
        right = x if wing=="left" or (not wing and view=="raincloud") else x+width
        ax.fill_betweenx(y,left,right,
                         facecolor=color+"30",edgecolor=color,linewidth=.8,zorder=1)
    if box:
        edge = dict(color=color,linewidth=.85)
        centered = custom and not points and "no_center" in layers and "no_error" in layers
        box_x = x if centered else x-.07 if view=="raincloud" else x-.16
        ax.boxplot([values],positions=[box_x],
                   widths=.12 if view=="raincloud" else .26,manage_ticks=False,
                   patch_artist=True,showfliers=not points,
                   boxprops=dict(facecolor="white",edgecolor=color,linewidth=.95),
                   medianprops=dict(color="#161C20",linewidth=1.2),
                   whiskerprops=edge,capprops=edge,zorder=2)
    n = len(values)
    if box or view=="raincloud":
        offsets = np.linspace(.19,.40,n)
    else:
        offsets = np.r_[np.linspace(-.25,-.085,n//2),np.linspace(.085,.25,n-n//2)]
    jitter = np.random.default_rng(x).permutation(offsets)
    if points:
        ax.scatter(x+jitter,values,s=max(4,min(17,420/len(values))),color=color,
               alpha=.77 if len(values)<50 else .42,linewidths=.35,edgecolors="white",zorder=3)
    from matplotlib.collections import PathCollection, PolyCollection
    for artist in ax._children[start:]:
        artist.sf_role = ("points" if isinstance(artist,PathCollection) else
                          "density" if isinstance(artist,PolyCollection) else "box")
        if artist.sf_role=="box":
            artist.sf_anchor = box_x
        if artist.sf_role=="points":
            artist.sf_anchor = x+(.295 if box or view=="raincloud" else 0)
    return x+.09 if box or view=="raincloud" else x


def plot(data, result, out, ylabel, view="points", theme="color", group_colors=None, layers=None, placements=None):
    """Render saved estimates. With out=None the caller owns the live figure."""
    plt.rcParams.update({"font.size":8, "axes.spines.top":False, "axes.spines.right":False,
                         "pdf.fonttype":42, "svg.fonttype":"none", "axes.unicode_minus":False,
                         "font.sans-serif":["Microsoft YaHei","Noto Sans CJK SC","DejaVu Sans"],
                         "text.parse_math":False})
    height = max(92, 40 + 7*len(result["pairs"]))
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(183/25.4, height/25.4), layout="constrained")
    colors = THEMES[theme]
    for axis in (ax,bx):
        axis.tick_params(width=.7,length=3,color="#515A63")
        axis.spines[["left","bottom"]].set_linewidth(.7)
        axis.spines[["left","bottom"]].set_color("#515A63")
        axis.set_axisbelow(True)
    ax.grid(axis="y",linewidth=.45,color="#E7EBED")
    bx.grid(axis="x",linewidth=.45,color="#E7EBED")
    for i, (g, values) in enumerate(zip(result["groups"], data.values())):
        start = len(ax._children)
        color = (group_colors or {}).get(g["group"],colors[i])
        stack = (layers or {}).get(g["group"])
        if stack and "bar" in stack:
            ax.bar(i,g["mean"],width=.62,color=color,alpha=.32)
        before = len(ax.collections)
        center = distribution(ax,i,values,color,view,layers=stack,placement=(placements or {}).get(g["group"]))
        for artist in list(ax.collections)[before:]:
            artist.group_name = g["group"]
        marker = "no_center" not in (stack or [])
        if "no_error" not in (stack or []):
            ax.errorbar(center,g["mean"],yerr=[[g["mean"]-g["low"]],[g["high"]-g["mean"]]],
                        fmt="D" if marker else "none",color="#192931",mfc="white",ms=4,capsize=2.7,lw=1.1,zorder=5)
        elif marker:
            ax.plot(center,g["mean"],"D",color="#192931",mfc="white",ms=4,zorder=5)
        for artist in ax._children[start:]:
            if not hasattr(artist,"sf_role") and not hasattr(artist,"get_width"):
                artist.sf_anchor = center
            artist.sf_group = i
            artist.group_name = g["group"]
    ax.set_xticks(range(len(data)), [f"{g['group']}\n(n={g['n']})" for g in result["groups"]],
                  rotation=30 if max(map(len,data)) > 8 or len(data)>4 else 0)
    ax.set_xlim(-.5,len(data)-.5)
    ax.set_ylabel(ylabel)
    shown = ["no_error" not in (layers or {}).get(name,[]) for name in data]
    key = "   /   Mean (95% t CI)" if all(shown) else "   /   95% t CI where shown" if any(shown) else ""
    ax.set_title("A    "+("Custom layers" if layers else VIEWS[view])+key,loc="left",fontsize=9,weight="bold",pad=10)
    ax.set_xlabel(f"{result['test']}    F({result['df1']}, {result['df2']:.4g}) = "
                  f"{result['F']:.3g}    p = {result['p']:.3g}")
    bx.axvline(0, color="#8A969E", lw=.9, ls="--")
    labels = []
    for i, pair in enumerate(result["pairs"]):
        labels.append(f"{pair['left']} - {pair['right']}")
        accent = colors[2]
        bx.plot([pair["low"], pair["high"]], [i,i], lw=1.5, color=accent, gid=f"ci-horizontal-{i}")
        bx.plot(pair["difference"], i, "o", color=accent, mec="white", mew=.6, ms=6)
    bx.set_yticks(range(len(labels)), labels)
    bx.set_ylim(len(labels)-.5, -.5)
    bx.set_title("B    Mean differences (95% CI)", loc="left", fontsize=9,weight="bold",pad=10)
    bx.set_xlabel(result["posthoc"]+"   /   all pairs")
    if out is None:
        return fig
    for ext in ("png","pdf","svg"):
        fig.savefig(out/("groups."+ext), dpi=300)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("csv", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--equal-var", action="store_true", help="Assume a shared population variance")
    ap.add_argument("--ylabel", default="Response")
    ap.add_argument("--view",choices=VIEWS,default="points")
    ap.add_argument("--theme",choices=THEMES,default="color")
    args = ap.parse_args()
    raw = args.csv.read_bytes()
    data = read(raw)
    result = analyze(data,args.equal_var)
    result["input_sha256"] = hashlib.sha256(raw).hexdigest()
    result["ylabel"] = args.ylabel
    result.update(view=args.view,theme=args.theme)
    if args.view in ("raincloud","violin"):
        result["density"] = "Scott bandwidth, clipped to observed range, normalized by group"
        result["density_omitted"] = [name for name,v in data.items() if len(v)<5]
    receipt = json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False)
    args.out.mkdir(parents=True, exist_ok=False)
    (args.out/"stats.json").write_text(receipt,encoding="utf8")
    plot(data,result,args.out,args.ylabel,args.view,args.theme)


if __name__ == "__main__":
    main()
