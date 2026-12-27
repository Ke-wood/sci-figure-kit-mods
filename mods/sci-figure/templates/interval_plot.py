"""Render estimates and source bounds. This renderer performs no inference."""
import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator


def load(raw):
    rows = []
    reader = csv.DictReader(io.StringIO(raw.decode("utf-8-sig")),strict=True)
    if not reader.fieldnames or not {"label","estimate","low","high","interval"} <= set(reader.fieldnames):
        raise ValueError("Missing interval columns")
    if len(set(reader.fieldnames)) != len(reader.fieldnames):
        raise ValueError("Repeated column name")
    for item in reader:
        label, kind = item["label"].strip(), item["interval"].strip()
        point, lo, hi = (float(item[key]) for key in ("estimate","low","high"))
        if (not label or not kind or not lo <= point <= hi or not math.isfinite(lo)
                or (not math.isfinite(hi) and not kind.startswith("Conditional OR,"))):
            raise ValueError(f"Invalid interval for {label}")
        rows.append((label,point,lo,hi,kind))
    if not rows or len(set(r[4] for r in rows))!=1 or len(set(r[0] for r in rows))!=len(rows):
        raise ValueError("Use distinct labels and one interval definition per file")
    return rows


def render(rows, out, reference=None):
    """Reuse the supplied bounds. With out=None return an unsaved figure."""
    plt.rcParams.update({"font.size":8,"axes.spines.top":False,"axes.spines.right":False,
                         "pdf.fonttype":42,"svg.fonttype":"none","text.parse_math":False,
                         "font.sans-serif":["Microsoft YaHei","Noto Sans CJK SC","DejaVu Sans"],
                         "axes.unicode_minus":False})
    kind = rows[0][4]
    fig, ax = plt.subplots(figsize=(183/25.4, (40+8*len(rows))/25.4), layout="constrained")
    if kind.startswith("Degree threshold"):
        ax.xaxis.set_major_locator(MaxNLocator(integer=True,min_n_ticks=1))
    if reference is not None:
        ax.axvline(reference,color="#87959F",lw=.9,ls="--")
    for i, (_,point,lo,hi,_) in enumerate(rows):
        if math.isfinite(hi):
            ax.plot([lo,hi],[i,i],lw=1.6,color="#137E78",gid=f"ci-horizontal-{i}")
        else:
            ax.annotate("",xy=(.99,i),xycoords=("axes fraction","data"),xytext=(lo,i),
                        textcoords="data",arrowprops=dict(arrowstyle="->",color="#137E78"))
        if math.isfinite(point):
            ax.plot(point,i,"o",color="#064F54",ms=5,gid=f"ci-point-{i}")
        ax.text(1.04,i,f"{point:.4g}   [{lo:.4g}, {hi:.4g}]",
                transform=ax.get_yaxis_transform(),va="center")
    ax.update_datalim([(r[2],i) for i,r in enumerate(rows)])
    ax.autoscale_view()
    ax.set_yticks(range(len(rows)),[r[0] for r in rows])
    ax.set_ylim(len(rows)-.5,-.5)
    ax.set_title(kind,loc="left",fontsize=9,pad=12)
    ax.grid(axis="x",color="#E7ECEF",lw=.5)
    ax.set_axisbelow(True)
    if out is None:
        return fig
    for ext in ("png","pdf","svg"):
        fig.savefig(out.with_suffix("."+ext),dpi=300)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("csv",type=Path)
    ap.add_argument("out",type=Path)
    ap.add_argument("--reference",type=float)
    args = ap.parse_args()
    if args.reference is not None and not math.isfinite(args.reference):
        ap.error("Non-finite reference")
    raw = args.csv.read_bytes()
    rows = load(raw)
    if rows[0][4].startswith("Conditional OR,") and args.reference is None:
        args.reference = 1
    args.out.mkdir(parents=True,exist_ok=False)
    for i in range(0,len(rows),16):
        render(rows[i:i+16],args.out/f"intervals-{1+i//16:03d}",args.reference)
    receipt = dict(input_sha256=hashlib.sha256(raw).hexdigest(),rows=len(rows),
                   interval=rows[0][4],reference=args.reference)
    (args.out/"plot.json").write_text(json.dumps(receipt,ensure_ascii=False,indent=2),"utf8")


if __name__ == "__main__":
    main()
