"""Publication views for differential, inverse-variance and ORA summaries."""
from math import log10
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
from matplotlib.ticker import PercentFormatter

PALETTES = {"color":("#12658A","#BC4926","#8899A3"),"muted":("#506486","#A05B53","#A1ACAF"),
            "mono":("#151515","#595959","#B5B5B5")}


def ma(ax,r,palette):
    s = r["summary"]
    engine = s["engine"]
    rows = [t for t in r["items"] if t["status"]=="tested"]
    ax.axhline(0,color="#4B6270",lw=.75)
    for y in (-1,1):
        ax.axhline(y,color="#8998A3",ls="--",lw=.65)
    for direction,color,marker in (("Other",palette[2],"o"),("Down",palette[0],"v"),("Up",palette[1],"^")):
        group = [t for t in rows if t["direction"]==direction]
        if not group:
            continue
        x = np.array([t["abundance"] for t in group])
        if engine=="DESeq2":
            x = np.log2(1+x)
        y = np.array([t["log2FC"] for t in group])
        dense = len(rows)>2000
        if not s["missing_SE"]:
            errors = [y-np.asarray([t["lower95"] for t in group]),
                      np.asarray([t["upper95"] for t in group])-y]
            bars = ax.errorbar(x,y,yerr=errors,fmt="none",ecolor=color,elinewidth=.6,
                               alpha=.15 if direction=="Other" else .55)
            for line in bars.lines[2]:
                line.set_rasterized(dense)
        ax.scatter(x,y,color=color,marker=marker,s=10 if direction=="Other" else 22,alpha=.8,
                   linewidths=.2,edgecolors="white",label=f"{direction} ({len(y)})",rasterized=dense,zorder=3)
    ax.legend(frameon=False,loc="upper left",bbox_to_anchor=(1,1))
    ax.set_xlabel({"DESeq2":"log2(baseMean + 1)","limma":"Mean log2 expression",
                   "edgeR QL":"Average logCPM","limma-voom":"Mean voom logCPM"}[engine])
    ax.set_ylabel(f"log2 fold change · {s['comparison']} vs {s['reference']}")
    interval = "QL F test · no SE" if s["missing_SE"] else s["interval"]
    return engine+" · MA plot",f"|log2FC| ≥ 1 · BH q < 0.05  /  {interval}"


def volcano(ax,r,palette,view):
    if view=="ma" and "engine" in r["summary"]:
        return ma(ax,r,palette)
    rows = [v for v in r["items"] if v.get("status","tested")=="tested"]
    ceiling = max([2.]+[-log10(t["q"]) for t in rows if t["q"]>0])+1
    def y(t):
        return -log10(t["q"]) if t["q"] else ceiling
    for pos in (-1,1):
        ax.axvline(pos,color="#74838B",lw=.7,ls="--")
    ax.axhline(-log10(.05),color="#74838B",lw=.7,ls="--")
    for key,color,marker in (("Other",palette[2],"o"),("Down",palette[0],"v"),("Up",palette[1],"^")):
        group = [v for v in rows if v["direction"]==key]
        if not group:
            continue
        with_se = [v for v in group if v["SE"] is not None]
        if with_se:
            ax.errorbar([v["log2FC"] for v in with_se],[y(v) for v in with_se],
                        xerr=[v["upper95"]-v["log2FC"] for v in with_se],fmt="none",
                        ecolor=color,elinewidth=.65,alpha=.28 if key=="Other" else .65)
        ax.scatter([t["log2FC"] for t in group],[y(t) for t in group],s=11 if key=="Other" else 24,
                   marker=marker,color=color,alpha=.62 if key=="Other" else .92,
                   lw=.25,edgecolors="white",label=f"{key} ({len(group)})",zorder=3)
    if view!="plain":
        for direction in ("Up","Down"):
            group = sorted((v for v in rows if v["direction"]==direction),key=lambda v:v["q"])
            if group:
                t = group[0]
                ax.annotate(t["label"],(t["log2FC"],y(t)),xytext=(0,7),textcoords="offset points",
                            ha="center",fontsize=8,weight="bold")
    ax.set_xlabel("log2 fold change")
    ax.set_ylabel("−log10 (BH q)")
    ax.set_ylim(-.08,max(2.,max(map(y,rows))*1.19))
    ax.legend(frameon=False,loc="upper left",bbox_to_anchor=(1,1))
    note = "|log2FC| ≥ 1 · q < 0.05"
    if r["summary"]["missing_SE"]<len(rows):
        note += "  /  95% CI where SE supplied"
    if r["summary"]["missing_SE"]:
        note += f"  /  no SE: {r['summary']['missing_SE']}"
    if r["summary"]["zero_q"]:
        note += f"  /  q=0 at {ceiling:.2g}"
    if len(rows)>2000:
        for collection in ax.collections:
            collection.set_rasterized(True)
    if "engine" in r["summary"]:
        s = r["summary"]
        ax.set_xlabel(f"log2 fold change  ·  {s['comparison']} vs {s['reference']}")
        note = "|log2FC| ≥ 1 · BH q < 0.05  /  " + ("QL F test · no SE" if s["missing_SE"] else s["interval"])
        if s["zero_q"]:
            note += f"  /  q=0 at {ceiling:.2g}"
        return s["engine"]+" · Volcano plot",note
    return "Volcano plot",note


def forest(ax,r,palette,view):
    rows,s = r["items"],r["summary"]
    key = "fixed" if view=="fixed" else "random"
    y = np.arange(len(rows))
    effect = np.array([t["effect"] for t in rows])
    w = np.array([t["weight_"+key] for t in rows])
    ax.axvline(0,ls="--",lw=.8,color="#687C87")
    ax.errorbar(effect,y,xerr=[t["upper95"]-t["effect"] for t in rows],
                fmt="none",ecolor=palette[0],capsize=2,lw=1.1)
    ax.scatter(effect,y,s=110*w/w.max(),marker="s",color=palette[0],edgecolors="white",lw=.45,zorder=3)
    k = len(rows)+.45
    ax.axhline(k-.8,color="#BFCAD0",lw=.7)
    ax.add_patch(Polygon([(s[key+"_low"],k),(s[key],k-.34),(s[key+"_high"],k),(s[key],k+.34)],
                         color=palette[1]))
    ax.set_yticks([*y,k],[t["label"] for t in rows]+["Pooled"])
    ax.set_ylim(k+.7,-.8)
    ax.set_xlabel("Effect · 95% CI")
    return ("Fixed-effect model" if key=="fixed" else "Random-effects model · DL",
            f"Area ∝ weight  /  I² = {s['I2']:.1f}%   τ² = {s['tau2']:.3g}   Q p = {s['p_Q']:.3g}")


def term_text(value,index):
    name = value.replace("_"," ")
    return name if len(name)<=31 else f"{index+1}. {name[:26]}…"


def enrich(ax,r,palette,view):
    rows = sorted(r["items"],key=lambda v:(v["q"],v["p"],-v["fold"]))[:15]
    y = np.arange(len(rows))
    labels = [term_text(v["label"],i) if r["method"]=="ora" else v["label"] for i,v in enumerate(rows)]
    ax.set_yticks(y,labels)
    ax.set_ylim(len(rows)-.38,-.65)
    x = np.array([v["ratio"] for v in rows])
    if view=="bars":
        ax.barh(y,x,height=.55,color=palette[2],alpha=.35)
    ax.axvline(0,lw=.6,color="#637582")
    for significant,color,marker in ((False,palette[2],"o"),(True,palette[0],"D")):
        idx = [i for i,v in enumerate(rows) if (v["q"]<.05)==significant]
        if not idx:
            continue
        a = x[idx]
        lo = np.minimum(a,[rows[i]["lower95"] for i in idx])
        hi = np.maximum(a,[rows[i]["upper95"] for i in idx])
        ax.errorbar(a,idx,xerr=[a-lo,hi-a],fmt="none",ecolor=color,capsize=2,lw=1.1)
        ax.scatter(a,idx,s=32,marker=marker,color=color,edgecolors="white",lw=.5,zorder=3)
    for i,v in enumerate(rows):
        ax.text(1.03,i,f"{v['hits']}/{v['selected']}   q={v['q']:.2g}",transform=ax.get_yaxis_transform(),
                ha="left",va="center",fontsize=7)
    ax.xaxis.set_major_formatter(PercentFormatter(1))
    ax.set_xlabel("Hit proportion · Wilson 95% CI")
    return "Over-representation analysis",f"Top {len(rows)} of {len(r['items'])}  /  diamond: BH q < 0.05"


def gsea(ax,r,palette,view):
    def fdr(t):
        return format(t["FDR"],".2g") if t["FDR"] else "0*"
    if view=="curve":
        t = r["items"][0]
        y = np.r_[0,r["curve"]]
        x = np.arange(len(y))
        color = palette[0 if t["NES"]>0 else 1]
        ax.fill_between(x,y,0,color=color,alpha=.13)
        ax.plot(x,y,color=color,lw=1.4)
        ax.axhline(0,color="#657684",lw=.7)
        ax.vlines(np.asarray(r["positions"])+1,0,.06,transform=ax.get_xaxis_transform(),
                  color=color,lw=.7)
        ax.set_xlabel("Rank in full tested list")
        ax.set_ylabel("Running enrichment score")
        ax.set_xlim(0,len(y)-1)
        note = f"NES {t['NES']:.2f}  /  FDR {fdr(t)}  /  ticks: hits"
        if not t["FDR"]:
            note += "  /  *zero estimate (1,000 permutations)"
        return "GSEA · "+term_text(t["label"],0),note
    rows = r["items"][:15]
    idx = np.arange(len(rows))
    colors = [palette[0 if t["NES"]>0 else 1] for t in rows]
    ax.barh(idx,[t["NES"] for t in rows],height=.56,color=colors)
    ax.axvline(0,color="#657684",lw=.7)
    ax.set_yticks(idx,[term_text(t["label"],i) for i,t in enumerate(rows)])
    ax.invert_yaxis()
    for i,t in enumerate(rows):
        ax.text(1.02,i,f"FDR {fdr(t)}",transform=ax.get_yaxis_transform(),va="center",fontsize=7)
    ax.set_xlabel("Normalized enrichment score")
    note = f"Top {len(rows)} of {len(r['items'])}  /  1,000 gene set permutations"
    if any(not t["FDR"] for t in rows):
        note += "  /  *zero estimate"
    return "Preranked GSEA",note


def plot(result,theme="color",view="original",grid=True):
    method = result["method"]
    n = len(result["items"])
    height = {"gsea":4.5 if view=="curve" else max(3.8,1.8+min(n,15)*.33),"ora":max(3.8,1.8+min(n,15)*.33),"volcano":4.7,"forest":max(3.8,1.9+n*.31),"enrich":max(3.8,1.8+min(n,15)*.33)}[method]
    with plt.rc_context({"font.size":8,"font.sans-serif":["Microsoft YaHei","DejaVu Sans"],"text.parse_math":False}):
        fig,ax = plt.subplots(figsize=(7,height),layout="constrained")
        ax.spines[["top","right"]].set_visible(False)
        ax.set_axisbelow(True)
        if grid:
            ax.grid(axis="both" if method=="volcano" else "x",color="#E2E7EB",lw=.55)
        title,note = {"volcano":volcano,"forest":forest,"enrich":enrich,"ora":enrich,"gsea":gsea}[method](ax,result,PALETTES[theme],view)
        if method in ("ora","gsea"):
            title = result["summary"].get("library","GMT")+" · "+title
            if method=="ora":
                note = result["summary"]["direction"]+"  /  "+note
        if result.get("model",{}).get("adjust"):
            title += " · adjusted"
        fig.suptitle(title,x=.02,ha="left",fontsize=11,weight="bold",color="#193749")
        fig.supxlabel(note,x=.02,ha="left",fontsize=7.5,color="#405568")
        return fig
