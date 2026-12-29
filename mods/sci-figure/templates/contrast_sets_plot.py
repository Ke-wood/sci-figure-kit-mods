"""Views of frozen effect sizes. No pooled estimate for shared samples."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

PALETTE = {"color":("#16567A","#BE4C28"),"muted":("#566887","#A7665C"),"mono":("#202020","#888888")}


def short(name):
    return name if len(name)<=27 else name[:25]+"…"


def heatmap(fig,ax,r,colors,grid):
    rows = r["heat"]
    if not rows:
        ax.set_axis_off()
        ax.text(.5,.5,"No features match the filter",ha="center",transform=ax.transAxes)
        return "Contrast effects","No qualifying features"
    data = np.asarray([row[1:] for row in rows])
    limit = max(abs(data.min()),abs(data.max()),1.)
    ramp = LinearSegmentedColormap.from_list("effect",[colors[0],"#FAFAFA",colors[1]])
    image = ax.imshow(data,cmap=ramp,vmin=-limit,vmax=limit,aspect="auto",interpolation="nearest")
    fig.colorbar(image,ax=ax,shrink=.8,aspect=24,pad=.04,label="log2FC").outline.set_visible(False)
    step = max(1,int(np.ceil(len(rows)/30)))
    fig.matrix_rows = [row[0] for row in rows]
    ax.set_yticks(range(0,len(rows),step),fig.matrix_rows[::step])
    ax.set_xticks(range(len(r["names"])),[short(s) for s in r["names"]],rotation=35,ha="right",rotation_mode="anchor")
    if grid:
        ax.set_xticks(np.arange(.5,len(r["names"])-1),minor=True)
        ax.set_yticks(np.arange(.5,len(rows)-1),minor=True)
        ax.grid(which="minor",color="white",linewidth=.6)
    ax.tick_params(which="both",length=0)
    ax.spines[:].set_visible(False)
    if len(rows)<=16:
        for i,j in np.ndindex(data.shape):
            v = data[i,j]
            ax.text(j,i,f"{v:.2f}",color="white" if abs(v)>.7*limit else "#172735",
                    ha="center",va="center",fontsize=7)
    return "Contrast effects · "+r["summary"]["direction"],f"Top {len(rows)} of {r['summary']['union']}  /  ranked by hit count, then smallest BH q"


def forest(fig,ax,r,colors,grid):
    rows = r["forest"]
    ax.axvline(0,color="#768994",ls="--",lw=.8)
    if grid:
        ax.grid(axis="x",color="#EBEEF1",lw=.6)
    for i,(fc,q,lo,hi,_) in enumerate(rows):
        color = colors[int(fc>0)]
        if lo is not None:
            ax.errorbar(fc,i,xerr=[[fc-lo],[hi-fc]],fmt="none",ecolor=color,capsize=3,lw=1.1)
        ax.scatter(fc,i,color=color,s=34,marker="D" if abs(fc)>=1 and q<.05 else "o",zorder=3)
        ax.text(1.02,i,f"{fc:+.2f}   q={q:.2g}",ha="left",va="center",transform=ax.get_yaxis_transform(),fontsize=7)
    ax.set_yticks(range(len(rows)),[short(v) for v in r["names"]])
    ax.set_ylim(len(rows)-.45,-.55)
    ax.set_xlabel("log2 fold change")
    ax.margins(x=.12)
    note = "Pointwise 95% CI" if not r["summary"]["missing_CI"] else "CI unavailable for some or all estimates"
    return "Effect estimates · "+short(r["summary"]["focus"]),note+"  /  shared samples · no pooling"


def upset(fig,ax,r,colors,grid):
    ranked = sorted(r["regions"].items(),key=lambda pair:(-pair[1],pair[0]))
    n = len(r["names"])
    title = "UpSet · "+r["summary"]["direction"]
    if not ranked:
        ax.set_axis_off()
        ax.text(.5,.5,"No qualifying features",ha="center")
        return title,"No non-empty intersections"
    spec = fig.add_gridspec(2,1,height_ratios=[4,max(2,n*.65)],hspace=.03)
    ax.set_subplotspec(spec[0])
    dots = fig.add_subplot(spec[1],sharex=ax)
    dots.spines[:].set_visible(False)
    dots.tick_params(length=0)
    dots.set_ylim(n-.5,-.5)
    sizes = [sum(v for code,v in ranked if code[j]=="1") for j in range(n)]
    dots.set_yticks(range(n),[f"{short(name)}  ({size})" for name,size in zip(r["names"],sizes)])
    ax.set_xticks([])
    ax.set_ylabel("Exact intersection size")
    ax.set_ylim(0,ranked[0][1]*1.22)
    if grid:
        ax.grid(axis="y",color="#E5EAF0")
    from matplotlib.ticker import MaxNLocator
    ax.yaxis.set_major_locator(MaxNLocator(nbins=5,integer=True))
    shown = ranked[:15]
    ax.set_xlim(-.6,len(shown)-.4)
    for j in range(0,n,2):
        dots.axhspan(j-.48,j+.48,color="#F3F6F9",lw=0)
    for x,(code,count) in enumerate(shown):
        active = [j for j,b in enumerate(code) if b=="1"]
        color = colors[int(len(active)>1)]
        ax.bar(x,count,width=.68,color=color)
        ax.annotate(str(count),(x,count),xytext=(0,3),textcoords="offset points",ha="center")
        dots.scatter([x]*n,range(n),color="#D6DEE5",s=22)
        dots.plot([x]*len(active),active,"o-",color=color,lw=1.6,ms=5)
    return title,f"{len(shown)} of {len(ranked)} non-empty regions  /  set totals in parentheses"


def venn(fig,ax,r,colors,grid):
    from matplotlib.patches import Circle
    n = len(r["names"])
    if n not in (2,3):
        raise ValueError("Venn 支持 2–3 个对比，更多对比请使用 UpSet")
    centers = [(-.56,.29),(.56,.29),(0,-.64)][:n]
    positions = ({"10":(-.93,.29),"01":(.93,.29),"11":(0,.29)} if n==2 else
                 {"100":(-.99,.54),"010":(.99,.54),"001":(0,-1.07),
                  "110":(0,.76),"101":(-.56,-.39),"011":(.56,-.39),"111":(0,-.02)})
    ax.set_aspect("equal")
    ax.set_axis_off()
    ax.set_xlim(-1.72,1.72)
    ax.set_ylim(-1.99 if n==3 else -.85,1.71)
    for i,(center,color) in enumerate(zip(centers,(*colors,"#666666" if colors==PALETTE["mono"] else "#358475"))):
        from matplotlib.colors import to_rgba
        ax.add_patch(Circle(center,1,fc=to_rgba(color,.13),ec=color,lw=1.3))
        x,y = [(-.81,1.48),(.81,1.48),(0,-1.82)][i]
        ax.text(x,y,short(r["names"][i]),ha="center",va="center",fontsize=8)
    for code,(x,y) in positions.items():
        ax.text(x,y,str(r["regions"].get(code,0)),ha="center",va="center",weight="bold",fontsize=10)
    return "Venn · "+r["summary"]["direction"],"Exact region counts  /  schematic areas"


def plot(result,theme="color",view="original",grid=True):
    with plt.rc_context({"text.parse_math":False,"font.size":8,"font.sans-serif":["Microsoft YaHei","DejaVu Sans"]}):
        n = len(result["names"])
        size = (max(6.5,4+.62*n),max(4.6,min(12,2+.24*len(result["heat"]))))
        if view=="effects":
            size = (7,max(3.5,1.9+.55*n))
        if view in ("upset","venn"):
            size = (7,4.8 if view=="venn" else 3.2+.31*n)
        fig,ax = plt.subplots(figsize=size,layout="constrained")
        ax.spines[["top","right"]].set_visible(False)
        ax.set_axisbelow(True)
        title,note = {"effects":forest,"venn":venn,"upset":upset}.get(view,heatmap)(fig,ax,result,PALETTE[theme],grid)
        fig.suptitle(title,x=.02,ha="left",fontsize=11,weight="bold",color="#1E3340")
        fig.supxlabel(note,x=.02,ha="left",fontsize=7.5,color="#435666")
        return fig
