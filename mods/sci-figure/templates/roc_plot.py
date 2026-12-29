"""Empirical ROC and AUC plots using frozen DeLong intervals."""
import matplotlib.pyplot as plt
import numpy as np


def plot(result,theme="color",view="original",grid=True):
    tables = result["tables"]
    rows = tables["AUC"][1:]
    colors = ["#155B87","#BA4A23","#097759","#745285","#84651B","#A33C60","#008199","#53699B"]
    if theme=="mono":
        colors = ["#222","#666"]*4
    if theme=="muted":
        colors = ["#486B82","#AC6854","#457969","#765C87","#8E7430","#9D576E","#458897","#536694"]
    fig,ax = plt.subplots(figsize=(6.8,4.7),layout="constrained")
    ax.spines[["top","right"]].set_visible(False)
    ax.set_axisbelow(True)
    if grid:
        ax.grid(color="#E3E9ED",lw=.7)
    if view=="auc":
        ax.axvline(.5,color="#87909A",lw=.9,ls="--")
        ax.set_yticks(range(len(rows)),[row[0] for row in rows])
        ax.set_ylim(len(rows)-.5,-.5)
        ax.set(xlim=(-.03,1.03),xlabel="Area under the ROC curve")
    else:
        ax.plot([0,1],[0,1],"--",color="#90959A",lw=.85)
        ax.set(xlim=(-.02,1.02),ylim=(-.02,1.02),xlabel="1 − specificity",ylabel="Sensitivity")
    styles = ["-","--","-.",":",(0,(6,2,1,2)),(0,(2,2,5,2)),(0,(8,3)),(0,(3,1,1,1))]
    for i,(name,auc,lo,hi,*_) in enumerate(rows):
        label = f"{auc:.3f} "+(f"[{lo:.3f}, {hi:.3f}]" if lo is not None else "[CI unavailable]")
        if view=="auc":
            err = [[auc-lo],[hi-auc]] if lo is not None else None
            ax.errorbar(auc,i,xerr=err,fmt="o",capsize=3,color=colors[i])
            ax.text(1.01,i,label,transform=ax.get_yaxis_transform(),fontsize=8,va="center")
        else:
            points = np.array([r[1:3] for r in tables["Curves"][1:] if r[0]==name])
            ax.plot(*points.T,label=f"{name}  {label}",color=colors[i],ls=styles[i],lw=1.5)
            ax.scatter(*tables["Youden"][i+1][-2:],marker="D",s=24,color=colors[i],zorder=4)
    if view!="auc":
        ax.legend(frameon=False,loc="best",fontsize=8)
    ax.set_title("ROC · AUC with 95% CI",loc="left",fontsize=11,weight="bold")
    fig.supxlabel("DeLong intervals"+("  /  diamonds mark sample Youden maxima" if view!="auc" else ""),fontsize=8)
    return fig
