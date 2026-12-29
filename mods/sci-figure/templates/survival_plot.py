"""Survival figures reconstructed from frozen risk sets and HR estimates."""
import matplotlib.pyplot as plt
import numpy as np

COLORS = {"color":["#135A88","#BF5225","#127864","#795488","#A37613","#963553"],
          "muted":["#486B82","#AC6854","#457969","#765C87","#8E7430","#9D576E"],
          "mono":["#222","#555","#444","#111","#777","#666"]}


def plot(result,theme="color",view="original",grid=True):
    tables = result["tables"]
    colors = COLORS[theme]
    if result["method"]=="cox":
        rows = tables["Hazard ratios"][1:]
        fig,ax = plt.subplots(figsize=(6,max(3.6,.42*len(rows)+1.5)),layout="constrained")
        hr,lo,hi = np.asarray([r[1:4] for r in rows]).T
        ax.axvline(1,ls="--",lw=.8,color=colors[1])
        ax.errorbar(hr,range(len(hr)),xerr=[hr-lo,hi-hr],fmt="o",color=colors[0],capsize=3)
        ax.set_xscale("log")
        from matplotlib.ticker import NullFormatter,FixedLocator
        ticks = np.geomspace(min(lo.min(),1),max(hi.max(),1),5)
        ticks[np.argmin(abs(np.log(ticks)))] = 1
        ax.xaxis.set_major_locator(FixedLocator(ticks))
        ax.xaxis.set_major_formatter(lambda v,pos:f"{v:.3g}")
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.set_yticks(range(len(hr)),[r[0] for r in rows])
        ax.set_ylim(len(hr)-.5,-.5)
        ax.set_xlabel("Hazard ratio · log scale")
        for i,(name,h,l,u,*_) in enumerate(rows):
            ax.text(1.02,i,f"{h:.2g} [{l:.2g}, {u:.2g}]",transform=ax.get_yaxis_transform(),va="center",fontsize=8)
        ax.set_title("Cox proportional hazards",loc="left",weight="bold",fontsize=11)
        fig.supxlabel(f"95% Wald CI  /  {tables['Summary'][2][1]} events  /  Efron ties",fontsize=8)
    else:
        groups = tables["Groups"][1:]
        n = len(groups)
        fig,(ax,counts) = plt.subplots(2,1,sharex=True,figsize=(6.5,4.5+n*.32),
                                       height_ratios=[4,.45*n],layout="constrained")
        ticks = result["ticks"]
        counts.set_xticks(ticks,tables["At risk"][0][1:])
        counts.set_xlabel(result["time"])
        counts.set_yticks(range(n),[row[0] for row in groups],fontsize=8)
        counts.set_ylim(n-.5,-.5)
        counts.set_title("Number at risk",loc="left",fontsize=9)
        counts.spines[:].set_visible(False)
        counts.tick_params(length=0)
        styles = ["-","--","-.",":",(0,(5,2,1,2)),(0,(2,2,5,2))]
        end = max(row[1] for row in tables["Survival"][1:])
        for i,(name,*_) in enumerate(groups):
            color = colors[i]
            rows = [r for r in tables["Survival"][1:] if r[0]==name]
            t = [0]+[r[1] for r in rows]
            s = [1]+[r[5] for r in rows]
            ax.step(t,s,where="post",label=name,color=color,lw=1.6,ls=styles[i])
            lower,upper = [[1]+[r[j] if r[j] is not None else r[5] for r in rows] for j in (6,7)]
            ax.fill_between(t,lower,upper,step="post",color=color,alpha=.13,gid="confidence-band")
            censored = [r for r in rows if r[4]]
            ax.scatter([r[1] for r in censored],[r[5] for r in censored],marker="+",color=color,s=24,linewidths=.9)
            for x,count in zip(ticks,tables["At risk"][i+1][1:]):
                counts.text(x,i,str(count),color=color,ha="center",va="center",fontsize=8)
        ax.legend(frameon=False,loc="best",fontsize=8,ncol=1 if n<4 else 2)
        ax.set(xlim=(-end*.035,end*1.035),ylim=(-.03,1.04),ylabel="Survival probability")
        ax.set_title("Kaplan–Meier",loc="left",weight="bold",fontsize=11)
        note = "95% CI where estimable  /  + censored"
        if "Log-rank" in tables:
            p = tables["Log-rank"][1][2]
            note += f"  /  log-rank p = {p:.3g}" if p is not None else "  /  log-rank unavailable"
        fig.supxlabel(note,fontsize=8)
    ax.spines[["top","right"]].set_visible(False)
    ax.set_axisbelow(True)
    if grid:
        ax.grid(color="#E3E9ED",lw=.7)
    return fig
