"""Regression views from fitted tables only."""
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import norm

COLORS = {"color":("#11618A","#B4522A"),"muted":("#546E80","#906259"),"mono":("#242424","#747474")}


def plot(result,theme="color",view="original",grid=True):
    a,b = COLORS[theme]
    tables = result["tables"]
    kind = result["method"]
    logistic = kind=="logistic"
    partial = kind=="partial"
    fig,ax = plt.subplots(figsize=(6.2,4.3),layout="constrained")
    ax.spines[["right","top"]].set_visible(False)
    ax.set_axisbelow(True)
    if grid:
        ax.grid(color="#E8EDF1",lw=.7)
    if not partial:
        diag = np.asarray([r[1:] for r in tables["Diagnostics"][1:]],float)
        y,fitted,resid,leverage,cooks,x = diag.T
        outcome = tables["Summary"][2][1]
    if view in ("model_roc","calibration"):
        mode = dict(tables["Summary"][1:])["Validation"]
        ax.plot([0,1],[0,1],ls="--",lw=1,color="#798791")
        ax.set(xlim=(-.025,1.025),ylim=(-.025,1.025))
        if view=="model_roc":
            x,y = np.asarray([r[1:3] for r in tables["Curves"][1:]]).T
            ax.plot(x,y,color=a,lw=1.6)
            ax.scatter(*tables["Youden"][1][-2:],color=b,s=34,marker="D",label="Youden maximum")
            _,auc,l,h = tables["Validation"][1]
            label = f"[{l:.3f}, {h:.3f}]" if h>l else "CI degenerate"
            ax.set(xlabel="1 − specificity",ylabel="Sensitivity")
            ax.legend(loc="lower right",frameon=False,fontsize=8)
            title = "ROC · "+mode
            note = f"AUC {auc:.3f}  /  fixed-score bootstrap 95% CI {label}"
        else:
            n,u,v,low,high = np.asarray([r[1:] for r in tables["Calibration"][1:]]).T
            ax.errorbar(u,v,yerr=[np.maximum(0,v-low),np.maximum(0,high-v)],fmt="none",
                        lw=1,capsize=3,ecolor=a)
            ax.scatter(u,v,color=a,s=16+70*n/n.max(),zorder=3)
            ax.set(xlabel="Mean predicted probability",ylabel="Observed event rate")
            _,score,l,h = tables["Validation"][2]
            title = "Calibration · "+mode
            note = f"Wilson 95% CI  /  Brier {score:.3f}  /  dot size reflects bin count"
    elif view=="estimates":
        rows = tables["Coefficients"][2:]
        names = [r[0] for r in rows]
        est,lo,hi = np.asarray([r[1:4] for r in rows]).T
        ax.axvline(int(logistic),ls="--",lw=.8,color=b)
        ax.errorbar(est,range(len(est)),xerr=[est-lo,hi-est],fmt="o",color=a,capsize=3)
        ax.set_yticks(range(len(est)),names)
        ax.invert_yaxis()
        if logistic:
            ax.set_xscale("log")
            from matplotlib.ticker import NullFormatter,FixedLocator
            ticks = np.geomspace(min(lo.min(),1),max(hi.max(),1),5)
            ticks[np.argmin(abs(np.log(ticks)))] = 1
            ax.xaxis.set_major_locator(FixedLocator(ticks))
            ax.xaxis.set_major_formatter(lambda value,pos:f"{value:.3g}")
            ax.xaxis.set_minor_formatter(NullFormatter())
        ax.set_xlabel("Odds ratio · log scale" if logistic else "Coefficient")
        title,note = outcome+" · model estimates","95% CI  /  intercept in Coefficients table"
    elif view in ("prediction","original") and result.get("categorical"):
        curve = tables["Predictions"]
        labels = [r[0] for r in curve[1:]]
        fit,lo,hi,*pi = np.asarray([r[1:] for r in curve[1:]]).T
        positions = np.arange(len(labels))
        if pi:
            ax.vlines(positions,*pi,color=b,lw=1.2,label="95% prediction interval")
        ax.errorbar(positions,fit,yerr=[fit-lo,hi-fit],fmt="o",capsize=4,color=a,label="95% mean CI")
        ax.set_xticks(positions,labels,rotation=25,ha="right")
        ax.set(xlabel=curve[0][0],ylabel=("P("+outcome+" = 1)" if logistic else outcome))
        ax.legend(frameon=False,fontsize=8)
        title,note = "Adjusted estimates","Other predictors at means or reference levels"
    elif view=="residuals":
        for v in (-2,0,2):
            ax.axhline(v,ls="--" if v else "-",lw=.8,color=b if v else "#77818A")
        ax.scatter(fitted,resid,alpha=.68,s=18,color=a,lw=0)
        ax.set(xlabel="Fitted probability" if logistic else "Fitted value",ylabel="Standardized residual")
        title,note = "Residuals vs fitted","Guides at ±2  /  investigate patterns and extreme values"
    elif view=="influence":
        cutoff = 4/len(cooks)
        ax.axhline(cutoff,color=b,ls="--",lw=1)
        ax.vlines(np.arange(1,len(cooks)+1),0,cooks,color=a,lw=.8)
        ax.scatter(np.arange(1,len(cooks)+1),cooks,color=a,s=10)
        ax.set(xlabel="Observation index",ylabel="Cook’s distance")
        title,note = "Influence",f"4/n = {cutoff:.3g}  /  screening guide only"
    elif view=="qq":
        q = norm.ppf((np.arange(len(resid))+.5)/len(resid))
        ax.plot(q,q,ls="--",color=b,lw=1)
        ax.scatter(q,np.sort(resid),color=a,s=18,alpha=.7)
        ax.set(xlabel="Theoretical normal quantile",ylabel="Standardized residual")
        title,note = "Normal Q–Q","Reference line y = x"
    else:
        curve = tables["Predictions"]
        u,fit,lo,hi,*pi = np.asarray(curve[1:]).T
        if pi:
            ax.fill_between(u,*pi,color=a,alpha=.095,label="95% prediction interval")
            ax.plot(u,pi[0],u,pi[1],color=a,lw=.7,ls="--")
        ax.fill_between(u,lo,hi,color=a,alpha=.25,label="95% mean CI",gid="confidence-band")
        ax.plot(u,fit,color=a,lw=1.6)
        if partial:
            x,y = np.asarray([r[1:] for r in tables["Residuals"][1:]]).T
            xn,yn,r,l,h,p,*_ = tables["Correlation"][1]
            ax.scatter(x,y,s=17,color=b,alpha=.63,lw=0)
            ax.set(xlabel=xn+" · residual",ylabel=yn+" · residual")
            title,note = "Partial correlation",f"r = {r:.3f}  /  95% CI [{l:.3f}, {h:.3f}]  /  p = {p:.3g}"
        else:
            if "At means" not in tables:
                ax.scatter(x,y,s=16,color=b,alpha=.58,lw=0)
            else:
                ax.plot(x,np.full(len(x),.02),"|",transform=ax.get_xaxis_transform(),color=b,alpha=.35)
            ax.set(xlabel=curve[0][0],ylabel=("P("+outcome+" = 1)" if logistic else outcome))
            if logistic:
                ax.set_ylim(-.035,1.035)
            title = "Logistic regression" if logistic else "Linear regression"
            note = "Pointwise intervals"+("  /  others at means or reference levels" if "At means" in tables else "")
        ax.legend(frameon=False,fontsize=8)
    if result.get("robust") and view in ("prediction","original","estimates"):
        note += "  /  "+("HC0" if logistic else "HC3")
    ax.set_title(title,loc="left",weight="bold",fontsize=11,pad=10)
    fig.supxlabel(note,fontsize=8,color="#485665")
    return fig
