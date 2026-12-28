"""Publication views drawn solely from matrix_stats output."""
import numpy as np
from matplotlib import pyplot as plt
from matplotlib.colors import LinearSegmentedColormap


PALETTES = {"color":("#14648C","#BD481E"),"muted":("#4C567B","#9A5649"),
            "mono":("#151515","#BBBBBB")}


def heat(fig,ax,data,labels,rows,theme,label,limit,grid,cax=None):
    low,high = PALETTES[theme]
    ramp = ["#222222","#EDEDED"] if theme=="mono" else [low,"#F8FAFB",high]
    image = ax.imshow(data,cmap=LinearSegmentedColormap.from_list("signed",ramp),
                      vmin=-limit,vmax=limit,aspect="auto",interpolation="nearest")
    x,y = np.arange(len(labels)),np.arange(len(rows))
    ax.set_xticks(x,labels,rotation=37,ha="right",rotation_mode="anchor")
    step = max(1,int(np.ceil(len(rows)/32)))
    ax.set_yticks(y[::step],rows[::step])
    ax.tick_params(length=0,pad=5)
    ax.spines[:].set_visible(False)
    if grid:
        ax.set_xticks(x[:-1]+.5,minor=True)
        ax.set_yticks(y[:-1]+.5,minor=True)
        ax.grid(which="minor",color="white",linewidth=.5)
        ax.tick_params(which="minor",length=0)
    bar = fig.colorbar(image,ax=ax,cax=cax,shrink=.72,aspect=23,pad=.025)
    bar.set_label(label)
    bar.outline.set_visible(False)
    return image


def correlate(r,theme,view,grid):
    names = r["variables"]
    p = len(names)
    data = np.array(r["correlation"])
    size = min(11,max(6.6,p*1.05))
    fig,ax = plt.subplots(figsize=(size,size*.84),layout="constrained")
    rank = r["method"]=="spearman"
    im = heat(fig,ax,np.ma.masked_array(data,mask=np.eye(p,dtype=bool)),names,names,theme,
              "Spearman ρ" if rank else "Pearson r",1,grid)
    ax.set_facecolor("#E9EFF1")
    if p<=12:
        for k in range(p):
            ax.text(k,k,"1",ha="center",va="center",fontsize=7,color="#526372")
    ci = view!="coefficients" and p<=7
    qkey = "q_perm" if "permutations" in r else "q"
    for pair in r["pairs"]:
        i,j = names.index(pair["first"]),names.index(pair["second"])
        for y,x in ((i,j),(j,i)):
            val = data[y,x]
            rgb = np.array(im.cmap(im.norm(val))[:3])
            linear = np.where(rgb<=.04045,rgb/12.92,((rgb+.055)/1.055)**2.4)
            color = "black" if linear@[.2126,.7152,.0722]>.18 else "white"
            star = "*" if pair[qkey]<.05 else ""
            text = f"{val:.2f}"+star if p<=12 else star
            if ci and x>y:
                a,b = pair["lower95"],pair["upper95"]
                text = f"[{a:.2f},\n{b:.2f}]" if a is not None else "NA"
            if text:
                ax.text(x,y,text,ha="center",va="center",fontsize=8 if p<=8 else 7,color=color)
    note = "Upper triangle · 95% CI" if ci else "95% CI in Pairs"
    return fig, note+"    /    * BH "+("permutation " if qkey=="q_perm" else "")+"q < 0.05"


def clustered(r,theme,view,grid):
    a,b = r["row_order"],r["col_order"]
    rows = [r["ids"][i] for i in a]
    labels = [r["variables"][i] for i in b]
    z = np.array(r["z"])[np.ix_(a,b)]
    fig = plt.figure(figsize=(min(12,6+.32*len(b)),min(11,4+.21*len(a))),layout="constrained")
    gs = fig.add_gridspec(2,3,width_ratios=[1,6,.16],height_ratios=[1,5])
    ax = fig.add_subplot(gs[1,1])
    heat(fig,ax,z,labels,rows,theme,"Column z",max(1.,np.abs(z).max()),grid,fig.add_subplot(gs[1,2]))
    col = fig.add_subplot(gs[0,1])
    row = fig.add_subplot(gs[1,0])
    # Explicit limits give the tree and the heatmap identical leaf coordinates.
    for axis,key in ((col,"col"),(row,"row")):
        tree = np.array(r[key+"_linkage"])
        order = r[key+"_order"]
        loc = {leaf:(i,0.) for i,leaf in enumerate(order)}
        for k,(u,v,h,_) in enumerate(tree):
            x,hx = loc[int(u)]
            y,hy = loc[int(v)]
            loc[len(order)+k] = ((x+y)/2,h)
            xx,yy = [x,x,y,y],[hx,h,h,hy]
            if key=="col":
                axis.plot(xx,yy,color="#425463",lw=.85)
                support = r["support"][k]
                if support is not None and len(b)<=12:
                    axis.text((x+y)/2,h,f"{support:.0%}",fontsize=7,ha="center",va="bottom",
                              bbox=dict(facecolor="white",edgecolor="none",pad=.25))
            else:
                axis.plot(yy,xx,color="#425463",lw=.65)
        axis.set_axis_off()
    col.set_xlim(-.5,len(b)-.5)
    col.set_ylim(0,max(.01,max(t[2] for t in r["col_linkage"])*1.28))
    row.set_ylim(len(a)-.5,-.5)
    row.invert_xaxis()
    ax.yaxis.tick_right()
    fig.matrix_rows = rows
    ax.tick_params(axis="y",pad=3)
    note = "Average linkage · Euclidean  /  variable support in Branches"
    if len(rows)>32:
        note += "  /  sampled labels"
    return fig,note


def principal(r,theme,view,grid):
    names = r["variables"]
    pct = 100*np.array(r["variance_ratio"])
    c,d = PALETTES[theme]
    fig,ax = plt.subplots(figsize=(6.8,max(4.5,len(names)*.31) if view=="loadings" else 4.7),
                          layout="constrained")
    ax.spines[["top","right"]].set_visible(False)
    ax.set_axisbelow(True)
    if grid:
        ax.grid(color="#E4E9EC",lw=.5)
    if view=="scree":
        idx = np.arange(1,len(pct)+1)
        ax.plot(idx,pct,color=c,lw=1.25,marker="o",ms=5,zorder=4)
        valid = r["lower95"][0] is not None
        if valid:
            lo,hi = 100*np.array(r["lower95"]),100*np.array(r["upper95"])
            ax.vlines(idx,lo,hi,color=c,lw=1.25)
            ax.scatter(np.tile(idx,2),np.r_[lo,hi],color=c,marker="_",s=58)
        ax.set(xticks=idx,xlabel="Principal component",ylabel="Explained variance (%)",ylim=(0,103))
        note = "Pointwise 95% bootstrap CI" if valid else "CI unavailable"
    elif view=="loadings":
        y = np.arange(len(names))
        for j,(color,marker) in enumerate(((c,"o"),(d,"s"))):
            vals = np.array(r["loadings"])[:,j]
            ax.scatter(vals,y+(j-.5)*.24,c=color,marker=marker,s=27,label=f"PC{j+1}",zorder=3)
        ax.axvline(0,color="#8D989F",lw=.7)
        ax.set(yticks=y,yticklabels=names,xlabel="Component weight",xlim=(-1.06,1.06))
        ax.invert_yaxis()
        ax.legend(loc="upper left",bbox_to_anchor=(1,1),frameon=False)
        note = "Unit eigenvectors  /  variance CI in Scree plot"
    else:
        x,y = np.array(r["scores"])[:,:2].T
        ax.axhline(0,lw=.7,color="#8D989F")
        ax.axvline(0,lw=.7,color="#8D989F")
        ax.scatter(x,y,s=32,color=c,edgecolor="white",lw=.55,alpha=.86,zorder=3)
        if len(x)<=18:
            for a,b,label in zip(x,y,r["ids"]):
                ax.annotate(label,(a,b),xytext=(4,4),textcoords="offset points",fontsize=7)
        ax.set_xlabel(f"PC1 ({pct[0]:.1f}%)")
        ax.set_ylabel(f"PC2 ({pct[1]:.1f}%)")
        ax.margins(.16)
        ax.set_aspect("equal",adjustable="datalim")
        note = "Standardized scores  /  variance CI in Scree plot"
    return fig,note


def plot(result,theme="color",view="original",grid=True):
    method = result["method"]
    title = {"pearson":"Pearson correlation","spearman":"Spearman rank correlation",
             "cluster":"Hierarchical clustering","pca":"Principal component analysis"}[method]
    if method=="pca":
        title = "PCA · "+{"loadings":"Loadings","scree":"Explained variance"}.get(view,"Sample scores")
    draw = {"pca":principal,"cluster":clustered}.get(method,correlate)
    with plt.rc_context({"text.parse_math":False,"font.size":8,"font.sans-serif":["Microsoft YaHei","DejaVu Sans"]}):
        fig,note = draw(result,theme,view,grid)
        fig.suptitle(title,x=.02,ha="left",fontsize=11,weight="bold",color="#1E3340")
        fig.supxlabel(f"n = {result['n']}    /    {note}",x=.02,ha="left",fontsize=7.5,color="#435666")
        return fig
