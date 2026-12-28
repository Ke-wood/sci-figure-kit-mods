"""Publication views drawn solely from matrix_stats output."""
import numpy as np
from matplotlib import pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, to_rgba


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


def group_colors(r,theme,overrides):
    palette = {"color":["#124666","#C3541C","#22A38C","#8B5792","#A4770C","#457FC0","#8D384E","#49624B"],
               "muted":["#52677F","#A45950","#5A7762","#765F8F","#887044","#657E9E","#895261","#546069"],
               "mono":["#202020","#888888","#4A4A4A","#ABABAB","#676767","#393939","#BABABA","#777777"]}[theme]
    return {name:overrides.get(name,palette[i]) for i,name in enumerate(dict.fromkeys(r.get("sample_groups",[])))}


def draw_trees(r,col,row):
    a,b = r["row_order"],r["col_order"]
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
                support = r["support"][k] if "support" in r else None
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


def clustered(r,theme,view,grid,overrides):
    a,b = r["row_order"],r["col_order"]
    rows = [r["ids"][i] for i in a]
    labels = [r["variables"][i] for i in b]
    z = np.array(r["z"])[np.ix_(a,b)]
    fig = plt.figure(figsize=(min(12,6+.32*len(b)),min(11,4+.21*len(a))),layout="constrained")
    colors = group_colors(r,theme,overrides)
    widths = [1,.18,6,.16] if colors else [1,6,.16]
    gs = fig.add_gridspec(2,len(widths),width_ratios=widths,height_ratios=[1,5])
    ax = fig.add_subplot(gs[1,-2])
    heat(fig,ax,z,labels,rows,theme,"Column z",max(1.,np.abs(z).max()),grid,fig.add_subplot(gs[1,-1]))
    col = fig.add_subplot(gs[0,-2])
    row = fig.add_subplot(gs[1,0])
    if colors:
        from matplotlib.colors import ListedColormap
        from matplotlib.patches import Patch
        fig.group_palette = colors
        ax.set_xticks(np.arange(len(labels)),labels,rotation=65,ha="right",rotation_mode="anchor")
        strip = fig.add_subplot(gs[1,1])
        codes = [list(colors).index(r["sample_groups"][i]) for i in a]
        strip.imshow(np.array(codes)[:,None],aspect="auto",interpolation="nearest",
                     cmap=ListedColormap(list(colors.values())),vmin=-.5,vmax=len(colors)-.5)
        strip.set(xticks=[],yticks=[])
        strip.set_axis_off()
        fig.legend(handles=[Patch(color=color,label=label) for label,color in colors.items()],
                   loc="outside right center",frameon=False,title="Group",handlelength=.9)
    draw_trees(r,col,row)
    ax.yaxis.tick_right()
    fig.matrix_rows = rows
    ax.tick_params(axis="y",pad=3)
    note = "Average linkage · Euclidean  /  variable support in Branches"
    if len(rows)>32:
        note += "  /  sampled labels"
    return fig,note


def arrows(ax,r,points):
    directions = np.asarray(r["loadings"])[:,:2]
    # A common multiplier preserves relative lengths and angles in score space.
    norms = np.linalg.norm(directions,axis=1)
    scale = np.max(np.linalg.norm(points,axis=1))*.73/norms.max()
    indices = np.argsort(-norms,kind="stable")[:10]
    endpoints = directions*scale
    ax.update_datalim(endpoints)
    ax.autoscale_view()
    placed = []
    span = max(np.ptp(points,axis=0).max(),np.abs(endpoints).max())
    for i in indices:
        x,y = endpoints[i]
        if norms[i]<1e-10:
            continue
        ax.annotate("",(x,y),(0,0),arrowprops=dict(arrowstyle="-|>",lw=1,color="#31404C",
                                                     shrinkA=0,shrinkB=0),zorder=4)
        tx,ty = x*1.08,y*1.08
        side = 1 if x>=0 else -1
        while (any(abs(tx-a)<span*.18 and abs(ty-b)<span*.07 for a,b in placed)
               or any(-.025*span<(a-tx)*side<.14*span and abs(ty-b)<span*.045 for a,b in points)):
            ty += span*.075*(1 if y>=0 else -1)
        placed.append((tx,ty))
        ax.annotate(r["variables"][i],(x,y),xytext=(tx,ty),fontsize=7,weight="bold",
                    ha="left" if side>0 else "right",va="center",color="#213847",
                    arrowprops=dict(arrowstyle="-",lw=.4,color="#687980"),zorder=5)
    if placed:
        ax.update_datalim(np.asarray(placed))
        ax.autoscale_view()
    return f"Unit directions × {scale:.2f}"+(" · top 10 projected lengths" if len(norms)>10 else "")


def principal(r,theme,view,grid,overrides):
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
        colors = group_colors(r,theme,overrides)
        ellipse = bool(colors) and view in ("scores","original")
        if colors:
            from matplotlib.patches import Ellipse
            fig.group_palette = colors
            for i,(name,color) in enumerate(colors.items()):
                mask = np.asarray(r["sample_groups"])==name
                points = ax.scatter(x[mask],y[mask],s=32,color=color,edgecolor="white",lw=.55,alpha=.9,
                                    marker="os^DvhP<"[i],zorder=3,label=f"{name} (n={sum(mask)})")
                points.group_name = name
            if ellipse:
                for area in r["ellipses"]:
                    if area["status"]!="OK":
                        continue
                    color = colors[area["group"]]
                    ax.add_patch(Ellipse((area["pc1"],area["pc2"]),2*area["radius1"],2*area["radius2"],
                                         angle=area["angle"],edgecolor=color,facecolor=to_rgba(color,.08),lw=1.3))
                    ax.plot(area["pc1"],area["pc2"],"+",color=color,ms=8,mew=1.4,zorder=4)
            ax.legend(loc="upper left",bbox_to_anchor=(1,1),frameon=False)
        else:
            ax.scatter(x,y,s=32,color=c,edgecolor="white",lw=.55,alpha=.86,zorder=3)
        if len(x)<=18 and view!="biplot" and not colors:
            for a,b,label in zip(x,y,r["ids"]):
                ax.annotate(label,(a,b),xytext=(4,4),textcoords="offset points",fontsize=7)
        ax.set_xlabel(f"PC1 ({pct[0]:.1f}%)")
        ax.set_ylabel(f"PC2 ({pct[1]:.1f}%)")
        ax.margins(.16)
        ax.set_aspect("equal",adjustable="datalim")
        note = "Standardized scores  /  variance CI in Scree plot"
        if view=="biplot":
            note = arrows(ax,r,np.column_stack([x,y]))
        elif ellipse:
            shown = sum(g["status"]=="OK" for g in r["ellipses"])
            note = f"95% group mean regions · {shown}/{len(colors)}  /  fitted axes"
    return fig,note


def expression_qc(r,theme,view,grid,overrides):
    from matplotlib.colors import ListedColormap
    from matplotlib.patches import Patch
    samples = [s[0] for s in r["samples"]]
    groups = r["sample_groups"]
    palette = group_colors(r,theme,overrides)
    info = r["summary"]
    if view=="original":
        view = "de_heat"
    n = len(samples)
    fig = plt.figure(figsize=(min(14,6+.2*n),max(4.8,min(12,3+.23*len(r["genes"])))
                              if view=="de_heat" else 5),layout="constrained")
    fig.group_palette = palette
    note = info["scale"]
    if view in ("de_heat","sample_corr") and (view=="sample_corr" or r["genes"]):
        cluster = view=="de_heat"
        a,b = (r["row_order"],r["col_order"]) if cluster else (list(range(n)),list(range(n)))
        rows = [r["genes"][i] for i in a] if cluster else samples
        labels = [samples[i] for i in b]
        layers = [("Group",groups,palette)]
        if r.get("batch"):
            batch = r["batch"]
            tones = (["#505050","#B5B5B5","#757575","#D0D0D0","#383838","#989898","#636363","#AAAAAA"]
                     if theme=="mono" else
                     ["#72529B","#26A18F","#C69E30","#A4426B","#546C92","#5D7746","#D1836A","#56565B"])
            batch_colors = dict(zip(dict.fromkeys(batch),tones))
            layers.append(("Batch",batch,batch_colors))
        widths = [1,6,.16] if cluster else [6,.16]
        heights = ([1] if cluster else [])+[.17]*len(layers)+[5]
        gs = fig.add_gridspec(len(heights),len(widths),width_ratios=widths,height_ratios=heights,
                              hspace=.025,wspace=.04)
        ax = fig.add_subplot(gs[-1,-2])
        bar = fig.add_subplot(gs[-1,-1])
        if cluster:
            data = np.asarray(r["z"])[np.ix_(a,b)]
            heat(fig,ax,data,labels,rows,theme,"Row z",max(1.,np.abs(data).max()),grid,bar)
            draw_trees(r,fig.add_subplot(gs[0,-2]),fig.add_subplot(gs[-1,0]))
            ax.yaxis.tick_right()
            fig.matrix_rows = rows
            title = "Differential expression · "+info["direction"]
            note += f"  /  {len(a)} of {info['eligible']}  /  row z · average linkage"
        else:
            data = np.asarray(r["correlation"])
            image = heat(fig,ax,data,labels,rows,theme,"Pearson r",1.,grid,bar)
            if data.min()>=0:
                floor = min(.9,np.floor(data.min()*10)/10)
                image.set_cmap({"color":"Blues","mono":"Greys","muted":"BuGn"}[theme])
                image.set_clim(floor,1.)
            if n<=10:
                for i,j in np.ndindex(data.shape):
                    rgb = image.cmap(image.norm(data[i,j]))[:3]
                    dark = np.dot(rgb,[.2126,.7152,.0722])<.52
                    ax.text(j,i,f"{data[i,j]:.2f}",ha="center",va="center",fontsize=7,
                            color="white" if dark else "#202933")
            title = "Sample correlation"
            note += f"  /  {info['variable']} variable features"
        handles = []
        for k,(label,values,colors) in enumerate(layers):
            strip = fig.add_subplot(gs[int(cluster)+k,-2])
            codes = [list(colors).index(values[i]) for i in b]
            strip.imshow([codes],aspect="auto",interpolation="nearest",vmin=-.5,vmax=len(colors)-.5,
                         cmap=ListedColormap(list(colors.values())))
            strip.set(xticks=[],yticks=[])
            strip.set_axis_off()
            handles.extend(Patch(color=c,label=label+" · "+name) for name,c in colors.items())
        fig.legend(handles=handles,loc="outside right center",frameon=False,handlelength=.9)
        step = max(1,int(np.ceil(n/24)))
        ax.set_xticks(np.arange(n)[::step],labels[::step],rotation=65,ha="right",rotation_mode="anchor")
    elif view=="distribution":
        ax = fig.add_subplot()
        stats = [dict(zip(("whislo","q1","med","q3","whishi"),v)) for v in r["distribution"]]
        boxes = ax.bxp(stats,showfliers=False,patch_artist=True,medianprops={"color":"#151515"})
        for box,name in zip(boxes["boxes"],groups):
            box.set_facecolor(palette[name])
            box.set_alpha(.72)
        ax.set_xticks(np.arange(1,n+1),samples,rotation=60,ha="right")
        ax.set_ylabel(info["scale"])
        ax.legend(handles=[Patch(color=c,label=g) for g,c in palette.items()],
                  loc="upper left",bbox_to_anchor=(1,1),frameon=False)
        title = "Expression distribution"
        note = f"{info['tested']} tested features  /  median · IQR · min–max"
    elif view=="sample_pca":
        ax = fig.add_subplot()
        coords = np.asarray(r["scores"])
        for i,(name,c) in enumerate(palette.items()):
            selected = coords[np.asarray(groups)==name]
            ax.scatter(*selected.T,s=36,color=c,marker="os^DvhP<"[i],label=name,zorder=3)
        if n<=20:
            for point,label in zip(coords,samples):
                side = 1 if point[0]<0 else -1
                ax.annotate(label,point,xytext=(6*side,0),textcoords="offset points",
                            va="center",ha="left" if side>0 else "right",fontsize=7)
        ax.set_xlabel(f"PC1 ({info['PC1']:.1%})")
        ax.set_ylabel(f"PC2 ({info['PC2']:.1%})")
        ax.margins(.18)
        ax.set_aspect("equal",adjustable="datalim")
        ax.legend(loc="upper left",bbox_to_anchor=(1,1),frameon=False)
        title = "Sample PCA"
        note += f"  /  {info['variable']} centered features"
    else:
        ax = fig.add_subplot()
        ax.set_axis_off()
        title = "Differential expression"
        note = "No eligible variable features"
        ax.text(.5,.5,"No features match the filter",ha="center",va="center",transform=ax.transAxes)
    if view in ("distribution","sample_pca"):
        ax.spines[["top","right"]].set_visible(False)
        ax.set_axisbelow(True)
        if grid:
            ax.grid(axis="y",color="#e2e6e9",lw=.6)
    fig.suptitle(title,x=.02,ha="left",fontsize=11,weight="bold",color="#1E3340")
    fig.supxlabel(note,x=.02,ha="left",fontsize=7.5,color="#435666")
    return fig


def plot(result,theme="color",view="original",grid=True,colors=None):
    if result["method"]=="expr_qc":
        with plt.rc_context({"text.parse_math":False,"font.size":8,"font.sans-serif":["Microsoft YaHei","DejaVu Sans"]}):
            return expression_qc(result,theme,view,grid,colors or {})
    method = result["method"]
    title = {"pearson":"Pearson correlation","spearman":"Spearman rank correlation",
             "cluster":"Hierarchical clustering","pca":"Principal component analysis"}[method]
    if method=="pca":
        title = "PCA · "+{"loadings":"Loadings","scree":"Explained variance","biplot":"Biplot"}.get(view,"Sample scores")
    draw = {"pca":principal,"cluster":clustered}.get(method,correlate)
    with plt.rc_context({"text.parse_math":False,"font.size":8,"font.sans-serif":["Microsoft YaHei","DejaVu Sans"]}):
        args = [colors or {}] if method in ("cluster","pca") else []
        fig,note = draw(result,theme,view,grid,*args)
        fig.suptitle(title,x=.02,ha="left",fontsize=11,weight="bold",color="#1E3340")
        fig.supxlabel(f"n = {result['n']}    /    {note}",x=.02,ha="left",fontsize=7.5,color="#435666")
        return fig
