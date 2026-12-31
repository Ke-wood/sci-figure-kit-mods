"""Independent categorical data layers. Never pool replicate vectors across series."""
import numpy as np
from scipy.stats import gaussian_kde
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D


def spread(v,mode,seed):
    v = np.asarray(v)
    n = len(v)
    rng = np.random.default_rng(seed)
    if mode=="center":
        return np.zeros(n)
    if mode=="jitter":
        return rng.uniform(-1,1,n)
    if mode=="strip":
        return rng.permutation(np.linspace(-1,1,n))
    if mode in ("left","right"):
        # Pack only along the categorical axis. The plotted y values are never binned.
        idx = np.argsort(v,kind="stable")
        clearance = np.ptp(v)/42
        out = np.zeros(n)
        last = []
        for i in idx:
            lane = next((j for j,y in enumerate(last) if v[i]-y>clearance),len(last))
            if lane==len(last):
                last.append(v[i])
            else:
                last[lane] = v[i]
            out[i] = lane
        return out*(1 if mode=="right" else -1)/max(4,len(last)-1)
    # Stable symmetric packing in narrow horizontal bands.
    idx = np.argsort(v,kind="stable")
    bands = np.floor((v[idx]-v.min())/(float(np.ptp(v)) or 1)*36)
    out = np.zeros(n)
    for block in np.split(idx,np.flatnonzero(np.diff(bands))+1):
        out[block] = (np.arange(len(block))-(len(block)-1)/2)*min(.42,2/len(block))
    return out


def density(ax,spec,active,v,color,transform):
    pos,w,z = transform("density")
    y = np.linspace(v.min(),v.max(),160)
    f = gaussian_kde(v)(y)
    d = f/f.max()*.39*w
    wing = spec.get("wing")
    half = bool(wing) or "half" in active
    mirror = wing=="right" if wing else spec["points"]=="left"
    ax.fill_betweenx(y,pos if half and mirror else pos-d,pos if half and not mirror else pos+d,
                     facecolor=color+"40",edgecolor=color,zorder=z)


def copies(ax,group,extra,x,unit,color,base,seed):
    """Repeat visual marks only, using this target's observations and bounds."""
    for slot,item in enumerate(extra):
        if item["group"]!=group[0] or item.get("hidden"):
            continue
        role,s = item["role"],item["style"]
        active = [k for k in ("no_center","no_error") if k!="no_"+role]
        if role not in ("center","error"):
            active.append(role)
        if role=="density" and item.get("half"):
            active.append("half")
        spec = dict(points=s.get("packing","jitter"),wing=s.get("wing"),
                    layers={role:[s.get("scale",100)/100,s.get("shift",0)/100,1]})
        start = len(ax._children)
        draw(ax,group,spec,active,x,unit,color,base,seed)
        for artist in ax._children[start:]:
            artist.sf_copy,artist.sf_role = slot,role


def draw(ax,group,spec,active,x,unit,color,base,seed,extra=()):
    start = len(ax._children)
    name,values,m,e = group
    v = np.asarray(values,dtype=float)
    def transform(key):
        width,shift,z = spec["layers"][key]
        return x+shift*unit,width*unit,z*3
    if "bar" in active:
        pos,w,z = transform("bar")
        ax.bar(pos,m,bottom=base,width=.68*w,color=color,alpha=.53,edgecolor=color,zorder=z)
    if "density" in active:
        if len(v)<5 or not np.ptp(v):
            if set(active)<={"density","half","no_center","no_error"} and "no_error" in active and "no_center" in active:
                raise ValueError(name+" 的密度需要至少五个有变异观测")
            ax.figure.omitted_density = True
        else:
            density(ax,spec,active,v,color,transform)
    if "box" in active:
        first = len(ax._children)
        pos,w,z = transform("box")
        ax.boxplot([v],positions=[pos],widths=.32*w,manage_ticks=False,patch_artist=True,
                   boxprops={"facecolor":"white","edgecolor":color},medianprops={"color":"#26333d"},
                   showfliers="points" not in active,zorder=z)
        for artist in ax._children[first:]:
            artist.sf_role = "box"
    if "points" in active:
        pos,w,z = transform("points")
        hollow = spec["points"] in ("right","left")
        dot = ax.scatter(pos+.31*w*spread(v,spec["points"],seed),v,s=15,
                         facecolors="none" if hollow else color,edgecolors=color if hollow else "white",
                         linewidth=.85 if hollow else .4,alpha=.88,zorder=z)
        dot.group_name = name
    if "no_center" not in active:
        pos,w,z = transform("center")
        ax.plot(pos,m+base,"o",ms=5*w/unit,color=color,mec="#213041",zorder=z)
    if "no_error" not in active:
        pos,w,z = transform("error")
        lo,hi = e if isinstance(e,(tuple,list)) else (m-e,m+e)
        ax.errorbar(pos,m+base,yerr=[[m-lo],[hi-m]],fmt="none",capsize=3*w/unit,
                    color="#213041",lw=1.05,zorder=z)
    for artist in ax._children[start:]:
        artist.sf_group = seed
        artist.group_name = name
        artist.sf_slot = (x,unit)
    copies(ax,group,extra,x,unit,color,base,seed)


def plot(data,style,palette,default_group):
    fine = style["fine"]
    cfg = fine["composition"]
    raw = data["groups"]
    specs = [cfg["groups"].get(n,default_group(n)) for n,*_ in raw]
    cats = list(dict.fromkeys(g["category"] for g in specs))
    series = list(dict.fromkeys(g["series"] for g in specs))
    if len(set((g["category"],g["series"]) for g in specs))!=len(specs):
        raise ValueError("来源组已变动，请更新系列映射")
    mode = cfg.get("mode","dodge")
    extra = fine.get("native",{}).get("extra",[])
    if mode=="stack" and any(not t.get("hidden") and t["role"] not in ("bar","center","error") for t in extra):
        raise ValueError("堆叠图仅支持柱、中心和误差副本")
    detail = cfg.get("detail","none")
    broken = detail=="break"
    if broken:
        fig,(top,ax) = plt.subplots(2,1,sharex=True,layout="constrained")
        fig.axes[0].tick_params(labelbottom=False)
    else:
        fig,ax = plt.subplots(layout="constrained")
    right = ax.twinx() if any(g["side"]=="right" for g in specs) else None
    if right:
        right.set_ylabel(cfg["right"])
        right.grid(False)
    handles,labels,totals,flags = [],[],{},[]
    tick_labels = [[] for _ in cats]
    gap = cfg.get("gap",1)
    unit = min(1,gap)/(len(series) if mode=="dodge" else 1)
    defaults = {"bar":["bar"],"box":["box"],"violin":["density"],"raincloud":["box","density","half"],"dot":[]}
    calls = []
    for i,(group,g) in enumerate(zip(raw,specs)):
        n,v,m,e = group
        c = cats.index(g["category"])
        s = series.index(g["series"])
        x = c*gap+((s-(len(series)-1)/2)*unit if mode=="dodge" else 0)
        color = palette[s%len(palette)] if g["series"] else fine.get("colors",{}).get(n,palette[i%len(palette)])
        active = fine.get("layers",{}).get(n,defaults[data["chart"]]+(["points"] if data["points"] else []))
        base = 0
        if mode=="stack":
            if "bar" not in active or any(k in active for k in ("points","density","box")) or m<0:
                raise ValueError("堆叠请先选仅柱，可添加中心和误差。各段需同单位、非负且可相加")
            base = totals.get(c,0)
            totals[c] = base+m
        flags.append("no_error" not in active or any(t["group"]==n and t["role"]=="error"
                                                    and not t.get("hidden") for t in extra))
        side = g["side"]=="right"
        wing = fine.get("native",{}).get("groups",{}).get(n,{}).get("density",{}).get("wing")
        args = (group,dict(g,wing=wing),active,x,unit,color,base,i,extra)
        draw(right if side else ax,*args)
        calls.append(args)
        tag = (g["series"] or n)+(" (R)" if side else "")
        if tag not in labels:
            labels.append(tag)
            handles.append(Line2D([],[],ls="",marker="o",color=color,label=tag))
        tick_labels[c].append((tag+" " if len(series)>1 else "")+f"n={len(v)}")
    if len(series)>1 or fine.get("group_legend") or right:
        (top if broken else ax).legend(handles=handles,frameon=False,fontsize=8)
    ax.set_xticks(np.arange(len(cats))*gap,[c+"\n"+"\n".join(t) for c,t in zip(cats,tick_labels)])
    ax.set_ylabel("Response (a.u.)")
    if getattr(fig,"omitted_density",False):
        fig.supxlabel("Density omitted for n < 5 or zero variance",fontsize=8)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    if detail!="none":
        low,high = cfg["low"],cfg["high"]
        a,b = ax.get_ylim()
        if not a<low<high<b:
            raise ValueError("请将省略或放大的 Y 区间设在自动范围内")
        if broken:
            for args in calls:
                draw(top,*args)
            top.set_ylim(high,b)
            ax.set_ylim(a,low)
            top.spines[["bottom","top","right"]].set_visible(False)
            top.tick_params(bottom=False)
            for axis,y in ((ax,1),(top,0)):
                axis.plot([-.012,.012],[y-.026,y+.026],color="k",transform=axis.transAxes,clip_on=False)
            fig.text(.99,.5,f"Y omitted: {low:g}–{high:g}",rotation=90,ha="right",va="center",fontsize=7)
        else:
            x,y = [(.58,.55),(.07,.55),(.07,.09),(.58,.09)][cfg.get("corner",0)]
            inset = ax.inset_axes([x,y,.36,.36],zorder=110)
            for args in calls:
                draw(inset,*args)
            inset.set_xlim(ax.get_xlim())
            inset.set_ylim(low,high)
            inset.set_xticks([])
            inset.tick_params(labelsize=7)
            inset.set_title("Detail",fontsize=8)
    if any(flags):
        caption = {"Bootstrap":"Mean · bootstrap 95% CI","IQR":"Median · IQR","95% CI":"Mean · 95% CI"}.get(data["error"],"Mean ± "+data["error"])
        if not all(flags):
            caption += " where shown"
        if mode=="stack":
            caption += " · segment intervals"
        (top if broken else ax).set_title(caption,loc="left")
    return fig
