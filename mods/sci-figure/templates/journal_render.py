"""Publication treatments for already fitted figures. Never change reported statistics."""
import numpy as np
from matplotlib import colors
from matplotlib.collections import LineCollection,PathCollection,PolyCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

# Explicit template color roles. Do not recolor scalar images or user-defined colors.
RAMPS = (
    "0072b2 d55e00 008365 995486 866800 48556c",
    "365d78 b05542 31746a 866888 89652f 626672",
    "135a88 bf5225 127864 795488 a37613 963553",
    "155b87 ba4a23 097759 745285 84651b a33c60 008199 53699b",
    "11618a b4522a", "16567a be4c28", "486b82 ac6854 457969 765c87 8e7430 9d576e",
    "546e80 906259","566887 a7665c","0072b2 d55e00 009e73 cc79a7 e69f00 56b4e9",
)


def recolor(fig,palette,protected):
    mapping = {"#"+v:palette[i] for ramp in RAMPS for i,v in enumerate(ramp.split())}
    for key in protected:
        mapping.pop(key.lower(),None)

    def convert(c):
        if isinstance(c,str) and c in ("none","auto"):
            return c
        rgba = colors.to_rgba(c)
        match = mapping.get(colors.to_hex(rgba))
        return colors.to_rgba(match,rgba[3]) if match else c

    for line in fig.findobj(Line2D):
        for prop in ("color","markeredgecolor","markerfacecolor"):
            v = getattr(line,"get_"+prop)()
            if v is not None:
                getattr(line,"set_"+prop)(convert(v))
    for obj in fig.findobj(Patch):
        obj.set_facecolor(convert(obj.get_facecolor()))
        obj.set_edgecolor(convert(obj.get_edgecolor()))
    for obj in fig.findobj(lambda a:isinstance(a,(PathCollection,PolyCollection,LineCollection))):
        if obj.get_array() is not None:
            continue
        for prop in ("facecolor","edgecolor"):
            values = getattr(obj,"get_"+prop)()
            if 0<len(values)<=64:
                getattr(obj,"set_"+prop)([convert(v) for v in values])
    for ax in fig.axes:
        for text in ax.texts:
            text.set_color(convert(text.get_color()))


def arrange(fig,config,profile,fine):
    if profile:
        recolor(fig,profile["palette"],[*fine.get("colors",{}).values(),fine.get("ink","")])
    for ax in fig.axes:
        if ax.get_label()=="<colorbar>" or ax.images or not ax.axison:
            continue
        if profile:
            ax.set_axisbelow(True)
            for line in [*ax.get_xgridlines(),*ax.get_ygridlines()]:
                line.set_color("#DFE5E9")
                line.set_linewidth(.5)
            for title in (ax.title,ax._left_title):
                title.set_weight("bold")
        legend = ax.get_legend()
        if legend and config["legend"]!="original":
            legend.set_frame_on(False)
            if config["legend"]=="right":
                legend.set_bbox_to_anchor((1.01,.5))
                legend.set_loc("center left")
            elif config["legend"]=="top":
                legend.set_bbox_to_anchor((.5,1.14 if any(t.get_text() for t in (ax.title,ax._left_title,ax._right_title)) else 1.02))
                legend.set_loc("lower center")
            else:
                legend.set_bbox_to_anchor(None)
                legend.set_loc("best")
    if not config["smart"]:
        return
    fig.canvas.draw()
    for ax in fig.axes:
        if ax.images or not ax.axison or ax.get_label()=="<colorbar>":
            continue
        ticks = [t for t in ax.get_xticklabels() if t.get_visible() and t.get_text()]
        for angle in (30,55,90):
            boxes = [t.get_window_extent(fig.canvas.get_renderer()) for t in ticks]
            if not any(a.expanded(1.04,1).overlaps(b) for a,b in zip(boxes,boxes[1:])):
                break
            for tick in ticks:
                tick.set_rotation(angle)
                tick.set_ha("right")
                tick.set_rotation_mode("anchor")
                tick.set_multialignment("right")
            fig.canvas.draw()
        stack_significance(fig,ax,fine)


def stack_significance(fig,ax,fine):
    if fine.get("moves") or "y" in fine.get("axes",{}) or ax.get_yscale()!="linear":
        return
    labels = [t for t in ax.texts if (t.get_gid() or "").startswith(("sig-label-","sig-letter-"))]
    if not labels:
        return
    # Move each bracket with its label; reserve space by increasing only automatic upper bounds.
    for _ in range(3):
        renderer = fig.canvas.get_renderer()
        placed = []
        ceiling = ax.bbox.ymax
        for t in sorted(labels,key=lambda v:v.get_window_extent(renderer).y0):
            line = next((l for l in ax.lines if l.get_gid()==t.get_gid().replace("label","bracket")),None)
            box = t.get_window_extent(renderer)
            if line:
                box = box.union([box,line.get_window_extent(renderer)])
            gap = max([0]+[b.ymax+4-box.ymin for b in placed if b.xmax+2>box.xmin and b.xmin<box.xmax+2])
            if gap:
                delta = ax.transData.inverted().transform((0,gap))[1]-ax.transData.inverted().transform((0,0))[1]
                x,y = t.get_position()
                t.set_position((x,y+delta))
                if line:
                    line.set_ydata(np.asarray(line.get_ydata())+delta)
            placed.append(box.translated(0,gap))
            ceiling = max(ceiling,box.ymax+gap+5)
        if ceiling<=ax.bbox.ymax+.5:
            break
        ax.set_ylim(top=ax.transData.inverted().transform((0,ceiling+2))[1])
        fig.canvas.draw()
