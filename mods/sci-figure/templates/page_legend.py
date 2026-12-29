"""A single vector color key for named categorical groups across a page."""
from matplotlib.lines import Line2D


def add_key(fig,colors,family,points):
    handles = [Line2D([],[],ls="none",marker="o",ms=5,color=c,label=name) for name,c in colors.items()]
    # Reserve the same physical strip in the raster, SVG, PDF and preview canvases.
    height = fig.get_figheight()*25.4
    for columns in (len(handles),(len(handles)+1)//2):
        legend = fig.legend(handles=handles,ncols=columns,frameon=False,loc="center",
                            bbox_to_anchor=(.5,6/height),handlelength=1,handletextpad=.4,
                            columnspacing=1.25,borderpad=.1,labelspacing=.3,
                            prop={"family":[family,"Microsoft YaHei","DejaVu Sans"],"size":points})
        for t in legend.get_texts():
            t.set_parse_math(False)
        fig.canvas.draw()
        box = legend.get_window_extent(fig.canvas.get_renderer())
        if box.width<=fig.bbox.width*.975 and box.height<=fig.bbox.height*11/height:
            return
        legend.remove()
    raise ValueError("共享图例过宽或过高，请增大页宽、缩短组名或调小字号")
