"""Exercise each display without changing any inferential results."""
from pathlib import Path
import json
import runpy
import sys
import tempfile
from unittest.mock import patch

base = Path(__file__).resolve().parents[1]/"mods/sci-figure"
script = base/"templates/group_effects.py"
module = runpy.run_path(str(script))


def check(root):
    reference = None
    for view,theme in (("points","color"),("box","mono"),("violin","muted"),("raincloud","color")):
        out = root/view
        with patch.object(sys,"argv",[str(script),str(base/"examples/groups.csv"),str(out),
                                      "--view",view,"--theme",theme]):
            module["main"]()
        stats = json.loads((out/"stats.json").read_text("utf8"))
        assert stats["theme"]==theme and stats["view"]==view
        result = [stats[k] for k in ("F","df1","df2","p","pairs","groups","input_sha256")]
        if reference is None:
            reference = result
        assert reference==result
        raw = module["read"]((base/"examples/groups.csv").read_bytes())
        with patch.dict(module["plot"].__globals__, analyze=lambda *_: sys.exit("unexpected test")):
            fig = module["plot"](raw, stats, None, "Value", view, theme)
        assert len(fig.axes)==2
        assert any(line.get_gid()=="ci-horizontal-0" for line in fig.axes[1].lines)
        module["plt"].close(fig)
        fig = module["plot"](raw,stats,None,"Value",view,theme,{next(iter(raw)):"#81007A"})
        from matplotlib.colors import to_hex
        assert any(len(c.get_facecolors()) and to_hex(c.get_facecolors()[0])=="#81007a"
                   for c in fig.axes[0].collections)
        module["plt"].close(fig)
        svg = (out/"groups.svg").read_text("utf8")
        assert "95% t CI" in svg and "Games-Howell" in svg and "(n=5)" in svg
    for view in ("raincloud","violin"):
        plt = module["plt"]
        fig,ax = plt.subplots()
        module["distribution"](ax,0,[1,3,4],"#444444",view)
        assert len(ax.collections)==1, "Do not estimate density for n < 5"
        plt.close(fig)
    bounds = runpy.run_path(str(base/"templates/interval_plot.py"))
    fig = bounds["render"]([("dose",3,2,4,"CI")],None)
    assert list(fig.axes[0].lines[0].get_xdata())==[2,4]
    bounds["plt"].close(fig)
    print("OK: identical statistics across views, no small-sample density, reusable figures")


if __name__=="__main__":
    if len(sys.argv)>1:
        root=Path(sys.argv[1])
        root.mkdir(parents=True)
        check(root)
    else:
        with tempfile.TemporaryDirectory() as tmp:
            check(Path(tmp))
