import runpy,sys,unittest.mock as mock
from pathlib import Path
from types import SimpleNamespace
import pandas as pd
import json,hashlib,tempfile
mod=runpy.run_path(str(Path(__file__).resolve().parents[1]/'mods/enrichment-gseapy/templates/ora.py'))
with tempfile.TemporaryDirectory() as tmp:
    root=Path(tmp)
    sets=root/'sets.gmt'
    bg=root/'background items.txt'
    data=root/'items.txt'
    data.write_text("A\nB\nC\n")
    sets.write_text("x\ttest\tA\tB\tC\tD\ny\ttest\tC\tF\tG\n")
    bg.write_text("A\nB\nC\nD\nE\nF\nG\nH\nI\nJ\n")
    sys.argv=['ora.py','--genes',str(data),'--sets',str(sets),'--background',str(bg),
              '--out',str(root/'out'),'--cutoff','0.1']
    assert mod['main']()==0
    counts = pd.read_csv(root/"out/counts.csv").set_index("Term")
    assert counts.loc["x"].tolist()==[3,3,4,10]
    hits = pd.read_csv(root/"out/enrichment.tsv", sep="\t").set_index("Term")
    assert hits.loc["x", "Genes"] == "A;B;C"
    assert abs(hits.loc["x", "Adjusted P-value"] - 1/15) < 1e-10
    meta=json.loads((root/'out/stats.json').read_text("utf8"))
    assert meta['background_sha256']==hashlib.sha256(bg.read_bytes()).hexdigest()
    assert meta['gene_sets_sha256']==hashlib.sha256(sets.read_bytes()).hexdigest()
    assert str(bg) in (root/'out/analysis.md').read_text("utf8")
    sys.argv[-3]=str(root/'bad')
    fake=SimpleNamespace(results=pd.DataFrame({'P-value':[.001]}))
    with mock.patch('gseapy.enrich',return_value=fake):
        try:
            mod['main']()
        except ValueError as exc:
            assert 'FDR' in str(exc)
        else:
            raise AssertionError("missing adjusted values must fail")
    assert not (root/'bad/analysis.md').exists()
    print("offline sets, background digest and adjusted values OK")
