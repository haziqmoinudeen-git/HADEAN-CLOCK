"""Derive numerical summary and browser inputs from the scientific tables."""
from hadean_clock import read,headline
import json,sys
from pathlib import Path
h=headline()
tables=[dict(id=Path(r['file']).stem,title=r['title']) for r in read('catalogue')]
obj=dict(head=h,bench={x['benchmark']:float(x['benchmark_Ga']) for x in read('05_RATE_COMPARISONS')},
         fits=read('04_CHRONOLOGICAL_RESULTS'),refs=read('matched_summary'),tables=tables)
for name,content in [('results/headlines.json',json.dumps(h,indent=2)),('docs/ledger.js','const ledger = '+json.dumps(obj,ensure_ascii=False,indent=1)+';')]:
    if '--check' in sys.argv:
        assert Path(name).read_text()==content+'\n',name
    else:
        Path(name).parent.mkdir(exist_ok=True)
        Path(name).write_text(content+'\n')
