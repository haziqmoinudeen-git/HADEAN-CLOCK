"""Check every reconstructed conditional value against the archived estimates."""
from hadean_clock import read
from pathlib import Path
import csv,math
for key in ('04_CHRONOLOGICAL_RESULTS','05_RATE_COMPARISONS','bootstrap_chronology'):
    ref=read(key)
    with Path('build',key+'.tsv').open() as handle:
        for a,b in zip(ref,csv.DictReader(handle,delimiter='\t'),strict=True):
            assert set(a)-set(b)<= {'LUCA_Ga'}
            for k,v in b.items():
                if a[k]!=v:
                    assert math.isclose(float(v),float(a[k]),abs_tol=1e-12,rel_tol=1e-12),(key,k,v,a[k])
    print(key,len(ref),'rows verified')
