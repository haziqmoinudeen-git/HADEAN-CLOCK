"""Explicit read-only replay of the checked panel tables, from the scientific tables."""
import csv,hashlib
from pathlib import Path
for line in Path('source_data/SHA256SUMS').read_text().splitlines():
    checksum,name=line.split(maxsplit=1)
    assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==checksum,name
def load(key):
    with open(f'source_data/{key}.tsv') as f:
        return list(csv.DictReader(f,delimiter='\t'))
counts=[{k:int(v) for k,v in r.items() if k!='direct'} for r in load('1a')]
m=counts[0]['m']
priors=load('1b')
for row in priors:row['nominal']=float(row['nominal'])
with open('../docs/data/luca_shifts.tsv') as f:updates=list(csv.DictReader(f,delimiter='\t'))
for row in updates:row['younger_Myr']=float(row['younger_Myr'])
prob=float(updates[0]['prior_P_gt4'])
families=load('2a')
scores=load('2b')
for row in scores:row['gain']=float(row['gain'])
fits=[r['fit'] for r in scores]
curves=[{k:v if k=='fit' else float(v) for k,v in row.items()} for row in load('2c')]
targets={r['benchmark']:r for r in load('2c_references') if r['fit']=='C60'}
comparison=[{k:v if k in ['fit','reference'] else float(v) for k,v in row.items()} for row in load('2d')]
required=comparison[0]['required']
