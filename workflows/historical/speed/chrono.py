from pathlib import Path
import csv,json,hashlib,numpy as np
from grid import out
P=Path('data/parent')
def read(f):return list(csv.DictReader(open(f),delimiter='\t'))
def parent(n):return read(P/(n+'.tsv'))
M={}
for r in parent('EF_models2'):M[r['fit']]=(float(r['edge']),float(r['rho']))
for r in parent('EF_structure_fits'):M[r['subset']]=(float(r['pre_total']),float(r['rho']))
for r in parent('validated_relative_evolutionary_depth'):
 if (r['family'],r['subset'],r['stat'])==('EF_Tu_G','observed','pooled'):M['deposited']=float(r['total']),float(r['rho'])
S=['LG','C10','C20','C40','C60','C_core','C_core_C20']
out('distances','model D half rho equal42 principal',[(k,d,d/2,p,4.2*(1+p),k in S) for k,(d,p) in M.items()])
Q={'LG':[float(r['pre_total']) for r in parent('EF_bootstrap_expanded')]}
for key,label in [('C_core','core_sites'),('free','free_tree'),('C_core_blocks','core_blocks')]:
 Q[key]=[float(r['pre']) for r in parent('EF_additional') if r['scenario']==label]
M['C_core_blocks']=M['C_core']
for k,v in Q.items():print(k,len(v),np.quantile(v,[.025,.975]),M[k])
T=[3,3.3,3.5,3.7,3.9,4,4.09,4.2,4.33,4.4]
geo=[4.5673,4.54,4.51,4.4,4.33]
B=read('results/master_rate_bounds.tsv')
def generate():
 for b in B:
  R=float(b['R_Gyr'])
  for k,(d,p) in M.items():
   a=d/(2*R)
   v=np.asarray(Q.get(k,[]))/(2*R)
   for t in T:
    yield (b['id'],b['level'],k,t,a,t+a,*(np.quantile(t+v,[.025,.975]) if len(v) else ['NA']*2),*[int(a>h-t) for h in geo],np.mean(v>4.54-t) if len(v) else 'NA')
out('master_chronological_bounds','scenario level model LUCA_Ga duration_Gyr age_Ga boot025 boot975 older_CAI older_Earth older_Moon451 older_water440 older_RNA433 boot_fraction_older_Earth',generate())
def limits(R):return [f(d/(2*R) for k,(d,p) in M.items() if k in S) for f in (min,max)]
summary={b['id']:limits(float(b['R_Gyr'])) for b in B}
out('eigen_rate_bound_assessment','L sigma cycle any_Gyr min_duration_Gyr max_duration_Gyr',[(r['nt'],r['sigma'],r['cycle'],r['any_Gyr'],*limits(float(r['any_Gyr']))) for r in read('results/eigen_generation_time_grid.tsv')])
json.dump(dict(ancestral_ceiling=None,principal=S,interval_Gyr=summary,LUCA=T,files={str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in [*P.glob('*'),*[p for p in Path('results').glob('*.tsv') if p.name!='age_ranges.tsv']]}),open('results/speed_scenarios.json','w'),indent=2)
for k in ['tight_daily','Lee_daily','sense_0.01','Dayhoffp95','Dayhoffmax','joint_grid','tight_millennium']:print(k,summary[k])
