from grid import *
import numpy as np
from scipy.stats import beta
prod=itertools.product
B=[]
def bound(id,level,r,scope):B.append((id,level,r,scope))
U=2.2e-10
from functools import lru_cache
aa=lru_cache(None)(aa)
neutral=[]
for k,g in G.items():
 bound('endpoint_'+k,'A',g*1e9,'one final state per codon per cycle')
 for label,u in [('Lee',U),('tight',E[-8][2]),('loose',E[7][2])]:
  p=-math.expm1(3*math.log1p(-u))
  bound(label+'_'+k,'B',p*g*1e9,'neutral any hit ceiling given fidelity and continuous cycle')
  for a in [1,.1,.01,.001]:
   neutral.append((label,k,u,a,g*1e9*p,g*1e9*aa(u)*a))
   if label=='Lee' and k=='daily':bound('sense_'+str(a),'B',neutral[-1][-1],'uniform sense proposals rejected stops constant mobile fraction')
out('neutral_substitution_ceiling','source cycle mu mobile any_Gyr mobile_sense_Gyr',neutral)
def fix(n,s):
 if s==0:return 1/n
 if -2*n*s>700:return 0
 return math.expm1(-2*s)/math.expm1(-2*n*s)
pop=[];ad=[];dele=[];sel=[];info=[]
for n in [100,10000,1000000,1000000000]:
 for s in [-.01,-.00001,0,.00001,.01]:
  p=fix(n,s);pop.append((n,s,p,n*p,n*U,n*U*p))
  if s>0:
   for ub in [1e-12,1e-8,1e-5]:
    t=2*math.log(n-1)/s;k=n*ub*p
    ad.append((n,s,ub,k,t,k*t,'drift' if n*s<10 else 'overlap' if k*t>=.1 else 'rare_candidate'))
  if s<0:
   k=n*U*p
   dele.append((n,s,k,math.log(2)/(-s*k) if k else 'overflow'))
 for b,c in prod([1.01,1.1,1.5,2],[.001,.1]):
  info.append((n,b,c,min(math.log2(b),math.log2(1+c*c)),n*math.log2(b)))
  for x in [1/n,.1]:
   cost=-math.log(x);rate=math.log(b)/cost
   sel.append((n,b,x,c,cost,rate,rate/400,rate/400*Y*1e9,math.log((n-1)*(1-x)/x)/c))
out('population_size_sensitivity','N_equals_Ne s Pfix relative_flux supply substitution_per_gen',pop)
out('adaptive_substitution_models','N s Ub_per_target isolated_K sweep_gens overlap regime',ad)
out('deleterious_substitution_constraints','N log_s_approx K_per_site gens_to_spend_ln2_one_site_no_recovery',dele)
out('selection_load_bounds','N B x0 log_adv cost sweeps_gen per_site_gen_all_to400 daily_Gyr time_to_1minus1overN',sel)
out('reproductive_excess_sensitivity','B survival_floor log_budget',[(b,1/b,math.log(b)) for b in [1.01,1.1,1.5,2]])
out('adaptive_substitution_rate_bounds','N B x0 per_site_gen daily_Gyr',[(*r[:3],*r[6:8]) for r in sel if r[3]==.1])
out('adaptive_information_rate_bounds','N B fitness_CV marginal_bits_upper trajectory_bits_B_only',info)
energy=[];joint=[];trade=[]
for k,g in G.items():
 for e in [3.69e-12,9.54e-11]:
  energy.append((k,e,1.9e-19+e*g/(Y*86400)))
# Stylized nonoverlapping haploid replacement. Extra offspring and lethal burden.
for L,u,b,h in prod([10000,500000,5000000],[U,1e-8,1e-6],[1.1,2],[.1,.9]):
 m=round(L*h);q=math.exp(m*math.log1p(-u))
 trade.append((L,u,b,m,q,b*q,1-b**(-1/m)))
 for k,g in G.items():
  for n,P in prod([10000,1000000],[1e-10,1e-7]):
   power=n*(1.9e-19+b*9.54e-11*g/(Y*86400))
   joint.append((L,u,b,m,k,n,P,power,b*q, power<=P and b*q>=1,aa(u)*g*1e9))
out('replication_energy_budget','cycle build_J required_W_per_cell',energy)
out('replication_fidelity_tradeoffs','L mu B lethal_nt viability viable_output mu_limit',trade)
out('joint_biophysical_constraints','L mu B lethal_nt cycle N supply_W need_W viable_output passes mobile_sense_Gyr',joint)
ok=[r for r in joint if r[-2]]
out('joint_admissible_parameter_space','L mu B lethal_nt cycle N supply_W need_W viable_output passes mobile_sense_Gyr',ok)
bound('joint_grid','B',max(r[-1] for r in ok),'finite grid maximum conditional on mobile reporter')
obs=[];env=[]
for tag,v in [('Dayhoff',np.loadtxt('data/dayhoff.txt').flatten()),('Jordan',[1.5,1.5,1,2,.2,1.5]),('H3N2',np.array([1.4,.8,1.8,10.8,2.9,9.1,.9,1.4,2.2,.5])*1e6)]:
 names={'Jordan':'murid insects vertebrates diatoms Enterobacteriaceae Buchnera','H3N2':'PB2 PB1 PA HA0 NP NA M1 M2 NS1 NEP'}
 obs.extend((tag,j,a,'1968-2011' if tag=='H3N2' else 'heterogeneous','AA comparative slope or divergence; fixation unknown') for j,a in zip(names[tag].split() if tag in names else range(1,len(v)+1),v))
 env.append((tag,len(v),*np.quantile(v,[.5,.9,.95,.99,1]),len(v)/(len(v)+1)))
 for name,a in zip(['median','p90','p95','p99','max'],env[-1][2:-1]):bound(tag+name,'C',a,'reference applied as hypothetical cap only')
desc=list(csv.DictReader(open('data/parent/EF_expanded_rates.tsv'),delimiter='\t'))
desc=[r for r in desc if int(r['floor_draws'])<500]
v=[];ages=[];bycopy={1:[],2:[]}
for r in desc:
 t=math.sqrt(float(r['min'])*float(r['max']))
 a=float(r['distance'])/t
 ages.append(t);v.append(a);bycopy[int(r['copy'])].append(a)
 obs.append(('EFdesc',r['event']+'_'+r['copy'],a,t*1e9,'LG half path; fossil windows; no fixation assay'))
env.append(('EFdesc',len(v),*np.quantile(v,[.5,.9,.95,.99,1]),len(v)/(len(v)+1)))
for label,x in [('max',max(v)),('window',max(float(r['rate_max']) for r in desc)),('resample',max(float(r['q975']) for r in desc)),('paired',(max(bycopy[1])+max(bycopy[2]))/2)]:
 bound('EFdesc'+label,'C',x,'descendant transfer sensitivity; paired uses half sum of copy maxima')
from scipy.stats import spearmanr
out('EF_descendant_summary','copy n median max age_rate_spearman',[(i,len(x),np.median(x),max(x),spearmanr(ages,v).statistic if i==0 else 'NA') for i,x in [(0,v),*bycopy.items()]])
out('observed_protein_substitution_rates','source protein_or_index AA_Gyr years metric',obs)
out('sustained_rate_envelopes','source n median p90 p95 p99 max hypothetical_iid_max_coverage',env)
out('functional_class_rate_comparison','class n median_Gyr',[(k,len(v),np.median(v)) for k,v in [('viral_surface',[10.8e6,9.1e6]),('viral_polymerase',[1.4e6,.8e6,1.8e6]),('Dayhoff_histones',[.09,.05,.014,.01])]])
out('rate_timescale_dependence','panel years median_Gyr duration_effect',[(r[0],43 if r[0]=='H3N2' else 'mixed',r[2],'confounded') for r in env])
dfe=[]
for id,d,w,se in zip('ESYVAP',[0,1,24,51,21,62],[0,.49,-3.02,-19,-34.4,-35],[.4,.05,.02,.7,.4,.1]):
 dfe.append((id,d,w,se,w-1.96*se,w+1.96*se))
out('EF_distribution_of_fitness_effects','founder differences competitive_pct SEM low_normal high_normal',dfe)
out('EF_functional_tolerance_estimates','loss_margin_pct foreign_n certainly_within possibly_within',[(a,5,sum(r[4]>=-a for r in dfe[1:]),sum(r[5]>=-a for r in dfe[1:])) for a in [0,1,5,20,35,40]])
out('EF_specific_rate_bounds','event n successes low95 high95 AA_Gyr_bound',[(id,n,x,0 if not x else beta.ppf(.025,x,n-x+1),beta.ppf(.975,x+1,n-x),'unidentified') for id,n,x in [('promoter',6,5),('reported_EF_replacement',6,0),('TM_fixation_descriptive',27,14)]])
out('master_rate_bounds','id level R_Gyr interpretation',B)
out('maximum_sustainable_rate_estimates','domain supremum_Gyr',[('ancestral','unidentified'),('toy_joint',max(r[-1] for r in ok)),('daily_endpoint',Y*1e9)])
print(env,len(ok),len(joint),B[-4:],aa(U)*Y*1e9)
