import csv,math,itertools
from Bio.Seq import Seq
def out(name,h,rows):
 with open('results/'+name+'.tsv','w') as f:
  w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(h.split());w.writerows(rows)
Y=365.25
G=dict(zip('20min hour 6h 12h daily weekly month year decade century millennium'.split(),[72*Y,24*Y,4*Y,2*Y,Y,Y/7,12,1,.1,.01,.001]))
G['9.8min']=Y*1440/9.8
out('generation_time_scenarios','cycle per_year per_Myr per_Gyr',[(k,g,g*1e6,g*1e9) for k,g in G.items()])
out('ancestral_replication_opportunities','cycle Myr active_fraction lineage_generations',[(k,t,a,g*t*1e6*a) for k,g in G.items() for t in [1,10,100,300,500,1000,1500] for a in [1,.1,.01]])
C={''.join(c):str(Seq(''.join(c)).translate()) for c in itertools.product('ACGT',repeat=3)}
def aa(u,b=1):
 return math.fsum(math.prod(1-u if i==j else u*(b if i+j in ('AG','GA','CT','TC') else 1)/(2+b) for i,j in zip(x,y)) for x in C for y in C if '*' not in (C[x],C[y]) and C[x]!=C[y])/61
E=[];F=[]
for L,s in itertools.product([100,300,1000,10000,100000,500000,1000000,2500000,5000000],[1.01,1.1,1.5,2,5,10,100,1000]):
 z=math.log(s)/L;u=-math.expm1(-z);p=-math.expm1(3*math.log1p(-u));q=aa(u)
 E.append((L,s,u,z,p,q,aa(u,4)))
 for k,g in G.items():F.append((L,s,u,k,p*g*1e9,q*g*1e9))
out('eigen_threshold_parameter_grid','nt sigma mu approx any_hit sense_change kappa4',E)
out('eigen_generation_time_grid','nt sigma mu cycle any_Gyr sense_Gyr',F)
for k in ['daily','millennium','20min']:
 print(k,*[f(r[i] for r in F if r[3]==k) for i in [2,4,5] for f in [min,max]])
