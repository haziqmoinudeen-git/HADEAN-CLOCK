"""Audit calculations for the HADEAN CLOCK release. Times in Ga, durations in Gyr."""
import csv
import math
from pathlib import Path
from statistics import mean

DATA=Path('docs/data')

def read(key):
    with (DATA/(key+'.tsv')).open() as f:
        return list(csv.DictReader(f,delimiter='\t'))

def closure(rows,direct=False):
    graph={}
    calibrated=set()
    for row in rows:
        i=int(row['class0'])
        graph.setdefault(i,set())
        for parent in row['parents0'].split(','):
            if parent:
                graph.setdefault(int(parent),set()).add(i)
        if row['published_cal'] and i!=246 and (direct or i!=247):
            calibrated.add(i)
    active=set()
    memo={}
    def below(i):
        if i in active:
            raise ValueError('Strict ancestry cycle')
        if i not in memo:
            active.add(i)
            memo[i]={i}.union(*(below(j) for j in graph[i]))
            active.remove(i)
        return memo[i]
    if below(246)!=set(graph):
        raise ValueError('Disconnected tree')
    bounded=set().union(*(below(i) for i in calibrated))
    return len(graph),sum(map(len,graph.values())),len(bounded),len(graph)-1-len(bounded)

def volume_quantile(m,B,q):
    if m<0 or B<=0 or not 0<=q<=1:
        raise ValueError('Invalid distribution parameters')
    return B*q**(1/(m+1))

def chronology(D,H,L,a,B,ref):
    if not all(math.isfinite(x) and x>0 for x in [D,H,L,a,B,ref]):
        raise ValueError('Inputs must be finite and positive')
    post=H/L
    required=D/(2*(B-L)) if B>L else None
    return dict(age=L+D/(2*a*post),post=post,ancestral=a*post,required=required,
                internal=required/post if required else None,external=required/ref if required else None)

def quantile(x,p):
    z=sorted(x)
    t=p*(len(z)-1)
    i=int(t)
    return z[i]+(t-i)*(z[min(i+1,len(z)-1)]-z[i])

def distance(left,right,paths):
    return (left+right)/(2*mean(paths))

def headline():
    graph=read('temporal_dimension_inventory')
    p=read('prior_tail_integral')[0]
    gains={k:sum(float(r['gain_over_C20']) for r in read('EF_final_cv') if r['C']==k) for k in ['40','60']}
    base=read('EF_profile_CV')
    gain=sum(float(r['test_lnL'])*(1 if r['fit'].startswith('C20') else -1) for r in base if r['fold']!='-1')
    fits={x['fit']:x for x in read('04_CHRONOLOGICAL_RESULTS')}
    boot=[float(x['rho']) for x in read('EF_bootstrap_expanded')]
    c=fits['C60']
    refs={x['model']:float(x['max_q975']) for x in read('matched_summary')}
    D,H,L=map(float,[c['D'],c['mean_post'],c['LUCA_Ga']])
    r=chronology(D,H,L,10,4.33,refs['C60'])
    a=read('luca_shifts')[0]
    return dict(m=closure(graph)[-1],direct=closure(graph,True)[-1],older4=1-float(p['P_LUCA_le4']),
                priorSE=float(p['SE']),prior=float(a['prior_mean']),iln=float(a['posterior_mean']),gain20=gain,gain40=gains['40'],gain60=gains['60'],
                LG=float(fits['deposited']['rho']),C60=D/(2*H),age10=r['age'],RNA=r['internal'],rate=r['required'],
                matched=r['external'],cross=r['required']/refs['native'],Earth=chronology(D,H,L,1,4.54,1)['internal'],
                boot=[quantile(boot,p) for p in [.025,.5,.975]],L=L,
                errors=[op(abs(float(x['error'])) for x in read('exact_approximate_likelihood_comparison')) for op in (min,max)])
