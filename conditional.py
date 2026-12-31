"""Conditional profile bootstrap. Refit ancestral length and pooled path scale jointly."""
from compare import *
from scipy.interpolate import RectBivariateSpline
from scipy.optimize import minimize
from scipy.special import logsumexp
from time import perf_counter
import random
def endpoints(t):
    graph={n:{} for n in t.find_clades()}
    for n in graph:
        for c in n:
            graph[n][c]=graph[c][n]=c.branch_length
    def group(n,prev):
        return {n.name[-1]} if n.is_terminal() else set().union(*(group(u,n) for u in graph[n] if u!=prev))
    a,b=next((x,y) for x in graph for y in graph[x] if group(x,y)=={'1'} and group(y,x)=={'2'})
    return a,b,graph
def surface(fit,tree,obs,scales,edges):
    """Resolve the copy split once. Contract in LG eigenbasis for a vector of connecting lengths."""
    a,b,graph=endpoints(tree)
    sites=fit['trainingN']
    total=np.full((len(scales),len(edges),sites),-np.inf)
    for j,w,p,sim,values,V,rates in components(fit):
        terms=np.exp(np.outer(edges,(rates[:,None]*values).ravel()))
        T=V*np.sqrt(p[:,None])
        for h,scale in enumerate(scales):
            offset=np.zeros((4,sites))
            def partial(node,previous):
                if node.is_terminal():
                    return obs[node.name]
                out=1
                for c,d in graph[node].items():
                    if c==previous:
                        continue
                    M=(V[None,:,:]*np.exp(rates[:,None,None]*values*d*scale))@V.T/sim
                    out=out*(partial(c,node)@M.transpose(0,2,1))
                mx=out.max(axis=2)
                offset[:]+=np.log(mx)
                return out/mx[:,:,None]
            u=partial(a,b)@T
            v=partial(b,a)@T
            mx=offset.max(axis=0)
            factors=u*v*np.exp(offset-mx)[:,:,None]
            value=terms@factors.transpose(0,2,1).reshape(80,sites)
            assert np.all(value>0)
            total[h]=np.logaddexp(total[h],np.log(value)+mx+np.log(w/4))
    return total
def weights(i,s,siteN):
    return np.bincount(random.Random(s).choices(range(siteN),k=siteN),minlength=siteN)
def run(part,k,n=2000):
    tick=perf_counter()
    name=f'conditional_{part}_{k}'
    dense=n==10000
    out=root/(name+'.tsv')
    if out.exists() and (not dense or (root/(name+'.refined')).exists()) and len(pd.read_table(out))>=n and pd.read_table(out).success.all():
        return
    panel=read("profile_panel")
    params=panel[(panel.part==part) & (panel.model==models[k]) & (panel.fold==-1)].iloc[0].to_dict()
    tree=Phylo.read(params["tree"],"newick")
    seq,train,held=inputs(part,-1)
    _,obs=observe(seq,train)
    L=len(train)
    edge=params['edge']
    pooled=params['pooled']
    # Logarithmic support extending to 10 substitutions/site (IQ-TREE default cap).
    grid=np.unique(np.r_[np.linspace(.00001,.10,6),np.geomspace(.12,10,66),edge])
    scales=np.exp(np.linspace(-.6,.6,13))
    cache=root/(name+'.npz')
    if cache.exists():
        x=np.load(cache)['surface']
    else:
        x=surface(params,tree,obs,scales,grid)
        np.savez_compressed(cache,surface=x)
    if dense:
        extra=np.setdiff1d(np.arange(-9,10),np.arange(-8,9,4))/40
        added=root/(name+'_detail.npz')
        if added.exists():
            fine=np.load(added)['surface']
        else:
            fine=surface(params,tree,obs,np.exp(extra),grid)
            np.savez_compressed(added,surface=fine)
        scales=np.r_[scales,np.exp(extra)]
        x=np.concatenate([x,fine],axis=0)[np.argsort(scales)]
        scales.sort()
    dev=x[np.searchsorted(scales,1.),np.searchsorted(grid,edge)].sum()-params['lnL']
    assert abs(dev)<.1,(part,k,dev)
    print('surface',part,k,dev,perf_counter()-tick,flush=True)
    def fit(counts):
        surface_ll=np.dot(x,counts)
        spline=RectBivariateSpline(np.log(scales),grid,surface_ll)
        u,v=np.unravel_index(surface_ll.argmax(),surface_ll.shape)
        def fn(par):
            a,b=par
            return -float(spline.ev(a,b)), -np.array([spline.ev(a,b,dx=1),spline.ev(a,b,dy=1)])
        result=minimize(fn,[np.log(scales[u]),grid[v]],method='L-BFGS-B',jac=True,
                        bounds=[(-.6,.6),(.00001,10)],options={'ftol':1e-14,'gtol':1e-7})
        if not result.success:
            retry=minimize(lambda y:fn(y)[0],result.x,method='Nelder-Mead',bounds=[(-.6,.6),(.00001,10)],options={'xatol':1e-8,'fatol':1e-8})
            if retry.success and retry.fun<=result.fun+1e-6:
                result=retry
        h,E=result.x
        return E,np.exp(h),-result.fun,result.success
    E,s,ll,good=fit(np.ones(L))
    print('reference',part,k,E,edge,s,ll,good,flush=True)
    assert abs(s-1)<.02 and abs(E-edge)<.035
    rows=[]
    for seed in range(123411,123411+n):
        try:
            u,g,log,success=fit(weights(part,seed,L))
            value=u/(2*pooled*g)
            boundary='edge_high' if u>9.99999 else 'edge_low' if u<=.000011 else 'scale' if abs(np.log(g))>.5999 else 'none'
            rows.append([part,models[k],seed,u,g*params['post1'],g*params['post2'],g*pooled,value,g,log,success,boundary,params['alpha']])
        except (ValueError,FloatingPointError):
            rows.append([part,models[k],seed]+[None]*7+[False,'error',params['alpha']])
    result=pd.DataFrame(rows,columns='part model seed edge copy1 copy2 pooled R multiplier lnL success boundary alpha'.split())
    print('bootstrap',part,k,'seconds',perf_counter()-tick,'failures',sum(~result.success),'at_limit',sum(result.boundary!='none'),result.R.quantile([.025,.5,.975]).tolist(),flush=True)
    save(result,out)
    check=dict(family=parts[part],model=models[k],width=L,alpha=params['alpha'],empirical=params['frequencies'],weights=params['weights'],tree=params['tree_hash'],deviation=dev,reference_edge=E,original_edge=edge,reference_scale=s)
    check['grid_points']=len(scales)
    (root/f'{name}_audit.json').write_text(json.dumps(check))
    if dense:
        (root/(name+'.refined')).touch()
if __name__=='__main__':
    for name in sys.argv[1:]:
        i,k=map(int,name.split(':'))
        run(i,k,10000 if (i,k) in [(2,60),(5,40),(4,60),(1,60),(3,60),(5,60)] else 2000)
