"""Run missing fits with portable logging, while keeping the complete fold set."""
from complete import *
def pending():
    return [(i,k,f) for f,k,i in itertools.product([-1,0,1,2],[60,40,10],[4,5,3,1]) if not (root/(f'{i}_LG+C{k}' if f<0 else f'cv_{i}_LG+C{k}_{f}')/'fit.treefile').exists()]
if __name__=='__main__':
    concurrent=ThreadPoolExecutor(6)
    jobs=pending()
    with concurrent as pool:
        list(pool.map(execute,jobs))
