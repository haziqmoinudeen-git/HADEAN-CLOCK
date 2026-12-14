from derive_temporal_volume import *
args=prepare(C)
x=np.array([[m*np.log(t)+integrate(t,777011+j,*args,n=16384,tail=True) for t in [4,4.52]] for j in range(32)])
y=np.exp(x);a,b=y.mean(0);ratio=a/b;se=ratio*np.std(y[:,0]/a-y[:,1]/b,ddof=1)/np.sqrt(len(y))
save('prior_tail_integral',[[ratio,se,32,16384,777011]],'P_LUCA_le4 SE batches particles first_seed')
print(ratio,se)
