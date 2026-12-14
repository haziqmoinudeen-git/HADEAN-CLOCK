  // Invertible scaling of times above a fixed hinge. Preserve each observed
  // length via translations of log-rates, with unit conditional Jacobian.
  if(it%3==0) {
    double hinge=(it%6==0 ? 4.52 : 2.0);
    double h=(2*unif()-1)*(post?.135:.24), mult=exp(h), t2[N],dl[N],lr=0;
    fill(t2,t2+N,0.);
    for(int i:drivers){
      double x=age_[i];
      t2[i]=(x>hinge?hinge+(x-hinge)*mult:x);
      if(x>hinge)lr+=h+cal[i].logf(t2[i])-cal[i].logf(x);
    }
    if(post)for(int i:active){
      int q=grp[par[i]],p=grp[i];
      dl[i]=log((age_[q]-age_[p])/(t2[q]-t2[p]));
      lr-=(sq(logr[i]+dl[i]-mu+var/2)-sq(logr[i]-mu+var/2))/(2*var);
    }
    if(yes(lr)){
      for(int i:drivers)age_[i]=t2[i];
      if(post)for(int i:active)rate[i]=exp(logr[i]+=dl[i]);
    }
  }
