// Specialised Metropolis kernel for the 246-leaf, 197-observed EF braced model.
#include <bits/stdc++.h>
using namespace std;
constexpr int N=491,K=391,R=246,L=247;
mt19937_64 rng;
double unif(){return (double(rng()>>11)+.25)*0x1.0p-53;}
bool yes(double l){return l>=0 || log(unif())<l;}
double sq(double x){return x*x;}
struct Foss {
 int type; double a,b,l,r;
 double logf(double x)const{
  if(!type)return 0;
  if(type==4)return a*log(b)-lgamma(a)+(a-1)*log(x)-b*x;
  if(type==2)return log((1-l)/b)-max(0.,x-b)*((1-l)/(b*l));
  assert(type==3);
  double z=(1-l-r)/(b-a);
  return log(z)+(x<a?(z*a/l-1)*log(x/a):-max(0.,x-b)*z/r);
 }
} cal[N];
int par[N],grp[N],br[N];
double age_[N],logr[N],rate[N],b[K],g[K],H[K][K],ref_[K],z[K],grad_[K],ll,mu,var;
vector<int> adj[N],drivers,active;
bool post;
double u(double x){return 2*asin(sqrt(.95-.95*exp(-x/.95)));}
void refresh(bool check){
 double fresh=0;
 fill(b,b+K,0.);
 for(int i:active)b[br[i]]+=rate[i]*(age_[grp[par[i]]]-age_[grp[i]]);
 for(int k=0;k<K;k++)z[k]=u(b[k])-ref_[k];
 for(int k=0;k<K;k++){
  double v=0;for(int j=0;j<K;j++)v+=H[k][j]*z[j];
  grad_[k]=g[k]+v;fresh+=z[k]*(g[k]+.5*v);
 }
 if(check && fabs(fresh-ll)>1e-6){cerr<<fresh<<" != "<<ll;exit(2);}
 ll=fresh;
}
struct Move{
 int n=0,ix[32];double delta[32],dz[32],d=0;
 void add(int k,double db){
   if(k<0)return;
   int j=0;while(j<n&&ix[j]!=k)j++;
   if(j==n){assert(n<32);ix[n]=k;delta[n++]=0;}
   delta[j]+=db;
 }
 double eval(){
  for(int j=0;j<n;j++){
   int k=ix[j];double v=dz[j]=u(max(0.,b[k]+delta[j]))-ref_[k]-z[k];
   d+=v*(grad_[k]+.5*H[k][k]*v);
   for(int i=0;i<j;i++)d+=v*H[k][ix[i]]*dz[i];
  }
  return d;
 }
 void apply(){
   ll+=d;
   for(int i=0;i<n;i++){
    int k=ix[i];b[k]+=delta[i];z[k]+=dz[i];
    for(int j=0;j<K;j++)grad_[j]+=dz[i]*H[k][j];
   }
 }
};
double lnrate(double m,double v){
 double sum=0;for(int i:active)sum+=sq(logr[i]-m+.5*v);
 return -.5*(sum/v+active.size()*log(v))+2*m-2.5*exp(m)+log(v)-10*v;
}
int main(int argc,char**argv){
 // seed use_data burn retained_stride samples root_type shape upper_or_rate direct_luca
 assert(argc==10);rng.seed(atoi(argv[1]));post=atoi(argv[2]);
 int burn=atoi(argv[3]),thin=atoi(argv[4]),samples=atoi(argv[5]);
 ifstream f("runs/EF_clock/probe");
 int s,ng,mir;double lt,lr,ll0;
 f>>s>>ng>>mir>>lt>>lr>>ll0>>mu>>var;
 assert(s==246&&ng==197&&mir==121);
 double lrate=0,ltime=0;
 for(int i=0;i<N;i++){
  int j,lab,use;auto& c=cal[i];
  f>>j>>par[i]>>lab>>c.type>>use>>c.a>>c.b>>c.l>>c.r>>age_[i]>>rate[i];
  assert(j==i&&(c.type!=0)==bool(use));grp[i]=lab>0?lab:i;
  if(i>=R&&grp[i]==i){drivers.push_back(i);ltime+=c.logf(age_[i]);}
  assert(age_[i]==age_[grp[i]]);
  if(i!=R){
   logr[i]=log(rate[i]);
   lrate+=-.5*(log(2*M_PI*var)+sq(logr[i]-log(mu)+.5*var)/var)-logr[i];
  }
 }
 assert(drivers.size()==124&&grp[367]==L);
 int gp[K+2],sp[K+2],bi[K+2];
 for(int i=0;i<K+2;i++){int j;f>>j>>gp[i]>>sp[i]>>bi[i];assert(i==j);}
 fill(br,br+N,-1);
 for(int i=0;i<K+2;i++)if(gp[i]>=0)
  for(int j=sp[i];j!=sp[gp[i]];j=par[j]){assert(j>=0&&br[j]<0);br[j]=bi[i];}
 for(int i=0;i<N;i++)if(i!=R){
  adj[grp[i]].push_back(i);adj[grp[par[i]]].push_back(i);
  if(br[i]>=0)active.push_back(i);
 }
 ifstream h("runs/EF_pruned/out.BV");string tok;h>>s;assert(s==ng);
 getline(h,tok);while(getline(h,tok)&&tok.size()<100);
 double J[K],J2[K];
 for(int k=0;k<K;k++){
  double x;h>>x;ref_[k]=u(x);double v=sin(ref_[k]/2),c=cos(ref_[k]/2),e=1-v*v/.95;
  J[k]=v*c/e;J2[k]=.5*(c*c-v*v)/e+sq(J[k])/.95;
 }
 for(double&x:g)h>>x;h>>tok;assert(tok=="Hessian");
 for(int i=0;i<K;i++)for(int j=0;j<K;j++)h>>H[i][j];
 assert(h);
 for(int i=0;i<K;i++){
  for(int j=0;j<K;j++)H[i][j]=H[j][i]=H[max(i,j)][min(i,j)];
 }
 for(int i=0;i<K;i++){
  for(int j=0;j<K;j++)H[i][j]*=J[i]*J[j];
  H[i][i]+=g[i]*J2[i];g[i]*=J[i];
 }
 refresh(false);
 cerr<<setprecision(14)<<"checks "<<ll-ll0<<" "<<ltime/lt-1<<" "<<lrate-lr<<" active "<<active.size()<<endl;
 assert(fabs(ll-ll0)<1e-7&&fabs(ltime/lt-1)<1e-12&&fabs(lrate-lr)<1e-7);
 cal[R]={atoi(argv[6]),atof(argv[7]),atof(argv[8]),1e-300,0};
 if(!atoi(argv[9]))cal[L].type=0;
 // Feasible starts from propagated windows on the quotient DAG.
 double lo[N]={},hi[N]={};
 for(int i:drivers){
  lo[i]=cal[i].type==3?cal[i].a:0;
  hi[i]=cal[i].type?cal[i].b:1e6;
 }
 if(cal[R].type==4)hi[R]=max(10.,cal[R].a/cal[R].b*2.);
 for(int n=0;n<124;n++)
  for(int i=R+1;i<N;i++){
   int a=grp[par[i]],j=grp[i];lo[a]=max(lo[a],lo[j]+.0001);hi[j]=min(hi[j],hi[a]-.0001);
  }
 auto left=drivers;
 while(!left.empty()){
  bool step=false;
  for(int i:drivers)if(lo[i]<hi[i]){
   double a=lo[i],c=hi[i];assert(c>a);
   double v=a+(.15+.7*unif())*(c-a);
   age_[i]=lo[i]=hi[i]=v;
   left.erase(find(left.begin(),left.end(),i));step=true;
   for(int n=0;n<124;n++)for(int m=R+1;m<N;m++){
    int p=grp[par[m]],q=grp[m];lo[p]=max(lo[p],lo[q]+1e-6);hi[q]=min(hi[q],hi[p]-1e-6);
   }
   break;
  }
  assert(step);
 }
 for(int i:drivers)assert(cal[i].logf(age_[i])>-1e5);
 mu=log(.2+.6*unif());var=.1+unif();
 for(int i:active)rate[i]=exp(logr[i]=mu-var/2);
 refresh(false);
 double step[N],rs[N];fill(step,step+N,.2);fill(rs,rs+N,.5);
 double accept[3]={},propose[3]={};
 cout<<"iter\tdup\tluca\tmu\tsigma2\tlnL\tlnTime\tmaxHardError\n";
 for(int it=-burn;it<samples*thin;it++){
  double eta=it<0?.08/sqrt(1+(burn+it)/100.):0;
  for(int i:drivers){
   double a=0,c=INFINITY,x=age_[i];
   for(int m:adj[i]){
    if(grp[m]==i)c=min(c,age_[grp[par[m]]]);
    else a=max(a,age_[grp[m]]);
   }
   assert(x>a&&x<c);
   double y=x+(2*unif()-1)*step[i];
   if(y<a)y=2*a-y;
   else if(y>c)y=2*c-y;
   bool ok=false;
   if(y>a&&y<c){
    Move M;
    if(post)for(int j:adj[i])M.add(br[j],(grp[j]==i?x-y:y-x)*rate[j]);
    ok=yes(cal[i].logf(y)-cal[i].logf(x)+M.eval());
    if(ok){age_[i]=y;M.apply();}
   }
   if(it<0)step[i]*=exp(eta*(ok-.4));
   if(i<=L){accept[i-R]+=ok;propose[i-R]++;}
  }
  if(post){
   for(int i:active){
    double x=logr[i],y=x+rs[i]*(2*unif()-1),rnew=exp(y);
    Move M;M.add(br[i],(rnew-rate[i])*(age_[grp[par[i]]]-age_[grp[i]]));
    bool ok=yes(M.eval()+(x-y)*(x+y-2*mu+var)/(2*var));
    if(ok){M.apply();rate[i]=rnew;logr[i]=y;}
    accept[2]+=ok;propose[2]++;
    if(it<0)rs[i]*=exp(eta*(ok-.4));
   }
   double v=var*exp(.15*(2*unif()-1));
   if(yes(lnrate(mu,v)-lnrate(mu,var)))var=v;
   double m=mu+2.5*sqrt(var/active.size())*(2*unif()-1);
   if(yes(lnrate(m,var)-lnrate(mu,var)))mu=m;
   if(it%100==0)refresh(true);
  }
  if(it>=0&&(it+1)%thin==0){
   double t=0,err=0;
   for(int i:drivers){
    auto c=cal[i];double v=age_[i];t+=c.logf(v);
    if(c.type==3&&c.l<1e-90)err=max(err,c.a-v);
    if((c.type==2&&c.l<1e-90)||(c.type==3&&c.r<1e-90))err=max(err,v-c.b);
   }
   assert(err<1e-9);
   cout<<setprecision(11)<<it+1<<"\t"<<age_[R]<<"\t"<<age_[L]<<"\t"<<(post?exp(mu):0)<<"\t"<<(post?var:0)<<"\t"<<(post?ll:0)<<"\t"<<t<<"\t"<<err<<"\n";
  }
 }
 cerr<<"accept "<<accept[0]/propose[0]<<" "<<accept[1]/propose[1]<<" "<<accept[2]/propose[2]<<endl;
}
