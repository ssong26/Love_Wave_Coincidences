// walk inside the set of pairs with >=5 coincidences, pushing toward the only places where a 6th can enter:
// equal low-frequency moment M, equal top modulus a (or an interior fold, giving 7). Seeds: tangent output.
#define NOMAIN
#include "pairs.cpp"
struct Grid{std::vector<R> k,x;Pr P;};
static void grid(const V&p,int N,Grid&g){g.P=mk(p);const Pr&P=g.P;R b=P.a+P.ba,M=(P.ba+P.ob)*P.h+P.ob*P.l;
  double lo=3e-3/std::max({M,P.h,P.l}),hi=3*std::max(30*sqrtl(P.a/P.ba)/P.h,12*sqrtl(b/P.ba)/P.l);hi=std::min(hi,lo*1e10);
  g.k.resize(N);g.x.resize(N);for(int i=0;i<N;i++){g.k[i]=lo*pow(hi/lo,i/(N-1.));g.x[i]=sx(P,g.k[i]);}}
static int cnt(const Grid&g,const V&q,double*amp=0,double*k1=0,double*k5=0){Pr Q=mk(q);int prev=0,c=0;double cur=0,mn=1e9;
  for(size_t i=0;i<g.k.size();i++){R x=g.x[i]+(g.P.a-Q.a);int s;double v=1;
    if(x<=0)s=-1;else{R f=G(Q,g.k[i],x);R d2=Q.ba+Q.ob-x,p=std::min(H,g.k[i]*Q.h*sqrtl(x/Q.a));
      if(f<4&&fabsl(f)<p*1e-17L*(1+1/d2+1/g.x[i]))continue; s=f>0?1:-1;v=fabsl(f/p);}
    if(prev&&s!=prev){if(!c&&k1)*k1=g.k[i];c++;if(k5)*k5=g.k[i];mn=std::min(mn,cur);cur=0;}prev=s;cur=std::max(cur,v);}
  if(amp)*amp=std::min(mn,cur);return c;}
static double Mo(const V&v){Pr P=mk(v);return (P.ba+P.ob)*P.h+P.ob*P.l;}
int main(int c,char**v){int seed=atoi(v[1]);double secs=atof(v[2]);std::mt19937_64 g(seed);auto U=[&](double a,double b){return std::uniform_real_distribution<double>(a,b)(g);};auto Nn=[&](){return std::normal_distribution<double>()(g);};
  std::vector<std::array<double,7>> S;std::array<double,7> t;FILE*f=fopen(v[3],"r");while(fscanf(f,"%lf %lf %lf %lf %lf %lf %lf",&t[0],&t[1],&t[2],&t[3],&t[4],&t[5],&t[6])==7)S.push_back(t);fclose(f);
  auto enc=[](double a,double b,double h,double l){return V{log(a/(1-b)),log((b-a)/(1-b)),log(h),log(l)};};
  long n=0,h[10]={0},starts=0,ok=0;int pr=0;double rmin[2]={1e9,1e9},maxd=0,maxamp=0;time_t t0=time(0);
  while(time(0)-t0<secs){auto&s=S[g()%S.size()];V p,q;bool got=false;starts++;Grid gr;
    if(g()%12==0){p=enc(.1071,.3251,.8941,.2744);q=enc(.1076,.8568,.9623,.8747);for(int i=0;i<4;i++){if(i!=2)q[i]+=0;}double z=p[2];p[2]-=z;p[3]-=z;q[2]-=z;q[3]-=z;grid(p,64,gr);got=cnt(gr,q)>=5;}
    else{p=enc(s[0],s[1],1,s[2]);grid(p,64,gr);double mx=std::max({fabs(s[3])/s[0],fabs(s[5])/(s[1]-s[0]),fabs(s[5])/(1-s[1]),fabs(s[3])/(s[1]-s[0]),fabs(s[4]),fabs(s[6])/s[2]});
      for(double e=.3;e>1e-7&&!got;e/=2)for(int sg=-1;sg<2;sg+=2){double E=sg*e/mx;q=enc(s[0]+E*s[3],s[1]+E*s[5],1+E*s[4],s[2]+E*s[6]);if(cnt(gr,q)>=5){got=true;break;}}}
    if(!got)continue;ok++;int goal=g()%3;double cost=1e9;double st=.1;
    auto obj=[&](const V&p,const V&q,double amp){double D=0;for(int i=0;i<4;i++)D+=fabs(p[i]-q[i]);double a=fabs((double)(mk(p).a-mk(q).a))/(double)mk(p).a/D,m=fabs(log(Mo(p)/Mo(q)))/D;return goal==0?log(m+1e-300):goal==1?log(a+1e-300):-0.3*log(D+1e-300)-.2*log(amp+1e-300);};
    for(int it=0;it<30000;it++){V P=p,Q=q;Grid G2=gr;bool newP=g()%8==0;double e=st*pow(10,U(-2,0.5)),z=0;for(int i=0;i<4;i++)z+=fabs(Q[i]-P[i]);
      if(newP){V dl;for(int i=0;i<4;i++)dl[i]=i==2?0:e*Nn()*(g()%2);for(int i=0;i<4;i++){P[i]+=dl[i];Q[i]+=dl[i];}}
      else if(g()%3==0){double f=exp(e*Nn());for(int i=0;i<4;i++)Q[i]=P[i]+f*(Q[i]-P[i]);}
      if(g()%4)for(int i=0;i<4;i++)if(g()%2)Q[i]+=e*z*Nn();
      bool bad=false;for(int i=0;i<4;i++)if(fabs(P[i])>12||fabs(Q[i])>12)bad=true;if(bad)continue;
      if(newP)grid(P,64,G2);double am;int c=cnt(G2,Q,&am);n++;h[std::min(c,9)]++;
      if(c>=6){Grid g3;grid(P,500,g3);double a3;int c3=cnt(g3,Q,&a3);if(c3>=6&&pr<25){pr++;printf("HIT %d amp %.2e P %.14g %.14g %.14g Q %.14g %.14g %.14g %.14g\n",c3,a3,P[0],P[1],P[3],Q[0],Q[1],Q[2],Q[3]);fflush(stdout);}}
      if(c>=5&&am>1e-12){double o=obj(P,Q,am);if(o<cost||U(0,1)<exp(-(o-cost)*4)){p=P;q=Q;cost=o;if(newP)gr=G2;st=std::min(1.,st*1.1);double D=0;for(int i=0;i<4;i++)D+=fabs(p[i]-q[i]);maxd=std::max(maxd,D);maxamp=std::max(maxamp,am);if(goal<2)rmin[goal]=std::min(rmin[goal],exp(o));}else st=std::max(1e-4,st*.98);}else st=std::max(1e-4,st*.98);
      if((it&255)==0&&time(0)-t0>=secs)break;}
  }
  printf("n=%ld starts %ld ok %ld ratioM %.3g ratio_a %.3g maxdist %.3g maxamp %.3g hist",n,starts,ok,rmin[0],rmin[1],maxd,maxamp);for(int i=0;i<10;i++)printf(" %ld",h[i]);puts("");}
