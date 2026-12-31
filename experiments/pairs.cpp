// random walk over pairs (P,Q) maximising the number of sign changes of u_P(k)-u_Q(k). long double.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <random>
#include <array>
#include <vector>
#include <algorithm>
typedef long double R; typedef std::array<double,4> V; // V: log(a/(1-b)), log((b-a)/(1-b)), log h, log l
struct Pr{R a,ba,ob,h,l;}; // a, b-a, 1-b
static Pr mk(const V&v){R A=expl(v[0]),B=expl(v[1]),s=A+B+1;return{A/s,B/s,1/s,expl(v[2]),expl(v[3])};}
static const R H=M_PI_2l;
static inline R G(const Pr&P,R k,R x){
  R d2=P.ba+P.ob-x,b=P.a+P.ba; if(d2<=0)return 9; R d=sqrtl(d2),s=sqrtl(P.a*x),p=k*P.h*sqrtl(x/P.a); if(p>=H)return 5; R r,y=x-P.ba;
  if(y>0){R B=sqrtl(b*y),an=atanl(d/B)-k*P.l*B/b;if(an<=0)return 5;r=B*tanl(an);}
  else if(y<0){R B=sqrtl(-b*y),T=tanhl(k*P.l*B/b);r=(d+B*T)/(1+d/B*T);} else r=d/(1+k*P.l*d/b);
  return p-atanl(r/s);}
static R sx(const Pr&P,R k){R lo=0,hi=std::min(P.ba+P.ob,P.a*H*H/(k*k*P.h*P.h)),fl=-H,fh=9;int side=0;
  for(int i=0;i<90;i++){R m=(fh>4||i%4==3)?(lo+hi)/2:(lo*fh-hi*fl)/(fh-fl); if(!(m>lo&&m<hi))m=(lo+hi)/2; R f=G(P,k,m); if(f==0)return m;
    if(f<0){lo=m;fl=f;if(side==-1&&fh<4)fh/=2;side=-1;}else{hi=m;fh=f;if(side==1)fl/=2;side=1;} if(hi-lo<2e-19L*hi)break;}
  return (lo+hi)/2;}
int count(const V&p,const V&q,int N,double*amp=0){
  Pr P=mk(p),Q=mk(q);auto lim=[](const Pr&P,double&lo,double&hi){R M=(P.ba+P.ob)*P.h+P.ob*P.l;R b=P.a+P.ba;lo=1e-2/std::max({M,P.h,P.l});hi=std::max({30*sqrtl(P.a/P.ba)/P.h,12*sqrtl(b/P.ba)/P.l});};
  double l1,h1,l2,h2;lim(P,l1,h1);lim(Q,l2,h2);double lo=std::min(l1,l2),hi=std::min(std::max(h1,h2),lo*1e9);
  int prev=0,c=0;double mn=1e9,cur=0;for(int i=0;i<N;i++){R k=lo*pow(hi/lo,i/(N-1.));R x=sx(P,k),y=sx(Q,k);R o1=P.ba+P.ob-x;R D=(P.a-Q.a)+(x-y);
    // noise: absolute 2e-18
    if(fabsl(D)<3e-17L)continue; int s=D>0?1:-1; if(prev&&s!=prev){c++;mn=std::min(mn,cur);cur=0;} prev=s;cur=std::max(cur,(double)(fabsl(D)/o1));}
  if(amp)*amp=std::min(mn,cur);return c;}
#ifndef NOMAIN
int main(int c,char**v){int seed=atoi(v[1]);double secs=atof(v[2]);int mode=c>3?atoi(v[3]):0;
  std::mt19937_64 g(seed);auto U=[&](double a,double b){return std::uniform_real_distribution<double>(a,b)(g);};auto Nn=[&](){return std::normal_distribution<double>()(g);};
  long hist[12]={0},n=0;double box[4][2]={{-7,7},{-7,7},{0,0},{-7,7}};time_t t0=time(0);double maxd=0;int printed=0;
  auto fix=[&](V&p,V&q)->bool{p[2]=0;
    if(mode&1){q[0]=log((double)(mk(p).a))-log1p(-(double)mk(p).a)+log1p(exp(q[1]));} // a equal
    if(mode&2){Pr P=mk(p),Q=mk(q);R M=(P.ba+P.ob)*P.h+P.ob*P.l;R r=M-(Q.ba+Q.ob)*Q.h;if(r<=0)return false;q[3]=logl(r/Q.ob);}
    for(int i=0;i<4;i++)if(i!=2&&(p[i]<-9||p[i]>9||q[i]<-9||q[i]>9))return false; return fabs(q[2])<12;};
  while(time(0)-t0<secs){V p,q;for(int i=0;i<4;i++)p[i]=U(box[i][0],box[i][1]);double s=pow(10,U(-3,.7));for(int i=0;i<4;i++)q[i]=p[i]+s*Nn();if(!fix(p,q))continue;
    int cur=count(p,q,48);
    for(int it=0;it<6000;it++){V P=p,Q=q;double s=pow(10,U(-3,.3));int w=g()%5;
      if(w==0)for(int i=0;i<4;i++){double e=s*Nn();P[i]+=e;Q[i]+=e;}
      else if(w==1){double f=exp(U(-.2,.6));for(int i=0;i<4;i++)Q[i]=P[i]+f*(Q[i]-P[i]);}
      else if(w==2){double z=0;for(int i=0;i<4;i++)z+=fabs(Q[i]-P[i]);for(int i=0;i<4;i++)Q[i]+=z*s*Nn();}
      else if(w==3)Q[g()%4]+=s*Nn(); else {int i=g()%4;double e=s*Nn();P[i]+=e;Q[i]+=e;}
      if(!fix(P,Q))continue;int z=count(P,Q,48);n++;hist[std::min(z,11)]++;
      if(z>=(mode==0?6:mode==3?4:5)&&printed<25){double am;int z2=count(P,Q,400,&am);if(z2>=(mode==0?6:mode==3?4:5)){printed++;printf("HIT mode%d %d amp %.2e P %.12g %.12g %.12g Q %.12g %.12g %.12g %.12g\n",mode,z2,am,P[0],P[1],P[3],Q[0],Q[1],Q[2],Q[3]);fflush(stdout);}}
      if(z>=cur||U(0,1)<exp(-3.*(cur-z))){p=P;q=Q;cur=z;}
      if(cur>=5){double d=0;for(int i=0;i<4;i++)d=std::max(d,fabs(q[i]-p[i]));maxd=std::max(maxd,d);}
      if(it==1500&&cur<(mode==3?2:mode?3:4))break;
      if(time(0)-t0>=secs)break;}
  }
  printf("mode %d n=%ld maxdist5=%.3g hist",mode,n,maxd);for(int i=0;i<12;i++)printf(" %ld",hist[i]);puts("");}
#endif
