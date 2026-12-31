#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <array>
#include <algorithm>
#include <stdexcept>
#include "common.h"
namespace unit_d{
#include "tmcore.h"
static const double CCW=getenv("CCW")?atof(getenv("CCW")):0.12;
static const double TBIG=getenv("TBIG")?atof(getenv("TBIG")):1.0;
static double rootd(double a,double b,double l,double k){ // s=p^2 by bisection, plain double (only a guess)
  double lo=0,hi=std::min(M_PI*M_PI/4,k*k*(1-a)/a);for(int i=0;i<80;i++){double s=(lo+hi)/2,x=a*s/(k*k),u=a+x,d=sqrt(std::max(0.,1-u)),B2=b*(u-b),m=k*l/b,w,q;
    if(B2>0){double B=sqrt(B2),t=m*B;w=cos(t)+d/B*sin(t);q=d*cos(t)-B*sin(t);if(q<0||t>M_PI/2){hi=s;continue;}}else{double B=sqrt(-B2),t=m*B;w=cosh(t)+(B?d/B*sinh(t):d*m);q=d*cosh(t)+B*sinh(t);}
    double f=a*s/k*(s>0?sin(sqrt(s))/sqrt(s):1)*w-cos(sqrt(s))*q;(f<0?lo:hi)=s;}return (lo+hi)/2;}
static double guess(const Cell&K,bool low){double k=low?std::sqrt((double)K.c):1/K.c;if(!low)return rootd(K.a,K.b,K.l,k);double kk=std::max(k,1e-4),s=rootd(K.a,K.b,K.l,kk),u=K.a+K.a*s/(kk*kk);return kk<1e-3?(1-K.a)+(1-K.b)*K.l:sqrt(std::max(1e-30,1-u))/kk;}
static bool isbig(const Cell&K,bool low,double g){if(low)return false;double B2=K.b*(K.b-K.a-K.a*g*K.c*K.c);return B2>0&&K.l/K.b/K.c*sqrt(B2)>TBIG;}
static int sgn(B z){return z.pos()?1:z.neg()?-1:0;}
// contribution of each variable to the uncertainty of a value
static int worst(const TM&g){real s[4]={0};int i0=1;if(g.r>(g.dev()-g.r)*.5)i0=MM.cnt[DEG-1];for(int i=i0;i<NM;i++)for(int v=0;v<4;v++)s[v]+=fabs(g.c[i])*MM.e[i][v];return std::max_element(s,s+4)-s;}
void work_d(Slice K0_,bool low,int flag,Res&R,double minrel){
  Cell K0{K0_.a,K0_.b,K0_.l,K0_.c,{K0_.w[0],K0_.w[1],K0_.w[2],K0_.w[3]}};std::vector<Cell> st{K0};
  while(!st.empty()&&!R.bad){Cell K=st.back();st.pop_back();if(++R.tries>R.budget){R.bad=true;char s[160];snprintf(s,160,"budget[%s c=%.3g w=%.2g,%.2g,%.2g,%.2g]",low?"low":"high",(double)K.c,(double)(K.w[0]/K.a),(double)(K.w[1]/(K.b-K.a)),(double)(K.w[2]/K.l),(double)(K.w[3]/K.c));R.why=s;break;}int split=-1;
    try{double g=guess(K,low);bool big=isbig(K,low,g);Out o=build(low,K,g,big);const TM&w3=flag?o.W3b:o.W3a;int s2=sgn(o.W2.range()),s3=sgn(w3.range()),s4=sgn(o.W4.range());
      R.w3=false;if(!s2)split=worst(o.W2);else if(!s3){split=worst(w3);R.w3=true;}else{if(!low)s3=-s3;if(split<0&&R.s3&&R.s3!=s3){R.bad=true;R.why="W3 sign";break;}R.s3=s3;
        if(!s4){int sd=sgn(o.dW4.range());if(!sd){int s5=sgn(build(low,K,g,big,5).ddW4.range());double rz=low?K.w[3]/.2:K.w[3]/K.c;if(s5&&rz>=CCW)split=3;else if(s5){double c0=std::max<double>(0.,K.c-K.w[3]),c1=K.c+K.w[3];R.amb.push_back(low?Amb{std::sqrt(c0)*(1-1e-15),std::sqrt(c1)*(1+1e-15),2*s5}:Amb{1/c1*(1-1e-15),1/c0*(1+1e-15),2*s5});R.cells++;continue;}else{B e4=o.W4.range(),ed=o.dW4.range();split=(fabs(e4.m)/e4.r>fabs(ed.m)/ed.r)?worst(o.W4):worst(o.dW4);}}
          else{if(!low)sd=-sd;double c0=std::max<double>(0.,K.c-K.w[3]),c1=K.c+K.w[3];R.amb.push_back(low?Amb{std::sqrt(c0)*(1-1e-15),std::sqrt(c1)*(1+1e-15),sd}:Amb{1/c1*(1-1e-15),1/c0*(1+1e-15),sd});}}}
      if(split<0){R.cells++;continue;}
    }catch(Fail&f){double best=-1;double rel[4]={K.w[0]/K.a,K.w[1]/std::min<double>(K.b-K.a,1-K.b),K.w[2]/K.l,low?K.w[3]/.1:K.w[3]/K.c};for(int i=0;i<4;i++)if(rel[i]>best){best=rel[i];split=i;}}
    double rel=split==3?(low?K.w[3]/.2:K.w[3]/K.c):K.w[split]/(split==0?K.a:split==1?K.b-K.a:K.l);if(rel<minrel){R.bad=true;char s[200];snprintf(s,200,"stuck %s c=%.6g P=%.5g %.5g %.5g w=%.1e %.1e %.1e %.1e",low?"low":"high",(double)K.c,(double)K.a,(double)K.b,(double)K.l,(double)K.w[0],(double)K.w[1],(double)K.w[2],(double)K.w[3]);R.why=s;break;}
    real*cc[4]={&K.a,&K.b,&K.l,&K.c};for(int s=-1;s<2;s+=2){Cell L=K;real*lc[4]={&L.a,&L.b,&L.l,&L.c};*lc[split]=*cc[split]+s*K.w[split]/2;L.w[split]=K.w[split]/2*(1+1e-12)+1e-15;st.push_back(L);}
  }}
int curv_d(Slice K0_,bool low,long budget,long&tries){Cell K0{K0_.a,K0_.b,K0_.l,K0_.c,{K0_.w[0],K0_.w[1],K0_.w[2],K0_.w[3]}};std::vector<Cell> st{K0};int S=0;
  while(!st.empty()){Cell K=st.back();st.pop_back();tries++;if(--budget<0)return 0;int split=3;
    try{double g=guess(K,low);TM q=build(low,K,g,isbig(K,low,g),5).ddW4;int s=sgn(q.range());if(s){if(S&&s!=S)return 0;S=s;continue;}split=worst(q);}catch(Fail&){double rel[4]={K.w[0]/K.a,K.w[1]/std::min<double>(K.b-K.a,1-K.b),K.w[2]/K.l,low?K.w[3]/.1:K.w[3]/K.c};split=std::max_element(rel,rel+4)-rel;}
    real*cc[4]={&K.a,&K.b,&K.l,&K.c};for(int s=-1;s<2;s+=2){Cell L=K;real*lc[4]={&L.a,&L.b,&L.l,&L.c};*lc[split]=*cc[split]+s*K.w[split]/2;L.w[split]=K.w[split]/2*(1+1e-12)+1e-15;st.push_back(L);}}
  return S;}
}
void work_d(Slice a,bool b,int c,Res&d,double e){unit_d::work_d(a,b,c,d,e);}
int curv_d(Slice a,bool b,long c,long&d){return unit_d::curv_d(a,b,c,d);}
