// Two-layer Love waves: fundamental squared speed u(k)=a+x, and sensitivities. quad precision.
#include <array>
#include <ctime>
#include <quadmath.h>
#include <cmath>
#include <vector>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <algorithm>
typedef __float128 Q;
struct Pr{Q a,b,h,l;};
// returns G(u)=p - atan(r1/sqrt(a x)); +1 if u is above the admissible range
static inline Q G(const Pr&P,Q k,Q x,Q*r1o=0){
  Q u=P.a+x,d2=1-u; if(d2<=0) return 9; Q d=sqrtq(d2);
  Q s=sqrtq(P.a*x),p=k*P.h*sqrtq(x/P.a); if(p>=M_PI_2q) return 5;
  Q r;
  if(u>P.b){Q B=sqrtq(P.b*(u-P.b)),t=k*P.l*B/P.b,an=atanq(d/B)-t; if(an<=0) return 5; r=B*tanq(an);}
  else if(u<P.b){Q B=sqrtq(P.b*(P.b-u)),T=tanhq(k*P.l*B/P.b); r=(d+B*T)/(1+d/B*T);}
  else r=d/(1+k*P.l*d/P.b);
  if(r1o)*r1o=r;
  return p-atanq(r/s);
}
static Q solvex(const Pr&P,Q k){
  Q hi=1-P.a, lim=P.a*M_PI_2q*M_PI_2q/(k*k*P.h*P.h); if(lim<hi)hi=lim; Q lo=0;
  Q fl=-M_PI_2q,fh=9;
  for(int i=0;i<14;i++){Q m=(lo+hi)/2,f=G(P,k,m); if(f<0){lo=m;fl=f;}else{hi=m;fh=f;}}
  int side=0;
  for(int i=0;i<200;i++){
    Q m; if(fh>4||i%4==3) m=(lo+hi)/2; else m=(lo*fh-hi*fl)/(fh-fl);
    if(!(m>lo&&m<hi)) m=(lo+hi)/2;
    Q f=G(P,k,m);
    if(f<0){lo=m;fl=f; if(side==-1&&fh<4)fh/=2; side=-1;} else {hi=m;fh=f; if(side==1)fl/=2; side=1;}
    if(fabsq(hi-lo)<1e-31Q*hi||f==0) return f==0?m:(lo+hi)/2;
  }
  return (lo+hi)/2;
}
// phi: coefficients (positive common factor dropped) of da, -dh, db, -dl in du at fixed k
static void sens(const Pr&P,Q k,Q x,Q*phi){
  Q u=P.a+x,d2=1-u,d=sqrtq(d2),w1,q1,J;
  if(u>P.b){Q B=sqrtq(P.b*(u-P.b)),t=k*P.l*B/P.b,p0=atanq(d/B),A2=1+d2/(B*B),an=p0-t;
    w1=sqrtq(A2)*cosq(an);q1=B*sqrtq(A2)*sinq(an);
    Q sc=(sinq(2*p0)-sinq(2*an))/(4*t); J=A2*((0.5Q+sc)+B*B/(P.b*P.b)*(0.5Q-sc));
  }else{Q B=sqrtq(P.b*(P.b-u)),T=k*P.l*B/P.b,D=d/B,c=coshq(T),s=sinhq(T);
    w1=c+D*s;q1=d*c+B*s; Q S=sinhq(2*T)/(2*T),C=s*s/T;
    J=(1+D*D)/2*S+(1-D*D)/2+D*C+B*B/(P.b*P.b)*((1+D*D)/2*S+(D*D-1)/2+D*C);
  }
  Q W2=w1*w1+q1*q1/(P.a*x),p=k*P.h*sqrtq(x/P.a);
  Q sc=sinq(2*p)/(4*p);
  Q Ia=P.h*W2*((0.5Q+sc)+x/P.a*(0.5Q-sc));
  phi[0]=Ia;phi[1]=x*w1*w1+q1*q1/P.a;phi[2]=P.l*J;phi[3]=(1-P.b)*(1+d2/P.b);
}
