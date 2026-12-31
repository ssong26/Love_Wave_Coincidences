// see common.h, core_unit.cpp, tail_unit.cpp
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <chrono>
#include <thread>
#include <atomic>
#include <mutex>
#include <condition_variable>
#include <cstring>
#include "common.h"
bool tail_eval(const double*c,const double*w,double z1,double*o);
static double KSW=0.45;
// tail check with its own subdivision of the parameter box, fixed z1. returns sign of W3 (0: not verified)
static int tailrec(const double*c,const double*w,double z,int flag,int dep){double o[6];if(tail_eval(c,w,z,o)){double lo=o[2*flag],hi=o[2*flag+1];if((lo>0||hi<0)&&(o[4]>0||o[5]<0))return lo>0?1:-1;}
  if(dep==0)return 0;double rel[3]={w[0]/c[0],w[1]/std::min(c[1]-c[0],1-c[1]),w[2]/c[2]};int k=std::max_element(rel,rel+3)-rel,r=0;
  for(int s=-1;s<2;s+=2){double C[3]={c[0],c[1],c[2]},W[3]={w[0],w[1],w[2]};W[k]=w[k]/2*(1+1e-12)+1e-15;C[k]=c[k]+s*w[k]/2;int q=tailrec(C,W,z,flag,dep-1);if(!q||(r&&q!=r))return 0;r=q;}return r;}

struct Box{double lo[3],hi[3];int dep,pref;};
struct PRes{bool ok=false;long cells=0,tries=0;int groups=0,flag=0,s3=0,cc=0;double z1=0,dm=0,dM=0,um=0,uM=0,I0=0,I1=0,M0=0,M1=0;int chart=0;std::string why;};
static long BUD=400;
// the slices of a chart must overlap and cover [from,to]; this does not rely on the accuracy of pow
static void need_cover(const std::vector<std::pair<Slice,bool>>&sl,bool low,double from,double to){std::vector<std::pair<double,double>> v;for(auto&S:sl)if(S.second==low)v.push_back({S.first.c-S.first.w[3],S.first.c+S.first.w[3]});std::sort(v.begin(),v.end());
  bool ok=!v.empty()&&v[0].first<=from&&v.back().second>=to;for(size_t i=1;i<v.size();i++)ok=ok&&v[i].first<v[i-1].second-1e-14;if(!ok){fprintf(stderr,"gap between slices\n");exit(3);}}
static PRes prove(const Box&X){PRes P;double c[3],w[3];for(int i=0;i<3;i++){c[i]=(X.lo[i]+X.hi[i])/2;w[i]=(X.hi[i]-X.lo[i])/2*(1+1e-10)+1e-15;}
  for(int q=0;q<2;q++){int flag=(X.pref+q)%2,s3=0;double z1=0;
    for(double z:{.06,.04,.025,.015,.01,.006}){s3=tailrec(c,w,z,flag,3);if(s3){z1=z;break;}}
    if(!z1){P.why+="tail ";continue;}
    std::vector<std::pair<Slice,bool>> sl;const int nl=5,nh=24;double kk=KSW*KSW*(1+1e-9),Z0=z1*(1-1e-9),Z1=1/KSW*(1+1e-9);
    for(int i=0;i<nh;i++){double a=Z0*pow(Z1/Z0,double(i)/nh),b=Z0*pow(Z1/Z0,double(i+1)/nh);sl.push_back({Slice{c[0],c[1],c[2],(a+b)/2,{w[0],w[1],w[2],(b-a)/2*(1+1e-10)+1e-15}},false});}
    for(int i=nl-1;i>=0;i--){double a=kk*i/nl,b=kk*(i+1)/nl;sl.push_back({Slice{c[0],c[1],c[2],(a+b)/2,{w[0],w[1],w[2],(b-a)/2*(1+1e-10)+1e-15}},true});}
    need_cover(sl,false,z1*(1-1e-10),1/KSW*(1+1e-10));need_cover(sl,true,0,KSW*KSW*(1+1e-10));
    bool bad=false,w3=false;std::vector<Amb> am;long left=BUD;for(auto&S:sl){Res r;r.s3=s3;r.budget=left;work_d(S.first,S.second,flag,r,1e-5);P.cells+=r.cells;P.tries+=r.tries;left-=r.tries;if(r.bad){bad=true;w3=r.w3||r.why[0]!='b';P.why+=r.why+" ";break;}am.insert(am.end(),r.amb.begin(),r.amb.end());}
    if(bad){if(w3)continue;break;}
    // zero count of W4 (at most 2, with multiplicity)
    double dM=-1,dm=1e300,uM=-1,um=1e300,cl=1e300,ch=-1;for(auto&x:am){if(abs(x.t)==2){cl=std::min(cl,x.lo);ch=std::max(ch,x.hi);}else if(x.t<0){dM=std::max(dM,x.hi);dm=std::min(dm,x.lo);}else{uM=std::max(uM,x.hi);um=std::min(um,x.lo);}}
    bool hd=dM>0,hu=uM>0,cv=ch>0;if(cv){P.M0=cl;P.M1=ch;}
    if(!cv&&hd&&hu&&!(dM<um*(1-1e-9)||uM<dm*(1-1e-9))){cv=true;cl=std::min(dm,um);ch=std::max(dM,uM);} // overlapping ranges: use curvature on the hull
    if(cv){ // want one interval I=[cl,ch] in k on which W4 is strictly concave (convex): up (down) cells may lie only below I, down (up) cells only above
      int type=0;for(auto&x:am)if(abs(x.t)==2){if(type&&type!=x.t){type=9;break;}type=x.t;}
      if(type==9){P.why+="curvature mix ";break;}
      if(!type)type=-2; // guess: concave
      double lo=cl,hi=ch;if(type<0){if(hu)hi=std::max(hi,uM);if(hd)lo=std::min(lo,dm);}else{if(hd)hi=std::max(hi,dM);if(hu)lo=std::min(lo,um);}
      bool lw=lo<0.2;double A=lw?lo*lo*(1-1e-9):1/hi*(1-1e-9),Bq=lw?hi*hi*(1+1e-9):1/lo*(1+1e-9);
      int s=curv_d(Slice{c[0],c[1],c[2],(A+Bq)/2,{w[0],w[1],w[2],(Bq-A)/2*(1+1e-10)+1e-15}},lw,BUD,P.tries);
      if(s*type<=0){P.why+="curvature ";break;}
      P.cc=type;P.I0=lo;P.I1=hi;P.chart=lw?1:2;}
    P.ok=true;P.groups=hd+hu;P.flag=flag;P.s3=s3;P.z1=z1;if(hd){P.dm=dm;P.dM=dM;}if(hu){P.um=um;P.uM=uM;}return P;}
  return P;}
// cover a0 a1 b0 b1 l0 l1 nthreads logfile [maxdepth [maxseconds]] ; b0,b1 are absolute.  env KSW,BUD
// optional env SEED=n: first cut the box into n equal parts per direction
int main(int n,char**v){if(n<9)return 2;if(getenv("KSW"))KSW=atof(getenv("KSW"));if(getenv("BUD"))BUD=atol(getenv("BUD"));int sd=getenv("SEED")?atoi(getenv("SEED")):1;
  double q[6];for(int i=0;i<6;i++)q[i]=atof(v[i+1]);int nth=atoi(v[7]);FILE*lg=fopen(v[8],"w");int maxd=n>9?atoi(v[9]):30;double maxs=n>10?atof(v[10]):1e9;
  std::vector<Box> st;for(int i=sd-1;i>=0;i--)for(int j=sd-1;j>=0;j--)for(int k=sd-1;k>=0;k--){int I[3]={i,j,k};Box b;b.dep=0;b.pref=0;for(int d=0;d<3;d++){auto g=[&](int m){return m==sd?q[2*d+1]:q[2*d]+(q[2*d+1]-q[2*d])*m/sd;};b.lo[d]=g(I[d]);b.hi[d]=g(I[d]+1);}st.push_back(b);}
  std::mutex mu;std::condition_variable cv;int busy=0;long ok=0,bad=0,cells=0,tries=0,gh[3]={0},fl[2]={0};double vol=0,tot=1;for(int d=0;d<3;d++)tot*=q[2*d+1]-q[2*d];auto T0=std::chrono::steady_clock::now();auto el=[&]{return std::chrono::duration<double>(std::chrono::steady_clock::now()-T0).count();};double lastp=0;
  auto fn=[&]{std::unique_lock<std::mutex> L(mu);for(;;){while(st.empty()&&busy)cv.wait(L);if(st.empty())return;Box b=st.back();st.pop_back();if(el()>maxs){bad++;continue;}busy++;L.unlock();PRes P=prove(b);L.lock();busy--;cells+=P.cells;tries+=P.tries;
      fprintf(lg,"%s %.17g %.17g %.17g %.17g %.17g %.17g dep %d flag %d s3 %d z1 %g groups %d curv %d down %.17g %.17g up %.17g %.17g marked %.17g %.17g I %.17g %.17g chart %d cells %ld tries %ld %s\n",P.ok?"OK":"SPLIT",b.lo[0],b.hi[0],b.lo[1],b.hi[1],b.lo[2],b.hi[2],b.dep,P.flag,P.s3,P.z1,P.groups,P.cc,P.dm,P.dM,P.um,P.uM,P.M0,P.M1,P.I0,P.I1,P.chart,P.cells,P.tries,P.why.c_str());fflush(lg);
      if(P.ok){ok++;gh[P.groups]++;fl[P.flag]++;double V=1;for(int d=0;d<3;d++)V*=b.hi[d]-b.lo[d];vol+=V;}
      else if(b.dep>=maxd){bad++;printf("GAVE UP %g %g %g : %s\n",b.lo[0],b.lo[1],b.lo[2],P.why.c_str());}
      else{double r[3]={(b.hi[0]-b.lo[0])/b.lo[0],(b.hi[1]-b.lo[1])/std::min(b.lo[1]-b.hi[0]>0?b.lo[1]-b.hi[0]:1e-9,1-b.hi[1]),0.5*(b.hi[2]-b.lo[2])/b.lo[2]};int k=std::max_element(r,r+3)-r;double m=(b.lo[k]+b.hi[k])/2;Box x=b,y=b;x.hi[k]=m;y.lo[k]=m;x.dep=y.dep=b.dep+1;st.push_back(y);st.push_back(x);}
      if(el()-lastp>10){lastp=el();printf("t=%.0f ok %ld done %.4f%% queue %zu\n",lastp,ok,100*vol/tot,st.size());fflush(stdout);}
      cv.notify_all();}};
  std::vector<std::thread> th;for(int i=0;i<nth;i++)th.emplace_back(fn);for(auto&t:th)t.join();
  printf("%s ok %ld bad %ld cells %ld tries %ld groups %ld %ld %ld flags %ld %ld volume %.6f%% t=%.1f\n",bad?"INCOMPLETE":"VERIFIED",ok,bad,cells,tries,gh[0],gh[1],gh[2],fl[0],fl[1],100*vol/tot,el());return bad!=0;}
