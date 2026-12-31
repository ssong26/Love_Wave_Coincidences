// Taylor models: polynomial of degree <=DEG in 4 variables y_i in [-1,1] (real coefficients) + remainder radius r,
// and truncated power series in t with Taylor-model coefficients.  Uses ball scalars B from jet.h.
#ifndef DEG
#define DEG 5
#endif
#include "jet.h"
struct Mon{int n;std::vector<std::array<int,4>> e;int cnt[DEG+1];std::vector<std::array<int,3>> pr;std::vector<int> st;
  Mon(){Tab T(DEG);n=T.n;e=T.e;for(int d=0;d<=DEG;d++)cnt[d]=T.cnt[d];st=T.st;for(int k=0;k<n;k++)for(int q=T.st[k];q<T.st[k+1];q++)pr.push_back({k,T.pr[q].first,T.pr[q].second});}};
static const Mon MM;
constexpr int binom_(int n,int k){return k==0?1:binom_(n-1,k-1)*n/k;} const int NM=binom_(DEG+4,4);
static int PRS[binom_(DEG+8,8)][2];static int PST[NM+1];
struct InitP{InitP(){for(int k=0;k<=NM;k++)PST[k]=MM.st[k];for(size_t q=0;q<MM.pr.size();q++){PRS[q][0]=MM.pr[q][1];PRS[q][1]=MM.pr[q][2];}}};static InitP initp_;
struct TM{real c[NM];real r;TM(){for(real&x:c)x=0;r=0;}TM(B b){for(real&x:c)x=0;c[0]=b.m;r=b.r;}
  void degsum(real*s)const{for(int d=0;d<=DEG;d++){real t=0;for(int i=d?MM.cnt[d-1]:0;i<MM.cnt[d];i++)t+=std::fabs(c[i]);s[d]=t*(1+1e-13);}}
  real dev()const{real t=0;for(int i=1;i<NM;i++)t+=std::fabs(c[i]);return (t+r)*(1+1e-12)+TINY;}
  B range()const{return B(c[0],dev());} };
static inline void chk(TM&a){if(!(a.r<1e200))throw Fail("ovf");}
// exactly zero Taylor models are recognised and kept exact
static bool zero(const TM&a){if(a.r!=0)return false;for(real x:a.c)if(x!=0)return false;return true;}
static TM operator+(const TM&a,const TM&b){if(zero(a))return b;if(zero(b))return a;TM o;real s=0;for(int i=0;i<NM;i++){o.c[i]=a.c[i]+b.c[i];s+=std::fabs(o.c[i]);}o.r=(a.r+b.r+EPS*s)*(1+1e-12)+TINY;chk(o);return o;}
static TM operator-(const TM&a);
static TM operator-(const TM&a,const TM&b){if(zero(b))return a;if(zero(a))return -b;TM o;real s=0;for(int i=0;i<NM;i++){o.c[i]=a.c[i]-b.c[i];s+=std::fabs(o.c[i]);}o.r=(a.r+b.r+EPS*s)*(1+1e-12)+TINY;chk(o);return o;}
static TM operator-(const TM&a){TM o=a;for(real&x:o.c)x=-x;return o;}
static TM operator*(const TM&a,B b){if(zero(a))return a;TM o;real s=0;for(int i=0;i<NM;i++){o.c[i]=a.c[i]*b.m;s+=std::fabs(a.c[i]);}o.r=(a.r*(std::fabs(b.m)+b.r)+s*b.r+EPS*(s*std::fabs(b.m)))*(1+1e-12)+TINY;chk(o);return o;}
static TM operator+(const TM&a,B b){TM o=a;o.c[0]=a.c[0]+b.m;o.r=(a.r+b.r+EPS*std::fabs(o.c[0]))*(1+1e-12)+TINY;return o;}
static TM operator*(const TM&a,const TM&b){if(zero(a))return a;if(zero(b))return b;TM o;for(int k=0;k<NM;k++){real s=0;for(int q=PST[k];q<PST[k+1];q++)s+=a.c[PRS[q][0]]*b.c[PRS[q][1]];o.c[k]=s;}
  real x[DEG+1],y[DEG+1],X=0,Y=0,ov=0;a.degsum(x);b.degsum(y);for(int i=0;i<=DEG;i++){X+=x[i];Y+=y[i];for(int j=DEG+1-i;j<=DEG;j++)if(j>=0)ov+=x[i]*y[j];}
  o.r=(ov+X*b.r+Y*a.r+a.r*b.r+300*EPS*(X*Y))*(1+1e-12)+TINY;chk(o);return o;} // each coefficient has <=C(..)<300 terms
static const int KM=5;
struct S{int K;TM c[KM+1];S(int K=0):K(K){}};
static S cS(const TM&a,int K){S o(K);o.c[0]=a;return o;} static S cS(B a,int K){return cS(TM(a),K);}
static S operator+(const S&a,const S&b){S o(std::min(a.K,b.K));for(int i=0;i<=o.K;i++)o.c[i]=a.c[i]+b.c[i];return o;}
static S operator-(const S&a,const S&b){S o(std::min(a.K,b.K));for(int i=0;i<=o.K;i++)o.c[i]=a.c[i]-b.c[i];return o;}
static S operator-(const S&a){S o(a.K);for(int i=0;i<=o.K;i++)o.c[i]=-a.c[i];return o;}
static S operator*(const S&a,B b){S o(a.K);for(int i=0;i<=o.K;i++)o.c[i]=a.c[i]*b;return o;}
static S operator+(const S&a,B b){S o=a;o.c[0]=o.c[0]+b;return o;}
static S operator*(const S&a,const S&b){S o(std::min(a.K,b.K));for(int i=0;i<=o.K;i++){if(zero(a.c[i]))continue;for(int j=0;i+j<=o.K;j++)if(!zero(b.c[j]))o.c[i+j]=o.c[i+j]+a.c[i]*b.c[j];}return o;}
// f[j]: Taylor coefficients at the centre g.c[0], j<=DEG ; frem: coefficient DEG+1 over the whole range
static TM compT(const B*f,B frem,const TM&g){TM h=g;h.c[0]=0;real dv=g.dev();TM o(f[DEG]);for(int j=DEG-1;j>=0;j--){o=o*h;o=o+f[j];}real p=1;for(int j=0;j<=DEG;j++)p*=dv;p=std::max<real>(p,1e-300);/*underflow*/o.r=(o.r+frem.mag()*p)*(1+1e-12);chk(o);return o;}
template<class F> static S compS(F tay,const S&g){// tay(B x,int N) -> coefficients 0..N of the function at/over x
  int K=g.K;std::vector<B> f=tay(B(g.c[0].c[0]),DEG+K),R=tay(g.c[0].range(),DEG+K+1);S h=g;h.c[0]=TM();
  auto coef=[&](int j){B a[DEG+1];for(int i=0;i<=DEG;i++){real bi=1;for(int q=1;q<=j;q++)bi=bi*(i+q)/q;a[i]=f[i+j]*B(bi);}real bi=1;for(int q=1;q<=j;q++)bi=bi*(DEG+1+q)/q;return compT(a,R[DEG+1+j]*B(bi),g.c[0]);};
  S o=cS(coef(K),K);for(int j=K-1;j>=0;j--){o=o*h;o.c[0]=o.c[0]+coef(j);}return o;}
static TM invT(const TM&a){B x(a.c[0]),q=inv(x),R=inv(a.range());B f[DEG+1],p=q;for(int j=0;j<=DEG;j++){f[j]=(j&1)?-p:p;p=p*q;}B rr=R;for(int j=0;j<=DEG;j++)rr=rr*R;return compT(f,rr,a);}
static S operator/(const S&a,const S&b){S o(std::min(a.K,b.K));TM q=invT(b.c[0]);for(int n=0;n<=o.K;n++){TM s=a.c[n];for(int i=1;i<=n;i++)if(!zero(b.c[i]))s=s-b.c[i]*o.c[n-i];o.c[n]=s*q;}return o;}
static TM sqrtT(const TM&a){auto co=[](B x,int N){std::vector<B> f;B s=sqrtB(x),q=inv(x);f.push_back(s);for(int j=0;j<N;j++)f.push_back(f[j]*q*B(0.5-j)/B(j+1));return f;};auto f=co(B(a.c[0]),DEG);auto R=co(a.range(),DEG+1);return compT(f.data(),R[DEG+1],a);}
static S sqrtS(const S&a){S o(a.K);o.c[0]=sqrtT(a.c[0]);TM h=invT(o.c[0]*B(2));for(int n=1;n<=a.K;n++){TM s=a.c[n];for(int i=1;i<n;i++)s=s-o.c[i]*o.c[n-i];o.c[n]=s*h;}return o;}
static S dS(const S&a){if(a.K<1)throw Fail("K");S o(a.K-1);for(int i=0;i<=o.K;i++)o.c[i]=a.c[i+1]*B(i+1);return o;}
static S fS1(const S&y){return compS([](B x,int N){return entire(x,1,N);},y);} static S fC0(const S&y){return compS([](B x,int N){return entire(x,0,N);},y);} static S fS3(const S&y){return compS([](B x,int N){return entire(x,3,N);},y);}
