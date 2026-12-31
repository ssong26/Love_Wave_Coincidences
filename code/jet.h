// Rigorous truncated multivariate Taylor jets with midpoint-radius coefficients (real, a-priori rounding bounds).
// Only +,-,*,/ and sqrt of IEEE doubles are trusted.  Compile WITHOUT -ffast-math.
#ifndef USE_LD
typedef double real;const real EPS=2.3e-16;
#else
typedef long double real;const real EPS=1.1e-22L;
#endif
const real GROW=1+1e-13, TINY=1e-290;
struct Fail:std::runtime_error{Fail(const char*s):std::runtime_error(s){}};
struct B{real m,r;B(real m=0,real r=0):m(m),r(r){}
  real hi()const{real v=m+r;return v+std::fabs(v)*EPS+TINY;} real lo()const{real v=m-r;return v-std::fabs(v)*EPS-TINY;}
  real mag()const{return (std::fabs(m)+r)*GROW;}
  bool pos()const{return lo()>0;} bool neg()const{return hi()<0;} };
static inline B mk(real m,real r){if(!(std::fabs(m)<1e200&&r<1e200))throw Fail("overflow");return B(m,(r+std::fabs(m)*EPS)*GROW+TINY);}
static inline B operator+(B a,B b){return mk(a.m+b.m,a.r+b.r);}
static inline B operator-(B a,B b){return mk(a.m-b.m,a.r+b.r);}
static inline B operator-(B a){return B(-a.m,a.r);}
static inline B operator*(B a,B b){return mk(a.m*b.m,std::fabs(a.m)*b.r+a.r*std::fabs(b.m)+a.r*b.r);}
static inline B inv(B a){real l=std::fabs(a.m)-a.r;l-=std::fabs(a.m)*EPS;if(!(l>0))throw Fail("div0");real q=1/a.m,den=std::fabs(a.m)*l;if(!(den>1e-250&&den<1e250))throw Fail("div range");return mk(q,a.r/den*GROW);} // den: no overflow or underflow
static inline B operator/(B a,B b){return a*inv(b);}
static inline B sqrtB(B a){real l=a.lo();if(!(l>0))throw Fail("sqrt");real q=std::sqrt(a.m);return mk(q,a.r/(q+std::sqrt(l))*(1+1e-12));}
static inline B hull(real lo,real hi){real m=0.5*(lo+hi);return mk(m,std::max(hi-m,m-lo)*GROW+std::fabs(m)*EPS);}
static inline B hull(B a,B b){return hull(std::min(a.lo(),b.lo()),std::max(a.hi(),b.hi()));}
// ---- monomials in NV variables, total degree <= DMAX
#ifndef NV
#define NV 4
#endif
struct Tab{int D,n;std::vector<std::array<int,NV>> e;std::vector<int> deg,cnt;/*cnt[d]=#monomials deg<=d*/std::vector<int> st;std::vector<std::pair<int,int>> pr;std::vector<std::array<int,NV>> up;
  int find(const std::array<int,NV>&x)const{int d=0;for(int v:x)d+=v;if(d>D)return -1;int lo=d?cnt[d-1]:0;for(int i=lo;i<cnt[d];i++)if(e[i]==x)return i;return -1;}
  void rec(std::array<int,NV>&x,int v,int left){if(v==NV-1){x[v]=left;e.push_back(x);return;}for(int i=left;i>=0;i--){x[v]=i;rec(x,v+1,left-i);}}
  Tab(int D):D(D){for(int d=0;d<=D;d++){std::array<int,NV>x{};rec(x,0,d);cnt.push_back(e.size());while(deg.size()<e.size())deg.push_back(d);}n=e.size();
    st.resize(n+1);for(int k=0;k<n;k++){st[k]=pr.size();for(int i=0;i<cnt[deg[k]];i++){std::array<int,NV>y;bool ok=true;for(int v=0;v<NV;v++){y[v]=e[k][v]-e[i][v];if(y[v]<0)ok=false;}if(ok)pr.push_back({i,find(y)});}}st[n]=pr.size();
    up.resize(n);for(int i=0;i<n;i++)for(int v=0;v<NV;v++){auto y=e[i];y[v]++;up[i][v]=find(y);}}
};
static thread_local Tab*TT;
struct J{int d;std::vector<real> m,r;J(int d=-1):d(d<0?TT->D:d){m.assign(TT->cnt[this->d],0.);r=m;}
  int n()const{return m.size();} B c(int i)const{return B(m[i],r[i]);} void set(int i,B b){m[i]=b.m;r[i]=b.r;}};
static J cst(B b){J x;x.set(0,b);return x;}
static J var(B b,int v){J x=cst(b);std::array<int,NV>e{};e[v]=1;x.m[TT->find(e)]=1;return x;}
static J operator+(const J&a,const J&b){J c(std::min(a.d,b.d));for(int i=0;i<c.n();i++)c.set(i,a.c(i)+b.c(i));return c;}
static J operator-(const J&a,const J&b){J c(std::min(a.d,b.d));for(int i=0;i<c.n();i++)c.set(i,a.c(i)-b.c(i));return c;}
static J operator-(const J&a){J c=a;for(real&x:c.m)x=-x;return c;}
static J operator*(const J&a,B b){J c(a.d);for(int i=0;i<c.n();i++)c.set(i,a.c(i)*b);return c;}
static J operator+(const J&a,B b){J c=a;c.set(0,c.c(0)+b);return c;}
static inline B conv(const J&a,const J&b,int k,int from,int to){real s=0,R=0,S=0;const auto*p=TT->pr.data();const real*am=a.m.data(),*ar=a.r.data(),*bm=b.m.data(),*br=b.r.data();
  for(int q=from;q<to;q++){int i=p[q].first,j=p[q].second;real x=am[i]*bm[j];s+=x;S+=std::fabs(x);R+=std::fabs(am[i])*br[j]+ar[i]*(std::fabs(bm[j])+br[j]);}
  int n=to-from;real rr=(R+(n+4)*EPS*S)*(1+1e-12)+n*TINY;if(!(std::fabs(s)<1e200&&rr<1e200))throw Fail("overflow");return B(s,rr);}
static J operator*(const J&a,const J&b){J c(std::min(a.d,b.d));for(int k=0;k<c.n();k++)c.set(k,conv(a,b,k,TT->st[k],TT->st[k+1]));return c;}
// division: pairs for k start with (0,k): c_k = (a_k - sum_{i>0} b_i c_{k-i}) / b_0
static J operator/(const J&a,const J&b){J c(std::min(a.d,b.d));B i0=inv(b.c(0));for(int k=0;k<c.n();k++){B s=conv(b,c,k,TT->st[k]+1,TT->st[k+1]);c.set(k,(a.c(k)-s)*i0);}return c;}
static J sqrtJ(const J&a){J c(a.d);B s0=sqrtB(a.c(0));B h=inv(s0*B(2));c.set(0,s0);for(int k=1;k<c.n();k++){B s=conv(c,c,k,TT->st[k]+1,TT->st[k+1]-1);c.set(k,(a.c(k)-s)*h);}return c;}
static J comp(const std::vector<B>&f,const J&g){J h=g;h.set(0,B(0));J r(g.d);r.set(0,f[g.d]);for(int n=g.d-1;n>=0;n--){r=r*h;r.set(0,r.c(0)+f[n]);}return r;}
static J dv(const J&a,int v){if(a.d<1)throw Fail("deg");J c(a.d-1);for(int i=0;i<c.n();i++)c.set(i,a.c(TT->up[i][v])*B(TT->e[i][v]+1));return c;}
// value on box |y_i|<=w_i : center jet c for degree<top, box jet b at top degree
static B evalJ(const J&c,const J&b,const real*w,int top=-1){int d=std::min(c.d,b.d);if(top>=0)d=std::min(d,top);B s=c.c(0);real R=0;for(int i=1;i<TT->cnt[d];i++){real p=1;for(int v=0;v<NV;v++)for(int q=0;q<TT->e[i][v];q++)p*=w[v];p*=1+1e-13;R+=(TT->deg[i]<d?c.c(i):b.c(i)).mag()*p;}return mk(s.m,s.r+R*(1+1e-12));}
// ---- scalar special functions: Taylor coefficients f^(n)(y)/n!, n<=N, over ball y
static real fact(int n){real f=1;for(int i=2;i<=n;i++)f*=i;return f;} // exact to 22!
// sum_{j>=n} (-1)^j C(j,n) y^{j-n}/(2j+q)!   (q=1: sin(sqrt y)/sqrt y, q=0: cos sqrt y, q=3: (1-sinc)/y)
static std::vector<B> entire(B y,int q,int N){std::vector<B> o;real Y=y.mag();for(int n=0;n<=N;n++){
    auto at=[&](B y){B s(0),t(1);/*t= C(j,n) y^{j-n}/(2j+q)!*/ for(int i=2;i<=2*n+q;i++)t=t/B(i);real Ya=y.mag();for(int j=n;;j++){s=(j&1)?s-t:s+t;
        real ratio=Ya*(j+1)/((j+1-n)*(2.*j+q+1)*(2.*j+q+2));t=t*y*B(j+1)/(B(j+1-n)*B((2.*j+q+1)*(2.*j+q+2)));if(ratio<0.25&&t.mag()<1e-22*(std::fabs(s.m)+1e-280)){s.r=(s.r+2*t.mag())*GROW;return s;}if(j>400)throw Fail("series");}};
    B v=at(y);
    if(y.hi()<0||q>=0){ // for y<=0 the magnitude is monotone in |y|: use end points
      if(y.hi()<=0){B u=hull(at(B(y.lo())),at(B(y.hi())));if(u.r<v.r)v=u;}}
    o.push_back(v);}(void)Y;return o;}
// C(z)=int_0^1 dt/(1+z t^2); C_n=(-1)^n int t^{2n}/(1+z t^2)^{n+1}, |C_n| decreasing in z>-1
static std::vector<B> atanlike(B z,int N){real lo=z.lo(),hi=z.hi();if(!(lo>-1))throw Fail("atan");auto pt=[&](real x){std::vector<B> o;B zz(x);
    if(std::fabs(x)<0.3){for(int n=0;n<=N;n++){B s(0),t(1);for(int j=n;;j++){B u=t/B(2*j+1);s=(j&1)?s-u:s+u;real ratio=std::fabs(x)*(j+1.)/(j+1-n);t=t*zz*B(j+1)/B(j+1-n);if(ratio<0.6&&t.mag()<1e-22){s.r=(s.r+3*t.mag())*GROW;break;}if(j>3000)throw Fail("ser");}o.push_back(s);}return o;}
    // C_0
    B c0;if(x>0){B y=sqrtB(zz);/*atan by halving*/int h=0;while(y.m>0.2){y=y/(B(1)+sqrtB(B(1)+y*y));h++;}B y2=y*y,s(0),t=y;for(int j=0;j<40;j++){B u=t/B(2*j+1);s=(j&1)?s-u:s+u;t=t*y2;}s.r=(s.r+2*t.mag())*GROW;for(int i=0;i<h;i++)s=s*B(2);c0=s/sqrtB(zz);}
    else{B y=sqrtB(B(-x));int h=0;while(y.m>0.2){y=y/(B(1)+sqrtB((B(1)-y)*(B(1)+y)));h++;}B y2=y*y,s(0),t=y;for(int j=0;j<40;j++){s=s+t/B(2*j+1);t=t*y2;}s.r=(s.r+2*t.mag())*GROW;for(int i=0;i<h;i++)s=s*B(2);c0=s/sqrtB(B(-x));}
    o.push_back(c0);B q=inv(B(1)+zz),pw=q;for(int n=0;n<N;n++){B rhs=(n&1)?-pw:pw;o.push_back((rhs-B(2*n+1)*o[n])/(B(2)*zz*B(n+1)));pw=pw*q;}return o;};
  auto a=pt(lo),b=pt(hi);std::vector<B> o;for(int n=0;n<=N;n++)o.push_back(hull(a[n],b[n]));return o;}
