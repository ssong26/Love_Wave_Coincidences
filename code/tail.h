// k >= 1/z1, u<b.  Variables z=1/k in [0,z1], eps=(r-B)/(r+B) in [0,e1]; a,b,l are balls.  NV must be 2 here.
#define NV 2
#include "jet.h"
static J Jf(const J&y,int q){return comp(entire(y.c(0),q,y.d),y);}
static J dJf(const J&y,int q){auto f=entire(y.c(0),q,y.d+1);std::vector<B> g(y.d+1);for(int n=0;n<=y.d;n++)g[n]=f[n+1]*B(n+1);return comp(g,y);}
static real expneg_ub(real y){if(!(y>0))return 1;int n=(int)std::floor(std::min<real>(y,900)/0.69314718056);real r=1;for(int i=0;i<n;i++)r*=0.5;return std::max<real>(r,1e-300);} // e^{-y}<=2^{-n}, ln2<0.69314718056
struct Tail{B W2,W3a,W3b,W4;real e1,Emax;};
static Tail tail(B a,B b,B l,real z1){
  // --- enclose s on the box: root of G=a s z S1(s)-C0(s) r
  int D=TT->D;J one=cst(B(1));
  real bma=(b-a).lo();if(!(bma>0))throw Fail("b-a");
  B zb=hull(0,z1);B smax=B(2.4675);B x=a*hull(2.0,2.4675)*zb*zb;B u=a+x;B BB=sqrtB(b*(b-u));
  B T1=l*BB/(b*B(z1));real e1=expneg_ub(2*T1.lo());B ez=hull(0,e1);
  if(!(2*T1.lo()>6))throw Fail("T small");
  auto Gf=[&](const J&s,const J&z,const J&e,J*uo,J*Bo,J*ro){J x=s*(z*z)*a;J u=x+a;J bj=cst(b);J Bj=sqrtJ(bj*(bj-u));J r=Bj*((one+e)/(one-e));if(uo)*uo=u;if(Bo)*Bo=Bj;if(ro)*ro=r;return s*z*Jf(s,1)*a-Jf(s,0)*r;};
  // scalar enclosure by interval Newton using a 1-jet in s stored in variable 0
  static thread_local Tab t1(1);B sb;{Tab*sv=TT;struct Gd{Tab*s;~Gd(){TT=s;}}gd{sv};TT=&t1;J onel=cst(B(1));
    auto ev=[&](B s0,B&f,B&fs){J s=var(s0,0);J z=cst(zb),e=cst(ez);J x=s*(z*z)*a;J u=x+a;J bj=cst(b);J Bj=sqrtJ(bj*(bj-u));J r=Bj*((onel+e)/(onel-e));J g=s*z*Jf(s,1)*a-Jf(s,0)*r;f=g.c(0);fs=g.c(1);};
    real c=2.4674-1.0*z1;B f,fs,f0;ev(B(c),f0,fs);real R=1e-9;bool ok=false;for(int i=0;i<60;i++){ev(B(c,R),f,fs);real need=(f0/fs).mag();if(need<R){ok=true;break;}R=std::max(1.05*R,1.1*need);if(c-R<0.5)break;}if(!ok)throw Fail("tail root");sb=B(c,R);}
  J z=var(zb,0),e=var(ez,1);
  // jets of s: doubling Newton
  J s=cst(sb);int known=1;auto cut=[&](const J&x,int d){J r(d);for(int i=0;i<std::min(r.n(),x.n());i++)r.set(i,x.c(i));return r;};s=cut(s,0);
  while(known<=D){int nd=std::min(D,2*known-1);J st=cut(s,nd),zt=cut(z,nd),et=cut(e,nd);J u,Bj,r;J G=Gf(st,zt,et,&u,&Bj,&r);
    J ratio=cut(one,nd)+et;ratio=ratio/(cut(one,nd)-et);J us=zt*zt*a;J Bs=(us/Bj)*(b*B(-0.5));
    J Gs=(Jf(st,1)+st*dJf(st,1))*zt*a-dJf(st,0)*r-Jf(st,0)*(Bs*ratio);J q=G/Gs;for(int i=0;i<st.n();i++)if(TT->deg[i]>=known)st.set(i,-q.c(i));s=st;known=nd+1;}
  J uj,Bj,r;Gf(s,z,e,&uj,&Bj,&r);J xj=s*(z*z)*a;J bj=cst(b),aj=cst(a);J d2=one-uj,d=sqrtJ(d2);J eta=uj-bj;
  J X1=xj+(r*r)/aj;                          // X/w1^2
  J F0=(uj+(aj-xj)*(Jf(s,1)*Jf(s,0)))/(s*(B(2)*a*a));
  J F2=(bj+bj-uj)*r/((bj-uj)*X1*(B(2)*b));
  J A=(Bj*Bj)*(B(4)/b)/((one-e)*(one-e)*X1);
  J Hd=eta+d2/bj;J Q=uj*l/(eta*(B(2)*b))+(bj+bj-uj)*z*d/(eta*Hd*(B(2)*b));
  // omega = (d eps/dk)/eps on l=const
  J sz=dv(s,0),se=dv(s,1);J U=(s*B(2)+z*sz)*a;       // du/dk = -z^3 U + omega eps z^2 a s_e
  J Bp=(one/Bj)*(b*B(-0.5));J Gp=(Bj*Bj-d2*b)/(Bj*d*(d2-Bj*Bj)*B(2));J lb=cst(l/b);
  J num=lb*Bj-lb*Bp*(z*z)*U-Gp*(z*z*z)*U;J den=cst(B(0.5))+e*se*a*(z*lb*Bp+z*z*Gp);J om=-num/den;
  auto Dk=[&](const J&f){return e*om*dv(f,1)-z*z*dv(f,0);};
  J m1=om+Dk(A)/A,m2=m1*m1+Dk(m1),m3=m1*m2+Dk(m2);J n1=m1*Q+Dk(Q),n2=m1*n1+Dk(n1),n3=m1*n2+Dk(n2);
  J A1=F0*B(2)-z*dv(F0,0),A2=A1-z*dv(A1,0),A3=-dv(A2,0);
  J B1=-F2-z*dv(F2,0),B2=-(B1*B(2))-z*dv(B1,0),B3=-(B2*B(3))-z*dv(B2,0);
  // eps-parts: f0^(j)=[frozen]+eps z^-2 rho_j ; (zF2)^(j)=[frozen]+eps sig_j
  auto step=[&](const J&pi,const J*rho,real q){J o=om*dv(pi,1);if(rho)o=o+(*rho)*z*B(q)-z*z*dv(*rho,0)+om*(*rho)+e*om*dv(*rho,1);return o;};
  J r1=step(F0,0,2),r2=step(z*A1,&r1,2),r3=step(z*z*A2,&r2,2);
  J g1=step(z*F2,0,0),g2=step(z*z*B1,&g1,0),g3=step(z*z*z*B2,&g2,0);
  real w[2]={0,0};(void)w;auto rng=[&](const J&f){return f.c(0);}; // coefficient 0 of a box jet = range over the box
  real rh=std::max<real>({rng(r1).mag(),rng(r2).mag(),rng(r3).mag()}),a0=rng(A).mag();
  real dh=0;const J*ng[3]={&n1,&n2,&n3},*gg[3]={&g1,&g2,&g3};for(int i=0;i<3;i++)dh=std::max(dh,(a0*rng(*ng[i]).mag()+rng(*gg[i]).mag())*GROW);
  real ah=std::max<real>({rng(A1).mag(),rng(A2).mag(),rng(A3).mag()}),bh=std::max<real>({rng(B1).mag(),rng(B2).mag(),rng(B3).mag()}),mh=std::max<real>({rng(m1).mag(),rng(m2).mag(),rng(m3).mag()});
  // eps z^-q <= e1 z1^-q for q<=4 because eps<=exp(-2T), T=lB/(bz) with B>=its min, 2T(z1)>6  (monotone in z)
  real iz=1/z1*(1+1e-12);real Err=6*mh*(ah*dh*e1*iz*iz*iz+rh*bh*e1*iz*iz+rh*dh*(e1*iz*iz)*(e1*iz*iz))*(1+1e-9)+TINY;
  auto fin=[&](const J&main,real er){B v=main.c(0);return mk(v.m,v.r+er);};
  Tail o;o.W2=m1.c(0);o.e1=e1;o.Emax=Err;
  o.W4=fin(m1*(z*z*A2*B3-z*z*z*A3*B2)-m2*(z*A1*B3-z*z*A3*B1)+m3*(A1*B2-A2*B1),Err);
  o.W3a=fin(z*m1*A2-m2*A1,2*mh*rh*e1*iz*(1+1e-9));o.W3b=fin(z*m1*B2-m2*B1,2*mh*dh*e1*iz*iz*(1+1e-9));
  return o;}
