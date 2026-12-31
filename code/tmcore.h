// same formulas as impl.h, in Taylor-model arithmetic. variable 3 is c=c0+w3*y3; t shifts y3, so derivatives are d/dy3.
#include "tm.h"
struct Cell{real a,b,l,c,w[4];};
struct Mid{S x,s,y,C,Sn,w1,q1,dm,B2,u,mm2,d2;};
static Mid mid(bool low,const S&a,const S&b,const S&l,const S&c,const S&v){Mid o;int K=v.K;S one=cS(B(1),K);S lb=l/b;
  if(low){S v2=v*v;o.d2=c*v2;o.u=one-o.d2;o.x=o.u-a;o.s=c*o.x/a;o.B2=b*(o.u-b);o.mm2=c*(lb*lb);o.y=o.B2*o.mm2;S s1=fS1(o.y),c0=fC0(o.y);o.dm=c*(v*lb);o.w1=c0+o.dm*s1;o.q1=v*c0-o.B2*(lb*s1);}
  else{o.s=v;o.x=a*v*(c*c);o.u=a+o.x;o.B2=b*(o.u-b);S m=lb/c;o.mm2=m*m;o.y=o.B2*o.mm2;o.d2=one-o.u;S d=sqrtS(o.d2);S s1=fS1(o.y),c0=fC0(o.y);o.dm=d*m;o.w1=c0+o.dm*s1;o.q1=d*c0-o.B2*(m*s1);}
  o.Sn=fS1(o.s);o.C=fC0(o.s);return o;}
static S Phi12(bool low,const S&a,const S&b,const S&l,const S&c,const S&v){Mid o=mid(low,a,b,l,c,v);if(low)return o.x*o.Sn*o.w1-o.C*o.q1;return a*o.s*c*o.Sn*o.w1-o.C*o.q1;}
// ---- third chart (HIGH variables, u<b, t=lB/(bz) not small): w,q rescaled by 2e^{-t}, E=e^{-2t}; avoids cancelling large exponentials
static B expB(B x){auto at=[](real v){int h=0;B y(v);while(std::fabs(y.m)>0.25){y=y*B(0.5);h++;}B s(1),t(1);for(int j=1;j<60;j++){t=t*y/B(j);s=s+t;if(t.mag()<1e-24)break;}s.r=(s.r+2*t.mag())*GROW;while(h--)s=s*s;return s;};B p=at(x.lo()),q=at(x.hi());return B(0)+hull(p,q);}
static S expS(const S&y){return compS([](B x,int N){std::vector<B> f{expB(x)};for(int j=1;j<=N;j++)f.push_back(f[j-1]/B(j));return f;},y);}
struct Mid3{S x,s,u,d2,d,Bh,t,E,Sn,C,W,Q;};
static Mid3 mid3(const S&a,const S&b,const S&l,const S&c,const S&v){Mid3 o;S one=cS(B(1),v.K);o.s=v;o.x=a*v*(c*c);o.u=a+o.x;o.d2=one-o.u;o.d=sqrtS(o.d2);o.Bh=sqrtS(b*(b-o.u));o.t=l*o.Bh/(b*c);o.E=expS(o.t*B(-2));
  S p=one+o.E,m=one-o.E;o.W=p+o.d*m/o.Bh;o.Q=o.d*p+o.Bh*m;o.Sn=fS1(v);o.C=fC0(v);return o;}
static S Phi3(const S&a,const S&b,const S&l,const S&c,const S&v){Mid3 o=mid3(a,b,l,c,v);return a*o.s*c*o.Sn*o.W-o.C*o.Q;}
// ddW4: second derivative of F, see below
struct Out{TM W2,W3a,W3b,W4,dW4,ddW4;real vr;};
static TM lin(real m,real w,int i){TM t;t.c[0]=m;std::array<int,4>e{};e[i]=1;for(int k=1;k<=4;k++)if(MM.e[k]==e)t.c[k]=w;t.r=0;return t;}
static Out build(bool low,const Cell&C,real v0,bool big=false,int K=4){
  auto Phi=[big](bool low,const S&a,const S&b,const S&l,const S&c,const S&v){return big?Phi3(a,b,l,c,v):Phi12(low,a,b,l,c,v);};
  TM P[4]={lin(C.a,C.w[0],0),lin(C.b,C.w[1],1),lin(C.l,C.w[2],2),lin(C.c,C.w[3],3)};
  // polynomial approximation of the root, then verified remainder
  TM v;v.c[0]=v0;auto ev=[&](const TM&v,bool der){S V=cS(v,der?1:0);if(der)V.c[1]=TM(B(1));int K=der?1:0;return Phi(low,cS(P[0],K),cS(P[1],K),cS(P[2],K),cS(P[3],K),V);};
  TM iv;for(int it=0;it<4;it++){S f=ev(v,it<3);if(it<3)iv=invT(f.c[1]);v=v-f.c[0]*iv;v.r=0;} { S f=ev(v,false);v=v-f.c[0]*iv;v.r=0;}
  real d0=ev(v,false).c[0].range().mag();real R=d0*4+1e-15;TM Dv;bool ok=false;
  for(int it=0;it<12;it++){TM x=v;x.r=R;S f=ev(x,true);B q=B(d0)/f.c[1].range();real need=q.mag();if(need<R){ok=true;v.r=need;Dv=f.c[1];break;}R=need*1.5;}
  if(!ok)throw Fail("root");
  // t-expansion
  S pa=cS(P[0],K),pb=cS(P[1],K),pl=cS(P[2],K),pc=cS(P[3],K);pc.c[1]=TM(B(C.w[3]));S V=cS(v,K);TM iD=invT(Dv);
  for(int n=1;n<=K;n++){auto cut=[&](S s){s.K=n;return s;};S W=cut(V);S f=Phi(low,cut(pa),cut(pb),cut(pl),cut(pc),W);V.c[n]=-(f.c[n]*iD);}
  S one=cS(B(1),K),f0,f2,f3,th,Eser; // big: f3=E*(stored f3); W3, W4 are then divided by E>0 (th=(log E)')
  if(big){Mid3 o=mid3(pa,pb,pl,pc,V);
    if(!(o.C.c[0].range().pos()&&o.s.c[0].range().hi()<2.4674&&o.W.c[0].range().pos()&&o.Q.c[0].range().pos()&&o.x.c[0].range().pos()))throw Fail("mode");
    Eser=o.E;S X=o.x*(o.W*o.W)+o.Q*o.Q/pa,iX=one/X,D=o.d/o.Bh,em=(one-o.E)*B(0.5),ib=one/pb;
    auto av=[&](const S&p,const S&m){return em*(p*p+o.E*(m*m))+o.E*o.t*(p*m)*B(2);}; // t*average of (p e^{tau-t}+m e^{-tau-t})^2
    S aw=av(one+D,one-D),aq=av(o.d+o.Bh,o.d-o.Bh);
    f3=(one-pb)*(one+o.d2*ib)*iX;th=dS(o.t)*B(-2);f2=(aw+aq*(ib*ib))*(pb*pc)/o.Bh*iX;f0=(o.u+(pa-o.x)*(o.Sn*o.C))/((pa*o.x)*B(2));
  }else{
  Mid o=mid(low,pa,pb,pl,pc,V);
  if(!(o.C.c[0].range().pos()&&o.s.c[0].range().hi()<2.4674&&o.w1.c[0].range().pos()&&o.q1.c[0].range().pos()&&o.y.c[0].range().hi()<2.4674&&o.x.c[0].range().pos()&&(!low||V.c[0].range().pos())))throw Fail("mode");
  S Y=o.y*B(4);S sg=fS1(Y),s3=fS3(Y),s1=fS1(o.y);S ss=s1*s1;S half=(one+sg)*B(0.5),t3=o.mm2*s3*B(2);
  S aw=half+o.d2*t3+o.dm*ss,aq=o.d2*half+o.B2*o.B2*t3-o.B2*o.dm*ss;S q12=o.q1*o.q1;if(low)q12=pc*q12;
  S X=o.x*(o.w1*o.w1)+q12/pa,iX=one/X;f3=(one-pb)*(one+o.d2/pb)*iX;f2=pl*(aw+aq/(pb*pb))*iX;f0=(o.u+(pa-o.x)*(o.Sn*o.C))/((pa*o.x)*B(2));
  }
  auto Dt=[&](const S&g){return big?dS(g)+th*g:dS(g);};
  S A1=Dt(f3),B1=dS(f0),E1=dS(f2),A2=Dt(A1),B2=dS(B1),E2=dS(E1),A3=Dt(A2),B3=dS(B2),E3=dS(E2);
  auto c0=[&](S s){s.K=0;return s;};Out r;r.vr=v.r;r.W2=A1.c[0];r.W3a=(c0(A1)*c0(B2)-c0(A2)*c0(B1)).c[0];r.W3b=(c0(A1)*c0(E2)-c0(A2)*c0(E1)).c[0];
  S w=A1*(B2*E3-B3*E2)-B1*(A2*E3-A3*E2)+E1*(A2*B3-A3*B2);r.W4=w.c[0];r.dW4=w.c[1];
  if(K>=5){S F=w;if(big)F=F*Eser;if(!low){S p=pc*pc;p=p*p;p=p*p;F=F*p;}r.ddW4=F.c[2]*B(2);} // F=c^8*W4 (HIGH), W4 (LOW): same function, up to the constant factor 4, in every cell of a chart
  return r;}
