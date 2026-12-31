// independent search: random P, random 4 wavenumbers, Newton for a distinct Q matching there; count all coincidences.
#define main walkmain
#include "walk.cpp"
#undef main
int main(int c,char**v){int seed=atoi(v[1]);double secs=atof(v[2]);std::mt19937_64 g(seed);auto U=[&](double a,double b){return std::uniform_real_distribution<double>(a,b)(g);};auto Nn=[&](){return std::normal_distribution<double>()(g);};
  long h[10]={0},far_[10]={0},tr=0;int pr=0;time_t t0=time(0);
  while(time(0)-t0<secs){V p;for(int i=0;i<4;i++)p[i]=i==2?0:U(-6,6);Grid gr;grid(p,72,gr);
    for(int rep=0;rep<60;rep++){tr++;int id[4];for(int&i:id)i=2+g()%64;std::sort(id,id+4);if(id[0]==id[1]||id[1]==id[2]||id[2]==id[3])continue;
      V q;double s=U(.3,4);for(int i=0;i<4;i++)q[i]=p[i]+s*Nn();
      auto res=[&](const V&q,R*r){Pr Q=mk(q);for(int i=0;i<4;i++){R x=gr.x[id[i]]+(gr.P.a-Q.a);if(x<=0)return false;R k=gr.k[id[i]],f=G(Q,k,x);if(f>4)return false;r[i]=f/(k*Q.h*sqrtl(x/Q.a));}return true;};
      R r[4];if(!res(q,r))continue;auto nr=[](R*r){R s=0;for(int i=0;i<4;i++)s+=r[i]*r[i];return s;};R cur=nr(r);bool ok=false;
      for(int it=0;it<40;it++){R A[4][5];bool b=true;for(int j=0;j<4;j++){V z=q;z[j]+=1e-7;R rr[4];if(!res(z,rr)){z[j]-=2e-7;if(!res(z,rr)){b=false;break;}for(int i=0;i<4;i++)rr[i]=2*r[i]-rr[i];}for(int i=0;i<4;i++)A[i][j]=(rr[i]-r[i])/1e-7L;}if(!b)break;for(int i=0;i<4;i++)A[i][4]=-r[i];
        for(int i=0;i<4&&b;i++){int m=i;for(int j=i+1;j<4;j++)if(fabsl(A[j][i])>fabsl(A[m][i]))m=j;std::swap(A[i],A[m]);if(A[i][i]==0){b=false;break;}for(int j=0;j<4;j++)if(j!=i){R f=A[j][i]/A[i][i];for(int k=i;k<5;k++)A[j][k]-=f*A[i][k];}}if(!b)break;
        R d[4],mx=0;for(int i=0;i<4;i++){d[i]=A[i][4]/A[i][i];mx=std::max(mx,fabsl(d[i]));}R t=mx>1?1/mx:1;bool im=false;
        for(int ls=0;ls<12;ls++,t/=2){V z=q;for(int i=0;i<4;i++)z[i]+=(double)(t*d[i]);R rr[4];if(res(z,rr)&&nr(rr)<cur){q=z;for(int i=0;i<4;i++)r[i]=rr[i];cur=nr(rr);im=true;break;}}
        if(cur<1e-28L){ok=true;break;}if(!im)break;}
      if(!ok)continue;double D=0;for(int i=0;i<4;i++)D=std::max(D,fabs(q[i]-p[i]));if(D<1e-4||D>25)continue;
      double am;int z=cnt(gr,q,&am);h[std::min(z,9)]++;if(D>.5)far_[std::min(z,9)]++;
      if(z>=6&&pr<15){Grid g3;grid(p,600,g3);int z3=cnt(g3,q,&am);pr++;printf("cand %d->%d amp %.2e D %.3g P %.10g %.10g %.10g Q %.12g %.12g %.12g %.12g\n",z,z3,am,D,p[0],p[1],p[3],q[0],q[1],q[2],q[3]);}
    }}
  printf("tries %ld count:",tr);for(int i=0;i<10;i++)printf(" %ld",h[i]);printf(" | far:");for(int i=0;i<10;i++)printf(" %ld",far_[i]);puts("");}
