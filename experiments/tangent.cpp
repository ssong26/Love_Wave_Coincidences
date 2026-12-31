// tangent pairs: max zeros on k>0 of sum c_i phi_i(k), via all planes through 3 grid points
#include "love.h"
int main(int c,char**v){
  int seed=atoi(v[1]);double secs=atof(v[2]);int N=c>3?atoi(v[3]):44;
  std::mt19937_64 g(seed);auto U=[&](double a,double b){return std::uniform_real_distribution<double>(a,b)(g);};
  long hist[20]={0};time_t t0=time(0);long n=0;
  while(time(0)-t0<secs){
    // moduli gaps on log scales
    double e1=pow(10,U(-3,0)),e2=pow(10,U(-3,0)),e3=pow(10,U(-3,0)),s=e1+e2+e3;
    Pr P;P.a=e1/s;P.b=(e1+e2)/s;P.h=1;P.l=pow(10,U(-3,3));
    double A=(double)P.a,Bb=(double)P.b,l=(double)P.l;
    double M=(1-A)+(1-Bb)*l;
    double kmin=std::min(1/M, 1/std::max(1.0,l))*1e-2, kmax=std::max({30*sqrt(A/(1-A)),30.0*sqrt(A/(Bb-A)), 12*sqrt(Bb/(Bb-A))/l});
    kmin=std::min(kmin,kmax*1e-3);
    std::vector<std::array<Q,4>> f(N);bool ok=true;
    for(int i=0;i<N;i++){Q k=kmin*pow(kmax/kmin,(i+U(0.3,0.7))/N);Q x=solvex(P,k);sens(P,k,x,&f[i][0]);
      Q s=0;for(int j=0;j<4;j++){s+=fabsq(f[i][j]);} for(int j=0;j<4;j++){f[i][j]/=s;if(!(f[i][j]==f[i][j]))ok=false;}}
    if(!ok){hist[19]++;continue;}
    int best=0,bt[3]={0,0,0};double bc[4]={0,0,0,0};
    for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){
      Q m[6];int z=0;for(int p=0;p<4;p++)for(int q=p+1;q<4;q++)m[z++]=f[i][p]*f[j][q]-f[i][q]*f[j][p]; //01 02 03 12 13 23
      for(int r=j+1;r<N;r++){
        auto&F=f[r];
        Q C0=m[3]*F[3]-m[4]*F[2]+m[5]*F[1],C1=-(m[1]*F[3]-m[2]*F[2]+m[5]*F[0]),C2=m[0]*F[3]-m[2]*F[1]+m[4]*F[0],C3=-(m[0]*F[2]-m[1]*F[1]+m[3]*F[0]);
        Q nc=fabsq(C0)+fabsq(C1)+fabsq(C2)+fabsq(C3);
        int cnt=0,prev=0,gap=0;
        for(int t=0;t<N;t++){ if(t==i||t==j||t==r){gap++;continue;}
          Q val=C0*f[t][0]+C1*f[t][1]+C2*f[t][2]+C3*f[t][3];
          if(fabsq(val)<1e-21Q*nc){continue;}
          int sg=val>0?1:-1;
          if(prev==0)cnt+=gap; else {int nz=(sg!=prev); cnt+= (gap%2==nz)? std::max(gap,nz): gap+1;}
          prev=sg;gap=0;}
        cnt+=gap;
        if(cnt>best){best=cnt;bt[0]=i;bt[1]=j;bt[2]=r;bc[0]=(double)(C0/nc);bc[1]=-(double)(C1/nc);bc[2]=(double)(C2/nc);bc[3]=-(double)(C3/nc);}
      }}
    hist[std::min(best,18)]++;n++;
    if(best>=6)printf("HIT %d a=%.10g b=%.10g l=%.10g trip %d %d %d kmin %.4g kmax %.4g\n",best,A,Bb,l,bt[0],bt[1],bt[2],kmin,kmax),fflush(stdout);
    if(best==5)printf("%.15g %.15g %.15g %.15g %.15g %.15g %.15g\n",A,Bb,l,bc[0],bc[1],bc[2],bc[3]);
  }
  printf("n=%ld hist:",n);for(int i=0;i<20;i++)printf(" %ld",hist[i]);puts("");
}
