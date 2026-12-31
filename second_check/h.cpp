// harness: reads "low a b l c wa wb wl wc y1 y2 y3 y4", prints polynomial value at y and remainder radius for the 6 outputs
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <array>
#include <algorithm>
#include <stdexcept>
#include "core_unit.cpp"
using namespace unit_d;
int main(){int low;double a,b,l,c,w[4],y[4];
 while(scanf("%d %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf",&low,&a,&b,&l,&c,w,w+1,w+2,w+3,y,y+1,y+2,y+3)==13){
  Cell C{a,b,l,c,{w[0],w[1],w[2],w[3]}};double g=guess(C,low);bool big=isbig(C,low,g);
  try{Out o4=build(low,C,g,big);Out o=build(low,C,g,big,5);const TM*T[6]={&o4.W2,&o4.W3a,&o4.W3b,&o4.W4,&o4.dW4,&o.ddW4};printf("%d %d",(int)big,DEG);
   for(auto t:T){__float128 s=0;for(int i=0;i<NM;i++){__float128 p=t->c[i];for(int v=0;v<4;v++)for(int q=0;q<MM.e[i][v];q++)p*=y[v];s+=p;}double hi=(double)s,lo=(double)(s-hi);printf(" %.17g %.17g %.17g %.17g",hi,lo,(double)t->r,(double)t->dev());}
   printf("\n");}catch(Fail&f){printf("fail %s\n",f.what());}}}
