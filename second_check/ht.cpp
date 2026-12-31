// reads "a b l wa wb wl z1" prints verified flag and ranges of tail
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <array>
#include <algorithm>
#include <stdexcept>
namespace tailns{
#include "tail.h"
}
using namespace tailns;
int main(){static Tab T(5);TT=&T;double c[3],w[3],z;while(scanf("%lf %lf %lf %lf %lf %lf %lf",c,c+1,c+2,w,w+1,w+2,&z)==7){try{Tail t=tail(B(c[0],w[0]),B(c[1],w[1]),B(c[2],w[2]),z);B*o[4]={&t.W2,&t.W3a,&t.W3b,&t.W4};printf("ok");for(auto p:o)printf(" %.17g %.17g",p->lo(),p->hi());printf(" %g %g\n",t.e1,t.Emax);}catch(Fail&f){printf("fail %s\n",f.what());}}}
