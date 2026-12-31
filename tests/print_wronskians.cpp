#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <array>
#include <algorithm>
#include <stdexcept>
#include "core_unit.cpp"
using namespace unit_d;
int main(int n,char**v){double a=atof(v[1]),b=atof(v[2]),l=atof(v[3]);for(double k=atof(v[4]);k<atof(v[5]);k*=atof(v[6])){Cell C{a,b,l,1/k,{0,0,0,1e-9/k}};try{double g=guess(C,false);bool B=isbig(C,false,g);Out o=build(false,C,g,B);double w=1e-9/k,t=2*l/b*k*sqrt(std::max(0.,b*(b-a-a*g/k/k))),e=B?exp(-t):1;printf("k %.4f u-b %.3f W2 %.3g W3a %.4g W3b %.4g W4 %.5g (r %.1g)\n",k,a+a*g/k/k-b,e*o.W2.c[0]/w,e*o.W3a.c[0]/pow(w,3),e*o.W3b.c[0]/pow(w,3),e*o.W4.c[0]/pow(w,6),o.W4.dev()/fabs(o.W4.c[0]));}catch(Fail&f){printf("k %g fail\n",k);}}}
