#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <array>
#include <algorithm>
#include <stdexcept>
#include "core_unit.cpp"
using namespace unit_d;
// consistency: big vs direct chart, dW4 and ddW4 vs finite differences of F, HIGH vs LOW
int main(){double a=.13,b=.37,l=.41,w=1e-3;
 auto F=[&](double z,bool big,Out&o){Cell C{a,b,l,z,{0,0,0,w}};double g=guess(C,false);o=build(false,C,g,big,5);double B=sqrt(std::max(0.,b*(b-a-a*g*z*z))),E=big?exp(-2*l*B/(b*z)):1;return (double)o.W4.c[0]*E*pow(z,8);};
 for(double z:{.1,.3,.6,1.}){Out o,p,q,r;double h=z*3e-3;double f0=F(z,0,o),f1=F(z,1,p),fp=F(z+h,1,q),fm=F(z-h,1,r);printf("z %.2f F %.8g big %.8g | F'' code %.6g %.6g fd %.6g\n",z,f0,f1,(double)(o.ddW4.c[0]/(w*w)),(double)(p.ddW4.c[0]/(w*w)),(fp-2*f1+fm)/h/h);}
 for(double k:{.3,.45,.8}){auto G=[&](double c,Out&o){Cell C{a,b,l,c,{0,0,0,w}};o=build(true,C,guess(C,true),false,5);return (double)o.W4.c[0]/pow(w,6);};Out o,p;double L=G(k*k,o),h=1e-3;double d=(G(k*k+h,p)-G(k*k-h,p))/2/h,dd=(G(k*k+h,p)-2*L+G(k*k-h,p))/h/h;Cell C{a,b,l,1/k,{0,0,0,w}};Out q=build(false,C,guess(C,false));
  // W4 weight 6: d(kappa)/dz = -2 z^-3
  printf("k %.2f LOW->HIGH %.8g HIGH %.8g | dW4 %.6g fd %.6g | dd %.6g fd %.6g\n",k,L*pow(2*k*k*k,6),(double)q.W4.c[0]/pow(w,6),(double)o.dW4.c[0]/pow(w,7),d,(double)o.ddW4.c[0]/pow(w,8),dd);}}
