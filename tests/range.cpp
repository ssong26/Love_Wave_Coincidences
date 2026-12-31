// inv must refuse divisors whose square leaves the range of double precision, and must be correct near these limits
#include <cmath>
#include <cstdio>
#include <vector>
#include <array>
#include <algorithm>
#include <stdexcept>
#include "jet.h"
int main(){int bad=0;for(double m:{1e160,1e150,1e-150,1e-130,1e-120,1e-10,1.,1e10,1e120})for(double q:{0.,.1,.5}){
  try{B r=inv(B(m,m*q));bool ok=r.hi()>=1/(m*(1-q))&&r.lo()<=1/(m*(1+q));bad+=!ok||m>1e125||m<1e-125;printf("%g %g enclosed %d\n",m,q,ok);}catch(Fail&f){bad+=m<1e125&&m>1e-125;printf("%g %g refused: %s\n",m,q,f.what());}}
  printf("RANGE TEST %s\n",bad?"FAILED":"PASSED");return bad!=0;}
