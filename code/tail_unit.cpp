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
// out: lo/hi of scaled W3a,W3b,W4 on (0,z1]; returns false if not verified
bool tail_eval(const double*c,const double*w,double z1,double*o){using namespace tailns;static thread_local Tab T(5);TT=&T;
  try{B p[3];for(int i=0;i<3;i++)p[i]=B(c[i],w[i]*GROW);Tail t=tail(p[0],p[1],p[2],z1);if(!t.W2.pos()&&!t.W2.neg())return false;o[0]=t.W3a.lo();o[1]=t.W3a.hi();o[2]=t.W3b.lo();o[3]=t.W3b.hi();o[4]=t.W4.lo();o[5]=t.W4.hi();return true;}catch(Fail&){return false;}}
