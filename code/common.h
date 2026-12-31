#pragma once
#include <vector>
#include <string>
struct Slice{double a,b,l,c,w[4];};
struct Amb{double lo,hi;int t;}; // k-range; t=+-1: W4 strictly in/decreasing in k; t=+-2: only the second c-derivative of F has a sign (used as a hint only)
struct Res{long cells=0,tries=0,budget=1000000;std::vector<Amb> amb;int s3=0;bool bad=false,w3=false;std::string why;};

void work_d(Slice,bool low,int flag,Res&,double minrel);
// sign of the second derivative (in the chart variable c) of F (c^8*W4 in HIGH, W4 in LOW); 0 if not verified
int curv_d(Slice,bool low,long budget,long&tries);
