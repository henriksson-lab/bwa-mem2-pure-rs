#include "bandedSWA.h"
#include <vector>
#include <string>
#include <iostream>
#include <cstring>
uint64_t proc_freq, tprof[LIM_R][LIM_C], prof[LIM_R];
int main(int argc,char**argv){ std::string t,r,q; int bits,a,b,od,ed,oi,ei,z,eb,w,n;
 while(std::cin>>t>>bits>>a>>b>>od>>ed>>oi>>ei>>z>>eb>>w>>n){
  int8_t mat[25]; int k=0; for(int i=0;i<4;i++){for(int j=0;j<4;j++)mat[k++]=i==j?a:-b; mat[k++]=-1;} for(int j=0;j<5;j++)mat[k++]=-1;
  BandedPairWiseSW sw(od,ed,oi,ei,z,eb,mat,a,b,1);
  int cap=n+256; std::vector<uint8_t> R,Q; SeqPair*p=(SeqPair*)_mm_malloc(cap*sizeof(SeqPair),64); memset(p,0,cap*sizeof(SeqPair));
  for(int i=0;i<n;i++){int h;std::cin>>h>>r>>q;p[i].h0=h;p[i].id=i;p[i].len1=r.size();p[i].len2=q.size();p[i].idr=R.size();p[i].idq=Q.size();for(char c:r)R.push_back(c-'0');for(char c:q)Q.push_back(c-'0');}
  R.resize(R.size()+4096);Q.resize(Q.size()+4096);
  // With an argument, every extension runs on its own instead of sharing vectors with others.
  int step=argc>1?1:n; SeqPair*o=(SeqPair*)_mm_malloc(cap*sizeof(SeqPair),64);
  for(int i=0;i<n;i+=step){
   memset(o,0,cap*sizeof(SeqPair)); memcpy(o,p+i,step*sizeof(SeqPair)); for(int j=0;j<step;j++)o[j].id=j;
   if(bits==8) sw.getScores8(o,R.data(),Q.data(),step,1,w); else sw.getScores16(o,R.data(),Q.data(),step,1,w);
   for(int j=0;j<step;j++)printf("%d %d %d %d %d %d\n",o[j].score,o[j].tle,o[j].qle,o[j].gscore,o[j].gtle,o[j].max_off);
  }
  _mm_free(o);
  _mm_free(p);
 }}
