// Divide each original triangle by the grid planes. Do not cap cut surfaces.
#include <vector>
#include <array>
#include <cmath>
#include <algorithm>
#include <cstring>
using P=std::array<double,3>;
using V=std::vector<P>;
using Row=std::array<double,12>;
static std::vector<Row> out;
static void split(const V& s, int d){
 if(s.size()<3)return;
 if(d==3){
  P c={0.,0.,0.};
  for(const auto &p:s)for(int j=0;j<3;j++)c[j]+=p[j]/s.size();
  for(size_t i=2;i<s.size();i++){
   Row r;
   for(int j=0;j<3;j++){
    r[j]=std::floor(c[j]+1e-11);
    r[3+j]=s[0][j];r[6+j]=s[i-1][j];r[9+j]=s[i][j];
   }
   out.push_back(r);
  }
  return;
 }
 double lo=s[0][d],hi=lo;
 for(const auto &p:s){lo=std::min(lo,p[d]);hi=std::max(hi,p[d]);}
 double cut=std::floor((hi+lo)/2);
 if(cut<=lo)cut=std::floor(lo)+1;
 if(cut>=hi){split(s,d+1);return;}
 V l,h;
 P a=s.back();
 for(const auto &b:s){
  if((a[d]<cut && b[d]>cut)||(a[d]>cut && b[d]<cut)){
   double u=(cut-a[d])/(b[d]-a[d]);
   P q;
   for(int j=0;j<3;j++)q[j]=a[j]+u*(b[j]-a[j]);
   q[d]=cut;
   l.push_back(q);h.push_back(q);
  }
  if(b[d]<=cut)l.push_back(b);
  if(b[d]>=cut)h.push_back(b);
  a=b;
 }
 split(l,d);split(h,d);
}
extern "C" long long partition_grid(double* points,long long n){
 out.clear();
 for(long long i=0;i<n;i++){
  V s(3);
  for(int a=0;a<3;a++)for(int b=0;b<3;b++)s[a][b]=*points++;
  split(s,0);
 }
 return (long long)out.size();
}
extern "C" void copy_grid(double* p){if(!out.empty())std::memcpy(p,out.data(),out.size()*sizeof(Row));}
