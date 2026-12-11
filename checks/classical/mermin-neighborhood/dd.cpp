#include <iostream>
#include <cstdlib>
#include <iomanip>
#include <cstdio>
#include <chrono>
#include <vector>
#include <array>
#include <algorithm>
#include <numeric>
#include <cstdint>
#include <climits>
using namespace std;
constexpr int D=27; constexpr long long CAP=1000000000000LL; int d;
using V=array<long long,D>;
struct Ray{V v; uint64_t z;};
long long dot(const V &v,const V &w){
  __int128 c=0;
  for(int k=0;k<d;k++)c+=(__int128)v[k]*w[k];
  if(c>LLONG_MAX||c<LLONG_MIN)exit(4);return (long long)c;
}
using I=__int128;
I gcdI(I a,I b){while(b){I r=a%b;a=b;b=r;} return a;}
int main(){
 auto start=chrono::steady_clock::now(); int n; if(!(cin>>n>>d)||n!=64||d!=D)return 6; vector<V> A(n); for(auto &v:A)for(auto &x:v){if(!(cin>>x)||x<-1||x>1)return 6;}
 vector<Ray> R(d);for(auto &v:R)for(auto &x:v.v){if(!(cin>>x)||x<-CAP||x>CAP)return 6;}
 for(int i=0;i<d;i++)for(int j=0;j<d;j++){
  auto e=dot(A[i],R[j].v);
  if(i==j ? e<=0 : e!=0)return 6;
  if(!e)R[j].z|=1ULL<<i;
 }
 vector<int> ids(n); uint64_t seen=0;
 for(int &id:ids){
  if(!(cin>>id)||id<0||id>=n||(seen&(1ULL<<id)))return 6;
  seen|=1ULL<<id;
 }
 cerr<<"stage=27 rays=27 elapsed_s=0"<<endl;
 for(int i=d;i<n;i++){
  int select=i; I best=-1;
  for(int k=i;k<n;k++){
   I p=0,q=0;
   for(const auto &r:R){auto e=dot(A[k],r.v);p+=e>0;q+=e<0;}
   if(best<0||p*q<best){best=p*q;select=k;}
  }
  swap(A[i],A[select]);swap(ids[i],ids[select]);
  vector<Ray> S;vector<int> P,N; vector<long long> E;array<vector<int>,64> ix;
  for(int j=0;j<(int)R.size();j++){
   auto e=dot(A[i],R[j].v);E.push_back(e);
   if(e>0)P.push_back(j);else if(e<0)N.push_back(j);
   if(e>=0){S.push_back(R[j]);if(!e)S.back().z|=1ULL<<i;}
   uint64_t z=R[j].z;while(z){auto k=__builtin_ctzll(z);ix[k].push_back(j);z&=z-1;}
  }
  array<int,64> order; iota(order.begin(),order.end(),0);
  sort(order.begin(),order.begin()+i,[&](int a,int b){return ix[a].size()<ix[b].size();});
  cerr<<"trying="<<i+1<<" row_input_zero_index="<<ids[i]<<" pairs="<<(uint64_t)P.size()*N.size()<<" p="<<P.size()<<" n="<<N.size()<<endl;
  uint64_t candidates=0;
  for(int p:P){for(int q:N){
   uint64_t z=R[p].z&R[q].z;
   if(__builtin_popcountll(z)<d-2)continue;
   ++candidates;
   int j0=0;while(!(z&(1ULL<<order[j0])))++j0;int k0=order[j0];
   bool ok=true;for(int j:ix[k0])if(j!=p&&j!=q&&(R[j].z&z)==z){ok=false;break;}
   if(!ok)continue;
   array<I,D> t;I g=0;
   for(int k=0;k<d;k++){
     t[k]=(I)E[p]*R[q].v[k]-(I)E[q]*R[p].v[k];auto u=t[k];g=gcdI(g,u<0?-u:u);
   }
   if(g==0)return 9;
   V v{}; for(int k=0;k<d;k++){auto u=t[k]/g;if(u>CAP||u<-CAP)exit(5);v[k]=u;}
   if(S.size()>=750000)exit(7); S.push_back({v,z|(1ULL<<i)});
  }}
  cerr<<i+1<<" rays="<<S.size()<<" p="<<P.size()<<" n="<<N.size()<<" cardinality_candidates="<<candidates<<" elapsed_s="<<chrono::duration<double>(chrono::steady_clock::now()-start).count()<<endl;R.swap(S);
 }
 vector<uint64_t> masks;
 for(const auto &r:R){
  uint64_t m=0;
  for(int i=0;i<n;i++){
   auto e=dot(A[i],r.v);
   if(e<0 || (e==0)!=bool(r.z&(1ULL<<i)))return 10;
   if(e>0)m|=1ULL<<ids[i];
  }
  if(!m)return 10;
  masks.push_back(m);
 }
 sort(masks.begin(),masks.end());
 if(adjacent_find(masks.begin(),masks.end())!=masks.end())return 11;
 for(auto m:masks)cout<<hex<<setfill('0')<<setw(16)<<m<<'\n';
}
