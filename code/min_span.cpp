#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <algorithm>
using namespace std;
typedef unsigned long long u64; typedef unsigned __int128 u128;
static u64 isq(u64 n){ if(!n) return 0; u64 r=(u64)sqrtl((long double)n);
  while(r&&(u128)r*r>n)r--; while((u128)(r+1)*(r+1)<=n)r++; return r;}
static u64 icb(u64 n){ u64 r=(u64)cbrtl((long double)n);
  while(r&&(u128)r*r*r>(u128)n)r--; while((u128)(r+1)*(r+1)*(r+1)<=(u128)n)r++; return r;}
int main(int c,char**v){
  u64 T=strtoull(v[1],0,10), lo=T*T, hi=(2*T+2)*(2*T+2), Bm=icb(hi);
  vector<unsigned char> sf(Bm+1,1);
  for(u64 p=2;p*p<=Bm;p++){u64 q=p*p; for(u64 m=q;m<=Bm;m+=q) sf[m]=0;}
  vector<u64> a; a.reserve(23000000);
  for(u64 b=1;b<=Bm;b++){ if(!sf[b])continue; u64 b3=b*b*b; if(b3>hi)break;
    u64 i0=isq((lo+b3-1)/b3); while((u128)i0*i0*b3<(u128)lo)i0++; while(i0>1&&(u128)(i0-1)*(i0-1)*b3>=(u128)lo)i0--;
    if(!i0)i0=1; u64 i1=isq(hi/b3); while((u128)(i1+1)*(i1+1)*b3<=(u128)hi)i1++; while(i1&&(u128)i1*i1*b3>(u128)hi)i1--;
    for(u64 i=i0;i<=i1;i++) a.push_back(i*i*b3); }
  sort(a.begin(),a.end());
  u64 up=4*T*T; long double best=1e18L, best2=1e18L; u64 bi=0,bi2=0;
  for(size_t i=0;i+2<a.size();i++){
    if(a[i]<lo||a[i]>=up) continue;
    long double s=sqrtl((long double)a[i+2])-sqrtl((long double)a[i]);
    if(s<best){best=s;bi=i;}
    long double s2=sqrtl((long double)a[i+1])-sqrtl((long double)a[i]);
    if(s2<best2){best2=s2;bi2=i;}
  }
  printf("T=%llu  min root span of a CONSECUTIVE TRIPLE = %.8Lf   T^(-1/2)=%.8f  ratio=%.3Lf\n",
     (unsigned long long)T,best,1.0/sqrt((double)T),best*sqrtl((long double)T));
  printf("   triple: %llu %llu %llu   integer span=%llu   X^(1/4)=%.0f  ratio=%.3f\n",
     (unsigned long long)a[bi],(unsigned long long)a[bi+1],(unsigned long long)a[bi+2],
     (unsigned long long)(a[bi+2]-a[bi]), pow((double)a[bi],0.25), (double)(a[bi+2]-a[bi])/pow((double)a[bi],0.25));
  printf("   min PAIR root span = %.10Lf (pairs can be ~1/(2T): %.10f)\n",best2,0.5/(double)T);
  return 0;
}
