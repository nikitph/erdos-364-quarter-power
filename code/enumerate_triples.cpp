// Independent enumeration of powerful numbers and recount of the draft's tables.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cmath>
#include <vector>
#include <algorithm>
#include <string>
using namespace std;
typedef unsigned long long u64;
typedef __int128 i128;
typedef unsigned __int128 u128;

static u64 isqrt_u64(u64 n){
    if(n==0) return 0;
    u64 r=(u64)sqrtl((long double)n);
    while(r>0 && (u128)r*r>n) r--;
    while((u128)(r+1)*(r+1)<=n) r++;
    return r;
}
static u64 icbrt_u64(u64 n){
    u64 r=(u64)cbrtl((long double)n);
    while(r>0 && (u128)r*r*r>(u128)n) r--;
    while((u128)(r+1)*(r+1)*(r+1)<=(u128)n) r++;
    return r;
}

// test  sqrt(B) - sqrt(A) <= r/D   exactly, A<=B, all nonneg
static bool span_le(u64 A,u64 B,u64 r,u64 D){
    i128 z=(i128)D*D*(i128)(B-A) - (i128)r*r;
    if(z<=0) return true;
    // compare z^2 <= 4 D^2 r^2 A  -- guard magnitudes
    u128 lhs=(u128)z*(u128)z;
    u128 Dr=(u128)D*(u128)r;            // <= ~3e9
    // 4*Dr^2*A could overflow 128 bits if careless; Dr^2 <= 9e18, A<=4.1e14 -> 3.7e33 ok
    u128 rhs=(u128)4*Dr*Dr;
    // rhs <= 3.6e19 ; times A <= 4.1e14 -> 1.5e34  fits in u128 (3.4e38)
    u128 full=rhs*(u128)A;
    return lhs<=full;
}
// test 2*sqrt(B) < sqrt(A)+sqrt(C)   (middle root in first half of span), A<B<C
static bool first_half(u64 A,u64 B,u64 C){
    i128 u=(i128)4*B-(i128)A-(i128)C;
    if(u<=0) return true;
    u128 lhs=(u128)u*(u128)u;
    u128 rhs=(u128)4*(u128)A*(u128)C;
    return lhs<rhs;
}

int main(int argc,char**argv){
    u64 T = strtoull(argv[1],0,10);
    u64 lo = T*T;
    u64 hi = (2*T+2)*(2*T+2);

    u64 Bmax = icbrt_u64(hi);
    // squarefree sieve up to Bmax
    vector<unsigned char> sf(Bmax+1,1);
    for(u64 p=2;p*p<=Bmax;p++){
        u64 q=p*p;
        for(u64 m=q;m<=Bmax;m+=q) sf[m]=0;
    }
    vector<u64> v;
    v.reserve(26000000ULL);
    for(u64 b=1;b<=Bmax;b++){
        if(!sf[b]) continue;
        u64 b3=b*b*b;
        if(b3>hi) break;
        u64 amin = isqrt_u64((lo+b3-1)/b3);
        while((u128)amin*amin*b3 < (u128)lo) amin++;
        while(amin>1 && (u128)(amin-1)*(amin-1)*b3 >= (u128)lo) amin--;
        if(amin==0) amin=1;
        u64 amax = isqrt_u64(hi/b3);
        while((u128)(amax+1)*(amax+1)*b3<=(u128)hi) amax++;
        while(amax>0 && (u128)amax*amax*b3>(u128)hi) amax--;
        for(u64 a=amin;a<=amax;a++) v.push_back(a*a*b3);
    }
    sort(v.begin(),v.end());
    size_t dup=0;
    for(size_t i=1;i<v.size();i++) if(v[i]==v[i-1]) dup++;
    u64 upper = 4*T*T;           // x_i < 2T  <=>  u_i < 4T^2
    size_t starts=0;
    for(size_t i=0;i<v.size();i++) if(v[i]>=lo && v[i]<upper) starts++;
    printf("T=%llu  generated=%zu  duplicates=%zu  starts in [T,2T)=%zu\n",
           (unsigned long long)T, v.size(), dup, starts);

    // ---- table rows ----
    const u64 D=100000ULL;
    double hs[]={0.02,0.04,0.10,0.20,0.40,0.60};
    printf("\n  h      N3(T,h)    first-half%%    (pairs N2)\n");
    for(double h: hs){
        u64 r=(u64)llround(h*(double)D);
        size_t cnt=0, fh=0, pairs=0;
        for(size_t i=0;i+2<v.size();i++){
            if(v[i]<lo||v[i]>=upper) continue;
            if(span_le(v[i],v[i+1],r,D)) pairs++;
            if(span_le(v[i],v[i+2],r,D)){
                cnt++;
                if(first_half(v[i],v[i+1],v[i+2])) fh++;
            }
        }
        printf("%6.2f  %9zu   %9.3f%%   %9zu\n",h,cnt,100.0*fh/cnt,pairs);
    }

    // ---- h=0.02 details: halving + 10 bins ----
    {
        u64 r=2000, r2=1000;   // 0.02 and 0.01 over D=100000
        size_t cnt=0,half=0; long long bins[10]={0};
        for(size_t i=0;i+2<v.size();i++){
            if(v[i]<lo||v[i]>=upper) continue;
            if(!span_le(v[i],v[i+2],r,D)) continue;
            cnt++;
            if(span_le(v[i],v[i+2],r2,D)) half++;
            long double A=sqrtl((long double)v[i]),B=sqrtl((long double)v[i+1]),C=sqrtl((long double)v[i+2]);
            long double t=(B-A)/(C-A);
            int k=(int)(t*10); if(k<0)k=0; if(k>9)k=9;
            bins[k]++;
        }
        printf("\nh=0.02: total=%zu  within 0.01=%zu  ratio=%.5f\n",cnt,half,(double)half/cnt);
        printf("bins:");
        long long s=0; for(int k=0;k<10;k++){printf(" %lld",bins[k]); s+=bins[k];}
        printf("   sum=%lld  mean=%.1f\n",s,(double)s/10);
    }

    // ---- varying width h = floor(0.1*T^{-1/30} / 0.00002)*0.00002 ----
    {
        long double hv=0.1L*powl((long double)T,-1.0L/30.0L);
        u64 r=(u64)floorl(hv/0.00002L);      // units of 1/50000
        u64 Dv=50000ULL;
        size_t cnt=0;
        for(size_t i=0;i+2<v.size();i++){
            if(v[i]<lo||v[i]>=upper) continue;
            if(span_le(v[i],v[i+2],r,Dv)) cnt++;
        }
        printf("\nvarying width: h_exact=%.8Lf  h_rounded=%.5f  N3=%zu\n",
               hv,(double)r/(double)Dv,cnt);
    }
    return 0;
}
