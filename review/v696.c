// Independent check of #696: smallest-prime-factor factorisation per n, all divisors sorted, FORWARD relaxation d -> e when e%d==1.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef uint64_t u64; typedef uint32_t u32;
static int cmp(const void*a,const void*b){u32 x=*(const u32*)a,y=*(const u32*)b;return (x>y)-(x<y);}
static void ins(u32*d,int n){ for(int i=1;i<n;i++){u32 v=d[i];int j=i-1;while(j>=0&&d[j]>v){d[j+1]=d[j];j--;}d[j+1]=v;} }
int main(int argc,char**argv){
  u32 a=strtoul(argv[1],0,10), b=strtoul(argv[2],0,10);
  u32*spf=calloc((u64)b+1,4); for(u64 i=2;i*i<=b;i++) if(!spf[i]) for(u64 j=i*i;j<=b;j+=i) if(!spf[j]) spf[j]=i;
  u64 sh=0,sH=0; int mh=0,mH=0;
  #pragma omp parallel for schedule(dynamic,10000) reduction(+:sh,sH) reduction(max:mh,mH)
  for(u64 n=a;n<=b;n++){
    u32 d[2048], p[12]; int nd=1,np=0; d[0]=1; u32 m=n;
    while(m>1){u32 q=spf[m]?spf[m]:m; p[np++]=q; int old=nd; u32 pw=1; while(m%q==0){m/=q;pw*=q; for(int i=0;i<old;i++)d[nd++]=d[i]*pw;}}
    int L[12],h=0; for(int i=0;i<np;i++)L[i]=1;
    for(int i=0;i<np;i++){ if(L[i]>h)h=L[i]; for(int j=i+1;j<np;j++) if(p[j]%p[i]==1 && L[i]+1>L[j]) L[j]=L[i]+1; }
    if(nd<64) ins(d,nd); else qsort(d,nd,4,cmp);
    unsigned char best[2048]; int H=0; for(int i=1;i<nd;i++)best[i]=1;
    for(int i=1;i<nd;i++){ int v=best[i]; if(v>H)H=v; u32 x=d[i]; for(int j=i+1;j<nd;j++) if(best[j]<=v && d[j]%x==1) best[j]=v+1; }
    sh+=h; sH+=H; if(h>mh)mh=h; if(H>mH)mH=H;
  }
  printf("[%u,%u] sum_h=%llu sum_Hprime=%llu max_h=%d max_Hprime=%d\n",a,b,(unsigned long long)sh,(unsigned long long)sH,mh,mH);
}
