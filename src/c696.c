// Erdos #696: h(n) = longest chain of prime divisors p_{i+1}=1 mod p_i ; H(n) = 1 + H'(n), H' = same with divisors >1
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
typedef uint64_t u64; typedef uint32_t u32;
#define SEG (1u<<16)
struct F{unsigned char k; u32 p[11]; unsigned char e[11];};
int main(int argc,char**argv){
  u64 X=strtoull(argv[1],0,10);
  u32 L=(u32)sqrt((double)X)+10; char*comp=calloc(L+1,1); u32*pr=malloc(4*(L/3+1000)); int np=0;
  for(u32 i=2;i<=L;i++) if(!comp[i]){pr[np++]=i; for(u64 j=(u64)i*i;j<=L;j+=i) comp[j]=1;}
  u64 *bd=malloc(8*200000); int nb=0; bd[nb++]=1;
  for(u64 d=10,prev=0;prev<X;prev=d,d*=10){ u64 hi=d<X?d:X, lo=prev+1, step=20000000ULL; for(u64 a=lo;a<=hi;a+=step){u64 b=a+step-1<hi?a+step-1:hi; if(b+1>bd[nb-1]) bd[nb++]=b+1;} }
  static u64 hh[16], HH[64], fh[16], fH[64]; static u64 sh[200000], sH[200000];
  static u64 ch[200000][16], cH[200000][64], oh[200000][16], oH[200000][64];
  static double br[200000]; static u64 bn[200000];
  #pragma omp parallel
  { u64*rem=malloc(8*SEG); struct F*f=malloc(sizeof(*f)*SEG); u64 A[8192],B[8192]; static __thread u64 base[8192]; unsigned char best[8192];
    #pragma omp for schedule(dynamic,1)
    for(int b=0;b<nb-1;b++){
      double rbest=0;
      for(u64 s=bd[b];s<bd[b+1];s+=SEG){
        u32 len=bd[b+1]-s<SEG?bd[b+1]-s:SEG;
        for(u32 i=0;i<len;i++){rem[i]=s+i;f[i].k=0;}
        for(int j=0;j<np;j++){u64 p=pr[j]; if(p*p>s+len) break;
          for(u64 m=(s+p-1)/p*p;m<s+len;m+=p){u32 i=m-s; u64 r=rem[i]; int e=0; do{r/=p;e++;}while(r%p==0); rem[i]=r; int k=f[i].k++; f[i].p[k]=p; f[i].e[k]=e;}}
        for(u32 i=0;i<len;i++){
          u64 n=s+i; u64 *d=A,*t=B; int nd=1; d[0]=1;
          int k=f[i].k; u64 big=rem[i]; int K=k+(big>1);
          u64 P[12]; for(int j=0;j<k;j++)P[j]=f[i].p[j]; if(big>1)P[k]=big;
          // h: primes ascending
          int h=0, L1[12];
          for(int j=0;j<K;j++){ L1[j]=1; for(int a=0;a<j;a++) if((P[j]-1)%P[a]==0 && L1[a]+1>L1[j]) L1[j]=L1[a]+1; if(L1[j]>h)h=L1[j]; }
          for(int j=0;j<K;j++){
            u64 p=P[j]; int e=j<k?f[i].e[j]:1;
            u64 q=1; int cur=nd; for(int x=0;x<nd;x++) base[x]=d[x];
            for(int a=1;a<=e;a++){ q*=p; int x=0,y=0,z=0; while(x<cur&&y<nd){u64 v=base[y]*q; if(d[x]<v)t[z++]=d[x++]; else {t[z++]=v;y++;}} while(x<cur)t[z++]=d[x++]; while(y<nd)t[z++]=base[y++]*q; cur=z; u64*sw=d;d=t;t=sw; }
            nd=cur;
          }
          int H=0; int mx[64]; mx[0]=0;
          for(int x=1;x<nd;x++){ u64 m=d[x]-1; int v=1;
            // predecessors: divisors 1<y<=d[x]-1 of n dividing d[x]-1
            for(int y=x-1;y>=1;y--){ if(best[y]>=v && m%d[y]==0) v=best[y]+1; }
            best[x]=v; if(v>H)H=v; }
          ch[b][h]++; cH[b][H]++; if(!oh[b][h])oh[b][h]=n; if(!oH[b][H])oH[b][H]=n;
          sh[b]+=h; sH[b]+=H;
          if(h && (double)H/h>rbest){rbest=(double)H/h; br[b]=rbest; bn[b]=n;}
        }
      }
    }
  }
  u64 d10=10, C[16]={0},D[64]={0},O1[16]={0},O2[64]={0},S1=0,S2=0; double R=0; u64 Rn=0;
  for(int b=0;b<nb-1;b++){
    for(int j=0;j<16;j++){C[j]+=ch[b][j]; if(!O1[j])O1[j]=oh[b][j];}
    for(int j=0;j<64;j++){D[j]+=cH[b][j]; if(!O2[j])O2[j]=oH[b][j];}
    S1+=sh[b];S2+=sH[b]; if(br[b]>R){R=br[b];Rn=bn[b];}
    if(bd[b+1]-1==d10||b==nb-2){u64 x=bd[b+1]-1; printf("X=%llu sum_h=%llu sum_Hprime=%llu max_Hprime_over_h=%.6f at=%llu\n h counts:",(unsigned long long)x,(unsigned long long)S1,(unsigned long long)S2,R,(unsigned long long)Rn);
      for(int j=0;j<16;j++) if(C[j]) printf(" %d:%llu(first %llu)",j,(unsigned long long)C[j],(unsigned long long)O1[j]);
      printf("\n H' counts:"); for(int j=0;j<64;j++) if(D[j]) printf(" %d:%llu(first %llu)",j,(unsigned long long)D[j],(unsigned long long)O2[j]); printf("\n"); fflush(stdout); if(x==d10)d10*=10; }
  }
}
