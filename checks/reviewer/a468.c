// Erdos 468 / A387502: a(n) = # new prefix sums of divisors >1 of n.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
typedef uint64_t u64; typedef uint32_t u32;
#define B (1<<18)
static u32 rem_[B]; static unsigned char nf[B]; static u32 fp[B][10]; static unsigned char fe[B][10];
static u64 *bits; static u64 SLIM;
int main(int argc,char**argv){
  u64 X=strtoull(argv[1],0,10);
  SLIM=(u64)6000000000ULL; if(argc>2) SLIM=strtoull(argv[2],0,10);
  bits=calloc(SLIM/64+2,8); if(!bits){printf("alloc fail\n");return 1;}
  u32 sq=(u32)sqrt((double)X)+2; char*isc=calloc(sq+1,1); u32*pr=malloc(sizeof(u32)*(sq+1)); int np=0;
  for(u32 i=2;i<=sq;i++){if(!isc[i]){pr[np++]=i;for(u64 j=(u64)i*i;j<=sq;j+=i)isc[j]=1;}}
  u64 FNV=14695981039346656037ULL; const u64 FP=1099511628211ULL;
  u64 U=0,Z=0; int M=0; int rec=-1; u64 next_ck=1000000;
  static u64 dv[4096], tmp[4096], org[4096];
  clock_t t0=clock();
  for(u64 L=1; L<=X; L+=B){
    u64 R=L+B; if(R>X+1)R=X+1; int len=(int)(R-L);
    for(int i=0;i<len;i++){rem_[i]=(u32)(L+i);nf[i]=0;}
    for(int k=0;k<np;k++){u64 p=pr[k]; if(p*p>=R) break;
      u64 st=((L+p-1)/p)*p; for(u64 m=st;m<R;m+=p){int i=(int)(m-L); u32 r=rem_[i]; int e=0; while(r%p==0){r/=p;e++;} rem_[i]=r; fp[i][nf[i]]=(u32)p; fe[i][nf[i]]=e; nf[i]++;}}
    for(int i=0;i<len;i++){
      u64 n=L+i; int a=0;
      if(n>1){
        int f=nf[i]; if(rem_[i]>1){fp[i][f]=rem_[i];fe[i][f]=1;f++;}
        // sorted divisors by merging
        int d=1; dv[0]=1;
        for(int j=0;j<f;j++){u64 p=fp[i][j]; int e=fe[i][j]; u64 pk=1; int base=d; memcpy(org,dv,d*8);
          for(int k=1;k<=e;k++){pk*=p; // merge dv[0..d) with base list*pk
            int x=0,y=0,o=0; while(x<d&&y<base){u64 v=org[y]*pk; if(dv[x]<v)tmp[o++]=dv[x++]; else tmp[o++]=v,y++;}
            while(x<d)tmp[o++]=dv[x++]; while(y<base)tmp[o++]=org[y++]*pk;
            // note: base list must remain the original dv[0..base) — it's a sorted subset? NO, see below
            memcpy(dv,tmp,o*8); d=o;}
        }
        u64 s=0; for(int j=1;j<d;j++){s+=dv[j]; if(s>=SLIM){printf("SLIM exceeded n=%llu\n",(unsigned long long)n);return 2;}
          u64 w=s>>6, b=1ULL<<(s&63); if(!(bits[w]&b)){bits[w]|=b;a++;}}
      }
      U+=a; if(a==0)Z++; if(a>M)M=a; if(a>rec){rec=a; if(n>1)printf("rec %llu: %d\n",(unsigned long long)n,a);}
      FNV^=(u64)(unsigned char)a; FNV*=FP;
      if(n==next_ck){printf("x=%llu U=%llu Z=%llu M=%d fnv=%016llx t=%.1fs\n",(unsigned long long)n,(unsigned long long)U,(unsigned long long)Z,M,(unsigned long long)FNV,(double)(clock()-t0)/CLOCKS_PER_SEC);fflush(stdout);next_ck*=10;}
    }
  }
  printf("END X=%llu U=%llu Z=%llu M=%d fnv=%016llx\n",(unsigned long long)X,(unsigned long long)U,(unsigned long long)Z,M,(unsigned long long)FNV);
  return 0;}
