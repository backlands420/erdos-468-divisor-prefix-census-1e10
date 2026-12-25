/* Erdos #468: a(n) = #(D_n \ union_{m<n} D_m), D_n = initial sums of the divisors > 1 of n (increasing order).
   Exact for n <= X. Divisors produced segment-wise by a sweep d = 2..sqrt(hi): for d*d <= n, d and n/d are divisors;
   small ones come out in increasing d, large ones are n/d in reverse order: no sorting needed.
   Sums are tested in increasing n against one bitset over [1, 6X] (asserted large enough). */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>
typedef uint64_t u64; typedef uint32_t u32;
#define SEG (1u<<20)
int main(int argc,char**argv){
  u64 X=strtoull(argv[1],0,10); u64 SMAX=6*X+10;
  u64*seen=calloc(SMAX/64+1,8); if(!seen){fprintf(stderr,"oom\n");return 1;}
  FILE*rf=argc>2?fopen(argv[2],"w"):0; // per-n a(n) as bytes
  u32*cnt=malloc(4*(SEG+1)); u32*off=malloc(4*(SEG+2)); u32*dv=0; u64 dvcap=0;
  u64 U=0,zeros=0,maxa=0,hist[4096]={0}; u64 ck=10; u64 fnv=14695981039346656037ULL; u64 deb[4096];
  printf("x U(x) zeros max\n");
  unsigned char*abuf=malloc(SEG);
  for(u64 lo=1;lo<=X;lo+=SEG){
    u64 hi=lo+SEG; if(hi>X+1) hi=X+1; u64 len=hi-lo; u64 sq=(u64)sqrtl((long double)(hi-1)); while((sq+1)*(sq+1)<=hi-1) sq++;
    memset(cnt,0,4*(len+1));
    #pragma omp parallel for schedule(dynamic,64)
    for(u64 d=2;d<=sq;d++){ u64 s=(lo+d-1)/d*d; if(s<d*d) s=d*d; for(u64 n=s;n<hi;n+=d) __atomic_fetch_add(&cnt[n-lo],1,__ATOMIC_RELAXED);}
    off[0]=0; for(u64 i=0;i<len;i++) off[i+1]=off[i]+cnt[i];
    if(off[len]>dvcap){dvcap=off[len]*2; dv=realloc(dv,4*dvcap);}
    // fill in increasing d per n: do it serially over d to keep order (parallel by n-blocks instead)
    memset(cnt,0,4*(len+1));
    #pragma omp parallel
    { int t=omp_get_thread_num(), T=omp_get_num_threads(); u64 b0=len*t/T, b1=len*(t+1)/T;
      for(u64 d=2;d<=sq;d++){ u64 s=(lo+b0+d-1)/d*d; if(s<d*d) s=d*d; for(u64 n=s;n<lo+b1;n+=d){u64 i=n-lo; dv[off[i]+cnt[i]++]=(u32)d;} } }
    for(u64 i=0;i<len;i++){ u64 n=lo+i; u64 a=0, s=0; u32*D=dv+off[i]; u32 k=off[i+1]-off[i];
      if(n>=2){
        for(u32 j=0;j<k;j++){ s+=D[j]; if(!((seen[s>>6]>>(s&63))&1)){seen[s>>6]|=1ULL<<(s&63); if(a<4096) deb[a]=s; a++;} }
        for(int j=(int)k-1;j>=-1;j--){ u64 q; if(j==-1) q=n; else { q=n/D[j]; if(q==D[j]) continue; }
          s+=q; if(s>=SMAX){fprintf(stderr,"SMAX too small\n");return 2;}
          if(!((seen[s>>6]>>(s&63))&1)){seen[s>>6]|=1ULL<<(s&63); if(a<4096) deb[a]=s; a++;} } }
      U+=a; if(a==0) zeros++; if(a>maxa){maxa=a; printf("# record n=%llu a=%llu debuts:",(unsigned long long)n,(unsigned long long)a); for(u64 j=0;j<a;j++) printf(" %llu",(unsigned long long)deb[j]); printf("\n");} hist[a<4095?a:4095]++;
      abuf[i]=(unsigned char)(a<255?a:255); fnv^=abuf[i]; fnv*=1099511628211ULL;
      if(n==ck){printf("%llu %llu %llu %llu\n",(unsigned long long)n,(unsigned long long)U,(unsigned long long)zeros,(unsigned long long)maxa); fflush(stdout); ck*=10;}
    }
    if(rf) fwrite(abuf,1,len,rf);
  }
  if(X!=ck/10) printf("%llu %llu %llu %llu\n",(unsigned long long)X,(unsigned long long)U,(unsigned long long)zeros,(unsigned long long)maxa);
  printf("# fnv1a64 of a(1..X) bytes (capped 255): %016llx\n",(unsigned long long)fnv);
  printf("# histogram:"); for(int a=0;a<4096;a++) if(hist[a]) printf(" %d:%llu",a,(unsigned long long)hist[a]); printf("\n");
  if(rf) fclose(rf);
  return 0; }
