/* Independent checker for Erdos #468 (separately written): factor every n with a segmented
   smallest-prime-factor sieve, build all divisors from the factorisation, sort them, and test
   the prefix sums of the divisors > 1 against a byte-per-64 bitset in increasing n.
   Prints checkpoints (x, U(x), #zeros incl. a(1)=0, max), the record list, and FNV-1a-64 of a(1..X) (bytes, capped 255). */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef unsigned long long ull;
static int cmp(const void*a,const void*b){ull x=*(ull*)a,y=*(ull*)b;return x<y?-1:x>y;}
int main(int c,char**v){
  ull X=strtoull(v[1],0,10); ull B=1<<20;
  ull lim=1; while(lim*lim<=X) lim++; char*isc=calloc(lim+1,1); ull*P=malloc(8*(lim+1)); int np=0;
  for(ull i=2;i<=lim;i++) if(!isc[i]){P[np++]=i; for(ull j=i*i;j<=lim;j+=i) isc[j]=1;}
  ull bits=7*X+64; ull*S=calloc(bits/64+1,8);
  ull*rem=malloc(8*B); ull (*fac)[2]=malloc(16*B*12); unsigned char*nf=malloc(B);
  static ull H[4096]; ull U=0,Z=0,M=0,ck=10,h=14695981039346656037ULL; ull div[20000];
  for(ull lo=1;lo<=X;lo+=B){ ull hi=lo+B; if(hi>X+1) hi=X+1;
    for(ull i=0;i<hi-lo;i++){rem[i]=lo+i;nf[i]=0;}
    for(int k=0;k<np;k++){ull p=P[k]; if(p*p>=hi) break; for(ull n=(lo+p-1)/p*p;n<hi;n+=p){ull i=n-lo; ull e=0; while(rem[i]%p==0){rem[i]/=p;e++;} fac[i*12+nf[i]][0]=p; fac[i*12+nf[i]][1]=e; nf[i]++;}}
    for(ull i=0;i<hi-lo;i++){ ull n=lo+i; if(rem[i]>1){fac[i*12+nf[i]][0]=rem[i];fac[i*12+nf[i]][1]=1;nf[i]++;}
      int nd=1; div[0]=1; for(int f=0;f<nf[i];f++){ull p=fac[i*12+f][0],e=fac[i*12+f][1]; int cur=nd; ull pk=1; for(ull t=0;t<e;t++){pk*=p; for(int j=0;j<cur;j++) div[nd++]=div[j]*pk;}}
      qsort(div,nd,8,cmp); ull a=0,s=0;
      for(int j=1;j<nd;j++){ s+=div[j]; if(s>=bits){fprintf(stderr,"overflow\n");return 1;} if(!(S[s>>6]&(1ULL<<(s&63)))){S[s>>6]|=1ULL<<(s&63);a++;} }
      U+=a; if(a==0)Z++; H[a<4095?a:4095]++; if(a>M){M=a; printf("# record %llu %llu\n",n,a);} unsigned char b=a<255?a:255; h^=b; h*=1099511628211ULL;
      if(n==ck){printf("%llu %llu %llu %llu\n",n,U,Z,M); ck*=10; fflush(stdout);} } }
  printf("# histogram:"); for(int a=0;a<4096;a++) if(H[a]) printf(" %d:%llu",a,H[a]); printf("\n");
  printf("X=%llu U=%llu zeros=%llu max=%llu fnv=%016llx\n",X,U,Z,M,h); return 0; }
