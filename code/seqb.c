/* seqb.c: independent sequential check (own segmented sieve of Eratosthenes, no primesieve).
   Usage: ./seqb X   -> scans primes < X, prints at x = 10^j (j=3..) : pi, C(sum of squared gaps with right end < x),
   per D: R_D(x), B_D(x), start of a longest block; prints C_N and G_N at N=10^k; tracks max over 100<=N of C_N/(N log^2 N)
   and over 10<=N, using long double; prints gap histogram at X. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef uint64_t u64;
#define ND 16
static const int Ds[ND]={2,4,6,8,10,12,14,16,18,20,30,40,50,60,80,100};
#define HMAX 4096
static u64 hist[HMAX];
static u64 N=0, C=0, last=0, G=0, nextN=10, nextx=1000;
static u64 cur[ND], curst[ND], best[ND], bestst[ND], bad[ND];
static long double maxr10=0, maxr100=0; static u64 argr10=0, argr100=0;
static void report_x(u64 x){
  printf("X %llu pi %llu C %llu G %llu\n",(unsigned long long)x,(unsigned long long)(N+1),(unsigned long long)C,(unsigned long long)G);
  for(int d=0;d<ND;d++){ u64 r=best[d], s=bestst[d]; if(cur[d]>r){r=cur[d];s=curst[d];}
    printf("XD %llu %d R %llu start %llu B %llu\n",(unsigned long long)x,Ds[d],(unsigned long long)r,(unsigned long long)s,(unsigned long long)bad[d]); }
  printf("XM %llu maxr10 %.12Lf at %llu maxr100 %.12Lf at %llu\n",(unsigned long long)x,maxr10,(unsigned long long)argr10,maxr100,(unsigned long long)argr100);
  fflush(stdout);
}
static inline void addprime(u64 p){
  if(last==0){ last=p; for(int d=0;d<ND;d++){cur[d]=1;curst[d]=p;} return; }
  while(p>=nextx){ report_x(nextx); nextx*=10; }
  u64 g=p-last; N++; C+=g*g; if(g>G)G=g; hist[g<HMAX?g:HMAX-1]++;
  for(int d=0;d<ND;d++){ if(g>(u64)Ds[d]){cur[d]++;} else { bad[d]++; if(cur[d]>best[d]){best[d]=cur[d];bestst[d]=curst[d];} cur[d]=1; curst[d]=p; } }
  if(N>=10){ long double l=logl((long double)N); long double r=(long double)C/((long double)N*l*l);
    if(r>maxr10){maxr10=r;argr10=N;} if(N>=100 && r>maxr100){maxr100=r;argr100=N;} }
  if(N==nextN){ printf("N %llu C %llu G %llu p_N+1 %llu\n",(unsigned long long)N,(unsigned long long)C,(unsigned long long)G,(unsigned long long)p); nextN*=10; }
  last=p;
}
int main(int argc,char**argv){
  u64 X=strtoull(argv[1],0,10);
  u64 sq=(u64)sqrtl((long double)X)+2;
  /* small primes by simple sieve */
  char*s=calloc(sq+1,1); u64 *bp=malloc(sizeof(u64)*(sq/2+10)); u64 nb=0;
  for(u64 i=2;i<=sq;i++) if(!s[i]){ bp[nb++]=i; for(u64 j=i*i;j<=sq;j+=i) s[j]=1; }
  addprime(2);
  const u64 SEG=1u<<19; /* odd numbers per segment */
  unsigned char*seg=malloc(SEG);
  u64 *nxt=malloc(sizeof(u64)*nb);
  /* segment covers odd numbers lo, lo+2, ..., lo+2(SEG-1) ; start lo=3 */
  for(u64 i=1;i<nb;i++){ u64 p=bp[i]; u64 m=p*p; nxt[i]=m; }
  for(u64 lo=3; lo<X; lo+=2*SEG){
    memset(seg,0,SEG); u64 hi=lo+2*SEG; /* exclusive */
    for(u64 i=1;i<nb;i++){ u64 p=bp[i]; if(p*p>=hi) break; u64 m=nxt[i]; if(m<lo){ /* not yet started? */ }
      for(; m<hi; m+=2*p) seg[(m-lo)>>1]=1; nxt[i]=m; }
    for(u64 j=0;j<SEG;j++){ u64 n=lo+2*j; if(n>=X) break; if(!seg[j]) addprime(n); }
  }
  while(nextx<=X){ report_x(nextx); nextx*=10; }
  for(int g=0;g<HMAX;g++) if(hist[g]) printf("H %d %llu\n",g,(unsigned long long)hist[g]);
  return 0;
}
