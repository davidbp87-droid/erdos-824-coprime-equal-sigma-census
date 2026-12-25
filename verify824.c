// Independent second implementation for Erdos #824 census.
// Differences from census824.c: sigma and mu by linear (multiplicative)
// sieve instead of additive divisor sieve; grouping by qsort instead of
// radix sort; coprime pairs counted both by direct gcd and, for X<=2e6,
// by Mobius inclusion over squarefree divisors via a hash map keyed by
// (sigma,d): h = sum_{sigma,d} mu(d) C(cnt(sigma,d),2), cnt = #{n<x:
// sigma(n)=sigma, d|n}.  Usage: verify824 X   (single threshold x=X)
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
static uint32_t ugcd(uint32_t a,uint32_t b){while(b){uint32_t t=a%b;a=b;b=t;}return a;}
static int cmp64(const void*a,const void*b){uint64_t x=*(uint64_t*)a,y=*(uint64_t*)b;return (x>y)-(x<y);}
int main(int argc,char**argv){
 uint32_t X=(uint32_t)strtoul(argv[1],NULL,10);
 uint32_t *sigma=malloc((X+1)*sizeof(uint32_t));
 int8_t *mu=malloc(X+1); uint8_t *comp=calloc(X+1,1);
 uint32_t *primes=malloc((X/10+1000)*sizeof(uint32_t)); int np=0;
 uint32_t *lp=malloc((X+1)*sizeof(uint32_t)); // least prime
 uint32_t *pw=malloc((X+1)*sizeof(uint32_t)); // p^exp part
 sigma[1]=1; mu[1]=1; lp[1]=1; pw[1]=1;
 for(uint32_t i=2;i<=X;i++){
   if(!comp[i]){primes[np++]=i; lp[i]=i; pw[i]=i; sigma[i]=i+1; mu[i]=-1;}
   for(int j=0;j<np;j++){
     uint64_t v=(uint64_t)i*primes[j]; if(v>X)break;
     comp[v]=1; lp[v]=primes[j];
     if(primes[j]==lp[i]){
       pw[v]=pw[i]*primes[j];
       uint32_t rest=i/pw[i];
       // sigma(p^{e+1}) = sigma(p^e)+p^{e+1}
       sigma[v]=sigma[rest]*( (sigma[pw[i]])+pw[v] );
       mu[v]=0; break;
     }else{
       pw[v]=primes[j]; sigma[v]=sigma[i]*(primes[j]+1); mu[v]=-mu[i];
     }
   }
 }
 // sanity sigma values
 if(sigma[12]!=28||sigma[36]!=91||sigma[97]!=98){fprintf(stderr,"sigma sanity fail\n");return 1;}
 uint64_t *keys=malloc((size_t)X*sizeof(uint64_t));
 for(uint32_t n=1;n<=X;n++)keys[n-1]=((uint64_t)sigma[n]<<32)|n;
 qsort(keys,X,sizeof(uint64_t),cmp64);
 uint64_t h=0,E=0,hsf=0,Esf=0; uint32_t maxfib=0;
 uint32_t i=0;
 while(i<X){
   uint32_t j=i; uint32_t sig=(uint32_t)(keys[i]>>32);
   while(j<X&&(uint32_t)(keys[j]>>32)==sig)j++;
   uint32_t c=0,csf=0;
   for(uint32_t a=i;a<j;a++){uint32_t na=(uint32_t)keys[a]; if(na<X)c++; if(na<=X&&mu[na]!=0)csf++;}
   if(c>maxfib)maxfib=c;
   E+=(uint64_t)c*(c-1)/2; Esf+=(uint64_t)csf*(csf-1)/2;
   for(uint32_t a=i;a<j;a++){uint32_t na=(uint32_t)keys[a]; if(na>=X)break;
     for(uint32_t b=a+1;b<j;b++){uint32_t nb=(uint32_t)keys[b]; if(nb>=X)break;
       if(ugcd(na,nb)==1){h++; if(mu[na]&&mu[nb])hsf++;}}}
   i=j;
 }
 printf("x=%u h=%llu E=%llu h_sf=%llu E_sf_le=%llu maxfibre=%u\n",X,
  (unsigned long long)h,(unsigned long long)E,(unsigned long long)hsf,
  (unsigned long long)Esf,maxfib);
 if(X<=2000000){
   // Mobius inclusion count of coprime equal-sigma pairs, n<X
   size_t HS=1<<24;
   uint64_t *hk=calloc(HS,sizeof(uint64_t)); uint32_t *hc=calloc(HS,sizeof(uint32_t));
   for(uint32_t n=1;n<X;n++){
     // distinct prime factors via lp chain
     uint32_t fac[8]; int nf=0; uint32_t t=n;
     while(t>1){uint32_t p=lp[t]; fac[nf++]=p; while(t%p==0)t/=p;}
     int subsets=1<<nf;
     for(int s=0;s<subsets;s++){
       uint32_t d=1; for(int k=0;k<nf;k++)if(s>>k&1)d*=fac[k];
       uint64_t key=((uint64_t)sigma[n]<<32)|d;
       size_t pos=(key*11400714819323198485ull)>>(64-24);
       while(hk[pos]&&hk[pos]!=key)pos=(pos+1)&(HS-1);
       hk[pos]=key; hc[pos]++;
     }
   }
   int64_t hm=0;
   for(size_t pos=0;pos<HS;pos++)if(hk[pos]){
     uint32_t d=(uint32_t)hk[pos];
     hm += (int64_t)mu[d]*(int64_t)hc[pos]*(hc[pos]-1)/2;
   }
   printf("mobius_h=%lld match=%d\n",(long long)hm, hm==(int64_t)h);
   if(hm!=(int64_t)h)return 1;
 }
 return 0;
}
