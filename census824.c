// Exact census for Erdos #824: h(x)=#{1<=a<b<x, gcd(a,b)=1, sigma(a)=sigma(b)}
// and h'(x)=#{a<b<=x, a,b squarefree, sigma(a)=sigma(b)} (no coprime condition).
// Usage: census824 X   (computes for x = 10,100,...,X if X is a power of 10,
// otherwise just x=X; in both cases also prints the full table up to X)
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

static uint32_t *sigma_;
static uint8_t *sqfree;
static uint64_t *pairs; // key = sigma<<32 | n
static uint64_t *tmp;

static int cmp_u64(const void *a, const void *b){
    uint64_t x=*(const uint64_t*)a, y=*(const uint64_t*)b;
    return (x>y)-(x<y);
}
static uint32_t ugcd(uint32_t a, uint32_t b){ while(b){ uint32_t t=a%b; a=b; b=t;} return a; }

// radix sort pairs[0..n) by full 64-bit key, 4 passes of 16 bits
static void radix_sort(uint64_t n){
    static uint64_t cnt[65536];
    uint64_t *src=pairs, *dst=tmp;
    for(int pass=0; pass<4; pass++){
        memset(cnt,0,sizeof cnt);
        int sh=pass*16;
        for(uint64_t i=0;i<n;i++) cnt[(src[i]>>sh)&0xFFFF]++;
        uint64_t s=0;
        for(int i=0;i<65536;i++){ uint64_t c=cnt[i]; cnt[i]=s; s+=c; }
        for(uint64_t i=0;i<n;i++){ uint64_t v=src[i]; dst[cnt[(v>>sh)&0xFFFF]++]=v; }
        uint64_t *t=src; src=dst; dst=t;
    }
    if(src!=pairs) memcpy(pairs,src,n*sizeof(uint64_t));
}

int main(int argc,char**argv){
    if(argc<2){ fprintf(stderr,"usage: census824 X\n"); return 1; }
    uint32_t X=(uint32_t)strtoul(argv[1],NULL,10);
    sigma_=calloc((size_t)X+1,sizeof(uint32_t));
    sqfree=malloc((size_t)X+1);
    if(!sigma_||!sqfree){ fprintf(stderr,"oom\n"); return 1; }
    memset(sqfree,1,(size_t)X+1);
    // additive divisor sieve: sigma(m) += d for d|m
    for(uint32_t d=1; d<=X; d++)
        for(uint32_t m=d; m<=X; m+=d) sigma_[m]+=d;
    // squarefree sieve: mark multiples of p^2
    for(uint32_t p=2; (uint64_t)p*p<=X; p++){
        // p prime iff sigma(p)==p+1
        if(sigma_[p]!=p+1) continue;
        uint32_t q=p*p;
        for(uint32_t m=q; m<=X; m+=q) sqfree[m]=0;
    }
    pairs=malloc((size_t)X*sizeof(uint64_t));
    tmp=malloc((size_t)X*sizeof(uint64_t));
    if(!pairs||!tmp){ fprintf(stderr,"oom\n"); return 1; }
    for(uint32_t n=1;n<=X;n++) pairs[n-1]=((uint64_t)sigma_[n]<<32)|n;
    radix_sort(X);
    // sanity: sorted
    for(uint32_t i=1;i<X;i++) if(pairs[i]<pairs[i-1]){ fprintf(stderr,"sort fail\n"); return 1; }

    // thresholds: powers of 10 up to X, plus X itself
    uint32_t thr[16]; int nthr=0;
    for(uint64_t t=10;t<=X;t*=10) thr[nthr++]=(uint32_t)t;
    if(nthr==0||thr[nthr-1]!=X) thr[nthr++]=X;

    // For each threshold we need group counts restricted to n<thr (h) and
    // squarefree n<=thr (h').  Groups are contiguous in sorted order with
    // n ascending inside a group, so a single pass per threshold over all
    // groups works; total pair enumeration is dominated by largest thr.
    printf("x h(x) E(x) h_sf(x) E_sf_le(x) maxfibre\n");
    for(int ti=0; ti<nthr; ti++){
        uint32_t x=thr[ti];
        uint64_t h=0,E=0,hsf=0,Esf=0; uint32_t maxfib=0;
        uint32_t i=0;
        while(i<X){
            uint32_t j=i;
            uint32_t sig=(uint32_t)(pairs[i]>>32);
            while(j<X && (uint32_t)(pairs[j]>>32)==sig) j++;
            // group pairs[i..j), n ascending
            uint32_t c=0, csf=0;
            for(uint32_t a=i;a<j;a++){
                uint32_t na=(uint32_t)pairs[a];
                if(na<x) c++;
                if(na<=x && sqfree[na]) csf++;
            }
            if(c>maxfib) maxfib=c;
            E += (uint64_t)c*(c-1)/2;
            Esf += (uint64_t)csf*(csf-1)/2;
            // coprime pairs (strict n<x) and squarefree coprime pairs
            for(uint32_t a=i;a<j;a++){
                uint32_t na=(uint32_t)pairs[a];
                if(na>=x) break;
                for(uint32_t b=a+1;b<j;b++){
                    uint32_t nb=(uint32_t)pairs[b];
                    if(nb>=x) break;
                    if(ugcd(na,nb)==1){
                        h++;
                        if(sqfree[na]&&sqfree[nb]) hsf++;
                    }
                }
            }
            i=j;
        }
        printf("%u %llu %llu %llu %llu %u\n",x,
            (unsigned long long)h,(unsigned long long)E,
            (unsigned long long)hsf,(unsigned long long)Esf,maxfib);
        fflush(stdout);
    }
    (void)cmp_u64;
    return 0;
}
