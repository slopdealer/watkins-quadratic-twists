/* Weighted square sums for weight two, squarefree conductor, one thread.
   B(k) = sum_{l*l|k} l^2 a(k/(l*l))^2 is multiplicative.
   Input is one pair (prime, trace) for every prime through B.
   Output: intervals [first,last], exact missing mass upper bound, scaling
   exponent, dyadic denominator, and 12 lower moments. Read degree_sum.py.
   Extra arguments select the primitive convolution: N is then the radical,
   P and R the products of the additive primes with signs +1 and -1.
   No floating point arithmetic or external elliptic-curve data here. */
#ifdef NO_STDIO
int printf(const char*,...);
int scanf(const char*,...);
int atoi(const char*);
void *calloc(__SIZE_TYPE__,__SIZE_TYPE__);
#else
#include <stdlib.h>
#include <stdio.h>
#endif

typedef unsigned long long u64;
typedef long long i64;
enum { LIM=262144, ORD=12, UNSET=-32768 };
static int rem[LIM], primes[8192];
static u64 coeff[LIM];
static const u64 cap = 0x7fffffffffffffffULL;

int main(int argc,char **argv) {
    if(argc!=5 && argc!=7) return 1;
    const int prim=argc==7,P=prim?atoi(argv[5]):1,R=prim?atoi(argv[6]):1;
    const int B=atoi(argv[1]), M=atoi(argv[2]), N=atoi(argv[3]), D=atoi(argv[4]);
    if(B<32||M<1||M>16000000||B>16000000||(i64)B*B<=M||
       N<1||N>16000000||D<64||D>1000000)return 2;
    if(prim && (B<N||P<1||R<1||N%P||N%R))return 14;
    short *a=calloc((unsigned)B+1,sizeof(short));
    if(!a)return 3;
    for(int i=2;i<=B;i++)a[i]=UNSET;
    int prev=1,q,t,npr=0;
    while(scanf("%d%d",&q,&t)==2){
        if(q<=prev||q>B||t< -8000||t>8000||t*t>4*q)return 4;
        if(N%q==0 && t*t!=((P%q==0||R%q==0)?0:1))return 5;
        a[q]=(short)t;
        prev=q;
    }
    /* Verify the complete list of prime indices; do not overwrite a trace. */
    for(int p=2;p<=B;p++){
        if(a[p]==UNSET)return 6;
        if(a[p]==UNSET+1)continue;
        if((i64)p*p<=M){
            if(npr==8192)return 7;
            primes[npr++]=p;
        }
        if((i64)p*p<=B)for(int r=p*p;r<=B;r+=p){
            if(a[r]>UNSET+1)return 8;
            a[r]=UNSET+1;
        }
    }
    for(int first=1;first<=M;){
        int last=first+(first-1)/D;
        if(last>M)last=M;
        int len=last-first+1;
        if(len>LIM)return 9;
        for(int i=0;i<len;i++){rem[i]=first+i;coeff[i]=1;}
        for(int j=0;j<npr;j++){
            int p=primes[j], good=(N%p)!=0;
            for(int i=(p-first%p)%p;i<len;i+=p){
                int r=rem[i]/p;
                if(!good && prim){
                    int power=p,k=1;
                    u64 geom=p+1;
                    while(r%p==0){
                        r/=p;power*=p;k++;
                        geom+=power;
                    }
                    rem[i]=r;
                    coeff[i]*=P%p==0?(u64)(k+1)*power:
                             R%p==0?(k%2?0:power):geom;
                    continue;
                }
                i64 x=1,y=a[p];
                u64 f=1,g=(u64)(y*y);
                while(r%p==0){
                    r/=p;
                    i64 z=a[p]*y-(good?p*x:0);
                    if(z>2LL*M||z< -2LL*M)return 10;
                    u64 h=(u64)(z*z)+(u64)p*p*f;
                    x=y;y=z;f=g;g=h;
                }
                rem[i]=r;
                coeff[i]*=g;
            }
        }
        u64 mass=0,miss=0;
        for(int i=0;i<len;i++){
            int n=first+i;
            q=rem[i];
            u64 b=coeff[i];
            int unknown=(q>B && N%q!=0);
            if(unknown) b*=4ULL*q;
            else if(prim && q>1 && N%q==0){
                b*=P%q==0?2*q:R%q==0?0:q+1;
            }
            else if(q>1 && q<=B){
                if(a[q]<=UNSET+1)return 11;
                b*=(u64)(a[q]*a[q]);
            }
            if(b>8ULL*n*n||cap-b<mass||cap-b<miss)return 12;
            if(unknown){miss+=b;coeff[i]=0;}
            else{mass+=b;coeff[i]=b;}
        }
        int shift=0, r=0;
        while(shift<34 && mass<=(cap>>(shift+1)))shift++;
        while((1<<r)<len)r++;
        u64 W=1ULL<<r, sums[ORD]={0};
        for(int i=0;i<len;i++){
            u64 x=coeff[i]<<shift, b=(u64)(len-1-i);
            if(x==0)continue;
            for(int j=0;j<ORD;j++){
                sums[j]+=x;
                /* floor(x*b/W) without overflowing x*b. */
                x=(x>>r)*b+(((x&(W-1))*b)>>r);
            }
        }
        if(sums[0]!=(mass<<shift))return 13;
        printf("%d %d %llu %d %llu",first,last,miss,shift,W);
        for(int j=0;j<ORD;j++)printf(" %llu",sums[j]);
        printf("\n");
        first=last+1;
    }
    return 0;
}
