// Copyright (c) 2026 Keven Crick
// SPDX-License-Identifier: Apache-2.0
// Offline reference for the ideal-readout depolarizing channel. This is NOT
// a runtime decoder: three 24-dimensional signed arrays stay on the host.
#include "shelf.h"
#include <algorithm>
using namespace stripe;
namespace {
using I=__int128_t;
using Z=__uint128_t;
constexpr U N=1u<<24,L=Shelf::capacity;
constexpr I one=I(1)<<98,total=one*N,den=total*4;
static I w[3][N];
static Combined low;
static TwoProbe base;
static RidgeImage ridge;
static ShelfImage shelf;
struct Bid {I value;U key;};
static Bid heap[L];
static U size=0;
bool better(Bid a,Bid b){return a.value!=b.value?a.value>b.value:a.key<b.key;}
void offer(Bid x){
    if(size==L){
        if(!better(x,heap[0]))return;
        std::pop_heap(heap,heap+size,better);size--;
    }
    heap[size++]=x;std::push_heap(heap,heap+size,better);
}
void pack(){
    std::sort(heap,heap+size,[](Bid a,Bid b){return a.key<b.key;});
    shelf.stencil=low.stencil;
    auto& tab=shelf.table;
    memcpy(tab.sector,low.policy.nearest,sizeof tab.sector);
    U j=0;
    for(U i=0;i<1024;i++){
        tab.offsets[i]=H(j);
        while(j<size&&(heap[j].key>>16)==i){tab.suffix[j]=H(heap[j].key);j++;}
    }
    CHK(j==size);tab.offsets[1024]=H(j);
}
U inverse(U x){return rotate(rotate(rotate(x)));}
void build(U bp){
    // bp/10000 is the total nonidentity rate. Fixed numerator errors
    // are <25 before each transform; no rounding in sums/differences.
    CHK(bp>0&&bp<=7500);
    I q[26]{one};
    for(int j=1;j<=25;j++)q[j]=(q[j-1]*(30000-4*bp))/30000;
    U mx[4096]{},mz[4096]{};
    for(U i=0;i<4096;i++){
        for(int j=0;j<12;j++)if((i>>j)&1)mx[i]^=plaquette(j);
        mz[i]=inverse(mx[i]);
    }
    U x0=0x108421u,z0=inverse(x0);
    for(U h=1;h<=3;h++){
        I* r=w[h-1];
        for(U z=0;z<4096;z++){
            U b=mz[z]^((h&2)?z0:0);
            for(U x=0;x<4096;x++){
                U a=mx[x]^((h&1)?x0:0);
                r[(z<<12)|x]=q[std::popcount(a|b)];
            }
        }
        for(U k=1;k<N;k*=2)for(U a=0;a<N;a+=2*k)for(U i=a;i<a+k;i++){
            I v=r[i],u=r[i+k];r[i]=v+u;r[i+k]=v-u;
        }
    }
}
U unit(U s){
    U a=s&4095,b=s>>12;
    return ((base.nearbit[a>>5]>>(a&31))&1)|(((base.nearbit[b>>5]>>(b&31))&1)<<1);
}
I score(U s,U v){
    return ((v&1)?-w[0][s]:w[0][s])+((v&2)?-w[1][s]:w[1][s])+((v==1||v==2)?-w[2][s]:w[2][s]);
}
void show(const char* key,I errors){
    CHK(errors>=0&&errors<=den);
    printf("%s=%016llx%016llx ",key,(unsigned long long)(Z(errors)>>64),(unsigned long long)Z(errors));
}
U winner(U s,U v,I& best){
    U j=0;best=score(s,v);
    for(U t=1;t<4;t++){
        I u=score(s,v^t);
        if(u>best){best=u;j=t;}
    }
    return j;
}
void select(){
    for(U s=0;s<N;s++){
        if(canonical(s).index!=s)continue;
        U v=unit(s);I opt;U d=winner(s,v,opt);
        if(!d)continue;
        U copies=turn(s)==s?1:turn(turn(s))==s?2:4;
        offer({(opt-score(s,v))*copies,(s<<2)|d});
    }
    CHK(size==L);
    std::sort(heap,heap+size,better);
    I benefit=0;
    for(U j=0;j<size;j++){
        benefit+=heap[j].value;
        if(j==469||j==16091||j+1==L){
            printf("budget=%u ",j+1);show("gain",benefit);puts("");
        }
    }
    pack();
    // A direct check for the whole weight-two guarantee: the resulting
    // logical choice must equal the unit policy on every such syndrome.
    U single[76]{};
    for(U i=0;i<25;i++){
        U x=syndrome(1u<<i),z=syndrome(rotate(1u<<i))<<12;
        single[3*i]=x;single[3*i+1]=z;single[3*i+2]=x^z;
    }
    for(U a:single)for(U b:single)CHK(!shelf.table.patch(a^b));
    printf("keys=%u image=%zu t2=PASS\n",size,sizeof shelf);
}
void risk(U bp){
    build(bp);
    if(bp==100)select();
    I est[5]{};U changed=0;I gain=0;
    for(U s=0;s<N;s++){
        U v=unit(s);I opt;winner(s,v,opt);
        U p=low.policy.patch(s),r=ridge.table.patch(s),f=shelf.table.patch(s);
        est[0]+=score(s,v);est[1]+=score(s,v^p);est[2]+=score(s,v^r);
        est[3]+=score(s,v^f);est[4]+=opt;changed+=f!=0;
        if(bp==100){
            Fold z=canonical(s);
            if(z.index!=s){
                U h=unit(z.index);
                for(U j=0;j<4;j++)CHK(score(z.index,h^j)==score(s,v^(z.odd?exchange(j):j)));
            }
            if(f)CHK(score(s,v^f)==opt);
        }
    }
    if(bp==100){
        for(U j=0;j<size;j++)gain+=heap[j].value;
        CHK(est[3]-est[0]==gain);
    }
    printf("bp=%u matched=%u ",bp,changed);
    const char* keys[]={"sector","paired","ridge","shelf","optimal"};
    for(U i=0;i<5;i++){CHK(est[i]<=est[4]);show(keys[i],3*total-est[i]);}
    puts("");
}
void load(const char* name,void *p,size_t n,void *extra=nullptr,size_t m=0){
    FILE* f=fopen(name,"rb");CHK(f);CHK(fread(p,n,1,f)==1);
    if(m)CHK(fread(extra,m,1,f)==1);
    CHK(fgetc(f)==EOF&&!ferror(f));CHK(fclose(f)==0);
}
}
int main(int argc,char** argv){
    CHK(argc==4);
    setvbuf(stdout,nullptr,_IOLBF,0);
    load(argv[1],&low,sizeof low,&base,sizeof base);load(argv[2],&ridge,sizeof ridge);
    printf("transform_bytes=%zu power=98 sites=25\n",sizeof w);
    // One policy trained analytically at p=1%, then frozen.
    for(U bp:{100u,1u,10u})risk(bp);
    FILE* g=fopen(argv[3],"wbx");CHK(g);
    CHK(fwrite(&shelf,sizeof shelf,1,g)==1);CHK(fclose(g)==0);
    puts("optimal_envelope=PASS");
}
