// Copyright (c) 2026 Keven Crick
// SPDX-License-Identifier: Apache-2.0
#include "stencil.cuh"
constexpr int arms=5;
static const char *tag[arms]={"swar","lut","bitstripe","minweight","omma"};
static H gold[symbols];
static Policies choice;

__global__ void swar(const U* __restrict__ in,U* __restrict__ out,U n) {
    U i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<n) out[i]=bits(in[i]);
}
__global__ void lookup(const U* __restrict__ in,U* __restrict__ out,U n,const H* __restrict__ tab) {
    U i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<n) out[i]=lut(in[i],tab);
}
__global__ void compressed(const U* __restrict__ in,U* __restrict__ out,U n,const U* __restrict__ tab) {
    U i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<n) out[i]=voted(in[i],tab);
}
template<int arm>
__global__ void classical5(const U* __restrict__ in,U* __restrict__ out,U n,
                           const H* __restrict__ tab,const U* __restrict__ table) {
    U i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=n)return;
    U l=mid(in,i,n),r=l^in[4*n+i];
    if constexpr(arm==0) out[i]=bits(l)^bits(r);
    if constexpr(arm==1) out[i]=lut(l,tab)^lut(r,tab);
    if constexpr(arm==2) out[i]=voted(l,table)^voted(r,table);
}
struct Set {
    Buffer<U> x,out;
    Buffer<Image> w;
    Buffer<H> tab;
    Buffer<U> slim,minimal;
    Buffer<uint4> trash;
    Image h;
    Set(U n):x(5*n),out(n),w(1),tab(symbols),slim(128),minimal(128),trash(wash/16){
        compile(h);w.put(&h,1);tab.put(gold,symbols);
        slim.put(choice.majorityBits,128);minimal.put(choice.nearestBits,128);
        CK(cudaMemset(trash.p,0,wash));
    }
    void five(int arm,U n,cudaStream_t q){
        U b=(n+127)/128;
        if(!arm) classical5<0><<<b,128,0,q>>>(x.p,out.p,n,nullptr,nullptr);
        else if(arm==1) classical5<1><<<b,128,0,q>>>(x.p,out.p,n,tab.p,nullptr);
        else if(arm<=3) classical5<2><<<b,128,0,q>>>(x.p,out.p,n,nullptr,arm==2?slim.p:minimal.p);
        else stripe16<true><<<(n+31)/32,128,0,q>>>(x.p,out.p,n,w.p,nullptr);
        CK(cudaGetLastError());
    }
    void run(int arm,U n,cudaStream_t q,U* raw=nullptr){
        if(!arm) swar<<<(n+127)/128,128,0,q>>>(x.p,out.p,n);
        else if(arm==1) lookup<<<(n+127)/128,128,0,q>>>(x.p,out.p,n,tab.p);
        else if(arm<=3) compressed<<<(n+127)/128,128,0,q>>>(x.p,out.p,n,arm==2?slim.p:minimal.p);
        else stripe16<false><<<(n+63)/64,128,0,q>>>(x.p,out.p,n,w.p,raw);
        CK(cudaGetLastError());
    }
};
static U count3(U s,int prefix){
    U r=0;
    for(int b=0;b<3;b++){
        U k=0;
        for(int j=0;j<=prefix;j++)k+=(s>>(4*b+j))&1u;
        r+=k<<(3*b);
    }
    return r;
}
constexpr U suite=1u<<16;
static U xh[5*suite],yh[suite],dots[8*suite];
static inline U expected(int a,U x) {
    return a==3?voted(x,choice.nearestBits):lut(x,gold);
}
static void verify(Set& dev){
    Buffer<U> raw(8*suite);
    // Check all four accumulator positions for every sector syndrome.
    // Every column sees all 4096 pairs (i, deterministic permutation of i).
    for(U i=0;i<suite;i++){
        U h=i>>4;xh[i]=h|(((h*229+7)&4095u)<<16);
    }
    dev.x.put(xh,suite);dev.run(4,suite,0,raw.p);raw.get(dots,8*suite);
    U hi=0;
    for(U k=0;k<suite*8;k++){
        U g=(k%64)/8,i=k/128*16+k%8+8*((k/64)&1);
        U expected=count3(xh[i]>>(16*(g&1)),int(g/2));
        hi=expected>hi?expected:hi;
        float f=float(expected);U rawf;memcpy(&rawf,&f,4);
        if(dots[k]!=rawf) fprintf(stderr,"k=%u shot=%u expected=%08x got=%08x\n",k,i,rawf,dots[k]);
        CHK(dots[k]==rawf);
    }
    CHK(hi==292);
    printf("exact_f32_outputs=%u peak=%u mismatch=0\n",8*suite,hi);
    for(int j=0;j<4;j++){
        Image z=dev.h;
        if(!j)z.a[0]^=2;
        if(j==1)z.sa^=8;
        if(j==2){U v=z.a[0];z.a[0]=z.a[8];z.a[8]=v;}
        dev.w.put(&z,1);dev.run(4,suite,0);dev.out.get(yh,suite);
        U mm=0;for(U i=0;i<suite;i++)mm+=yh[i]!=lut(xh[i],gold);
        printf("control=%s changed=%u\n",j==0?"weight_byte":j==1?"scale_byte":j==2?"row_swap":"restore",mm);
        CHK((mm>0)==(j<3));
    }
    // Bounded batches: all 2^24 input pairs across the full datapath.
    for(U start=0;start<(1u<<24);start+=suite){
        for(U i=0;i<suite;i++)xh[i]=data(start+i);
        dev.x.put(xh,suite);
        for(int a=0;a<arms;a++){
            CK(cudaMemset(dev.out.p,255,4*suite));
            dev.run(a,suite,0);dev.out.get(yh,suite);
            for(U i=0;i<suite;i++)CHK(yh[i]==expected(a,xh[i]));
        }
    }
    puts("syndrome_pairs=16777216 swar=PASS lut=PASS bitstripe=PASS minweight=PASS stripe16=PASS");
}

static U correct(int arm,int rounds,U i,U n) {
    if(rounds==1)return expected(arm,xh[i]);
    U l=0;
    for(int sector=0;sector<=16;sector+=16){
        auto read=[&](U t){return (xh[t*n+i]>>sector)&4095;};
        for(int t=0;t<2;t++){
            if(read(t)==read(t+1) && read(t+1)==read(t+2)){
                l|=(read(t+1)<<sector);break;
            }
        }
    }
    return expected(arm,l)^expected(arm,l^xh[4*n+i]);
}
static void sample(Set& dev,U n,cudaStream_t stream,int rounds=1) {
    cudaGraphExec_t exec[arms]{};
    cudaEvent_t begin,end;
    CK(cudaEventCreate(&begin));CK(cudaEventCreate(&end));
    for(U i=0;i<n;i++)xh[i]=data(scramble(i+(n==1)));
    if(rounds==5){
        for(U i=0;i<n;i++){
            for(U t=1;t<5;t++)xh[n*t+i]=data(scramble(t*69061+i));
            if(i%4==0)xh[n+i]=xh[2*n+i]=xh[i];
            if(i%4==1)xh[3*n+i]=xh[2*n+i]=xh[n+i];
            if(i%4==2){
                for(U t=1;t<3;t++)xh[n*t+i]=(xh[n*t+i]&0x0fff0000u)|(xh[i]&4095);
            }
        }
    }
    dev.x.put(xh,rounds*n);
    CK(cudaStreamSynchronize(nullptr)); // finish fixture upload before nonblocking capture
    for(int a=0;a<arms;a++){
        cudaGraph_t gr{};
        CK(cudaStreamBeginCapture(stream,cudaStreamCaptureModeThreadLocal));
        if(rounds==5)dev.five(a,n,stream);else dev.run(a,n,stream);
        CK(cudaStreamEndCapture(stream,&gr));
        CK(cudaGraphInstantiate(&exec[a],gr,0));CK(cudaGraphDestroy(gr));
        CK(cudaMemsetAsync(dev.out.p,255,suite*4,stream));
        CK(cudaGraphLaunch(exec[a],stream));CK(cudaStreamSynchronize(stream));
        dev.out.get(yh,suite);
        for(U i=0;i<suite;i++)CHK(yh[i]==(i<n?correct(a,rounds,i,n):~0u));
    }
    Series evt[arms]{},wall[arms]{},ratio[3]{};
    for(int j=0;j<reps;j++){
        double elapsed[arms]={},host[arms]={};
        for(int r=0;r<arms;r++){
            int a=(j/2+((j&1)?arms-1-r:r))%arms;
            pressure<<<wash/16/256,256,0,stream>>>(dev.trash.p);
            CK(cudaGetLastError());CK(cudaStreamSynchronize(stream));
            CK(cudaEventRecord(begin,stream));
            uint64_t t=stamp();
            CK(cudaGraphLaunch(exec[a],stream));
            CK(cudaEventRecord(end,stream));CK(cudaEventSynchronize(end));
            host[a]=double(stamp()-t)*.001;
            float ms=0;CK(cudaEventElapsedTime(&ms,begin,end));
            elapsed[a]=1000.0*ms;
            evt[a].add(elapsed[a]);wall[a].add(host[a]);
            printf("sample rounds=%d B=%u rep=%d order=%d arm=%s event_us=%.6f submit_sync_us=%.6f\n",
                   rounds,n,j,r,tag[a],elapsed[a],host[a]);
        }
        for(int a=0;a<3;a++)ratio[a].add(elapsed[a]/elapsed[4]);
    }
    for(int a=0;a<arms;a++){
        printf("timing rounds=%d B=%u arm=%s n=%d event_mean_us=%.6f event_med_us=%.6f event_p99_us=%.6f event_Mshots_s=%.6f host_mean_us=%.6f host_med_us=%.6f host_p99_us=%.6f\n",
               rounds,n,tag[a],reps,evt[a].avg(),evt[a].med(),evt[a].p99(),n/evt[a].avg(),wall[a].avg(),wall[a].med(),wall[a].p99());
        if(a<3)printf("omma_vs=%s rounds=%d B=%u ratio_of_medians=%.6f median_of_ratios=%.6f\n",
                      tag[a],rounds,n,evt[a].med()/evt[4].med(),ratio[a].med());
        CK(cudaGraphExecDestroy(exec[a]));
    }
    CK(cudaEventDestroy(begin));CK(cudaEventDestroy(end));
}
int main(){
    int id,count=0;
    if(cudaGetDeviceCount(&count)!=cudaSuccess || !count)return 77;
    cudaDeviceProp p{};CK(cudaGetDevice(&id));CK(cudaGetDeviceProperties(&p,id));
    if(p.major!=12 || p.minor>1)return 77;
    printf("arch=sm_12%da L2=%d cold_pressure=%u graph_launches_per_sample=1 reps=%d weight_bytes=%zu lut_bytes=%zu\n",
           p.minor,p.l2CacheSize,wash,reps,sizeof(Image),sizeof(gold));
    CHK(U(p.l2CacheSize)<wash);
    init(gold);choice.make();
    Set dev(suite);
    verify(dev);
    cudaStream_t stream;CK(cudaStreamCreateWithFlags(&stream,cudaStreamNonBlocking));
    for(U n=1;n<=suite;n*=2)sample(dev,n,stream);
    sample(dev,33,stream);sample(dev,suite-1,stream);
    for(U n=1;n<=suite;n*=2)sample(dev,n,stream,5);
    sample(dev,33,stream,5);sample(dev,suite-1,stream,5);
    CK(cudaStreamDestroy(stream));
    puts("stripe_gpu=PASS");
}
