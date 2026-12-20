// Copyright (c) 2026 Keven Crick
// SPDX-License-Identifier: Apache-2.0
#include "stencil.cuh"
#include "ridge.h"

namespace {
constexpr U span=65536, variants=6, runs=24;
constexpr const char* which[]={"compact","compact_dot","probe","probe_dot","ridge","ridge_dot"};
constexpr const char* scene[]={"uniform","p01","changed"};
constexpr U affected=1852;
static U input[span],golden[span],got[span],active[affected],exact4[span];
static RidgeImage higher;
static Combined small;
static TwoProbe probe;
template<typename T>
__global__ void scalar(const U* __restrict__ x,U* __restrict__ out,U n,
                       const T* __restrict__ tab){
    U i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<n){U s=x[i];out[i]=tab->apply(s,bits(s));}
}
struct Device {
    Buffer<U> x,y;
    Buffer<Image> w;
    Buffer<Joint> j;
    Buffer<TwoProbe> h;
    Buffer<Ridge> r;
    Buffer<uint4> trash;
    Device():x(span),y(span),w(1),j(1),h(1),r(1),trash(wash/16){
        w.put(&small.stencil,1);j.put(&small.policy,1);h.put(&probe,1);r.put(&higher.table,1);
        CK(cudaMemset(trash.p,0,wash));
    }
    template<typename T> void run(U a,U n,cudaStream_t q,T* policy){
        if(a&1)stripe16<false,T><<<(n+63)/64,128,0,q>>>(x.p,y.p,n,w.p,nullptr,policy);
        else scalar<T><<<(n+127)/128,128,0,q>>>(x.p,y.p,n,policy);
    }
    void run(U a,U n,cudaStream_t q){
        if(a<2)run(a,n,q,j.p);
        else if(a<4)run(a,n,q,h.p);
        else run(a,n,q,r.p);
        CK(cudaGetLastError());
    }
};
void verify(Device& d){
    U num=0,mod=0;
    for(U b=0;b<(1u<<24);b+=span){
        for(U i=0;i<span;i++){
            U s=data(i+b);
            input[i]=s;
            golden[i]=probe.apply(s,bits(s));exact4[i]=higher.table.apply(s,bits(s));
            mod+=golden[i]!=exact4[i];
            if(golden[i]!=voted(s,probe.nearbit)){
                CHK(num<affected);
                active[num++]=s;
            }
        }
        d.x.put(input,span);
        for(U a=0;a<variants;a++){
            CK(cudaMemset(d.y.p,255,4*span));
            d.run(a,span,0);
            d.y.get(got,span);
            CHK(memcmp(a<4?golden:exact4,got,sizeof(got))==0);
        }
    }
    CHK(num==affected&&mod==62448);
    printf("paired_vectors=16777216 changed=%u extra=%u mm=0 arms=%u\n",num,mod,variants);
    for(U i=0;i<span;i++){
        U s=i<affected?active[i]:data(scramble(i));
        input[i]=s;golden[i]=probe.apply(s,bits(s));exact4[i]=higher.table.apply(s,bits(s));
    }
    d.x.put(input,span);
    for(U k=0;k<5;k++){
        Combined v=small;
        if(!k)v.stencil.a[0]^=2;
        if(k==1)v.stencil.sa^=8;
        if(k==2)v.policy.low[0]^=1;
        if(k==3){U a=v.stencil.a[0];v.stencil.a[0]=v.stencil.a[8];v.stencil.a[8]=a;}
        d.w.put(&v.stencil,1);d.j.put(&v.policy,1);
        d.run(1,span,0);d.y.get(got,span);
        U mm=0;
        for(U i=0;i<span;i++)mm+=got[i]!=golden[i];
        printf("control=%s mismatch=%u\n",k==0?"weight":k==1?"scale":k==2?"patch":k==3?"swap":"restore",mm);
        CHK((mm>0)==(k<4));
        if(k!=2){
            d.run(5,span,0);d.y.get(got,span);
            U errors=0;
            for(U i=0;i<span;i++)errors+=got[i]!=exact4[i];
            CHK((errors>0)==(k<4));
        }
    }
}
// Independent-site depolarizing fixture, p ~= .01 (integer bins).
// This is a timing distribution, not how logical error rates are obtained.
U noisy(U sample){
    U x=0,z=0;
    for(U i=0;i<25;i++){
        uint64_t r=scramble(sample*25+i+0x10215a);
        U pauli=U((300*r)>>32);
        if(pauli<3){x|=U(pauli!=1)<<i;z|=U(pauli!=0)<<i;}
    }
    return syndrome(x)|(syndrome(rotate(z))<<16);
}
void sample(Device& d,cudaStream_t q,U n,U scenario){
    for(U i=0;i<n;i++){
        U s=scenario==2?active[i%affected]:scenario==1?noisy(i):data(scramble(i+7));
        input[i]=s;golden[i]=probe.apply(s,bits(s));exact4[i]=higher.table.apply(s,bits(s));
    }
    d.x.put(input,n);CK(cudaStreamSynchronize(nullptr));
    cudaGraphExec_t exec[variants]{};
    cudaEvent_t start,stop;
    CK(cudaEventCreate(&start));CK(cudaEventCreate(&stop));
    for(U a=0;a<variants;a++){
        cudaGraph_t graph{};
        CK(cudaStreamBeginCapture(q,cudaStreamCaptureModeThreadLocal));
        d.run(a,n,q);
        CK(cudaStreamEndCapture(q,&graph));CK(cudaGraphInstantiate(&exec[a],graph,0));
        CK(cudaGraphDestroy(graph));
        CK(cudaMemsetAsync(d.y.p,255,sizeof(got),q));
        CK(cudaGraphLaunch(exec[a],q));CK(cudaStreamSynchronize(q));
        d.y.get(got,span);
        for(U i=0;i<span;i++)CHK(got[i]==(i<n?(a<4?golden[i]:exact4[i]):~0u));
    }
    Series events[variants]{},host[variants]{},ratios[variants/2]{};
    for(U b=0;b<runs;b++){
        double us[variants]{};
        for(U i=0;i<variants;i++){
            U k=(b/2+((b&1)?variants-1-i:i))%variants;
            pressure<<<wash/16/256,256,0,q>>>(d.trash.p);
            CK(cudaGetLastError());CK(cudaStreamSynchronize(q));
            CK(cudaEventRecord(start,q));uint64_t t=stamp();
            CK(cudaGraphLaunch(exec[k],q));
            CK(cudaEventRecord(stop,q));CK(cudaEventSynchronize(stop));
            double elapsed=double(stamp()-t)*.001;
            float ms=0;CK(cudaEventElapsedTime(&ms,start,stop));
            us[k]=1000.*ms;
            events[k].add(us[k]);host[k].add(elapsed);
            printf("sample %s %u %u %u %s %.6f %.6f\n",scene[scenario],n,b,i,which[k],us[k],elapsed);
        }
        for(U k=0;k<variants/2;k++)ratios[k].add(us[2*k]/us[2*k+1]);
    }
    for(U k=0;k<variants;k++){
        auto& e=events[k];auto& w=host[k];
        printf("timing %s %u %s %.6f %.6f %.6f %.6f %.6f %.6f %.6f\n",scene[scenario],n,
            which[k],e.avg(),e.med(),e.p99(),n/e.avg(),w.avg(),w.med(),w.p99());
        if(k&1)printf("ratio %s %u %s %.6f %.6f\n",scene[scenario],n,which[k],events[k-1].med()/e.med(),ratios[k/2].med());
        CK(cudaGraphExecDestroy(exec[k]));
    }
    CK(cudaEventDestroy(stop));CK(cudaEventDestroy(start));
}
}
int main(int argc,char** argv){
    CHK(argc==3);
    FILE* img=fopen(argv[1],"rb");CHK(img);
    CHK(fread(&small,sizeof(small),1,img)==1&&fread(&probe,sizeof(probe),1,img)==1);
    CHK(fgetc(img)==EOF&&!ferror(img));CHK(fclose(img)==0);
    img=fopen(argv[2],"rb");CHK(img);
    CHK(fread(&higher,sizeof(higher),1,img)==1);CHK(fgetc(img)==EOF&&!ferror(img));CHK(fclose(img)==0);
    CHK(memcmp(&small.stencil,&higher.stencil,sizeof(Image))==0);
    int id=0,count=0;
    if(cudaGetDeviceCount(&count)!=cudaSuccess || !count)return 77;
    cudaDeviceProp p{};CK(cudaGetDevice(&id));CK(cudaGetDeviceProperties(&p,id));
    if(p.major!=12||p.minor>1)return 77;
    CHK(U(p.l2CacheSize)<wash);
    printf("arch=sm_12%da L2=%d pressure=%u reps=%u compact=%zu probe=%zu ridge=%zu stencil=%zu\n",
         p.minor,p.l2CacheSize,wash,runs,sizeof(Joint),sizeof(TwoProbe),sizeof(Ridge),sizeof(Image));
    Device d;verify(d);
    cudaStream_t stream;CK(cudaStreamCreateWithFlags(&stream,cudaStreamNonBlocking));
    for(U s=0;s<3;s++)for(U n=1;n<=span;n=n==1?64:n==64?4096:n*16)sample(d,stream,n,s);
    CK(cudaStreamDestroy(stream));
    puts("paired_gpu=PASS");
}
