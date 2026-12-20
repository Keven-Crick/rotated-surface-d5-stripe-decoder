// Copyright (c) 2026 Keven Crick
// SPDX-License-Identifier: Apache-2.0
// An ALU companion, NOT an additional tensor implementation. One 60-bit
// detector history -> one predicted logical bit and one matching-request bit.
#include <cuda_runtime.h>
#include <time.h>
#include <initializer_list>
#include "clock.h"

using namespace seam5;
using Wide=uint64_t;
static constexpr U Batch=65536, Pressure=96u<<20;
static Router image;
static ImageBuilder buildRules;
static Compiler compiler;
static Wide host[Batch];
static B gold[Batch],ret[Batch];
static U rng=0x12345678;
static U random32(){rng^=rng<<13;rng^=rng>>17;rng^=rng<<5;return rng;}
static void make(U rate,U n) {
    Wide f[173];
    for(U t=0;t<5;t++)for(U a=0;a<25;a++)f[t*25+a]=Wide(syndrome(1u<<a))<<(12*t);
    for(U i=0;i<48;i++)f[125+i]=Wide(4097)<<i;
    U thresh=U((Wide(rate)<<32)/10000);
    for(U j=0;j<n;j++){
        Wide x=0;
        for(U i=0;i<173;i++)if(random32()<thresh)x^=f[i];
        host[j]=x;
    }
}
static U predict(U n){
    U cnt=0;
    for(U i=0;i<n;i++){
        U a[5];
        for(U j=0;j<5;j++)a[j]=(host[i]>>(12*j))&4095;
        U p=solve<true>(image,a);
        gold[i]=B(p);cnt+=p>>1;
    }
    return cnt;
}
__global__ void classify(const Wide* __restrict__ in,B* __restrict__ out,
                         const Router* __restrict__ cfg,U n){
    U i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=n)return;
    Wide e=in[i];
    if(!e){out[i]=0;return;}
    U a[5];
#pragma unroll
    for(int j=0;j<5;j++)a[j]=(e>>(12*j))&4095;
    out[i]=B(solve<true>(*cfg,a));
}
__global__ void rinse(uint4* p){
    U i=blockIdx.x*blockDim.x+threadIdx.x;
    uint4 x=p[i];
    p[i]=make_uint4(x.z+1+i,x.w+3,x.x+5,x.y+7);
}
#define CU(E) do{cudaError_t err=(E);if(err!=cudaSuccess){fprintf(stderr,"%d %s\n",__LINE__,cudaGetErrorString(err));exit(2);}}while(0)
static Wide tick(){
    timespec t{};
    CHK(!clock_gettime(CLOCK_MONOTONIC_RAW,&t));
    return Wide(t.tv_sec)*1000000000+t.tv_nsec;
}
int main(int argc,char** argv){
    CHK(argc==2);
    int id;
    CU(cudaGetDevice(&id));
    cudaDeviceProp info{};
    CU(cudaGetDeviceProperties(&info,id));
    CHK(info.major==12&&info.minor<=1&&info.l2CacheSize<int(Pressure));
    Wide* x;B* y;Router* ro;uint4* wash;
    cudaEvent_t a,b;
    cudaStream_t s;
    CU(cudaMalloc(&x,sizeof host));
    CU(cudaMalloc(&y,Batch));
    CU(cudaMalloc(&ro,sizeof image));
    CU(cudaMalloc(&wash,Pressure));
    CU(cudaEventCreate(&a));CU(cudaEventCreate(&b));
    CU(cudaStreamCreateWithFlags(&s,cudaStreamNonBlocking));
    CU(cudaMemsetAsync(wash,0,Pressure,s));
    image.build(buildRules);compiler.read(argv[1]);compiler.emit(image);
    CU(cudaMemcpyAsync(ro,&image,sizeof image,cudaMemcpyHostToDevice,s));
    printf("router=ALU sm=12%d static=%zu L2=%d pressure=%u\n",info.minor,sizeof image,info.l2CacheSize,Pressure);
    for(U n:{1u,256u,Batch}){
        cudaGraphExec_t graph;
        cudaGraph_t spec;
        CU(cudaStreamBeginCapture(s,cudaStreamCaptureModeThreadLocal));
        classify<<<(n+127)/128,128,0,s>>>(x,y,ro,n);
        CU(cudaStreamEndCapture(s,&spec));
        CU(cudaGraphInstantiate(&graph,spec,0));CU(cudaGraphDestroy(spec));
        for(U r:{1u,10u,100u,500u}){
            make(r,n);
            U nr=predict(n);
            printf("fixture n=%u rate_per_10000=%u residual=%u\n",n,r,nr);
            CU(cudaMemcpyAsync(x,host,8*n,cudaMemcpyHostToDevice,s));
            CU(cudaMemsetAsync(y,255,Batch,s));
            CU(cudaGraphLaunch(graph,s));CU(cudaStreamSynchronize(s));
            CU(cudaMemcpy(ret,y,Batch,cudaMemcpyDeviceToHost));
            U bad=0,sentinel=0,guard=0;
            for(U k=0;k<Batch;k++){
                U expected=k<n?gold[k]:255;
                if(ret[k]==expected)continue;
                if(!bad)fprintf(stderr,"first n=%u k=%u expected=%u actual=%u\n",n,k,expected,U(ret[k]));
                bad++;sentinel+=ret[k]==255;guard+=k>=n;
            }
            printf("parity n=%u r=%u wrong=%u sentinel=%u guard=%u\n",n,r,bad,sentinel,guard);
            CHK(!bad&&!sentinel&&!guard);
            for(int j=0;j<24;j++){
                rinse<<<Pressure/16/256,256,0,s>>>(wash);CU(cudaGetLastError());
                CU(cudaStreamSynchronize(s));CU(cudaEventRecord(a,s));Wide t=tick();
                CU(cudaGraphLaunch(graph,s));
                CU(cudaEventRecord(b,s));CU(cudaEventSynchronize(b));
                Wide dt=tick()-t;float ms=0;CU(cudaEventElapsedTime(&ms,a,b));
                printf("router_sample n=%u rate=%u j=%d device_us=%.6f wall_us=%.6f\n",
                       n,r,j,double(ms)*1000,double(dt)*.001);
            }
        }
        if(n==Batch){
            for(U i=0;i<n;i++)host[i]=compiler.obs[i%compiler.size];
            predict(n);
            CU(cudaMemcpyAsync(x,host,8*n,cudaMemcpyHostToDevice,s));
            CU(cudaGraphLaunch(graph,s));CU(cudaStreamSynchronize(s));CU(cudaMemcpy(ret,y,n,cudaMemcpyDeviceToHost));
            for(U i=0;i<n;i++)CHK(gold[i]==ret[i]&&ret[i]==compiler.bit[i%compiler.size]);
            printf("all_contested=%u gpu_exact=%u\n",compiler.size,n);
            for(U i=0;i<n;i++)host[i]=scramble(i)&4095;
            predict(n);
            CU(cudaMemcpyAsync(x,host,8*n,cudaMemcpyHostToDevice,s));
            image.tab.endpoint[0]^=2;CU(cudaMemcpyAsync(ro,&image,sizeof image,cudaMemcpyHostToDevice,s));
            CU(cudaGraphLaunch(graph,s));CU(cudaStreamSynchronize(s));CU(cudaMemcpy(ret,y,n,cudaMemcpyDeviceToHost));
            U mm=0;for(U i=0;i<n;i++)mm+=gold[i]!=ret[i];
            CHK(mm);printf("policy_byte_changed=%u\n",mm);
        }
        CU(cudaGraphExecDestroy(graph));
    }
    CU(cudaStreamDestroy(s));CU(cudaEventDestroy(a));CU(cudaEventDestroy(b));
    CU(cudaFree(x));CU(cudaFree(y));CU(cudaFree(ro));CU(cudaFree(wash));
    puts("route_gpu=PASS");
}
