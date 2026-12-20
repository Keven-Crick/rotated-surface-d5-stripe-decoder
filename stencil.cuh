// Copyright (c) 2026 Keven Crick
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include <cuda_runtime.h>
#include <time.h>
#include <type_traits>
#include "coset.h"
#include "quiet.h"
using namespace stripe;
#define CK(CALL) do{cudaError_t e_=(CALL); if(e_!=cudaSuccess){fprintf(stderr,"CUDA error at %d: %s\n",__LINE__,cudaGetErrorString(e_));exit(2);}}while(0)
constexpr int reps=40;
constexpr U wash=96u<<20;
constexpr U laneMask=0xffffffffu;

__global__ void pressure(uint4 *p) {
    U i=blockIdx.x*blockDim.x+threadIdx.x;
    uint4 q=p[i]; p[i]=make_uint4(q.x+1,q.y+i,q.z+11,q.w+i+2);
}

__device__ __forceinline__ U mid(const U* a,U i,U n){
    return boundary(a[i],a[n+i],a[2*n+i],a[3*n+i]);
}

__device__ __forceinline__ U rearrange(U a,U b,U flag,int offset){
    U other=__shfl_xor_sync(laneMask,flag?a:b,offset);
    return (flag?b:a)|other;
}
// Row m = 8*h + 2*prefix + sector, column c. Output is for shot
// c+8*h. All bands are unsigned. No carry propagates between count fields.
// A nullable raw pointer enables exhaustive on-device accumulator checks.
template<bool temporal,typename JointT=void>
__global__ void stripe16(const U* __restrict__ in,U* __restrict__ out,U n,
                         const Image* __restrict__ w,U* __restrict__ raw,
                         const JointT* __restrict__ joint=nullptr) {
    U lane=threadIdx.x&31u,t=lane&3u,g=lane>>2;
    U base=((blockIdx.x*blockDim.x+threadIdx.x)>>5)*(temporal?8:16);
    if(base>=n) return;
    U shot=base+g+(temporal?0:8*(t&1));
    U s=0;
    if(shot<n){
        if constexpr(temporal)s=mid(in,shot,n)^((t&1)?in[4*n+shot]:0u);
        else s=in[shot];
    }
    U j=g*8+t;
    U b0=band(s,4*(t>>1)), b1=band(s,8+4*(t>>1));
    float a,b,c,d;
    asm volatile("mma.sync.aligned.kind::mxf4nvf4.block_scale.scale_vec::4X.m16n8k64.row.col.f32.e2m1.e2m1.f32.ue4m3 "
    "{%0,%1,%2,%3},{%4,%5,%6,%7},{%8,%9},{0f00000000,0f00000000,0f00000000,0f00000000},%10,{0,0},%11,{0,0};"
    :"=f"(a),"=f"(b),"=f"(c),"=f"(d)
    :"r"(w->a[j]),"r"(w->a[j+64]),"r"(w->a[j+4]),"r"(w->a[j+68]),
     "r"(b0),"r"(b1),"r"(w->sa),"r"(w->sb));
    if constexpr(!temporal) if(raw){
        U k=8*base+8*g+2*t;
        raw[k]=__float_as_uint(a);raw[k+1]=__float_as_uint(b);
        raw[k+64]=__float_as_uint(c);raw[k+65]=__float_as_uint(d);
    }
    int shift=(g>>1)+16*(g&1);
    U aa=take(__float2uint_rn(a))<<shift,bb=take(__float2uint_rn(b))<<shift;
    U cc=take(__float2uint_rn(c))<<shift,dd=take(__float2uint_rn(d))<<shift;
    // Reduce-scatter: g bit 0 selects the output column within a pair,
    // bit 1 selects the half. Bit 2 folds the last two prefix groups.
    U x=rearrange(aa,bb,g&1,4),y=rearrange(cc,dd,g&1,4);
    U v=rearrange(x,y,g&2,8);v|=__shfl_xor_sync(laneMask,v,16);
    U idx=base+2*t+(g&1)+(temporal?0:8*((g>>1)&1));
    U wire=finish(v);
    if constexpr(temporal) wire^=__shfl_xor_sync(laneMask,wire,8);
    if(g<(temporal?2:4) && idx<n){
        if constexpr(std::is_void_v<JointT>)out[idx]=wire;
        else {
            static_assert(!temporal);
            out[idx]=joint->apply(in[idx],v);
        }
    }
}

template<typename T> struct Buffer {
    T *p;
    explicit Buffer(U count) {CK(cudaMalloc(&p,sizeof(T)*count));}
    ~Buffer(){CK(cudaFree(p));}
    void put(const T* x,U n){CK(cudaMemcpy(p,x,sizeof(T)*n,cudaMemcpyHostToDevice));}
    void get(T* x,U n){CK(cudaMemcpy(x,p,sizeof(T)*n,cudaMemcpyDeviceToHost));}
};

static uint64_t stamp(){
    timespec t{};CHK(!clock_gettime(CLOCK_MONOTONIC_RAW,&t));
    return uint64_t(t.tv_sec)*1000000000ull+uint64_t(t.tv_nsec);
}
struct Series {
    double sorted[reps],sum=0;
    int used=0;
    void add(double val){
        CHK(used<reps && val>0);
        int j=used++;sum+=val;
        while(j && val<sorted[j-1]){sorted[j]=sorted[j-1];j--;}
        sorted[j]=val;
    }
    double med()const{return (sorted[used/2]+sorted[(used-1)/2])*0.5;}
    double p99()const{return sorted[(used*99+99)/100-1];}
    double avg()const{return sum/used;}
};

