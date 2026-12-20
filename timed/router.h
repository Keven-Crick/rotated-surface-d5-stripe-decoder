// Copyright (c) 2026 Keven Crick
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "pair.h"

namespace seam5 {
// A nonzero readout-error mask at a boundary toggles one or more identical
// bits in its two neighboring detection words. We need only a witness,
// not the best such explanation, to avoid invoking the matching routine.
struct Router {
    Tile tab;
    Policy r3;
    void build(ImageBuilder& g){
        Tile conservative{};
        g.make(tab,conservative);
        memset(r3,0,sizeof r3);
        for(U i=0;i<4096;i++)if(tab.key[i]==255&&g.n(3,i))insert(r3,i,1);
    }
};
static_assert(sizeof(Router)==6144);
#ifdef __CUDACC__
#define RT __host__ __device__ __forceinline__
#else
#define RT inline
#endif
RT U radius(const Router& ro,U s){
    U id=ro.tab.key[s];
    U gt2=4u-((ro.r3[s>>5]>>(s&31))&1u);
    return id==255?gt2:(id>singles?2:U(id!=0));
}
RT U weight12(U x){
    x=x-((x>>1)&0x555u);
    x=(x&0x333u)+((x>>2)&0x333u);
    x=(x+(x>>4))&0xf0fu;return (x&15)+(x>>8);
}
RT U accepted(const Router& ro,const U (&d)[5]){
    U clean=0,peel=0,prev=0;
#ifdef __CUDA_ARCH__
#pragma unroll
#endif
    for(int k=0;k<5;k++){
        clean+=radius(ro,d[k]);
        U x=d[k]^prev;
        prev=k<4?(x&d[k+1]):0;
        peel+=weight12(prev)+radius(ro,x^prev);
    }
    return clean<=3||peel<=3;
}
template<bool clocked=false>
RT U solve(const Router& ro,const U (&d)[5]){
    U s=d[0]^d[1]^d[2]^d[3]^d[4];
    U e=(ro.tab.endpoint[s>>5]>>(s&31))&1u;
    U pick=select<5,clocked>(d,s,ro.tab);
    return (e^pick) | (U(!accepted(ro,d))<<1);
}
#undef RT
}
