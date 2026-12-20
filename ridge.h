// Copyright (c) 2026 Keven Crick
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "paired.h"
namespace stripe {
#ifdef __CUDACC__
#define RE __host__ __device__ __forceinline__
#else
#define RE inline
#endif
// 4,096 buckets, 8 lengths per word, <=15 keys in each. Bits in
// words are LSB first. Last zero word permits the last adjacent read.
struct Ridge {
    static constexpr U nkeys=16092;
    U sector[65],seed,ledger[512];
    H head[512];
    U words[(nkeys*14+31)/32+1];
    RE U base(U s)const{
        U sign;U j=orbit12(s,sign);
        return sign^((sector[j>>5]>>(j&31))&1);
    }
    RE U item(U i)const{
        U j=i*14,lo=j>>5,sh=j&31;
        uint64_t bits=uint64_t(words[lo])|(uint64_t(words[lo+1])<<32);
        return U(bits>>sh)&16383;
    }
    RE U patch(U pair)const{
        Fold rep=canonical(pair);
        U code=(rep.index*seed)&0xffffff;
        U g=code>>15,shift=(code>>10)&28;
        U set=ledger[g];
        U t=set&((1u<<shift)-1);
        U pairs=(t&0x0f0f0f0f)+((t>>4)&0x0f0f0f0f);
        U a=head[g]+((pairs*0x01010101)>>24);
        U b=a+((set>>shift)&15),goal=code&4095;
        while(a<b){
            U j=(a+b)>>1,v=item(j);
            if((v>>2)==goal)return rep.odd?exchange(v&3):v&3;
            if((v>>2)<goal)a=j+1;else b=j;
        }
        return 0;
    }
    RE U apply(U both,U prefixes)const{
        U x=both&4095,z=both>>16;
        U h=(base(x)|(base(z)<<1))^patch(x|(z<<12));
        return (prefixes&pm)|((h&1)<<12)|((h&2)<<27);
    }
};
struct RidgeImage {Image stencil;Ridge table;};
static_assert(sizeof(Ridge)==31504&&sizeof(RidgeImage)==32024);
#undef RE
}
