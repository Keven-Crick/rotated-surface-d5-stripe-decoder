// Copyright (c) 2026 Keven Crick
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "ridge.h"
namespace stripe {
#ifdef __CUDACC__
#define SS __host__ __device__ __forceinline__
#else
#define SS inline
#endif
// Last possible 16-bit tag for a 99 KiB code + scale + selector image.
// 24-bit quarter-turn index = 10 directory bits + 14 unchanged key bits.
struct Shelf {
    static constexpr U capacity=49273;
    U sector[65];
    H offsets[1025],suffix[capacity];
    SS U bit(U s)const{
        U sign;U j=orbit12(s,sign);
        return sign^((sector[j>>5]>>(j&31))&1);
    }
    SS U patch(U packed)const{
        Fold z=canonical(packed);
        U i=z.index>>14,lo=offsets[i],hi=offsets[i+1],goal=z.index&16383;
        while(lo<hi){
            U j=(lo+hi)>>1,b=suffix[j];
            if((b>>2)==goal)return z.odd?exchange(b&3):b&3;
            if((b>>2)<goal)lo=j+1;else hi=j;
        }
        return 0;
    }
    SS U apply(U both,U prefixes)const{
        U x=both&4095,z=both>>16;
        U v=patch(x|(z<<12))^bit(x)^(bit(z)<<1);
        return (prefixes&pm)|((v&1)<<12)|((v&2)<<27);
    }
};
struct ShelfImage {Image stencil;Shelf table;};
static_assert(sizeof(ShelfImage)==99*1024);
#undef SS
}
