// Copyright (c) 2026 Keven Crick
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "../coset.h"

namespace seam5 {
using namespace stripe;
// Id 0 = vacuum, 1..21 = one site, 22..254 = two sites,
// 255 = no weight <= 2 representative. One bit per possible single
// in the adjacent change mask of the double. Other keys map to zero.
struct Tile {
    B key[symbols];
    Policy endpoint;
    U row[256];
};
static_assert(sizeof(Tile)==5632);
static constexpr U singles=21;
struct ImageBuilder {
    Policies p{};
    U n(U cost,U s) const {
        return p.counts[cost][s]+p.counts[cost][s+4096];
    }
    void make(Tile& best, Tile& conservative){
        p.make();
        memset(&best,0,sizeof best);
        memset(best.key,255,sizeof best.key);
        best.key[0]=0;
        U m=0;
        for(U k=1;k<=2;k++){
            for(U s=1;s<4096;s++) if(n(k,s)&&best.key[s]==255){
                CHK(++m<255);
                best.key[s]=B(m);
            }
            if(k==1)CHK(m==singles);
        }
        memcpy(best.endpoint,p.nearestBits,sizeof(Policy));
        conservative=best;
        U win=0,clear=0;
        for(U a=1;a<4096;a++) if(best.key[a]<=singles)
            for(U b=1;b<4096;b++) if(best.key[b]>singles&&best.key[b]!=255){
                U direct=n(1,a)*n(2,b);
                U via=0;
                for(U dy=1;dy<4096;dy*=2){
                    for(U w=0;w<=2;w++)
                        via+=n(w,a^dy)*n(2-w,b^dy);
                }
                U flag=1u<<(best.key[a]-1);
                if(direct>via){best.row[best.key[b]]|=flag;win++;}
                if(!via){conservative.row[best.key[b]]|=flag;clear++;}
            }
        printf("keys=%u singles=%u pairs=%u choose_direct=%u uncontested=%u bytes=%zu\n",
               m,singles,m-singles,win,clear,sizeof(Tile));
    }
};
#ifdef __CUDACC__
#define SP __host__ __device__ __forceinline__
#else
#define SP inline
#endif
// The sum of radial costs equals three iff (1,1,1) or (1,2) when
// there is no radius>2 change; the two singles/double counts suffice.
template<int R,bool clocked=false>
SP U select(const U (&delta)[R], U end, const Tile& w) {
    U ones=0,two=0,a=0,b=0,x=0,y=0;
#ifdef __CUDA_ARCH__
#pragma unroll
#endif
    for(int k=0;k<R;k++){
        U id=w.key[delta[k]];
        // Any overflowing cost disqualifies this temporal proposal.
        ones+=U(id&&id<=singles)+8*U(id==255);
        two+=U(id>singles);
        if(id&&id<=singles){a=id;x=U(k+1);}
        if(id>singles){b=id;y=U(k+1);}
    }
    U label=w.key[end];
    bool short_end=label>singles&&label<255;
    bool adjacent=x+1==y||y+1==x;
    U row=w.row[b];
    if constexpr(clocked){
        static_assert(R==5);
        // Canonicalize reversal: the double is now the first change.
        // The extra masks for a changing double live in unused row slots.
        if(adjacent && a && b){
            U t=y<x?y:6-y;
            U base=row>>21;
            if(base&&t>1)row=w.row[base+t-2];
        }
    }
    bool pass=(!adjacent)||((row>>((a-1)&31u))&1u);
    return short_end && ((ones==3&&!two)||(ones==1&&two==1&&pass));
}
template<int R>
SP U joint(const U (&ys)[R], const Tile& w) {
    U dx[R],dz[R],last=0;
#ifdef __CUDA_ARCH__
#pragma unroll
#endif
    for(int i=0;i<R;i++){
        U v=last^ys[i];
        dx[i]=v&4095;
        dz[i]=v>>16;
        last=ys[i];
    }
    return voted(last,w.endpoint)^(select(dx,last&4095,w)<<12)^(select(dz,last>>16,w)<<28);
}
#undef SP
}
