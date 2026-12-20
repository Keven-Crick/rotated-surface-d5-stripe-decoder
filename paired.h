// Copyright (c) 2026 Keven Crick
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "coset.h"
namespace stripe {
#ifdef __CUDACC__
#define RJ __host__ __device__ __forceinline__
#else
#define RJ inline
#endif
// Stable logical deltas relative to independent unit matching.
// One clockwise rotation with X/Z interchange reverses the first
// syndrome's twelve plaquettes and exchanges the two components.
RJ U reverse12(U s){
    s&=4095;
    s=((s&0x555)<<1)|((s>>1)&0x555);
    s=((s&0x333)<<2)|((s>>2)&0x333);
    return (s>>8)|(s&240)|((s&15)<<8);
}
RJ U turn(U s){return (s>>12)|(reverse12(s)<<12);}
RJ U exchange(U h){return (h>>1)|((h&1)<<1);}
struct Fold {U index,odd;};
RJ Fold canonical(U s){
    U a=turn(s),b=turn(a),c=turn(b);
    U p=s<b?s:b,q=a<c?a:c;
    return q<p?Fold{q,1}:Fold{p,0};
}
// 64 unordered pairs of six-bit half-syndromes with repetition:
// 64*65/2 = 2080 Boolean choices, including all palindromes.
RJ U orbit12(U s,U& adjustment){
    U a=s>>6,b=reverse12(s)>>6;
    U u=a<b?a:b,v=a<b?b:a;
    U t=s^(s>>8);t^=t>>4;t^=t>>2;t^=t>>1;
    adjustment=(a>b)?(t&1u):0;
    return v*(v+1)/2+u;
}
// Odd multiplication just redistributes the upper directory index.
// It permutes the 24-bit words; no fingerprint or false match.
RJ U arrange(U v){return (v*0x9e3779u)&0xffffff;}
struct Joint {
    U nearest[65];      // one representative of each reversal pair
    U extra[59];        // 2 high suffix bits and 2 logical deltas
    H low[470];         // 16 low suffix bits
    B starts[65],half;  // monotone 9-bit offsets: one shared MSB threshold
    RJ U start(U k)const{return U(starts[k])+U(k>=half)*256;}
    RJ U unpaired(U s)const {
        U sign;
        U p=orbit12(s,sign);
        return sign^((nearest[p>>5]>>(p&31))&1);
    }
    RJ U patch(U packed)const{
        Fold z=canonical(packed);
        U key=arrange(z.index);
        U i=key>>18,a=start(i),b=start(i+1),target=key&262143;
        while(a<b){
            U j=(a+b)>>1;
            U tag=(extra[j>>3]>>(4*(j&7)))&15;
            U val=low[j]|((tag&3)<<16);
            if(val==target)return z.odd?exchange(tag>>2):tag>>2;
            if(val<target)a=j+1;else b=j;
        }
        return 0;
    }
    RJ U apply(U both,U prefixes)const {
        U x=both&4095,z=both>>16;
        U h=(unpaired(x)|(unpaired(z)<<1))^patch(x|(z<<12));
        return (prefixes&pm)|((h&1)<<12)|((h&2)<<27);
    }
};
static_assert(sizeof(Joint)==1504);
struct Combined { Image stencil; Joint policy; };
static_assert(sizeof(Combined)==2024);
// Two exact probes against distinct buckets. All 24 input bits remain in
// the tag, so there is no fingerprint error. This is the larger contender.
struct TwoProbe {
    U nearbit[128],seed[2],slots[2][2048];
    RJ U index(U key,U bank)const{return ((key*seed[bank])>>21);}
    RJ U apply(U both,U prefixes)const {
        U x=both&4095,z=both>>16,t=x|(z<<12);
        U a=slots[0][index(t,0)],b=slots[1][index(t,1)];
        U d=((a>>2)==t?(a&3):0)|((b>>2)==t?(b&3):0);
        U c=((nearbit[x>>5]>>(x&31))&1)|(((nearbit[z>>5]>>(z&31))&1)<<1);
        U h=d^c;
        return (prefixes&pm)|((h&1)<<12)|((h&2)<<27);
    }
};
static_assert(sizeof(TwoProbe)==16904);
#undef RJ
}
