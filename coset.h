// Copyright (c) 2026 Keven Crick
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "stripe.h"
namespace stripe {
// A decoder output, projected to the only non-forced bit. The 12
// prefix coordinates are common to *every* valid logical policy.
using Policy = U[128];
static_assert(sizeof(Policy)==512);
inline void insert(Policy& b,U s,U bit){b[s>>5]|=bit<<(s&31);}
#ifdef __CUDACC__
__host__ __device__ __forceinline__
#else
inline
#endif
U voted(U both,const U* b) {
    U a=both&4095,z=both>>16;
    U v=(b[a>>5]>>(a&31))&1;
    v|=((b[z>>5]>>(z&31))&1)<<16;
    U s=both;
    s^=(s<<1)&0x0eee0eeeu;
    s^=(s<<2)&0x0ccc0cccu;
    return s|(v<<12);
}
struct Policies {
    Policy majorityBits{}, nearestBits{};
    U counts[26][8192]{};
    U worst=0,maxd=0,ties=0,diff=0,ok=0,risks=0;
    void make() {
        // Dynamic program counts data-component masks by (weight,
        // 12-bit syndrome, parity on the zeroth stripe).
        counts[0][0]=1;
        for(int q=0;q<25;q++){
            U col=syndrome(1u<<q)|(U(q%5==0)<<12);
            for(int k=q+1;k>=1;k--)for(int i=0;i<8192;i++)
                counts[k][i]+=counts[k-1][i^col];
        }
        uint64_t total=0;
        for(U s=0;s<4096;s++){
            U n[2]={},first[2]={26,26};
            for(U h=0;h<2;h++){
                for(U k=0;k<=25;k++){
                    U v=counts[k][s+4096*h];
                    if(!v)continue;
                    n[h]+=v;
                    if(first[h]==26)first[h]=k;
                    CHK((k-first[h])%2==0);
                }
                CHK(n[h]==4096);
            }
            total+=n[0]+n[1];ties+=first[0]==first[1];
            CHK((first[0]^first[1])&1);
            U best=first[1]<first[0],d=first[best];
            U stripe=reference(s)>>12;
            if(d<=2)CHK(best==stripe);
            insert(majorityBits,s,stripe);insert(nearestBits,s,best);
            diff+=best!=stripe;
            if(d>maxd)maxd=d;
            U a=counts[d][s+4096*best];
            U b=counts[d+1][s+4096*(1-best)];
            U need=1;
            while(uint64_t(a)*need*need*need <= uint64_t(b)*need*need+(4096-b)) need++;
            if(need>worst)worst=need;
            if(need<=99)ok++;
            // Independently bound using first- and third-order terms.
            if(a*99<=b)risks++;
        }
        CHK(total==(1u<<25)&&!ties);
        printf("projection_bytes=%zu nearest_vs_stripe=%u ties=%u radius=%u strict_MAP_at_p_le_0.01=%u/4096 max_inverse_odds_needed=%u first_term_dangers=%u\n",
               sizeof(Policy),diff,ties,maxd,ok,worst,risks);
    }
};
}
