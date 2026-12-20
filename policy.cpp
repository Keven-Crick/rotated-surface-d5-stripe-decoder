// Copyright (c) 2026 Keven Crick
// SPDX-License-Identifier: Apache-2.0
#include "coset.h"
using namespace stripe;
static Policies policies;
int main(){
    policies.make();
    U different=0;
    for(U j=0;j<(1u<<24);j++){
        U s=data(j);
        U a=voted(s,policies.majorityBits),b=voted(s,policies.nearestBits);
        CHK(a==bits(s) && (a&pm)==(b&pm));
        different+=a!=b;
    }
    printf("joint_decisions_differ=%u of=16777216\n",different);
    for(int r=0;r<2;r++){
        for(int k=0;k<=8;k++){
            U fail=0;
            for(int s=0;s<4096;s++){
                U z=(voted(s,r?policies.nearestBits:policies.majorityBits)>>12)&1;
                fail+=policies.counts[k][s+4096*(z^1)];
            }
            if(k<=2)CHK(!fail);
            printf("policy=%s binary_weight=%d fail=%u\n",r?"min":"stripe",k,fail);
        }
    }
}
