// Copyright (c) 2026 Keven Crick
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "router.h"
namespace seam5 {
// Complete radius-three membership after the two constant-cost witnesses fail.
// At most one readout error: try its boundary and bit exactly.
// At least two readout errors: at most one data site. Its signature is
// then the terminal syndrome s. A choice of its interval forces all readouts.
inline bool inside(const Router& ro,const U (&d)[5]){
    U total=0,c[5],s=0;
    for(U t=0;t<5;t++){c[t]=radius(ro,d[t]);total+=c[t];s^=d[t];}
    if(total<=3)return true;
    for(U t=0;t<4;t++){
        U outside=total-c[t]-c[t+1];
        if(outside>2)continue;
        for(U m=1;m<4096;m<<=1){
            if(outside+radius(ro,d[t]^m)+radius(ro,d[t+1]^m)<=2)return true;
        }
    }
    U need=radius(ro,s);
    if(need>1)return false;
    U raw=0,before=0,other=0,diff[4];
    for(U t=0;t<4;t++){
        raw^=d[t];
        U common=weight12(raw^s);
        other+=common;
        diff[t]=weight12(raw)+12-common;
    }
    before=other;
    for(U t=0;t<4;t++){
        other=other+diff[t]-12;
        if(other<before)before=other;
    }
    return before+need<=3;
}
inline U tight(const Router& ro,const U (&d)[5]){
    U r=solve<true>(ro,d);
    if((r&2)&&inside(ro,d))r&=1;
    return r;
}
}
