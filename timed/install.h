// Copyright (c) 2026 Keven Crick
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "router.h"
namespace seam5 {
// Install a finite, reversal-invariant posterior decision map into
// the unused part of the literal router, for a fixed five-readout patch.
// This routine verifies the representation; the offline probability
// calculation, not this routine, establishes each decision's soundness.
inline U install(Router& r,const uint64_t* obs,const B* pick,U count){
    CHK(count==1792);
    U mask[256][4]={},seen[256][4]={},rev[256][4]={};
    auto& w=r.tab;
    U peak=0;
    for(U j=0;j<4096;j++)if(w.key[j]!=255&&w.key[j]>peak)peak=w.key[j];
    CHK(peak==207);
    for(U k=0;k<=peak;k++)
        for(U& row:mask[k])row=w.row[k];
    for(U i=0;i<count;i++){
        uint64_t d=obs[i];
        U j=0;
        while(j<4&&!(d&4095)){d>>=12;j++;}
        CHK(j<4&&!(d>>24)&&pick[i]<=1);
        U a=U(d&4095),b=U(d>>12);
        U s=a^b;
        CHK(w.key[s]>singles&&w.key[s]<=peak);
        U f=w.key[a],g=w.key[b],orient=U(f<=singles);
        U index=orient?g:f;
        U column=orient?f:g;
        CHK(column>0&&column<=singles&&index>singles&&index<=peak);
        U bit=1u<<(column-1);
        U t=orient?3-j:j;
        U h=(w.endpoint[s>>5]>>(s&31))&1;
        U correct=(mask[index][t]&~bit)|(h==pick[i]?0:bit);
        U& tag=orient?rev[index][t]:seen[index][t];
        CHK(!(tag&bit));
        if((seen[index][t]|rev[index][t])&bit)CHK(correct==mask[index][t]);
        mask[index][t]=correct;tag|=bit;
    }
    U next=peak+1;
    for(U j=singles+1;j<=peak;j++){
        for(U t=0;t<4;t++)CHK(seen[j][t]==rev[j][t]&&seen[j][t]==seen[j][0]);
        U x=mask[j][0];
        if((x^mask[j][1])|(x^mask[j][2])|(x^mask[j][3])){
            CHK(next+3<=255);
            x|=next<<21;
            for(U t=1;t<4;t++)w.row[next++]=mask[j][t];
        }
        w.row[j]=x;
    }
    for(U k=0;k<count;k++){
        U x[5];
        for(U i=0;i<5;i++)x[i]=(obs[k]>>(12*i))&4095;
        CHK(solve<true>(r,x)==pick[k]);
    }
    return next-peak-1;
}
}
