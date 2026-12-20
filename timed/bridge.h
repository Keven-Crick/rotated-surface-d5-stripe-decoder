// Copyright (c) 2026 Keven Crick
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "../stripe.h"

namespace seam5 {
using namespace stripe;
// One 25-site patch, five readouts. Values 0 and 1 are unambiguous;
// 2 asks the original matching routine to choose the logical bit.
// Interior edges never change the bit. Both temporal boundaries are fixed.
struct Bridge {
    struct Leaf { B units, left, duplicate; };
    B spatial[12][12];
    Leaf terminal[12];

    void build(){
        U boundary[12]={};
        memset(spatial,30,sizeof spatial);
        for(U i=0;i<12;i++)spatial[i][i]=0;
        U inner=0;
        for(U j=0;j<25;j++){
            U m=syndrome(1u<<j);
            CHK(m && m<4096);
            U a=std::countr_zero(m);
            m&=m-1;
            if(!m){
                CHK((j%5==0&&a%4==0)||(j%5==4&&a%4==3));
                CHK(++boundary[a]<=2);
            }else{
                U b=std::countr_zero(m);
                CHK((m&(m-1))==0 && spatial[a][b]>1 && j%5!=0 && j%5!=4);
                spatial[a][b]=spatial[b][a]=1;
                inner++;
            }
        }
        CHK(inner==15);
        for(U k=0;k<12;k++)for(U i=0;i<12;i++)for(U j=0;j<12;j++){
            U v=spatial[i][k]+spatial[k][j];
            if(v<spatial[i][j])spatial[i][j]=B(v);
        }
        for(U i=0;i<12;i++){
            Leaf best{31,0,0};
            for(U b=0;b<12;b++)if(boundary[b]){
                Leaf x{B(spatial[i][b]+1),B((b&3)==0),B(boundary[b]==2)};
                if(x.units==best.units)CHK(x.left==best.left);
                if(x.units<best.units||(x.units==best.units&&x.duplicate>best.duplicate))best=x;
            }
            CHK(best.left==U((i&3)<2) && best.units<=2);
            terminal[i]=best;
        }
    }

    // Choice among disjoint terminal replacements. Bit 0 or 1 denotes
    // that logical parity at the maximum gain. Each row costs 16 units
    // per step, minus one for an optimal doubled terminal when merged.
    static constexpr U bound=10;
    struct Work {
        H memo[1u<<bound],edges[bound],gain4[bound][bound];
        U side;
        U best(U s){
            if(!s)return 1;
            if(memo[s])return memo[s];
            U i=std::countr_zero(s),rest=s&(s-1);
            U value=best(rest);
            for(U m=edges[i]&rest;m;m&=m-1){
                U j=std::countr_zero(m);
                U v=best(rest^(1u<<j))+gain4[i][j];
                if(((side>>i)^(side>>j))&1u)v=(v&~3u)|((v&1u)<<1)|((v&2u)>>1);
                if((v>>2)>(value>>2))value=v;
                else if((v>>2)==(value>>2))value|=v;
            }
            memo[s]=H(value);
            return value;
        }
    };
    // limit=0 unit weights; 6 for merged p<=.01; 4 at p=.05.
    U predict(uint64_t history,U limit)const{
        if(std::popcount(history)>int(bound))return 2;
        U n=0,ids[bound],cost[bound],side=0,ncredit=0;
        while(history){
            U i=std::countr_zero(history);
            history&=history-1;
            Leaf a=terminal[i%12];
            ids[n]=i;
            U credit=limit?a.duplicate:0;
            ncredit+=credit;
            cost[n]=16*a.units-credit;
            side|=U(a.left)<<n;
            n++;
        }
        U base=std::popcount(side)&1u;
        // Removing any pair changes the logical bit only across sides.
        if(!side||side+1==(1u<<n))return base;
        Work w;
        w.side=side;
        bool sensitive=false;
        for(U i=0;i<n;i++){
            U mask=0;
            for(U j=i+1;j<n;j++){
                U a=ids[i],b=ids[j];
                U distance=spatial[a%12][b%12]+(b/12-a/12);
                U pair=16*distance,single=cost[i]+cost[j];
                U cross=((side>>i)^(side>>j))&1u;
                if(pair>single||(pair==single&&!cross))continue;
                sensitive|=cross!=0;
                w.gain4[i][j]=H(4*(single-pair));
                mask|=1u<<j;
            }
            w.edges[i]=H(mask);
        }
        if(!sensitive)return base;
        if(ncredit>limit)return 2;
        memset(w.memo,0,(1u<<n)*sizeof(H));
        U parities=w.best((1u<<n)-1)&3u;
        if(parities==3)return 2;
        return base^(parities==2);
    }
};
static_assert(sizeof(Bridge)==180);
} // namespace seam5
