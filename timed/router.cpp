// Copyright (c) 2026 Keven Crick
// SPDX-License-Identifier: Apache-2.0
#include "install.h"
#include <initializer_list>
#include "volume.h"
#include "bridge.h"
using namespace seam5;
static Router ro;
static Bridge metric;
static ImageBuilder g;
extern "C" void prepare(){
    ro.build(g);metric.build();
    for(U i=0;i<4096;i++){
        U k=0;while(k<4&&!g.n(k,i))k++;
        CHK(k==radius(ro,i)&&weight12(i)==U(std::popcount(i)));
    }
}
static Router closed;
extern "C" U settle(const uint64_t* obs,const B* pick,U n){
    closed=ro;
    return install(closed,obs,pick,n);
}
extern "C" void scored(const uint64_t* history,B* r,U n) {
    for(U k=0;k<n;k++){
        U d[5];
        for(U j=0;j<5;j++)d[j]=(history[k]>>(12*j))&4095u;
        r[k]=B(solve<true>(closed,d));
    }
}
extern "C" void strict_volume(const uint64_t* history,B* r,U n) {
    for(U k=0;k<n;k++){
        U d[5];
        for(U j=0;j<5;j++)d[j]=(history[k]>>(12*j))&4095u;
        r[k]=B(tight(closed,d));
    }
}
extern "C" void route(const uint64_t* history,B* r,U n) {
    for(U k=0;k<n;k++){
        U d[5];
        for(U j=0;j<5;j++)d[j]=(history[k]>>(12*j))&4095u;
        r[k]=B(solve(ro,d));
    }
}

// Fixed-capacity gather. The logical prediction for a matched row replaces
// the provisional bit; data are already packed as detector differences.
template<bool clocked,bool exact=false,bool improve=false>
static U gather_core(const uint64_t* history,B* predicted,uint64_t* pending,U* index,U n,U limit=0) {
    U count=0;
    for(U k=0;k<n;k++){
        U d[5];
        for(U j=0;j<5;j++)d[j]=(history[k]>>(12*j))&4095u;
        U r=history[k]?(exact?tight(closed,d):solve<clocked>(clocked?closed:ro,d)):0;
        if constexpr(improve){ if(r&2)r=metric.predict(history[k],limit); }
        predicted[k]=B(r&1);
        if(r&2){
            pending[count]=history[k];
            index[count++]=k;
        }
    }
    return count;
}
extern "C" U gather(const uint64_t* h,B* pred,uint64_t* pending,U* index,U n){
    return gather_core<false>(h,pred,pending,index,n);
}
extern "C" U gather_clock(const uint64_t* h,B* pred,uint64_t* pending,U* index,U n){
    return gather_core<true>(h,pred,pending,index,n);
}
extern "C" U gather_strict(const uint64_t* h,B* pred,uint64_t* pending,U* index,U n){
    return gather_core<true,true>(h,pred,pending,index,n);
}
extern "C" U gather_bridge(const uint64_t* h,B* pred,uint64_t* pending,U* index,U n,U limit){
    CHK(limit==0||limit==6||limit==4);
    return gather_core<true,true,true>(h,pred,pending,index,n,limit);
}
extern "C" void bridge_only(const uint64_t* h,B* pred,U n,U limit){
    CHK(limit==0||limit==6||limit==4);
    for(U j=0;j<n;j++)pred[j]=B(metric.predict(h[j],limit));
}
extern "C" void complete(B* predicted,const B* reference,const U* index,U n) {
    for(U k=0;k<n;k++)predicted[index[k]]=reference[k];
}
#ifdef FILTER_MAIN
int main(){
    prepare();
    static uint64_t w[65536],hold[65536];
    static U idx[65536];static B y[65536],back[65536],probe[65536];
    for(U k=0;k<65536;k++)if(k&1){
        w[k]=(uint64_t(scramble(k))<<28)^scramble(k+1);
        if(k%3==0)w[k]&=0xfff;
    }
    route(w,probe,65536);
    U n=gather(w,y,hold,idx,65536);
    for(U j=0;j<n;j++){
        CHK(idx[j]<65536&&w[idx[j]]==hold[j]);
        back[j]=B((probe[idx[j]]&1)^1);
    }
    complete(y,back,idx,n);
    for(U k=0;k<65536;k++)CHK(y[k]==((probe[k]&1)^(probe[k]>>1)));
    CHK(n&&n<32768);
    for(U lim:{0u,6u,4u}){
        U ok=0,unresolved=0;
        for(U k=0;k<65536;k++){
            uint64_t x=w[k]&((uint64_t(1)<<60)-1);
            if(k%2==0)for(U j=0;j<k%11;j++)x^=uint64_t(1)<<(scramble(17*k+71*j)%60);
            U v=metric.predict(x,lim);
            CHK(v<=2);
            if(v==2)unresolved++;else ok++;
        }
        CHK(ok&&unresolved);
        printf("bridge_limit=%u hit=%u fallback=%u image=%zu work=%zu\n",lim,ok,unresolved,sizeof(Bridge),sizeof(Bridge::Work));
    }
    printf("filter_sanitizer=PASS n=%u\n",n);
}
#endif
