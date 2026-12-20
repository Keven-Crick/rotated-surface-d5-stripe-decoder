// Copyright (c) 2026 Keven Crick
// SPDX-License-Identifier: Apache-2.0
#include "quiet.h"
using namespace stripe;
namespace {
constexpr int sites=25*5+24*4;
constexpr int cap=3;
struct Fault {U inc[5],x,z;};
static Fault where[sites][3];
static U kinds[sites];
static Fault compose(Fault f,const Fault& g) {
    for(int j=0;j<5;j++)f.inc[j]^=g.inc[j];
    f.x^=g.x;f.z^=g.z;
    return f;
}
static void init_grid(){
    int n=0;
    for(int t=0;t<5;t++)for(U i=0;i<25;i++){
        for(int p=1;p<=3;p++){
            auto& f=where[n][p-1];
            if(p&1)f.x=1u<<i;
            if(p&2)f.z=rotate(1u<<i);
            U s=syndrome(f.x)|(syndrome(f.z)<<16);
            for(int j=t;j<5;j++)f.inc[j]=s;
        }
        kinds[n++]=3;
    }
    for(int t=0;t<4;t++)for(int h=0;h<24;h++){
        where[n][0].inc[t]=1u<<(h<12?h:h+4);
        kinds[n++]=1;
    }
    CHK(n==sites);
}
static U ref(const U* r){
    U z=0;
    for(int k=0;k<=16;k+=16){
        U m[5];
        for(int j=0;j<5;j++)m[j]=(r[j]>>k)&4095;
        U mid=0;
        for(int t=1;t<3;t++)
            if(!((m[t-1]^m[t])|(m[t]^m[t+1]))){mid=m[t];break;}
        z|=(reference(mid)^reference(mid^m[4]))<<k;
    }
    return z;
}
static U total[4],end_bad[4],quiet_bad[4],rescued[4],hurt[4];
static bool wrong(const Fault& f,U proposal){
    U x=f.x^frame(proposal&8191),z=f.z^frame(proposal>>16);
    CHK(!syndrome(x)&&!syndrome(z));
    return parity(x&0x108421u)||parity(z&0x108421u);
}
static void visit(const Fault& f,int start,int depth){
    const U* r=f.inc;
    U y=joint(r[0],r[1],r[2],r[3],r[4]);
    CHK(y==ref(r));
    bool a=wrong(f,bits(r[4])),b=wrong(f,y);
    total[depth]++;end_bad[depth]+=a;quiet_bad[depth]+=b;
    rescued[depth]+=a&&!b;hurt[depth]+=b&&!a;
    if(depth<=2)CHK(!a&&!b);
    if(depth==cap)return;
    for(int i=start;i<sites;i++)for(U j=0;j<kinds[i];j++)
        visit(compose(f,where[i][j]),i+1,depth+1);
}
}
int main() {
    init_grid();visit(Fault{},0,0);
    for(int i=0;i<=cap;i++)
        printf("faults=%d patterns=%u end_only=%u quiet=%u rescued=%u introduced=%u\n",
           i,total[i],end_bad[i],quiet_bad[i],rescued[i],hurt[i]);
    CHK(total[1]==471&&total[2]==110310);
    Fault f{};
    f=compose(f,where[0][0]);f=compose(f,where[1][0]);
    f=compose(f,where[77][0]);f=compose(f,where[78][0]);
    CHK(wrong(f,bits(f.inc[4]))&&!wrong(f,ref(f.inc)));
    puts("separated_four=PASS five_cpu=PASS");
}
