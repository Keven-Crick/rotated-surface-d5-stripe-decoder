// Copyright (c) 2026 Keven Crick
// SPDX-License-Identifier: Apache-2.0
#include "pair.h"
using namespace seam5;
static Tile tile[2];
static ImageBuilder gen;
static U hit[4][6];
static U coords[173];
template<int R>
static void visit(U first,U depth,U flag,U (&ys)[R]){
    U o[3]={voted(ys[R-1],tile[0].endpoint),joint(ys,tile[0]),joint(ys,tile[1])};
    bool bad[3]={};
    U* z=hit[depth];
    z[0]++;
    for(int j=0;j<3;j++){
        U v=o[j];
        CHK((v>>16)==(v&0xffffu));
        CHK((v&pm)==(o[0]&pm));
        bad[j]=((v>>12)&1)!=flag;
        z[j+1]+=bad[j];
        if(depth<3)CHK(!bad[j]);
    }
    CHK(!bad[2]||bad[0]);
    z[4]+=bad[0]&&!bad[1];
    z[5]+=bad[1]&&!bad[0];
    if(depth==3)return;
    for(U i=first;i<25*R+12*(R-1);i++){
        U q=coords[i];
        U b=(q&4095)*65537u;
        U t=(i<25*R)?i/25:(i-25*R)/12;
        U s=(i<25*R)?R:t+1;
        U h[R];
        for(U k=0;k<R;k++)h[k]=ys[k]^((t<=k&&k<s)?b:0);
        visit(i+1,depth+1,flag^(q>>12),h);
    }
}
template<int R>static void trial(){
    for(U i=0;i<25*R;i++)coords[i]=syndrome(1u<<(i%25))|((i%5==0)?4096:0);
    for(U i=0;i<12*(R-1);i++)coords[25*R+i]=1u<<(i%12);
    memset(hit,0,sizeof hit);
    U data[R]={};
    visit(0,0,0,data);
    for(int i=0;i<4;i++){
        const U* f=hit[i];
        printf("rounds=%u weight=%d patterns=%u end=%u frontier=%u safe=%u rescued=%u introduced=%u\n",
               R,i,f[0],f[1],f[2],f[3],f[4],f[5]);
    }
}
int main(){
    gen.make(tile[0],tile[1]);
    trial<3>();trial<4>();trial<5>();
    puts("temporal_frame=PASS");
}
