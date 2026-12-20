// Copyright (c) 2026 Keven Crick
// SPDX-License-Identifier: Apache-2.0
#include "clock.h"
#include "volume.h"
using namespace seam5;
static Compiler compiler;
static ImageBuilder mb;
static Router r;
static uint64_t cols[173];
static U results[4][4];
static void visit(uint64_t x,U w,U start){
    U words[5];for(U i=0;i<5;i++)words[i]=(x>>(12*i))&4095;
    U est=solve<true>(r,words);
    U literal=solve(r,words);
    CHK(tight(r,words)==(est&1));
    U* s=results[w];
    s[0]++;
    s[1]+=((est&1)!=(x>>60));
    s[2]+=(est>>1);
    s[3]+=est!=literal;
    if(w<3)for(U i=start;i<173;i++)visit(x^cols[i],w+1,i+1);
}
int main(int argc,char** argv){
    CHK(argc==2);
    compiler.read(argv[1]);r.build(mb);compiler.emit(r);
    for(U i=0;i<125;i++)
        cols[i]=(uint64_t(syndrome(1u<<(i%25)))<<(12*(i/25)))|(uint64_t(i%5==0)<<60);
    for(U i=0;i<48;i++)cols[125+i]=uint64_t(4097)<<i;
    visit(0,0,0);
    for(U j=0;j<4;j++){
        const U* hist=results[j];
        printf("weight=%u cases=%u errors=%u pending=%u clock_vs_t1=%u\n",j,hist[0],hist[1],hist[2],hist[3]);
        CHK(hist[1]==(j==3?5092u:0u));
    }
    puts("clock=PASS");
}
