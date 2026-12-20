// Copyright (c) 2026 Keven Crick
// SPDX-License-Identifier: Apache-2.0
// Exact signed likelihood coefficients for the contested two-change cells.
// Fixed rotated 25-site patch, 5 intervals and 4 fallible readouts.
#include "pair.h"
using namespace seam5;
namespace {
using I=__int128_t;
constexpr int D=18;
struct P { I c[D+1]; };
using Vec=P[4096];
static Vec spectra,base,lefts[5],st;
static U weight[4096];
static Tile rules,guard;
static ImageBuilder tally;
static void walsh(Vec& v){
    for(U s=1;s<4096;s*=2){
        for(U k=0;k<4096;k+=s+s)for(U j=k;j<k+s;j++){
            for(int i=0;i<=D;i++){
                I a=v[j].c[i],b=v[j+s].c[i];
                v[j].c[i]=a+b;v[j+s].c[i]=a-b;
            }
        }
    }
}
static void enter(){
    tally.make(rules,guard);
    for(U s=0;s<4096;s++){
        weight[s]=weight[s>>1]+(s&1);
        for(int k=0;k<=D;k++){
            base[s].c[k]=I(tally.p.counts[k][s])-I(tally.p.counts[k][4096+s]);
        }
    }
    memcpy(lefts[1],base,sizeof(Vec));
    memcpy(spectra,base,sizeof(Vec));
    walsh(spectra);
    for(int t=2;t<=4;t++){
        Vec& v=lefts[t];
        for(U m=0;m<4096;m++)
            for(int i=weight[m];i<=D;i++)
                st[m].c[i]=lefts[t-1][m].c[i-weight[m]];
        walsh(st);
        for(U m=0;m<4096;m++)for(int i=0;i<=D;i++)
            for(int j=0;i+j<=D;j++)
                v[m].c[i+j]+=st[m].c[i]*spectra[m].c[j];
        walsh(v);
        for(U m=0;m<4096;m++)for(I& q:v[m].c){CHK(q%4096==0);q/=4096;}
        memset(st,0,sizeof st);
    }
}
// For detector changes a at t then b at t+1. Readout faults m at
// the join add to both. The suffix is the same computation in reverse.
static P coefficients(int t,U a,U b){
    P p{};
    for(U m=0;m<4096;m++){
        int k=weight[m];
        const auto& l=lefts[t][a^m].c;
        const auto& r=lefts[5-t][b^m].c;
        for(int i=0;i+k<=D;i++)if(l[i])
            for(int j=0;i+j+k<=D;j++)
                p.c[i+j+k]+=l[i]*r[j];
    }
    return p;
}
static void emit(I x){
    if(x<0){putchar('-');x=-x;}
    if(x>9)emit(x/10);
    putchar('0'+int(x%10));
}
}
int main(){
    enter();
    puts("t,a,b,base_h,direct,via,c0,c1,c2,c3,c4,c5,c6,c7,c8,c9,c10,c11,c12,c13,c14,c15,c16,c17,c18");
    for(U a=1;a<4096;a++)if(tally.n(1,a))
        for(U b=1;b<4096;b++)if(tally.n(2,b)&&tally.n(2,a^b)){
            int direct=int(tally.n(1,a)*tally.n(2,b));
            int via=0;
            for(U dy=1;dy<4096;dy*=2)for(U k=0;k<=2;k++)
                via+=int(tally.n(k,a^dy)*tally.n(2-k,b^dy));
            if(!via)continue;
            U hb=voted(a^b,rules.endpoint)>>12;
            for(int t=1;t<=4;t++)for(int rev=0;rev<2;rev++){
                U left=rev?b:a,right=rev?a:b;
                P c=coefficients(t,left,right);
                CHK(c.c[0]==0&&c.c[1]==0&&c.c[2]==0);
                CHK(c.c[3]==(via-direct)*(hb?-1:1));
                printf("%d,%u,%u,%u,%d,%d",t,left,right,hb,direct,via);
                for(I e:c.c){putchar(',');emit(e);}
                putchar('\n');
            }
        }
}
