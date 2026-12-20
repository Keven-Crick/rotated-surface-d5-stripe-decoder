// Copyright (c) 2026 Keven Crick
// SPDX-License-Identifier: Apache-2.0
// Offline finite census, not resident decoder memory.
// Five intervals, four noisy check readouts, one ideal boundary.
#include "pair.h"
#include <algorithm>
using namespace seam5;
namespace {
using W=uint64_t;
constexpr U F=173,LOW=1+F+F*(F-1)/2+F*(F-1)*(F-2)/6;
constexpr U HIGH=W(F)*(F-1)*(F-2)*(F-3)/24;
struct Entry {
    W key;
    U c[5];
    U first() const {
        U k=0;while(k<4&&!c[k])k++;return k;
    }
};
struct Obs { Entry side[2]; };
static W edge[F],low[LOW],high[HIGH];
static Obs rec[LOW];
static U n,lo,hi,dist4[5],peak[5][5],max4[5],contested;
static Tile literal,guard;
static ImageBuilder g;
static W rank(W e){return e>>1;}
// Site multiplicity is preserved; the low bit distinguishes logical sectors.
static void build(){
    for(U i=0;i<125;i++)
        edge[i]=(W(syndrome(1u<<(i%25)))<<(1+12*(i/25)))|(i%5==0);
    for(U i=0;i<48;i++)edge[125+i]=W(4097)<<(i+1);
    low[lo++]=0;
    for(U a=0;a<F;a++){
        low[lo++]=edge[a]*4+1;
        for(U b=0;b<a;b++){
            W y=edge[a]^edge[b];
            low[lo++]=y*4+2;
            for(U c=0;c<b;c++){
                W z=y^edge[c];
                low[lo++]=z*4+3;
                for(U d=0;d<c;d++)high[hi++]=z^edge[d];
            }
        }
    }
    CHK(hi==HIGH&&lo==LOW);
    std::sort(low,low+lo);
    std::sort(high,high+hi);
    for(U i=0;i<lo;i++){
        W key=low[i]>>2;
        if(!n||rank(rec[n-1].side[0].key)!=rank(key)){
            rec[n].side[0].key=key&~W(1);
            rec[n].side[1].key=key|1;
            n++;
        }
        rec[n-1].side[key&1].c[low[i]&3]++;
    }
    U idx=0;
    for(U i=0,stop=0;i<hi;i=stop){
        W key=high[i];
        stop=i+1;while(stop<hi&&high[stop]==key)stop++;
        while(idx<n&&rank(rec[idx].side[0].key)<rank(key))idx++;
        U r=4;
        if(idx<n&&rank(rec[idx].side[0].key)==rank(key)){
            Entry& q=rec[idx].side[key&1];r=q.first();q.c[4]=stop-i;
        }
        dist4[r]++;
        max4[r]=std::max(max4[r],stop-i);
    }
    for(U i=0;i<n;i++)for(const Entry& a:rec[i].side)
        for(U j=0;j<=4;j++)peak[a.first()][j]=std::max(peak[a.first()][j],a.c[j]);
    printf("low=%u detector_histories=%u fourth=%u bytes=%zu\n",lo,n,hi,
           sizeof(edge)+sizeof(high)+sizeof(low)+sizeof(rec));
    for(U r=0;r<=4;r++)
        printf("radius=%u n4=%u max4=%u peak=%u,%u,%u,%u,%u\n",r,dist4[r],max4[r],
            peak[r][0],peak[r][1],peak[r][2],peak[r][3],peak[r][4]);
}
// A_k(x) counts k-fault sets in one fixed detector+logical class.
// Removing one fault gives k A_k(x) <= sum_i A_{k-1}(x xor edge_i).
// Repeating j times preserves at least radius r-j. Scale by 99^(-j).
constexpr W Scale=1000000;
static W upper(U r){
    W f=Scale,tail=0;
    for(U j=1;j<=8;j++){
        W den=99*(4+j);
        f=(f*F+den-1)/den; // ceiling
        U m=0;
        for(U i=(r>j?r-j:0);i<=4;i++)m=std::max(m,max4[i]);
        tail+=m*f; // j=8 is already beyond the radius dependence
        if(j==8)tail+=m*f; // factor <= 1/2 thereafter
    }
    return tail;
}
static void assess(){
    g.make(literal,guard);
    W powers[]={99ull*99*99*99,99ull*99*99,99ull*99,99ull,1};
    W tails[5];
    for(U i=0;i<=4;i++){
        tails[i]=upper(i);
        printf("opponent_radius=%u tail_in_millionths_of_fourth=%llu\n",i,
            static_cast<unsigned long long>(tails[i]));
    }
    U groups[4]={},fails[4]={},hi4[4]={},model=0;
    int64_t slack[4]={INT64_MAX,INT64_MAX,INT64_MAX,INT64_MAX};
    for(U i=0;i<n;i++){
        const Obs& row=rec[i];
        U a=row.side[0].first(),b=row.side[1].first();
        if(a==b){CHK(a==3);contested++;continue;}
        U h=U(b<a);
        const Entry& e=row.side[h];const Entry& opp=row.side[h^1];
        U d=e.first();groups[d]++;
        U z[5];W obs=rank(e.key);U s=0;
        for(U j=0;j<5;j++){z[j]=U((obs>>(12*j))&4095);s^=z[j];}
        U pred=(voted(s,literal.endpoint)>>12)^select(z,s,literal);
        model+=pred!=h;
        W losses=0;
        for(U k=d+1;k<=4;k++)losses+=opp.c[k]*powers[k];
        hi4[d]=std::max(hi4[d],opp.c[4]);
        int64_t room=int64_t(e.c[d]*powers[d]*Scale)-int64_t(losses*Scale+tails[opp.first()]);
        slack[d]=std::min(slack[d],room);
        fails[d]+=room<=0;
    }
    printf("two_minima=%u wrong_rule=%u\n",contested,model);
    for(U d=0;d<=3;d++)printf("best=%u unique=%u largest_rival4=%u margin_min=%lld unresolved=%u\n",
        d,groups[d],hi4[d],static_cast<long long>(slack[d]),fails[d]);
    CHK(!model&&contested==1792);
    for(U x:fails)CHK(!x);
    puts("uncontested=PASS");
}
}
int main(){build();assess();}
