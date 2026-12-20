// Copyright (c) 2026 Keven Crick
// SPDX-License-Identifier: Apache-2.0
// Count the full first four orders independently from the posterior audit.
#include "ridge.h"
#include <algorithm>
using namespace stripe;
namespace {
constexpr U n4=1089526;
static U messages[n4],entries=0,atoms[25][3];
static Combined im;
static TwoProbe large;
U label(U w){return ((w>>12)&1)|((w>>27)&2);}
U single(U x){return syndrome(x)|(parity(x&0x108421u)<<24);}
void enumerate(U w,U next,U v){
    CHK(entries<n4);
    messages[entries++]=(v<<8)|(w<<2)|(v>>24);
    if(w==4)return;
    for(U i=next;i<25;i++)for(U k=0;k<3;k++)enumerate(w+1,i+1,v^atoms[i][k]);
}
U nearest(U x){return label(voted(data(x),large.nearbit));}
U current(U x){U u=data(x);return label(im.policy.apply(u,bits(u)));}
struct Entry{U key,choice;};
static Entry changes[Ridge::nkeys];
static U num=0;
static RidgeImage result;
static U wanted[64300],total_keys=0;
static void pack(){
    auto& a=result.table;
    result.stencil=im.stencil;
    memcpy(a.sector,im.policy.nearest,sizeof a.sector);
    U order[Ridge::nkeys],bins[4096],max_count=0,r=0;
    CHK(num==Ridge::nkeys&&total_keys==64300);
    for(;r<1024;r++){
        memset(bins,0,sizeof bins);
        a.seed=r?(scramble(r)|1):0x9e3779u;
        max_count=0;
        for(U i=0;i<num;i++){
            auto& e=changes[i];U q=(e.key*a.seed)&0xffffff;
            order[i]=(q<<2)|e.choice;
            max_count=std::max(max_count,++bins[q>>12]);
        }
        if(max_count<16)break;
    }
    CHK(max_count<16);
    std::sort(order,order+num);
    U off=0;
    for(U i=0;i<4096;i++){
        if(!(i&7))a.head[i>>3]=H(off);
        a.ledger[i>>3]|=bins[i]<<((i&7)*4);
        off+=bins[i];
    }
    CHK(off==num);
    for(U i=0;i<num;i++){
        U pos=i*14,j=pos>>5,sh=pos&31;
        uint64_t pair=uint64_t(order[i]&16383)<<sh;
        a.words[j]|=U(pair);a.words[j+1]|=U(pair>>32);
    }
    for(U i=0;i<num;i++)CHK(a.item(i)==(order[i]&16383));
    U seen=0;
    for(U s=0;s<1u<<24;s++){
        U x=data(s),f=bits(x);
        U a0=voted(x,large.nearbit),d=0;
        if(seen<total_keys&&(wanted[seen]>>2)==s)d=wanted[seen++]&3;
        U y=a0^((d&1)<<12)^((d&2)<<27);
        CHK(a.apply(x,f)==y);
    }
    CHK(seen==total_keys);
    a.words[0]^=1;
    U dif=0;
    for(U t:wanted)dif+=a.patch(t>>2)!=(t&3);
    a.words[0]^=1;CHK(dif);
    printf("pairs=%u mm=0 changed=%u codes=%u max_bucket=%u seed_index=%u policy_bytes=%zu image_bytes=%zu neg_changed=%u\n",
        1u<<24,seen,num,max_count,r,sizeof a,sizeof result,dif);
}
void scan(){
    for(U i=0;i<25;i++){
        U x=single(1u<<i),z=single(rotate(1u<<i));
        z=((z&4095)<<12)|((z>>24)<<25);
        atoms[i][0]=x;atoms[i][1]=z;atoms[i][2]=x^z;
    }
    enumerate(0,0,0);CHK(entries==n4);
    std::sort(messages,messages+entries);
    U hist[5]{},pairs[5]{},baseline[5]{},bound[5]{},bare[5]{},needed[5]{},singles=0;
    U cost=0,benefit=0,dup=0,peak=0,fixed=0,terrace[64]{};
    for(U i=0;i<entries;){
        U s=messages[i]>>8;
        U counts[5][4]{};
        do {U a=messages[i++];counts[(a>>2)&7][a&3]++;}while(i<entries&&(messages[i]>>8)==s);
        U h=nearest(s),now=current(s),owner=now,first=5,high=0;
        const auto z=canonical(s);
        for(U w=0;w<=4;w++){
            U total=0,top=0;
            for(U a:counts[w]){total+=a;top=std::max(a,top);}
            if(top&&first==5){first=w;bare[w]++;}
            if(w==4&&first==4){
                if(!counts[w][h])singles++;
                if(counts[w][h]<top){
                    CHK(now==h);
                    U b=5,ties=0;
                    for(U d=1;d<4;d++){
                        U a=z.odd?exchange(d):d;
                        if(counts[w][h^a]==top){if(b==5)b=a;ties++;}
                    }
                    CHK(b!=5);
                    if(turn(s)==s){
                        if(counts[w][h^3]==top)b=3;
                        else ++fixed;
                    }
                    owner=h^b;
                    high=top-counts[w][h];
                    dup+=ties>1;
                }
            }
            hist[w]+=total;pairs[w]+=total-counts[w][now];
            baseline[w]+=total-counts[w][h];bound[w]+=total-counts[w][owner];
            needed[w]+=total-top;
        }
        if(owner!=h){
            CHK(total_keys<64300);wanted[total_keys++]=(s<<2)|(h^owner);
            if(s==z.index){
                CHK(num<Ridge::nkeys);
                changes[num++]={s,h^owner};
            }
        }
        if(owner!=now){
            cost++;benefit+=high;peak=std::max(peak,high);
            if(s==z.index){
                terrace[std::min(high,63u)]++;
            }
        }
    }
    for(U k=0;k<=4;k++)printf("weight=%u events=%u first=%u sector=%u paired=%u ridge=%u genie=%u\n",
                            k,hist[k],bare[k],baseline[k],pairs[k],bound[k],needed[k]);
    CHK(pairs[3]==2464&&pairs[4]==239488&&baseline[3]==4672);
    printf("changed=%u orbits=%u gain=%u max_per_case=%u ties=%u no_match=%u obstructed=%u\n",
            cost,num-470,benefit,peak,dup,singles,fixed);
    CHK(cost==62448&&bound[4]==148400&&benefit==91088&&!fixed);
    for(U i=1;i<64;i++)if(terrace[i])printf("margin=%u orbits=%u\n",i,terrace[i]);
}
}
int main(int argc,char** argv){
    CHK(argc==2||argc==3);
    FILE* f=fopen(argv[1],"rb");CHK(f);
    CHK(fread(&im,sizeof im,1,f)==1&&fread(&large,sizeof large,1,f)==1);
    CHK(fgetc(f)==EOF&&!ferror(f));CHK(fclose(f)==0);
    scan();pack();
    if(argc==3){
        f=fopen(argv[2],"wbx");CHK(f);
        CHK(fwrite(&result,sizeof(result),1,f)==1);CHK(fclose(f)==0);
    }
    return 0;
}
