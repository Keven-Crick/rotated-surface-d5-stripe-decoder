// Copyright (c) 2026 Keven Crick
// SPDX-License-Identifier: Apache-2.0
// A classical joint-depolarizing comparison, separate from the tensor arm.
#include "paired.h"
#include <algorithm>
#include <limits>
using namespace stripe;
namespace {
constexpr U mask=0xffffff,slots=1u<<17;
static Policies p;
struct Atom {
    U key;                 // s+1; 0 is empty
    U count[4][4];         // site weight then logical bits
    U nearest,chosen,action;
};
static Atom catalog[slots];
static U one[25][3];
static U nn=0;
static U logical(U f){return ((f>>12)&1)|((f>>27)&2);}
static U measured(U x,U z){
    U q=rotate(z);
    return syndrome(x)|(syndrome(q)<<12)|(parity(x&0x108421u)<<24)|(parity(q&0x108421u)<<25);
}
static Atom& find(U s){
    U a=(s*2654435761u)>>15;
    while(catalog[a].key&&catalog[a].key!=s+1)a=(a+1)&(slots-1);
    return catalog[a];
}
static U totals[4],bad[4],old[4],base[4];
static void feed(U w,U next,U x,U z,U u){
    U s=u&mask,h=u>>24;
    Atom& a=find(s);
    {
        CHK(u==measured(x,z));
        if(!a.key){nn++;a.key=s+1;a.nearest=logical(voted(data(s),p.nearestBits));}
        a.count[w][h]++;
        totals[w]++;
    }
    if(w==3)return;
    for(U i=next;i<25;i++)for(U c=1;c<4;c++){
        feed(w+1,i+1,x|((c&1)<<i),z|((c>>1)<<i),u^one[i][c-1]);
    }
}
static void make(){
    p.make();
    for(U i=0;i<25;i++){
        one[i][0]=measured(1u<<i,0);one[i][1]=measured(0,1u<<i);
        one[i][2]=one[i][0]^one[i][1];
    }
    feed(0,0,0,0,0);
    U must=0,amb=0,changes=0,ties=0;
    for(auto& a:catalog)if(a.key){
        const U s=a.key-1,before=a.nearest;
        U b=before,forced=0;
        for(U k=0;k<3;k++)for(U v=0;v<4;v++)if(a.count[k][v]){
            CHK(v==before);forced=1;
        }
        must+=forced;
        auto &n=a.count[3];
        if(!forced)for(U v=0;v<4;v++)if(n[v]>n[b])b=v;
        a.chosen=b;
        U c=0,t=0;
        for(U i=0;i<4;i++){c+=n[i]>0;t+=n[i]==n[b];}
        amb+=c>=2;ties+=!forced&&t>=2;
        changes+=b!=before;
        U y=logical(bits(data(s)));
        for(U k=0;k<=3;k++)for(U i=0;i<4;i++){
            U m=a.count[k][i];bad[k]+=m*(b!=i);
            old[k]+=m*(before!=i);base[k]+=m*(y!=i);
        }
    }
    printf("keys=%u forced=%u ambiguous_triples=%u ties=%u changes=%u\n",nn,must,amb,ties,changes);
    for(int k=0;k<4;k++)printf("weight=%d n=%u stripe=%u nearest=%u paired=%u\n",k,totals[k],base[k],old[k],bad[k]);
    CHK(totals[3]==62100&&old[3]==4672&&base[3]==19400);
}
// Minimize the lookup key, not the representative of a physical error.
static void fold(){
    U ng=0,n=0,prompt=0,tie=0,fix=0;
    for(auto& a:catalog)if(a.key){
        U s=a.key-1;
        auto [z,odd]=canonical(s);
        Atom& rep=find(z);
        CHK(rep.key);
        U f=rep.action^rep.nearest;
        U choice=a.nearest^(odd?exchange(f):f);
        CHK(a.count[3][choice]==a.count[3][a.action]);
        CHK(turn(turn(turn(turn(s))))==s);
        U m=turn(s); Atom& b=find(m);CHK(b.key);
        for(U k=0;k<4;k++)for(U h=0;h<4;h++)
            CHK(a.count[k][a.nearest^h]==b.count[k][b.nearest^exchange(h)]);
        if(f){
            tie+=a.action!=choice;
            ++n;
            if(s==z){++ng;prompt+=turn(turn(s))==s;fix+=turn(s)==s;}
        }
    }
    printf("modified=%u orbits=%u fixed_by_half=%u fixed_by_quarter=%u tie_changes=%u\n",n,ng,prompt,fix,tie);
}
static Combined image;
static TwoProbe probes;
// Bounded offline assignment. At runtime both loads are independent,
// regardless of the number of displacements used to construct the image.
static void assign(){
    memcpy(probes.nearbit,p.nearestBits,sizeof(probes.nearbit));
    for(U round=0;round<512;round++){
        probes.seed[0]=scramble(2*round+1)|1;
        probes.seed[1]=scramble(2*round+2)|1;
        memset(probes.slots,0,sizeof(probes.slots));
        bool success=true;
        U placed=0;
        for(auto& a:catalog)if(a.key&&a.nearest!=a.action){
            U word=((a.key-1)<<2)|(a.nearest^a.action);
            for(U j=0;word&&j<256;j++){
                U k=probes.index(word>>2,j&1);
                std::swap(word,probes.slots[j&1][k]);
            }
            if(word){success=false;break;}
            ++placed;
        }
        if(success){
            CHK(placed==1852);
            printf("two_probe=%zu count=%u selection=%u\n",sizeof(probes),placed,round);
            return;
        }
    }
    CHK(false);
}
static U inverse(U z){return rotate(rotate(rotate(z)));}
static void pack(){
    auto& tab=image.policy;
    compile(image.stencil);
    U sorted[470],n=0;
    for(U i=0;i<4096;i++){
        U j,s=orbit12(i,j);
        U h=(p.nearestBits[i>>5]>>(i&31))&1;
        CHK(s<2080);
        tab.nearest[s>>5]|=(h^j)<<(s&31);
    }
    for(U i=0;i<4096;i++){
        U h=tab.unpaired(i);
        CHK(h==((p.nearestBits[i>>5]>>(i&31))&1));
        CHK(tab.unpaired(reverse12(i))==(h^parity(i)));
    }
    for(auto& a:catalog)if(a.key&&a.nearest!=a.action){
        U s=a.key-1;if(canonical(s).index!=s)continue;
        CHK(n<470);sorted[n++]=(arrange(s)<<2)|(a.action^a.nearest);
    }
    CHK(n==470);
    // Plain in-place insertion; this is the offline code generator.
    for(U i=1;i<n;i++){
        U v=sorted[i],j=i;
        while(j&&v<sorted[j-1]){sorted[j]=sorted[j-1];--j;}
        sorted[j]=v;
    }
    U peak=0,pos=0,counts[64]{};
    for(U j=0;j<n;j++){
        U s=sorted[j]>>2,change=sorted[j]&3;
        tab.low[j]=H(s);
        U v=((s>>16)&3)|(change<<2);
        tab.extra[j>>3]|=v<<(4*(j&7));
        ++counts[s>>18];
    }
    tab.half=65;
    for(U j=1;j<=64;j++){
        peak=std::max(peak,counts[j-1]);pos+=counts[j-1];
        tab.starts[j]=B(pos);
        if(pos>=256&&tab.half==65)tab.half=B(j);
        CHK(tab.start(j)==pos);
    }
    CHK(pos==n);
    printf("codes=%u max_bucket=%u policy_bytes=%zu image_bytes=%zu\n",n,peak,sizeof tab,sizeof image);
}
static void certify(){
    auto& tab=image.policy;
    U off=0,hits=0;
    for(U i=0;i<(1u<<24);i++){
        U pair=data(i),f=bits(pair);
        U ref=voted(pair,p.nearestBits);
        U got=tab.apply(pair,f);
        auto& a=find(i);
        if(a.key){ref=(ref&pm)|((a.action&1)<<12)|((a.action&2)<<27);hits++;}
        CHK(ref==got&&ref==probes.apply(pair,f));off+=tab.patch(i)!=0;
    }
    CHK(hits==nn && off==1852);
    U d=0;
    tab.low[0]^=1;
    for(auto& a:catalog)if(a.key)d+=tab.patch(a.key-1)!=(a.action^a.nearest);
    tab.low[0]^=1;
    CHK(d>0);
    printf("checked_pairs=16777216 off=%u mm=0 corruption_changed=%u\n",off,d);
}
// Let N_k(v) count physical Pauli patterns weighing k in the joint
// syndrome+logical fiber v. Summing N_3(v XOR e) over the 75 possible
// single-site faults gives 4 N_4(v) + 6 N_3(v) + 69 N_2(v).
// Parallel columns count separately. A never-seen hash key has all
// of its exact N_0..N_3 equal to zero.
static U at(U v,U k){return find(v&mask).count[k][v>>24];}
static U fourth(U v){
    U u=0;
    for(auto &row:one)for(U e:row)u+=at(v^e,3);
    U lost=6*at(v,3)+69*at(v,2);
    CHK(u>=lost&&(u-lost)%4==0);
    return (u-lost)/4;
}
static void resolve(){
    U work=0,won=0,forced=0,rivals=0,ties=0,max4=0,strict=0,max_rows=0;
    for(auto& a:catalog)if(a.key){
        U s=a.key-1,b=a.chosen;
        a.action=b;
        if(a.count[0][b]||a.count[1][b]||a.count[2][b]){
            ++forced;
            for(U v=0;v<4;v++)if(v!=b){
                CHK(a.count[0][v]+a.count[1][v]+a.count[2][v]==0);
            }
            continue;
        }
        auto &n=a.count[3];U r=0;
        for(U v=0;v<4;v++)if(v!=b){
            ++rivals;
            if(n[v]<n[b]){
                max4=std::max(max4,fourth(s|(v<<24)));
                ++strict;
            }else{
                CHK(n[v]==n[b]&&++r==1);
                ++ties;
                U u=fourth(s|(b<<24)),w=fourth(s|(v<<24));
                if(w>u){++work;won+=w-u;a.action=v;}
            }
        }
        max_rows=std::max(max_rows,r);
    }
    U r=16;
    while(r*(r-15)<=max4*(r-15)+15*337)++r;
    printf("fourth_changes=%u fourth_gain=%u forced=%u contests=%u strict=%u ties=%u max_tied_rivals=%u max_strict4=%u r_min=%u\n",
        work,won,forced,rivals,strict,ties,max_rows,max4,r);
    CHK(nn==38252&&work==80&&won==336&&ties==432&&forced==2124);
    CHK(strict==107952&&rivals==108384&&max4==24&&r==91);
}
static void small_certificate(){
    U M3=0,B4=0,min_gain=1000,changed=0,order3=0,order4=0;
    U maxall=0;
    for(auto& a:catalog)if(a.key){
        for(U i:a.count[3])M3=std::max(M3,i);
        if(a.nearest==a.chosen)continue;
        U s=a.key-1;
        U old4=fourth(s|(a.nearest<<24)),new4=fourth(s|(a.chosen<<24));
        U gain=a.count[3][a.chosen]-a.count[3][a.nearest];
        min_gain=std::min(min_gain,gain);
        B4=std::max(B4,old4);
        changed++;order3+=gain;order4+=old4;
        for(U j=0;j<4;j++)if(j!=a.chosen)maxall=std::max(maxall,fourth(s|(j<<24)));
        CHK(new4<(1u<<24));
    }
    U M4=75*M3/4;
    U r=16;
    while(min_gain*r*(r-15)<=B4*(r-15)+15*M4)r++;
    printf("local_proof keys=%u M3=%u M4=%u old4_max=%u rival4_max=%u gain_min=%u gain_sum=%u old4_sum=%u r_min=%u\n",
           changed,M3,M4,B4,maxall,min_gain,order3,order4,r);
    CHK(changed==1772&&order3==2208&&min_gain==1&&M3==18&&M4==337&&r==91);
}
// Independent offline rate audit: W is a 32 MiB transform buffer,
// not a device table. No stabilizer-coset counts enter this route.
static void transform(){
    static int16_t w[1u<<24];
    int64_t support[26]{};
    U masks[4096]{};
    for(U i=0;i<4096;i++)for(int j=0;j<12;j++)if((i>>j)&1)masks[i]^=plaquette(j);
    for(U h=1;h<=3;h++){
        memset(w,0,sizeof w);
        U changed=0;
        for(U i=0;i<(1u<<24);i++){
            U dx=image.policy.patch(i);
            if(parity(h&dx)){
                U before=logical(voted(data(i),p.nearestBits));
                w[i]=parity(h&before)?2:-2;
                ++changed;
            }
        }
        CHK(changed&&2*changed<32768);
        for(U k=1;k<(1u<<24);k*=2)for(U start=0;start<(1u<<24);start+=k*2)
            for(U j=start;j<start+k;j++){
                int a=w[j],b=w[j+k];w[j]=int16_t(a+b);w[j+k]=int16_t(a-b);
            }
        for(U z=0;z<4096;z++){
            U mz=inverse(masks[z]^((h&2)?0x108421u:0));
            for(U x=0;x<4096;x++){
                U mx=masks[x]^((h&1)?0x108421u:0);
                support[std::popcount(mx|mz)]+=w[(z<<12)|x];
            }
        }
    }
    printf("characters");
    for(auto z:support)printf(" %lld",(long long)z);
    puts("");
}
static void spectrum(bool tie){ 
    U x[4096],z[4096],sum=0;
    for(int i=0;i<4096;i++){
        U v=0;
        for(int j=0;j<12;j++)if(i&(1<<j))v^=rotate(plaquette(j));
        x[i]=v;z[i]=inverse(v);
        CHK(measured(v,0)==0&&measured(0,z[i])==0);
    }
    for(auto &a:catalog)if(a.key){
        U s=a.key-1;
        if(canonical(s).index!=s)continue;
        if(tie){
            bool forced=false;
            for(U k=0;k<3;k++)for(U h=0;h<4;h++)forced|=a.count[k][h]!=0;
            if(forced)continue;
        }else if(a.nearest==a.chosen)continue;
        U from=tie?a.chosen:a.nearest;
        for(U chosen=0;chosen<4;chosen++){
        if(tie?(chosen==from||a.count[3][chosen]!=a.count[3][from]):(chosen!=a.chosen))continue;
        U before=(bits(data(s))&pm)|((from&1)<<12)|((from&2)<<27);
        U dx=frame(before&8191),dz=inverse(frame(before>>16));
        CHK(measured(dx,dz)==(s|(from<<24)));
        U inv=from^chosen;
        U fx=(inv&1)?31u:0,fz=(inv&2)?inverse(31):0;
        CHK(measured(dx^fx,dz^fz)==(s|(chosen<<24)));
        U ways[2][26]{};
        for(U i:x){
            U q=i^dx,r=q^fx;
            for(U j:z){
                U t=j^dz;
                ++ways[0][std::popcount(q|t)];
                ++ways[1][std::popcount(r|(t^fz))];
            }
        }
        U repeat=turn(s)==s?1:turn(turn(s))==s?2:4;
        for(U c=0;c<2;c++){
            U check=0;
            for(U w=0;w<26;w++){
                check+=ways[c][w];
                if(w<=3)CHK(ways[c][w]==a.count[w][c?chosen:from]);
            }
            CHK(check==(1u<<24));
        }
        printf("%s %u %u %u %u",tie?"draw":"fiber",s,repeat,from,chosen);
        for(auto& row:ways)for(U v:row)printf(" %u",v);
        puts("");
        sum+=repeat;
        }
    }
    if(!tie)CHK(sum==1772);
    printf("covered_fibers=%u\n",sum);
}
}
int main(int argc,char** argv){
    setvbuf(stdout,nullptr,_IOLBF,0);
    make();small_certificate();resolve();fold();pack();assign();certify();
    if(argc==2&&strcmp(argv[1],"spectrum")==0){spectrum(false);puts("paired_spectrum=PASS");}
    else if(argc==2&&strcmp(argv[1],"ties")==0){spectrum(true);puts("paired_ties=PASS");}
    else if(argc==2&&strcmp(argv[1],"transform")==0){transform();puts("paired_transform=PASS");}
    else if(argc==3&&strcmp(argv[1],"emit")==0){
        FILE* f=fopen(argv[2],"wbx"); CHK(f);
        CHK(fwrite(&image,sizeof(image),1,f)==1);
        CHK(fwrite(&probes,sizeof(probes),1,f)==1);
        CHK(fclose(f)==0);
    } else CHK(argc==1);
    return 0;
}
