// Copyright (c) 2026 Keven Crick
// SPDX-License-Identifier: Apache-2.0
// Exact support expansion of the two frozen extensions to the unit rule.
#include "shelf.h"
using namespace stripe;
namespace {
constexpr U N=1u<<24;
static int32_t buf[N];
U inverse(U v){return rotate(rotate(rotate(v)));}
template<class T> void check(const char *name,const T& a){
    U coeff[4096]{},count=0;
    int64_t w[26]{};
    for(U v=0;v<4096;v++)for(int i=0;i<12;i++)if((v>>i)&1)coeff[v]^=plaquette(i);
    U nh[4096]{};
    for(U v=0;v<4096;v++){
        U sign;U j=orbit12(v,sign);
        nh[v]=sign^((a.sector[j>>5]>>(j&31))&1);
    }
    for(U h=1;h<4;h++){
        U n=0;
        memset(buf,0,sizeof buf);
        for(U s=0;s<N;s++){
            U t=a.patch(s);
            if(h==1)count+=t!=0;
            if(!parity(h&t))continue;
            ++n;
            U base=nh[s&4095]|(nh[s>>12]<<1);
            buf[s]=parity(h&base)?2:-2;
        }
        CHK(n>0&&n<=4*Shelf::capacity);
        for(U k=1;k<N;k*=2)for(U i=0;i<N;i+=2*k)for(U j=i;j<i+k;j++){
            int32_t c=buf[j],d=buf[j+k];buf[j]=c+d;buf[j+k]=c-d;
        }
        for(U j=0;j<4096;j++){
            U z=inverse(coeff[j]^((h&2)?0x108421u:0));
            for(U i=0;i<4096;i++){
                U x=coeff[i]^((h&1)?0x108421u:0);
                w[std::popcount(x|z)]+=buf[(j<<12)|i];
            }
        }
    }
    printf("count %s %u\n%s",name,count,name);
    for(auto j:w)printf(" %lld",(long long)j);
    puts("");
}
template<class T> void read(const char* name,T& image){
    FILE* f=fopen(name,"rb");CHK(f);
    CHK(fread(&image,sizeof(T),1,f)==1);CHK(fgetc(f)==EOF&&!ferror(f));CHK(!fclose(f));
}
static RidgeImage ridge;
static ShelfImage shelf;
}
int main(int argc,char** argv){
    CHK(argc==3);
    read(argv[1],ridge);read(argv[2],shelf);
    CHK(!memcmp(&ridge.stencil,&shelf.stencil,sizeof(Image)));
    CHK(!memcmp(ridge.table.sector,shelf.table.sector,sizeof(ridge.table.sector)));
    check("ridge",ridge.table);check("shelf",shelf.table);
    puts("response=PASS");
}
