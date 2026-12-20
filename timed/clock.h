// Copyright (c) 2026 Keven Crick
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "install.h"
namespace seam5 {
// Input must be the output of likelihood.cpp; the independent rational
// verifier checks the truncation bound through degree 18. Here only the
// leading signed term (through degree 5) determines the emitted bit.
struct Compiler {
    uint64_t obs[1792]={};
    B bit[1792]={};
    U size=0;
    void read(const char* file){
        FILE* f=fopen(file,"r");CHK(f);
        char line[2048];bool header=false;
        while(fgets(line,sizeof line,f)){
            CHK(strchr(line,'\n'));
            if(!header){
                if(!strncmp(line,"t,a,b,base_h,",13))header=true;
                continue;
            }
            U t=0,a=0,b=0,h=0,n=0,m=0;
            int c[6];
            CHK(sscanf(line,"%u,%u,%u,%u,%u,%u,%d,%d,%d,%d,%d,%d",
                       &t,&a,&b,&h,&n,&m,&c[0],&c[1],&c[2],&c[3],&c[4],&c[5])==12);
            CHK(size<1792&&t>=1&&t<=4&&a>0&&a<4096&&b>0&&b<4096);
            CHK(h<=1&&m>0&&m<1000&&n>0&&n<1000);
            CHK(!c[0]&&!c[1]&&!c[2]&&c[3]==(int(m)-int(n))*(1-2*int(h)));
            int v=c[3]?c[3]:(c[4]?c[4]:c[5]);
            CHK(v);
            obs[size]=(uint64_t(a)|(uint64_t(b)<<12))<<(12*(t-1));
            bit[size++]=B(v<0);
        }
        CHK(!ferror(f)&&!fclose(f)&&size==1792);
    }
    void emit(Router& image){
        U pad=install(image,obs,bit,size);
        printf("posterior_cells=%u temporal_words=%u resident_bytes=%zu\n",size,pad,sizeof image);
    }
};
}
