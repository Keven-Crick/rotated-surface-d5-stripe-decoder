// Copyright (c) 2026 Keven Crick
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <bit>
#include <cmath>
#define CHK(x) do {if(!(x)){fprintf(stderr,"FAIL at %s:%d: %s\n",__FILE__,__LINE__,#x); exit(2);}}while(0)
#ifdef __CUDACC__
#define SD __host__ __device__ __forceinline__
#else
#define SD inline
#endif
namespace stripe {
using U=uint32_t;
using H=uint16_t;
using B=uint8_t;
static_assert(std::endian::native==std::endian::little);
static constexpr int symbols=4096;
static constexpr U pm=0x0fff0fffu;

// Each low 12-bit word is three four-bit cumulative parities. The
// thirteenth bit selects the full logical line. Both components in parallel.
SD U majority(U word) {
    U t=word^(word>>4)^(word>>8);
    U both=t&(t>>1), any=t|(t>>1);
    return ((both&(any>>2))|(any&(both>>2))) & 0x10001u;
}
SD U finish(U word) {return word|(majority(word)<<12);}
SD U bits(U s){
    s^=(s<<1)&0x0eee0eeeu;
    s^=(s<<2)&0x0ccc0cccu;
    return finish(s);
}
SD U lut(U s,const H* p){return U(p[s&4095])|(U(p[s>>16])<<16);}
SD U spread(U x){
    x=(x|(x<<12))&0x000f000fu;
    x=(x|(x<<6))&0x03030303u;
    x=(x|(x<<3))&0x11111111u;
    return x<<1;
}
SD U band(U s,int k){ // k=0,4,8,12. k=12 is structural zero.
    return spread(((s>>k)&15u)|((s>>(k+12))&240u));
}
SD U take(U v){return (v&1u)|((v&8u)<<1)|((v&64u)<<2);}
SD U frame(U w){
    return (2*(w&15)^((w&4096)?31u:0u)) | ((w&240u)<<7) | ((w&3840u)<<13);
}

// Weights live in the hardware's physical A row layout. Each of the
// three input bands has two columns of four bits per shot in a half;
// two shots share a 16-element group, and eight columns run in parallel.
struct Image {
    U a[128];
    U sa,sb;
};
static_assert(sizeof(Image)==520);
inline void compile(Image& w){
    memset(&w,0,sizeof w);
    for(U r=0;r<16;r++)for(U band=0;band<3;band++)
        for(U k=0;k<=(r%8)/2;k++){
            U d=band*16+(r/8)*8+(r%2)*4+k;
            w.a[r*8+d/8]|=2u<<(4*(d%8)); // E2M1 +1
        }
    // (2,16,128,1/2) * (1/2,1/2,1/2,2) = (1,8,64,1)
    // Unused fourth band deliberately stores nonzero scales.
    w.sa=0x30705840u;w.sb=0x40303030u;
}
inline U parity(U x){
    x^=x>>16;x^=x>>8;x^=x>>4;
    return (0x6996u>>(x&15))&1u;
}
// Independent checkerboard geometry. Check h is supported on a pair
// of adjacent stripes, with the unmatched boundary a half plaquette.
inline U plaquette(int h){
    int line=h%4,center=2*(h/4);
    int adj=center+(line%2?-1:1);
    U m=3u<<(line+center*5);
    if(adj>=0 && adj<5) m|=3u<<(line+adj*5);
    return m;
}
inline U rotate(U in){
    U out=0;
    for(int r=0;r<5;r++)for(int c=0;c<5;c++)
        out|=((in>>(5*r+c))&1u)<<(r+5*(4-c));
    return out;
}
inline U syndrome(U in){
    U s=0;
    for(int j=0;j<12;j++) s|=parity(in&plaquette(j))<<j;
    return s;
}
inline U reference(U s){
    U frame=0,weight=0;
    bool active[3]={};
    for(int i=0;i<4;i++){
        bool p=false;
        for(int g=0;g<3;g++){
            active[g]^=(s>>(4*g+i))&1u;
            frame|=U(active[g])<<(4*g+i);
            p^=active[g];
        }
        weight+=p;
    }
    return frame|(U(weight>=3)<<12);
}
inline U pairref(U s){return reference(s&4095)|(reference(s>>16)<<16);}
inline void init(H* table){for(U i=0;i<symbols;i++) table[i]=H(reference(i));}
inline U data(U i){return (i&4095)|((i&0xfff000)<<4);}
inline U scramble(U x){
    x^=x>>16;x*=0xd168aaadu;x^=x>>15;x*=0xaf723597u;return x^(x>>15);
}
}
#undef SD
