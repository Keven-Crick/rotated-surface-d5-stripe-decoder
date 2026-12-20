// Copyright (c) 2026 Keven Crick
// SPDX-License-Identifier: Apache-2.0
// One ideal readout, d=5 rotated patch only. All physical masks in the
// component's own orientation. No per-shot allocation, precomputed paths,
// or syndrome tables in UF. Unit-length edges, simultaneous growth.
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

namespace {
using U = uint32_t;
constexpr U beach = 12, limit = 1u << 12;
constexpr U low(U x) { return x & (0u-x); }
constexpr bool single(U x) { return x && !(x & (x-1)); }
inline U first(U x) { return __builtin_ctz(x); } // x nonempty
constexpr U endpoint(int gap, int j) {
    if (gap < 0 || gap > 3) return beach;
    return gap + 4*((j+(gap&1))/2);
}
struct Graph {
    U left[25]{}, right[25]{}, incident[13]{}, columns[25]{};
    constexpr Graph() {
        for (int q=0; q<25; ++q) {
            U a=endpoint(q%5-1,q/5), b=endpoint(q%5,q/5);
            left[q]=a; right[q]=b;
            incident[a] |= 1u<<q; incident[b] |= 1u<<q;
            columns[q] = ((1u<<a) | (1u<<b)) & (limit-1);
        }
    }
};
constexpr Graph graph{};

// Quick-find with bit masks of members. Relabel only the smaller side.
struct Clusters {
    uint8_t id[13] = {0,1,2,3,4,5,6,7,8,9,10,11,12};
    U members[13] = {1,2,4,8,16,32,64,128,256,512,1024,2048,4096};
    U active, forest=0;
    explicit Clusters(U s): active(s) {}
    void unite(U q) {
        U a=id[graph.left[q]], b=id[graph.right[q]];
        if (a==b) return;
        forest |= 1u<<q;
        if (__builtin_popcount(members[a]) < __builtin_popcount(members[b])) {
            U t=a; a=b; b=t;
        }
        U ma=members[a], mb=members[b], m=ma|mb;
        bool odd = bool(ma&active) != bool(mb&active);
        active &= ~m;
        if (odd && !(m&limit)) active |= m;
        members[a]=m;
        for (; mb; mb &= mb-1) id[first(mb)]=uint8_t(a);
    }
};

inline U peel(U forest, U s) {
    U leaves=0, answer=0;
    for (U v=0; v<12; ++v)
        leaves |= U(single(graph.incident[v]&forest)) << v;
    // Do not peel the virtual boundary. A nonempty forest has a real leaf.
    while (leaves) {
        U v=first(leaves);
        leaves &= leaves-1;
        U edge=graph.incident[v]&forest, q=first(edge);
        forest ^= edge;
        U other=graph.left[q]^graph.right[q]^v;
        if ((s>>v)&1) { answer |= edge; s ^= graph.columns[q]; }
        leaves &= ~(1u<<other);
        if (other!=beach && single(graph.incident[other]&forest)) leaves |= 1u<<other;
    }
    if (forest || s) abort();
    return answer;
}

U uf(U s) {
    if (!s) return 0;
    // Closed forms for a single grown edge. Parallel copies have identical
    // detector and logical effects; use the first physical site.
    U tail=s&(s-1);
    if (!tail || single(tail)) {
        U a=first(s), b=tail ? first(tail) : beach;
        U joint=graph.incident[a] & graph.incident[b];
        if (joint) return low(joint);
    }
    Clusters c(s);
    U half=0, full=0;
    while (c.active) {
        U touched=0, twice=0;
        for (U m=c.active; m; m &= m-1) {
            U e=graph.incident[first(m)];
            twice |= touched & e;
            touched |= e;
        }
        U ready=(twice | (half&touched)) & ~full;
        full |= ready;
        half |= touched;  // at least half
        // All simultaneous arrivals count; increasing site breaks ties.
        for (; ready; ready &= ready-1) c.unite(first(ready));
    }
    return peel(c.forest,s);
}

// Pair of 16-bit containers. Low 12 bits of each output are the canonical
// prefix coordinates. Bit 12 is the only additional choice modulo checks.
constexpr U scans(U s) {
    s ^= (s<<1)&0x0eee0eeeu;
    return s ^ ((s<<2)&0x0ccc0cccu);
}
constexpr U swar(U s) {
    U p=scans(s), t=p^(p>>4)^(p>>8);
    U a=t&(t>>1), b=t|(t>>1);
    U vote=(a&(b>>2)) | (b&(a>>2));
    return p | ((vote&0x10001u)<<12);
}
inline U observable(U correction) {
    return __builtin_parity(correction & 0x108421u); // q=0,5,10,15,20
}
inline U uf_pair(U s) {
    if (!s) return 0;
    return scans(s) | (observable(uf(s&4095))<<12) | (observable(uf(s>>16))<<28);
}
struct Table {
    uint16_t w[4096]{};
    constexpr Table() {
        for (U s=0; s<4096; ++s) w[s]=uint16_t(swar(s));
    }
};
constexpr Table lut{};
// Offline 0-1 dynamic program for the fixed rotated patch. Once
// compiled, only 128 uint32 words remain; scan bits are reconstructed.
struct MinPolicy {
    U bits[128]{};
    MinPolicy() {
        uint8_t dist[8192];
        for (U s=0;s<8192;s++) dist[s]=s ? 26 : 0;
        for (U j=0;j<25;j++){
            U col=graph.columns[j] | (U(j%5==0)<<12);
            for (U s=0;s<8192;s++){
                U t=s^col;
                if (t<=s) continue;
                U a=dist[s], b=dist[t];
                if (a+1<b) dist[t]=uint8_t(a+1);
                if (b+1<a) dist[s]=uint8_t(b+1);
            }
        }
        for (U i=0;i<4096;i++) {
            if (dist[i]==dist[i+4096]) abort();
            if (dist[i]>dist[i+4096])bits[i/32]|=1u<<(i%32);
        }
    }
};
const MinPolicy minpolicy;
static_assert(sizeof(minpolicy)==512);
inline U minimum(U s) {
    U a=s&4095, b=s>>16;
    U ha=(minpolicy.bits[a>>5]>>(a&31))&1;
    U hb=(minpolicy.bits[b>>5]>>(b&31))&1;
    return scans(s)|(ha<<12)|(hb<<28);
}
inline U lookup(U s) { return lut.w[s&4095] | (U(lut.w[s>>16])<<16); }
template<U (*fn)(U)>
void decode(U n, const U* __restrict in, U* __restrict out) {
    for (U k=0; k<n; ++k) out[k]=fn(in[k]);
}
uint64_t ns() {
    timespec t;
    clock_gettime(CLOCK_MONOTONIC,&t);
    return uint64_t(t.tv_sec)*1000000000+t.tv_nsec;
}
} // namespace

// Private interface for compare.py. Each input must be two 12-bit
// syndromes in little-endian uint16 slots, with the padding cleared.
extern "C" uint64_t patch_batch(U which, U n, const U *in, U *out) {
    uint64_t t=ns();
    switch(which) {
        case 0: decode<swar>(n,in,out); break;
        case 1: decode<lookup>(n,in,out); break;
        case 2: decode<uf_pair>(n,in,out); break;
        case 3: decode<minimum>(n,in,out); break;
        default: abort();
    }
    return ns()-t;
}
extern "C" void patch_physical(U *out) {
    for (U i=0; i<limit; ++i) out[i]=uf(i);
}

#ifdef PATCH_MAIN
// Stand-alone sanitizer entry: exercise every component in both slots.
int main() {
    U in[limit], out[limit], physical[limit];
    patch_physical(physical);
    for (U s=0; s<limit; ++s) {
        U h=0;
        for (U x=physical[s]; x; x &= x-1) h ^= graph.columns[first(x)];
        if (h!=s) return 1;
        in[s]=s | ((4095-s)<<16);
    }
    for (U k=0; k<4; ++k) {
        patch_batch(k,limit,in,out);
        for (U i=0; i<limit; ++i) {
            U word=scans(in[i]);
            U a=k==2 ? observable(physical[i]) : lut.w[i]>>12;
            U b=k==2 ? observable(physical[4095-i]) : lut.w[4095-i]>>12;
            if (k==3){a=minimum(i)>>12;b=minimum(4095-i)>>12;}
            if (out[i]!=(word|(a<<12)|(b<<28))) return 1;
        }
    }
    puts("patch: 4096 syndromes per slot OK");
}
#endif
