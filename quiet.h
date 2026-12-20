// Copyright (c) 2026 Keven Crick
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "stripe.h"
namespace stripe {
#ifdef __CUDACC__
#define SPD __forceinline__ __host__ __device__
#else
#define SPD inline
#endif
SPD U plateau(U a,U b,U c,U d) {
    return (a==b && b==c)?b:(b==c && c==d)?c:0;
}
// Each readout is two 12-bit sectors in halves. Both may split independently.
SPD U boundary(U a,U b,U c,U d) {
    return plateau(a&4095,b&4095,c&4095,d&4095)|
        (plateau(a>>16,b>>16,c>>16,d>>16)<<16);
}
SPD U joint(U a,U b,U c,U d,U f) {
    U q=boundary(a,b,c,d);
    return bits(q)^bits(f^q);
}
#undef SPD
}
