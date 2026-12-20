#!/usr/bin/env python3
# Copyright (c) 2026 Keven Crick
# SPDX-License-Identifier: Apache-2.0
"""Exact first posterior switch for the fixed 25-site patch. Standard library only."""
from decimal import Decimal, getcontext
from math import comb

def require(b):
    if not b:
        raise ArithmeticError("certificate failed")

def component():
    # Enumerate supports in a checkerboard orientation, independently of C++.
    cols = []
    for r in range(5):
        for c in range(5):
            code = 4096 * int(c == 0)
            for gap in (c-1,c):
                if 0 <= gap < 4:
                    code |= 1 << (gap + 4*((r+(gap%2))//2))
            cols.append(code)
    counts = [[0]*8192 for _ in range(26)]
    counts[0][0]=1
    for i,v in enumerate(cols):
        for k in range(i+1,0,-1):
            prev, out = counts[k-1],counts[k]
            for s in range(8192):
                out[s] += prev[s^v]
    for k,c in enumerate(counts):
        require(sum(c) == comb(25,k))
    return counts

def policies(counts):
    spectra = {}
    flips = [0]*26
    cube_max = 0
    for s in range(4096):
        parts = [tuple(r[s+4096*h] for r in counts) for h in range(2)]
        i,j = [next(k for k,b in enumerate(p) if b) for p in parts]
        require((i^j)&1)
        k = int(j<i)
        a,b = parts[k],parts[k^1]
        d = min(i,j)
        require(sum(a)==4096 and sum(b)==4096)
        require(not any(a[d+1::2]) and not any(b[d::2]))
        for t,v in enumerate(b):
            flips[t]+=v
        # Denominator and positive p^25 removed; polynomial in inverse odds.
        co = tuple(x-y for x,y in zip(a[d:],b[d:]))
        spectra.setdefault(co,[]).append((s,k))
        r = next(t for t in range(1,100) if a[d]*t**3>b[d+1]*t**2+4096-b[d+1])
        cube_max = max(cube_max,r)
    require(flips[:4]==[0,0,0,292])
    print("class_sizes=4096 states=4096 distinct_oriented_polynomials=%d inverse_odds_cubic=%d" %
          (len(spectra),cube_max))
    print("failures_by_binary_weight",flips)
    return spectra

def value(co, u, v):
    # v^n * f(u/v) via integer Horner. co starts with the leading term.
    acc = 0
    scale = 1
    for x in co:
        acc = acc*u + x*scale
        scale *= v
    return acc

def taylor(co,u,v):
    # Exact coefficients for v^n * f((u+z)/v), in ascending powers of z.
    coeff = [co[0]]
    scale = 1
    for x in co[1:]:
        scale *= v
        coeff = [coeff[0]*u + x*scale] + [u*b+a for a,b in zip(coeff,coeff[1:])] + [coeff[-1]]
    require(coeff[0]==value(co,u,v))
    require(sum(coeff)==value(co,u+1,v))
    return coeff

def main():
    spectra=policies(component())
    den=10**16
    lo,hi=den,43*den
    # Bisection is proposal generation only. Verify the whole unbounded
    # safe ray and the strict counterexample afterwards without assuming
    # that MAP-vs-min-weight is a monotone property.
    while hi-lo>1:
        mid=(hi+lo)//2
        if any(value(c,mid,den)<=0 for c in spectra):
            lo=mid
        else:
            hi=mid
    bad=[]
    for c,pairs in spectra.items():
        safe = taylor(c,hi,den)
        require(min(safe)>=0 and safe[0]>0)
        fail = taylor(c,lo,den)
        require(min(fail[1:])>=0 and fail[-1]>0)
        if fail[0]<0:
            bad.append((c,pairs))
    require(len(bad)==1 and len(bad[0][1])==8)
    # Independent uniform coarse bound covers every other syndrome
    # down to inverse odds 36 (p=1/37), beyond the first reversal.
    exc=[c for c in spectra if c[0]*36**3+c[1]*36**2<=4096+c[1]]
    require(exc==[bad[0][0]])
    print("cubic_safe_at_inverse_odds_36=4088/4096 exceptional_polynomials=1")
    getcontext().prec = 36
    print("safe_p_upper=%d/%d p=%.29s" % (den,den+hi,str(Decimal(den)/(den+hi))))
    print("strict_failure_at=%d/%d p=%.29s" % (den,den+lo,str(Decimal(den)/(den+lo))))
    print("strict_failure_polynomials=%d syndromes=%d" % (len(bad),sum(len(z[1]) for z in bad)))
    for c,pairs in bad:
        print("witness_descending",list(c),"syndrome_and_minimum_bit",pairs[:8])
    print("shifted_integer_coefficients=PASS")
if __name__=="__main__":
    main()
