Copyright (c) 2026 Keven Crick · Apache-2.0

# The earliest disagreement is controlled by one polynomial

This is an exact finite result for the decoder *choice*, not a
fault-tolerance threshold. Consider one oriented sector of this 25-site
patch. Each site flips independently with probability p, and all checks
are measured perfectly. Extend to two sectors only if the component
faults are independent (including at the same site). This is **not**
a proof of optimality under depolarization, correlated faults, faulty
extraction or repeated rounds.

## What is forced?

For each 12-bit syndrome s the three prefix scans give a section of
the syndrome map. A correction in this convention is that section
together with **one bit** h: the parity on line 0. The 12 opposite
stabilizers have independent generators, zero syndrome and even
line parity. The augmented syndrome/line map has rank 13 (the full
horizontal logical has zero syndrome and odd line parity). Thus every
nonempty fiber has 2^12 members, precisely a stabilizer class. A
complete decision table in this representation costs 4096 bits =
512 bytes, shared across orientations. This is not a lower bound on
compressed representations, nor a claim that lookup scales to large d.

The two possible classes have opposite data-weight parity: stabilizers
have even weight, and the logical line has odd weight. Thus the two
minimum weights **never tie**, though physical representatives may.
Uniform edge minimum-weight decoding picks h uniquely. The code checks
this in three ways: unit-weight PyMatching on the patch; an offline
min-cost recurrence in the 512-byte C++ policy; and an enumerator
counting both fibers by weight, independent of the matching package.

## Exact spectrum

Let A_k,B_k be counts of weight-k data masks giving s, respectively in
the class with the lower minimum weight d, and in the opposite class.
Start with one zero mask. Adding a site of augmented column c updates
count[k,s] by count[k−1,s XOR c] from the previous stage. This covers
all 2^25 masks without materializing them. Each class sums to 4096.
Put t=(1−p)/p and remove the positive factor p^25. The sign to decide is

    F_s(t) = sum_{k=d..25} (A_k − B_k) t^(25−k).

There are 645 distinct oriented polynomials among 4096 syndromes.
A fast sufficient certificate uses a=A_d, b=B_(d+1), c=4096−b.
All remaining opposite mass has weight at least d+3. For t≥r≥1
a sufficient condition is a r³ > b r² + c: divide both sides by r³;
the right hand side then only decreases as r increases. This comparison
covers every syndrome for r=43 (p≤1/44). For r=36 (p≤1/37) it
covers 4088 syndromes. **All eight exceptions have the same F.**

## Sharp boundary

Use D=10^16, L=368755923519537820, H=L+1. On t≥H/D the minimum-weight
choice is the unique posterior maximizer at every syndrome. At L/D the
opposite choice already wins on these (decimal syndrome, minimum bit)
pairs:

    (1273,0) (1277,0) (2546,1) (2551,1)
    (3058,0) (3063,0) (3833,0) (3837,0)

Their common polynomial in descending order, including trailing zeros:

    1 -40 122 -265 567 -842 1012 -1247 1247 -1012
    842 -567 265 -122 40 -1 0 0 0 0 0

In probability coordinates the earliest tie lies strictly between

    10000000000000000 / 378755923519537821
    10000000000000000 / 378755923519537820

or approximately 0.026402227342285137. **Do not use the decimal to
distinguish the two endpoints.** For two sectors with the same p,
independence makes the joint posterior factorize, so maximizing each
factor also minimizes probability of either logical error.

How to verify without sampling a grid: for degree n expand the integer
coefficients of D^n F_s((H+z)/D) by shifted Horner iteration. All are
nonnegative and the constant is positive. For L the nonconstant
coefficients are nonnegative with a positive leading coefficient.
The eight exceptional constants are negative. Continuity and strict
increase in z≥0 then bracket the earliest change. At the endpoints,
integer Horner and the sum of shifted coefficients agree. Bisection
only proposes the interval; the certificate verifies the entire ray
without assuming global monotonicity in p.

## Boundaries of verification

Run `python3 -B threshold.py` for the exact integer computation. It
constructs counts directly from the patch, checks binomial totals,
parities, fiber sizes, binary low-order failures, the two independent
certificates and witnesses. `policy.cpp` and `coset.h` independently
generate the compressed choices and verify the coarse comparison.
`Odds.lean` proves the rational cubic comparison and the tail-term
bound, not the data enumeration. The integer spectrum-to-syndrome
association is a separately checked input, not a kernel-derived theorem.
A decision at an unobserved syndrome when p=0 is not meaningful.

`Switch.lean` checks the signs for the displayed witness at both
rational inverse-odds endpoints. The general `safe_ray` theorem proves
the shifted-coefficient criterion for rational arguments.
`witness_safe` instantiates it for the exceptional polynomial. The
rational statement and exact integer checks avoid floating point.
The extension to all real arguments also follows directly from the
nonnegative coefficients (ordinary real polynomial reasoning).
