Copyright (c) 2026 Keven Crick · Apache-2.0

# A memory budget measured against the optimum

The question is not simply whether a finite lookup improves matching.
**How much of the avoidable error is left?** For the one perfect readout
of the rotated 25-site patch we can answer that without ever using an
exponential table at decode time. This is an offline, fixed-patch
calculation, not a scalable construction or a claim about a noisy
quantum processor.

## Result

Site errors are independent. Identity has mass x=1−p; X, Y and Z have
equal mass y=p/3. At p=0.01 the logical failure probabilities are:

| Decision, using exactly the same syndrome | Bytes with stencil | Failure | Fraction above best, relative |
|:--|--:|--:|--:|
| Minimum weight, independent sectors | 1,032 before reversal folding | 0.000164552497190 | 84.02% |
| [Paired](PAIRED.md), through triples | 2,024 | 0.000098963482918 | 10.67% |
| **Ridge**, through four faults | **32,024** | **0.000089843640822** | **0.471%** |
| **Shelf**, selected by posterior regret | **101,376** | **0.000089669200210** | **0.276%** |
| Unrestricted best syndrome-only decision | offline reference | 0.000089422663133 | — |

These are **rates**, not percentages. The last row is rounded for display;
its integer centre has absolute error below 10⁻²¹. The raw fractions
above best are in [optimum.csv](evidence/optimum.csv). Ridge already
removes 45.40% of unit matching failures. Spending another 69,352 bytes
to reach the full 99 KiB changes that to 45.51%, about 0.174 fewer
logical failures per million shots. This is a good reason not to pay
for the larger layout blindly. No implementation has revealed
unobservable fault information to make its decisions.

At p=0.001 the frozen Shelf has relative excess at most 0.003152%,
and at p=0.0001 at most 0.0000320%. These are separate fixed rates,
not an interpolated guarantee of proximity. The full ordering, unlike
the numerical gap to the optimum, admits a continuous result below.

## Ridge: buy exactly the lowest missing order

[Ridge's independent enumeration](ridge.cpp) covers the 1,089,526
physical patterns of weight 0–4, including joint Y errors. It fixes all
earlier Paired decisions and changes **only** syndromes whose cheapest
explanation has four faulty sites. For these 374,877 syndromes, choose
the logical class with the most weight-four explanations. This minimizes
weight-four failures **conditional on the frozen earlier decisions**.
The compiler compares the chosen and unit logical bits in the original
orientation and canonicalizes the difference over quarter turns.

* 62,448 extra corrections, 15,622 new rotation orbits. Together with
  Paired: **64,300 differences from unit in 16,092 orbits**. No
  quarter-fixed syndrome forces an inconsistent choice. The entire
  24-bit input domain was checked against the unpacked decisions.
* Weight-three misses remain 2,464/62,100. Weight-four misses go
  from 239,784 unit to 239,488 Paired to 148,400 Ridge. A genie
  told the actual weight could do better at some of these fixed
  weights, but is not a physical syndrome-only decoder.
* [Ridge layout](ridge.h): permute the 24 bits with odd multiplication.
  Use 12 high bits as directory index. Store the other 12 and two
  logical delta bits in 14-bit words. A group of eight adjacent buckets
  has one 16-bit starting index and eight 4-bit lengths. Sum preceding
  nibbles, then binary search (maximum bucket 14). The in-word sum is
  at most 105; there is no byte carry. All 24 bits participate in the
  lookup. Runtime bytes = 260 for reversal orbits + 4 multiplier + 2,048
  length bytes + 1,024 starts + 28,168 packed bytes including end padding
  = 31,504. With 512 weight and 8 scale bytes, **32,024**, not 32 KiB
  plus a hidden directory. [Generator and negative control](evidence/ridge.log).

## The unconstrained reference

Write s for the 24-bit check outcomes and h for the two logical bits.
At each syndrome there are four joint masses a,b,c,d. The optimal
deterministic or randomized syndrome-only success probability is
Σₛ max(a,b,c,d): convex combinations cannot exceed their largest term.
Let

    u=a−b+c−d,  v=a+b−c−d,  w=a−b−c+d.
    4 max(a,b,c,d) = a+b+c+d + max(u+v+w, −u+v−w, u−v−w, −u−v+w).

The marginal term sums to 1 **regardless of policy**. Only three
transforms are needed. For each nonzero logical character and each
check character multiply the corresponding physical signs. At each
site the expectation is 1 for a trivial sign and x−y for a nontrivial
one. For support k the signed moment is therefore (x−y)ᵏ. Apply
three unnormalized 24-stage Walsh transforms to recover u,v,w with
one common scale factor. The [offline compiler](sky.cpp) uses
805,306,368 bytes for the three signed arrays, plus the candidate
heap and other working storage. None of these arrays is copied to a
runtime decoder.

**Bounded arithmetic.** bp=p×10000 is an integer. Start at 2⁹⁸,
then multiply by (30000−4bp)/30000 with floor at each step. The
multiplier lies in [0,1]. Each floor adds less than one unit, hence
at most 25 units after 25 sites. The numerator before division is
below 2¹¹³. A transform output uses at most 2²⁴ such terms. The
three-character score error at any syndrome is at most 3·25·2²⁴,
and taking a maximum cannot increase a common absolute error. Sum
over all syndromes and divide by 4·2²⁴·2⁹⁸. The resulting **absolute**
uncertainty, for the optimum or any fixed policy, is

    3·25·2²⁴ / (4·2⁹⁸) = 75 / 75557863725914323419136 < 10⁻²¹.

Partial score sums are bounded too: for any set of syndromes each
exact character has absolute sum at most one in normalized units.
Even with these truncation errors, any partial sum of three chosen
signs is less than 4·2¹²² in magnitude. Subtractions and orbit
multiplication are within signed 128 bits. [The hexadecimal
numerators](evidence/sky.log) are over a common denominator **2¹²⁴**.
Use them rather than rounded decimal output for the stated interval.
This is a deterministic interval, not a confidence level.

## Shelf: maximize mass recovered, not hit rate

A correction entry costs the same whether it fixes a frequent,
almost-ambiguous decision or a rare, decisive one. Rank a
quarter-turn orbit by its **summed posterior mass gained** over the
unit policy. Choose its best logical action, not a representative
fault string. Then take the best K positive entries. A competing
selection of at most K entries cannot have higher gain: after
removing the common entries it has no more entries and none worth
more than the smallest displaced entry. This is an optimum for
the *equal-cost entry family and the bounded-integer objective*.
For the true probabilities the ranking costs at most two of the
absolute radii above versus the best member of that family.
No assertion is made that the chosen dictionary layout is best.

At p=0.01 each gain is evaluated at the canonical key and multiplied
by its actual orbit size (1, 2 or 4). Every member's four relative
scores are checked against its representative, exchanging X and Z
where required. The final total from applying the packed selector
to all inputs must equal the selected sum. It also checks all
two-fault labels. This policy, **including its ranking**, is frozen
before evaluation at 0.001 and 0.0001.

**A small compiler nearly attains the equal-count limit.** Freeze
the sector origin and allow 16,092 entries, each changing one orbit,
without imposing any of Ridge's packing restrictions. The offline
top-K policy at p=0.01 reaches failure 0.0000898435974641. Ridge's
four-order enumeration gives 0.0000898436408225. Its shortfall is less
than **4.336 × 10⁻¹¹ absolute**, allowing for the transform radius.
This is *not* the distance to unrestricted MAP (which is much larger).
The count-based compiler captures more than 99.99994% of the possible
gain in this equal-count dictionary family without even reading p.
This compares the low-order compiler to a stronger search space in
which any set of 16,092 exceptions is allowed. It does not prove a
lower bound on other forms of compression.

[Byte layout](shelf.h): 10-bit bucket index, full 14-bit suffix and
two-bit choice in each 16-bit word, 1,025 16-bit bucket offsets,
260 B of sector bits. Total including the same scaled stencil:

    49,273 × 2 + 1,025 × 2 + 260 + 520 = 101,376 B = exactly 99 KiB.

This boundary leaves **zero** space inside 99 KiB for additional shared
data. Shelf is a **host reference** and capacity endpoint, not an
on-chip occupancy claim. The smaller Ridge and Paired layouts are the
[candidates measured separately](DEVICE.md). A footprint below a capacity
does not prove residency. The single-round selector uses no streaming
measurement buffer and makes no claim about repeated application.

## A second direction of verification

The reference transforms the **noise** and evaluates policies. A
separate [counting audit](response.cpp) transforms the **implemented
decisions** instead, producing exact logical miss spectra at weights
0 through 25 for each frozen policy. [Integer expansion and rational
cross-check](sky.py) agree with the reference interval for all 12
fixed-policy/rate combinations. See [the counts](evidence/response.log).
Paired has an additional independent changed-class enumeration.

For each successive improvement, subtract the two miss spectra and
write the homogeneous failure difference as

    y³ (x−y)⁵ Q(x,y).

All three adjacent quotients Q have nonnegative integer coefficients
and a strictly positive y¹⁷ term. The latter two have one and two
trailing zero coefficients respectively in ascending x order: their
improvements start at weights four and five. Therefore, in increasing
order of logical failure:

* **0 < p < 3/4:** Shelf < Ridge < Paired < independent unit MWPM.
* **p = 0 or p = 3/4:** all agree in aggregate.
* **3/4 < p ≤ 1:** the strict order is reversed.

This statement holds for frozen policies, not for an unconstrained
optimum tailored separately to every p. It does not assert pointwise
preference at every syndrome.

[Envelope.lean](Envelope.lean) checks the bounded-product,
signed-transform, maximum, summation and equal-cost selection
inequalities and the byte and radius arithmetic. [Tiers.lean](Tiers.lean)
checks the exact full 26-entry miss spectra **as supplied integers**,
the factorizations and both signs at every rational rate with y > 0.
The same algebra gives the real-rate result. At p=0 read the zero
weight term directly. Fresh [envelope](evidence/envelope-proof.log) and
[ordering](evidence/tiers-proof.log) replays. The transform, geometry
and enumeration generating the input lists are not verified code.
The bound covers logical decoder choice, not a physical fault model
other than the one specified above.

## How close is the compact rule?

[Regret.lean](Regret.lean) checks the arithmetic at 1%, using
the two numerator scales and conservative error endpoints. For
16,092 equal-cost rotation entries, the shortfall bound above
means Ridge captures more than **99.99994%** of the benefit
available in that entry family. At the same time, its relative
excess above unrestricted MAP is under **0.471%**. These statements
have different denominators and different competitors. The input
spectrum and posterior centre are data [checked by computation](evidence/sky.log),
not derived by the kernel. [Formal replay](evidence/regret.log).
For the stronger classical comparison see [Correlated](CORRELATED.md).
The separate [layout proof](PACKED.md) checks the two-fault
guarantee on the emitted entries themselves.

## Reproduce

On little-endian Linux with GCC supporting signed 128-bit integers,
allow several GiB for sanitizer shadow memory. Use a fresh output
directory per invocation:

    ./run.sh paired   # transform and independent orbit method
    ./run.sh sky      # Ridge, full posterior, Shelf, integer cross-check
    ./run.sh lean     # all modules, kernel replay
    ARCH=120a ./run.sh duo_live    # or 121a; Ridge and Paired, not Shelf

The two CPU commands `paired` and `sky` generate all layout images from source
in their temporary outputs. No packed weights or executables are
distributed. The independent calculation uses the full sector
baseline spectrum in [classical.json](evidence/classical.json), not
a Monte Carlo fit. The device code reuses the same one-layer
[stencil](stencil.cuh); only the selector changes. The original
Stripe measurement used the inline version. After moving that code
to the common header the [fresh static audit](evidence/stencil-sass.log)
has the same registers and instruction counts; this is not a claim
of identical executables.
