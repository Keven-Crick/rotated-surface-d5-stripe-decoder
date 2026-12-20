Copyright (c) 2026 Keven Crick · Apache-2.0

# An exact decision inside a noisy five-round decoder

A single chronological detail matters. On some observations the lowest
**four** orders in the fault probability still cannot decide which logical
correction is better. The fifth does. No additional model storage is
needed to make that decision: the time-dependent entries occupy 12
previously unused 32-bit words in a **6,144-byte** classical classifier.

This result belongs to the **classical opponent**, not the 520-byte tensor
circuit. It is for the fixed rotated 25-site memory and a perfect last
boundary. The benefit is a change of logical bit, not a faster tensor dot.

## Experiment and observable

Use the geometry in [README](README.md), separately for each orientation.
In each of R data intervals a site can flip, then a check is measured.
Only the initial R−1 readouts can flip. There is no recovery during the
block. A history consists of adjacent XORs of the readouts, starting
from zero. At R=5 this gives five 12-bit words. Each of 125 data sites
in time toggles its spatial signature in one word. Each of 48 readout
faults toggles the same bit in two neighboring words. Parallel signatures
are distinct physical possibilities. The parity h on the reference line
is the logical quantity of interest. The 12 forced prefix coordinates
come from the final syndrome (XOR of all words), just as in Stripe.

Here probabilities are **independent identical** p for each of the 173
locations in this component; the paired study uses independent X and Z
components. This is not depolarizing gate noise, a streaming noisy final
boundary or a hardware fidelity estimate. A different patch or different
data/readout odds requires recompilation and new certificates.

## The best possible third-order count

Require correctness on **every** pattern through weight two. Then
minimize the number of failures among equally weighted triples. Per
observed history, a compulsory choice wins; otherwise take the more
numerous logical class of triples. The table reports failures, not
successes. The data-only endpoint uses a minimum-weight logical recovery.

| R | total triples | endpoint | guarded | minimum attained | forced | remaining |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 156,849 | 7,884 | 3,212 | 2,692 | 876 | 1,816 |
| 4 | 410,040 | 18,688 | 4,672 | 3,892 | 1,168 | 2,724 |
| 5 | 848,046 | 36,500 | 6,132 | 5,092 | 1,460 | 3,632 |

[timed/frontier.py](timed/frontier.py) enumerates physical histories
and requires attainment in **each** observed class, not just in total.
[timed/pair.cpp](timed/pair.cpp) tests a separate compiled C++ rule on
prefix-XOR readouts; see the [census](evidence/triples.log). The guarded
variant introduces no new failures **relative to the endpoint, through
weight three**. The optimum can trade individual winners: at R=5 it
rescues 32,496 endpoint failures but introduces 1,088.

### Why do the losses split into 292 R + 908 (R−1)?

Write r(s) for the least number of data flips with syndrome s, and
L_i(s) for the count with exactly i flips (including multiplicity). For
a fixed syndrome the two logical classes have opposite weight parity:
a stabilizer has even weight, a nontrivial logical has odd weight.
Two competing explanations with different logical bits need at least
five data faults between them. At weight three, any disagreement with
the endpoint minimum therefore requires **three data events**, no
measurement faults, and endpoint radius exactly two. Repeats at a site
cannot create such a disagreement.

* Three events in one interval are indistinguishable from a compulsory
  two-event history: 292 losses per interval, computed by spatial
  enumeration. If the events are spread out, each occupied interval
  has radius one or two and the sum of radii is three. A reduction by
  two inside an interval would contradict endpoint radius two.
* The only rival at this order is two data events and one readout
  event. Its changed assignment must use the two intervals incident
  to that readout. If any of the three data events were outside them,
  at most two would be inside. The two explanations agree in syndrome
  on each exterior interval and on the combined interior pair; each
  part then has fewer than five data events between the two explanations.
  No part could have different logical parity. Thus the only undecided
  case is an adjacent pair of changes with radii one and two.
* Put a for the single and b for the double, ignoring chronology
  for now. The data-only count is L₁(a)L₂(b). The rival count is
  Σ_j Σ_{i=0}² L_i(a XOR e_j)L_{2−i}(b XOR e_j), over the twelve
  one-bit readout masks. Flip the endpoint choice
  exactly when the data-only count is larger. The guarded rule flips only
  when the second count is zero. There are 21 singles and 186 doubles,
  224 contested pairs and 84 equal-count pairs. The sum of the smaller
  counts, including both orders and enforcing endpoint radius two, is
  908 per adjacent boundary. A history determines which boundary.

The construction thus adds a spatial term for every interval and a
local ambiguity term for each boundary. The direct finite census is for
R=3,4,5. The implementation is specialized to those sizes. Nothing here
claims a distance-independent table or a threshold in the code size.

## Resolve finite-noise ties, not only minimum lengths

At five intervals the 224 pairs give **1,792 distinct** observations
(2 orders × 4 boundaries). Keep the rest of the reference solver fixed.
We need the sign of a polynomial for each such observation, not a
decoder table indexed by all 60 detector bits.

Let z = p/(1−p). For each spatial syndrome s, form F(s), the generating
polynomial of count(h=0) minus count(h=1), indexed by data weight.
The sign multiplies under XOR of independent logical bits. Let L[1]=F
and L[j+1] = F *_xor (m ↦ z^weight(m) L[j](m)), where *_xor is XOR
convolution. L[j](s) describes j intervals with only the last detector
word nonzero (s), no external measurement faults. Indeed the final
interior readout error m touches both adjacent intervals, forcing the
preceding block's last word to m and the last data signature to s XOR m.

For chronological changes a,b at t,t+1, the signed polynomial is

    Σ_m z^weight(m) L[t](a XOR m) L[5−t](b XOR m).

This cuts at the contested boundary, reversing the suffix. The factor
(1−p)^173 restores actual signed probability. The implementation
[timed/likelihood.cpp](timed/likelihood.cpp) uses 4,096-state signed
Walsh transforms on the finite check space. All count coefficients
through degree 18 are exact integers. Higher degrees cannot feed lower
ones. At a given order k, absolute sums before inverse transform are
bounded by choosing k physical locations in disjoint blocks; inverse
partial sums add at most a factor 4,096. Even 4,096 C(173,18) fits
signed 128 bits. Divisibility by 4,096 is checked before normalization.

### Why a finite prefix certifies the whole interval

For the lowest-degree nonzero coefficient c_j let u=sign(c_j). At 0 < z ≤ 1/99,
a lower bound on u times the polynomial divided by z^j is

    |c_j| − Σ_{k=j+1..18} max(0,−u c_k)/99^(k−j)
          − Σ_{k=19..173} C(173,k)/99^(k−j).

The [rational calculation](timed/gain.py) requires this to be positive
in every cell. **1,120** settle at degree 3, **644** at 4, and **28**
at 5. Truncating at degree 14 left 12 inconclusive bounds; treating those
as certified without controlling the tail would be wrong. Reversing time
must preserve every coefficient. [clock.h](timed/clock.h) needs only
the leading nonzero sign through degree 5 to generate decisions, not to
justify them. The compiler input is the trusted output of the included
enumerator, not a validator for arbitrary user-supplied data.

The exact comparison is against the 153-edge, unit-cost graph in
[timed/curves.py](timed/curves.py), PyMatching 2.4.0, one logical bit.
Tie decisions are inspected on the actual build with reversed order and
different partitions. Do not assume another version or edge order ties
identically. Switching just the 1,008 disagreeing observations gives:

| p | absolute reduction in component error probability (approximate display) |
|---:|---:|
| 0.0001 | 0.00000000111377317 |
| 0.001 | 0.00000096232123 |
| 0.003 | 0.00001876871035 |
| 0.01 | between 0.00022164713230 and 0.00022164713235 |

The improvement is **not** the total error rate. For the aggregate
gain use each changed history once, signing its polynomial by
(old bit − new bit). The tail across all changed histories costs only
one binomial bound: their underlying fault sets are disjoint. Coefficients
0..2 vanish, 3 is 1,132 and 4..18 are nonnegative. Even assigning the
entire tail to the opponent, the gain exceeds
**1,131 p³ (1−p)^170** on 0 < p ≤ 0.01. See [Bound.lean](Bound.lean):
the binomial recurrence grows by at most eight from order 19 on; the
geometric upper bound is less than one degree-three scenario. Lean's
comparison works on integer odds x:y, 99x ≤ y, x>0. The same polynomial
inequality for real p follows directly from the geometric bound above.
The Lean theorem is conditional on the finite comparison; it does not
verify the external solver, census, C++ parser or probability model.

## Extend from 1,792 to 532,932 observations

This is a **posterior** statement, not just a guarantee conditioned on
there being at most three actual faults. The restriction is on the
*observed* five words. Whenever some explanation has cost at most three,
the predicted bit is the strictly more likely class after summing **all**
explanations, including high-weight ones, under the stated model.

[timed/cylinder.cpp](timed/cylinder.cpp) tabulates the 863,098 subsets
through order three, groups them by detector and logical bit, and counts
all 36,041,955 fourth-order patterns. Its offline working arrays occupy
350,480,080 bytes plus the spatial builder and overhead. They are never
resident in the classifier. [Raw result](evidence/cylinder.log):

| least cost | histories with a unique minimum **class** | maximum fourth-order count of competing bit |
|---:|---:|---:|
| 0 | 1 | 0 |
| 1 | 153 | 16 |
| 2 | 11,220 | 48 |
| 3 | 519,766 | 26 |

The other 1,792 have two cost-three classes. They must be the observations
above: each contested pair already supplies two different classes, neither
can have cost below three, and the counts agree. Multiple minimum paths
to the same logical class are not a tie.

### A deletion bound on every unseen term

Write s for one detector **and** logical class, e_i for the effect of
location i, A_k(s) for its number of k-fault subsets, and r(s) for its
least cost. Deleting one member of each subset is injective when the
removed index is retained. Dropping the requirement that the deleted
index be absent from the predecessor can only increase the count:

    k A_k(s) ≤ Σ_i A_{k−1}(s XOR e_i).
    r(s XOR e_i) ≥ r(s)−1.

Thus the tail for a rival class can be bounded using just the maximum
fourth-order counts at minimum costs 0,1,2,3,4: **384,232,134,64,34**.
Higher minimum costs have fourth count zero. The code applies the
deletion bound j times, multiplying by at most

    173^j / (99^j · 5 · 6 · … · (4+j))

in units of one order-four outcome. It rounds up at **each** step, uses
the largest fourth count at radius at least max(0,r−j), and doubles the
eighth term to cover it and the entire smaller remainder. A rival of
radius ≥4 therefore has high-order mass ≤44.536614 such units. Adding the
known fourth term gives at most 26 + 44.536614 versus at least 99 for
the unique minimum-three winner. The least measured conservative margin
over such histories is **38.463386** order-four units. For d ≤2 the
rival must start at order ≥3, by distance five. Even using the universal
peak of 72 order-three patterns, 384 order-four and 231 units of
remaining tail is enough: 72 + (384 + 231)/99 < 99 in order-three units.

[Radius.lean](Radius.lean) gives a separate weaker but sufficient bound.
For k ≥5, 173/(99k) ≤3/8. Take the maximum normalized order-(4+j)
mass over classes of cost at least r. Each subsequent order is bounded
by 3/8 of the preceding maximum at radius max(0,r−1). Summing gives at
most 231 units universally, and at most 68 starting at radius four;
26 + 68 < 99. The simple implications use only integer arithmetic.
This proof consumes the deletion-count premise and finite maxima.
The generator geometry, measured maxima, and census are **not** proved
in Lean. It does not certify any arbitrary matching engine.

## Dispatch, representation, and a miss

* 4,096 one-byte radial IDs (0, 21 singles, 186 doubles, overflow),
  512 bytes of endpoint bit decisions, 256 × 4 bytes of adjacency
  responses = **5,632 bytes**. One more 512-byte bitset recognizes
  radius three, giving **6,144 bytes**. The classifier uses one copy
  shared by both orientations. Frame assembly and the fallback matcher
  are separate. This footprint is for this particular distance.
* Reverse the history if needed to put the double change at the earlier time. For
  four double IDs, its single-mask varies by boundary. Store the other
  three masks per such ID in 12 idle words; a high-bit offset in the
  original response selects them. [install.h](timed/install.h) requires
  each orientation to agree with its reversal and replays the entire
  1,792-cell bank. The fixed cost of building the image, its offline
  certificate, and the full matcher are not included in the 6 KiB.
* Fast witness: sum spatial radii with or without greedily canceling
  common adjacent changes and charging the corresponding measurement
  costs. Any accepted history has an explicit ≤3 explanation. The test
  is sufficient, not necessary. It passes all 1,792 ambiguous cases.
  On the exact corpus it still asks for matching on 158 weight-two
  and 66,648 weight-three patterns.
* [Complete CPU witness](timed/volume.h) after a fast miss: try each
  single readout error on the two words it toggles. For two or more
  readout errors at most one data fault is possible. Its spatial
  signature must equal the terminal XOR. Try its possible interval
  using the running prefix weights; each interval uniquely determines
  all readout errors. With zero terminal XOR no single data fault is
  possible, so simply count the readout flips. This covers every
  remaining way to spend ≤3 and leaves **zero** such patterns pending.
* On a miss leave the history unchanged and invoke matching. Both
  classifiers must reproduce matching with exactly the stated overrides.
  In particular no matched solver result is needed on a recognized
  history. The test verifies equivalence on the full low-fault corpus
  and the paired stream. For arbitrary inputs it follows because **each**
  shortcut has an explicit ≤3 explanation checked in that corpus; the
  solver depends only on the observation and has deterministic ties.
  Outside the certified set this makes no prediction of optimality.

After the full CPU witness declines, [Bridge](BRIDGE.md) tests agreement
of all optimal matchings on small active detector sets. It dispatches
only ambiguous or oversized cases to the original solver. All original
tables below exclude this separate step unless explicitly labeled.

The standalone temporal rule without the fallback is a **miss**. At 1%
its third-order version fails 32,226 paired blocks in a million against
10,625 for unit matching. A leading-coefficient win does not justify
discarding higher-order evidence in general.

## Stronger opponent, much smaller margin

The reference graph collapses duplicate edges at cost one. That is not
the only sensible baseline. [merged.py](timed/merged.py) instead combines
m independent identical-location signatures using the XOR probability
q = (1−(1−2p)^m)/2 and assigns weight log((1−q)/q) in the same graph.
The implementation calculates q as a rational, then uses binary64 logs
and the actual matching API. Measurements use its decisions, not an
assumption of ideal real-valued ties. It already cuts the triple failures
to **5,188**, leaving **96** to recover, not the 1,132 available against
unit matching. Hiding this comparator would substantially overstate the
practical advantage.

The same 1,792-cell replacement improves the returned *component* bit
at each tested rate. At p=0.01 the probability drop lies between
**0.00002069700624 and 0.00002069700630**. This is the **difference** in
failure probabilities. The small loss from rounding the displayed
brackets is outward. [The exact rational endpoints](evidence/merged.json)
include higher-order tail uncertainty. Here matching can change with p;
we do not assume fixed ties between the four tested rates. Pointwise,
replacing an arbitrary decision on one of the certified histories with
its posterior winner cannot worsen conditional expected loss in the
stated model. This is not a threshold or a priority claim.

## Paired phenomenological samples

Each row uses one million paired blocks (same streams as [FIVE](FIVE.md)).
Columns count errors in either component, not sums. The two patch columns
replace decisions **only** on contested histories. The last column counts
pairs where at least one orientation lacks a cost-three-or-better witness.
Zero observations at 0.0001 do not mean a zero error probability.

| p | unit | unit + resolved | merged | merged + resolved | outside on either side |
|---:|---:|---:|---:|---:|---:|
| 0.0001 | 0 | 0 | 0 | 0 | 0 |
| 0.001 | 17 | 8 | 11 | 9 | 68 |
| 0.003 | 358 | 282 | 288 | 268 | 3,698 |
| 0.01 | 10,625 | 10,222 | 9,224 | 9,216 | 172,828 |

[Full samples and counts](evidence/routed.json). At 1% the resolved
unit patch saves 1,220 pairs but harms 817; it is a distributional win,
not pointwise dominance on individual fault patterns. At this rate the
simpler third-order patch happened to give 10,213 failures, nine fewer.
The stronger chart of exact expected gains above takes precedence over
noise in the sample. The tiny 9,224 vs 9,216 difference is not a
statistical discovery on its own.

## Actual latency, including misses

Linux x86-64, same packed detector input and single logical bit output.
The comparison includes the Python API and allocation in PyMatching,
C ABI calls, selection, gathering unrecognized rows, invoking the
unmodified batch matcher on them and scattering predictions. The router
uses preallocated buffers and has no allocations in its C++ hot loop.
Precomputing graph, image and fixed inputs is excluded from both arms.
The predictor is intentionally **not** required to agree with the
unpatched solver on changed histories. Each arm is checked against its
own complete output policy on every replay. Input: one fixed batch per
row, not 24 independent noise draws. Separate 96 MiB memory sweep before
each timed arm, 24 samples, alternating AB/BA, nearest-rank p99=max.
This is host interface timing, not native matching-core throughput or
GPU-vs-CPU latency.

Table: unit solver median / routed median, then median of paired ratios.
Greater than 1 favors the router. The B=1 inputs are named fixtures, not
an estimate of steady-state physical rates.

| B | case | fast witness | complete witness | complete passed to matching |
|---:|---|---:|---:|---:|
| 1 | empty | 3.053 / 3.061 | 2.926 / 3.024 | 0 |
| 1 | one | 3.092 / 3.139 | 3.148 / 3.134 | 0 |
| 1 | changed decision | 3.410 / 3.691 | 3.578 / 3.663 | 0 |
| 1 | all detectors | **0.798 / 0.798** | **0.799 / 0.801** | 1 |
| 65,536 | 0.0001 | 31.377 / 31.603 | 17.594 / 17.621 | 0 |
| 65,536 | 0.001 | 10.703 / 10.750 | 10.694 / 10.633 | 0 |
| 65,536 | 0.01 | 2.693 / 2.691 | 2.700 / 2.706 | 5,904 |
| 65,536 | 0.05 stress | 1.084 / **0.986** | **0.981 / 0.985** | 63,588 |

The two routing modes were measured in separate paired runs. Do not
divide their medians to claim a head-to-head speedup. On the 5% stress
row even the direction of the fast result changes with the estimator.
That rate is also outside the posterior certificate. Avoid both a speed
and an accuracy claim there. [Fast raw timings](evidence/metrics.json) ·
[complete raw timings](evidence/batch_all.json). Mean, median, p99 and
aggregate rates per component are included.

## Replay and scope

* `./run.sh cpu` runs both the independent enumeration and the optimized
  and sanitized integer programs without the external matcher. Allow
  memory for more than 350 MB of offline tables and sanitizer overhead.
  `./run.sh lean` replays the included modules with Lean 4.37.0.
* `./run.sh frontier` uses [the optional dependencies](classical/README.md)
  to generate the signed bank, rational bounds, solver decisions, paired
  samples and batch timings. `./run.sh classical` includes this step.
  The decisions and lowest differing orders are [tabulated](evidence/tie.csv).
  See the [bank digest and rational comparison](evidence/gain.log) and
  [fresh aggregate proof](evidence/bound.log).
* `ARCH=120a ./run.sh route_live` (or 121a) builds the **fast** witness
  GPU classifier with dynamic device tables. It regenerates coefficients
  on the host once, not per history. ALU only: one byte out per detector
  history, with prediction bit 0 and matching-required bit 1. It does
  **not** run the matcher, assemble a physical correction, or charge
  host transfers. [Static audit](evidence/clock_static.log) on both
  targets. Its timings cannot be combined with the tensor results or
  used as end-to-end decoder latency.

### Matched timing with merged odds

A third paired run uses the merged-odds solver itself on **both** arms
(one unchanged, the other with full recognition and time-specific
replacement). The graph is configured at each row's nominal rate before
the timer. [All samples](evidence/batch_merged.json). At batch 65,536 the
ratio of medians / median of ratios was 18.822 / 18.898 at 0.0001,
11.673 / 11.750 at 0.001, **3.042 / 3.020** at 0.01 (65.493 vs
21.532 ms) and **0.979 / 0.973** at the 0.05 stress point. B=1 ranged
from **0.808** on the all-detector case to 3.673 for a changed decision.
The single-shot path includes Python interface cost; this does not
establish a corresponding native hardware improvement.
