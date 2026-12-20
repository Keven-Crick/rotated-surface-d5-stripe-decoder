Copyright (c) 2026 Keven Crick · Apache-2.0

# Does it improve on a matcher which knows about Y errors?

Yes for the tested low-noise channel, but by **less than the gain
against independent matching**. This comparison is of logical accuracy
at the same syndrome, with no latency, training, device or service
claim. All numbers concern **one ideal readout** of the same rotated
25-site patch, not a circuit-level experiment.

## At the same fitted and evaluated p = 1%

| Decision | Faults missed at weight 3 / 62,100 | Misses at weight 4 / 1,024,650 | Logical failures per million |
|:--|--:|--:|--:|
| Two independent unit matchings | 4,672 | 239,784 | 164.55250 |
| Detector model, correlations disabled | 4,672 | 239,784 | 164.55250 |
| **Correlated PyMatching 2.4.0** | **3,624** | **203,250** | **129.64811** |
| Paired | 2,464 | 239,488 | 98.96348 |
| **Ridge** | **2,464** | **148,400** | **89.84364** |
| Shelf | 2,464 | 148,400 | 89.66920 |
| Best unrestricted syndrome-only decision | — | — | 89.42266 |

All six implemented policies have zero misses through weight two.
The last row is a bounded [offline reference](OPTIMUM.md), not a
measurement. At 1%, Paired cuts failure by 23.67% against correlated
matching, Ridge by **30.70%** and Shelf by 30.84%. Ridge closes
**98.95%** of the gap from this stronger comparator to the optimum.
A sector-only treatment would report 45.40% and 99.44% respectively.
Paired actually loses the comparison at weight four in isolation.

## Making the comparison reproducible

The physical site variable takes I with probability x=1−p and each
of X, Z and Y with probability y=p/3. To express this as independent
mechanisms, associate three independent Bernoulli events for X, Z and Y
at each site, each with probability

    r = (2p/3) / (1 + sqrt(1 − 4p/3)).

Each final nonidentity occurs either from only that event or from
both other events, with combined probability r(1−r)=p/3. Generate
a 75-mechanism, 24-detector, 2-logical-observable
[Stim detector model](https://github.com/quantumlib/Stim/blob/main/doc/file_format_dem_detector_error_model.md).
Each Y is one mechanism including both graphlike components, not two
independently counted edge faults. Use [correlation mode](https://github.com/oscarhiggott/PyMatching#correlated-matching)
during both construction and batch decoding. Do not call this exact MAP.

* [correlated.py](classical/correlated.py) freezes that p=1% decision
  rule and decodes **all 16,777,216** inputs, 65,536 at a time. With
  correlations off, the result agrees with unit matching on every
  input. With correlations on, **9,528,718** decisions change. That
  is a count of possible inputs, not the frequency of a changed outcome.
* All three nontrivial logical characters are transformed with signed
  integer additions and grouped by physical support. Exact expansion
  yields 26 nonnegative integer failure counts; an independent direct
  enumeration cross-checks weights zero through three. All displayed
  rates use rational evaluation before decimal rounding. The counts
  are exact **for the decisions returned**; the internal matcher and
  its fitting parameters are not exact arithmetic. [Log](evidence/correlated.log).
* [refit.py](classical/refit.py) separately rebuilds the correlated
  matcher for each of seven rates. It evaluates all 1,089,526 errors
  through weight four, using 413,129 distinct syndromes. Bounds add
  none or all of P(weight≥5). The p=1% low-order result must also
  match the exhaustive policy. [Log](evidence/refit.log).

| p used to refit and evaluate | Correlated logical failure interval, outward rounded | Triple / quadruple misses |
|--:|--:|--:|
| 0.0001 | [1.36398, 1.36399] × 10⁻¹⁰ | 3,684 / 205,722 |
| 0.0002 | [1.09080, 1.09083] × 10⁻⁹ | 3,684 / 205,722 |
| 0.0005 | [1.70260, 1.70277] × 10⁻⁸ | 3,684 / 205,722 |
| 0.001 | [1.35960, 1.36014] × 10⁻⁷ | 3,684 / 205,722 |
| 0.002 | [1.08348, 1.08514] × 10⁻⁶ | 3,684 / 205,722 |
| 0.005 | [1.67034, 1.68563] × 10⁻⁵ | 3,684 / 205,722 |
| 0.01 | [1.27914, 1.32411] × 10⁻⁴ | 3,624 / 203,250 |

The last interval is redundant where the exhaustive rate is available.
The p=1% policy has a *lower* triple count than the low-rate refits.
An implementation's change of discrete decisions with its fitted weights
matters; the frozen policy does not stand in for all fits. Other detector
orders, tie policies, graph constructions or matcher versions are not
covered.

## Reproduce

Install Python 3.10+, PyMatching 2.4.0, Stim 1.15.0, NumPy 1.26.4
and SciPy 1.11.4 for **these external comparison modes only**.
The C++ oracle has no such dependency. Use a fresh output directory:

    ./run.sh correlated     # BP=100 (basis points); full decision space
    ./run.sh refit          # seven separate fits; restricted support

The full transform is optional and much slower than a single
low-weight check. It does not run during decoding or ordinary verify.

## A failure of extrapolation

For the **fixed** matcher fitted at 1% (not repeated fits), subtract
each policy's 26-term failure polynomial from the matcher's. All
three differences have the common factor

    y³(x−y)⁵,    x=1−p, y=p/3.

The remaining degree-17 homogeneous forms are `q1`, `q2` and `q3`
in [Compare.lean](Compare.lean), respectively. Here one has to
inspect the signs again. The simple all-nonnegative argument for
independent unit matching **fails** for two of them.

| Comparator against the fixed matcher | Lower zero in p | Upper zero in p |
|---|---|---|
| Paired | (0.0690225737, 0.0690225738) | (0.4690661924, 0.4690661925) |
| Ridge | (0.2814322763, 0.2814322764) | (0.4144909499, 0.4144909500) |
| Shelf | none in (0,¾) | none in (0,¾) |

The fixed correlated matcher has **lower failure between each pair**
of crossings. Outside those windows and below ¾ the corresponding
compact policy wins. This is a stress test, not an argument for
operating at these noise levels. Each of the Paired and Ridge quotients has
exactly two coefficient sign changes. The integer signs at both bracket
endpoints, continuity, and [Descartes' sign rule](https://mathworld.wolfram.com/DescartesSignRule.html)
applied to x/y show these are the only positive ratio roots. The
integer factors and endpoint signs are checked in Lean; the
real-variable continuity and root-count argument here is on paper.
For Shelf every quotient coefficient is positive. p=0 and p=¾ are
common ties, not included in the two reported windows.

As a direct low-noise proof that does not invoke continuity, evaluate
the quotient by Horner's rule in descending powers of x. At x/y=41
for Paired and x/y=8 for Ridge, **all Horner suffixes** are
nonnegative and the final value is positive. Scaling by y and
induction preserve positivity at larger ratios, hence a uniform
improvement for 0<p≤3/44 and 0<p≤3/11 respectively. As before, the
formal results use integer masses, representing rational rates
after multiplication by a common denominator.

## A short, rate-uniform test against a newly fitted decoder

The full failure spectrum of a competitor is *not necessary*. Count
all 62,100 weight-three Pauli errors at the same geometry and measure
their logical failures. If the count reaches the threshold below,
even a decoder perfect at every other weight has higher failure
than the corresponding policy at **every rational 0 < p ≤ 0.01**.

| Reference | Sufficient failures at weight three | One fewer fails the screen at p=0.01 |
|:--|--:|--:|
| Paired | 3,334 | 3,333 |
| Ridge | 3,027 | 3,026 |
| Shelf | 3,021 | 3,020 |

For integer masses x:y with x ≥ 297y > 0, each missed triple
costs x²²y³ before normalization. Subtract the reference's *entire*
failure polynomial from m times that monomial. Nonnegative
Horner suffixes at x:y=297:1 certify positivity at larger ratios.
[Third.lean](Third.lean) checks the sign **and** that lowering m
by one fails this particular sufficient test at 1%. The result is
sharp for a bound using just the raw, nonnegative triple term,
not a claim that a physical decision rule can have no other misses.
For randomized outputs one must count expected misses; the integer
thresholds are for deterministic policies.

All seven separately fitted correlated decoders above exceed even
3,334, so they each lose at their matched rate regardless of unseen
high-weight behavior. This does **not** cover untested fitting rates,
other tie implementations or a different channel. The input
spectra are explicit data, not a formal derivation of detector noise.
[Compare replay](evidence/compare-proof.log) · [Third replay](evidence/third-proof.log)
