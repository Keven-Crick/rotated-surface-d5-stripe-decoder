Copyright (c) 2026 Keven Crick · Apache-2.0

# Paired | the value of deciding two logical bits together

**A change of decision rule, not a faster multiply.** Fix the rotated
25-site patch, one perfect measurement and independent sites. Each site
has identity probability x = 1−p and probability y = p/3 for each of
X, Y and Z. Unlike [the independent component experiment](POLICY.md),
the two components at a site are **not** independent.

For the stronger four-fault extension and the comparison to the
unrestricted syndrome-only optimum see [OPTIMUM.md](OPTIMUM.md).

The 520-byte stencil constructs twelve prefix coordinates in each
orientation. These determine a valid representative up to **two**
logical bits. A small classical selector decides those bits *jointly*.
One device implementation uses the tensor stencil. Another constructs
the same prefix coordinates using two shift/XOR steps. **All accuracy
numbers apply equally to both.**

| Quantity | Stripe majority | C++ union-find | Independent unit MWPM | Paired |
|---|---:|---:|---:|---:|
| Incorrect at weight ≤ 2 (2,776 patterns) | 0 | 0 | 0 | 0 |
| Incorrect at weight 3 (62,100 patterns) | 19,400 | 6,475 | 4,672 | 2,464 |
| Logical failure at p = 0.0001 | 7.17536e−10 | 2.39645e−10 | 1.72952e−10 | 9.13540e−11 |
| p = 0.001 | 7.08760e−7 | 2.38123e−7 | 1.72190e−7 | 9.21891e−8 |
| p = 0.01 | 6.27036e−4 | 2.23292e−4 | 1.64552e−4 | 9.89635e−5 |
| p = 0.1 (stress) | .196269 | .112207 | .095253 | .087104 |
| p = 0.75 | .75 | .75 | .75 | .75 |
| p = 1 (reversal) | .753903 | .756678 | .757989 | .757992 |

[Exact-count rates, rounded for display](evidence/paired-rates.csv).
The success gain vs the specified sector-wise unit MWPM is positive
for **every** 0 < p < 3/4, not just the sampled points. At p = 1%
the relative failure reduction is **39.8590%**, absolute reduction
0.000065589. There is a sign reversal for p > 3/4. This is *not* a
surface-code threshold, an all-syndrome optimality claim, or a result
for imperfect measurements or arbitrary correlations.

## Why three faults suffice to build most of the policy

In a sector, check outcomes and the parity on line zero specify a
stabilizer class. Use the sector unit-matching choice as origin; its
minimum weights of opposite parity cannot tie. Each of 4,096 sector
labels is checked against the independently computed policy. A pair
of syndromes s and two logical bits h specifies one of four joint
classes v. Let Nⱼ(v) count exactly j non-identity **sites**. A Y is
one fault, not two. Enumerate 64,876 patterns through weight three.
There are 38,252 distinct syndromes in this set:

1. Keep the unique required class on the 2,124 syndromes reached
   through weight two. This preserves the proved correction radius.
2. For the 36,128 other syndromes maximize N₃. Preserve the original
   choice on ties where possible. This changes 1,772 decisions.
3. There are 432 tied leading contests, with only one rival each.
   Break ties at N₄, preserving the previous choice for a remaining
   tie. This changes another 80 decisions and corrects another 336
   four-fault patterns without sacrificing a triple. For a syndrome
   outside this set Paired uses the old sector policy.

The compiler gets N₄ without enumerating four faults. Write e for any
of the 75 single-site Pauli events and σ for its joint label map.
Counting deletions, changes to one of two other nonidentity types, and
insertions at an unoccupied site gives

    Σ_e Nⱼ(v XOR σ(e))
       = (j+1) Nⱼ₊₁(v) + 2j Nⱼ(v) + 3(26−j) Nⱼ₋₁(v).

Parallel labels count separately. For j = 3 subtract 6N₃ + 69N₂,
then divide by four. The compiler checks integrality. This counting
identity is not a claim to have invented weight enumerators.

## A posterior certificate including all higher weights

On all 38,252 covered syndromes the selected logical class is a
posterior maximizer for **0 < p ≤ 3/94**. This is a sufficient range,
not a sharp boundary. Coverage at p = 1% is **at least 99.989307%**:
even the probability of at most three faults suffices. This is a
coverage statement, not a success probability.

* Put t = x/y ≥ 91 and Mⱼ = maxᵥ Nⱼ(v). The measured M₃ is 18.
  The recurrence gives M₄ ≤ floor(75·18/4) = 337 and
  Mⱼ₊₁ ≤ 15 Mⱼ for j ≥ 4.
* For a required class there is no rival at orders 0–2. In units of
  a single two-fault pattern any rival has mass at most
  18/t + 337/[t(t−15)] < 1.
* In the 107,952 strict three-fault contests a rival has N₄ ≤ 24 by
  the finite check. Trailing by at least one triple, a rival can
  gain at most 24/t + 15·337/[t(t−15)] < 1 triple of posterior
  mass from all higher orders combined. At t = 91 the numerator is
  6,879 vs a denominator of 6,916.
* For the 432 ties, compare the **full** spectra of both competitors.
  Shift t = 1+u. The polynomial difference in favor of the selected
  class has nonnegative coefficients in u throughout all 108 symmetry
  orbits. For 128 decisions the full spectra are identical. Among the
  others, 80 switch at order four; the original winner survives with
  lowest strict advantage at orders four (188), five (28) or six (8).
  Keeping earlier choices in the last cases works on this patch;
  it is not a theorem for arbitrary decoders.

## From 1,852 changes to 2,024 bytes

A quarter turn with X/Z interchange maps the pair (a,b) to
(b,reverse₁₂(a)) in this orientation. Half-turning complements the
logical line choice in a sector exactly when syndrome parity is odd.
The **delta** relative to that sector's unit choice only swaps
components. The canonical key is the least packed rotated pair. Of
470 changed orbits, 14 have size two and the others size four.
A full 24-bit permutation groups 18-bit suffixes into 64 buckets of
at most 12. Comparisons use all key bits, not fingerprints.

| Resident bytes | Compact | Two independent probes |
|:--|--:|--:|
| Unit choices | 260 (2,080 reversal orbits) | 512 |
| Delta data | 940 low bytes + 236 packed upper/tag bytes | 16,384 |
| Directory / seeds / alignment | 68 | 8 |
| ALU implementation | **1,504** | **16,904** |
| Add tensor stencil (512 weights + 8 scale bytes) | **2,024** | **17,424** |

See [the matched GPU comparison](DEVICE.md) for the six-arm harness.
The larger contender stores both candidate positions for lookup as
two fixed hash functions with one resident word per occupied key, no
probe loop and full tags. Assignment is bounded, deterministic and
offline. A flat joint two-bit selector would be 4 MiB. The tensor
implementation issues one scaled 16×8×64 warp instruction per 16
pairs followed by logical selection. These figures describe device
data referenced by each arm; no claim of automatic cache residency.

## Independent checks and scope

* [Generator and classifier](paired.cpp) vs [packed images](paired.h):
  16,777,216 input pairs, checking the full frame, not just a logical
  bit. One changed low byte must actually change outcomes. The
  [release and sanitizer output](evidence/paired-replay.log) is for the
  table construction, exhaustive parity and integer transform path.
* [Changed classes](evidence/paired-gain.log) and [leading ties](evidence/paired-ties.log)
  enumerate 2²⁴ stabilizer translations per class offline. The counts
  sum to 2²⁴ and match the independently generated low weights.
* A different route starts from **the implemented logical corrections**.
  Expand each changed indicator in the three nontrivial logical signs.
  Take a 24-bit Walsh transform of each signed difference. For a
  character nontrivial at k sites, the product-noise expectation in
  homogeneous coordinates is (x−y)ᵏ(x+3y)²⁵⁻ᵏ. Weight by the integer
  character sums and divide by 2²⁶. This uses 32 MiB of offline
  transform scratch, **not** a resident decoder lookup. Both methods
  agree in all 26 integer coefficients; [zero-remainder checks](paired.py)
  precede any floating-point conversion. The methods share the patch
  and sector convention, not their calculations of the gain.
* The resulting success gain is
  **y³(x−y)⁵ Q(x,y)** with Q homogeneous of degree 17 and all 18
  coefficients strictly positive. See [the coefficients](evidence/paired-check.log).
  The sign holds for real probabilities by elementary multiplication.
  [Paired.lean](Paired.lean) proves the coefficient identity and signs
  for all nonnegative *integer* masses, hence all rational probabilities,
  plus the conditional tail bounds. **Lean does not generate the
  empirical coefficient list or certify the C++ enumerator.**
* Reproduce on Linux with `./run.sh paired` and `./run.sh lean`. The
  exact-rate calculation takes the separately measured sector, UF and
  majority spectra from [classical.json](evidence/classical.json);
  use `./run.sh classical` to regenerate those external baselines.

This is a fixed-patch **Rediscovery + Extension**, not priority for
joint decoding. [Delfosse & Tillich](https://arxiv.org/abs/1401.6975)
already exploit X/Z correlations. [Bravyi, Suchara & Vargo](https://arxiv.org/abs/1405.4883)
address exact or approximate maximum-likelihood surface-code decoding
under different models. [Criger & Ashraf](https://arxiv.org/abs/1709.02154)
study multi-path summation for depolarizing noise. This experiment
instead quantifies a small specific correction to the unit rule, with
an all-rate signed difference and a failure case.
