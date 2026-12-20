# Five intervals on the rotated 25-site memory

Copyright (c) 2026 Keven Crick. SPDX-License-Identifier: Apache-2.0.

Run from `source/timed`, next to `source/classical/compare.py`, with
Python 3.10+, PyMatching 2.4.0, NumPy 1.26.4 and SciPy 1.11.4.
No compiled oracle library is needed. This measures **logical failures**,
not decoder time.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B curves.py \
    --shots 1000000 --chunk 65536 --seed 251735 > curves.json
```

## Experiment and decisions

Each paired shot draws independent X and Z components. Per component the
173 independent Bernoulli(p) locations are 25 data sites in each of five
intervals, plus 12 check readouts at each of times 1–4. Data errors
accumulate by XOR. Start clean (y0 = 0) and read y5 perfectly **after**
the fifth data interval. The measured y1…y4 include their readout flips.
This is phenomenological noise, not a circuit model or a threshold study.

All methods receive the same realization. In the component's orientation
the logical observable is parity along i=0; Z rotates the data coordinates
as in the single-readout comparison. The final correction is specified by
the three four-bit prefix parities of y5 and one predicted logical bit.
All 8192 canonical outputs are checked against their syndrome and parity;
the simulation need only compare the logical bits.

* End-only predicts h(y5). Quiet takes a=y2 when y1=y2=y3, else a=y3
  when y2=y3=y4, else zero, and predicts h(a) XOR h(y5 XOR a).
  Equality is over all 12 bits and the cut is per component. The stripe
  majority and the minimum physical Hamming weight rules are each used
  for both policies. The latter's one-round PyMatching decisions are
  checked against exact weight counts for all 4096 syndromes.
* The full-history baseline uses [PyMatching sparse blossom](https://doi.org/10.22331/q-2025-01-20-1600)
  with 60 detectors: bit 12(t−1)+j represents check j of yt XOR y(t−1).
  A data fault is a spatial edge at t (possibly to boundary), carrying
  its line parity as observable. A measurement fault is a vertical edge
  from t to t+1 with no logical effect. Unit weights minimize fault
  count; identical boundary edges with the same observable are represented
  once in the graph but sampled separately. This gives 105 spatial and
  48 temporal edges. This is not a posterior-mass decoder.

## Reading the JSON

* `component_exhaustive` enumerates **all** physical supports of weights
  0, 1, 2 and 3, including coincident detector signatures. The two
  orientations have identical column multisets. Any failure at weight
  ≤2 stops the run. These counts concern one component; a paired shot
  succeeds iff both components succeed.
* The default is four million paired shots, one million per p. Each
  component, rate and chunk draws K from Binomial(173 × chunk size, p)
  and scatters a uniform K-subset without replacement. This samples
  independent Bernoulli locations without a dense fault matrix. Separate
  PCG64 streams use [seed, p × 10000, component index]. Keep the NumPy
  version and chunk size fixed for reproducibility.
* `failed_pair` counts the union of X and Z failures. Intervals are
  marginal two-sided 95% Wilson intervals, not simultaneous or paired
  difference intervals. Zero sampled failures does **not** imply zero
  risk. `pair_failure_mask_counts` counts all joint method outcomes
  (bit order in `mask_bits_low_first`); discordances count shots on
  which exactly one method in a named comparison failed.
* For sparse tails, `weight3_pair_bounds` are deterministic truncation
  bounds, **not** confidence intervals. With m weight-three misses, a
  component's risk lies between L=m p³(1−p)¹⁷⁰ and L+Pr[Binomial(173,p)≥4].
  Apply r ↦ r(2−r) to each endpoint. For `exact_end_pair`, end-only
  ignores readout noise and each site's final error probability is
  (1−(1−2p)⁵)/2; evaluate the one-round weight counts at that probability
  and combine independent components. These analytic calculations use
  rational arithmetic until conversion to JSON numbers.
