Copyright (c) 2026 Keven Crick · Apache-2.0

# Joint decoding on the device

[Paired](PAIRED.md) and [Ridge](OPTIMUM.md) change logical decisions.
This experiment changes **only the implementation within each fixed
decision policy**. It is separate from the original [Stripe measurements](CROSS.md).
None of these timings includes host selection of the policy, acquisition
of physical measurements, a noisy decoder cycle or a quantum processor.

* **compact** (1,504 B) and **probe** (16,904 B) implement the same
  Paired rule. The latter pays for two independent loads, with no
  search loop. **ridge** (31,504 B) implements the four-fault extension.
  Each arm returns the **whole** canonical pair of 13-bit frames.
  Scalar constructs the twelve prefix bits in each orientation using
  packed shifts and XOR. Its matched _dot arm uses exactly one
  block-scaled FP4 MMA (16×8×64) per 16 paired shots and 520 more bytes. Dynamic scale
  and weight loads, no extra lookup of a precomputed full frame.
* [Static audit](evidence/paired-sass.log): CUDA 13.0.88, both
  architectures. The binary includes one scalar and one tensor
  instantiation per selector, plus one cache-pressure kernel. No
  local stack, spills, LDL/STL, POPC or FTZ. These weights and selectors
  are read through device pointers, not asserted to be resident in L1.
* [Harness](duo.cu): all 2²⁴ syndrome pairs, all six arms. Compare
  each frame against its host selector. Separate one-byte weight,
  scale and dictionary controls, row swap, restoration. The compiler
  compares both packed selectors to independent offline decisions so
  a shared host and device unpack bug is not the only test.
* Cold pressure: a disjoint 96 MiB read/write before each timed
  single CUDA Graph invocation. Trials rotate starting arm and reverse
  order every other repetition. Device events and host submit-to-sync
  are separate. Inputs are already on device. p99 at n=24 is the
  observed maximum, not a population tail estimate. The program logs
  every interval and launch order. No pressure pass proves eviction.
* Workloads: deterministic scrambled syndrome pairs (uniform-style,
  not the correctness enumeration), a deterministic p≈1% depolarizing
  timing fixture, and the 1,852 Paired overrides repeated in order.
  The latter is an intentionally adverse distribution, not sampled
  from the physical model. Small batches use prefixes, not a separately
  drawn distribution per trial. See the [CSV reducer](duo.py) for
  mean, median, p99, throughput, ratio of medians, median of paired
  ratios and both order strata. Above one favors the tensor arm.
  The fastest Paired scalar may differ from its same-layout scalar;
  do not compare Ridge as if it implemented Paired.

## Matched measurements

Both GPUs returned the expected pair on **every one of 16,777,216
inputs in all six arms**. The weight, scale, dictionary and swap
controls changed 16,110 / 64,996 / 4 / 16,436 results respectively
on each GPU; restoration had zero mismatches. These are checks of
implementation parity, not counts of logical failures.

Device event medians (µs per batch, scalar / tensor), p≈1% timing fixture:

| GPU | B | Compact | Two-probe | Ridge |
|:--|--:|--:|--:|--:|
| RTX 5070 Ti | 1 | 3.296 / 3.424 | 2.848 / 3.440 | 3.120 / 4.032 |
| | 64 | 3.440 / 4.208 | 2.880 / 3.328 | 4.240 / 4.752 |
| | 4096 | 3.328 / 4.464 | 3.184 / 4.272 | 4.272 / 4.576 |
| | 65536 | 4.624 / 6.032 | 3.888 / 5.088 | 4.816 / 6.768 |
| One NVIDIA GB10 | 1 | 4.192 / 4.240 | 4.096 / 4.240 | 4.336 / 4.576 |
| | 64 | 4.240 / 4.512 | 4.192 / 4.256 | 4.592 / 6.144 |
| | 4096 | 4.352 / 5.904 | 4.176 / 4.496 | 5.808 / 6.192 |
| | 65536 | 7.728 / 9.552 | 7.808 / 9.168 | 7.744 / 10.672 |

**Use scalar assembly for this stencil.** Across the three fixtures ×
four batch sizes × three implementations, only 3/36 and 1/36 tensor
medians respectively were below the corresponding same-layout scalar.
Allow either scalar implementation for Paired, but only Ridge against
Ridge, and those counts drop to 1/36 and 0/36. This experiment is
in addition to, not included in, the 38 layout comparisons in CROSS.
The logical accuracy gains reported in [CORRELATED](CORRELATED.md)
depend on the selector, not on using a tensor instruction.

[sm_120a raw](evidence/sm120a-duo.log) · [summary](evidence/sm120a-duo.csv) ·
[sm_121a raw](evidence/sm121a-duo.log) · [summary](evidence/sm121a-duo.csv).
