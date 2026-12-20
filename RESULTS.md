Copyright (c) 2026 Keven Crick · Apache-2.0

# Stripe | measurements and decisions

**Keep the recovery theorem. The tensor rule loses on quality to MWPM.**
The 520-byte circuit and the strongest 512-byte lookup implement
different selection rules. A speed comparison must include both the
lookup version of the same rule and that stronger opponent.

A different **classical** [five-round policy](FRONTIER.md) can improve
matching itself by correcting how it breaks ties. Do not combine that
accuracy with a timing for Stripe or Quiet. The [bounded metric
continuation](BRIDGE.md) checks whether the matcher is necessary outside
that policy's domain. [Device classifier measurements and a failed initial
run](ORDER.md) cover the *partial* 6 KiB implementation only.

Under [joint site depolarization](PAIRED.md) a 1,504-byte selector
can instead change two logical bits together. At p = 1% the result is
0.0000989635 rather than 0.0001645525 for the same independent sector
matching baseline. The quality change is in the selector, not the
tensor instruction. The formula reverses sign above p = 75%.

[The full-posterior reference](OPTIMUM.md) puts numbers on the residual:
32,024 B with the stencil gives 0.00008984364 at the same 1% rate,
versus 0.00008942266 for the unrestricted optimal lookup. That is
45.40% fewer logical failures than independent unit matching and
0.471% more than optimal. [Exact rates](evidence/optimum.csv).

## Verified on Linux x86-64

* [Lean log](evidence/proof.log): 4.37.0 fresh replay, pure Init,
  no custom postulates. The two-site theorem is for an ideal readout.
  `Switch.bracket` decides the two signs on the concrete exceptional
  polynomial. The counting and syndrome association are independently
  computed, not derived in Lean.
* [C++ release and sanitizer](evidence/cpu.log): rank 12 per sector,
  144 commutation checks, 0 differences across all 16,777,216 paired
  syndrome words. Peak accumulator 292. A weight-byte mutation,
  scale-byte mutation and row swap change 2,048, 3,840, 2,048 of
  4,096 sector decisions on the tested lane.
* [Static CUDA 13.0.88](evidence/sass.log): nine kernels on each of
  sm_120a and sm_121a. One scaled instruction in each stripe16 mode;
  25 / 29 registers, no stack, spills, local instructions, POPC or FTZ.
  The one-round path packs 16 shots per warp, the five-round path 8.
  These are static checks, not timing measurements.

The [five-round study](FIVE.md) adds a clean-center theorem and
paired noise curves. It corrects 110,782/110,782 spacetime patterns
through weight two and misses 1,843,000 at weight three. Even with
the temporal improvement it is behind spacetime matching.

## Single-round quality

All 2,776 physical Pauli patterns of weight 0, 1 or 2 are corrected by
every tested policy. The lowest-weight uncaught failures are not rare *conditional
on weight three*:

| decision rule | triple failures / 62,100 | independent XZ at 1% each | total depolarization 1% |
|---|---:|---:|---:|
| Stripe | 19,400 | 0.0020595491 | 0.0006270356 |
| C++ UF | 6,475 | 0.0007315722 | 0.0002232925 |
| unit MWPM | 4,672 | 0.0005426224 | 0.0001645525 |

[Seven-point exact-count curves](evidence/rates.csv) from 0.0001 to
0.01, [raw counts, versions, witnesses and timings](evidence/classical.json).
These are calculated probabilities for the specified phenomenological
models, not a Monte Carlo estimate or physical fault-injection study.
The fixed-size compiled minimum-weight choice agrees with unit MWPM
across all sector syndromes. The earliest posterior reversal under independent
flips is bracketed near **0.0264022273422851379**, with eight witnesses
and 4,088 other syndromes covered by a much simpler inequality.
See [analysis](POLICY.md) and [certificate output](evidence/policy.log).

## Classical timing

[CPU timing summary](evidence/classical.csv), 20 samples per arm and
case, 96 MiB pressure. Median ns per **pair**; single vs batched
latency is not interchangeable. Clock and language boundaries differ.

| arm | dense B=1 | dense B=65,536 | independent 1% B=65,536 |
|---|---:|---:|---:|
| C++ Stripe SWAR | 298.0 | 0.76 | 0.80 |
| C++ Stripe 8 KiB LUT | 251.5 | 1.13 | 1.10 |
| C++ UF | 1,014.0 | 401.32 | 13.26 |
| C++ minimum-weight 512 B policy | 285.5 | 2.15 | 2.84 |
| PyMatching 2.4.0 batch API | 50,136.5 | 3,498.62 | 291.58 |
| PyMatching logical bit only | 42,148.0 | 3,444.77 | 152.91 |

The realistic sparse input markedly helps UF and matching. Unlike
the fixed tables, those implementations can handle larger problems.
Do not divide the Python call time by a specialized native function
time and call that a general algorithmic speedup.

## Physical sm_120a: keep the stronger direct opponents

One discrete NVIDIA RTX 5070 Ti, reported L2 48 MiB, CUDA 13.0. Matched
resident 32-bit frame interfaces. Independent 96 MiB sweeps; these apply
pressure and do not prove cache residency. Forty samples per arm,
alternated and rotated. Full graph event median in µs, not a per-shot
latency obtained by dividing a throughput test:

| history | B | FP4 MMA | fastest equivalent | best / FP4 MMA |
|:--|--:|--:|--:|--:|
| 1 | 1 | 2.992 | 2.656 SWAR | 0.888 |
| 1 | 4,096 | 2.832 | 2.976 bit LUT | 1.051 |
| 1 | 65,536 | 4.608 | 3.392 bit LUT | 0.736 |
| 5 | 1 | 2.768 | 2.720 SWAR | 0.983 |
| 5 | 65,536 | 6.928 | 4.944 bit LUT | 0.714 |

The scaled arithmetic path had a lower median in 7/38 cells, tied one,
and lost 30. Only three wins also held for both relative-order strata
and arithmetic means. Only B=4,096 single-round cleared 3% across
all those comparisons. An isolated result is not a deployment crossover.
The 512-byte stronger logical rule has different outputs and is reported
separately. [All matched physical results on both Blackwell targets](CROSS.md).

On device, all 16,777,216 one-round syndrome pairs passed for all five
arms against their own specifications. All 524,288 checked raw FP32
outputs matched exactly, maximum 292. Weight-byte, scale-byte and row
mutations caused 16,384 / 65,536 / 32,768 differences; restoring the
image caused zero. Five-round device checks use controlled history
batches at each tested shape; exhaustive fault checks are CPU results.

[Raw device log](evidence/sm120a-stripe.log) ·
[per-cell table](evidence/sm120a-stripe.csv), reproducible with
`python3 -B summary.py LOG`. Host includes graph submission through
synchronization. Reported p99 is the maximum over 40 observations.

## Native sm_121a

One NVIDIA GB10. All 16,777,216 syndrome pairs passed. Five strict
tensor median wins, three equal medians, thirty losses in the 38-cell
pressure sweep. One win survived all five timing summaries, none
cleared +3% on all five. The 4,096-shot one-round case that cleared
that bar on the RTX 5070 Ti reversed here (4.352 µs tensor vs 4.112
SWAR). **No portable crossover demonstrated.** The GB10 run used
explicit setup ordering; the original sm_120a tensor run is from before
that host ordering clarification and had no observed parity failures.
Both builds were audited after the clarification. See also the
[separate classifier and its setup-order failure](ORDER.md).

## RTX 5070 Ti repeat after explicit stream ordering

[Independent ordered run](evidence/sm120a-ordered-stripe.log) ·
[40 paired sweeps](evidence/sm120a-ordered-stripe.csv). Same 38 shapes,
one graph per timing with a separate 96 MiB pressure pass. **The one
seemingly promising primary point did not reproduce.** One round,
4,096 shots: 2.896 µs FP4 MMA vs 2.592 SWAR, median ratio 0.895,
paired 0.922. Even the relative-order splits straddled 1.0 (1.027
and 0.856). Only four of 38 tensor medians were strictly lower in this
repeat; no case won on all five summaries. The 16,777,216-pair check
and all mutation controls passed. Keep the original and repeated
measurements separate; this comparison cannot attribute any particular
timing change to the ordering fix.
