Copyright (c) 2026 Keven Crick · Apache-2.0

# Same comparison on two physical chips

NVIDIA RTX 5070 Ti (sm_120a, x86-64) and one NVIDIA GB10 (sm_121a,
native aarch64). See [Results](RESULTS.md) for the scope of each
baseline. Separate 96 MiB pressure sweeps, one launch, identical
contracts and shapes. Compare paths **within** a device; clocks,
hosts and platform latencies are not controlled between devices.
These are not server-throughput or energy comparisons.

Each entry is best equivalent non-tensor median time divided by
scaled tensor median time. Above one favors the tensor path.
**W/T/L** = count above / equal / below one on device-event medians.
**Stable** requires all five comparisons (ratio of medians, paired
median, both relative-order groups, ratio of means) above one.
**+3%** requires all five above 1.03. These descriptive screens
are not significance tests. The same shape must pass on both
architectures for the final column.

|Fixture · output|Cells|120a W/T/L|Stable · +3%|121a W/T/L|Stable · +3%|Both +3%|
|:--|--:|--:|--:|--:|--:|--:|
|history · 1|19|4/0/15|2 · 1|3/1/15|1 · 0|0|
|history · 5|19|3/1/15|1 · 0|2/2/15|0 · 0|0|

## Endpoints

Tensor / fastest equivalent in µs, then the ratio as defined above.
The winning competitor may differ by shape. M=1 unless testing multiple
tree nodes. See CSVs for means, p99 and all intermediate cells.

|Fixture · output|B|M|120a µs|121a µs|
|:--|--:|--:|--:|--:|
|history · 1|1|1|2.992 / 2.656 swar (0.888)|4.368 / 4.448 swar (1.018)|
|history · 1|256|1|2.848 / 2.912 swar (1.022)|4.032 / 4.048 lut (1.004)|
|history · 1|65536|1|4.608 / 3.392 bitstripe (0.736)|7.664 / 6.688 swar (0.873)|
|history · 5|1|1|2.768 / 2.720 swar (0.983)|4.432 / 3.296 swar (0.744)|
|history · 5|256|1|3.408 / 3.104 swar (0.911)|4.192 / 4.192 swar (1.000)|
|history · 5|65536|1|6.928 / 4.944 bitstripe (0.714)|16.272 / 13.424 bitstripe (0.825)|

## All cases clearing +3% on at least one chip

|Fixture · output|B|M|120a µs|121a µs|
|:--|--:|--:|--:|--:|
|history · 1|4096|1|2.832 / 2.976 bitstripe (1.051)|4.352 / 4.112 swar (0.945)|

## Evidence

* history 120a: [summary](evidence/sm120a-stripe.csv) · [device log](evidence/sm120a-stripe.log)
* history 121a: [summary](evidence/sm121a-stripe.csv) · [device log](evidence/sm121a-stripe.log)
