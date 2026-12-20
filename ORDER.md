Copyright (c) 2026 Keven Crick · Apache-2.0

# A failed device check and the setup-order fix

The initial sm_120a launch of the **separate** 6 KiB ALU classifier
failed its output comparison at B=65,536, rate 1 in 10,000. The two
smaller sizes had passed. The old assertion compared every active byte
and every guard in one expression and did not log the earliest differing
index or value. That run is a failure. Do not infer which particular GPU
operation interleaved from a bare comparison failure.

The old test submitted a host upload and an output sentinel fill in
the default stream, then launched a graph on a **nonblocking** stream.
That program lacks a required setup dependency. Host return from a
memset or staging operation is not a device completion proof. See the
[CUDA 13 runtime synchronization rules](https://docs.nvidia.com/cuda/archive/13.0.0/pdf/CUDA_Runtime_API.pdf#page=35)
and [default stream ordering](https://docs.nvidia.com/cuda/cuda-runtime-api/stream-sync-behavior.html).

In [router.cu](timed/router.cu), the wash initialization, decision
image, detector uploads, guard fills and graph launch are now ordered
in the **same stream**. The input is not reused until the previous
launch completes. The check logs nominal, sentinel and guard
mismatches independently, including the earliest failure. No delay,
retry, threshold change or dropped shape. The pressure sweep finishes
before the event pair. Costs do not include host lookup or PCIe copy
time. The retained original sm_120a **tensor** timings are from the
separate bench harness; in that harness the source now makes completion
of setup explicit as well, outside the measured interval.

## Corrected device result, RTX 5070 Ti

[Samples and parity](evidence/sm120a-route.log) ·
[means, medians and p99](evidence/sm120a-route.csv).
Zero nominal, sentinel or guard differences in the 12 fixture cells.
The additional 65,536 inputs cycling through **all 1,792** contested
signatures agreed. A single policy-byte change altered 18 results on
the separate negative-control input.

B=65,536; 24 trials per cell with one graph invocation each, 96 MiB
pressure. Values in microseconds, p99 here = observed maximum.

|Per-location p|Sent to matcher|Event mean / median / p99|Host mean / median / p99|
|---:|---:|---:|---:|
|0.0001|0|4.960 / 4.800 / 8.896|8.430 / 8.320 / 12.180|
|0.001|12|5.083 / 4.944 / 6.400|8.656 / 8.480 / 9.950|
|0.01|6,944|5.243 / 5.056 / 6.560|8.760 / 8.600 / 10.100|
|0.05 (stress)|63,633|5.940 / 5.904 / 7.456|9.611 / 9.915 / 10.960|

B=1 is not this figure divided by 65,536: at the lowest rate the
single-shot wall median was 6.200 µs and p99 was 109.840 µs. This
is the fast partial witness, **not** the CPU complete witness or the
bounded detector matching step. The GPU output is two bits stored in
one byte per component (decision, request-matching); the classifier
neither gathers the remaining rows nor runs the matching solver.

## Native AArch64 · one NVIDIA GB10

[12-cell CSV](evidence/sm121a-route.csv) ·
[raw events and parity](evidence/sm121a-route.log). Corrected stream
order. All three sizes × four rates passed nominal and guard comparisons.
All 1,792 disputed histories were included in a separate 65,536-item
parity check. Changing one policy byte changed 18 outputs.

At B=65,536, device mean/median/p99 in µs and wall mean/median/p99,
with residual calls **not** included:

| p | Need matcher | Device | Wall |
|:--|--:|--:|--:|
| 0.0001 | 0 | 9.109 / 8.720 / 11.424 | 12.162 / 11.856 / 13.488 |
| 0.001 | 12 | 9.819 / 9.744 / 10.464 | 12.957 / 12.920 / 13.600 |
| 0.01 | 6,944 | 10.040 / 10.128 / 10.784 | 13.165 / 13.256 / 13.872 |
| 0.05 stress | 63,633 | 9.883 / 9.840 / 11.040 | 13.076 / 13.008 / 14.128 |
