# Classical comparison: rotated 25-site memory

Copyright (c) 2026 Keven Crick. SPDX-License-Identifier: Apache-2.0.

**Independent verification.** Existing methods, not new decoder algorithms:
[Delfosse & Nickerson, union–find](https://doi.org/10.22331/q-2021-12-02-595),
[Higgott & Gidney, sparse blossom](https://doi.org/10.22331/q-2025-01-20-1600).
The [PyMatching batch API](https://pymatching.readthedocs.io/en/stable/api.html)
takes little-endian packed syndromes. No library sources are included.

## Linux reproduction

From this directory, with Python ≥3.10, PyMatching 2.4.0, NumPy 1.26.4
and SciPy 1.11.4 installed:

```sh
set -eu
flags='-std=c++17 -O3 -march=native -Wall -Wextra -Werror -fno-exceptions -fno-rtti'
g++ $flags -DPATCH_MAIN -no-pie -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer patch.cc -o patch-san
./patch-san
g++ $flags -fPIC -shared -Wl,--as-needed patch.cc -o patch.so
ldd patch.so
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 compare.py ./patch.so --batch 65536 --sweeps 20 --pressure-mib 96 > comparison.json
```

Only the release library is timed. Optionally pin Python to one allowed
CPU, e.g. via taskset. Set --sweeps 0 for counts and curves only.
Keep compiled files out of the source distribution.

## Scope

* One ideal readout after data noise. No faulty readout or gates, history,
  threshold estimate or circuit-level inference. Same geometry in each
  orientation: site i+5j maps to j+5(4-i) in the Z slot. Every shot is
  **two** 12-bit syndromes, input and output in pairs of 16-bit slots.
  A 13-bit output consists of three four-bit prefix parities and the
  predicted parity of the error along i=0. It determines a correction:
  embed the three prefixes on i=1…4 of j=0,2,4; if the high bit is set
  toggle all five sites of j=0. This canonical representative need not be
  the raw minimum-weight correction.
* UF grows every odd cluster not touching the common virtual boundary by
  half an edge at once. Edges incident to two growing nodes receive two
  increments. A bitset quick-find keeps a spanning forest, ties by
  physical index. Real leaves peel inward. The zero and single-edge cases
  have direct solutions. No allocation in the hot loop or UF syndrome LUT.
  SWAR and the 8 KiB LUT both implement stripe majority.
* MWPM minimizes physical Hamming weight (unit edges, lowest-index of identical
  boundary edges; no degeneracy weighting). The physical graph output is
  checked for minimum weight against integer counts, for every syndrome.
  A second graph carries the canonical output bits as edge labels so the
  timed API returns the same representation directly. The observable-only
  graph `mwpm_bit` is a separate, cheaper output contract. Check all native
  outputs and all expanded representatives for all 4096 component inputs.
  Differences in logical choices between methods are not implementation
  mismatches.
* `mwpm_compiled` is the independent fixed-size specialization, not
  the PyMatching implementation. Starting with zero distance at the
  vacuum and 26 elsewhere, process all 25 columns. For each pair of
  states differing by that column retain the smaller of each current
  cost and its partner plus one. Store which endpoint logical class
  is cheaper for each syndrome. The resulting 512-byte policy has
  exactly the same output as unit-weight MWPM on all 4096 component
  inputs. Its one-time construction is excluded, like graph creation.
* Timings: one untimed call followed by alternating order; a full read/write
  sweep of the pressure array before **each** call, outside the clock.
  Pressure is not proof of cache eviction. Native C++ uses CLOCK_MONOTONIC
  around dispatch and decode into existing storage, excluding ctypes.
  PyMatching times the Python decode_batch call including output allocation,
  not graph construction. All methods exclude input generation and result
  checks. Single-shot uses scramble(1); dense batch uses scramble(0…n−1)
  truncated to two 12-bit inputs. The sparse batch samples independent
  Bernoulli(0.01) X and Z data faults with seed 25015. Only timings use
  sampled noise. No subtraction of clock overhead; single-shot figures
  include timer noise. No claim that CPU and GPU clocks or host/API costs
  are interchangeable.

## Exact curves

For each of the 25 sites, update integer counts by Hamming weight and
the 13-bit (syndrome, true observable) state. A wrong class means
logical failure. For independent X and Z faults with rate p **each**,
one-component risk r gives pair risk r(2−r). The MAP floor separately
chooses the more probable class for each syndrome and p; it is a quality
bound for this model, not a timed implementation.

For depolarization, p is **total** nonidentity probability and each of
X,Y,Z has probability p/3. Do not multiply marginal success probabilities.
Let A and B be +1 on correct component decisions, −1 otherwise. Expand
the predicted signs over 12 syndrome bits by an unnormalized Walsh
transform; multiplying by the true sign adds the line observable to each
support. A product term of A·B with union support k has generating
polynomial (x+3y)^(25−k)(x−y)^k: an active site has one commuting and
two anticommuting nonidentity labels. Group all 4096² term pairs by k,
normalize by 4096², then use (3−2E[A]−E[AB])/4 for pair failure by symmetry.
Extract exact miss counts by weight, verified through weight three by
direct physical enumeration. Evaluate with rational x=1−p and y=p/3;
only the displayed rates are rounded. JSON arrays of counts run from
weight 0 through 25; use integer-preserving readers.
