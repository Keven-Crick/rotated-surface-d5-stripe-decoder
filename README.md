# Exact selectors for the distance-5 rotated surface code

**Version 1.0.0 · DOI: [10.5281/zenodo.25457922](https://doi.org/10.5281/zenodo.25457922)** ·
Keven Crick (ORCID [0009-0005-1705-5205](https://orcid.org/0009-0005-1705-5205)) · Apache-2.0

Line-parity recovery, certified correlated lookup selectors and a dual-ISA
Lean 4 replay for the 25-qubit rotated surface-code patch of distance 5.
The full scientific paper is [paper/main.pdf](paper/main.pdf)
(source [paper/main.tex](paper/main.tex)).

| Category | This package |
|:--|:--|
| Original Discovery | None claimed. |
| Formalization | Decoder-specific pure-`Init` Lean 4.37.0 certificates (19 modules + generated `Emitted.lean`); not claimed as a category priority (see Lean-QEC, QECLean). |
| Rediscovery + Extension | Line-parity recovery, compact joint selectors (Paired, Ridge, Shelf), exact Walsh spectra against the unrestricted optimum, sharp screens. |
| Independent Verification | Matched comparisons with PyMatching 2.4.0 (unit and correlated) and C++ union-find; negative timing result for FP4 tensor arithmetic. |
| Compounding Leverage | The exact-optimum machinery and the weight-three screen apply to any decoder evaluated on this patch and channel. |

Priority is unassessed. Dated prior-art audit: [STAGE0_AUDIT.md](STAGE0_AUDIT.md)
and [PRIOR.md](PRIOR.md). Measurements: [RESULTS.md](RESULTS.md).

## Headline results (one ideal readout, single-site depolarizing, p = 1%)

| Decision on the same syndrome | Resident bytes incl. 520 B stencil | Logical failure (ppm) |
|:--|--:|--:|
| Independent unit MWPM | 1,032 | 164.55 |
| Correlated PyMatching 2.4.0 | graph + solver | 129.65 |
| Paired | 2,024 | 98.96 |
| Ridge | 32,024 | 89.84 |
| Shelf | 101,376 | 89.67 |
| Unrestricted syndrome-only optimum | offline | 89.42 |

* Weight ≤ 2 recovery for every Pauli error, formalized (`Stripe.correct_two`).
* Exact earliest MAP reversal of the 512-byte sector policy at p ≈ 0.02640222734 (`Switch.bracket`).
* Strict ordering Shelf < Ridge < Paired < unit MWPM for all 0 < p < 3/4 (`Paired`, `Tiers`).
* Sharp weight-three screen on 0 < p ≤ 0.01 (`Third.radius`, `Third.sharp`): a
  deterministic decoder missing ≥ 3,027 of 62,100 weight-three faults loses to Ridge at every such rate.
* Five-round phenomenological extension with a perfect final boundary ([FIVE.md](FIVE.md),
  [FRONTIER.md](FRONTIER.md), [BRIDGE.md](BRIDGE.md)).
* All 16,777,216 syndrome pairs pass on sm_120a and sm_121a; the tensor path is **slower** than
  scalar code in most matched cells ([CROSS.md](CROSS.md), [DEVICE.md](DEVICE.md)).

**Out of scope:** circuit-level gate noise, hook errors and circuit-level thresholds.
A fixed-patch resident lookup is not a general MWPM replacement.

## Verify locally (CPU only, no GPU)

```sh
sha256sum --strict --check SHA256SUMS
python3 repro/verify_all.py          # checksums, C++20 oracle + sanitizers, digests
python3 repro/verify_all.py --lean   # additionally Lean 4.37.0 + leanchecker --fresh
```

`verify_all.py` refuses to report PASS if the C++20 compiler (or, with `--lean`,
Lean 4.37.0) is missing, and compares the regenerated `bank.csv`, `decoder.dat`,
`ridge.dat`, `shelf.dat` and `Emitted.lean` against pinned SHA-256 digests that
were reproduced bit-identically on `x86_64` and `aarch64`. Allow several GiB of
RAM and tens of minutes. GPU, matcher and timing modes are listed below.
The dual-ISA certify receipt (verdicts and digests) is
[repro/receipts/lean_verification_receipt.json](repro/receipts/lean_verification_receipt.json).

## Citation

See [CITATION.cff](CITATION.cff). DOI: 10.5281/zenodo.25457922.

---

## Technical overview

**Contribution badge:** Rediscovery + Extension (engineering & selectors) /
Independent Verification (known matching and union-find baselines).
**Scope:** Ideal-readout single-round depolarizing channel on the rotated
25-site d=5 patch plus exact 0 < p ≤ 0.01 `Third.radius` + `Third.sharp`
(alongside the separate five-round phenomenological noisy-readout extension
with a perfect final boundary in FIVE.md, FRONTIER.md, and BRIDGE.md).
Circuit-level gate noise is explicitly out of scope. This covers **both** one ideal readout and a
[five-round variant](FIVE.md) with four fallible measurements and
a perfect final boundary. Neither experiment models gate-level noise.

1. A spatial rule without lookup tables corrects all Pauli faults of
   weight at most two, including Y. It uses one scaled tensor instruction
   per 16 complete shots (both sectors) followed by ordinary bit operations.
   It does **not** minimize logical failure.
2. Only the logical choice remains after canonicalizing the syndrome.
   A 512-byte classical policy implements the stronger minimum-weight
   choice. It agrees with the optimal logical posterior on a calculable
   interval of **independent component** error rates, with an explicit
   switch immediately above it. This finite opponent is not a scalable
   substitute for the circuit.

3. The five-round cut reuses exactly the same layer twice in parallel.
   It packs eight complete temporal shots into one scaled instruction.
   The theorem uses the clean center of three equal readings, not an
   assumption that all three are clean.

4. [Frontier](FRONTIER.md) is a separate **classical** five-round
   algorithm. A 6 KiB classifier selects a logical prediction or requests
   spacetime matching. It includes a time-sensitive decision table for
   1,792 ambiguous signatures and a certified finite-noise comparison.
   This is not an accuracy result for the tensor instruction.

5. [Bridge](BRIDGE.md) reuses the classical filter and adds a 180-byte
   description of the detector graph for cases outside its certified
   shell. It can decide a bit without choosing one particular matching
   when all optimal matchings agree. It calls the original solver if the
   decision is ambiguous. This is also a CPU result.

6. [Paired](PAIRED.md) reuses the prefix stencil and adds correlated
   logical decisions for **one ideal readout**. At 1% independent
   site depolarization it gives 39.86% fewer logical failures than
   unit sector MWPM. No speed result is implied by that reduction.

7. [Ridge, Shelf and the offline optimum](OPTIMUM.md) quantify the
   remaining error. At the same 1% rate, **32,024 bytes** close 99.44%
   of the gap from independent unit matching to the best syndrome-only
   decision for this channel. The 99 KiB image is a CPU comparator,
   not part of the device timing. The [joint GPU measurements](DEVICE.md)
   cover Ridge and both Paired implementations.

[Packed certificates](PACKED.md) bind the radius-two claim to the
actual selector fields for all four implementations. [Correlated
matching](CORRELATED.md) is the stronger classical comparator for
the one-round measurement. Against this stronger matcher at 1%, Ridge
prevents **30.70%** of its failures (98.95% of the gap to the optimum).
The [weight-three test](Third.lean) rules out rival decisions missing
at least 3,027 triples throughout 0 < p ≤ 1% on this channel.
The [measured tensor stencil](DEVICE.md) loses to shifts and XOR;
these improvements are in the selector, not the arithmetic.

## Reproduce

Bash, GCC with C++20, binutils, Python 3.10+ standard library and Lean
4.37.0 on little-endian Linux. CUDA modes require CUDA 13.0. Select an
idle matching device for live mode. The C++ correctness runners use
libc/libm only. Instrumented builds also require the sanitizer runtimes.

```sh
sha256sum --strict --check SHA256SUMS
./run.sh verify              # or separately: cpu, lean
./run.sh paired              # exact joint rate, spectrum and transform
./run.sh sky                 # offline full-posterior comparison
./run.sh certify             # proofs, sky, literal emitted selectors
./run.sh correlated          # full correlated matcher fitted at 1%
./run.sh refit               # refits at seven rates, through weight four
ARCH=121a ./run.sh duo_live  # or 120a; six joint kernels on three layouts
./run.sh classical           # full comparison, including frontier
./run.sh frontier            # just the five-round routing comparison
ARCH=121a ./run.sh route_live  # separate GPU classifier; does not run matching
ARCH=120a ./run.sh build     # x86-64, static audit
ARCH=121a ./run.sh build     # cross-target cubin, no GPU required
CUDA_VISIBLE_DEVICES=0 ARCH=120a ./run.sh live  # x86-64 discrete
CUDA_VISIBLE_DEVICES=0 ARCH=121a ./run.sh live  # native Linux AArch64, one sm_121a device
```

Each mode uses a temporary folder unless OUT is set. The modes
`classical` and `frontier` use comparison packages described in
[classical/README.md](classical/README.md), including PyMatching,
plus a nonallocating C++ union-find decoder. For `correlated` and
`refit` see [the additional dependencies](CORRELATED.md), including
Stim. No third-party implementation
or precompiled image is packaged.

## Spatial construction

Data coordinate (i,j) is site i+5j, 0 ≤ i,j < 5. One 12-bit component
syndrome has bits s[g,k] at 4g+k: 0 ≤ g < 3, 0 ≤ k < 4. The check spans
lines k,k+1 and transverse group g. At even k the groups are
{0,1},{2,3},{4}; at odd k they are {0},{1,2},{3,4}. Boundary checks
have weight two. For the second sector, turn the patch by a quarter
turn, (i,j) → (j,4−i). Rotating the checks gives the opposite
stabilizers. Each family has binary rank 12 and the families commute.
Supply both syndromes in their own orientation: X component in the low
half of a 32-bit word, Z in the high half. Unused bits are zero.

Write P[g,k] for the prefix XOR from gap 0 through gap k of group g.
Each group contains the unique even transverse site 2g for every gap.
Place P[g,k] on (k+1,2g). This cancels each syndrome, since successive
prefixes differ by s[g,k]. The XOR of the three P[g,k] equals the error
parity of line k+1 relative to line 0, because the groups partition
each gap. The five line parities are now known up to a common complement.
With at most two faults, at most two lines have odd parity. Therefore
set h when at least **three of the four** relative parities are one
(the fifth is zero). Toggle the full line j=0 when h=1. This adds no
syndrome and chooses the right logical class. The output word has the
12 prefixes plus h at bit 12. It specifies the full correction. Z uses
the inverse rotation for physical application.

Correction means equivalence **modulo stabilizers**, not identifying
a unique physical fault. For example, X at sites 0,1,2 gives a
weight-three failure. The residual 31 (X on 0..4) commutes with the
checks but lies outside the stabilizer span.

## One scaled tensor instruction

Each 16×8×64 tile has 16 activation-independent stencil rows, indexed
8h+2i+sector, h=0,1 and i=0..3. Column c=0..7 carries shots c and c+8.
The four 16-wide K bands are:

| band | entries per column | A scale | B scale | product |
|---|---|---:|---:|---:|
| 0 | four group-0 bits for each shot and sector | 2 | 1/2 | 1 |
| 1 | same, second group | 16 | 1/2 | 8 |
| 2 | same, third group | 128 | 1/2 | 64 |
| 3 | zero | 1/2 | 2 | 1 |

Compile +1 into nibble 2 and zero into nibble 0. The triangular row
selects bits 0 through i for its own shot half and sector from each
active band. For three counts a,b,c the accumulator is a+8b+64c.
Each count is at most four. No carries cross fields; bits 0,3,6 are
the parities. Partial sums lie in [0,292]. This is far below the
24-significand-bit FP32 writeback limit. The descriptor's separate
36-bit C alignment and 35-bit dot bound do not extend stored FP32.
All represented operands and products are powers of two or zero;
the scale words are loaded from device memory.

**Resident compiled parameters:** 16×64/2 = 512 E2M1 bytes and
two four-byte UE4M3 vectors shared by rows/columns = **520 bytes**.
No 2^24 joint table (64 MiB at four bytes/entry). One layer,
ceil(B/16) dynamically issued block-scaled FP4 MMA instructions (`mma.sync.aligned.block_scale`, 16×8×64) per one-readout batch including
both sectors. CTA size 128, four warps; empty warps return uniformly.
In/out words each cost 4B bytes. The debug path materializes all
eight FP32 values per shot outside timing. No explicitly allocated
shared memory. No claim that any particular cache line is resident.
Other arms, CPU enumerators and the 96 MiB pressure buffer are not
model weights. Logical image size is not traffic per instruction.

## Proof boundary

* `Stripe.lean` proves that the packed counts give the deterministic
  reference for every component input, the prefix bound and a binary32
  representability witness. `correct_two` constructs a product of
  opposite check generators for every allowed residual. `beyond` and
  `logical` exhibit and distinguish the lowest failing weight. Padding
  and duplicate positions are allowed in the two-site theorem.
* `Quiet.lean` proves the clean cut lemma, five-round recovery modulo
  two explicit products of stabilizers, and a four-event separation.
* `Odds.lean` proves the small-noise comparison used in
  [the policy analysis](POLICY.md). The exact histograms and endpoint
  certificate are checked separately. Pure Init. Fresh replay is Lean's
  checker, not a second independent kernel.
* Lean does not verify C++ layout, CUDA code, compiler output or
  hardware rounding. The CPU runner builds the physical checks, verifies
  rank and commutation, checks every pair of syndromes, enumerates Pauli
  faults through weight three and compares correctable residuals to the
  generated span. The GPU runner checks all paired input syndromes, all
  accumulator positions over 4,096 inputs each, partial tails and
  one-byte weight, one-byte scale and row-swap controls. No timing
  claim follows from SASS or from proofs.

## Benchmark contract

All GPU arms return the same canonical **format**. SWAR, an 8 KiB
16-bit lookup, a 512-byte bit lookup and E2M1 implement the **same
rule**. The 512-byte minimum-weight policy uses a different logical
decision; it is a quality competitor, not a bit-parity target for
Stripe. Both bit tables use the same kernel. The policy has 2^12 bits
per shared orientation and is not the table-free scaling design.

Each timed cell rotates five arms through all positions and their
reverse. There are 40 samples per arm; one CUDA graph launch each,
separate 96 MiB read/write pressure before every arm. This is cache
pressure, not guaranteed cold residency. Event and host submit-to-
completion times exclude pressure, transfers, proof, graph creation
and image setup; no claim of input-to-physical-correction latency.
Report event mean, median, p99, ratio of medians and median of paired
ratios. At 40 samples nearest-rank p99 is the maximum. CPU opponent
timing is separate. Python API timing, native function timing and a
resident GPU graph are not interchangeable. The one-round dense B=1 and B=65,536
input words match the CPU dense timing fixture. The independent-noise
timed fixture is CPU-only.

## Exact finite writeback

Run `./run.sh verify` for the host and proof checks. The source also
includes [Storage.lean](Storage.lean) and an [application](Writeback.lean)
of its rounding theorem to this workload. [Finite binary32 words](https://docs.oracle.com/cd/E19957-01/806-3568/ncg_math.html) are
decoded from a sign, an exponent field in 0..254 and a 23-bit fraction.
Values are compared in exact units of 2⁻¹⁴⁹, including subnormals.
Every signed integer of magnitude below 2²⁴ has an exact representation;
therefore **any nearest choice** has zero value error. This is stronger
than assuming that a fixed grid is exact. It is not an axiom about
silicon, a proof of floating-point support for arbitrary scaling, or
a verification of an assembler. Static instruction checks and raw
device parity address the implementation separately.

See [the clean Linux proof/host replay](evidence/verify.log) for
the fresh module names and CPU controls, including `Storage` and
`Writeback`. Core library foundations appearing in `#print axioms`
are not custom postulates. Rebuild outputs and evidence separately;
an included log is a trace of a run, not an input to the checker.


## Exact scaled inputs and reassociation

[ExactTree.lean](ExactTree.lean) evaluates a finite E2M1 nibble as twice
its value and a finite UE4M3 byte as 512 times its value. The combined
integer numerator is therefore in units of 2⁻²⁰. It checks the signed
unit/double table and the two scale words for 1:8:64 products directly
from the fields. See the [E2M1 format, p. 13](https://www.opencompute.org/documents/ocp-microscaling-formats-mx-v1-0-spec-final-pdf#page=13)
and [PTX 9.0 block scaling](https://docs.nvidia.com/cuda/archive/13.0.0/parallel-thread-execution/index.html#alternate-floating-point-data-formats).

The theorem permits any binary reduction tree of at most 4,096
certified products, each an integer in [−64,64]. The worst absolute
subtree sum is 262,144, below 2²⁴. Round each product and then every
sum of the two **already rounded child words** to a nearest finite
binary32 value. The final value is still exact. Any two such trees
with equal total product numerators agree, even if differently grouped.
This covers more rounding points than a single final write. The
premise concerns full products; it does not assert that undocumented
internal truncation is nearest rounding or that arbitrary FP4 inputs
satisfy the integer condition.

[Fresh kernel replay](evidence/tree.log).

## What ran

[All matched physical results on both Blackwell targets](CROSS.md). [Interpretation and exact scope](RESULTS.md).
