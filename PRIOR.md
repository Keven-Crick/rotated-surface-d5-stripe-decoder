Copyright (c) 2026 Keven Crick · Apache-2.0

# Stage 0 | Independent Verification + scoped extension

Badge for this engineering artifact: **Rediscovery + Extension**.
Badge for the independent checks of known methods: **Independent
Verification**. Neither Original Discovery nor priority of Formalization is
asserted. Screen date: 2026-12-20 (full dated prior-art table in [STAGE0_AUDIT.md](STAGE0_AUDIT.md)).
Stage-0 verdict: **OVERLAP-MUST-CITE**. Priority is unassessed.

* The [rotated planar patch](https://errorcorrectionzoo.org/c/rotated_surface)
  and line-parity reasoning are established ideas. See Napp & Preskill
  (2013), [Optimal Bacon–Shor codes](https://www.preskill.caltech.edu/pubs/preskill-2013-optimal-codes.pdf)
  for majority over parity strips in a different code. Here the
  orientation-specific three prefix groups construct a representative
  of a *rotated surface* stabilizer class, not a Bacon–Shor recovery.
* [Jain, Raveendran & Albarghouthi, QECLean (2026)](https://doi.org/10.48550/arXiv.2611.21236)
  already apply Lean to code properties. Their [bivariate-bicycle code blueprint](https://stavan-jain.github.io/QECLean/chap-bb.html)
  documents the gross-code proof. Related Lean 4 QEC prior art also includes
  [Ehatamm, Lee & Wu, Lean-QEC (2026-05-15)](https://arxiv.org/abs/2605.16523v1)
  and `QECLean/bb-distance-lean` (exact commit/tag unverified). The present proof concerns a particular decoder, witnesses
  and a packed arithmetic lowering. It is neither a new code nor a proof
  of priority in applying a theorem prover to error correction.
* [Das, Locharla & Jones, LILLIPUT](https://doi.org/10.48550/arXiv.2108.06569)
  already investigate compressed lookup decoding. Here the one-bit
  sector policy is a complete table for a fixed ideal readout. The
  512 bytes do not include detection history/measurement correction.
  The finite-interval result is about the earliest MAP decision reversal
  for that table, not invention of maximum-likelihood decoding.
* [Tansuwannont, Pato & Brown (2023)](https://arxiv.org/abs/2208.05601)
  study adaptive Shor-style syndrome measurements. Repetition and
  syndrome differences are prior art. Here a fixed-length block uses
  the central observation as a split point and a perfect last readout;
  this is not a new fault-tolerant extraction protocol.
* [Stace & Barrett (2009)](https://arxiv.org/abs/0912.1159) investigate
  degeneracy in matching. [Smith, Brown & Bartlett (2023)](https://journals.aps.org/prapplied/abstract/10.1103/PhysRevApplied.19.034050)
  send a residual problem to a full matching decoder after local work.
  Neither degeneracy nor predecoding is a novelty claim. The separate
  [finite calculation](FRONTIER.md) scores a specified subset of complete
  five-round histories, bounds all higher-order terms and conditionally
  bypasses the whole matcher for those histories. It does not greedily
  remove pairs before matching a modified syndrome.
* [Union-find](https://doi.org/10.22331/q-2021-12-02-595) and
  [Sparse Blossom](https://doi.org/10.22331/q-2025-01-20-1600)
  are independent quality and timing opponents. Report both compiled
  output policy and the actual PyMatching batch API. A faster lookup
  on a fixed patch is not a faster general matching algorithm.
* [CUDA-Q QEC 0.6, Fig. 3 (2026-04-14)](https://nvidia.github.io/cuda-quantum/blogs/blog/2026/04/14/cudaq-qec-0.6/)
  quotes 2.1 µs/round at d=13, p=0.003, using 104 rounds in eight
  batches, a B300 FP16 predecoder and CPU PyMatching. This is not a
  d=5 resident one-shot latency comparator.
* Relative to an earlier single-round d=3 prototype, this artifact scales
  9→25 data sites and t=1→2, with a specific 520-byte tensor stencil for
  16 two-component shots, a constructive recovery proof, a 512-byte
  specialized opponent, a 32,024-byte correlated Ridge selector, and exact
  Lean 4.37.0 polynomial certificates (`Switch`, `Paired`, `Tiers`, `Compare`,
  `Third`).

Literature, public code and proof-registry search coverage was partial.
No exhaustive repository/priority/absence claim, publication or filing.
