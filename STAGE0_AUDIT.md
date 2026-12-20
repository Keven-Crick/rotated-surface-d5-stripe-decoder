Copyright (c) 2026 Keven Crick · Apache-2.0

# Prior-Art Audit — Distance-5 Rotated Surface-Code Decoders

- **Audit date:** 2026-12-20
- **Verdict:** **OVERLAP-MUST-CITE**
- **Priority status:** **Priority is unassessed.** Search coverage was bounded to public arXiv, Crossref, Zenodo (newest-ordered listing) and GitHub metadata available on 2026-12-20; paywalled venues and non-indexed repositories are not exhaustively covered. Titles and author lists of all arXiv entries below were checked against the arXiv export API on 2026-12-20.
- **Contribution badges:** **Rediscovery + Extension** (compact rotated d=5 correlated selectors, exact finite-count Walsh spectra, and pure-Init Lean 4.37.0 replay certificates) and **Independent Verification** (matched PyMatching 2.4.0 and C++ union-find comparisons, plus a negative physical result for block-scaled FP4 MMA vs scalar SWAR/LUT). No Original Discovery is asserted.

## 1. Neural Surface-Code Decoders

| Work | Exact ID / DOI | Date | Scope & Overlap |
|:--|:--|:--|:--|
| Bausch et al., *Learning to Decode the Surface Code with a Recurrent, Transformer-Based Neural Network* (published as *Learning high-accuracy error decoding for quantum processors*, **AlphaQubit**) | `arXiv:2310.05900v1` · `doi:10.1038/s41586-024-08148-8` | 2023-10-09 (arXiv) / 2024 (Nature 635) | Recurrent transformer neural decoder on rotated surface codes under circuit-level and experimental noise. |
| Acharya et al. (Google Quantum AI and collaborators), *Quantum error correction below the surface code threshold* | `arXiv:2408.13687v1` · `doi:10.1038/s41586-024-08449-y` | 2024-08-24 (arXiv) / 2025 (Nature 638) | Experimental d=3,5,7 surface-code memories with real-time matching and offline neural decoding. |
| Varbanov, Serra-Peralta, Byfield & Terhal, *Neural network decoder for near-term surface-code experiments* | `arXiv:2307.03280v2` · `doi:10.1103/PhysRevResearch.7.013029` | 2023-07-06 | Neural decoder for small rotated surface-code experiments. |
| Lange, Fjeldså, Jonasson Johansson & Granath, *Modular Neural Decoder for Surface Code Memory and Logic on Superconducting Processors* | `arXiv:2610.03869v1` | 2026-10-02 | Modular neural decoder for surface-code memory and logic. |
| Sayedsalehi, Bagherzadeh, Shcherbakov & Gaudiot, *Sparse Mamba Decoder for Quantum Error Correction: Efficient Defect-Centric Processing of Surface Code Syndromes* | `arXiv:2605.17156v2` | 2026-05-16 | Defect-centric state-space neural decoder. |
| Gao et al., *QuantiSpect: A Structure-Aware Lightweight 3D CNN Pre-Decoder for Scalable Surface Code Quantum Error Correction* | `arXiv:2607.18204v2` | 2026-07-20 | CNN pre-decoder with a global fallback matcher (conceptual overlap with predecoding). |
| Chey, Di Guglielmo, Kurtz, Li & Perdue, *Hardware-Efficient Recurrent Neural Decoders for Surface Codes: Toward Real-Time FPGA Deployment* | `arXiv:2612.17631v1` | 2026-12-10 | Quantized FPGA recurrent neural decoder. |
| Rahman & Arafat, *Certified Training Removes Low-Weight Failures of Neural Quantum Error Correction Decoders* | `arXiv:2612.11630v1` | 2026-12-07 | Certified low-weight guarantee for neural decoders; closest conceptual overlap on certified radius statements, with a different mechanism (certified training vs. exact finite selector and Lean replay). |

## 2. Lookup-Table and Local Pre-Decoders

| Work | Exact ID / DOI | Date | Scope & Overlap |
|:--|:--|:--|:--|
| Das, Locharla & Jones, *LILLIPUT: A Lightweight Low-Latency Lookup-Table Based Decoder for Near-term Quantum Error Correction* | `arXiv:2108.06569v1` · `doi:10.1145/3503222.3507707` | 2021-08-14 (arXiv) / 2022-02-22 (ASPLOS) | **Direct prior art** for compressed lookup decoding of small surface codes. This package does not claim lookup decoding; it adds exact 2^24 spectra, specific selectors and machine-checked certificates. |
| Chamberland, Goncalves, Sivarajah, Peterson & Grimberg, *Techniques for combining fast local decoders with global decoders under circuit-level noise* | `arXiv:2208.01178v2` · `doi:10.1088/2058-9565/ace64d` | 2022-08-02 | Local pre-decoder with global fallback under circuit noise. |
| Smith, Brown & Bartlett, *A local pre-decoder to reduce the bandwidth and latency of quantum error correction* | `arXiv:2208.04660v2` · `doi:10.1103/PhysRevApplied.19.034050` | 2022-08-09 / 2023 | Local predecoding with residual global matching. |
| Ziad et al., *Local Clustering Decoder as a fast and adaptive hardware decoder for the surface code* | `arXiv:2411.10343v2` · `doi:10.1038/s41467-025-66773-x` | 2024-11-15 / 2025 | Adaptive hardware clustering decoder. |
| Malarchick, *The verifier side of speculative window decoding: a predictability bracket, a machine-checked blast-radius bound, and a decoder-agnostic recover loop* | `arXiv:2607.13062v2` | 2026-07-07 | Machine-checked bound in a different setting (streaming windows vs. a fixed patch). |

## 3. MWPM, Correlated Matching and Maximum-Likelihood Decoding

| Work | Exact ID / DOI | Date | Scope & Overlap |
|:--|:--|:--|:--|
| Fowler, *Optimal complexity correction of correlated errors in the surface code* | `arXiv:1310.0863v1` | 2013-10-02 | Correlated matching reweighting for Y/depolarizing errors. |
| Delfosse & Tillich, *A decoding algorithm for CSS codes using the X/Z correlations* | `arXiv:1401.6975v1` · `doi:10.1109/ISIT.2014.6874997` | 2014-01-27 | X/Z correlation decoding for CSS codes. |
| Bravyi, Suchara & Vargo, *Efficient Algorithms for Maximum Likelihood Decoding in the Surface Code* | `arXiv:1405.4883v1` · `doi:10.1103/PhysRevA.90.032326` | 2014-05-19 | Exact and approximate ML surface-code decoding. |
| Criger & Ashraf, *Multi-path Summation for Decoding 2D Topological Codes* | `arXiv:1709.02154v6` · `doi:10.22331/q-2018-10-19-102` | 2017-09-07 | Degeneracy-aware summation under depolarizing noise. |
| Higgott, Bohdanowicz, Kubica, Flammia & Campbell, *Improved decoding of circuit noise and fragile boundaries of tailored surface codes* | `arXiv:2203.04948v5` · `doi:10.1103/PhysRevX.13.031007` | 2022-03-09 | Belief-matching for correlated noise. |
| Higgott & Gidney, *Sparse Blossom: correcting a million errors per core second with minimum-weight matching* (PyMatching 2) | `arXiv:2303.15933v2` · `doi:10.22331/q-2025-01-20-1600` | 2023-03-28 / 2025 | External baseline (PyMatching 2.4.0, unit and correlated modes) used here. |
| Nguyen, *Representation Sensitivity in Rotated Surface-Code Decoding under Correlated Pauli Noise* | `doi:10.5281/zenodo.23588575` | 2026-10-23 | Matching representation sensitivity at small distance. |
| Zhuang & Chen, *Complete Local Degeneracy Aggregation for Surface-Code Decoding via Constraint-Preserving Simulated Bifurcation* | `arXiv:2612.26041v1` | 2026-12-16 | Degeneracy-aware decoding via simulated bifurcation. |

## 4. Union-Find Decoders

| Work | Exact ID / DOI | Date | Scope & Overlap |
|:--|:--|:--|:--|
| Delfosse & Nickerson, *Almost-linear time decoding algorithm for topological codes* | `arXiv:1709.06218v3` · `doi:10.22331/q-2021-12-02-595` | 2017-09-19 / 2021 | Union-find baseline implemented in `classical/patch.cc`. |
| Huang, Newman & Brown, *Fault-Tolerant Weighted Union-Find Decoding on the Toric Code* | `arXiv:2004.04693v1` · `doi:10.1103/PhysRevA.102.012419` | 2020-04-09 | Weighted union-find. |
| Liyanage, Wu, Deters & Zhong, *Scalable Quantum Error Correction for Surface Codes using FPGA* (Helios) | `arXiv:2301.08419v2` | 2023-01-20 | FPGA union-find architecture. |
| Yoshida, Lake & Yamasaki, *Proof of a finite threshold for the union-find decoder* | `arXiv:2602.20238v2` | 2026-02-23 | Analytical union-find threshold. |
| Kasamura, Itoh, Tsuboi, Irie & Kadomoto, *Amatlas: A 2D Array Architecture for Union-Find Decoding Without Global Coordination* | `arXiv:2611.33665v1` | 2026-11-25 | Distributed hardware union-find. |
| Karil, Selvagangai C., Shingala & Venkatachalam, *Improving Weighted Union-Find Decoding Toward MWPM for Near-Term Surface-Code Quantum Computing* | `arXiv:2612.11609v1` | 2026-12-07 | Weighted union-find refinement. |

## 5. Lean 4 QEC Formalizations

| Work | Exact ID / Repo | Date | Scope & Overlap |
|:--|:--|:--|:--|
| Ehatamm, Lee, Wu & Tao, *End-to-End Formalization of Quantum Error Correction* (Lean-QEC) | `arXiv:2605.16523v1` · `github.com/VerifiedQC/Lean-QEC` | 2026-05-15 | General Lean 4 QEC library. |
| Jain, Raveendran & Albarghouthi, *Specifying & Verifying Quantum Error-Correcting Codes* (QECLean) | `arXiv:2611.21236v1` · `github.com/Stavan-Jain/QECLean` | 2026-11-16 | Lean 4 code-property and bivariate-bicycle distance verification. |

## Verdict Rationale

No identical prior combination was located for: (1) the pure-Init Lean 4.37.0 certificates for this specific decoder (`Stripe`, `Quiet`, `Odds`, `Switch`, `Bound`, `Radius`, `Bridge`, `Storage`, `Writeback`, `ExactTree`, `Paired`, `Envelope`, `Tiers`, `Hybrid`, `ExportHybrid`, `Packed`, `Regret`, `Compare`, `Third`), including the weight-three screen `Third.radius` + `Third.sharp` on `0 < p ≤ 0.01`; (2) exact all-2^24 Walsh spectra comparing the 32,024-byte Ridge selector (89.84 ppm) with correlated PyMatching 2.4.0 (129.65 ppm) and the unrestricted syndrome-only optimum (89.42 ppm); and (3) a negative matched hardware measurement in which block-scaled FP4 MMA loses to scalar SWAR/LUT on most cells on two GPUs. Substantial prior art exists in every decoder family above, so all are cited and no novelty is claimed for lookup decoding, correlated or ML decoding, union-find, neural decoding, or Lean formalization of QEC. Priority is unassessed.
