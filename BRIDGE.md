Copyright (c) 2026 Keven Crick · Apache-2.0

# A 180-byte second decision: avoid calling the matcher even outside the certified shell

This is for the five-interval, 25-qubit patch in [Frontier](FRONTIER.md).
It is **not** a higher-radius recovery guarantee. The earlier classifier
has a posterior certificate on an explicit set of observations. Outside
it, the requested observable is the *particular log-odds or unit
matching decoder's logical bit*. If every cheapest matching agrees,
the solver's tie order cannot matter. The graph can have exponentially
many optimal paths while that set of bits is a singleton.

The [additional constants](timed/bridge.h) are 12×12 bytes of interior
spatial distances and 12 triples of bytes for the best terminal edges:
**180 bytes** in addition to 6,144, not a table over 60 detector bits.
The CPU algorithm caps the number of fired detectors at ten. Its
per-call workspace is separate: a 1,024-entry 16-bit score/mask array,
10 16-bit adjacency masks, 100 16-bit gains, one 32-bit side word
(2,272 bytes), plus detector lists, locals and recursion frames. The
classical solver, Python arrays, pending buffers and output indices are
not included in this image count. No heap allocation in the C++ loop.

## Reduction

1. The graph has 60 detectors. A temporal edge joins the same check
   in two consecutive intervals. Interior data edges are the 15
   nonboundary connections in each slice. All have zero logical bit.
   A terminal edge has logical bit one at the left side, zero at the
   right. The 25 spatial columns include duplicate terminal signatures.
   Merging those by XOR gives the same incidences as the unweighted
   graph, with a different price for each doubled terminal.
2. With positive weights, decompose a solution's paths into pairs of
   fired detectors and paths from individual fired detectors to either
   boundary. Delete cycles or boundary-to-boundary pieces. Replacing a
   piece by something cheaper would contradict minimality. Conversely a
   matching of those endpoints yields edge paths; cancelling repeated
   edges modulo two never increases cost or changes the total bit.
   Thus the minimal costs agree. Any sharing that would *strictly* lower
   a minimal cost is impossible. A pair that goes via the boundary is
   already represented by two terminal choices.
3. For a pair joined without the boundary, shortest distance is
   spatial distance plus absolute time difference: every path pays
   both lower bounds and moving spatially in one layer attains them.
   Time travel cannot improve a terminal path. The two opposing sides
   have different distances (the four detector columns have respective
   nearest costs 1,2,2,1). An available doubled last edge breaks
   equal-length terminal ties but never changes the nearest side.
4. Start with all detections sent to their nearest boundaries.
   Replacing two by an interior pair saves their two costs minus
   their mutual distance. Replacements must be vertex-disjoint. A
   replacement flips the logical decision **only across sides**.
   Drop strictly negative gains. A zero gain on the same side can
   always be removed, freeing both endpoints without changing either
   objective or bit. **Keep zero-gain cross pairs.** Deleting one could
   erase a real ambiguity. With no remaining cross pair, return the
   initial logical bit without optimizing any same-side pairs.
5. Otherwise select the lowest remaining detector. It is either left
   unmatched (a terminal) or paired to exactly one available later
   detector. Take the higher total gain and union the two-bit masks
   on ties. Recursion removes at least one detector, so memoization
   needs at most 2¹⁰ entries. If both bits survive, or a size or
   weight bound fails, send the **original** observation to the real
   reference solver. Never manufacture an arbitrary tie rule.

## Why a fixed integer price also covers merged odds

A solution uses n unit-length edges and b discounted boundary
terminations. For error probability p and odds t=(1−p)/p, the
unit price is u=ln(t). Two independent duplicate edges cost
ln((t²+1)/(2t)) after XOR, a discount d strictly between zero
and ln(2) for t>1. The total is n u − b d. At p≤0.01,
t≥99>2⁶; at the stress point p=0.05, t=19>2⁴.
So 6d<u in the former case, 4d<u in the latter. If no more than
that many eligible duplicate terminals exist, **an entire edge is
worth more than all possible discounts**. Compare n before b, then
prefer more discounts. The integer expression 16n−b induces exactly
this order, including equality. For unit matching all b are zero.
Each pair-pruning comparison changes at most two terminal discounts,
so that pruning is valid even before checking the eligibility cap.
No extrapolation to other priors or asymmetric readout models.

[Bridge.lean](Bridge.lean) proves order and minimizer transfer under
the integer price inequality (so also rational prices after clearing
denominators). For exact real odds the elementary bound above supplies
the same argument; it is not a formalization of logarithms. The second
part proves that a choice tree's two logical support bits have the
stated meaning at maximum gain, and that one remaining bit excludes
all optimal competitors with the opposite bit. It does not verify
graph generation, C++ memoization, floating-point cost conversion
or a particular library's internal queue. Those are separate checks.

For the matching reduction and its limits see Higgott and Gidney,
[Sparse Blossom, §2.4](https://arxiv.org/pdf/2303.15933#page=6).
[PyMatching](https://pymatching.readthedocs.io/en/stable/) is the real
fallback and external comparator, not a dense graph timing surrogate.
This application of metric closure and subset dynamic programming
does **not** claim invention of either. The specializations are the
two logical masks, discount order, optional short-circuit and compact
cost geometry for this specific space-time patch.

## Conformance and paired CPU results

[Fresh Lean replay](evidence/bridge.log) ·
[Release and sanitizers](evidence/bridge-time.log) ·
[Isolated comparison](evidence/appeal.log).

For each policy, test the **standalone** bridge before applying the
6 KiB classifier. Enumerate all fired sets of 0–4 detectors. Add
65,536 uniform fixed-size detector sets for each count 5 through 11,
with the same stream for all policies. At 11 every case must decline.
A declined case is not scored as a correct prediction. Of 982,438
tests per policy:

| Policy | Returned | Agreed with PyMatching 2.4.0 | Declined |
|:--|--:|--:|--:|
| Unit | 642,393 | 642,393 | 340,045 |
| Merged, 1% | 699,316 | 699,316 | 283,122 |
| Merged, 5% stress | 592,881 | 592,881 | 389,557 |

No observed disagreements in 1,934,590 predictions. Inverting that
bit produced as many failures. The repeated streams across policies
are not 2,947,314 independent noise samples. This test concerns solver
parity, not decoding fidelity.

[Paired host samples, unit](evidence/bm-unit.json) ·
[merged](evidence/bm-merged.json). The full CPU treatment is the
posterior recognizer, this extra shortcut, gather, unmodified
PyMatching on leftovers, and scatter. It includes the solver's
interface, excludes one-time setup, and compares checks on the same
packed inputs. At each rate 65,536 components from one fixed draw,
24 alternating pairs, separate 96 MiB pressure per arm.
Times below are medians in **ms**; final columns are ratio of medians
and median of paired ratios (original/new).

| Opponent | p | Fallback | Original | New | Ratio | Paired |
|:--|--:|--:|--:|--:|--:|--:|
| Unit | 0.0001 | 0 | 3.638 | 0.207 | 17.551 | 17.751 |
| Unit | 0.001 | 0 | 5.876 | 0.553 | 10.617 | 10.654 |
| Unit | 0.01 | 485 | 35.804 | 8.690 | 4.120 | 4.161 |
| Unit | 0.05 | 46,683 | 259.016 | 246.035 | 1.053 | 1.050 |
| Merged | 0.0001 | 0 | 3.758 | 0.210 | 17.873 | 17.833 |
| Merged | 0.001 | 0 | 6.309 | 0.569 | 11.097 | 11.106 |
| Merged | 0.01 | 2,338 | 38.299 | 9.974 | 3.840 | 3.836 |
| Merged | 0.05 | 60,760 | 254.789 | 256.228 | 0.994 | 0.978 |

**Miss:** B=1 dense 0.795 / 0.803 paired vs unit / merged. Stress is
outside the posterior guarantee. At 1%, the initial stage intentionally
changes 82 / 21 predictions vs the unit / merged references. The bridge
adds **no** changes to either target. The study without this extra
stage used the same 1% input and left 5,904 residuals instead of 2,338
for merged odds. Only the residual counts are directly comparable;
the two sessions have different wall times even for the baseline.
Do not divide timings between sessions to price this shortcut.
These are not tensor-core, circuit-level or native C++ solver results.
Replay via `./run.sh frontier` with the optional dependencies.
