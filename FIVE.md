Copyright (c) 2026 Keven Crick · Apache-2.0

# Quiet | four unreliable readouts, one ideal boundary

**What the temporal circuit buys:** a cheap way to use information that
an endpoint decoder discards. It is not a substitute for full spacetime
matching. Its extra benefit is visible *beyond* the guaranteed radius.
With a perfect final boundary, ignoring the four noisy measurements
already corrects any two faults of the model.

## Rule and certificate

Data may change in each of five intervals, before reading the syndrome.
No active recovery until the final frame. Each of y1..y4 can include
readout errors. y5 is exact. Work independently in the two orientations.
Let D be the single-round Stripe correction. Select q = y2 if y1=y2=y3,
else y3 if y2=y3=y4, else zero. Return D(q) XOR D(y5 XOR q).
This is a correction frame, not a claim about the unique data trajectory.

Under a budget of two, the middle of a constant triple is correct.
If it were corrupted, the left equality would require either another
corrupted measurement or a data event between those readings. So would
the right equality, on a different interval. That costs at least three.
This reasoning **does not** certify either outside observation. With a
clean split, the two decoder inputs are precisely the two interval
syndromes and each contains at most two data faults. With no triple the
answer is just D(y5). See `Quiet.clean`, `Quiet.five` and the stabilizer
witnesses in `Quiet.Recovered`. The proof charges each corrupted readout
word at least once, even if many bits differ in that word. It is per
component and permits repeated data positions. It does not certify
circuit-level faults that spread over data and measurements.

The kernel puts the two segment inputs in the slots of a pair of
single-round shots and XORs results by a lane exchange. One layer,
**ceil(B/8) block-scaled FP4 MMA (16×8×64) instructions per batch of B complete five-interval histories**
including both sectors. No time-indexed weights. Same 512 weight bytes,
8 scale bytes, no explicit shared memory. Per shot: five 4-byte input
words, one 4-byte output. No dependency on outcomes of the two spatial
decodes. This is a block decoder at the boundary, not an online timing
claim for individual rounds.

## Exact enumeration, x86-64

Each of 125 data spacetime sites has X, Y or Z as its nontrivial labels;
each of 96 check-time positions has one flip label. Choose distinct
positions. The CPU runner in `quiet.cpp` checks the packed frame against a
separate reference and checks both residual syndromes and logical bits.
[Release and sanitizer output](evidence/cpu.log).

| weight | patterns | endpoint fails | Quiet fails | rescued | introduced |
|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 0 | 0 | 0 | 0 |
| 1 | 471 | 0 | 0 | 0 | 0 |
| 2 | 110,310 | 0 | 0 | 0 | 0 |
| 3 | 17,128,130 | 2,425,000 | 1,843,000 | 582,000 | 0 |

At exactly three faults this removes 24% of endpoint failures; this is
**not** a 24% reduction at a fixed physical error rate. `Quiet.strict`
also gives a weight-four example: X at sites 0,1 in interval one and at
2,3 in interval four leaves a logical line under endpoint recovery and
zero residual under the split. A counterexample to universal recovery is
X at 0,1,2 in the last interval: all candidate cuts are zero.

## Independent phenomenological comparison

[Raw results, uncertainty intervals and paired discordances](evidence/five.json).
In this *different* experiment, per orientation there are 125 binary
data flips and 48 readout bit flips, all independent with probability p.
There are 60 detection events (five differences of 12-bit observations,
starting from zero) and 153 distinct graph edges after merging parallel
edges with equal logical label. All edge weights are one; equal-cost
matching tie choices are those of PyMatching 2.4.0. No fitted weights.
One orientation, exactly three occupied sites / 848,046 combinations:

| endpoint | Quiet | endpoint minimum | Quiet minimum | spacetime MWPM |
|---:|---:|---:|---:|---:|
| 156,250 | 118,750 | 36,500 | 27,740 | 6,224 |

For the minimum policy replace D by the stronger 512-byte spatial
decision rule. Simulated pair failures per 1,000,000 shots at each p,
using common fault samples; a pair fails if either component fails:

| p | endpoint | Quiet | endpoint minimum | Quiet minimum | spacetime MWPM |
|---:|---:|---:|---:|---:|---:|
| .0001 | 1 | 1 | 0 | 0 | 0 |
| .001 | 295 | 221 | 83 | 59 | 17 |
| .003 | 6,152 | 4,904 | 1,743 | 1,402 | 358 |
| .01 | 110,279 | 95,666 | 43,400 | 38,051 | 10,625 |

At .01 there are 16,155 improvements **and 1,542 regressions** for
Quiet vs endpoint. No nonregression theorem at higher weights. The
spacetime opponent wins decisively. Zero observed failures is not a
zero probability; the JSON includes Wilson intervals, independent exact
endpoint probabilities and rigorous lower/upper bounds from the lowest
four weight strata. See `timed/curves.py` and `./run.sh classical`.
