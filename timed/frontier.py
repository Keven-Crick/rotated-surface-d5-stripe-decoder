# Copyright (c) 2026 Keven Crick
# SPDX-License-Identifier: Apache-2.0
"""Finite five-readout, 25-data component only. Exhaustive truth census."""
from collections import Counter
from itertools import combinations
from math import comb
from operator import xor
from functools import reduce
import argparse

N = 4096
MASK = (1 << 60)-1


def require(b):
    if not b:
        raise ArithmeticError("invalid patch or counterexample")


def columns():
    out = []
    for r in range(5):
        for c in range(5):
            s = N * int(c == 0)
            for i in (c-1, c):
                if 0 <= i < 4:
                    s |= 1 << (4*((r+(i % 2))//2) + i)
            out.append(s)
    return out


def make(cols):
    # Only the minimum-weight class is needed at the endpoint. Count low
    # weight explanations independently of the circuit and measurement graph.
    h = [None]*N
    ways = [Counter() for _ in range(3)]
    for w in range(4):
        for subset in combinations(cols, w):
            r = reduce(xor, subset, 0)
            s, bit = r % N, r // N
            if h[s] is None:
                h[s] = bit
            if w < 3:
                require(h[s] == bit)
                ways[w][s] += 1
    radius = [next((k for k, count in enumerate(ways) if count[s]), 3) for s in range(N)]
    print("radii", Counter(radius), "maximum_local_counts", [max(c.values()) for c in ways])
    return h, radius, ways


def join(ways, a, b):
    # Adjacent changes a,b. The data-only explanation costs 1+2,
    # while one faulty intermediate measurement toggles a bit in both.
    def pair(i, j, cost):
        return sum(ways[k][i]*ways[cost-k][j] for k in range(max(0,cost-2), min(cost,2)+1))
    direct = pair(a,b,3)
    via = sum(pair(a ^ (1 << j), b ^ (1 << j), 2) for j in range(12))
    return direct, via


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--rounds", type=int, default=5, choices=(3,4,5))
    args = parser.parse_args()
    t = args.rounds
    cols = columns()
    h, radius, ways = make(cols)
    adjacency = {(i,j):join(ways,i,j) for i in ways[1] for j in ways[2] if radius[j]==2}
    print("time_steps", t, "adjacent_entries", len(adjacency),
          "nonzero_rivals", sum(w>0 for v,w in adjacency.values()),
          "rivals_larger", sum(w>v for v,w in adjacency.values()),
          "ties", sum(w==v for v,w in adjacency.values()))
    events = [((c % N) << (12*r)) | ((c // N) << 60)
              for r in range(t) for c in cols] + [(1 << i) | (1 << (i+12)) for i in range((t-1)*12)]
    hold = {}
    for w in range(3):
        for faults in combinations(events,w):
            z = reduce(xor,faults,0)
            require(hold.setdefault(z & MASK,z >> 60) == z >> 60)
    # Count actual histories, including all coincident syndrome effects.
    dense = Counter(a ^ b ^ c for a,b,c in combinations(events,3))
    require(sum(dense.values()) == comb(len(events),3))
    print("total_triples", sum(dense.values()), "forced_histories", len(hold))
    scored = Counter()
    tagged = Counter()
    for v in sorted({x & MASK for x in dense} | hold.keys()):
        changes = [(k,(v >> (12*k)) % N) for k in range(t) if (v >> (12*k)) % N]
        s = reduce(xor,(x for k,x in changes),0)
        total = sum(radius[x] for k,x in changes)
        flip = safe = False
        label = "other"
        if radius[s] == 2 and total == 3 and len(changes) in (2,3):
            safe = flip = True
            label = "wide"
            if len(changes)==2 and changes[1][0]==changes[0][0]+1:
                i,j = sorted((x for k,x in changes), key=lambda x: radius[x])
                direct,via = adjacency[i,j]
                safe,flip = via==0, direct>via
                label = "neighbor_" + ("clean" if safe else "mixed")
        hb = h[s]
        truth = [dense[v],dense[v+(1<<60)]]
        if v in hold:
            require(hold[v] == hb and not flip and not safe)
        minimum = truth[1-hold[v]] if v in hold else min(truth)
        # Correct all mandatory histories and attain the least possible number
        # of triple failures in every individual observed history.
        require(truth[1-(hb ^ flip)] == minimum)
        require(not safe or truth[hb] == 0)
        scored["minimum"] += minimum
        scored["endpoint"] += truth[1-hb]
        scored["guarded"] += truth[1-(hb ^ safe)]
        scored["introduced"] += truth[hb] if flip else 0
        scored["rescued"] += truth[1-hb] if flip else 0
        tagged[label] += minimum
        if v in hold:
            scored["forced"] += minimum
    print("failure_counts", dict(scored), "optimum_breakdown", dict(tagged))
    print("per_history_optimum=PASS no_regression_alternative=PASS")


if __name__ == "__main__":
    main()
