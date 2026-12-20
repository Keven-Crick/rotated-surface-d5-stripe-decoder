#!/usr/bin/env python3
# Copyright (c) 2026 Keven Crick
# SPDX-License-Identifier: Apache-2.0
"""Five intervals, four fallible readouts and one ideal readout, d=5 only."""
import argparse
from fractions import Fraction
from importlib.metadata import version
import json
from math import comb, sqrt
from pathlib import Path
import sys

import numpy as np
import pymatching as pm

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "classical"))
from compare import (X, Z, N, blossom, expand, packed, prefix, require, state,
                     vote, weight_distribution)

D = (1 << 60) - 1
FAULTS = 5*25 + 4*12
NAMES = ("end_stripe", "quiet_stripe", "end_min", "quiet_min", "spacetime")
RATES = (1, 10, 30, 100)  # per ten thousand


def columns(orientation):
    # Bits 12*t..12*t+11 are y[t+1] xor y[t]; bit 60 is the true logical.
    data = [((c % N) << (12*t)) | ((c // N) << 60)
            for t in range(5) for c in orientation]
    meas = [(1 << i) | (1 << (i+12)) for i in range(48)]
    return np.array(data + meas, dtype="<u8")


def spacetime(cols):
    graph, seen = pm.Matching(), {}
    for col in cols.tolist():
        det, h = col & D, col >> 60
        if det in seen:
            require(seen[det] == h, "ambiguous duplicate edge")
            continue
        seen[det] = h
        nodes = [k for k in range(60) if det & (1 << k)]
        ids = {0} if h else set()
        if len(nodes) == 1:
            graph.add_boundary_edge(*nodes, fault_ids=ids, weight=1)
        else:
            require(len(nodes) == 2, "non-graphlike column")
            graph.add_edge(*nodes, fault_ids=ids, weight=1)
    require((graph.num_detectors, graph.num_edges, graph.num_fault_ids) == (60, 153, 1),
            "wrong spacetime dimensions")
    return graph


def policies():
    s = np.arange(N, dtype="<u2")
    minimum = packed(blossom("logical"), s.view(np.uint8).reshape(-1, 2)).ravel()
    stripes = np.array([vote(prefix(i)) for i in range(N)], dtype=np.uint8)
    # Both logical classes must give a correct final syndrome for every y5.
    for i in range(N):
        for h in range(2):
            require(state(expand(prefix(i) | (N*h))) == (i | (N*h)), "invalid frame")
    counts = weight_distribution()
    first = np.argmax(counts > 0, axis=0)
    require(np.all(first[N:] != first[:N]) and
            np.array_equal(minimum, first[N:] < first[:N]), "not minimum weight")
    return (stripes, minimum), counts


def decode(effects, graph, tables):
    det = effects & D
    truth = (effects >> 60).astype(np.uint8)
    # Prefix xor reconstructs the five noisy/ideal observations from deltas.
    y = det ^ (det << 12)
    y ^= y << 24
    y ^= y << 48
    a, b, c, d, end = [((y >> (12*t)) & 4095).astype(np.uint16) for t in range(5)]
    cut = np.where((a == b) & (b == c), b, np.where((b == c) & (c == d), c, 0))
    # All corrections have the same forced prefix coordinates of end.
    # Each output bit below records a logical failure in NAMES order.
    bad = np.zeros(len(det), dtype=np.uint8)
    for i, h in enumerate(tables):
        bad |= (truth ^ h[end]) << (2*i)
        bad |= (truth ^ h[cut] ^ h[end ^ cut]) << (2*i+1)
    pred = packed(graph, det.view(np.uint8).reshape(-1, 8)).ravel()
    bad |= (truth ^ pred) << 4
    return bad


def exhaustive(cols, graph, tables):
    # All combinations of physical locations, including parallel edges.
    out = []
    for w in range(4):
        hist = np.zeros(32, np.int64)

        def add(e):
            hist[:] += np.bincount(decode(e, graph, tables), minlength=32)

        if w == 0:
            add(np.zeros(1, dtype="<u8"))
        elif w == 1:
            add(cols)
        else:
            i, j = np.triu_indices(FAULTS, 1)
            pairs = cols[i] ^ cols[j]
            if w == 2:
                add(pairs)
            else:
                for k in range(2, FAULTS):
                    add(pairs[j < k] ^ cols[k])
        require(hist.sum() == comb(FAULTS, w), "incomplete enumeration")
        misses = {name: int(hist[(np.arange(32) & (1 << i)) != 0].sum())
                  for i, name in enumerate(NAMES)}
        if w <= 2:
            require(not any(misses.values()), "weight <= 2 failure: "+str(misses))
        out.append(dict(weight=w, patterns=int(hist.sum()), failures=misses))
    return out


def sample(rng, n, p, cols):
    # Conditional on K Bernoulli hits, every K-subset of the n*173 slots
    # has equal probability. Scatter XOR handles multiple hits per row.
    size = n*FAULTS
    k = rng.binomial(size, p)
    slots = rng.choice(size, k, replace=False, shuffle=False)
    e = np.zeros(n, dtype="<u8")
    np.bitwise_xor.at(e, slots // FAULTS, cols[slots % FAULTS])
    return e, int(k)


def wilson(k, n):
    z = 1.959963984540054
    r = k/n
    mid = r + z*z/(2*n)
    width = z*sqrt((r*(1-r) + z*z/(4*n))/n)
    scale = 1 + z*z/n
    return [0 if not k else (mid-width)/scale, 1 if k == n else (mid+width)/scale]


def pair(q):
    return float(q*(2-q))


def analytic(p, counts, tables, weight3):
    # Two independent components. Use exact fractions until JSON conversion.
    # Truncation interval: charge all unenumerated weight >= 4 to failure
    # for the upper bound, none for the lower. Not a confidence interval.
    tail = 1-sum(comb(FAULTS, k)*p**k*(1-p)**(FAULTS-k) for k in range(4))
    unit = p**3*(1-p)**(FAULTS-3)
    bounds = {name: [pair(k*unit), pair(k*unit+tail)] for name, k in weight3.items()}
    # End-only ignores all noisy readouts: each data site is toggled with q.
    q = (1-(1-2*p)**5)/2
    exact = {}
    for name, h in zip(("end_stripe", "end_min"), tables):
        idx = np.arange(N) + N*(1-h.astype(np.int64))
        misses = counts[:, idx].sum(axis=1).tolist()
        exact[name] = pair(sum(c*q**k*(1-q)**(25-k) for k, c in enumerate(misses)))
    return dict(weight3_pair_bounds=bounds, exact_end_pair=exact)


def trial(rate, args, cols, graph, tables):
    p = rate / 10000
    rngs = [np.random.Generator(np.random.PCG64([args.seed, rate, j])) for j in range(2)]
    hits = [0, 0]
    hist = np.zeros((3, 32), np.int64)
    for start in range(0, args.shots, args.chunk):
        n = min(args.chunk, args.shots-start)
        bad = []
        for j in (0, 1):
            faults, k = sample(rngs[j], n, p, cols[j])
            hits[j] += k
            bad.append(decode(faults, graph, tables))
        for j, codes in enumerate([*bad, bad[0] | bad[1]]):
            hist[j] += np.bincount(codes, minlength=32)
    require(np.all(hist.sum(axis=1) == args.shots), "missing trials")
    masks = np.arange(32)
    scores = {}
    for i, name in enumerate(NAMES):
        x, z, k = hist[:, (masks & (1 << i)) != 0].sum(axis=1).tolist()
        scores[name] = dict(failed_X=x, failed_Z=z, failed_both=x+z-k, failed_pair=k,
                            pair_rate=k/args.shots, pair_wilson95=wilson(k, args.shots))
    contrasts = []
    for i, j in ((1, 0), (3, 2), (1, 4), (3, 4)):
        a, b = (masks & (1 << i)) != 0, (masks & (1 << j)) != 0
        contrasts.append(dict(A=NAMES[i], B=NAMES[j],
                              only_A_failed=int(hist[2, a & ~b].sum()),
                              only_B_failed=int(hist[2, b & ~a].sum())))
    return dict(p=p, shots=args.shots, sampled_faults_XZ=hits, scores=scores,
                paired_discordance=contrasts, pair_failure_mask_counts=hist[2].tolist())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--shots", type=int, default=1_000_000, help="paired shots PER rate")
    ap.add_argument("--chunk", type=int, default=65536)
    ap.add_argument("--seed", type=int, default=251735)
    args = ap.parse_args()
    require(sys.byteorder == "little" and args.seed >= 0 and args.shots > 0 and
            args.chunk > 0, "expected little endian, positive sizes and nonnegative seed")
    cols = (columns(X), columns(Z))
    require(np.array_equal(np.sort(cols[0]), np.sort(cols[1])), "orientation mismatch")
    graph = spacetime(cols[0])
    tables, counts = policies()
    ex = exhaustive(cols[0], graph, tables)
    rows = []
    for rate in RATES:
        row = trial(rate, args, cols, graph, tables)
        row.update(analytic(Fraction(rate, 10000), counts, tables, ex[3]["failures"]))
        rows.append(row)
    print(json.dumps(dict(versions={k: version(k) for k in ("pymatching", "numpy", "scipy")},
                          seed=args.seed, chunk=args.chunk, shots_total=len(rows)*args.shots,
                          mask_bits_low_first=NAMES, component_exhaustive=ex,
                          paired_curves=rows), indent=2))


if __name__ == "__main__":
    main()
