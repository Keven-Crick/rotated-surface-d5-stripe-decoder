# Copyright (c) 2026 Keven Crick
# SPDX-License-Identifier: Apache-2.0
"""Reproduce the one-readout d=5 comparison. No fitting or sampling for rates."""
import argparse
import ctypes as ct
import itertools
import json
import math
import platform
import sys
from fractions import Fraction
from importlib.metadata import version
from pathlib import Path
from time import perf_counter_ns

import numpy as np
import pymatching as pm

N = 4096
RATES = [Fraction(k, 10000) for k in (1, 2, 5, 10, 20, 50, 100)]
GROUPS = (((0, 1), (2, 3), (4,)), ((0,), (1, 2), (3, 4)))
CHECKS = [sum(1 << (i+5*j) for i in (gap, gap+1) for j in GROUPS[gap%2][g])
          for g in range(3) for gap in range(4)]
X = [sum(((mask >> q) & 1) << b for b, mask in enumerate(CHECKS))
     | (N if q % 5 == 0 else 0) for q in range(25)]
Z = [X[q//5 + 5*(4-q%5)] for q in range(25)]


def require(ok, what):
    if not ok:
        raise ValueError(what)


def state(x):
    v = 0
    for i, col in enumerate(X):
        if (x >> i) & 1:
            v ^= col
    return v


def prefix(s):
    a = 0
    for g in range(3):
        p = 0
        for gap in range(4):
            b = gap + 4*g
            p ^= (s >> b) & 1
            a |= p << b
    return a


def vote(w):
    return (((w ^ (w >> 4) ^ (w >> 8)) & 15).bit_count() >= 3)


def expand(w):
    return ((31 if w & N else 0) ^ sum(((w >> (4*g)) & 15) << (10*g+1)
                                      for g in range(3)))


def blossom(output):
    # Repeated boundary columns have identical logical parity. First site
    # represents each such parallel family in the unit-weight problem.
    m, seen = pm.Matching(), set()
    for q, col in enumerate(X):
        s = col & (N-1)
        if s in seen:
            continue
        seen.add(s)
        uv = [i for i in range(12) if s >> i & 1]
        if output == "physical":
            ids = {q}
        elif output == "logical":
            ids = {0} if col & N else set()
        else:
            # The canonical wire vector of a physical correction is linear:
            # xor of its edge prefix coordinates and edge observable flips.
            w = prefix(s) | (col & N)
            ids = {i for i in range(13) if w >> i & 1}
        if len(uv) == 1:
            m.add_boundary_edge(uv[0], fault_ids=ids, weight=1)
        else:
            m.add_edge(*uv, fault_ids=ids, weight=1)
    m.ensure_num_fault_ids({"physical": 25, "logical": 1, "wires": 13}[output])
    require(m.num_detectors == 12 and m.num_edges == 21, "PyMatching graph size")
    return m


def packed(m, shots):
    return m.decode_batch(shots, bit_packed_shots=True, bit_packed_predictions=True)


def weight_distribution():
    # Exact path counts by (weight, syndrome, logical) for a single component.
    states = np.arange(2*N)
    count = np.zeros((26, 2*N), np.int64)
    count[0, 0] = 1
    for i, col in enumerate(X):
        count[1:i+2] += count[:i+1, states ^ col]
    require(count.sum(axis=1).tolist() == [math.comb(25, k) for k in range(26)],
            "weight distribution")
    require(np.all(count.sum(axis=0) == N), "stabilizer multiplicities")
    return count


def transform(v):
    # Unnormalized Walsh transform over the 12 ideal parity checks.
    out = v.astype(np.int64)
    for i in range(12):
        a, b = out.reshape(-1, 2, 1 << i).transpose(1, 0, 2)
        a[:], b[:] = a+b, a-b
    return out


def spectrum(words):
    # For the predicted sign (-1)^logical use a Walsh expansion in syndrome
    # bits. Each term also includes the true observable. On each data site,
    # X/Z/Y have equal probability: the expected product character is
    # (1-4p/3)^k for k sites in the union of the two character supports.
    def supports(cols):
        v = np.zeros(N, np.uint32)
        labels = np.arange(N, 2*N)
        for i, col in enumerate(cols):
            signs = labels & col
            v |= np.array([int(x).bit_count() % 2 for x in signs], np.uint32) << i
        return v

    wx, wz = supports(X), supports(Z)
    pop = np.array([i.bit_count() for i in range(8192)], np.uint8)

    def weight(a):
        return pop[a & 8191] + pop[a >> 13]

    f = {key: transform(1-2*(w.astype(np.int64) >> 12)) for key, w in words.items()}
    joint = {key: np.zeros(26, np.int64) for key in words}
    for i in range(0, N, 128):
        union = weight(wx[i:i+128, None] | wz)
        for key, arr in f.items():
            coeff = arr[i:i+128, None] * arr
            # Integer-valued sums remain exact in binary64: the sum of
            # absolute weights cannot exceed 4096^4 = 2^48.
            joint[key] += np.bincount(union.ravel(), coeff.ravel(), minlength=26).astype(np.int64)
    single = {key: np.bincount(weight(wx), arr, minlength=26).astype(np.int64)
              for key, arr in f.items()}
    return single, joint


def failures_by_weight(single, joint=None):
    # Expand in x=P(I), y=P(each non-I). An inactive site contributes
    # x+3y; an active site contributes x-y. For independent binary faults
    # use x+y and x-y instead. Success is (1+A)(1+B)/4, signs include truth.
    if joint is None:
        d, norm = 1, 2*N
        signed = list(map(int, single))
    else:
        d, norm = 3, 4*N*N
        signed = [2*N*int(a)+int(b) for a, b in zip(single, joint)]
    result = []
    for w in range(26):
        total = math.comb(25, w)*d**w
        numerator = (norm - N**(1 if d == 1 else 2))*total
        for k, s in enumerate(signed):
            numerator -= s*sum((-1)**i * math.comb(k, i) * math.comb(25-k, w-i)
                               * d**(w-i) for i in range(w+1))
        count, rem = divmod(numerator, norm)
        require(rem == 0 and 0 <= count <= total, "invalid exact coefficient")
        result.append(count)
    return result


def low_weight(words):
    # Physical Pauli enumeration including Y's on the *same* site.
    counts = {key: [0]*4 for key in words}
    witness = {}
    for k in range(4):
        for sites in itertools.combinations(range(25), k):
            for labels in itertools.product((1, 2, 3), repeat=k):
                a = b = 0
                for q, t in zip(sites, labels):
                    if t & 1:
                        a ^= X[q]
                    if t & 2:
                        b ^= Z[q]
                for key, w in words.items():
                    if ((int(w[a%N]) ^ a) | (int(w[b%N]) ^ b)) & N:
                        counts[key][k] += 1
                        if key not in witness:
                            witness[key] = [" XZY"[t]+str(q) for q, t in zip(sites, labels)]
    return counts, witness


def risk(counts, p, d):
    return sum(c*(1-p)**(25-i)*(p/d)**i for i, c in enumerate(counts))


def rates(words, dist):
    single, joint = spectrum(words)
    small, witness = low_weight(words)
    out = {}
    ss = np.arange(N)
    for key, w in words.items():
        fail = dist[:, ss + N*(1-(w.astype(np.int64) >> 12))].sum(axis=1).tolist()
        require(failures_by_weight(single[key]) == fail, "binary counts disagree")
        depol = failures_by_weight(single[key], joint[key])
        require(depol[:4] == small[key] and depol[:3] == [0]*3 and depol[3] > 0,
                "Pauli counts disagree or t=2 failure")
        out[key] = dict(valid_syndromes_per_component=N,
                        successful_paulis_w012=[1, 75, 2700],
                        first_failure=witness[key],
                        binary_misses_w0_to_25=fail, pauli_misses_w0_to_25=depol,
                        logical_disagreements_vs_stripe=int(np.count_nonzero(w != words["stripe"])))
    curves = []
    for p in RATES:
        # Quality-only lower bound for independent components: posterior
        # logical class per syndrome, with exact integer likelihoods.
        den = p.denominator
        likelihood = np.array([p.numerator**k * (den-p.numerator)**(25-k)
                               for k in range(26)], dtype=object) @ dist
        best = Fraction(int(np.minimum(likelihood[:N], likelihood[N:]).sum()), den**25)
        row = dict(p=float(p), independent_XZ_MAP_floor=float(best*(2-best)))
        for key, info in out.items():
            binary = risk(info["binary_misses_w0_to_25"], p, 1)
            require(binary >= best, "below posterior floor")
            row[key] = dict(component=float(binary), independent_XZ=float(binary*(2-binary)),
                            depolarizing=float(risk(info["pauli_misses_w0_to_25"], p, 3)))
        curves.append(row)
    return dict(decoders=out, curves=curves)


def native(lib, which, data):
    out = np.empty_like(data)
    args = (which, len(data), data.ctypes.data, out.ctypes.data)
    lib.patch_batch(*args)
    return out


def validate(lib, match):
    dist = weight_distribution()
    ids = np.arange(N, dtype=np.uint32)
    shots = ids | ((4095-ids) << 16)
    pairs = shots.view(np.uint8).reshape(-1, 2)
    physical = np.empty_like(ids)
    lib.patch_physical(physical.ctypes.data)
    mwpm = packed(blossom("physical"), pairs).view("<u4").ravel()[::2]
    unit_min = np.argmax((dist[:, :N] + dist[:, N:]) > 0, axis=0)
    require(all(int(mask).bit_count() == d for mask, d in zip(mwpm, unit_min)),
            "not minimum weight")
    pre = np.array([prefix(s) for s in range(N)], dtype=np.uint32)
    stripe = pre | np.array([N*vote(int(p)) for p in pre], dtype=np.uint32)
    words = {"stripe": stripe}
    for name, raw in (("uf", physical), ("mwpm", mwpm)):
        effects = np.array([state(int(x)) for x in raw], dtype=np.uint32)
        require(np.all(raw < 1 << 25) and np.array_equal(effects % N, ids), name+" syndrome")
        words[name] = pre | (effects & N)
    for name, w in words.items():
        require(all(state(expand(int(word))) == (s | (int(word)&N))
                    for s, word in enumerate(w)), name+" canonical expansion")
    for j, name in enumerate(("stripe", "stripe", "uf", "mwpm")):
        w = words[name]
        require(np.array_equal(native(lib, j, shots), w | (w[::-1] << 16)), name+" wire pairs")
    w = words["mwpm"]
    require(np.array_equal(packed(match["mwpm"], pairs).reshape(-1, 4).view("<u4").ravel(),
                           w | (w[::-1] << 16)), "MWPM wire pairs")
    require(np.array_equal(packed(match["mwpm_bit"], pairs).ravel(),
                           w[shots.view("<u2")] >> 12), "MWPM observable")
    return words, dist


def inputs(n):
    # Same dense stress permutation as the accelerator driver.
    x = np.arange(n, dtype=np.uint32)
    x ^= x >> 16
    x *= np.uint32(0xd168aaad)
    x ^= x >> 15
    x *= np.uint32(0xaf723597)
    x ^= x >> 15
    yield "dense", (x & 4095) | ((x & 0xfff000) << 4)
    rng = np.random.default_rng(25015)
    s = np.zeros(n*2, np.uint16)
    for col in X:
        s ^= (rng.random(n*2) < 0.01).astype(np.uint16) * (col & (N-1))
    yield "independent_XZ_p0.01", s.view(np.uint32)


def bench(lib, match, words, n, sweeps, pressure_mib):
    pad = np.zeros(pressure_mib*2**20, np.uint8)
    summary = []
    order = ["swar", "lut", "uf", "mwpm_compiled", "mwpm", "mwpm_bit"]
    for kind, data in inputs(n):
        for cases in (1, n):
            if cases == 1 and kind != "dense":
                continue
            # Avoid using the all-clear index 0 for single-shot latency.
            batch = data[1:2].copy() if cases == 1 else data
            src = batch.view(np.uint8).reshape(-1, 2)
            dst = np.empty_like(batch)
            args = (cases, batch.ctypes.data, dst.ctypes.data)
            expected = {}
            for key in order:
                table = words["stripe" if key in ("swar", "lut") else key.split("_")[0]]
                expected[key] = table[batch.view("<u2")]
                if key == "mwpm_bit":
                    expected[key] >>= 12
            stats = {key: [] for key in order}
            # Prime once, then alternate forward/reverse. Apply identical
            # cache pressure before *each* timed invocation, not per sweep.
            for r in range(-1, sweeps):
                for key in (order if r % 2 == 0 else order[::-1]):
                    if r >= 0:
                        np.add(pad, np.uint8(1), out=pad)
                    if key in match:
                        m = match[key]
                        t = perf_counter_ns()
                        answer = packed(m, src)
                        elapsed = perf_counter_ns()-t
                        got = answer.ravel() if key == "mwpm_bit" else answer.view("<u2").ravel()
                    else:
                        elapsed = lib.patch_batch(order.index(key), *args)
                        got = dst.view("<u2")
                    require(np.array_equal(got, expected[key]), "timing mismatch "+key)
                    if r >= 0:
                        stats[key].append(elapsed)
            for key, samples in stats.items():
                med = float(np.median(samples))
                summary.append(dict(input=kind, decoder=key, shots=cases,
                                    first_pair=int(batch[0]), batch_ns=samples,
                                    median_batch_us=med/1000, median_ns_per_pair=med/cases,
                                    Mpairs_per_second=1000*cases/med))
    return summary


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("library", type=Path)
    parser.add_argument("--batch", type=int, default=65536)
    parser.add_argument("--sweeps", type=int, default=20)
    parser.add_argument("--pressure-mib", type=int, default=96)
    args = parser.parse_args()
    require(sys.byteorder == "little" and 2 <= args.batch < (1 << 32)
            and args.sweeps >= 0 and args.pressure_mib >= 0, "unsupported configuration")
    lib = ct.CDLL(str(args.library.resolve()))
    lib.patch_batch.argtypes = [ct.c_uint32, ct.c_uint32, ct.c_void_p, ct.c_void_p]
    lib.patch_batch.restype = ct.c_uint64
    lib.patch_physical.argtypes = [ct.c_void_p]
    lib.patch_physical.restype = None
    match = {"mwpm": blossom("wires"), "mwpm_bit": blossom("logical")}
    words, dist = validate(lib, match)
    result = rates(words, dist)
    result["versions"] = {p: version(p) for p in ("pymatching", "numpy", "scipy")}
    result.update(host=platform.machine(), python=platform.python_version(),
                  pressure_MiB=args.pressure_mib, sweeps=args.sweeps,
                  shots="X,Z pair; 12-bit syndrome to canonical 13-bit word per component;"
                        " mwpm_bit is logical-only (different output)")
    if args.sweeps:
        result["timings"] = bench(lib, match, words, args.batch, args.sweeps, args.pressure_mib)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
