#!/usr/bin/env python3
# Copyright (c) 2026 Keven Crick
# SPDX-License-Identifier: Apache-2.0
"""Reduce one unmodified device log. No dependencies outside the standard library."""
from collections import defaultdict
from pathlib import Path
from statistics import mean,median
from math import ceil,isfinite
import csv,sys

FIELDS = ["contract","case","B","M","condition","graph_chain","arm","n",
          "device_mean_us","device_median_us","device_p99_us","aggregate_Munits_s",
          "host_mean_us","host_median_us","host_p99_us",
          "best_equivalent","best_div_arm_medians","paired_median",
          "best_first_paired","arm_first_paired","best_div_arm_means"]

def vector(xs):
    if not xs:
        return [""]*3
    if min(xs)<=0 or not all(isfinite(v) for v in xs):
        raise ValueError("bad duration")
    return [mean(xs),median(xs),sorted(xs)[ceil(.99*len(xs))-1]]

def table(log):
    samples=defaultdict(lambda:defaultdict(dict))
    expected=0
    wake={}
    for s in log.splitlines():
        if not (s.startswith("sample ") or s.startswith("median ")):
            continue
        z=dict(k.split("=",1) for k in s.split()[1:] if "=" in k)
        if s.startswith("median "):
            expected=int(z["n"])
            wake[z["mode"]]=int(z["reps"])
            continue
        n=int(z["B"])
        i=int(z["rep"])
        def add(key,arm,t,w,order):
            q=samples[key][arm]
            if i in q:
                raise ValueError("repeated observation")
            q[i]=float(t),float(w) if w is not None else None,order
        if 'task' in z:
            key=("wires",z["task"],n,1,z["mode"],int(z["graph"]))
            add(key,["omma","alu","lut"][int(z["arm"])],z["event_us"],z["host_us"],int(z["order"]))
        elif 'rounds' in z:
            key=("frame",z["rounds"],n,1,"pressure",1)
            add(key,z["arm"],z["event_us"],z["submit_sync_us"],int(z["order"]))
        else:
            for kind,arms in (("full",["dense","fused","sparse","expanded_omma"]),
                              ("compact",["class","class_fused","class_omma"])):
                key=(kind,z['S'],n,int(z["M"]),z['mode'],1 if z["mode"]=="cold" else 0)
                for a,k in enumerate(arms):
                    add(key,k,z[k],None,-a if i%2 else a)
    if not samples:
        raise ValueError("no graph measurements")
    for key,arms in sorted(samples.items()):
        kind,_,b,m,condition,chain=key
        if not chain:key=(*key[:-1],wake[condition])
        count=24 if kind=="wires" else 40 if kind=="frame" else expected
        if count<=0 or any(set(t)!=set(range(count)) for t in arms.values()):
            raise ValueError("incomplete cell")
        ref={"frame":["swar","lut","bitstripe"],"wires":["alu","lut"],
             "compact":["class","class_fused"],"full":["dense","fused","sparse"]}[kind]
        times=lambda k:[r[0] for r in arms[k].values()]
        best=min(ref,key=lambda k:median(times(k)))
        for k,v in sorted(arms.items()):
            a=vector(times(k))
            h=vector([r[1] for r in v.values() if r[1] is not None])
            rel=[""]*6
            if k.endswith("omma"):
                pairs=[(arms[best][i][0]/r[0],arms[best][i][2]<r[2]) for i,r in v.items()]
                bucket=lambda m:median([x for x,y in pairs if y==m])
                rel=[best,median(times(best))/a[1],median([p[0] for p in pairs]),bucket(True),bucket(False),mean(times(best))/a[0]]
            yield [*key,k,count,*a,b*m/a[0],*h,*rel]

if __name__=="__main__":
    wr=csv.writer(sys.stdout,lineterminator="\n")
    wr.writerow(FIELDS)
    for row in table(Path(sys.argv[1]).read_text()):
        wr.writerow([round(x,8) if isinstance(x,float) else x for x in row])
