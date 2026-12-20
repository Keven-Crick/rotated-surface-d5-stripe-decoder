# Copyright (c) 2026 Keven Crick
# SPDX-License-Identifier: Apache-2.0
"""Host-only batch timings. Matching is never replaced by a time model."""
import argparse
import ctypes as ct
import csv
import json
from pathlib import Path
from statistics import median,mean
from time import perf_counter_ns
import numpy as np
from curves import X,D,columns,spacetime,packed,sample,require

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("library");ap.add_argument("decisions");ap.add_argument("output")
    ap.add_argument("--strict",action="store_true",help="complete the radius-three detector shell")
    ap.add_argument("--weighted",action="store_true",help="use log-odds matching with independent duplicate edges")
    ap.add_argument("--bridge",action="store_true",help="add sparse matching when the complete radius test misses")
    args=ap.parse_args()
    require(not args.bridge or args.strict,"the bridge arm requires --strict")
    lib=ct.CDLL(str(Path(args.library).resolve()))
    lib.prepare.argtypes=[]
    lib.prepare.restype=None
    ptr=ct.c_void_p
    gather=lib.gather_strict if args.strict else lib.gather_clock
    if args.bridge:gather=lib.gather_bridge
    gather.argtypes=[ptr,ptr,ptr,ptr,ct.c_uint32]+[ct.c_uint32]*int(args.bridge)
    gather.restype=ct.c_uint32
    lib.complete.argtypes=[ptr,ptr,ptr,ct.c_uint32]
    lib.complete.restype=None
    lib.prepare()
    rows=list(csv.DictReader(open(args.decisions,encoding="ascii")))
    overrides={(int(r["a"])|(int(r["b"])<<12))<<(12*(int(r["step"])-1)):int(r["resolved"])
               for r in rows if r["unit"]!=r["resolved"]}
    keys=np.array([(int(r['a'])|(int(r['b'])<<12))<<(12*(int(r['step'])-1)) for r in rows],dtype="<u8")
    picks=np.array([int(r['resolved']) for r in rows],dtype=np.uint8)
    lib.settle.argtypes=[ptr,ptr,ct.c_uint32];lib.settle.restype=ct.c_uint32
    print("clock_masks",lib.settle(keys.ctypes.data,picks.ctypes.data,len(rows)))
    cols=columns(X);g=spacetime(cols)
    if args.weighted:
        from fractions import Fraction
        from merged import alternative
    pressure=np.zeros(96*1024*1024//8,dtype=np.uint64)
    def pm(h):return packed(g,h.view(np.uint8).reshape(-1,8)).ravel()
    def check(a,b):require(np.array_equal(a,b),"assembled decision mismatch")
    report=[]
    for n in [1,65536]:
        for tag,rate in [("sparse",.0001),("mid",.001),("high",.01),("stress",.05)]:
            if args.weighted:
                g=alternative(cols,Fraction(str(rate)))
                opponents=pm(keys)
                overrides={int(k):int(p) for k,y,p in zip(keys,opponents,picks) if y!=p}
                require(overrides,"no posterior overrides")
            # Fixed matched inputs. For one sample distinguish a known
            # contested pattern from vacuum, simple and unresolved inputs.
            h=sample(np.random.Generator(np.random.PCG64([9713,n,int(rate*10000)])),n,rate,cols)[0]&D
            if n==1:
                tag,x=dict(sparse=("vacuum",0),mid=("one",int(cols[1])&D),
                           high=("override",next(iter(overrides))),stress=("dense",D))[tag]
                h[0]=x
            answer=pm(h)
            routed=np.array([overrides.get(int(v),res) for v,res in zip(h,answer)],dtype=np.uint8)
            y=np.empty(n,np.uint8)
            pending=np.empty(n,dtype="<u8")
            idx=np.empty(n,dtype="<u4")
            call=(h.ctypes.data,y.ctypes.data,pending.ctypes.data,idx.ctypes.data,n)
            if args.bridge: call+=((6 if rate<=.01 else 4) if args.weighted else 0,)
            yy,ii=y.ctypes.data,idx.ctypes.data
            def full():return pm(h)
            def filtered():
                m=gather(*call)
                if m:
                    r=pm(pending[:m])
                    lib.complete(yy,r.ctypes.data,ii,m)
                return y
            count=int(gather(*call))
            ops=[full,filtered];expected=[answer,routed]
            for op,r in zip(ops,expected):check(op(),r)
            raw=[[],[]]
            for j in range(24):
                for arm in ([0,1] if j%2==0 else [1,0]):
                    pressure+=np.uint64(1)
                    t=perf_counter_ns()
                    out=ops[arm]()
                    elapsed=perf_counter_ns()-t
                    raw[arm].append(elapsed)
                    check(out,expected[arm])
            event=dict(n=n,case=tag,bridge=args.bridge,prior=rate if args.weighted else None,residual=count,changed=int((answer!=routed).sum()),
                       full_ns=raw[0],routed_ns=raw[1],
                       mean_us=[mean(v)/1000 for v in raw],
                       median_us=[median(v)/1000 for v in raw],
                       p99_us=[max(v)/1000 for v in raw],
                       aggregate_Mcomponents_s=[n*1000/mean(v) for v in raw],
                       medians_ratio=median(raw[0])/median(raw[1]),
                       paired_ratio=median(a/b for a,b in zip(*raw)))
            report.append(event)
            print("case",tag,n,count,event["median_us"],event["paired_ratio"])
    Path(args.output).write_text(json.dumps(report,indent=2)+"\n")
    print("matched_cpu=PASS")

if __name__=="__main__":
    main()
