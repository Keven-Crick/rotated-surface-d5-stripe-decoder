# Copyright (c) 2026 Keven Crick
# SPDX-License-Identifier: Apache-2.0
"""Independent PyMatching reference, paired sweeps and routing check."""
import argparse
import csv
import ctypes as ct
import json
from math import comb
from pathlib import Path
import numpy as np
from curves import (X,Z,D,FAULTS,RATES,columns,spacetime,packed,sample,require,wilson)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("library")
    p.add_argument("table")
    p.add_argument("out")
    p.add_argument("--shots",type=int,default=1_000_000)
    args=p.parse_args()
    cols=columns(X),columns(Z)
    matcher=spacetime(cols[0])
    records=list(csv.DictReader(open(args.table,encoding="ascii")))
    signatures=np.array([int(r["a"])<<(12*(int(r["step"])-1)) |
                             int(r["b"])<<(12*int(r["step"])) for r in records],dtype="<u8")
    order=signatures.argsort()
    signatures=signatures[order]
    answers={k:np.asarray([int(r[k]) for r in records],dtype=np.uint8)[order]
             for k in ("unit","triple","resolved")}
    lib=ct.CDLL(str(Path(args.library).resolve()))
    lib.prepare.argtypes=[]
    lib.prepare.restype=None
    lib.prepare()
    lib.route.argtypes=[ct.c_void_p,ct.c_void_p,ct.c_uint]
    lib.route.restype=None
    lib.settle.argtypes=[ct.c_void_p,ct.c_void_p,ct.c_uint]
    lib.settle.restype=ct.c_uint
    aux=lib.settle(signatures.ctypes.data,answers["resolved"].ctypes.data,len(signatures))
    print("clock_masks",aux)
    lib.scored.argtypes=lib.route.argtypes
    lib.scored.restype=None
    lib.strict_volume.argtypes=lib.route.argtypes
    lib.strict_volume.restype=None

    def pm(x):
        if not len(x):
            return np.empty(0,dtype=np.uint8)
        return packed(matcher,np.ascontiguousarray(x).view(np.uint8).reshape(-1,8)).ravel()

    def route(x,clocked=False):
        r=np.empty(len(x),dtype=np.uint8)
        (lib.strict_volume if clocked==2 else lib.scored if clocked else lib.route)(x.ctypes.data,r.ctypes.data,len(x))
        return r

    def score(e):
        t=np.ascontiguousarray(e & D,dtype="<u8")
        truth=(e >> 60).astype(np.uint8)
        base=pm(t)
        where=np.minimum(np.searchsorted(signatures,t),len(signatures)-1)
        active=signatures[where]==t
        require(np.array_equal(base[active],answers["unit"][where[active]]),"tie drift")
        literal=np.where(active,answers["triple"][where],base)
        resolved=np.where(active,answers["resolved"][where],base)
        r=route(t)
        skip=(r&2)==0
        require(np.all((~active)|skip),"missed eligible override")
        # Invoke matching only for the residual rows. This must reconstruct
        # exactly the same policy as the full decode with the finite override.
        hybrid=r&1
        hybrid[~skip]=pm(t[~skip])
        require(np.array_equal(literal,hybrid),"bypass mismatch")
        c=route(t,True)
        require(np.array_equal(c&2,r&2),"modified coverage")
        require(np.array_equal(np.where(skip,c&1,base),resolved),"clock posterior mismatch")
        f=route(t,2)
        require(not np.any((c&2)<(f&2)),"non-monotone coverage")
        require(np.array_equal(np.where(f&2,base,f&1),resolved),"full shell mismatch")
        return np.stack([truth^base,truth^(r&1),truth^literal,truth^resolved,
                         (~skip).astype(np.uint8),base^literal,base^resolved,f>>1])

    names=["unit_fail","compact_fail","routed_fail","resolved_fail","fallback",
           "decision_changes","resolved_changes","outside_shell"]
    def counts(v):
        return dict(zip(names,v.tolist()))
    require(np.array_equal(pm(signatures),answers["unit"]),"wrong opponent")
    require(np.array_equal(route(signatures),answers["triple"]),"routing table")
    require(np.array_equal(route(signatures,True),answers["resolved"]),"posterior table")
    exact=[]
    i,j=np.triu_indices(FAULTS,1)
    a=cols[0];two=a[i]^a[j]
    for w,blocks in enumerate(([np.zeros(1,np.uint64)],[a],[two],
                              (two[j<k]^a[k] for k in range(2,FAULTS)))):
        h=np.zeros(len(names),np.int64);n=0
        for block in blocks:
            h+=score(block).sum(axis=1,dtype=np.int64)
            n+=len(block)
        require(n==comb(FAULTS,w),"missing cases")
        require(h[-1]==0,"incomplete shell recognition")
        require(h[:4].tolist()==([0]*4 if w<3 else [6224,5092,5092,5092]),"wrong stratum")
        exact.append(dict(weight=w,n=n,**counts(h)))
    rates=[]
    for rate in RATES:
        pval=rate/10000
        rng=[np.random.Generator(np.random.PCG64([251735,rate,k])) for k in (0,1)]
        stats=np.zeros((3,len(names)),np.int64)
        contrast=np.zeros((3,2),np.int64)
        for off in range(0,args.shots,65536):
            n=min(65536,args.shots-off)
            x,z=[score(sample(rng[b],n,pval,cols[b])[0]) for b in (0,1)]
            both=x|z
            for k,stage in enumerate((x,z,both)):
                stats[k]+=stage.sum(axis=1,dtype=np.int64)
            for k in (1,2,3):
                contrast[k-1,0]+=np.sum(both[0] & (1-both[k]))
                contrast[k-1,1]+=np.sum((1-both[0]) & both[k])
        rates.append(dict(p=pval,n=args.shots,x=counts(stats[0]),z=counts(stats[1]),
            pair=counts(stats[2]),rescued_introduced=contrast.tolist(),
            paired_routed_wilson=wilson(int(stats[2,2]),args.shots)))
        print(pval,counts(stats[2]))
    Path(args.out).write_text(json.dumps(dict(cohort="same streams as five.json",
        component_exact=exact,paired=rates,clock_masks=aux),indent=2)+"\n",encoding="ascii")
    print("routing=PASS")

if __name__=="__main__":
    main()
