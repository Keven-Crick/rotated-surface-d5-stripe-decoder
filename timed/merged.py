# Copyright (c) 2026 Keven Crick
# SPDX-License-Identifier: Apache-2.0
"""Stronger MWPM comparison: collapse independent parallel edges by XOR probability."""
from collections import Counter
from fractions import Fraction as Q
from math import comb, log
from pathlib import Path
import argparse
import json

import numpy as np
import pymatching as pm

from curves import columns, X, Z, D, packed, FAULTS, RATES, sample
from gain import probability, records, require, signed_margin


def alternative(cols,p):
    g=pm.Matching()
    counts=Counter(cols.tolist())
    for col,m in counts.items():
        det,bit=col & D,col>>60
        nd=[k for k in range(60) if det & (1<<k)]
        # q(P xor ... xor P) exactly as a rational, then binary64 log.
        q=(1-(1-2*p)**m)/2
        options=dict(weight=log(float((1-q)/q)),error_probability=float(q),
                     fault_ids={0} if bit else set())
        if len(nd)==1:g.add_boundary_edge(*nd,**options)
        else:
            require(len(nd)==2)
            g.add_edge(*nd,**options)
    require((g.num_detectors,g.num_edges,g.num_fault_ids)==(60,153,1))
    return g


def main():
    flags=argparse.ArgumentParser()
    flags.add_argument('bank')
    flags.add_argument('output')
    flags.add_argument('--shots',type=int,default=1_000_000)
    args=flags.parse_args()
    rows,detect=records(args.bank)
    select=[]
    for r in rows:
        sign,_,ok=signed_margin(r[6:])
        require(ok>0)
        select.append(int(sign<0))
    idx=np.argsort(detect)
    keys=detect[idx]
    decision=np.array(select,np.uint8)[idx]
    a,z=columns(X),columns(Z)
    i,j=np.triu_indices(FAULTS,1)
    two=a[i]^a[j]
    data=[]
    for rate in RATES:
        p=Q(rate,10000)
        alg=alternative(a,p)
        def decoder(h):
            b=np.ascontiguousarray(h,dtype='<u8').view(np.uint8).reshape(-1,8)
            return packed(alg,b).ravel()
        ref=decoder(detect)
        require(np.array_equal(ref,decoder(detect[::-1])[::-1]))
        require(np.array_equal(ref,np.concatenate([decoder(a0) for a0 in np.array_split(detect,9)])))
        gain=[0]*(len(rows[0])-6)
        for r,full,y in zip(rows,ref.tolist(),select):
            for k,v in enumerate(r[6:]):
                gain[k]+=(full-y)*v
        lo,hi=probability(gain,p)
        require(lo>0)
        def results(v):
            d=v&D
            gold=(v>>60).astype(np.uint8)
            pred=decoder(d)
            hit=np.minimum(np.searchsorted(keys,d),len(keys)-1)
            known=keys[hit]==d
            require(np.array_equal(ref[idx[hit[known]]],pred[known]))
            proposed=np.where(known,decision[hit],pred)
            return np.stack([gold^pred,gold^proposed,pred^proposed])
        failures=[]
        for t,blocks in enumerate(([np.zeros(1,np.uint64)],[a],[two],
                                (two[j<k]^a[k] for k in range(2,FAULTS)))):
            n=0;count=np.zeros(3,np.int64)
            for b in blocks:
                count+=results(b).sum(axis=1,dtype=np.int64)
                n+=len(b)
            require(n==comb(FAULTS,t))
            if t<=2: require(count.tolist()==[0,0,0])
            else: require(count[0]-count[1]==gain[3])
            failures.append(count.tolist())
        trials=[np.random.Generator(np.random.PCG64([251735,rate,k])) for k in (0,1)]
        both=np.zeros(3,np.int64)
        for off in range(0,args.shots,65536):
            n=min(args.shots-off,65536)
            r,s=[results(sample(rng,n,float(p),col)[0]) for rng,col in zip(trials,(a,z))]
            both+=(r|s).sum(axis=1,dtype=np.int64)
        # Store exact numerator/denominator in base ten; the displayed decimals
        # are for reading and may round to the same binary64 value.
        data.append(dict(p=float(p),decision_changes=int(np.sum(ref!=select)),
             coefficient_gain=gain,component_interval=[str(lo),str(hi)],
             component_for_display=[float(lo),float(hi)],
             columns=['merged','merged_with_resolved','changed_any'],
             component_through_three=failures,paired_n=args.shots,paired=both.tolist()))
        print(float(p),failures[3],float(lo),float(hi),both.tolist())
    Path(args.output).write_text(json.dumps(data,indent=2)+"\n",encoding="ascii")
    print("merged=PASS")

if __name__=="__main__":
    main()
