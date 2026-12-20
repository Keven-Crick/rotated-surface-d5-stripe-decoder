# Copyright (c) 2026 Keven Crick
# SPDX-License-Identifier: Apache-2.0
"""Test just the five-layer detector bridge, without the six-KiB table."""
import ctypes as ct
from fractions import Fraction as Q
from itertools import combinations,islice
from pathlib import Path
import sys
import numpy as np
from curves import columns, X, packed, spacetime, require
from merged import alternative

def tests():
    # Independent of fault weights: all 60-detector sets through four,
    # unbiased fixed-size supports beyond that through the rejection case.
    b = np.uint64(1) << np.arange(60,dtype=np.uint64)
    for k in range(5):
        records=combinations(b.tolist(),k)
        while True:
            v=np.fromiter((sum(x) for x in islice(records,65536)),dtype="<u8")
            if not v.size: break
            yield k,v
    g=np.random.Generator(np.random.PCG64(7513287))
    for k in range(5,12):
        ids=g.random((65536,60)).argpartition(k-1,axis=1)[:,:k]
        yield k,np.bitwise_or.reduce(b[ids],axis=1)

def run(lib):
    c=columns(X)
    n=0
    for name,limit,graph in (("unit",0,spacetime(c)),("merged_1pct",6,alternative(c,Q(1,100))),
                             ("stress_5pct",4,alternative(c,Q(1,20)))):
        counts=np.zeros((12,4),dtype=np.int64)
        disagreement=None
        for k,a in tests():
            p=np.zeros(a.size,dtype=np.uint8)
            lib.bridge_only(a.ctypes.data,p.ctypes.data,a.size,limit)
            pm=packed(graph,a.view(np.uint8).reshape(-1,8)).ravel()
            require(int(p.max())<=2 and int(pm.max())<=1,"invalid decision")
            if k==11:require((p==2).all(),"input bound")
            active=p!=2
            bad=active & (pm!=p)
            if bad.any() and disagreement is None:
                t=np.flatnonzero(bad)[0]
                disagreement=(k,int(a[t]),int(p[t]),int(pm[t]))
            counts[k]+=[a.size,active.sum(),bad.sum(),(active & ((p^1)!=pm)).sum()]
        print("experiment",name,"columns=detectors,total,resolved,wrong,negative_control")
        for i,row in enumerate(counts): print(i,*row)
        summary=counts.sum(axis=0)
        print("total",name,*summary)
        require(not summary[2],f"wrong bridge selection {disagreement}")
        require(summary[1]==summary[3] and summary[1]>0,"opposite-bit control")
        n+=summary[0]
    print("bridge_conformance=PASS comparisons",n)

if __name__=="__main__":
    lib=ct.CDLL(str(Path(sys.argv[1]).resolve()))
    lib.prepare.argtypes=[];lib.prepare.restype=None;lib.prepare()
    lib.bridge_only.argtypes=[ct.c_void_p,ct.c_void_p,ct.c_uint32,ct.c_uint32]
    lib.bridge_only.restype=None
    run(lib)
