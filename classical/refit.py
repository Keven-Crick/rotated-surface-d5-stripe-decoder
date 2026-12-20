#!/usr/bin/env python3
# Copyright (c) 2026 Keven Crick
# SPDX-License-Identifier: Apache-2.0
"""Re-fit correlated matching at each indicated channel. No MC."""
from itertools import combinations,product
from math import comb
from fractions import Fraction as F
from pathlib import Path
import sys,hashlib
import numpy as np
from correlated import build,pm,require,N,X,Z

def faults():
    data=[]
    for a,b in zip(X,Z):
        x=(a&4095)|((a>>12)<<24)
        z=((b&4095)<<12)|((b>>12)<<25)
        data.append((x,z,x^z))
    def patterns(k):
        for sites in combinations(data,k):
            for acts in product(*sites):
                v=0
                for a in acts:v^=a
                yield v
    return [np.fromiter(patterns(j),np.uint32,comb(25,j)*3**j) for j in range(5)]

def main():
    fs=faults()
    full=np.concatenate(fs)
    synd,inv=np.unique(full&0xffffff,return_inverse=True)
    shots=synd.astype('<u4',copy=False).view('u1').reshape(-1,4)
    shots=np.ascontiguousarray(shots[:,:3])
    print('patterns',full.size,'unique',len(synd),'hist',*(len(q) for q in fs))
    require((full.size,len(synd))==(1089526,413129),'support')
    start=Path(__file__).resolve().parents[1]/'evidence'
    previous=(start/'correlated.log').read_text().split('correlated misses ')[1].splitlines()[0]
    pinned=list(map(int,previous.split()))
    for bp in (1,2,5,10,20,50,100):
        m=pm.Matching.from_detector_error_model(build(bp),enable_correlations=True)
        bank=m.decode_batch(shots,bit_packed_shots=True,bit_packed_predictions=True,
                            enable_correlations=True)
        require(bank.shape==(len(synd),1) and bank.max()<4,'packed shape')
        misses=(bank[inv.ravel(),0]!=(full>>24))
        counts=[];i=0
        for arr in fs:
            counts.append(int(misses[i:i+len(arr)].sum()))
            i+=len(arr)
        require(counts[:3]==[0,0,0] and i==len(full),'radius')
        if bp==100:require(counts==pinned[:5],'full-spectrum mismatch')
        p=F(bp,10000)
        lo=sum(n*(1-p)**(25-j)*(p/3)**j for j,n in enumerate(counts))
        tail=sum(comb(25,j)*(1-p)**(25-j)*p**j for j in range(5,26))
        print('refit',bp,'misses',*counts,'lo',float(lo),'hi',float(lo+tail),
              'sha256',hashlib.sha256(bank).hexdigest())
    print('refit=PASS')

if __name__=='__main__':main()
