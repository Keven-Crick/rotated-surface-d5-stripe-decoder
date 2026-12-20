# Copyright (c) 2026 Keven Crick
# SPDX-License-Identifier: Apache-2.0
"""External comparator only. Perfect measurement; no service timing inferred."""
from fractions import Fraction as F
from importlib.metadata import version
from pathlib import Path
from math import comb,sqrt
import hashlib,sys,json
import numpy as np
import pymatching as pm
import stim
from compare import N,X,Z,require,packed,blossom,failures_by_weight

def targets(v,sector):
    d=['D'+str(12*sector+i) for i in range(12) if v>>i&1]
    require(len(d) in (1,2),'not a graphlike component')
    return ' '.join(d+(['L'+str(sector)] if v&N else []))

def build(bp):
    p=float(F(bp,10000))
    # Independent X, Z, Y mechanisms, each with probability r.
    # The final three nonidentity probabilities are each r(1-r)=p/3.
    r=(2*p/3)/(1+sqrt(1-4*p/3))
    require(abs(r*(1-r)-p/3)<1e-16,'model mismatch')
    text=[]
    for x,z in zip(X,Z):
        left,right=targets(x,0),targets(z,1)
        for t in (left,right,left+' ^ '+right):text.append(f'error({r:.17g}) '+t)
    model=stim.DetectorErrorModel('\n'.join(text))
    require((model.num_observables,model.num_detectors,model.num_errors)==(2,24,75),'bad DEM')
    print('fit_bp',bp,'mechanism_p',repr(r),'DEM_sha256',hashlib.sha256(str(model).encode()).hexdigest(),flush=True)
    return model

def select(model,corr):
    m=pm.Matching.from_detector_error_model(model,enable_correlations=corr)
    require(m.num_detectors==24 and m.num_fault_ids==2,'wrong graph')
    out=np.empty(N*N,np.uint8)
    for i in range(0,N*N,65536):
        x=np.arange(i,i+65536,dtype='<u4').view(np.uint8).reshape(-1,4)
        code=m.decode_batch(np.ascontiguousarray(x[:,:3]),bit_packed_shots=True,
                            bit_packed_predictions=True,enable_correlations=corr)
        require(code.shape==(65536,1) and code.max()<4,'width')
        out[i:i+65536]=code[:,0]
    return out

def spectrum(v):
    # Expand three nontrivial logical signs, using only integer operations.
    def directions(cols):
        a=np.zeros(2*N,np.uint32)
        k=np.arange(2*N)
        for i,col in enumerate(cols):
            a |= np.array([int(q).bit_count()%2 for q in k&col],np.uint32)<<i
        return a.reshape(2,N)
    dx= directions(X)
    dz= directions(Z)
    pop=np.array([i.bit_count() for i in range(8192)],np.uint8)
    support=np.zeros(26,np.int64)
    for h in (1,2,3):
        f=np.array([1-2*((q&h).bit_count()%2) for q in range(4)],np.int32)[v]
        # All intermediate absolute values <= 2^24; no normalization.
        for bit in range(24):
            r=f.reshape((-1,2,1<<bit))
            a,b=r[:,0,:],r[:,1,:]
            lo=a.copy()
            a+=b;np.subtract(lo,b,out=b)
        for i in range(0,N,128):
            u=dz[h>>1,i:i+128,None] | dx[h&1]
            w=pop[u&8191]+pop[u>>13]
            # group absolute sums <= 2^48: integer-exact binary64 bins
            support+=np.bincount(w.ravel(),f[i*N:(i+128)*N],minlength=26).astype(np.int64)
    return failures_by_weight([0]*26,support.tolist())

def triples(out):
    # Independent direct check of all low-weight failures.
    labels=[]
    for a,b in zip(X,Z):
        x=(a&4095)|((a>>12)<<24)
        z=((b&4095)<<12)|((b>>12)<<25)
        labels.append((x,z,x^z))
    hist=[0]*4
    def visit(u,k,n):
        hist[k]+=int(int(out[u&0xffffff])!=(u>>24))
        if k<3:
            for i in range(n,25):
                for v in labels[i]:visit(u^v,k+1,i+1)
    visit(0,0,0)
    return hist

def main(bp):
    print('versions',*[version(x) for x in ('pymatching','stim','numpy','scipy')],flush=True)
    m=build(bp)
    single=packed(blossom('logical'),np.arange(N,dtype='<u2').view('u1').reshape(-1,2)).ravel()
    unit=(single[None,:]|(single[:,None]<<1)).ravel()
    plain=select(m,False)
    corr=select(m,True)
    raw=json.loads((Path(__file__).resolve().parents[1]/'evidence/classical.json').read_text())
    for tag,bank in [('unit',unit),('dem',plain),('correlated',corr)]:
        counts=spectrum(bank)
        require(triples(bank)==counts[:4],'fault parity')
        if tag=='unit':
            require(counts==raw['decoders']['mwpm']['pauli_misses_w0_to_25'],'unit mismatch')
        print(tag,'pairs',len(bank),'different_unit',np.count_nonzero(unit!=bank),
              'different_dem',np.count_nonzero(plain!=bank),'sha256',hashlib.sha256(bank).hexdigest())
        print(tag,'misses',*counts)
        for k in (1,2,5,10,20,50,100):
            p=F(k,10000)
            prob=sum(t*(1-p)**(25-j)*(p/3)**j for j,t in enumerate(counts))
            print(tag,'logical',k,float(prob))
    print('correlated_exhaustive=PASS')

if __name__=='__main__':main(int(sys.argv[1]) if len(sys.argv)>1 else 100)
