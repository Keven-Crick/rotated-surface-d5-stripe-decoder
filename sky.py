# Copyright (c) 2026 Keven Crick
# SPDX-License-Identifier: Apache-2.0
"""Compare exact finite counts with an independently bounded optimum."""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import csv,sys,json
from paired import independent,inverse,rows,check

def qt(d):
    check(d[:3]==[0]*3 and d[3]==2208)
    a=d[3:]
    for _ in range(5):
        b=[a[0]]
        for q in a[1:-1]:b.append(q+b[-1])
        check(a[-1]==-b[-1])
        a=b
    check(len(a)==18)
    return a

def main(artifacts):
    src=Path(__file__).resolve().parent/'evidence'
    mw=json.loads((src/'classical.json').read_text())['decoders']['mwpm']['pauli_misses_w0_to_25']
    logs=artifacts/'sky.log'
    text=logs.read_text()
    check('optimal_envelope=PASS' in text and 'power=98 sites=25' in text and 'keys=49273 image=101376 t2=PASS' in text)
    check('response=PASS' in (artifacts/'response.log').read_text())
    values={'sector':mw}
    for name in ('paired','ridge','shelf'):
        if name=='paired':d=independent(src)
        else:
            s,=rows(artifacts/'response.log',name)
            d=inverse(s)
        v=values[name]=[a-b for a,b in zip(mw,d)]
        check(all(0<=c<=3**k*comb(25,k) for k,c in enumerate(v)))
        check(v[:4]==[0,0,0,2464])
        if name=='ridge':check(v[4]==148400)
        print(name,'misses',*v)
        q=qt(d)
        print(name,'positive_quotient',min(q)>0,'ascending',*q[::-1])
    keys=list(values)
    scale=1<<124
    # 25 truncated multiplications, 2^24 characters, 3 scores / 4.
    radius=F(3*25*2**24,4*2**98)
    print('envelope_radius',radius,float(radius))
    obs={}
    for line in text.splitlines():
        if not line.startswith('bp='):continue
        cols=dict(t.split('=') for t in line.split())
        rate=int(cols['bp'])
        check(rate not in obs)
        obs[rate]={k:F(int(cols[k],16),scale) for k in keys+['optimal']}
    check(set(obs)=={100,10,1})
    out=(artifacts/'optimum.csv')
    with out.open('w') as f:
        wr=csv.writer(f,lineterminator='\n')
        wr.writerow(['physical_p']+keys+['optimal_centre','cert_radius','ridge_relative_excess_ub','shelf_relative_excess_ub','shelf_gain_vs_unit'])
        for bp in (1,10,100):
            p=F(bp,10000)
            def risk(c):return sum(t*(p/3)**k*(1-p)**(25-k) for k,t in enumerate(c))
            val={k:risk(values[k]) for k in keys}
            q=obs[bp]
            for k in keys:
                check(abs(q[k]-val[k])<=radius)
                check(q[k]>=q['optimal'])
            best=q['optimal']-radius
            check(best>0)
            row=[p]+[val[k] for k in keys]+[q['optimal'],radius,val['ridge']/best-1,val['shelf']/best-1,
                       1-val['shelf']/val['sector']]
            # The hexadecimal centre and common radius, not rounded
            # display strings, are the rigorous endpoints.
            wr.writerow([float(t) for t in row])
            print('rate',bp,'best_ub_excess_ppm',float(10**6*(val['shelf']/best-1)))
    # At p=1%, top measured correction orbits must pay back their
    # independently recomputed regret; no denominator has been dropped.
    q=obs[100]
    equity={}
    for row in text.splitlines():
        if row.startswith('budget='):
            s,g=row.split();equity[int(s[7:])]=F(int(g[5:],16),scale)
    check(set(equity)=={470,16092,49273})
    check(q['sector']-q['shelf']==equity[49273])
    check(equity[470]>=q['sector']-q['paired'])
    check(equity[16092]>=q['sector']-q['ridge'])
    print('frozen_vs_replanned',[(k,float(q['sector']-g)) for k,g in sorted(equity.items())])
    print('cross_envelope=PASS')

if __name__=='__main__':main(Path(sys.argv[1]))
