# Copyright (c) 2026 Keven Crick
# SPDX-License-Identifier: Apache-2.0
"""Cold graph paired trials: apply=prefix+selector; all return 2x13-bit frames."""
from statistics import mean,median
from pathlib import Path
import csv,sys,math

def check(ok):
    if not ok:raise ValueError("missing or inconsistent joint measurements")

def read(name):
    text=Path(name).read_text().splitlines()
    check(text[-1]=='paired_gpu=PASS')
    cfg=dict(t.split('=') for t in text[0].split())
    check(int(cfg['reps'])==24 and int(cfg['L2'])<int(cfg['pressure'])==96<<20)
    check(text[1]=='paired_vectors=16777216 changed=1852 extra=62448 mm=0 arms=6')
    for j,label in enumerate(('weight','scale','patch','swap','restore')):
        control,count=text[j+2].split()
        check(control=='control='+label and count.startswith('mismatch='))
        check((int(count.split('=')[1])>0)==(j!=4))
    samples={}
    arms=['compact','compact_dot','probe','probe_dot','ridge','ridge_dot']
    for row in text:
        if not row.startswith('sample '):continue
        _,scene,b,r,rank,which,d,h=row.split()
        k,i,n=int(r),int(rank),int(b)
        check(0<=k<24 and 0<=i<6 and which==arms[(k//2+(5-i if k%2 else i))%6])
        for mode,val in [('event',float(d)),('submit_sync',float(h))]:
            key=scene,n,which,mode,k
            check(key not in samples and 0<val<math.inf)
            samples[key]=val,i
    check(len(samples)==24*6*4*3*2)
    w=csv.writer(sys.stdout,lineterminator='\n')
    w.writerow(['arch','case','B','clock','arm','mean_us','median_us','p99_us','Mshots_s','same_scalar_over_trial_RoM',
                'MoR','scalar_first','trial_first','best_scalar_over_arm_RoM'])
    for scene in ('uniform','p01','changed'):
        for n in (1,64,4096,65536):
            for mode in ('event','submit_sync'):
                series={a:[samples[scene,n,a,mode,k] for k in range(24)] for a in arms}
                best=min(median(t for t,_ in series[a]) for a in arms[:4:2])
                for arm in arms:
                    base=arm.split('_')[0]
                    t=[v for v,_ in series[arm]]
                    pair=[(x/y,i<j) for (x,i),(y,j) in zip(series[base],series[arm])]
                    def by_order(z):
                        return median(v for v,b in pair if b==z) if arm!=base else 1
                    w.writerow([cfg['arch'],scene,n,mode,arm]+[round(v,8) for v in (
                        mean(t),median(t),max(t),n/mean(t),median(v for v,_ in series[base])/median(t),
                        median(v for v,_ in pair),by_order(True),by_order(False),(best if base!="ridge" else median(v for v,_ in series[base]))/median(t))])

if __name__=='__main__':read(sys.argv[1])
