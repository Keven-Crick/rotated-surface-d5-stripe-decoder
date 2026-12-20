# Copyright (c) 2026 Keven Crick
# SPDX-License-Identifier: Apache-2.0
"""Certify a strict probability improvement for an exact, restricted override."""
import csv
from fractions import Fraction as Q
from math import comb
from pathlib import Path
import sys

import numpy as np

from curves import X, packed, columns, spacetime


def require(b, what="invalid probability input"):
    if not b:
        raise ArithmeticError(what)

C = [comb(173,k) for k in range(174)]
D = 18
I = 99


def signed_margin(c):
    # t = p / (1-p), 0 < t <= 1/99. Strip leading zeros before
    # majorizing all unfavorable terms. No reliance on a rate grid.
    at = next((i for i,v in enumerate(c) if v), None)
    if at is None:
        return 0, None, Q()
    sign = 1 if c[at] > 0 else -1
    terms = [max(0,-sign*r) for r in c] + C[len(c):]
    lower = abs(c[at]) - sum(Q(v,I**(i-at)) for i,v in enumerate(terms) if i>at)
    return sign,at,lower


def probability(c,p):
    f = sum(r * p**k * (1-p)**(173-k) for k,r in enumerate(c))
    tail = sum(C[k] * p**k * (1-p)**(173-k) for k in range(len(c),174))
    return f-tail, f+tail


def records(path):
    with Path(path).open() as src:
        content = [s for s in src if s[0].isdigit() or s.startswith('t,a,b,')]
    rows = [[int(x) for x in v] for v in list(csv.reader(content))[1:]]
    by_key = {}
    for r in rows:
        t,a,b,h,d,m,*c = r
        require(t in range(1,5) and 0<a<4096 and 0<b<4096 and h in (0,1))
        require(d*m > 0 and len(c)==D+1 and c[:3]==[0,0,0])
        require(c[3]==(m-d)*(1-2*h))
        require(all(abs(v)<=C[j] for j,v in enumerate(c)))
        det = (a | (b<<12)) << (12*(t-1))
        require(det not in by_key)
        by_key[det] = r
    for r in rows:
        t,a,b,*vals = r
        require(by_key[(b | (a<<12)) << (12*(4-t))][3:] == vals)
    return rows, np.asarray(list(by_key),dtype='<u8')


def match(dets):
    g = spacetime(columns(X))
    def run(a):
        return packed(g,np.ascontiguousarray(a).view(np.uint8).reshape(-1,8)).ravel()
    pred=run(dets)
    require(np.array_equal(pred,run(dets[::-1])[::-1]), "order-dependent ties")
    require(np.array_equal(pred,np.concatenate([run(b) for b in np.array_split(dets,11)])),
            "batch-dependent ties")
    return pred.tolist()


def report(name,cnt,c):
    print(name,"changed",cnt, "gain_coefficients",c)
    require(c[:4]==[0,0,0,1132] and all(v>=0 for v in c[4:]))
    sign,at,margin=signed_margin(c)
    require(sign==1 and at==3 and margin>0,"nonpositive aggregate bound")
    print(name, "certified leading lower bound",float(margin), "integer comparison",int(margin*10**9))
    for den in (10000,1000,333,100):
        if den==333:
            p=Q(3,1000)
        else:
            p=Q(1,den)
        lo,hi=probability(c,p)
        require(lo>0)
        print(name, "p",p, "absolute_component_gain", "%.17g %.17g"%(float(lo),float(hi)))


def main():
    rows,dets=records(sys.argv[1])
    pred=match(dets)
    totals={k:[0]*(D+1) for k in ("resolved", "strict", "literal")}
    changed={k:0 for k in totals}
    cert,uncert={},{}
    policy=[]
    for row,y in zip(rows,pred):
        t,a,b,h,d,m,*c=row
        sign,k,margin=signed_margin(c)
        bag=cert if margin>0 else uncert
        bag[k]=bag.get(k,0)+1
        vote=h^int(d>m)
        strict=vote if d!=m else y
        patch=int(sign<0) if margin>0 else y
        for name,h1 in (("resolved",patch), ("strict",strict), ("literal",vote)):
            changed[name]+=int(h1!=y)
            for j,x in enumerate(c):
                totals[name][j]+=(y-h1)*x
        policy.append([t,a,b,y,h,d,m,vote,patch,k])
    print("cells",len(rows),"certified_by_order",cert,"undecided_by_order",uncert)
    require(len(rows)==1792 and not uncert and cert=={3:1120,4:644,5:28})
    for name,c in totals.items():
        report(name,changed[name],c)
    if len(sys.argv)>2:
        with open(sys.argv[2],"w",newline="") as dst:
            writer=csv.writer(dst)
            writer.writerow(["step","a","b","unit","endpoint","data_ways","measurement_ways","triple","resolved","first_order"])
            writer.writerows(policy)
    print("disjoint_override=PASS")


if __name__=="__main__":
    main()
