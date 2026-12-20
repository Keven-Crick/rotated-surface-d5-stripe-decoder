# Copyright (c) 2026 Keven Crick
# SPDX-License-Identifier: Apache-2.0
"""Cross-check the changed-coset and independent character counts using integers."""
from pathlib import Path
from fractions import Fraction
from collections import Counter
from math import comb
import sys,json,csv

def check(b):
    if not b:raise ValueError('inconsistent paired decoder audit')

def rows(name,tag):
    for s in name.read_text().splitlines():
        if s.startswith(tag+' '):
            yield list(map(int,s.split()[1:]))

def polynomials(where):
    # One row per symmetry orbit; compare two affine stabilizer classes.
    d=[0]*26
    freq=Counter()
    tied=Counter()
    seen=set()
    total=0
    for name,tag in [('paired-gain','fiber'),('paired-ties','draw')]:
        path=where/(name+'.log')
        check(('paired_'+('spectrum' if tag=='fiber' else 'ties')+'=PASS') in path.read_text())
        unique=set()
        for s,m,a,b,*v in rows(path,tag):
            check(s not in unique and 0<=s<2**24 and 0<=a<4 and 0<=b<4 and a!=b)
            unique.add(s)
            check(len(v)==52 and min(v)>=0 and m in (2,4))
            first,second=v[:26],v[26:]
            check(sum(first)==sum(second)==2**24)
            diff=[y-x for x,y in zip(first,second)]
            check(all(t==0 for t in first[:3]+second[:3]))
            if tag=='draw':
                # Collapse all exact tied posteriors and compare the others
                # across the entire interval x/y > 1 by shifting x/y -> 1+u.
                check(not diff[3] and first[3]>0)
                k=next((k for k,c in enumerate(diff) if c),None)
                if k is None:
                    tied[0]+=m
                    continue
                sign=1 if diff[4]>0 else -1
                c=[sum(diff[k]*comb(25-k,j) for k in range(26-j)) for j in range(26)]
                check(min(sign*a for a in c)>=0 and max(sign*a for a in c)>0)
                tied[sign*k]+=m
                if sign<0:continue
            else:
                check(diff[3]>0)
            check(s not in seen)
            seen.add(s)
            total+=m
            freq[tag]+=m
            for i in range(26):d[i]+=m*diff[i]
    check(total==1852 and len(seen)==470 and freq['fiber']==1772)
    check(tied=={0:128,4:80,-4:188,-5:28,-6:8})
    print('first_differences',sorted(tied.items()),'changes',sorted(freq.items()))
    return d

def independent(where):
    # Sum transform coefficients by the number of physical sites on which
    # the character is nontrivial. Each such site contributes x-y.
    path=where/'paired-walsh.log'
    check('paired_transform=PASS' in path.read_text())
    z,=rows(path,'characters')
    return inverse(z)

def inverse(z):
    check(len(z)==26)
    result=[]
    for w in range(26):
        numerator=0
        for k,c in enumerate(z):
            numerator+=c*sum((-1)**j*comb(k,j)*comb(25-k,w-j)*3**(w-j)
                             for j in range(w+1))
        val,rem=divmod(numerator,2**26)
        check(rem==0)
        result.append(val)
    return result

def factor(d,lead=2208):
    # Divide by (t-1)^5, retaining integers only; three highest
    # powers vanish by the two-error guarantee.
    check(d[:3]==[0]*3 and d[3]==lead)
    current=d[3:]
    for _ in range(5):
        quotient=[current[0]]
        for v in current[1:-1]:quotient.append(v+quotient[-1])
        check(current[-1]==-quotient[-1])
        current=quotient
    check(len(current)==18 and min(current)>0)
    return current

def compare(where,save):
    d=polynomials(where)
    check(d==independent(where))
    q=factor(d)
    print('matching_two_methods=PASS')
    print('coeff_25_to_3',*d[:2:-1])
    print('quotient_ascending',*q[::-1])
    result=json.loads((Path(__file__).parent/'evidence/classical.json').read_text())
    all_rates=result['decoders']
    read=lambda k:all_rates[k]['pauli_misses_w0_to_25']
    unit=read('mwpm')
    our=[a-b for a,b in zip(unit,d)]
    check(our[:4]==[0,0,0,2464] and len(our)==26)
    check(all(0<=n<=comb(25,k)*3**k for k,n in enumerate(our)))
    print('misses_0_to_25',*our)
    with save.open('w') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(['p','stripe','uf','mwpm','paired','absolute_gain','relative_gain','at_least_shell'])
        for k in (1,2,5,10,20,50,100,300,500,1000,2000,5000,7500,8500,10000):
            p=Fraction(k,10000);x=1-p;y=p/3
            def prob(a):return sum(n*x**(25-i)*y**i for i,n in enumerate(a))
            gain=y**3*(x-y)**5*sum(v*x**(17-i)*y**i for i,v in enumerate(q))
            check(prob(d)==gain==prob(unit)-prob(our))
            check((k<7500 and gain>0) or (k>7500 and gain<0) or (k==7500 and gain==0))
            covered=sum(comb(25,i)*p**i*x**(25-i) for i in range(4))
            out.writerow([float(v) for v in [p,prob(read('stripe')),prob(read('uf')),prob(unit),
                                               prob(our),gain,gain/prob(unit),covered]])
    print('rates=PASS')

if __name__=='__main__':compare(Path(sys.argv[1]),Path(sys.argv[2]))
