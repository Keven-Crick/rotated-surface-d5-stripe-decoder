# Copyright (c) 2026 Keven Crick
# SPDX-License-Identifier: Apache-2.0
"""Supply literal field values to Packed.lean. No decision witnesses."""
from pathlib import Path
import sys

def require(ok):
    if not ok:raise ValueError('unexpected selector layout')

def fields(name,t,raw,widths):
    require(sum(widths)==len(raw))
    off=0
    print('def',name,':',t,':=')
    print('  ⟨')
    for j,width in enumerate(widths):
        v=int.from_bytes(raw[off:off+width],'little')
        print('    0x'+format(v,'x')+(',' if j+1<len(widths) else '⟩'))
        off+=width

def main(inputs):
    p,r,s=[Path(f).read_bytes() for f in inputs]
    require((len(p),len(r),len(s))==(18928,32024,101376))
    require(p[:780]==r[:780]==s[:780])
    print("""-- Copyright (c) 2026 Keven Crick
-- SPDX-License-Identifier: Apache-2.0
import Packed
namespace Emitted
open Packed
set_option maxRecDepth 8192
set_option maxHeartbeats 12000000""")
    fields('a','Probe',p[2024:],[512,8,16384])
    fields('b','Ridge',r[780:],[4,2048,1024,28168])
    fields('c','Shelf',s[780:],[2050,98546])
    print('theorem sector : Hybrid.sector = 0x'+format(int.from_bytes(p[520:780],'little'),'x')+' := by decide +kernel')
    print("""theorem directory : start b 0 = 0 ∧ Stripe.allN (bucket b) 4096 = true := by decide +kernel
theorem probe_ok : safe (probe a) := inherits _ (by decide +kernel)
theorem ridge_ok : safe (ridge b) := inherits _ (by decide +kernel)
theorem shelf_ok : safe (shelf c) := inherits _ (by decide +kernel)
#print axioms probe_ok
#print axioms ridge_ok
#print axioms shelf_ok
end Emitted""")

if __name__=='__main__':main(sys.argv[1:])
