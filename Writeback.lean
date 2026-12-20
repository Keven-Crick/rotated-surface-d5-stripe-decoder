-- Copyright (c) 2026 Keven Crick
-- SPDX-License-Identifier: Apache-2.0
import Storage
import Stripe

namespace Stripe
theorem exact_store (a b c : Nat) (ha : a ≤ 4) (hb : b ≤ 4) (hc : c ≤ 4)
    (w : Storage.F) (rounded : Storage.nearest w (dot a b c : Int)) :
    Storage.units w = Storage.target (dot a b c : Int) := by
  have h := (unpack a b c ha hb hc).2.1
  exact Storage.rounding _ (by simp only [Int.natAbs_natCast]; exact h) _ rounded

#print axioms exact_store
end Stripe
