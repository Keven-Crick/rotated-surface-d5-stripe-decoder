-- Copyright (c) 2026 Keven Crick
-- SPDX-License-Identifier: Apache-2.0
import Init
namespace Odds
-- x/(x+y) = per-site flip probability. The preferred class has
-- at least a minimum-weight elements at weight d. The competitor
-- has b at d+1, and c more at or above d+3. Compare likelihoods
-- after dividing out x^d * y^(n-d-3), for x>0 and y≥r*x.
theorem gap (a b c r x y : Nat) (pos : 0 < x) (odds : r*x ≤ y)
    (test : b*(r*r) + c < a*r*(r*r)) :
    b*x*(y*y) + c*(x*(x*x)) < a*y*(y*y) := by
  have ar : b < a*r := by
    apply Nat.lt_of_not_ge
    intro h
    have z := Nat.mul_le_mul_right (r*r) h
    omega
  let t := a*r-b
  have eq : a*r = b+t := by unfold t; omega
  rw [eq, Nat.add_mul] at test
  have ct : c < t*(r*r) := by omega
  have step : b*x+t*x ≤ a*y := by
    have h := Nat.mul_le_mul_left a odds
    rw [← Nat.mul_assoc, eq, Nat.add_mul] at h
    exact h
  have tail : c*(x*(x*x)) < t*x*(y*y) := by
    have l := Nat.mul_lt_mul_of_pos_right ct (Nat.mul_pos pos (Nat.mul_pos pos pos))
    apply Nat.lt_of_lt_of_le l
    calc
      t*(r*r)*(x*(x*x)) = t*x*(r*x*(r*x)) := by ac_rfl
      _ ≤ t*x*(y*y) := Nat.mul_le_mul_left _ (Nat.mul_le_mul odds odds)
  have last := Nat.mul_le_mul_right (y*y) step
  rw [Nat.add_mul] at last
  exact Nat.lt_of_lt_of_le (Nat.add_lt_add_left tail _) last

-- x^k * y^(m-k) ≤ y^m. Used separately for each element
-- whose weight is d+3+k (m = n-d-3).
theorem term (x y k m : Nat) (lo : x ≤ y) (h : k ≤ m) :
    x^k * y^(m-k) ≤ y^m := by
  have p : x^k ≤ y^k := by
    induction k with
    | zero => exact Nat.le_refl 1
    | succ k ih =>
      rw [Nat.pow_succ, Nat.pow_succ]
      exact Nat.mul_le_mul (ih (by omega)) lo
  have eq : y^k * y^(m-k) = y^m := by rw [← Nat.pow_add, Nat.add_sub_of_le h]
  exact Nat.le_trans (Nat.mul_le_mul_right _ p) (Nat.le_of_eq eq)

theorem dominance (a b c r x y m yes no : Nat) (pos : 0 < x) (py : 0 < y)
    (odds : r*x ≤ y) (test : b*(r*r)+c < a*r*(r*r))
    (below : a*y*(y*y)*y^m ≤ yes)
    (above : no ≤ (b*x*(y*y) + c*(x*(x*x)))*y^m) :
    no < yes := by
  have ht := Nat.mul_lt_mul_of_pos_right (gap a b c r x y pos odds test) (Nat.pow_pos py (n:=m))
  exact Nat.lt_of_le_of_lt above (Nat.lt_of_lt_of_le ht below)

#print axioms dominance
end Odds
