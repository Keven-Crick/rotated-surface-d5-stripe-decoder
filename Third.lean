-- Copyright (c) 2026 Keven Crick
-- SPDX-License-Identifier: Apache-2.0
import Compare
namespace Third
open Tiers Paired Compare

-- A sharp sufficient test using only a rival's number of triple misses.
-- No constraint on its higher-order decisions or on how it was fitted.
def shell (m : Int) := List.replicate 22 (0:Int) ++ [m,0,0,0]

theorem tail_score (x y m : Int) (k : Nat) :
    eval x y (List.replicate k 0 ++ [m,0,0,0]) = m * x^k*y^3 := by
  induction k with
  | zero => simp [eval]
  | succ n ih =>
    rw [List.replicate_succ, List.cons_append,eval,Int.zero_mul,Int.zero_add,ih,Int.pow_succ x n]
    ac_rfl

theorem score (x y m : Int) : eval x y (shell m) = m * x^22*y^3 :=
  tail_score x y m 22

theorem criterion (x y m : Int) (u : List Int) (hy : 0 < y) (low : 297*y ≤ x)
    (stamp : u.length = 26 ∧ lower 297 (diff (shell m) u) ∧
      0 < eval 297 1 (diff (shell m) u)) : eval x y u < m*x^22*y^3 := by
  obtain ⟨n,w,z⟩ := stamp
  have r := bound x y 297 (by decide) hy low _ w
  have p := Int.lt_of_lt_of_le (Int.mul_pos z (Int.pow_pos hy)) r
  have d := (subtract x y (shell m) u (by rw [n]; rfl)).2
  rw [score] at d
  omega

theorem radius (x y : Int) (hy : 0 < y) (low : 297*y ≤ x) :
    eval x y t1 < 3334*x^22*y^3 ∧
    eval x y t2 < 3027*x^22*y^3 ∧
    eval x y t3 < 3021*x^22*y^3 :=
  ⟨criterion x y 3334 t1 hy low (by decide +kernel),
   criterion x y 3027 t2 hy low (by decide +kernel),
   criterion x y 3021 t3 hy low (by decide +kernel)⟩

-- Decreasing any threshold by one no longer certifies the inequality
-- against that triple term alone. It is not an existence claim about
-- decoders attaining zero failures at all other weights.
theorem sharp :
    3333*(297:Int)^22 < eval 297 1 t1 ∧
    3026*(297:Int)^22 < eval 297 1 t2 ∧
    3020*(297:Int)^22 < eval 297 1 t3 := by decide +kernel

#print axioms radius
#print axioms sharp
end Third
