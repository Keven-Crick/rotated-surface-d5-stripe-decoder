-- Copyright (c) 2026 Keven Crick
-- SPDX-License-Identifier: Apache-2.0
import Tiers

namespace Compare
open Paired Tiers

-- Frozen at p = 0.01. Exact integer sign statements take the counted
-- coefficients as input. They do not assume continuity or real analysis.
def matcher : List Int :=
  [642171699837,5305792223688,21166703330158,54091422675622,99232794284745,
   138989534084114,154433034653856,139672681260488,104708819169754,65922355239688,
   35177602252996,16006850463716,6230866181818,2075987965964,590749923848,
   142842278344,29077848425,4904559392,665972990,68945894,
   4909757,203250,3624,0,0,
   0]

def q1 : List Int :=
  [66663796,1138903888,5498781510,13685884836,21521375698,
   23740047008,19450732438,12119858060,5722362426,1962413400,
   411615458,-2686020,-41027738,-17542992,-4147646,
   -553836,-30438,1160]

def q2 : List Int :=
  [118149852,1300957176,5745815850,14048677608,22025613314,
   24268763968,19909097922,12452406008,5917705330,2076349728,
   476497310,30477016,-24735162,-11415008,-2045706,
   -58296,60650,1160]

def q3 : List Int :=
  [252146102,1974281018,7369002360,16794132894,25740899692,
   28242255410,23251492816,14761777934,7263578160,2749216534,
   782634872,156439018,20307524,2717686,1157312,
   457834,60650,1160]

def lower (a : Int) : List Int → Prop
  | [] => True
  | u::w => 0 ≤ eval a 1 (u::w) ∧ lower a w

noncomputable instance (a : Int) (v : List Int) : Decidable (lower a v) := by
  induction v with
  | nil => simp [lower]; infer_instance
  | cons u w ih =>
    rw [lower]
    exact @instDecidableAnd _ _ (by infer_instance) ih

-- Homogeneous Horner evaluation is lower-bounded at x ≥ a*y if
-- *every* suffix remains nonnegative at (a,1).
theorem bound (x y a : Int) (ha : 0 ≤ a) (hy : 0 < y) (lo : a*y ≤ x)
    (v : List Int) (h : lower a v) :
    eval a 1 v * y^(v.length-1) ≤ eval x y v := by
  induction v with
  | nil => simp [eval]
  | cons u w ih =>
    rw [lower] at h
    have r := ih h.2
    cases w with
    | nil => simp [eval]
    | cons t z =>
      have nonneg : 0 ≤ eval a 1 (t::z) := (show 0 ≤ eval a 1 (t::z) ∧ lower a z from h.2).1
      have p : 0 ≤ a*y := Int.mul_nonneg ha (by omega)
      have q := Int.mul_le_mul_of_nonneg_left r (Int.le_trans p lo)
      simp only [List.length_cons,Nat.add_sub_cancel] at q
      have pp : 0 < y^z.length := Int.pow_pos hy
      have j := Int.mul_le_mul_of_nonneg_right lo (Int.mul_nonneg nonneg (Int.le_of_lt pp))
      change (u*(1:Int)^((t::z).length)+a*eval a 1 (t::z)) * y^((u::t::z).length-1) ≤
        u*y^((t::z).length)+x*eval x y (t::z)
      simp only [List.length_cons,Nat.add_sub_cancel,Int.one_pow,Int.mul_one]
      rw [Int.pow_succ]
      have eq : (u+a*eval a 1 (t::z)) * (y^z.length*y)
          = u * (y^z.length*y) + a*y*(eval a 1 (t::z)*y^z.length) := by grind
      rw [eq]
      have done := Int.le_trans j q
      omega

theorem positive_gap (x y a : Int) (ha : 0 ≤ a) (hy : 0 < y) (lo : a*y ≤ x) (lt : y < x)
    (v q : List Int)
    (data : matcher.length = v.length ∧ diff matcher v = pad (times5 q) ∧
      lower a q ∧ 0 < eval a 1 q) :
    eval x y v < eval x y matcher := by
  obtain ⟨sz,sign,low,u⟩ := data
  have e := (subtract x y matcher v sz).2
  rw [sign,(padded x y (times5 q)).2] at e
  simp only [times5,carry,Int.zero_mul,Int.zero_add] at e
  have eq : eval x y matcher - eval x y v = y^3*((x-y)^5 * eval x y q) := by
    rw [e]; grind
  have pq := Int.lt_of_lt_of_le (Int.mul_pos u (Int.pow_pos hy)) (bound x y a ha hy lo q low)
  have r : 0 < y^3*((x-y)^5 * eval x y q) :=
    Int.mul_pos (Int.pow_pos hy) (Int.mul_pos (Int.pow_pos (by omega)) pq)
  omega

theorem paired_gain (x y : Int) (hy : 0 < y) (lo : 41*y ≤ x) :
    eval x y t1 < eval x y matcher :=
  positive_gap x y 41 (by decide) hy lo (by omega) t1 q1 (by decide +kernel)

theorem ridge_gain (x y : Int) (hy : 0 < y) (lo : 8*y ≤ x) :
    eval x y t2 < eval x y matcher :=
  positive_gap x y 8 (by decide) hy lo (by omega) t2 q2 (by decide +kernel)

theorem shelf_sign (x y : Int) (hx : 0 ≤ x) (hy : 0 < y) :
    (y < x → eval x y t3 < eval x y matcher) ∧
    (x = y → eval x y t3 = eval x y matcher) ∧
    (x < y → eval x y matcher < eval x y t3) :=
  up x y hx hy matcher t3 q3 252146102 q3.tail (by decide +kernel)

def score (q : List Int) (n : Int) := eval (3*(10000000000-n)) n q

theorem windows_1 :
    score q1 690225737 > 0 ∧
    score q1 690225738 < 0 ∧
    score q1 4690661924 < 0 ∧
    score q1 4690661925 > 0 := by decide +kernel

theorem windows_2 :
    score q2 2814322763 > 0 ∧
    score q2 2814322764 < 0 ∧
    score q2 4144909499 < 0 ∧
    score q2 4144909500 > 0 := by decide +kernel

#print axioms paired_gain
#print axioms ridge_gain
#print axioms shelf_sign
#print axioms windows_2
end Compare
