-- Copyright (c) 2026 Keven Crick
-- SPDX-License-Identifier: Apache-2.0
import Init

namespace Storage

-- The finite binary32 words. Decode as an exact integer in units of
-- 2^-149, so no division, approximate real types or rounding library is used.
structure F where
  negative : Bool
  exponent : Fin 255
  fraction : Fin (2^23)

def units (w : F) : Int :=
  let mag := if w.exponent.val = 0 then w.fraction.val else
               (2^23 + w.fraction.val) * 2^(w.exponent.val - 1)
  if w.negative then -(mag : Int) else (mag : Int)

def target (x : Int) : Int := x * 2^149

def nearest (w : F) (x : Int) : Prop :=
  ∀ u : F, (units w - target x).natAbs ≤ (units u - target x).natAbs

theorem normalize (n k : Nat) (h : n < 2^24) (lo : 2^23 ≤ n*2^k) :
    ∃ d : Nat, d ≤ k ∧ 2^23 ≤ n*2^d ∧ n*2^d < 2^24 := by
  induction k with
  | zero => exact ⟨0, Nat.le_refl 0, lo, by simpa using h⟩
  | succ k ih =>
    by_cases u : 2^23 ≤ n*2^k
    · obtain ⟨d,hd,a,b⟩ := ih u
      exact ⟨d, by omega, a,b⟩
    · refine ⟨k+1, Nat.le_refl _, lo, ?_⟩
      rw [Nat.pow_succ, ← Nat.mul_assoc]; omega

theorem exists_exact (x : Int) (h : x.natAbs < 2^24) :
    ∃ w : F, units w = target x := by
  by_cases hx : x = 0
  · subst x
    exact ⟨⟨false,0,0⟩, by decide⟩
  obtain ⟨d,hd,lo,hi⟩ := normalize x.natAbs 23 h (by omega)
  let b := 150-d
  have hb : b < 255 := by unfold b; omega
  have pb : b ≠ 0 := by unfold b; omega
  let a := x.natAbs * 2^d - 2^23
  have ha : a < 2^23 := by unfold a; omega
  have v : (2^23 + a) * 2^(b-1) = x.natAbs * 2^149 := by
    have ha' : 2^23 + a = x.natAbs * 2^d := Nat.add_sub_of_le lo
    have ex : d+(b-1)=149 := by unfold b; omega
    rw [ha',Nat.mul_assoc,← Nat.pow_add,ex]
  refine ⟨⟨decide (x < 0), ⟨b,hb⟩, ⟨a,ha⟩⟩, ?_⟩
  simp only [units, pb, ite_false, v, decide_eq_true_eq, target]
  split
  · change -((x.natAbs:Int)*2^149) = x*2^149
    rw [← Int.neg_mul]; congr 1; omega
  · change (x.natAbs:Int)*2^149 = x*2^149
    congr 1; omega

-- Any nearest rounding, irrespective of the tie rule, fixes an exactly
-- representable real value. No assumption about undocumented device bits.
theorem rounding (x : Int) (h : x.natAbs < 2^24)
    (w : F) (picked : nearest w x) : units w = target x := by
  obtain ⟨u,hu⟩ := exists_exact x h
  have g := picked u
  rw [hu, Int.sub_self] at g
  omega

#print axioms rounding
end Storage
