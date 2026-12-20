-- Copyright (c) 2026 Keven Crick
-- SPDX-License-Identifier: Apache-2.0
import Init

namespace Gain
set_option maxRecDepth 8192
set_option maxHeartbeats 12000000

-- p=x/(x+y). Denominator (x+y)^173 is removed throughout.
-- Data and readout faults are independent with the same probability.
def choose : Nat → Nat
| 0 => 1
| k+1 => (choose k * (173-k))/(k+1)

def suffix (k : Nat) : Nat → List Nat
| 0 => []
| n+1 => choose k :: suffix (k+1) n

def binomialTail := suffix 19 155

def mass (x y : Nat) : List Nat → Nat
| [] => 0
| a :: t => a*y^t.length + x * mass x y t

def bounded : Nat → List Nat → Bool
| _, [] => true
| c, a :: t => decide (a ≤ c) && bounded (8*a) t

theorem suffixLen (k n : Nat) : (suffix k n).length = n := by
  induction n generalizing k with
  | zero => rfl
  | succ n ih => rw [suffix, List.length_cons, ih]

theorem step (k : Nat) (hk : 19 ≤ k) : choose (k+1) ≤ 8*choose k := by
  have h := Nat.mul_le_mul_left (choose k) (show 173-k ≤ 8*(k+1) by omega)
  have h' : choose k * (173-k) ≤ 8*choose k * (k+1) := by
    exact Nat.le_trans h (Nat.le_of_eq (by ac_rfl))
  rw [choose]
  exact Nat.le_of_lt_succ ((Nat.div_lt_iff_lt_mul (by omega)).mpr
    (Nat.lt_of_le_of_lt h' (Nat.mul_lt_mul_of_pos_right (Nat.lt_succ_self _) (by omega))))

theorem suffixOk (k n c : Nat) (hk : 19 ≤ k) (h : choose k ≤ c) :
    bounded c (suffix k n) = true := by
  induction n generalizing k c with
  | zero => rfl
  | succ n ih =>
    rw [suffix, bounded, Bool.and_eq_true, decide_eq_true_eq]
    exact ⟨h, ih (k+1) (8*choose k) (by omega) (step k hk)⟩

theorem suffixTheorem :
    binomialTail.length = 155 ∧ bounded (choose 19) binomialTail = true :=
  ⟨suffixLen 19 155, suffixOk 19 155 _ (by decide) (Nat.le_refl _)⟩

-- Exactly the first omitted binomial coefficient.
theorem firstBound : 2*(choose 19) < 99^16 := by decide +kernel

theorem geometric (x y : Nat) (ratio : 16*x ≤ y) (c : Nat) (t : List Nat)
    (ht : bounded c t = true) :
    y * mass x y t ≤ 2*c*y^t.length := by
  induction t generalizing c with
  | nil => simp [mass]
  | cons a t ih =>
    simp only [bounded, Bool.and_eq_true, decide_eq_true_eq] at ht
    have e := ih (8*a) ht.2
    have u := Nat.mul_le_mul_right (y^t.length) (Nat.mul_le_mul_right a ratio)
    have v : x*(2*(8*a)*y^t.length) ≤ a*y^t.length*y := by
      calc
        x*(2*(8*a)*y^t.length) = (16*x*a)*y^t.length := by
          rw [show (16:Nat) = 2*8 by decide]; ac_rfl
        _ ≤ y*a*y^t.length := u
        _ = a*y^t.length*y := by ac_rfl
    rw [mass,List.length_cons,Nat.pow_succ,Nat.mul_add,Nat.mul_left_comm y x]
    calc
      y*(a*y^t.length) + x*(y*mass x y t)
          ≤ y*(a*y^t.length) + a*y^t.length*y :=
            Nat.add_le_add_left (Nat.le_trans (Nat.mul_le_mul_left _ e) v) _
      _ = 2*a*(y^t.length*y) := by rw [Nat.mul_comm y, ← Nat.two_mul]; ac_rfl
      _ ≤ 2*c*(y^t.length*y) :=
        Nat.mul_le_mul_right _ (Nat.mul_le_mul_left _ ht.1)

private theorem scaled (x y c : Nat) (small : 2*c < 99^16) (hx : 0 < x) (r : 99*x ≤ y) :
    2*c*x^16 < y^16 := by
  have hp : 0 < x^16 := Nat.pow_pos hx
  have z := Nat.mul_lt_mul_of_pos_right small hp
  rw [← Nat.mul_pow] at z
  exact Nat.lt_of_lt_of_le z (Nat.pow_le_pow_left r _)

private theorem compare (x y c t : Nat) (hx : 0 < x) (r : 99*x ≤ y)
    (small : 2*c < 99^16) (ht : y*t ≤ 2*c*y^155) :
    x^19 * t < x^3 * y^170 := by
  have py : 0 < y := by omega
  have a : x^16*(y*t) < y^171 := by
    calc
      x^16*(y*t) ≤ x^16*(2*c*y^155) := Nat.mul_le_mul_left _ ht
      _ = 2*c*x^16*y^155 := by ac_rfl
      _ < y^16*y^155 := Nat.mul_lt_mul_of_pos_right (scaled x y c small hx r) (Nat.pow_pos py)
      _ = y^171 := by rw [← Nat.pow_add]
  apply Nat.lt_of_mul_lt_mul_left (a := y)
  calc
    y*(x^19*t) = x^3 * (x^16*(y*t)) := by
        rw [show (19:Nat)=3+16 by decide, Nat.pow_add]; ac_rfl
    _ < x^3*y^171 := Nat.mul_lt_mul_of_pos_left a (Nat.pow_pos hx)
    _ = y*(x^3*y^170) := by rw [Nat.pow_succ y 170]; ac_rfl

private theorem absorb (t m base patch : Nat) (ht : t < m)
    (finite : patch + 1132*m ≤ base + t) : patch + 1131*m < base := by omega

-- Unnormalized per-sector error masses. The finite coefficient comparison
-- through order 18 is established by the separate exact enumeration.
theorem interval (x y base patch : Nat) (hx : 0 < x) (r : 99*x ≤ y)
    (finite : patch + 1132*(x^3*y^170) ≤ base + x^19*mass x y binomialTail) :
    patch + 1131*(x^3*y^170) < base := by
  have ht := geometric x y (by omega) _ _ suffixTheorem.2
  rw [suffixTheorem.1] at ht
  exact absorb _ _ base patch (compare x y _ _ hx r firstBound ht) finite

-- For any single observed history, given the numbers of weight-three
-- explanations in the two classes, choose the more frequent class.
def loss (a b : Nat) (pick : Bool) := if pick then a else b
theorem optimal (a b : Nat) (other : Bool) :
    loss a b (decide (b>a)) ≤ loss a b other := by
  cases other <;> simp [loss] <;> split <;> omega

#print axioms interval
#print axioms optimal
end Gain
