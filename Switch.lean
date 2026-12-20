-- Copyright (c) 2026 Keven Crick
-- SPDX-License-Identifier: Apache-2.0
import Init
set_option maxRecDepth 4096
set_option maxHeartbeats 4000000

namespace Switch

-- Integer Horner on descending coefficients, as in threshold.py.
-- The sign of value x y p is the sign at x/y for y > 0.
def step (x y a : Int) (k : Nat) : List Int → Int
  | [] => a
  | b :: bs => step x y (b * y^k + x*a) (k+1) bs

def value (x y : Int) (p : List Int) := step x y 0 0 p

-- Syndrome 1273 (and seven others), minimum class minus opposite class.
-- Coefficients and association to a syndrome are inputs, not inferred here.
def witness : List Int :=
  [1,-40,122,-265,567,-842,1012,-1247,1247,-1012,842,-567,265,-122,40,-1,0,0,0,0,0]
def den : Int := 10000000000000000
def lo : Int := 368755923519537820
def hi : Int := 368755923519537821

theorem bracket : hi = lo+1 ∧ value lo den witness < 0 ∧ 0 < value hi den witness := by
  decide +kernel

-- Shifted coefficients are in ascending order. push computes c+(u+Z)*p.
def push (u c : Int) : List Int → List Int
  | [] => [c]
  | a :: p => (c + u*a) :: push u a p

def shift (u v : Int) (p : List Int) : List Int → List Int
  | [] => p
  | b :: bs => shift u v (push u (b * v^p.length) p) bs

def taylor (u v : Int) (p : List Int) := shift u v [] p

-- Denominator-cleared evaluation at Z=z/q of an ascending polynomial.
def asc (z q : Int) : List Int → Int
  | [] => 0
  | a :: p => a * q^p.length + z * asc z q p

theorem push_len (u c : Int) (p : List Int) :
    (push u c p).length = p.length + 1 := by
  induction p generalizing c with
  | nil => rfl
  | cons a p ih => simp only [push, List.length_cons, ih]

theorem push_eval (u c z q : Int) (p : List Int) :
    asc z q (push u c p) = c * q^p.length + (u*q+z) * asc z q p := by
  induction p generalizing c with
  | nil => simp [push, asc]
  | cons a p ih =>
    simp only [push, asc, List.length_cons, push_len, ih, Int.pow_succ,
      Int.add_mul, Int.mul_add]
    ac_rfl

theorem shift_eval (u v z q : Int) (p bs : List Int) :
    asc z q (shift u v p bs) = step (u*q+z) (v*q) (asc z q p) p.length bs := by
  induction bs generalizing p with
  | nil => rfl
  | cons b bs ih =>
    rw [shift, ih, push_eval, push_len, step, Int.mul_pow]
    rw [Int.mul_assoc b]

theorem identity (u v z q : Int) (p : List Int) :
    asc z q (taylor u v p) = value (u*q+z) (v*q) p :=
  shift_eval u v z q [] p

-- A common positive rescaling of numerator and denominator is harmless.
theorem rescale (x y d a : Int) (k : Nat) (bs : List Int) :
    step (x*d) (y*d) (a*d^k) (k+1) bs =
    step x y a (k+1) bs * d^(k+bs.length) := by
  induction bs generalizing a k with
  | nil => simp [step]
  | cons b bs ih =>
    have h : b * (y*d)^(k+1) + x*d*(a*d^k) =
        (b * y^(k+1) + x*a) * d^(k+1) := by
      rw [Int.mul_pow, Int.pow_succ d, Int.add_mul]
      ac_rfl
    have e : k + 1 + bs.length = k + (b::bs).length := by
      rw [List.length_cons]
      omega
    rw [step, h, ih, e, step]

theorem value_scale (x y d : Int) (p : List Int) :
    value (x*d) (y*d) p = value x y p * d^(p.length-1) := by
  cases p with
  | nil => simp [value, step]
  | cons a bs => simpa [value, step] using rescale x y d a 0 bs

def checkTail : List Int → Bool
  | [] => true
  | a :: p => decide (0 ≤ a) && checkTail p

def certificate : List Int → Bool
  | [] => false
  | a :: p => decide (0 < a) && checkTail p

theorem tail_nonneg (p : List Int) (z q : Int) (hz : 0 ≤ z) (hq : 0 < q)
    (h : checkTail p = true) : 0 ≤ asc z q p := by
  induction p with
  | nil => exact Int.le_refl _
  | cons a p ih =>
    simp only [checkTail, Bool.and_eq_true, decide_eq_true_eq] at h
    exact Int.add_nonneg (Int.mul_nonneg h.1 (Int.le_of_lt (Int.pow_pos hq)))
      (Int.mul_nonneg hz (ih h.2))

theorem positive (p : List Int) (z q : Int) (hz : 0 ≤ z) (hq : 0 < q)
    (h : certificate p = true) : 0 < asc z q p := by
  cases p with
  | nil => simp [certificate] at h
  | cons a p =>
    simp only [certificate, Bool.and_eq_true, decide_eq_true_eq] at h
    have ha : 0 < a * q^p.length := Int.mul_pos h.1 (Int.pow_pos hq)
    have hb := Int.mul_nonneg hz (tail_nonneg p z q hz hq h.2)
    rw [asc]
    omega

-- If the shifted coefficient check passes, every rational x/y ≥ u/v
-- has a strictly positive sign. No grid or monotonicity assumption.
theorem safe_ray (p : List Int) (u v x y : Int) (hv : 0 < v) (hy : 0 < y)
    (le : u*y ≤ x*v) (cert : certificate (taylor u v p) = true) :
    0 < value x y p := by
  have h := positive _ _ _ (Int.sub_nonneg_of_le le) hy cert
  have e : u*y + (x*v - u*y) = x*v := by omega
  rw [identity, e, Int.mul_comm v y, value_scale] at h
  exact Int.pos_of_mul_pos_left h (Int.pow_pos hv)

theorem witness_cert : certificate (taylor hi den witness) = true := by
  decide +kernel

theorem witness_safe (x y : Int) (hy : 0 < y) (le : hi*y ≤ x*den) :
    0 < value x y witness :=
  safe_ray witness hi den x y (by decide) hy le witness_cert

#print axioms bracket
#print axioms safe_ray
#print axioms witness_safe
end Switch
