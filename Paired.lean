-- Copyright (c) 2026 Keven Crick
-- SPDX-License-Identifier: Apache-2.0
import Init
namespace Paired

-- x = integer mass of I, y = integer mass of each of X,Y,Z.
-- Homogeneous evaluation, coefficients in ascending order of x.
def eval (x y : Int) : List Int → Int
  | [] => 0
  | a::as => a*y^as.length + x * eval x y as

-- Multiply by x-y, with an initial carry c on the y side.
def delta : Int → List Int → List Int
  | c, [] => [c]
  | c, a::as => (c-a)::delta a as

theorem size_delta (p : List Int) (c : Int) :
    (delta c p).length = p.length + 1 := by
  induction p generalizing c with
  | nil => rfl
  | cons a as ih => simp [delta,ih]

theorem carry (p : List Int) (c x y : Int) :
    eval x y (delta c p) = c*y^p.length + (x-y)*eval x y p := by
  induction p generalizing c with
  | nil => simp [delta,eval]
  | cons a as ih =>
    rw [delta, eval, size_delta, ih, List.length_cons, Int.pow_succ, eval]
    grind

def base : List Int :=
  [3216878,4573130,1850662,3141930,2190782,1814578,4138046,2287186,1962850,
   2186622,1545458,1323518,682538,353382,130090,46086,11336,2208]

-- Observed correction-count gains at site weights 25 down to 3.
-- The 0,1,2 differences are zero. See the independent integer audits.
def coeff : List Int :=
  [-3216878,11511260,-11153792,-7451140,24659158,-23422120,9766144,8306096,
   -21573580,19254120,-6244640,-3131832,4819628,-3691552,2505952,-1176208,
   362842,-189860,61472,-9060,11486,296,2208]

theorem certificate :
    coeff = delta 0 (delta 0 (delta 0 (delta 0 (delta 0 base)))) := by decide

def gain (x y : Int) := y^3 * eval x y coeff

theorem factor (x y : Int) :
    gain x y = y^3 * ((x-y)^5 * eval x y base) := by
  rw [gain, certificate]
  simp only [carry,Int.zero_mul,Int.zero_add]
  grind

theorem nonnegative (x y : Int) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (p : List Int) (h : ∀ i ∈ p, 0 ≤ i) : 0 ≤ eval x y p := by
  induction p with
  | nil => exact Int.le_refl _
  | cons a as ih =>
    exact Int.add_nonneg (Int.mul_nonneg (h a (by simp)) (Int.pow_nonneg hy))
      (Int.mul_nonneg hx (ih fun i hi => h i (by simp [hi])))

theorem positive (x y : Int) (hx : 0 ≤ x) (hy : 0 < y) :
    0 < eval x y base := by
  rw [base, eval]
  refine Int.add_pos_of_pos_of_nonneg (Int.mul_pos (by decide) (Int.pow_pos hy))
    (Int.mul_nonneg hx (nonnegative x y hx (Int.le_of_lt hy) _ ?_))
  simp

-- Exact signs for all rational probabilities p=3y/(x+3y).
theorem all_rates (x y : Int) (hx : 0 ≤ x) (hy : 0 < y) :
    (y < x → 0 < gain x y) ∧ (x = y → gain x y = 0) ∧
    (x < y → gain x y < 0) := by
  rw [factor]
  have a := positive x y hx hy
  have b : 0 < y^3 := Int.pow_pos hy
  refine ⟨fun e => Int.mul_pos b (Int.mul_pos (Int.pow_pos (by omega)) a),
    fun h => ?_, fun h => ?_⟩
  · simp [h]
  · have z : 0 < (y-x)^5 := Int.pow_pos (by omega)
    have p : (x-y)^5 = -((y-x)^5) := by grind
    have := Int.mul_pos b (Int.mul_pos z a)
    rw [p, Int.neg_mul, Int.mul_neg]
    omega


theorem no_error (x : Int) : gain x 0 = 0 := by simp [gain]

-- For the posterior comparison, m j bounds the mass of any one
-- syndrome/logical fiber of order 4+j. u is the mass of one weight-4
-- pattern in the same units. A common integer denominator is understood.
def tail (m : Nat → Nat) : Nat → Nat
  | 0 => 0
  | n+1 => tail m n + m (n+1)

theorem shift (m : Nat → Nat) (h : ∀ j, 91*m (j+1) ≤ 15*m j)
    (n : Nat) : 91*tail m (n+1) ≤ 15*(m 0 + tail m n) := by
  induction n with
  | zero => simpa [tail] using h 0
  | succ n ih =>
    have hh := h (n+1)
    change 91*(tail m (n+1) + m (n+1+1)) ≤
      15*(m 0 + (tail m n + m (n+1)))
    omega

theorem tail_bound (m : Nat → Nat) (h : ∀ j, 91*m (j+1) ≤ 15*m j)
    (n : Nat) : 76*tail m n ≤ 15*m 0 := by
  cases n with
  | zero => simp [tail]
  | succ n =>
    have a := shift m h n
    have b : tail m n ≤ tail m (n+1) := Nat.le_add_right _ _
    omega

theorem contest (m : Nat → Nat) (h : ∀ j, 91*m (j+1) ≤ 15*m j)
    (n u v : Nat) (lo : 0 < u) (hi : m 0 ≤ 337*u)
    (odds : 91*u ≤ v) :
    24*u + tail m n < v ∧ 18*v + m 0 + tail m n < 91*v := by
  have a := tail_bound m h n
  omega

-- Once k+1 ≥ 5, deleting one of k+1 faults bounds the
-- higher-order fiber count by 15 times its predecessor maximum.
theorem taper (k a b x y : Nat) (hk : 5 ≤ k) (h : k*a ≤ 75*b)
    (odds : 91*x ≤ y) : 91*(a*x) ≤ 15*(b*y) := by
  have r := Nat.mul_le_mul_right a hk
  have s : a ≤ 15*b := by omega
  have t := Nat.mul_le_mul_right x s
  have u := Nat.mul_le_mul_right b odds
  rw [Nat.mul_assoc] at t
  rw [Nat.mul_assoc, Nat.mul_comm x b, Nat.mul_comm y b] at u
  omega

#print axioms contest
#print axioms certificate
#print axioms all_rates
end Paired
