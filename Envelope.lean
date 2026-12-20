-- Copyright (c) 2026 Keven Crick
-- SPDX-License-Identifier: Apache-2.0
import Init
namespace Envelope

-- Use a common exact positive denominator. No real approximations.
def near (b x y : Int) := x ≤ y+b ∧ y ≤ x+b

-- Multiplication by n/d and one truncation, in scaled units.
theorem step (n d x y z w b e : Nat) (hd : 0 < d) (hn : n ≤ d)
    (hlo : y ≤ x) (hhi : x ≤ y+b)
    (hexact : z*d = x*n) (hround : w*d ≤ y*n)
    (hlost : y*n ≤ w*d + e*d) : w ≤ z ∧ z ≤ w+(b+e) := by
  have a := Nat.mul_le_mul_right n hlo
  have c := Nat.mul_le_mul_right n hhi
  have f := Nat.mul_le_mul_left b hn
  rw [Nat.add_mul] at c
  constructor
  · apply Nat.le_of_mul_le_mul_right _ hd
    omega
  · apply Nat.le_of_mul_le_mul_right _ hd
    rw [Nat.add_mul, Nat.add_mul]
    omega

theorem plus (p q a b c d : Int) (h : near p a b) (t : near q c d) :
    near (p+q) (a+c) (b+d) := by unfold near at *; omega
theorem minus (p q a b c d : Int) (h : near p a b) (t : near q c d) :
    near (p+q) (a-c) (b-d) := by unfold near at *; omega

-- One operation of the signed character transform. This bound
-- applies to the unnormalized transform before division by 2^24.
theorem butterfly (e a b c d : Int) (h : near e a b) (t : near e c d) :
    near (2*e) (a+c) (b+d) ∧ near (2*e) (a-c) (b-d) := by
  have u := plus _ _ _ _ _ _ h t
  have v := minus _ _ _ _ _ _ h t
  unfold near at *
  omega

theorem larger (e a b c d : Int) (h : near e a b) (t : near e c d) :
    near e (max a c) (max b d) := by
  unfold near at *
  omega

def best (a b c : Int) :=
  max (max (a+b+c) (-a+b-c)) (max (a-b-c) (-a-b+c))

theorem choose (e a b c x y z : Int)
    (h : near e a x) (u : near e b y) (v : near e c z) :
    near (3*e) (best a b c) (best x y z) := by
  unfold best
  apply larger <;> apply larger <;> unfold near at * <;> omega

def mass (v : Nat → Int) : Nat → Int
  | 0 => 0
  | k+1 => mass v k + v k

theorem total (n : Nat) (e : Int) (x y : Nat → Int)
    (h : ∀ i, i < n → near e (x i) (y i)) :
    near ((n:Int)*e) (mass x n) (mass y n) := by
  induction n with
  | zero => simp [near,mass]
  | succ m ih =>
    have g := ih fun i k => h i (by omega)
    have j := h m (by omega)
    rw [show ((m+1 : Nat) : Int) = (m : Int) + 1 by omega, Int.add_mul,Int.one_mul,mass,mass]
    exact plus _ _ _ _ _ _ g j

-- For a fixed syndrome the four events are mutually exclusive.
-- The three nontrivial characters suffice; the constant term is
-- shared. This exact identity is linear and does not require positivity.
theorem recover (a b c d : Int) :
    a+b+c+d + best (a-b+c-d) (a+b-c-d) (a-b-c+d) =
      4 * max (max a b) (max c d) := by
  unfold best
  omega

-- An equal-cost budget. In a reward-sorted choice, losses from
-- omitted winners dominate all challenger gains via one cutoff.
-- These are sums over the disjoint differences of two selections.
theorem top (own alt common threshold : Int) (m n : Nat)
    (hn : n ≤ m) (ht : 0 ≤ threshold)
    (left : (m:Int)*threshold ≤ own)
    (right : alt ≤ (n:Int)*threshold) :
    common+alt ≤ common+own := by
  have h := Int.mul_le_mul_of_nonneg_right (show (n:Int) ≤ m by omega) ht
  omega

-- The dimension-specific absolute radius is < 10^-21 even when all
-- three signed transform errors and all syndrome terms align.
theorem budget :
    3*25*(2^24:Nat)*10^21 < 4*2^98 ∧
    49273*2 + 1025*2 + 260 + 520 = 99*1024 := by decide

#print axioms choose
#print axioms recover
#print axioms top
end Envelope
