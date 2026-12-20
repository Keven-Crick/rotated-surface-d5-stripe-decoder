-- Copyright (c) 2026 Keven Crick
-- SPDX-License-Identifier: Apache-2.0
import Init

namespace Radius
-- m r j upper-bounds order (4+j) mass of one detector+logical
-- class of minimum physical cost >= r. All masses use a common
-- denominator. u = one order-four scenario.
abbrev Matrix := Nat → Nat → Nat

-- Removing one fault in each explanation of a fixed class gives
-- k distinct predecessor/excluded-site pairs. The counting relation
-- and the finite three/four-event measurements are supplied separately.
theorem step (a b x y k : Nat) (hk : 5 ≤ k) (odds : 99*x ≤ y)
    (count : k*a ≤ 173*b) : 8*(a*x) ≤ 3*(b*y) := by
  have h1 := Nat.mul_le_mul_right a hk
  have h2 := Nat.mul_le_mul_right x (Nat.le_trans h1 count)
  have h3 := Nat.mul_le_mul_right b odds
  rw [Nat.mul_assoc,Nat.mul_assoc] at h2
  rw [Nat.mul_assoc, Nat.mul_comm x b, Nat.mul_comm y b] at h3
  omega

def taper (m : Matrix) : Prop :=
  ∀ r j, 8*m r (j+1) ≤ 3*m (r-1) j

def sumTail (m : Matrix) (r : Nat) : Nat → Nat
| 0 => 0
| n+1 => sumTail m r n + m r (n+1)

theorem shift (m : Matrix) (ok : taper m) (r n : Nat) :
    8*sumTail m r (n+1) ≤ 3*(m (r-1) 0 + sumTail m (r-1) n) := by
  induction n with
  | zero => simpa [sumTail] using ok r 0
  | succ n ih =>
    have h := ok r (n+1)
    change 8*(sumTail m r (n+1) + m r (n+1+1)) ≤
       3*(m (r-1) 0 + (sumTail m (r-1) n + m (r-1) (n+1)))
    omega

structure Fourth (m : Matrix) (u : Nat) : Prop where
  any4 : m 0 0 ≤ 384*u
  one4 : m 1 0 ≤ 232*u
  two4 : m 2 0 ≤ 134*u
  tri4 : m 3 0 ≤ 64*u

theorem allTail (m : Matrix) (ok : taper m) (u : Nat)
    (mx : Fourth m u) (n : Nat) : sumTail m 0 n ≤ 231*u := by
  induction n with
  | zero => simp [sumTail]
  | succ n ih =>
    have h := shift m ok 0 n
    rw [show (0:Nat)-1=0 by decide] at h
    have a := mx.any4
    omega

theorem farTail (m : Matrix) (ok : taper m) (u : Nat)
    (mx : Fourth m u) (n : Nat) : sumTail m 4 n ≤ 68*u := by
  have h1 (k : Nat) : sumTail m 1 k ≤ 231*u := by
    cases k with
    | zero => simp [sumTail]
    | succ k =>
      have a := shift m ok 1 k
      rw [show (1:Nat)-1=0 by decide] at a
      have b := allTail m ok u mx k
      have c := mx.any4
      omega
  have h2 (k : Nat) : sumTail m 2 k ≤ 174*u := by
    cases k with
    | zero => simp [sumTail]
    | succ k =>
      have a := shift m ok 2 k
      rw [show (2:Nat)-1=1 by decide] at a
      have b := h1 k
      have c := mx.one4
      omega
  have h3 (k : Nat) : sumTail m 3 k ≤ 116*u := by
    cases k with
    | zero => simp [sumTail]
    | succ k =>
      have a := shift m ok 3 k
      rw [show (3:Nat)-1=2 by decide] at a
      have b := h2 k
      have c := mx.two4
      omega
  cases n with
  | zero => simp [sumTail]
  | succ k =>
    have a := shift m ok 4 k
    rw [show (4:Nat)-1=3 by decide] at a
    have b := h3 k
    have c := mx.tri4
    omega

-- An observed cost-three history with a unique leading class and a
-- rival first reachable at cost >=4. The fourth-order bound here is
-- specifically on rivals to the observed low-cost histories.
theorem settleThree (m : Matrix) (ok : taper m) (u n good rival : Nat)
    (mx : Fourth m u) (hu : 0 < u) (lead : 99*u ≤ good)
    (lo : rival ≤ 26*u + sumTail m 4 n) : rival < good := by
  have h := farTail m ok u mx n
  omega

-- Cost at most two: possible rival contributions start no earlier
-- than order three, by distance five. Use a deliberately loose count.
theorem settleTwo (m : Matrix) (ok : taper m) (u v n good rival : Nat)
    (mx : Fourth m u) (hu : 0 < u) (ratio : 99*u ≤ v) (lead : 99*v ≤ good)
    (lo : rival ≤ 72*v + 384*u + sumTail m 0 n) : rival < good := by
  have h := allTail m ok u mx n
  omega

#print axioms step
#print axioms settleThree
#print axioms settleTwo
end Radius
