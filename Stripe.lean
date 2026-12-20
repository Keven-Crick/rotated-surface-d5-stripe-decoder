-- Copyright (c) 2026 Keven Crick
-- SPDX-License-Identifier: Apache-2.0
import Init
set_option maxRecDepth 4096
set_option maxHeartbeats 8000000
namespace Stripe

-- Oriented 5 by 5 patch. Data index = line + 5 * transverse.
-- Three groups each contain four checks, sorted by line gap.
def diff (x : Nat) := (x ^^^ (x >>> 1)) &&& 15
def row (x j : Nat) := (x >>> (5*j)) &&& 31
def syn (x : Nat) :=
  let a := diff (row x 0)
  let b := diff (row x 1)
  let c := diff (row x 2)
  let d := diff (row x 3)
  let e := diff (row x 4)
  (a ^^^ (b &&& 5)) + 16 * (c ^^^ (b &&& 10) ^^^ (d &&& 5)) +
    256 * (e ^^^ (d &&& 10))

-- Opposite generators on gaps 0,2 use support 1,6,24. On 1,3: 3,12,16.
def oddMask (h : Nat) := (h &&& 21) ||| ((h &&& 20) >>> 1)
def evenMask (h : Nat) := (h &&& 21) ||| ((h &&& 5) <<< 1)
def grid (a b c d e : Nat) := a + 32*b + 1024*c + 32768*d + 1048576*e
def generators (a b c d : Nat) : Nat :=
  let u := oddMask a
  let v := evenMask b
  let w := oddMask c
  let z := evenMask d
  grid u (u ^^^ v) (v ^^^ w) (w ^^^ z) z

-- A constructive stabilizer witness, not just a zero syndrome.
def synth (x : Nat) : Nat :=
  let a := row x 0
  let b := a ^^^ row x 1
  let c := b ^^^ row x 2
  let d := c ^^^ row x 3
  generators a b c d

theorem inSpan (x : Nat) (h : synth x = x) :
    ∃ a b c d, generators a b c d = x := by
  let a := row x 0
  let b := a ^^^ row x 1
  let c := b ^^^ row x 2
  exact ⟨a,b,c,c ^^^ row x 3,h⟩

def allN (f : Nat → Bool) : Nat → Bool
 | 0 => true
 | n+1 => f n && allN f n

theorem covers (f : Nat → Bool) (n i : Nat) (h : allN f n = true)
    (lt : i < n) : f i = true := by
  induction n with
  | zero => omega
  | succ n ih =>
    simp only [allN, Bool.and_eq_true] at h
    by_cases a : i = n
    · rw [a]; exact h.1
    · exact ih h.2 (by omega)

-- Row i of the four-row lower triangular stencil, applied per band.
def bit (s i : Nat) := (s >>> i) % 2
def count (s i : Nat) :=
  bit s 0 + (if 1 ≤ i then bit s 1 else 0) +
    (if 2 ≤ i then bit s 2 else 0) + (if 3 ≤ i then bit s 3 else 0)

theorem countBound (s i : Nat) : count s i ≤ 4 := by
  unfold count bit
  split <;> split <;> split <;> omega

-- Partial accumulations are nonnegative; applies to any prefix or
-- subset, not only the final sum. Scale groups 1,8,64,unused.
def dot (x y z : Nat) := x + 8*y + 64*z
theorem unpack (x y z : Nat) (hx : x ≤ 4) (hy : y ≤ 4) (hz : z ≤ 4) :
    dot x y z ≤ 292 ∧ dot x y z < 2^24 ∧
    dot x y z % 2 = x % 2 ∧ (dot x y z / 8) % 2 = y % 2 ∧
    (dot x y z / 64) % 2 = z % 2 := by
  unfold dot
  omega

def collect (f : Nat → Nat) := f 0 + 2*f 1 + 4*f 2 + 8*f 3
def scan (n : Nat) :=
  let a := (n ^^^ (n <<< 1)) &&& 15
  (a ^^^ (a <<< 2)) &&& 15

def testLane (n : Nat) : Bool := collect (fun i => count n i % 2) == scan n
theorem lane (n : Nat) (h : n < 16) :
    collect (fun i => count n i % 2) = scan n := by
  have done : allN testLane 16 = true := by decide +kernel
  exact eq_of_beq (covers testLane 16 n done h)

def wires (a b c : Nat) : Nat :=
  let p := a ^^^ b ^^^ c
  let weight := bit p 0 + bit p 1 + bit p 2 + bit p 3
  a + 16*b + 256*c + (if weight ≥ 3 then 4096 else 0)

def circuit (x y z : Nat) : Nat :=
  let d := fun i => dot (count x i) (count y i) (count z i)
  wires (collect fun i => d i % 2) (collect fun i => d i / 8 % 2)
    (collect fun i => d i / 64 % 2)

theorem circuit_eq (x y z : Nat) (hx : x < 16) (hy : y < 16) (hz : z < 16) :
    circuit x y z = wires (scan x) (scan y) (scan z) := by
  have pk (i : Nat) := unpack _ _ _ (countBound x i) (countBound y i) (countBound z i)
  unfold circuit
  simp only [fun i => (pk i).2.2.1, fun i => (pk i).2.2.2.1,
    fun i => (pk i).2.2.2.2, lane x hx, lane y hy, lane z hz]

def recover (s : Nat) :=
  wires (scan (s%16)) (scan (s/16%16)) (scan (s/256%16))
def compiled (s : Nat) :=
  circuit (s%16) (s/16%16) (s/256%16)
theorem compile_sound (s : Nat) : compiled s = recover s := by
  unfold compiled recover
  apply circuit_eq <;> omega

def expand (w : Nat) :=
  grid ((2*(w%16)) ^^^ (if w/4096 = 1 then 31 else 0)) 0
    (2*(w/16%16)) 0 (2*(w/256%16))

-- Index 25 is the vacuum. The guarantee is per component, so it
-- includes Y and even some higher-weight Pauli errors.
def one (i : Nat) := if i < 25 then 1 <<< i else 0
def errors (i j : Nat) := one i ^^^ one j
def test (i j : Nat) : Bool :=
  let x := errors i j
  let r := x ^^^ expand (recover (syn x))
  (syn r == 0) && (synth r == r)

theorem checked : allN (fun i => allN (test i) 26) 26 = true := by decide +kernel

def residual (i j : Nat) :=
  let x := errors i j
  x ^^^ expand (compiled (syn x))

def Good (x : Nat) := syn x = 0 ∧ ∃ a b c d, generators a b c d = x
theorem component (i j : Nat) (hi : i < 26) (hj : j < 26) :
    Good (residual i j) := by
  have a := covers _ _ i checked hi
  have b := covers (test i) _ j a hj
  simp only [test, Bool.and_eq_true, beq_iff_eq] at b
  unfold residual
  simp only [compile_sound]
  exact ⟨b.1, inSpan _ b.2⟩

-- Label bits 01=X, 10=Z, 11=Y; zero permits padding.
def fx (site label : Nat) := if label%2 = 1 then site else 25
def fz (site label : Nat) :=
  if label/2%2 = 1 then site/5 + 5*(4-site%5) else 25

theorem correct_two (i j a b : Nat) (hi : i < 25) (hj : j < 25) :
    Good (residual (fx i a) (fx j b)) ∧ Good (residual (fz i a) (fz j b)) := by
  constructor
  · apply component <;> unfold fx <;> split <;> omega
  · apply component <;> unfold fz <;> split <;> omega

-- Three consecutive X faults, sites 0,1,2. The residual 11111
-- has zero syndrome and odd transverse parity (logical X).
theorem beyond : (7 ^^^ expand (compiled (syn 7))) = 31 ∧ syn 31 = 0 := by
  rw [compile_sound]
  decide +kernel

theorem transverse (u v w z : Nat) :
    (u ^^^ (u ^^^ v) ^^^ (v ^^^ w) ^^^ (w ^^^ z) ^^^ z) = 0 := by
  have peel (a b : Nat) : a ^^^ (a ^^^ b) = b := by
    rw [← Nat.xor_assoc, Nat.xor_self, Nat.zero_xor]
  rw [peel u v, peel v w, peel w z, Nat.xor_self]

theorem logical : ¬ ∃ a b c d, generators a b c d = 31 := by
  have bad (u v w z : Nat) (h : grid u (u ^^^ v) (v ^^^ w) (w ^^^ z) z = 31) : False := by
    unfold grid at h
    have t := transverse u v w z
    have huu : u = 31 := by omega
    have huv : u ^^^ v = 0 := by omega
    have hvw : v ^^^ w = 0 := by omega
    have hwz : w ^^^ z = 0 := by omega
    have hz : z = 0 := by omega
    rw [huv, hvw, hwz, hz, huu] at t
    contradiction
  rintro ⟨a,b,c,d,h⟩
  exact bad (oddMask a) (evenMask b) (oddMask c) (evenMask d) h

-- Encoding certificate for a nonnegative integer: either +0 or a
-- binary32 mantissa in [2^23,2^24) with biased exponent 150-d.
def Binary32 (n : Nat) :=
  n = 0 ∨ ∃ d : Nat, d ≤ 23 ∧ 2^23 ≤ n*2^d ∧ n*2^d < 2^24

theorem normalize (n k : Nat) (h : n < 2^24) (lo : 2^23 ≤ n*2^k) :
    ∃ d : Nat, d ≤ k ∧ 2^23 ≤ n*2^d ∧ n*2^d < 2^24 := by
  induction k with
  | zero => exact ⟨0, Nat.le_refl 0, lo, by simpa using h⟩
  | succ k ih =>
    by_cases u : 2^23 ≤ n*2^k
    · obtain ⟨d,hd,a,b⟩ := ih u
      exact ⟨d, by omega, a,b⟩
    · refine ⟨k+1, Nat.le_refl _, lo, ?_⟩
      rw [Nat.pow_succ, ← Nat.mul_assoc]
      omega

theorem representable (n : Nat) (h : n < 2^24) : Binary32 n := by
  by_cases z : n = 0
  · exact Or.inl z
  · exact Or.inr (normalize n 23 h (by omega))

theorem noCliff (x y z : Nat) (hx : x ≤ 4) (hy : y ≤ 4) (hz : z ≤ 4) :
    Binary32 (dot x y z) := representable _ (unpack x y z hx hy hz).2.1

#print axioms compile_sound
#print axioms correct_two
#print axioms beyond
end Stripe
