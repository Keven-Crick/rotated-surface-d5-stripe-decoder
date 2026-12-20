-- Copyright (c) 2026 Keven Crick
-- SPDX-License-Identifier: Apache-2.0
import Stripe
namespace Quiet
open Stripe
set_option maxRecDepth 4096
set_option maxHeartbeats 8000000

-- Five data intervals. Two potential sites per component; 25 = no
-- fault. Times 1..5 in the experiment; the lemma allows any Nat time
-- and always takes the final perfect boundary after both slots.
structure Event where
  site : Nat
  time : Nat

def live (e : Event) := if e.site < 25 then 1 else 0
def left (e : Event) (t : Nat) := if e.time ≤ t then e.site else 25
def right (e : Event) (t : Nat) := if e.time ≤ t then 25 else e.site
def before (u v : Event) (t : Nat) := errors (left u t) (left v t)
def afterCut (u v : Event) (t : Nat) := errors (right u t) (right v t)
def total (u v : Event) := errors u.site v.site
def nz (m : Nat) := if m = 0 then 0 else 1
def atTime (u v : Event) (t m : Nat) := syn (before u v t) ^^^ m
def choose (a b c d : Nat) :=
  if a = b ∧ b = c then b else if b = c ∧ c = d then c else 0
def crosses (e : Event) (k : Nat) := e.site < 25 ∧ e.time = k+1

theorem same (e : Event) (k : Nat) (h : e.site < 26) (no : ¬crosses e k) :
    left e k = left e (k+1) := by
  unfold crosses at no
  unfold left
  split <;> split <;> omega

theorem edge (u v : Event) (hu : u.site < 26) (hv : v.site < 26)
    (k a b : Nat) (eq : atTime u v k a = atTime u v (k+1) b) :
    crosses u k ∨ crosses v k ∨ a = b := by
  by_cases f : crosses u k
  · exact Or.inl f
  by_cases g : crosses v k
  · exact Or.inr (Or.inl g)
  right; right
  unfold atTime before at eq
  rw [same u k hu f, same v k hv g] at eq
  have h := congrArg (fun z => syn (before u v (k+1)) ^^^ z) eq
  simp only [before, ← Nat.xor_assoc, Nat.xor_self, Nat.zero_xor] at h
  exact h

-- If the middle observation were corrupted, the left and right
-- equalities would each require another fault, at distinct locations.
-- Charge a nonzero measurement at least once, regardless of bit count.
theorem clean (u v : Event) (hu : u.site < 26) (hv : v.site < 26)
    (k a b c : Nat) (budget : live u + live v + nz a + nz b + nz c ≤ 2)
    (eq1 : atTime u v k a = atTime u v (k+1) b)
    (eq2 : atTime u v (k+1) b = atTime u v (k+2) c) : b=0 := by
  have l := edge u v hu hv k a b eq1
  have r := edge u v hu hv (k+1) b c eq2
  unfold crosses at l r
  unfold live nz at budget
  split at budget <;> split at budget <;> split at budget <;>
    split at budget <;> split at budget <;> omega

def linearTest (i j : Nat) :=
  syn (errors i j) == syn (one i) ^^^ syn (one j)
theorem linearBits : allN (fun i => allN (linearTest i) 26) 26 = true := by
  decide +kernel
theorem linear (i j : Nat) (hi : i < 26) (hj : j < 26) :
    syn (errors i j) = syn (one i) ^^^ syn (one j) := by
  have a := covers _ _ i linearBits hi
  exact eq_of_beq (covers (linearTest i) _ j a hj)

theorem splitMask (u v : Event) (t : Nat) :
    total u v = before u v t ^^^ afterCut u v t := by
  unfold total before afterCut errors left right
  have z : one 25 = 0 := by decide
  by_cases a : u.time ≤ t <;> by_cases b : v.time ≤ t <;>
    simp [a,b,z,Nat.xor_comm]

theorem splitSyn (u v : Event) (hu : u.site < 26) (hv : v.site < 26) (t : Nat) :
    syn (total u v) ^^^ syn (before u v t) = syn (afterCut u v t) := by
  unfold total before afterCut
  rw [linear u.site v.site hu hv, linear (left u t) (left v t) (by unfold left; split <;> omega)
      (by unfold left; split <;> omega), linear (right u t) (right v t)
      (by unfold right; split <;> omega) (by unfold right; split <;> omega)]
  have z : syn (one 25) = 0 := by decide
  unfold left right
  have lcancel (x y : Nat) : x ^^^ y ^^^ x = y := by
    rw [Nat.xor_comm x y, Nat.xor_assoc, Nat.xor_self, Nat.xor_zero]
  have rcancel (x y : Nat) : x ^^^ y ^^^ y = x := by
    rw [Nat.xor_assoc, Nat.xor_self, Nat.xor_zero]
  by_cases a : u.time ≤ t <;> by_cases b : v.time ≤ t <;>
    simp only [a,b,ite_true,ite_false,z,Nat.xor_zero,Nat.zero_xor,Nat.xor_self,lcancel,rcancel]

def fix (a finalSyn : Nat) :=
  expand (compiled a) ^^^ expand (compiled (finalSyn ^^^ a))
-- Products of two stabilizers are stabilizers. Keep both generator
-- witnesses explicit instead of using a syndrome-only condition.
def Recovered (x : Nat) := ∃ l r : Nat, Good l ∧ Good r ∧ x = l ^^^ r

theorem byParts (u v : Event) (hu : u.site < 26) (hv : v.site < 26) (t : Nat) :
    Recovered (total u v ^^^ fix (syn (before u v t)) (syn (total u v))) := by
  have la := component (left u t) (left v t)
    (by unfold left; split <;> omega) (by unfold left; split <;> omega)
  have ra := component (right u t) (right v t)
    (by unfold right; split <;> omega) (by unfold right; split <;> omega)
  refine ⟨_,_,la,ra,?_⟩
  unfold fix
  rw [splitSyn u v hu hv t, splitMask u v t]
  unfold residual before afterCut
  rw [Nat.xor_assoc, ← Nat.xor_assoc (errors (right u t) (right v t)),
      Nat.xor_comm (errors (right u t) (right v t)), Nat.xor_assoc, Nat.xor_assoc]

theorem unsplit (u v : Event) (hu : u.site < 26) (hv : v.site < 26) :
    Recovered (total u v ^^^ fix 0 (syn (total u v))) := by
  refine ⟨0,_,?_,component u.site v.site hu hv,?_⟩
  · exact ⟨by decide,0,0,0,0,by decide⟩
  · have z : expand (compiled 0) = 0 := by decide
    simp [fix,z,residual,total]

theorem five (u v : Event) (hu : u.site < 26) (hv : v.site < 26)
    (a b c d : Nat)
    (budget : live u + live v + nz a + nz b + nz c + nz d ≤ 2) :
    Recovered (total u v ^^^ fix
      (choose (atTime u v 1 a) (atTime u v 2 b) (atTime u v 3 c) (atTime u v 4 d))
      (syn (total u v))) := by
  unfold choose
  split
  · next h =>
      have mid := clean u v hu hv 1 a b c (by omega) h.1 h.2
      rw [mid, atTime, Nat.xor_zero]
      exact byParts u v hu hv 2
  · split
    · next h =>
        have mid := clean u v hu hv 2 b c d (by omega) h.1 h.2
        rw [mid, atTime, Nat.xor_zero]
        exact byParts u v hu hv 3
    · exact unsplit u v hu hv

-- Four X faults split across two clean windows. Ignoring history makes
-- a logical error. Two separate calls to the same compiled rule succeed.
theorem strict :
    let l := (one 0 ^^^ one 1)
    let r := (one 2 ^^^ one 3)
    let a := syn l
    let e := l ^^^ r
    let b := syn e
    (e ^^^ fix (choose a a a b) b) = 0 ∧ (e ^^^ fix 0 b) = 31 := by
  decide +kernel
#print axioms five
#print axioms strict
end Quiet
