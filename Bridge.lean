-- Copyright (c) 2026 Keven Crick
-- SPDX-License-Identifier: Apache-2.0
import Init

namespace Bridge

-- A route pays unit u per edge and saves d on each doubled terminal.
-- Cross addition, never subtracting nonnegative costs on Nat.
structure Cost where
  edges : Nat
  doubled : Nat
  bit : Bool

def atMost (u d : Nat) (x y : Cost) : Prop :=
  x.edges*u + y.doubled*d ≤ y.edges*u + x.doubled*d

theorem edge_first (u d m : Nat) (room : m*d < u)
    (x y : Cost) (hy : y.doubled ≤ m) (lt : x.edges < y.edges) :
    x.edges*u + y.doubled*d < y.edges*u + x.doubled*d := by
  have a := Nat.mul_le_mul_right d hy
  have b := Nat.mul_le_mul_right u (Nat.succ_le_of_lt lt)
  rw [Nat.succ_mul] at b
  omega

theorem rule (u d m : Nat) (pos : 0 < d) (room : m*d < u)
    (x y : Cost) (hx : x.doubled ≤ m) (hy : y.doubled ≤ m) :
    atMost u d x y ↔ x.edges < y.edges ∨
     (x.edges = y.edges ∧ y.doubled ≤ x.doubled) := by
  unfold atMost
  by_cases h : x.edges = y.edges
  · rw [h]
    have t : y.doubled*d ≤ x.doubled*d ↔ y.doubled ≤ x.doubled :=
      ⟨fun k => Nat.le_of_mul_le_mul_right k pos, Nat.mul_le_mul_right d⟩
    omega
  · by_cases l : x.edges < y.edges
    · have b := edge_first u d m room x y hy l
      omega
    · have b := edge_first u d m room y x hx (by omega)
      omega

-- Every minimum including all logical ties is unchanged by the
-- integer surrogate. Unit case uses zero doubled count everywhere.
def optimum (family : Cost → Prop) (u d : Nat) (x : Cost) : Prop :=
  family x ∧ ∀ y, family y → atMost u d x y

theorem transfer (family : Cost → Prop) (u d m : Nat)
    (pos : 0 < d) (room : m*d < u) (fits : m < 16)
    (cap : ∀ x, family x → x.doubled ≤ m) (x : Cost) :
    optimum family 16 1 x ↔ optimum family u d x := by
  have t (hx : family x) (y : Cost) (hy : family y) :
      atMost 16 1 x y ↔ atMost u d x y :=
    (rule 16 1 m (by decide) (by omega) x y (cap x hx) (cap y hy)).trans
      (rule u d m pos room x y (cap x hx) (cap y hy)).symm
  constructor
  · intro h
    exact ⟨h.1, fun y hy => (t h.1 y hy).mp (h.2 y hy)⟩
  · intro h
    exact ⟨h.1, fun y hy => (t h.1 y hy).mpr (h.2 y hy)⟩

-- Decision tree: leave the next detector on the boundary, or pair
-- with a later detector. A pair can reverse the base logical bit.
inductive Tree where
  | empty
  | pair (gain : Nat) (flip : Bool) (rest : Tree)
  | join (a b : Tree)

structure Answer where
  value : Nat
  bits : Bool → Bool

def choose (a b : Answer) : Answer :=
  if a.value < b.value then b else if b.value < a.value then a else
    ⟨a.value,fun p => a.bits p || b.bits p⟩

def fold : Tree → Answer
  | .empty => ⟨0, fun p => !p⟩
  | .pair v f t => ⟨v+(fold t).value, fun p => (fold t).bits (p ^^ f)⟩
  | .join a b => choose (fold a) (fold b)

def feasible : Tree → Nat → Bool → Prop
  | .empty, k, p => k = 0 ∧ p = false
  | .pair v f t, k, p => ∃ r, k = v+r ∧ feasible t r (p ^^ f)
  | .join a b, k, p => feasible a k p ∨ feasible b k p

theorem upper (t : Tree) (k : Nat) (p : Bool) (h : feasible t k p) :
    k ≤ (fold t).value := by
  induction t generalizing k p with
  | empty => exact Nat.le_of_eq h.1
  | pair v f t ih =>
    obtain ⟨r,hr,hp⟩ := h
    have g := ih _ _ hp
    simp only [fold]
    omega
  | join a b ia ib =>
    simp only [feasible] at h
    simp only [fold, choose]
    split <;> try split
    all_goals try dsimp only
    all_goals
      rcases h with h|h
      · have := ia k p h; omega
      · have := ib k p h; omega

theorem masks (t : Tree) (p : Bool) :
    (fold t).bits p = true ↔ feasible t (fold t).value p := by
  induction t generalizing p with
  | empty => cases p <;> simp [fold, feasible]
  | pair v f t ih =>
    simp only [feasible,fold,ih]
    constructor
    · intro h
      exact ⟨_,rfl,h⟩
    · rintro ⟨r,hr,h⟩
      exact (Nat.add_left_cancel hr).symm ▸ h
  | join a b ia ib =>
    simp only [feasible,fold,choose]
    split
    · have e : ¬feasible a (fold b).value p := fun h => by
        have := upper _ _ _ h; omega
      simp [e,ib]
    · split
      · have e : ¬feasible b (fold a).value p := fun h => by
          have := upper _ _ _ h; omega
        simp [e,ia]
      · have e : (fold b).value = (fold a).value := by omega
        simp only [Bool.or_eq_true,ia,ib,e]

theorem strict_decision (t : Tree) (p : Bool)
    (yes : (fold t).bits p = true) (no : (fold t).bits (!p) = false) :
    feasible t (fold t).value p ∧
    ∀ k q, feasible t k q → (fold t).value ≤ k → q = p := by
  refine ⟨(masks t p).mp yes, ?_⟩
  intro k q h best
  have e := Nat.le_antisymm (upper t k q h) best
  subst k
  have hp := (masks t q).mpr h
  cases q <;> cases p <;> simp_all

#print axioms transfer
#print axioms strict_decision
end Bridge
