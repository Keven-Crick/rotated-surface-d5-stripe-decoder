-- Copyright (c) 2026 Keven Crick
-- SPDX-License-Identifier: Apache-2.0
import Storage

namespace ExactTree
-- Nibbles in half units; finite positive/zero unsigned scales in 1/512 units.
-- Only the enumerated code points below are used.
def twice (b : Nat) : Int :=
  let e := b / 2 % 4
  let f := b % 2
  let n := if e = 0 then f else (2+f)*2^(e-1)
  if b < 8 then n else -(n:Int)

def scale (s : Nat) : Nat :=
  let e := s / 8
  let f := s % 8
  if e = 0 then f else (8+f)*2^(e-1)

def product (a b sa sb : Nat) : Int := twice a * twice b * scale sa * scale sb
abbrev exactCode (a b sa sb : Nat) (v : Int) : Prop :=
  a < 16 ∧ b < 16 ∧ sa < 127 ∧ sb < 127 ∧ v.natAbs ≤ 64 ∧ product a b sa sb = v*1048576

-- The shared signed-unit and signed-double table. A zero selector or
-- zero coefficient contributes exactly zero.
theorem weights :
    exactCode 0 2 56 56 0 ∧ exactCode 2 2 56 56 1 ∧
    exactCode 10 2 56 56 (-1) ∧ exactCode 4 2 56 56 2 ∧
    exactCode 12 2 56 56 (-2) ∧
    ∀ a : Fin 16, exactCode a.val 0 56 56 0 := by decide +kernel

-- Three active bands and the spare: the two device words are
-- 0x30705840 and 0x40303030. Scale byte order is low to high.
theorem bands :
    exactCode 2 2 64 48 1 ∧ exactCode 2 2 88 48 8 ∧
    exactCode 2 2 112 48 64 ∧ exactCode 0 0 48 64 0 ∧
    (∀ s : Fin 127, exactCode 0 2 s.val 48 0) ∧
    (∀ s : Fin 127, exactCode 2 0 s.val 48 0) := by
  refine ⟨by decide +kernel, by decide +kernel, by decide +kernel,
    by decide +kernel, ?_, ?_⟩
  · intro s
    have h : twice 0 = 0 := by decide +kernel
    simp [exactCode, product, h, s.isLt]
  · intro s
    have h : twice 0 = 0 := by decide +kernel
    simp [exactCode, product, h, s.isLt]

-- A legal leaf is a scaled product whose value is a small signed
-- integer, certified by the defining equation, not by rounded division.
structure Term where
  a : Nat
  b : Nat
  sa : Nat
  sb : Nat
  v : Int
  exact : exactCode a b sa sb v

inductive Tree where
  | tip (t : Term)
  | node (l r : Tree)

def count : Tree → Nat
  | .tip _ => 1
  | .node l r => count l + count r

def total : Tree → Int
  | .tip x => x.v
  | .node l r => total l + total r

def numerator : Tree → Int
  | .tip x => product x.a x.b x.sa x.sb
  | .node l r => numerator l + numerator r

theorem arithmetic (t : Tree) :
    numerator t = total t*1048576 ∧ (total t).natAbs ≤ 64*count t := by
  induction t with
  | tip a =>
    have h := a.exact.2.2.2.2
    simpa [count,total,numerator] using And.intro h.2 h.1
  | node l r ih jh =>
    simp only [numerator,total,count,ih.1,jh.1,Int.add_mul,Nat.mul_add]
    exact ⟨True.intro, Nat.le_trans (Int.natAbs_add_le _ _) (Nat.add_le_add ih.2 jh.2)⟩

-- The *actual* input for a rounded sum is the sum of the children's
-- decoded output words in units of the smallest binary32 subnormal.
def closest (w : Storage.F) (v : Int) : Prop :=
  ∀ u : Storage.F, (Storage.units w - v).natAbs ≤ (Storage.units u - v).natAbs

inductive Rounded : Tree → Storage.F → Prop where
  | tip {x : Term} {w : Storage.F} (h : Storage.nearest w x.v) :
      Rounded (.tip x) w
  | node {l r : Tree} {a b w : Storage.F}
      (left : Rounded l a) (right : Rounded r b)
      (h : closest w (Storage.units a + Storage.units b)) :
      Rounded (.node l r) w

theorem every_tree {t : Tree} {w : Storage.F}
    (run : Rounded t w) (size : count t ≤ 4096) :
    Storage.units w = Storage.target (total t) := by
  induction run with
  | @tip x w h =>
    exact Storage.rounding x.v
      (Nat.lt_of_le_of_lt x.exact.2.2.2.2.1 (by decide)) w h
  | @node l r a b w left right h ih jh =>
    have m := (arithmetic (Tree.node l r)).2
    simp only [count] at size m
    have hx := ih (by omega)
    have hy := jh (by omega)
    rw [hx,hy] at h
    have add : Storage.target (total l) + Storage.target (total r) =
        Storage.target (total (Tree.node l r)) := by
      simp only [total, Storage.target, Int.add_mul]
    rw [add] at h
    exact Storage.rounding _ (by omega) _ h

theorem invariant {s t : Tree} {u w : Storage.F}
    (a : Rounded s u) (b : Rounded t w) (n : count s ≤ 4096)
    (m : count t ≤ 4096) (same : numerator s = numerator t) :
    Storage.units u = Storage.units w := by
  rw [(arithmetic s).1, (arithmetic t).1] at same
  have h : total s = total t := by omega
  rw [every_tree a n, every_tree b m, h]

#print axioms bands
#print axioms every_tree
#print axioms invariant
end ExactTree
