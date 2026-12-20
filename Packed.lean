-- Copyright (c) 2026 Keven Crick
-- SPDX-License-Identifier: Apache-2.0
import Hybrid
namespace Packed
open Stripe
set_option maxRecDepth 8192

-- An image checker is parameterized by a *logical delta*, not by
-- syndrome-specific recovery witnesses. Every implementation below
-- is total on natural numbers. Indices denote little-endian lanes.
abbrev Rule := Nat → Nat → Nat

def field (bank width idx : Nat) := (bank >>> (width*idx)) % (2^width)
def select (x z : Nat) (patch : Nat → Nat) :=
  (Hybrid.unit x + 2*Hybrid.unit z) ^^^ patch (x+4096*z)
def orbit (s : Nat) (lookup : Nat → Nat) :=
  let a := Hybrid.turn s
  let b := Hybrid.turn a
  let e := min s b
  let o := min a (Hybrid.turn b)
  let d := lookup (min e o)
  if o<e then Hybrid.swap d else d

def seek (table width target : Nat) : Nat → Nat → Nat → Nat
  | _,_,0 => 0
  | lo,hi,k+1 =>
    if lo<hi then
      let j := (lo+hi)/2
      let entry := field table width j
      if entry/4 = target then entry%4 else
        if entry/4 < target then seek table width target (j+1) hi k
        else seek table width target lo j k
    else 0

structure Ridge where
  seed : Nat
  ledger : Nat
  heads : Nat
  packed : Nat

-- Seven lower nibbles at most, each <16. The summation is the
-- mathematical version of the packed multiply-high in the device code.
def preceding (v : Nat) : Nat → Nat
  | 0 => 0
  | n+1 => preceding v n + field v 4 n

def width (r : Ridge) (i : Nat) := field r.ledger 4 i
def start (r : Ridge) (i : Nat) :=
  field r.heads 16 (i/8) + preceding (field r.ledger 32 (i/8)) (i%8)

def ridge (r : Ridge) (x z : Nat) :=
  select x z fun pair => orbit pair fun key =>
    let perm := (key*r.seed)%0x1000000
    let i := perm/4096
    seek r.packed 14 (perm%4096) (start r i) (start r i + width r i) 4

def bucket (r : Ridge) (i : Nat) : Bool :=
  let lim := if i=4095 then 16092 else start r (i+1)
  decide (width r i ≤ 14) && (start r i + width r i == lim)

structure Probe where
  sector : Nat
  seeds : Nat
  words : Nat

def read (t : Probe) (s bank : Nat) :=
  let i := ((s * field t.seeds 32 bank) % 0x100000000) / 2097152
  let v := field t.words 32 (bank*2048+i)
  if v/4=s then v%4 else 0

def probe (t : Probe) (x z : Nat) :=
  let s := x+4096*z
  let h := field t.sector 1 x + 2*field t.sector 1 z
  h ^^^ (read t s 0 ||| read t s 1)

structure Shelf where
  offsets : Nat
  suffix : Nat

def shelf (t : Shelf) (x z : Nat) :=
  select x z fun pair => orbit pair fun key =>
    let i := key/16384
    seek t.suffix 16 (key%16384) (field t.offsets 16 i) (field t.offsets 16 (i+1)) 16

def decision (f : Rule) (x z : Nat) :=
  let h := f x z
  (Hybrid.join (compiled x) (h%2), Hybrid.join (compiled z) (h/2))

def agrees (f : Rule) (i j : Nat) : Bool :=
  let x := Hybrid.sx i j
  let z := Hybrid.sz i j
  f x z == Hybrid.decideBits x z
def checked (f : Rule) := allN (fun i => allN (agrees f i) 76) 76

def safe (f : Rule) : Prop :=
  ∀ i j, i < 76 → j < 76 →
    Good ((errors (Hybrid.locX i) (Hybrid.locX j)) ^^^
             expand (decision f (Hybrid.sx i j) (Hybrid.sz i j)).1) ∧
    Good ((errors (Hybrid.locZ i) (Hybrid.locZ j)) ^^^
             expand (decision f (Hybrid.sx i j) (Hybrid.sz i j)).2)

theorem inherits (f : Rule) (h : checked f = true) : safe f := by
  intro i j hi hj
  have w := covers _ _ i h hi
  have v := covers (agrees f i) _ j w hj
  simp only [agrees,beq_iff_eq] at v
  unfold decision
  rw [v]
  exact Hybrid.correct_two_fused i j hi hj

#print axioms inherits
end Packed
