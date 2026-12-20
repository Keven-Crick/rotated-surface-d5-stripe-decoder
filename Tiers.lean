-- Copyright (c) 2026 Keven Crick
-- SPDX-License-Identifier: Apache-2.0
import Paired
namespace Tiers
open Paired

-- t0..t3 are the complete 26-entry logical miss spectra in order
-- 25..0. b1..b3 are the adjacent homogeneous quotients.
def t0 : List Int :=
  [642235146755,5306609319856,21167163076396,54088329602688,99229842990621,
   138993142719416,154438504829680,139672673118224,104704948516254,65919595210640,
   35177734215656,16008335636176,6231827378458,2076118559904,590548243824,
   142671088432,29012450799,4893773760,668067404,70631280,
   5311289,239784,4672,0,0,
   0]

def t1 : List Int :=
  [642238363633,5306597808596,21167174230188,54088337053828,99229818331463,
   138993166141536,154438495063536,139672664812128,104704970089834,65919575956520,
   35177740460296,16008338768008,6231822558830,2076122251456,590545737872,
   142672264640,29012087957,4893963620,668005932,70640340,
   5299803,239488,2464,0,0,
   0]

def t2 : List Int :=
  [642289849689,5306502431604,21167125858648,54088570347220,99229615846019,
   138993090035120,154438797411072,139672517255616,104704957573546,65919594350152,
   35177626720528,16008437830280,6231826658038,2076104067136,590558968224,
   142661537888,29017740749,4891791524,668343128,70105220,
   5259703,148400,2464,0,0,
   0]

def t3 : List Int :=
  [642423845939,5306505774196,21166722388448,54088593145876,99229772463897,
   138992942405392,154439413268384,139672800793632,104704276597870,65919359793960,
   35177672016128,16008507508968,6231994590498,2076109692000,590540135616,
   142660611456,29005114767,4890543428,665064224,69482852,
   4743573,148400,2464,0,0,
   0]

def b1 : List Int :=
  [3216878,4573130,1850662,3141930,2190782,
   1814578,4138046,2287186,1962850,2186622,
   1545458,1323518,682538,353382,130090,
   46086,11336,2208]

def b2 : List Int :=
  [51486056,162053288,247034340,362792772,504237616,
   528716960,458365484,332547948,195342904,113936328,
   64881852,33163036,16292576,6127984,2101940,
   495540,91088,0]

def b3 : List Int :=
  [133996250,673323842,1623186510,2745455286,3715286378,
   3973491442,3342394894,2309371926,1345872830,672866806,
   306137562,125962002,45042686,14132694,3203018,
   516130,0,0]


def diff : List Int → List Int → List Int
| a::as, b::bs => (a-b)::diff as bs
| _,_ => []

theorem subtract (x y : Int) (a b : List Int) (h : a.length = b.length) :
    (diff a b).length = a.length ∧
    eval x y a - eval x y b = eval x y (diff a b) := by
  induction a generalizing b with
  | nil =>
    cases b with
    | nil => simp [diff,eval]
    | cons b bs => simp at h
  | cons a as ih =>
    cases b with
    | nil => simp at h
    | cons b bs =>
      have t : as.length = bs.length := Nat.succ.inj h
      obtain ⟨l,g⟩ := ih bs t
      constructor
      · simp [diff,l]
      · rw [diff,eval,eval,eval,l,t,← g]
        grind

def times5 (b : List Int) := delta 0 (delta 0 (delta 0 (delta 0 (delta 0 b))))
def pad (b : List Int) := b ++ [0,0,0]

theorem padded (x y : Int) (u : List Int) :
    (pad u).length = u.length + 3 ∧ eval x y (pad u) = y^3 * eval x y u := by
  induction u with
  | nil => simp [pad,eval]
  | cons a u ih =>
    obtain ⟨p,q⟩ := ih
    rw [show pad (a::u) = a::pad u by rfl]
    constructor
    · simp [p] <;> omega
    · rw [eval,p,Nat.add_comm u.length,Int.pow_add,q,eval]
      grind

abbrev data (a b q : List Int) (u : Int) (w : List Int) : Prop :=
   a.length = b.length ∧ diff a b = pad (times5 q) ∧
   q = u::w ∧ 0 < u ∧ w.all (fun i => decide (0 ≤ i)) = true

theorem up (x y : Int) (hx : 0 ≤ x) (hy : 0 < y)
    (a b q : List Int) (u : Int) (w : List Int) (h : data a b q u w) :
    (y < x → eval x y b < eval x y a) ∧
    (x = y → eval x y b = eval x y a) ∧
    (x < y → eval x y a < eval x y b) := by
  obtain ⟨sz,g,e,f,allw⟩ := h
  have low : ∀ i ∈ w, 0 ≤ i := by simpa using allw
  have pos : 0 < eval x y q := by
    rw [e,eval]
    exact Int.add_pos_of_pos_of_nonneg (Int.mul_pos f (Int.pow_pos hy))
      (Int.mul_nonneg hx (nonnegative x y hx (Int.le_of_lt hy) _ low))
  have k := (subtract x y a b sz).2
  rw [g,(padded x y (times5 q)).2] at k
  simp only [times5,carry,Int.zero_mul,Int.zero_add] at k
  have eq : eval x y a - eval x y b = y^3 * ((x-y)^5 * eval x y q) := by
    rw [k]
    grind
  have z : 0 < y^3 := Int.pow_pos hy
  refine ⟨fun lt => ?_,fun same => ?_,fun gt => ?_⟩
  · have d : 0 < (x-y)^5 := Int.pow_pos (by omega)
    have t := Int.mul_pos z (Int.mul_pos d pos)
    omega
  · subst x
    simp at eq
    omega
  · have d : 0 < (y-x)^5 := Int.pow_pos (by omega)
    have t := Int.mul_pos z (Int.mul_pos d pos)
    rw [show (x-y)^5 = -((y-x)^5) by grind, Int.neg_mul, Int.mul_neg] at eq
    omega

theorem all (x y : Int) (hx : 0 ≤ x) (hy : 0 < y) :
    (y < x → eval x y t3 < eval x y t2 ∧ eval x y t2 < eval x y t1 ∧ eval x y t1 < eval x y t0) ∧
    (x = y → eval x y t3 = eval x y t2 ∧ eval x y t2 = eval x y t1 ∧ eval x y t1 = eval x y t0) ∧
    (x < y → eval x y t0 < eval x y t1 ∧ eval x y t1 < eval x y t2 ∧ eval x y t2 < eval x y t3) := by
  have l := up x y hx hy t0 t1 b1 3216878 b1.tail (by decide)
  have m := up x y hx hy t1 t2 b2 51486056 b2.tail (by decide)
  have r := up x y hx hy t2 t3 b3 133996250 b3.tail (by decide)
  exact ⟨fun h => ⟨r.1 h,m.1 h,l.1 h⟩,fun h => ⟨r.2.1 h,m.2.1 h,l.2.1 h⟩,
    fun h => ⟨l.2.2 h,m.2.2 h,r.2.2 h⟩⟩

#print axioms all
end Tiers
