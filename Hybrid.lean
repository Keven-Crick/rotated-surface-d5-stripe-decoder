-- Copyright (c) 2026 Keven Crick
-- SPDX-License-Identifier: Apache-2.0
import Stripe
namespace Hybrid
open Stripe
set_option maxHeartbeats 8000000
set_option maxRecDepth 8192

-- Exact 1,504-byte Paired selector packed in little-endian words.
-- The offset-1502 alignment bytes are unused. No oracle values enter.
def sector : Nat := 0x20d200f0d22020d2a45be01e5ba5a45a078007878000078034003c3408087409a4c30da64a49a4cb619e4b34b4cb1a401e1a44043a56933c369939669d200f0d22020d25be01e5ba5a45b80078780000784003c340808740803c34880874af80796e96916a01e1c22025c200f0d02021d0f00f2dd2d22d1fe1a45a5ba4078691010e97c3cb77f78b4cf259a5a65a61b4cb4b34f86d3272cd23c966c69960f2dd2d22de1a45a5ba58691010e93cb77f78b7cb74b48b4691696e91a44043a52ddfde2dd22020d25ba5a45b800007840808740880874ae96916a2025c22021d02020d2a5a45a00078008740a49a4b4cb043a5966920d2a45a07807409a44b3a070d25b840aa
def tags : Nat := 0xbaa99998447aa5588b77baa998ba55487b99988b7448aa9999984baaa9999888aaaa984bba584bbba65988847baa958884b77aa888b75588bb76a5887ba9995598b7b76a988bb69887b658bb684447b99bbbb6a698844a6a5bbaaa988bbb659548b6aa559888ba598bbb669946bbbbaaa884866a99944884854a6aa59948bbb69588bb7aaaa58ba598877baa99888777a99888bb94448887a6a95484bba99848ba6a999444bb7aaa98a6986a988bb7a959558b99888b7b7aa55476a994aaa876998886994b7b595884a6559888ba598ba995988b7baa957a99599888758bba6994b958844aaa9879444b54
def low : Nat := 0x4064e264ac6cd4d6a2ac27c41af459af55b947404cd9d0488f448cd975b9b904b36ffc88905c617028c094240c6cc528b1c8cf44b6c8746c9db95e80c9409e2cc4105e88bc40ae6b38607e884c40b8483239ccc095b970c0f7c8e290cfec729044522aeb1d16fc24c159c808efec572b2a649e1237c836941a3c79601fcb1c2cfaa44c40116b080822646a642159a3046c40afc48cd9e29005d072902e58222cb7ec3f79f0cfe304e1acd4244c6c24d9e574a208b3440acc526b4cd9faa4c208aff07190aac08cd90940de2c22abfface6886ec0926b70fdc250645062ab54d6a7c43fac20fdd5b94604198498485fac05740240f9ec92408d2088fb741067d0668869acd1569dd07f49247ddb723824b06cfd968cabf84865acb1700e08efc4b7d67f20412bb330a0cf14484e0821ac2159b2408cf071f40ba08cd96990f990eac0f8d6e304c12b268883f915040114bd94ef28c916959045d0a3c4774038d6b11468ab0916f6d953c44e2f58c0f7c8e640b558a68876408b72ddd0a8ab2e9983f92f6637c8f940384821c881dd3f7936f0f9ec57c832643316d3209740812b61c8a36049cb462cc5b9b740e7963208b170ccf09d4472c0526b38d24c2c0ffb012b95647c4063305504d5908cf06796ce889c40926bdf20ccd9c4c8bb6f82397c6bd740005cbc6bb27846600f16db909d442e8833f931ace290d6648cab5db9968831dda6a44f16f090c04861149ec080a480901664715935e4ae2ce6a473196224da6c27963f7934f01f6ba30c8facf036a612f20894ac0cf44cd9394031dd1208f090b2c080903c6c3c58892b3e485c6cccf0c7d0c0fdb666a796962c05b9fb6fb450812bbdf07f9070fd38d61740d5ac22d64448da08c240a5ec1b9003c86e88e240349415accdc462d62ce89db98fd00e8062c04cab2e99e5ec331600487dc421c896fb75d0d6640c3cf0cf61c8eca47fec1664e61281c871591c08c5d6c1f49fec8cd95ba02ca48bc8c92bc46cee6bd504d288878b23191a6407d087c82f9695d04cd9c9e03720b5d07c6b762c2796a0cfcc24446c43c8bc6bdb72cfd046c03804d62c93f476ab20fdf316ebec72502d2b0f200064d5d03d662e99f22c2bec074067c40170f4d9b5744064f7c4cfe47904e12010a48b724944046c2e6bb904cd0cb34461705a646f961c0894d68cd98944e7c42df6d0a477209db96848d5aca36464f022d60c24af94933c846c37d0694015ac62d6162cffac81dd6e4835acb1141d163fac35b9f7c4f090611415d076ab0fec0b84d396a7c422780064894081dd649453c8a94031dd
def starts : Nat := 0xd6ccc5bcb6afaaa1968f897e746c665e544b4540393529251d140a05fdfcf1e5e3dad2c9c3b9b0a79e968c84807b716b625c58514d443c372f281e1b140d080300
def half : Nat := 0x25

def rev (s : Nat) :=
  let t := ((s &&& 0x555) <<< 1) ||| ((s >>> 1) &&& 0x555)
  let t := ((t &&& 0x333) <<< 2) ||| ((t >>> 2) &&& 0x333)
  (t >>> 8) ||| (t &&& 240) ||| ((t &&& 15) <<< 8)

def turn (s : Nat) := s/4096 + 4096*rev (s%4096)
def swap (k : Nat) := k/2 + 2*(k%2)

def unit (s : Nat) :=
  let a := s/64
  let b := rev s/64
  let u := min a b
  let v := max a b
  let n := v*(v+1)/2 + u
  let t := s ^^^ (s >>> 8)
  let t := t ^^^ (t >>> 4)
  let t := t ^^^ (t >>> 2)
  let t := t ^^^ (t >>> 1)
  ((sector >>> n) % 2) ^^^ (if b<a then t%2 else 0)

def offset (n : Nat) :=
  ((starts >>> (8*n)) % 256) + if n < half then 0 else 256

def seek (v : Nat) : Nat → Nat → Nat → Nat
  | _,_,0 => 0
  | a,b,k+1 =>
    if a<b then
      let j := (a+b)/2
      let f := (tags >>> (4*j)) % 16
      let z := (low >>> (16*j)) % 65536 + (f%4)*65536
      if z = v then f/4 else
        if z < v then seek v (j+1) b k else seek v a j k
    else 0

def change (s : Nat) :=
  let a := turn s
  let b := turn a
  let c := turn b
  let e := min s b
  let o := min a c
  let u := ((min e o)*0x9e3779) % 0x1000000
  let i := u/262144
  let d := seek (u%262144) (offset i) (offset (i+1)) 4
  if o<e then swap d else d

-- All 64 buckets have length at most 12, hence four probes suffice.
def goodDir (n : Nat) : Bool :=
  decide (offset n ≤ offset (n+1)) && decide (offset (n+1) ≤ offset n + 12)

theorem buckets : offset 0 = 0 ∧ offset 64 = 470 ∧
    allN goodDir 64 = true := by decide +kernel

def decideBits (x z : Nat) :=
  (unit x + 2*unit z) ^^^ change (x+4096*z)

def join (w v : Nat) := w%4096 + 4096*v
def image (x z : Nat) :=
  let h := decideBits x z
  (join (compiled x) (h%2), join (compiled z) (h/2))

-- Codes 0..74 enumerate X,Z,Y on each site. 75 is the identity.
def locX (k : Nat) := if k<75 then fx (k/3) (k%3+1) else 25
def locZ (k : Nat) := if k<75 then fz (k/3) (k%3+1) else 25
def sx (i j : Nat) := syn (errors (locX i) (locX j))
def sz (i j : Nat) := syn (errors (locZ i) (locZ j))
def ok (i j : Nat) : Bool :=
  let x := sx i j
  let z := sz i j
  let h := decideBits x z
  let a := recover x
  let b := recover z
  (join a (h%2) == a) && (join b (h/2) == b)

theorem valid : allN (fun i => allN (ok i) 76) 76 = true := by decide +kernel

theorem correct_two_fused (i j : Nat) (hi : i < 76) (hj : j < 76) :
    Good ((errors (locX i) (locX j)) ^^^ expand (image (sx i j) (sz i j)).1) ∧
    Good ((errors (locZ i) (locZ j)) ^^^ expand (image (sx i j) (sz i j)).2) := by
  have h := covers _ _ i valid hi
  have hh := covers (ok i) _ j h hj
  simp only [ok, Bool.and_eq_true, beq_iff_eq] at hh
  have hx (u : Nat) : locX u < 26 := by
    unfold locX fx
    split
    · split <;> omega
    · omega
  have hz (u : Nat) : locZ u < 26 := by
    unfold locZ fz
    split
    · split <;> omega
    · omega
  have ax := component (locX i) (locX j) (hx i) (hx j)
  have az := component (locZ i) (locZ j) (hz i) (hz j)
  simp only [image, compile_sound, hh.1, hh.2]
  simp only [residual, compile_sound] at ax az
  exact ⟨ax,az⟩

#print axioms valid
#print axioms correct_two_fused
end Hybrid
