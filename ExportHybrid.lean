-- Copyright (c) 2026 Keven Crick
-- SPDX-License-Identifier: Apache-2.0
import Hybrid
-- Re-emit the checked field integers as bytes and compare to the
-- generated C++ layout. This is an interoperability check, not a proof.
private def payload : List (Nat × Nat) :=
  [(Hybrid.sector,260),(Hybrid.tags,236),(Hybrid.low,940),
   (Hybrid.starts,65),(Hybrid.half,1),(0,2)]

def main (args : List String) : IO Unit := do
  let [name] := args | throw <| IO.userError "expected joint image"
  let raw ← IO.FS.readBinFile name
  unless raw.size = 18928 do throw <| IO.userError "wrong image length"
  let mut off := 520
  for field in payload do
    let mut w := field.1
    for _ in [:field.2] do
      unless raw[off]!.toNat = w%256 do
        throw <| IO.userError s!"image mismatch at byte {off}"
      off := off+1
      w := w/256
    unless w = 0 do throw <| IO.userError "integer does not fit"
  unless off = 2024 do throw <| IO.userError "wrong endpoint"
  IO.println "selector_parity=1504/1504"
