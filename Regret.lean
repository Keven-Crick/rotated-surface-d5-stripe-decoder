-- Copyright (c) 2026 Keven Crick
-- SPDX-License-Identifier: Apache-2.0
import Tiers

namespace Regret
open Tiers Paired
-- Data from the 1% independent-site experiment. Numerators over
-- 300^25 for exact integer counts and 2^124 for the transform.
def cost (v : List Int) := eval 297 1 v
def mass : Int := 300^25
def scale : Int := 2^124
def radius : Int := 75*2^48
def bestCentre : Int := 0x00005dc4369e6dc373e2b71ccb6c7080
def rankGain : Int := 0x00004e56847f2556cd78bb4225c6ffc0

-- For the best member of the equal-record family at budget 16,092,
-- upper-bound the gain using the error in both compared policies.
def upper : Int := (rankGain+2*radius)*mass
def realised : Int := (cost t0 - cost t2)*scale

theorem efficiency :
    0 < realised ∧ realised < upper ∧
    10^14 * (upper-realised) < 4336 * mass * scale ∧
    9999994 * upper < 10000000 * realised := by decide +kernel

-- Unrestricted optimum: opposite rounding direction from a gain.
theorem excess :
    0 < bestCentre-radius ∧
    100000 * cost t2 * scale < 100471 * (bestCentre-radius) * mass ∧
    100000 * cost t3 * scale < 100276 * (bestCentre-radius) * mass ∧
    100000 * cost t2 < 54600 * cost t0 := by decide +kernel

#print axioms efficiency
#print axioms excess
end Regret
