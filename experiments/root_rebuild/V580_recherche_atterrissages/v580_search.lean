import CL10.Data

/-! V580 — the search over the FULL closed-rule closure, pinned as booked
    (08/12/2026): G1 ratios p/q of two distinct members (650), G2 inverses
    1/q (26) — G3 with b = 0 is the ratio form — against the 13 booked world
    measurements at the sources' own digits, exact equality, tolerance zero.
    Kernel computation on the imported books: no floats, no kernel-hostile
    tactics, no new numbers, nothing re-analysed. -/

def generatedRats : List Rat :=
  (closedRuleMembers.flatMap fun p =>
      closedRuleMembers.filter (· ≠ p) |>.map fun q => (p : Rat) / q) ++
    closedRuleMembers.map fun q => (1 : Rat) / q

def worldValues : List (String × Rat) :=
  trueValueCenters.map fun (nm, p, q, _, _) => (nm, (p : Rat) / q)

def landingRows : List (String × String) :=
  (worldValues.flatMap fun (nm, v) =>
    generatedRats.filter (· == v) |>.map fun r =>
      (nm, s!"{r.num}/{r.den}"))

-- line 1: the JSON landing list, built by the kernel itself
#eval "[" ++ String.intercalate ", "
  (landingRows.map fun (nm, r) =>
    "{\"target\": \"" ++ nm ++ "\", \"rational\": \"" ++ r ++ "\"}") ++ "]"

-- line 2: coverage — generated rationals, booked members, booked values
#eval s!"generated={generatedRats.length} members={closedRuleMembers.length} values={worldValues.length}"
