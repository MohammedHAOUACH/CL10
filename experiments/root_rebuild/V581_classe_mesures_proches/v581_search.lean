import CL10.Data

/-! V581 — the bar class, pinned as booked (08/12/2026): rationals engendres
    par la grammaire gelee (G1 650 paires, G2 26 inverses — meme generateur que
    V580) qui tombent DANS LA BARRE D'ERREUR PUBLIEE de la mesure, barre prise au
    livre (`trueValueCenters`). Critere unique gele a l'inscription :
    |r - v| <= err(v), produits en croix entiers exacts — pas de virgule mobile,
    pas de tactiques hostiles au noyau, aucun seuil neuf, aucun nombre neuf. -/

def members : List Nat := closedRuleMembers

def generatedRats : List Rat :=
  (members.flatMap fun p =>
      members.filter (· ≠ p) |>.map fun q => (p : Rat) / q) ++
    members.map fun q => (1 : Rat) / q

def books : List (String × Rat × Rat) :=
  trueValueCenters.map fun (nm, p, q, ep, eq) => (nm, (p : Rat) / q, (ep : Rat) / eq)

def crossLE (an bn cn dn : Int) : Bool := decide (an * dn ≤ cn * bn)

def closeEnough (r v err : Rat) : Bool :=
  crossLE (Int.natAbs (r.num * (v.den : Int) - v.num * (r.den : Int)))
          (r.den * v.den) (err.num) (err.den)

def exactZero (r v : Rat) : Bool :=
  (r.num * (v.den : Int) - v.num * (r.den : Int)) == 0

def classRows : List (String × String × Bool) :=
  books.flatMap fun (nm, v, err) =>
    generatedRats.filter (fun r => closeEnough r v err)
      |>.map fun r => (nm, s!"{r.num}/{r.den}", exactZero r v)

-- ligne 1 : la classe, JSON construit par le noyau (flag exact = l'exacte)
#eval "[" ++ String.intercalate ", "
  (classRows.map fun (nm, r, e) =>
    "{\"target\": \"" ++ nm ++ "\", \"rational\": \"" ++ r
      ++ "\", \"exact\": " ++ toString e ++ "}") ++ "]"

-- ligne 2 : couverture — generateur et livres bookees
#eval s!"generated={generatedRats.length} members={members.length} values={books.length}"
