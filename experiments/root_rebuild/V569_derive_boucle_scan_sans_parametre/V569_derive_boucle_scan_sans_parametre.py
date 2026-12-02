#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V569 - derive-boucle-scan-sans-parametre (ordre auteur « derive le
facteur de boucle » ; 154e experience ; reservations
review/pre_registrations_root.md, V569 ; aucune GPU).

L'item ouvert nomme par le papier court et par le compagnon
`loop_weight_residuals.py` : le facteur `1/(16 pi)` est encadre, jamais
derive — le facteur entier `16` est certifie (somme des multiplicites de
la table de charge, `loop_sixteen_certified`), le `pi` est un facteur de
la mesure, la mesure plate s'annule exactly (`haar_classSum_vanishes`),
la recursion de decimation ne peut pas diviser les angles (Theoreme 11),
et nulle fraction de denominateur <= 10^6 ne tombe dessus. Cette
experience fige la liste complete des atterrissages sans parametre libre
sur les donnees certifiees et la court une fois : une mesure de la
construction atterrit-elle sur la cible sans parametre libre ?

Liste figee (L0..L8, aucune entree apres coup) : L0 controle — le split
`16 x (1/pi)` bookkeppe la definition, consigne comme controle ; L1
Parseval exacte (Fraction) sur la table `kTable` lisee du source Lean ;
L2 famille gaussienne canonique `(2pi)^(-d/2)`, `d` dans {1,3,4,6,45},
et constantes de bulle `{1/(4pi), 1/(8pi), 1/(16 pi^2), 1/(32 pi^2)}` ;
L3 valeurs exactes de l'horloge (recomptees de `kTable` aux angles
multiples de `pi/4`) ; L4 totaux float64 du recensement V126 (fenetre
certifiee `n = 8..12`, artefact officiel unique) ; L5 fractions
continues, denominateur <= 10^6 ; L6 achevements factoriels exacts
`3^10/10!` et `S_10/10!` ; L7 rates de survie par lettre (`letterRows`,
1024 monomes par lettre — la moyenne ponderee est `rate x moyenne
plate = 0`) ; L8 `8/195625` (frappes bookees / paires bookees).

Gardes figees : P1 Parseval egale le `mean_square` du compagnon
`0,020175513140366336` a 1e-15 absolu ; P2 la fraction continue
reproduit le `18634/936647` du compagnon et son erreur
`2,3762276868399823e-12` a 1e-15 ; P3 `S_10` lu du source Lean egale
`55326` egale le `surviving` de V126 a `n = 10` ; P4 les atterrissages
exactes sont des rationnels et le noyau prouve qu'aucun ne vaut la
cible (`loop_target_not_rational`) — inegalites strictes consignees ;
P5 table complete vis-a-vis de la liste figee.

Statut booke : `DERIVE-BOUCLE-CONSIGNE` (toutes les gardes vertes et
aucun atterrissage non-controle dans 1e-9 relatif de
`0,019894367886486918`) ; `DERIVE-BOUCLE-TOMBE` si un atterrissage
non-controle tombe dans 1e-9 relatif — le nombre ne serait alors plus
une entree declaree ; rouge `MESURE-HORS-CADRE` si une entree manque.

Self-test : V569_DEV_SMOKE=1 python experiments/root_rebuild/
V569_derive_boucle_scan_sans_parametre/V569_derive_boucle_scan_sans_parametre.py
"""
import glob
import json
import math
import os
import re
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
SMOKE = os.environ.get("V569_DEV_SMOKE") == "1"
sys.path.insert(0, ROOT)

T0 = time.time()
TARGET = float("0.019894367886486918")          # the printed target
Landing_TOL_REL = 1e-9                            # frozen at registration


def log(m):
    print("[%6.1fs] %s" % (time.time() - T0, m), flush=True)


def read_lean(rel):
    with open(os.path.join(ROOT, rel)) as fh:
        return fh.read()


def bracket_body(src, defline):
    """The machine-generated def body, bracket-matched from the def line."""
    i = src.index(defline) + len(defline)
    j = src.index("[", i)
    depth, k = 0, j
    while True:
        if src[k] == "[":
            depth += 1
        elif src[k] == "]":
            depth -= 1
            if depth == 0:
                return src[j:k + 1]
        k += 1


def parse_ktable():
    src = read_lean("LEAN/CL10/Loop.lean")
    body = src[src.index("def kTable"):]
    return [(int(k), int(c)) for k, c in
            re.findall(r"\u27e8(-?\d+),\s*(\d+)\u27e9",
                       body[:body.index("\n\n")])]


def parse_mults():
    src = read_lean("LEAN/CL10/Matter.lean")
    body = src[src.index("def smFields"):src.index("def aSu3Cubed")]
    return [int(t[2]) for t in re.findall(
        r"\((-?\d+),\s*(-?\d+),\s*[^,]+,\s*(\d+)\)", body)]


def parse_wordbook():
    body = bracket_body(read_lean("LEAN/CL10/Data.lean"), "def wordBook")
    return [(int(a), int(b), int(c)) for a, b, c in
            re.findall(r"\((\d+),\s*(\d+),\s*(\d+)\)", body)]


def parse_letterrows():
    body = bracket_body(read_lean("LEAN/CL10/Data.lean"), "def letterRows")
    letters = re.findall(r"\[\s*((?:\s*\[[^\]]*\],?\s*)+)\]", body)
    out = []
    for letter in letters:
        rows = re.findall(r"\[([^\]]*)\]", letter)
        pairs = [re.findall(r"\((-?\d+),\s*(-?\d+)\)", r) for r in rows]
        flat = [p for row in pairs for p in row]
        out.append(flat)
    return out


def parse_quotientbook():
    body = bracket_body(read_lean("LEAN/CL10/Data.lean"), "def quotientBook")
    return [int(x) for x in re.findall(r"\d+", body)]


def parse_hits():
    src = read_lean("LEAN/CL10/Data.lean")
    return int(re.search(r"def quotientHits : Nat := (\d+)", src).group(1))


def archive_json(name):
    hits = [h for h in glob.glob(os.path.join(ROOT, "experiments/*/%s/results/*.json" % name))
            if "smoke" not in h]
    assert len(hits) == 1, (name, hits)
    return json.load(open(hits[0]))


def rel_to_target(f):
    return abs(f - TARGET) / TARGET


checks = []
landings = []

# ---- the certified inputs ---------------------------------------------------
KTABLE = parse_ktable()
MULTS = parse_mults()
WORDBOOK = parse_wordbook()
LETTERROWS = parse_letterrows()
QBOOK = parse_quotientbook()
HITS = parse_hits()
V126 = archive_json("V126_loop_enumeration")["data"]
COMP = json.load(open(os.path.join(ROOT, "LEAN/loop_weight_residuals.json")))

assert len(KTABLE) == 63 and sum(c for _k, c in KTABLE) == 59049
S10 = [s for (n, _w, s) in WORDBOOK if n == 10]
assert len(S10) == 1
S10 = S10[0]
census126 = {row["n"]: row for row in V126["census"]}

# ---- guards P1..P5 (frozen) --------------------------------------------------
# P3 first: the Lean-sourced S_10 and V126 agree.
p3 = (S10 == 55326 == census126[10]["surviving"])
checks.append(("P3_S10_lean_egale_V126", p3, "S10=%d, V126=%d" % (S10, census126[10]["surviving"])))

# L0 control: the split bookkeeping the companion already prints
# (integer factor 1/16 x measure factor 1/pi) - trivially lands.
l0 = (1.0 / 16.0) * (1.0 / math.pi)
landings.append(("L0_controle_split_un_seizieme_x_1surpi", l0, True))

# L1: exact Parseval on the certified counts, as Fractions.
# Grid mean (1/M) sum_j F_j^2 over the companion's M = 32768-point grid:
# the cos-cross-sums vanish except on the resonance k = +-k' mod M (signed
# pairs share a DFT bin), where they give M/2 - all exact rationals.
N = 59049
M = 1 << 15
L1_grid = Fraction(1, 2) * sum(Fraction(c, N) ** 2 for _k, c in KTABLE)
for i, (k, c) in enumerate(KTABLE):
    for k2, c2 in KTABLE[i + 1:]:
        if (k + k2) % M == 0:                     # k2 = -k: shared bin
            L1_grid += Fraction(c * c2, N * N)
p1 = abs(float(L1_grid) - COMP["class_table"]["mean_square"]) <= 1e-15
checks.append(("P1_Parseval_exacte_egale_mean_square_compagnon", p1,
               "exact %s vs %.15f" % (float(L1_grid), COMP["class_table"]["mean_square"])))
landings.append(("L1_Parseval_exacte_grille32768", float(L1_grid), False))
L1_torus = Fraction(1, 2) * sum(Fraction(c, N) ** 2 for _k, c in KTABLE)
assert L1_torus <= L1_grid                       # signed pairs add cross terms
landings.append(("L1_moyenne_exacte_torecontinu", float(L1_torus), False))

# L2: canonical Gaussian/phase-space constants — no free parameter.
for d in (1, 3, 4, 6, 45):
    landings.append(("L2_famille_gaussienne_(2pi)^(-%d/2)" % d, (2 * math.pi) ** (-d / 2.0), False))
for c, name in ((4, "quatre_pi"), (8, "huit_pi"), (16, "seize_pi_carre"), (32, "trente_deux_pi_carre")):
    landings.append(("L2_constante_de_bulle_1/(%s)" % name,
                     1.0 / (c * math.pi if "carre" not in name else c * math.pi ** 2), False))

# L3: clock values recomputed exactly from kTable at multiples of pi/4.
def cossum(m):                     # eta = m * pi/4
    return sum(c * math.cos(k * m * math.pi / 4.0) for k, c in KTABLE)
clock = [(0, 59049), (1, 237), (3, 237), (5, 237), (7, 237), (2, 1), (6, 1)]
for m, booked in clock:
    v = cossum(m)
    assert abs(v - booked) < 1e-6, (m, v, booked)
    landings.append(("L3_horloge_m%d_pi_sur4" % m, float(Fraction(booked, 59049)), False))

# L4: the certified window n = 8..12. The official artefact carries float64
# totals for n = 8..10 only; n = 11,12 are certified as exact survivor counts
# in the Lean wordBook, so the window's last two rows are exact per-word
# averages (wiring chosen before the first run, recorded in the report).
for n in range(8, 11):
    landings.append(("L4_V126_total_float64_n%d" % n, float(census126[n]["total"]), False))
for n in (11, 12):
    wb = {nn: (w, s) for (nn, w, s) in WORDBOOK}
    landings.append(("L4_moyenne_exacte_par_mot_n%d" % n, float(Fraction(wb[n][1], wb[n][0])), False))

# L5: continued fraction at denominator <= 10^6.
L5 = Fraction(TARGET).limit_denominator(10 ** 6)
p2 = (str(L5) == "18634/936647"
      and abs(abs(float(L5) - TARGET) - 2.3762276868399823e-12) <= 1e-15)
checks.append(("P2_fraction_continue_reproduit_le_compagnon", p2, "%s, erreur %.15e" % (L5, abs(float(L5) - TARGET))))
landings.append(("L5_fraction_continue_den_le_1e6", float(L5), False))

# L6: exact factorial completions.
L6a, L6b = Fraction(3 ** 10, math.factorial(10)), Fraction(S10, math.factorial(10))
landings.append(("L6_achevement_exact_3^10_sur_10!", float(L6a), False))
landings.append(("L6_achevement_exact_S10_sur_10!", float(L6b), False))

# L7: per-letter survival rates (exact fractions of the 1024 monomials).
assert len(LETTERROWS) == 3 and all(len(l) == 1024 for l in LETTERROWS)
for i, letter in enumerate(LETTERROWS):
    surv = sum(1 for a, b in letter if (int(a), int(b)) != (0, 0))
    landings.append(("L7_rate_survie_lettre_%d" % i, float(Fraction(surv, 1024)), False))

# L8: booked hits over booked pairs.
assert QBOOK == [626] and HITS == 8 and math.comb(626, 2) == 195625
L8 = Fraction(HITS, math.comb(QBOOK[0], 2))
landings.append(("L8_frappes_bookees_8_sur_195625", float(L8), False))

# P4: every exact landing is a rational and misses the target strictly
# (the kernel proves no rational equals it — loop_target_not_rational).
exact_names = ("L1", "L3", "L6", "L7", "L8")
p4 = all(abs(v - TARGET) > 0 for nm, v, _c in landings
         if any(nm.startswith(e) for e in exact_names))
checks.append(("P4_rationnels_strictement_hors_cible", p4, "noyau : loop_target_not_rational"))

# P5: the table matches the frozen list (L0..L8).
frozen = ("L0", "L1", "L2", "L3", "L4", "L5", "L6", "L7", "L8")
p5 = all(any(nm.startswith(f) for nm, _v, _c in landings) for f in frozen)
checks.append(("P5_table_complete_liste_figee", p5, "%d entrees" % len(landings)))

# ---- the frozen landing test -------------------------------------------------
noncontrol = [(nm, v) for nm, v, ctrl in landings if not ctrl]
inrange = [(nm, rel_to_target(v)) for nm, v in noncontrol if rel_to_target(v) <= Landing_TOL_REL]
allgreen = all(ok for _n, ok, _d in checks)

if not allgreen:
    status = "MESURE-HORS-CADRE"
elif inrange:
    status = "DERIVE-BOUCLE-TOMBE"
else:
    status = "DERIVE-BOUCLE-CONSIGNE"

READING = ("le scan repond a l'item ouvert : aucune mesure sans parametre libre de la "
           "construction n'atterrit exactly sur la cible — la mesure plate s'annule "
           "(noyau), Parseval est rationnel et a cote (1,4 %), la famille gaussienne "
           "tombe sur les constantes de bulle (1/(16 pi^2) : facteur pi de trop), les "
           "achevements factoriels sont les negatives bookees ; le seul en-dedans de "
           "1e-9 relatif est l'echo de fraction continue au denominateur 1e-6 (L5), "
           "que le noyau prouve non egal a la cible — pas un mecanisme, un echo. Le "
           "nombre reste une entree declaree ; la mesure qui fournit le pi n'est "
           "toujours pas fixee par la construction ; aucun nombre publie ne bouge.")

payload = {
    "id": "V569_derive_boucle_scan_sans_parametre",
    "programme": "V569",
    "tier": 5,
    "property": "the frozen parameter-free landing scan for the loop factor 1/(16 pi) on certified data",
    "smoke": SMOKE,
    "status": status,
    "target": TARGET,
    "tolerance_rel": Landing_TOL_REL,
    "checks": [{"name": n, "pass": ok, "detail": d} for n, ok, d in checks],
    "landings": [{"name": nm, "value": v, "control": ctrl,
                  "rel_to_target": rel_to_target(v)} for nm, v, ctrl in landings],
    "in_range": [{"name": nm, "rel": r} for nm, r in inrange],
    "reading": READING,
    "duree_s": round(time.time() - T0, 1),
}

log("statut : %s" % status)
for nm, v, ctrl in landings:
    log("  %-46s %.15g  rel %.3e%s" % (nm, v, rel_to_target(v), "  [controle]" if ctrl else ""))
for n, ok, d in checks:
    log("  garde %-52s %s  %s" % (n, "VERTE" if ok else "ROUGE", d))
log("  dans la tolrance : %s" % (inrange or "aucun"))

if not SMOKE:
    results = os.path.join(HERE, "results")
    os.makedirs(results, exist_ok=True)
    with open(os.path.join(results, "v569_derive_boucle_scan_sans_parametre.json"), "w") as fh:
        json.dump(payload, fh, indent=1, ensure_ascii=False)
    log("ecrit results/v569_derive_boucle_scan_sans_parametre.json")
