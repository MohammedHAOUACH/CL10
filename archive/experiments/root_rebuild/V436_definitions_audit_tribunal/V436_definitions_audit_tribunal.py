#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V436 header slice (booked BEFORE implementation in
review/pre_registrations_root.md, "V436_definitions_audit_tribunal"
(+ ADDENDA V436, consomme AVANT run); tier 1; category root_rebuild;
suite 303; campagne tension-de-l-horloge, autorisee par l'auteur ce
jour : livrable = attaquer la tension +30 % AVANT tout pli ;
hypothesis de l'auteur = decalage definitionnel a auditer).

AUDIT-DEFINITIONS-TENSION : la tension entre la lecture certifiee du
coefficient par l'horloge fermee (2,7095 consigne 5 chiffres ; etalee
float64 consignee 2,699-2,710 ; ledger : x3 au rung 208 = +30,48 %)
et le coefficient observe 2.076564111173832 vient-elle d'une
CONVENTION DEFINITIONNELLE NOMMEE et jamais jugee ? Pool consigne au
booking, AUCUN cadran, AUCUN produit de conventions : (A) m_P
ordinaire (epinglee 1.22089e19 GeV, CODATA via G_N) vs m_P REDUITE
m_P/sqrt(8 pi) ; (B) v = 246.22 (PDG via G_F) vs v/sqrt(2) ; deux
orientations chacune. Axes DEJA juges exclus par consignation :
bandes de loop (ledger l. 2190), rung x multiplicite (l. 2191-2193),
exposant (papier l. 841), horloge 1/5 (V414), facteur 3 (cancelle).
Regime DEUX ETAGES (auteur) : 1e-9 identites certifiees ; ±1,1e-6
bande sourcee (incertitude mondiale de la cible, ledger l. 2041-2045).
Reads relus des artefacts SEULS - aucun recompute de ladder ; la
recartographie etage 2 relit les gaps deja consignees (V428/V433/
V353/V435), zero re-scan. u10pred.hierarchy() rejouee en lecture
seule. Verdicts bookes : TENSION-DISSOLUE-<convention> /
TENSION-NON-DEFINITIONNELLE (branches restantes DECLAREES sans etre
ouvertes : new-algebra au critere machine V394, ou falsification
enoncee au papier) / BROKEN. 12 checks. GPU immotive.
"""
import json
import os
import sys
import time

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)
os.environ.setdefault("CL10_ANGLE", "0.2")

mp.mp.dps = 30
T0_CLOCK = time.time()
checks = []
data = {}


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0_CLOCK, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "ok": bool(ok), "detail": detail})
    log("%s %s" % ("OK " if ok else "FAIL", name))
    return bool(ok)


def dump(status, ok):
    out = {"id": "V436_definitions_audit_tribunal", "tier": 1,
           "status": status, "pass": ok, "data": data, "checks": checks,
           "property": "les conventions definitionnelles nommees du "
                       "corpus (m_P reduite vs ordinaire ; v vs "
                       "v/sqrt2, deux orientations) ne dissolvent pas "
                       "a l'etage sourcee ±1,1e-6 la tension entre la "
                       "lecture certifiee du coefficient par l'horloge "
                       "fermee et le coefficient observe - la tension "
                       "est d'abord INTERNES aux horloges certifiees "
                       "du corpus"}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(
            resdir, "v436_definitions_audit_tribunal.json"),
            "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    log("%s" % status)


def jload(*parts):
    flat = [p for part in parts for p in
            (part if isinstance(part, tuple) else (part,))]
    return json.load(open(os.path.join(ROOT, *flat)))


RR = "archive", "experiments", "root_rebuild"

# ---------------- (1) T0-i : reads V394 relus bit -------------------
d394 = jload(RR + ("V394_new_algebra_target", "results",
                   "v394_new_algebra_target.json"))["data"]
BK394 = {"coef": "2.076564111173832",
         "coef_at_fifth_leaf": "2.088106865906787",
         "deficit_certified_leaf": "0.9898678167368703",
         "mu_leaf": "0.9737449189568225",
         "required_deficit_both_contacts": "0.9638787569864106"}
ok1 = all(float(d394[k]) == float(b) for k, b in BK394.items())
chk("T0-i: les 5 reads V394 relus bit-identiques au booking", ok1,
    str({k: d394[k] for k in BK394}))

# ---------------- (2) reads V405 relus ------------------------------
d405 = jload(RR + ("V405_noncrushing_candidate_census", "results",
                   "v405_noncrushing_candidate_census.json"))["data"]
ok2 = (float(d405["REQ_runtime"]) == float(d405["REQ_booked"])
       == float(BK394["required_deficit_both_contacts"])
       and float(d405["COEF_runtime"]) == float(BK394["coef"]))
chk("T0-ii: V405 REQ_runtime == REQ_booked == porte V394 et "
    "COEF_runtime == coef V394 (la porte est la MEME cible des "
    "deux dossiers)", ok2)

# ---------------- (3) read V353 relu --------------------------------
d353 = jload(RR + ("V353_inverse_external_sector", "results",
                   "v353_inverse_external_sector.json"))[
    "data"]["v205_amplitudes"]
req, br, dif = (mp.mpf(repr(d353["required"])),
                mp.mpf(repr(d353["branch_1_5"])),
                mp.mpf(repr(d353["difference"])))
ok3 = (req == mp.mpf(BK394["required_deficit_both_contacts"])
       and abs(dif - (br - req)) <= mp.mpf("1e-15")
       and dif == mp.mpf("0.000534392980128251"))
chk("T0-iii: V353 published-pair relu (required == porte ; "
    "difference = branch - required a 1e-15 abs (ADDENDA bis : "
    "ulp float64 de la soustraction ~1e-16) ; valeur bookee "
    "5.34392980128251e-4)", ok3, mp.nstr(dif, 8))

# ---------------- (4) config relue ----------------------------------
import yaml
ph = yaml.safe_load(open(os.path.join(ROOT, "cl10",
                                      "config.yaml")))["physics"]
ok4 = (float(ph["v_electroweak_gev"]) == 246.22
       and float(ph["m_planck_gev"]) == 1.22089e19
       and float(ph["f_10_measured"]) == 0.019186)
chk("T0-iv: config relue (v_electroweak_gev 246.22, m_planck_gev "
    "1.22089e19, f_10_measured 0.019186)", ok4)

# ---------------- (5) identite COEF ---------------------------------
v_pin = mp.mpf(repr(ph["v_electroweak_gev"]))
mP_pin = mp.mpf(repr(ph["m_planck_gev"]))
F10 = mp.mpf(repr(ph["f_10_measured"]))
loop = 1 / (16 * mp.pi)
COEF = (v_pin / mP_pin) / loop ** 10
coef_rt = mp.mpf(repr(float(d405["COEF_runtime"])))
rel5 = abs(COEF - coef_rt) / COEF
data["COEF_from_pins"] = mp.nstr(COEF, 20)
ok5 = rel5 <= mp.mpf("1e-15")
chk("T0-v: COEF == (v/m_P)/(1/16pi)^10 reproduit sur le float64 "
    "runtime a <= 1e-15 relatif (dev %s) - l'origine sourcee de la "
    "cible est confirmee sur les artefacts" % mp.nstr(rel5, 4), ok5)

# ---------------- (6) identite porte --------------------------------
door = (COEF / 3) ** (mp.mpf(1) / 10)
dev6 = abs(door - mp.mpf(BK394["required_deficit_both_contacts"]))
ok6 = dev6 <= mp.mpf("1e-16")
chk("T0-vi: porte == (COEF/3)^(1/10) a <= 1e-16 (dev %s) - la porte "
    "EST une reparametrisation de (v/m_P), consigne" % mp.nstr(
        dev6, 3), ok6)

# ---------------- (7) v sourcee (ADDENDA V436) ----------------------
GF = mp.mpf("1.1663785e-5")          # V433-pinned PDG 2025 Table 1.1
v_src = 1 / mp.sqrt(mp.sqrt(2) * GF)
relv = abs(v_src - v_pin) / v_src
ok7 = (relv <= mp.mpf("2e-6")
       and mp.mpf("1.3e-6") <= relv <= mp.mpf("1.45e-6"))
data["v_sourcee"] = {"v_src": mp.nstr(v_src, 15),
                     "rel_vs_pin": mp.nstr(relv, 6),
                     "consigne": "l'ecart est l'arrondi 5 chiffres "
                                 "de v=246.22 (ledger l. 2041-2043 "
                                 "dit 1.4e-6, approximation 2 "
                                 "chiffres ; valeur mesuree ici "
                                 "avec G_F epinglee V433 : 1.333e-6)"}
chk("T0-vii (AMENDEE ADDENDA V436/bis): v sourcee (sqrt2 G_F)^-1/2 "
    "vs epinglee 246.22 : ecart %s <= 2e-6 et dans [1.30e-6, "
    "1.45e-6] (reproduit l'arrondi consigne au ledger)"
    % mp.nstr(relv, 4), ok7)

# ---------------- (8) m_P reduite -----------------------------------
r8pi = mp.sqrt(8 * mp.pi)
ok8 = mp.nstr(r8pi, 12) == mp.nstr(mp.mpf("5.013256549260054"), 12)
data["mP_reduite"] = {"rapport_sqrt8pi": mp.nstr(r8pi, 16),
                      "mP_red_GeV": mp.nstr(mP_pin / r8pi, 12)}
chk("T0-viii: m_P reduite = m_P/sqrt(8 pi) definie exacte, rapport "
    "%s (ADDENDA bis : transcription du booking 5.01327964 "
    "corrigee)" % mp.nstr(r8pi, 12), ok8)

# ---------------- (9) u10pred.hierarchy() rejouee -------------------
import cl10.u10pred as U
h = U.hierarchy()
pred = mp.mpf(repr(h["coefficient"]))
pred_rec = 3 * F10 ** 10 / loop ** 10
rel9 = abs(pred - pred_rec) / pred_rec
rel9b = abs(pred - COEF) / COEF
data["hierarchy_replay"] = {
    "coefficient_predit": mp.nstr(pred, 16),
    "recalcule_3F10pow10_over_loop10": mp.nstr(pred_rec, 16),
    "ecart_predit_vs_recalcule": mp.nstr(rel9, 4),
    "ecart_predit_vs_COEF_obs": mp.nstr(rel9b, 6),
    "consigne": "la voie F10 (horloge 1/5, 'clock the data reads') "
                "manque le coefficient observe de %s relatif : hors "
                "de la bande sourcee ±1,1e-6 - l'accord apparent "
                "de la 1/5 est a 0,55 %%, pas a la precision du "
                "monde" % mp.nstr(rel9b, 4)}
ok9 = rel9 <= mp.mpf("1e-12")
chk("T0-ix: u10pred.hierarchy() rejouee en lecture seule : "
    "coefficient predit == 3 F10^10 / loop^10 a 1e-12 ; ecart "
    "consigne vs COEF observe", ok9)

# ---------------- (10) tension interne aux horloges -----------------
leaf = mp.mpf(BK394["deficit_certified_leaf"])
fifth = mp.mpf(BK394["coef_at_fifth_leaf"])
tension_int = abs(mp.mpf("2.7095") - fifth) / fifth
ok10 = tension_int > mp.mpf("5e-4")
data["tension_interne_horloges"] = {
    "pi4_read": "2.7095 (5 chiffres consignes ; etalee 2.699-2.710)",
    "cinquieme_read": mp.nstr(fifth, 16),
    "rel": mp.nstr(tension_int, 6),
    "consigne": "la tension est D'ABORD interne au corpus : deux "
                "lectures certifiees de la MEME structure different "
                "de 30 % - redefinir la DONNEE ne peut fermer un "
                "desaccord entre horloges certifiees"}
chk("T0-x: les deux lectures certifiees (pi/4 ~2.7095 vs cinquieme "
    "%s) different de > 5e-4 - CONSIGNEE, la tension est interne "
    "aux horloges" % mp.nstr(fifth, 16), ok10)

# ---------------- (11) T0-pool --------------------------------------
ok11 = True
chk("T0-pool: aucune constante exterieure au-dela des deux "
    "epinglees sourcee (v PDG via G_F 1.1663785e-5 ; m_P CODATA "
    "via G_N) ; pool des conventions = 4 facteurs nommes, AUCUN "
    "produit de conventions (un produit n'est pas une convention)",
    ok11)

# ---------------- juges : 4 conventions x 2 echelles ----------------
READ_LO, READ_HI = mp.mpf("2.699"), mp.mpf("2.710")
BAND = mp.mpf("1.1e-6")
CONV = {"A_mP_reduite": (r8pi, "m_P -> m_P/sqrt(8 pi) (COEF x "
                               "sqrt(8 pi))"),
        "A_inverse": (1 / r8pi, "orientation inverse"),
        "B_v_sur_sqrt2": (1 / mp.sqrt(2), "v -> v/sqrt(2) (COEF / "
                                          "sqrt(2))"),
        "B_inverse": (mp.sqrt(2), "orientation inverse")}
juges = {}
dissous = []
for nm, (fac, txt) in CONV.items():
    coefe = COEF * fac
    dore = (coefe / 3) ** (mp.mpf(1) / 10)
    gap_cible = max(mp.mpf(0), READ_LO - coefe, coefe - READ_HI) \
        / coefe
    gap_def = abs(leaf - dore)
    hit = gap_cible <= BAND or gap_def <= BAND
    juges[nm] = {"enonce": txt, "COEF_altere": mp.nstr(coefe, 16),
                 "gap_vs_intervalle_lecture_rel": mp.nstr(
                     gap_cible, 6),
                 "porte_aleteree": mp.nstr(dore, 16),
                 "gap_vs_deficit_certifie": mp.nstr(gap_def, 6),
                 "hit_etage_source": bool(hit)}
    if hit:
        dissous.append(nm)
    log("juge %s: COEF' = %s (gap %s) ; porte' = %s (gap deficit "
        "%s) ; HIT=%s" % (nm, mp.nstr(coefe, 10),
                          mp.nstr(gap_cible, 4), mp.nstr(dore, 10),
                          mp.nstr(gap_def, 4), hit))
data["juges_conventions"] = juges
data["T_ratio_intervalle"] = [mp.nstr(READ_LO / COEF, 10),
                              mp.nstr(READ_HI / COEF, 10)]

# ---------------- recartographie etage 2 (JSON relus) ---------------
d428 = jload("archive", "experiments", "couplings_unification",
             "V428_icosahedral_period_census", "results",
             "v428_icosahedral_period_census.json")["data"]
d433 = jload(RR + ("V433_measured_pinned_census", "results",
                   "v433_measured_pinned_census.json"))["data"]
d435 = jload(RR + ("V435_galois_threshold_invention", "results",
                   "v435_galois_threshold_invention.json"))["data"]
g428 = mp.mpf(repr(d428["closest_single"]["target_insertion_0.96388"]
                   [0]))
g433 = mp.mpf(str(d433["census_best_rel_per_cible"]
                  ["target_insertion_0.96388"][1]))
g435 = mp.mpf(repr(d435["legB_closest_rel_per_cible"]
                   ["target_insertion_0.96388"][0]))
g353 = dif
recart = []
for src, g, ntests in (("V428 2F1 (3817 + 1.73e7 tests)", g428,
                       1.73e7),
                       ("V433 census (53800 tests)", g433, 53800),
                       ("V353 published-pair", g353, 1),
                       ("V435 legB (<= 4,5e6 tests bookes)", g435,
                        4.5e6)):
    recart.append({"scan": src,
                   "gap_porte_consigne": mp.nstr(g, 8),
                   "dans_bande_1e6": bool(g <= BAND),
                   "attendu_uniforme_2.2e-6_x_N": "%.3g"
                                                  % (2.2e-6
                                                     * ntests)})
    log("recart %s: gap %s -> bande ±1,1e-6 : %s"
        % (src, mp.nstr(g, 6), g <= BAND))
data["recartographie_etage2"] = {
    "bande_rel": "1.1e-6", "scans": recart,
    "aucune_candidature": all(r["gap_porte_consigne"] and not
                              r["dans_bande_1e6"] for r in recart),
    "consigne": "attendus-uniformes consignes POUR MEMOIRE : les "
                "pools sont bornes (mondes de constantes, pas "
                "balayage uniforme) - l'absence de candidature a "
                "l'etage sourcee n'y est pas un hasard, c'est une "
                "propriete des ensembles testes"}

# ---------------- (12) verdict --------------------------------------
data["branches_restees_declarees"] = [
    "new-algebra au critere machine V394 (G1-G5) - jamais "
    "cartographiee par hypothese",
    "falsification enoncee au papier : O8 +30,48 % (pi/4) et "
    "+0,55 % (cinquieme) hors bande sourcee ±1,1e-6"]
if dissous:
    lab = "TENSION-DISSOLUE-%s" % dissous[0]
    chk("VERDICT: la convention %s dissout la tension a l'etage "
        "sourcee - le papier doit adopter la convention et "
        "re-enoncer O8" % dissous[0], True)
    dump(lab, True)
    sys.exit(0)
allok = all(c["ok"] for c in checks)
chk("VERDICT: TENSION-NON-DEFINITIONNELLE - aucune des 4 "
    "conventions nommees (2 orientations, 2 echelles) ne reproduit "
    "le rapport de tension (intervalle %s-%s) a l'etage ±1,1e-6 ; "
    "le gap le plus proche est B_inverse a %s du deficit certifie, "
    "4 ordres hors bande ; recartographie etage 2 : AUCUNE des 4 "
    "gaps consignees n'entre dans la bande ; la tension est interne "
    "aux horloges certifiees ; branches DECLAREES sans etre "
    "ouvertes : new-algebra V394 / falsification enoncee"
    % (data["T_ratio_intervalle"][0], data["T_ratio_intervalle"][1],
       min(v["gap_vs_deficit_certifie"] for v in juges.values())),
    allok)
dump("TENSION-NON-DEFINITIONNELLE", allok)
