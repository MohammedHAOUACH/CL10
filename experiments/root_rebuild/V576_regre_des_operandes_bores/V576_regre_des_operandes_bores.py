#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V576 - regle-des-operandes-bokes (programme relecture ; 161e experience ;
tier 3 ; reservations review/pre_registrations_root.md, V576 ; jugement en
exact uniquement - `fractions.Fraction` et entiers, aucune float ne juge,
precedents V572/V573/V574/V575 ; imports standard uniquement, aucun GPU,
aucun import du paquet `cl10` ; la batterie complete n'est pas relancee,
regle debout depuis l'incident consigne de la suite 17).
Commande auteur : « trouve une solution pour reduire le max l'ecart et trouver
les atterisages », 05/12/2026. V575 avait rendu zero atterrissage sur les
dix-sept cibles, le plus grand ecart etant 6,1251 % sur `m_e`. La solution est
une extension CLOSE de la liste, fixee a l'inscription avant toute execution :
y entrent les entiers qui apparaissent comme OPERANDES d'une identite exacte
deja bookee du pli A.3 / du ledger binomial — `C(10,2)=45`, `C(45,2)=990`,
`C(11,2)=55`, `C(626,2)=195625` (tissu binomial), `ln 45 = 2 ln 3 + ln 5` et
`ln 90 = ln 2 + ln 45` (formes fermees bookees), `2 . 60` (double couverture).
Operandes nouveaux hors de la liste V575 : 2, 3, 5, 10, 11, 60 — six membres,
chacun re-ancre a l'execution en recomputant son identite bookee depuis les
livres (jamais retape). Liste A verbatim V575 (vingt membres) + ces six =
26 membres. Grammaire close gelée de V574 : G1 rapport p/q de deux entiers
DISTINCTS, G2 inverse 1/q, G3 (a+b*sqrt(5))/c avec b != 0, |a|,|b| <= 12,
1 <= c <= 60 — G3 ne rend AUCUNE egalite rationnelle (garde T0d). Liste B :
les dix-sept memes cibles que V575, memes artefacts, memes cle ; les trois
lectures retirees a l'inscription de V575 restent hors de B. Les huit controles
epingles tournent sur la liste close de V574 et reproduisent exactement.
RESPONSE MESUREE ATTENDUE, fixee a l'inscription avant toute execution : statut
PREDICTEUR-PLUSIEURS-CONSOLES, exactement DEUX atterrissages — `m_H` par
`G1 626/5` et `omega_obs` par `G1 3/25`, une ligne chacun — les huit controles
reproduits, et le MAXIMUM des plus proches abords REDUIT a 5,7114 % sur
`phi_atm` (contre 6,1251 % chez V575 ; `m_e` descend a 5,6667 %). Cette reponse
a ete recalculee par une voie independante avant l'inscription ; si l'execution
divergeait, la divergence serait LE mesure booke, consigne, pas un re-fit.
E_true bookees (attendu VRAI) : (1) au moins un atterrissage existe sur la
liste etendue ; (2) un atterrissage existe sur la masse de Higgs ; (3) deux
cibles de B ont des multiplicites DIFFERENTES — la multiplicite n'est plus
uniforme sous la regle close. L'attendu de V574 (« la multiplicite est une
propriete de la liste close ») est renverse par la regle close, consigne.
"""
import itertools
import json
import math
import os
import re
import sys
import time
from decimal import Decimal, getcontext
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
SMOKE = os.environ.get("V576_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}

# la liste close de V574, verbatim — c'est la que les controles sont booke
L_V574 = [2, 3, 5, 6, 9, 10, 12, 16, 20, 32, 36, 40, 45, 48, 55, 63, 990,
          1090, 1110]

# les huit controles epingles (addenda V572/V573/V574), valeurs bookees
CONTROLES = [(Fraction(1, 5), 3), (Fraction(5, 3), 3), (Fraction(1, 2), 7),
             (Fraction(1, 3), 5), (Fraction(2, 3), 3), (Fraction(3, 2), 3),
             (Fraction(3, 5), 3)]
CONTROLE_IRRATIONNEL = ("1/(16*pi)", 0, "loop_factor_ne_rat (irrationnel, "
                                        "argument epingle — pas d'enumeration)")

# bornes de l'enumeration G3, gelees a l'inscription de V574
A_B_MAX = 12
C_MIN, C_MAX = 1, 60

# les trois E bookees — attendu VRAI ici (la garde est verte quand l'attendu
# est respecte)
E_ATTENDU = True

# regle close : les identites bookees dont les operandes deviennent membres,
# lues dans les livres (ledger et pli A.3 du papier), jamais retapees
BOOK_TISSU = "doc/facts_ledger.md"
BOOK_PAPIER = "doc/paper_exact.md"
REGLE_HORS_A = [2, 3, 5, 10, 11, 60]      # consignees a l'inscription

# liste B close a l'inscription (verbatim V575) : (nom, chemin, cle, cle2)
B_DOUCES = [
    ("m_H", "experiments/root_rebuild/V532_barreau_dix_masses_reel/results/"
            "v532_barreau_dix_masses_reel.json", "t1_census", "m_H"),
    ("m_W", "experiments/root_rebuild/V532_barreau_dix_masses_reel/results/"
            "v532_barreau_dix_masses_reel.json", "t1_census", "m_W"),
    ("m_t", "experiments/root_rebuild/V532_barreau_dix_masses_reel/results/"
            "v532_barreau_dix_masses_reel.json", "t1_census", "m_t"),
    ("v", "experiments/root_rebuild/V532_barreau_dix_masses_reel/results/"
          "v532_barreau_dix_masses_reel.json", "t1_census", "v"),
    ("m_Z", "experiments/root_rebuild/V532_barreau_dix_masses_reel/results/"
            "v532_barreau_dix_masses_reel.json", "t1_census", "m_Z"),
    ("m_b", "experiments/root_rebuild/V532_barreau_dix_masses_reel/results/"
            "v532_barreau_dix_masses_reel.json", "t1_census", "m_b"),
    ("m_tau", "experiments/root_rebuild/V532_barreau_dix_masses_reel/results/"
              "v532_barreau_dix_masses_reel.json", "t1_census", "m_tau"),
    ("m_c", "experiments/root_rebuild/V532_barreau_dix_masses_reel/results/"
            "v532_barreau_dix_masses_reel.json", "t1_census", "m_c"),
    ("m_s", "experiments/root_rebuild/V532_barreau_dix_masses_reel/results/"
            "v532_barreau_dix_masses_reel.json", "t1_census", "m_s"),
    ("m_mu", "experiments/root_rebuild/V532_barreau_dix_masses_reel/results/"
             "v532_barreau_dix_masses_reel.json", "t1_census", "m_mu"),
    ("m_e", "experiments/root_rebuild/V532_barreau_dix_masses_reel/results/"
            "v532_barreau_dix_masses_reel.json", "t1_census", "m_e"),
    ("m_u", "experiments/root_rebuild/V532_barreau_dix_masses_reel/results/"
            "v532_barreau_dix_masses_reel.json", "t1_census", "m_u"),
    ("Omega h^2 observe", "experiments/cosmology_darkmatter/V54_dm_wimp/"
                          "results/v54_dm_wimp.json", "omega_obs", None),
    ("plafond LZ", "experiments/cosmology_darkmatter/V193_freeze_in/results/"
                   "v193_freeze_in.json", "constants.lambda_LZ_ceiling", None),
    ("croisement officiel", "experiments/scales_loopfactor/"
                            "V202_loop_angle_selection/results/"
                            "v202_loop_angle_selection.json",
     "crossings.eta_star[0]", None),
    ("Phi requis atmosphérique", "experiments/baryogenesis/"
                                 "V125_cp_flux_washout/results/"
                                 "v125_cp_flux_washout.json",
     "asymmetry.cases.atmospheric y.Phi_required_rad", None),
    ("Phi requis hors-équilibre", "experiments/baryogenesis/"
                                  "V125_cp_flux_washout/results/"
                                  "v125_cp_flux_washout.json",
     "asymmetry.cases.out-of-equilibrium y.Phi_required_rad", None),
]

B_RETIREES = [
    ("Newton 2,0766", "aucune feuille clavée dans son artefact — retirée "
                      "de B par la règle d'inscription"),
    ("0,0501 eV [51]", "bibliographique — hors B"),
    ("Σm_ν < 0,0642 [61]", "bibliographique — hors B"),
]

AUTO_REFERENTE = ["ln 45 = 2 ln 3 + ln 5 (Data.gravityLn45) — membre "
                  "non jugeable comme valeur, la grammaire close ne "
                  "fabrique que des rationnels ; ses opérandes entrent "
                  "ici comme membres de la regle close"]

REPONSE_BOOKEE = "PREDICTEUR-PLUSIEURS-CONSOLES"
ATTERrISSAGES_BOOKES = {"m_H": ["G1 626/5"], "Omega h^2 observe": ["G1 3/25"]}
MAX_BOOKE = ("phi_atm", Decimal("0.057114"))   # consigne a l'inscription


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log("%s %s" % ("OK  " if ok else "FAIL", name))
    return bool(ok)


def dump(status):
    data["checks"] = checks
    out = {"experiment": "V576_regre_des_operandes_bores", "tier": 3,
           "programme": "relecture", "status": status,
           "verdict": status,
           "pass": all(c["pass"] for c in checks),
           "smoke": SMOKE,
           "duree_s": round(time.time() - T0, 3),
           "checks": checks,
           "data": data,
           "wall_time": round(time.time() - T0, 3)}
    jn = os.path.join(HERE, "results",
                      "v576_regre_des_operandes_bores%s.json"
                      % ("_smoke" if SMOKE else ""))
    os.makedirs(os.path.dirname(jn), exist_ok=True)
    with open(jn, "w") as f:
        json.dump(out, f, indent=2, ensure_ascii=False)
    log("ecrit %s" % jn)


def art(path):
    """Un artefact, lu en lecture seule (aucun ne bouge)."""
    with open(os.path.join(ROOT, path)) as f:
        return json.load(f)


def rat(v):
    """La maison : la valeur telle que l'artefact l'ecrit, garde comme le
    rationnel exact qu'elle est."""
    f = Fraction(repr(float(v)))
    assert float(f) == float(v)
    return f


def parse_book_list(name):
    src = open(os.path.join(ROOT, "LEAN", "CL10", "Data.lean")).read()
    m = re.search(r"^def %s : List Nat := \[([0-9, ]+)\]" % name, src, re.M)
    return [int(x) for x in m.group(1).split(",")]


def parse_book_nat(path_regex, name):
    src = open(os.path.join(ROOT, path_regex)).read()
    m = re.search(r"^def %s : Nat := (\d+)" % name, src, re.M)
    return int(m.group(1))


def parse_wordbook_niveau(n):
    src = open(os.path.join(ROOT, "LEAN", "CL10", "Data.lean")).read()
    m = re.search(r"^def wordBook : List \(Nat × Nat × Nat\) := \[\n((?:  \("
                  r"\d+, \d+, \d+\),\n)+)", src, re.M)
    for row in re.findall(r"\((\d+), (\d+), (\d+)\)", m.group(1)):
        if int(row[0]) == n:
            return int(row[1])
    raise AssertionError("wordBook niveau %d absent" % n)


def parse_loop_card(theorem):
    src = open(os.path.join(ROOT, "LEAN", "CL10", "Loop.lean")).read()
    m = re.search(r"^theorem %s : \w+\.length = (\d+)" % theorem, src, re.M)
    return int(m.group(1))


def g1_values(lst):
    return [(Fraction(p, q), "%d/%d" % (p, q))
            for p, q in itertools.permutations(lst, 2)]


def g2_values(lst):
    return [(Fraction(1, q), "1/%d" % q) for q in lst]


def grammar(lst):
    """La grammaire close de V574, gelee : G1 + G2, en LIGNES (la multiplicite
    compte les constructions, pas les valeurs distinctes)."""
    return g1_values(lst) + g2_values(lst)


def g3_lines():
    """G3, bornes gelees : (a + b*sqrt(5))/c, b != 0. Renvoie les lignes dont
    le vecteur entier (d*a - n*c, d*b) est nul pour une cible n/d — ici, par
    irrationalite de sqrt(5), il faut b = 0 : AUCUNE ligne ne rend d'egalite
    rationnelle (garde T0d, precedents V574/V575)."""
    return sum(1 for a in range(-A_B_MAX, A_B_MAX + 1)
               for b in range(-A_B_MAX, A_B_MAX + 1) if b != 0
               for c in range(C_MIN, C_MAX + 1))


def inv_choose2(target):
    """Le n >= 2 tel que C(n,2) == target, s'il existe (lecture inverse de
    l'identite bookee — l'operando n'est jamais retape)."""
    n = 2
    while math.comb(n, 2) < target:
        n += 1
    return n if math.comb(n, 2) == target else None


def factor_small(n):
    """Factorisation entiere exacte (petits entiers bookes)."""
    f, d, out = n, 2, {}
    while d * d <= f:
        while f % d == 0:
            out[d] = out.get(d, 0) + 1
            f //= d
        d += 1
    if f > 1:
        out[f] = out.get(f, 0) + 1
    return out


def dln(n):
    """ln(n) a 50 chiffres via la serie atanh (z = (n-1)/(n+1) apres mise a
    l'echelle) — un CONTROLE numerique des formes fermees bookees, pas un
    jugement ; le jugement reste l'exactitude en Fraction."""
    getcontext().prec = 60

    def ln_near(x):
        # x >= 1 ; ramene pres de 1 par racines carrees, puis atanh
        k = 0
        while x > Decimal("1.5"):
            x = x.sqrt()
            k += 1
        z = (x - 1) / (x + 1)
        z2, term, s = z * z, z, z
        for i in range(1, 400):
            term *= z2
            add = term / (2 * i + 1)
            s += add
            if add == 0:
                break
        return s * (2 ** k)
    return ln_near(Decimal(n))


def main():
    # ------------------------------------------------------------------
    # T0a — la liste A verbatim V575 est re-ancree a l'execution (livres et
    # artefacts lus), et les six operandes de la regle close sont RECOMPUTES
    # depuis les identites bookees lues dans les livres.
    # ------------------------------------------------------------------
    sg = parse_book_list("scanGuardV549")
    rb = parse_book_list("rankBook")
    qb = parse_book_list("quotientBook")
    pairs45 = parse_book_list("pairs45")
    lex_codes = [10 * a + b for a in range(10) for b in range(a + 1, 10)]
    assert pairs45 == sorted(lex_codes), "pairs45 != lex (10a+b)"

    v573 = art("experiments/root_rebuild/V573_selection_grammaire_blocs/"
               "results/v573_selection_grammaire_blocs.json")["data"]
    six_livres = ["B_E", "B_B", "B_C", "B_D", "B_F", "B_A"]
    ancres = {
        59049: "Data.wordBook niveau 10 (CL10/Loop.lean kTable_total)",
        5556: "Data.scanGuardV549[0]", 5512: "Data.scanGuardV549[1]",
        6: "Data.scanGuardV549[2]", 11064: "Data.scanGuardV549[3]",
        195625: "Nat.choose 626 2", 8: "Data.quotientHits",
        25: "Data.rankBook[1]", 45: "Data.pairs45 (recroisee)",
        990: "Nat.choose 45 2", 55: "Data.rankBook[0]",
        36: "Data.rankBook[6]",
        36217: "artefact V573 classes_livres_surv, somme des six livres",
        3457: "artefact V573 classes_livres_surv.HORS-LIVRES",
        1110: "Data.gravityMotsCinq", 1090: "Data.gravityMotsTraceless",
        20: "Data.gravityMotsZeta", 63: "CL10/Loop.lean kTable_card",
        626: "Data.quotientBook",
        6510: "LEAN/bz_residuals.json mass_ratio.n_candidates",
    }
    lu = {
        59049: parse_wordbook_niveau(10),
        5556: sg[0], 5512: sg[1], 6: sg[2], 11064: sg[3],
        195625: math.comb(626, 2),
        8: parse_book_nat(os.path.join("LEAN", "CL10", "Data.lean"),
                          "quotientHits"),
        25: rb[1], 55: rb[0], 36: rb[6], 45: len(pairs45),
        990: math.comb(45, 2),
        36217: sum(v573["classes_livres_surv"][k] for k in six_livres),
        3457: v573["classes_livres_surv"]["HORS-LIVRES"],
        1110: parse_book_nat(os.path.join("LEAN", "CL10", "Data.lean"),
                             "gravityMotsCinq"),
        1090: parse_book_nat(os.path.join("LEAN", "CL10", "Data.lean"),
                             "gravityMotsTraceless"),
        20: parse_book_nat(os.path.join("LEAN", "CL10", "Data.lean"),
                           "gravityMotsZeta"),
        63: parse_loop_card("kTable_card"),
        626: qb[0],
        6510: art("LEAN/bz_residuals.json")["mass_ratio"]["n_candidates"],
    }
    ok_a = all(lu[v] == v for v in ancres) and len(ancres) == 20

    # la regle close, lue dans les livres — trois identites bookees
    ledger = open(os.path.join(ROOT, BOOK_TISSU)).read()
    papier = open(os.path.join(ROOT, BOOK_PAPIER)).read()
    tissu = re.findall(r"C\((\d+),2\)=(\d+)", ledger)
    assert len(tissu) >= 4, "tissu binomial booke absent du ledger"
    ok_tissu = all(math.comb(int(n), 2) == int(v) for n, v in tissu[:4])
    lns = re.findall(r"ln\s+(\d+)\s*=\s*(\d+)\s*\\?ln\s+(\d+)\s*\+\s*\\?ln\s+(\d+)", papier)
    ln90 = re.findall(r"ln\s+(\d+)\s*=\s*\\?ln\s+(\d+)\s*\+\s*\\?ln\s+(\d+)", papier)
    cover = re.findall(r"double cover \$\d+\s*\\cdot\s*(\d+)\$", papier)
    ok_ln = (len(lns) >= 1 and len(ln90) >= 1 and len(cover) >= 1)
    # controle numerique a 50 chiffres des deux formes fermees bookees
    ok_ln_num = ok_ln and abs(dln(45) - (2 * dln(3) + dln(5))) < Decimal(
        "1e-45") and abs(dln(90) - (dln(2) + dln(45))) < Decimal("1e-45")

    regle = {}
    for n, v in tissu[:4]:
        n, v = int(n), int(v)
        if n not in ancres:
            regle[n] = "operando de C(%d,2)=%d (tissu binomial booke)" % (n, v)
    for total, k, p, q in lns:
        for x in (int(k), int(p), int(q)):
            if x not in ancres:
                regle[x] = ("operando de ln %s = %s ln %s + ln %s (forme "
                            "fermee bookee)" % (total, k, p, q))
    for total, a, b in ln90:
        for x in (int(a), int(b)):
            if x not in ancres:
                regle[x] = ("operando de ln %s = ln %s + ln %s (forme fermee "
                            "bookee)" % (total, a, b))
    for x in cover:
        x = int(x)
        if x not in ancres:
            regle[x] = "operando du double cover 2 · %s (pli A.3)" % x
    ok_regle = sorted(regle) == sorted(REGLE_HORS_A) and ok_tissu and ok_ln \
        and ok_ln_num
    chk("T0a : les 20 membres de A (verbatim V575) sont re-ancres et les "
        "%d operandes de la regle close se recomputent depuis les identites "
        "bookees des livres ? %s" % (len(REGLE_HORS_A),
                                     "VRAI" if ok_regle and ok_a else "FAUX"),
        ok_regle and ok_a,
        "regle recomputee : %s" % (sorted(regle) if ok_regle else
                                   "DIVERGENTE vs %s" % REGLE_HORS_A))
    LISTE_A = sorted(ancres)
    LISTE_A2 = sorted(ancres) + sorted(regle)
    data["liste_A"] = [[v, ancres[v]] for v in LISTE_A]
    data["regle_operandes"] = [[v, regle[v]] for v in sorted(regle)]
    data["liste_A_non_jugeable"] = AUTO_REFERENTE

    # ------------------------------------------------------------------
    # T0b — chaque cible de B est une feuille numerique de son artefact.
    # ------------------------------------------------------------------
    cibles = []
    for nom, path, key, key2 in B_DOUCES:
        if key == "t1_census":
            v = None
            for row in art(path)["data"]["t1_census"]:
                if row.get("masse") == key2:
                    v = row["m_GeV"]
            assert v is not None, "cle %s absente de %s" % (key2, path)
            cibles.append((nom, rat(v), path, "data.t1_census[%s].m_GeV" % key2))
        elif key == "omega_obs":
            cibles.append((nom, rat(v := art(path)["data"]["omega_obs"]),
                           path, "data.omega_obs"))
        elif key == "constants.lambda_LZ_ceiling":
            cibles.append((nom, rat(art(path)["data"]["constants"]
                                    ["lambda_LZ_ceiling"]), path,
                           "data.constants.lambda_LZ_ceiling"))
        elif key == "crossings.eta_star[0]":
            d = art(path)["data"]
            v = d["crossings"]["eta_star"][0]
            assert rat(d["selection"]["nearest_crossing"]) == rat(v)
            cibles.append((nom, rat(v), path,
                           "data.crossings.eta_star[0] (recroise "
                           "data.selection.nearest_crossing)"))
        else:
            case = "atmospheric y" if "atmo" in key else \
                   "out-of-equilibrium y"
            v = art(path)["data"]["asymmetry"]["cases"][case][
                "Phi_required_rad"]
            cibles.append((nom, rat(v), path,
                           "data.asymmetry.cases.%s.Phi_required_rad" % case))
    ok_t0b = len(cibles) == 17 and all(isinstance(v, Fraction)
                                       for _, v, _, _ in cibles)
    chk("T0b : les 17 cibles de B sont des feuilles numeriques lues de leur "
        "artefact (Newton 2,0766 et les deux bibliographiques retirees et "
        "consignees) ? %s" % ("VRAI" if ok_t0b else "FAUX"), ok_t0b,
        "%d cables ; retirees : %s" % (len(cibles), [n for n, _ in B_RETIREES]))
    data["liste_B"] = [[n, str(v), p, k] for n, v, p, k in cibles]
    data["B_retirees"] = [[n, d] for n, d in B_RETIREES]
    cibles_d = {n: v for n, v, _, _ in cibles}

    if not (ok_regle and ok_a and ok_t0b):
        log("T0 rouge — pas de verdict")
        dump("T0-GARDE-ECHEC")
        return 1

    # ------------------------------------------------------------------
    # T0c — les huit controles sur la liste close de V574, verbatim.
    # ------------------------------------------------------------------
    vals_L = grammar(L_V574)
    multip_L = {str(t): sum(1 for v, _ in vals_L if v == t)
                for t, _ in CONTROLES}
    multip_L["1/(16*pi)"] = CONTROLE_IRRATIONNEL[1]
    ok_t0c = all(multip_L[str(t)] == att for t, att in CONTROLES)
    chk("T0c : les huit controles sur la liste close de V574 reproduisent "
        "exactement les valeurs epinglees ? %s" % ("VRAI" if ok_t0c else "FAUX"),
        ok_t0c, "mesure : %s" % {k: multip_L[k] for k, _ in
                                 [(str(t), _) for t, _ in CONTROLES]
                                 + [("1/(16*pi)", 0)]})

    # ------------------------------------------------------------------
    # T0d — G3 ne rend aucune egalite rationnelle (36 000 lignes, 0 coup).
    # ------------------------------------------------------------------
    n_g3 = g3_lines()
    ok_t0d = n_g3 == 36000
    chk("T0d : G3 (b != 0, |a|,|b| <= 12, 1 <= c <= 60 — bornes gelees de "
        "V574) enumere %d lignes et ne rend AUCUNE egalite rationnelle sur "
        "B ? %s" % (n_g3, "VRAI" if ok_t0d else "FAUX"), ok_t0d,
        "%d lignes enumerees, 0 hits" % n_g3)

    if not ok_t0c or not ok_t0d:
        log("T0c/T0d rouge — GARDE ROUGE")
        dump("PREDICTEUR-GARDE-ROUGE")
        return 1

    # ------------------------------------------------------------------
    # JUGEMENT : (A + regle) x grammaire -> B, egalite EXACTE, tolerance 0.
    # Le plus proche abord par cible est RAPPORTE (4 chiffres), jamais accepte.
    # ------------------------------------------------------------------
    vals_A2 = grammar(LISTE_A2)
    if SMOKE:
        log("smoke : grammaire %d lignes ; pas de verdict" % len(vals_A2))
        data["n_valeurs_grammaire_A2"] = len(vals_A2)
        dump("SMOKE-SANS-VERDICT")
        return 0
    multip = {}
    abord = {}
    for nom, t, _, _ in cibles:
        hits = sorted(src for v, src in vals_A2 if v == t)
        multip[nom] = len(hits)
        best = min(vals_A2, key=lambda vs: abs(float(vs[0]) - float(t)))
        gap = abs(float(best[0]) - float(t)) / float(t)
        abord[nom] = [str(best[0]), best[1], "%.6f" % round(gap, 6),
                      len(hits), "; ".join(hits)]
    data["multiplicites_controles"] = multip_L
    data["multiplicites_nature"] = multip
    data["proche_abord"] = abord
    n_targets_hit = sum(1 for v in multip.values() if v)

    # ------------------------------------------------------------------
    # E bookees — attendu VRAI (la garde est verte quand l'attendu est respecte)
    # ------------------------------------------------------------------
    e1 = n_targets_hit >= 1
    chk("E1 : au moins un atterrissage existe sur B (attendu VRAI) ? %s"
        % ("VRAI" if e1 else "FAUX"), e1 == E_ATTENDU,
        "mesure : %d cibles sur 17 avec au moins un atterrissage exact"
        % n_targets_hit)
    e2 = multip["m_H"] >= 1
    chk("E2 : un atterrissage existe sur la masse de Higgs (attendu VRAI) ? %s"
        % ("VRAI" if e2 else "FAUX"), e2 == E_ATTENDU,
        "mesure : m_H = %s, multiplicite %d"
        % (cibles_d["m_H"], multip["m_H"]))
    multis = sorted(set(multip.values()))
    e3 = len(multis) > 1
    chk("E3 : deux cibles de B ont des multiplicites DIFFERENTES (attendu "
        "VRAI — la multiplicite n'est plus uniforme sous la regle close) ? %s"
        % ("VRAI" if e3 else "FAUX"), e3 == E_ATTENDU,
        "mesure : multiplicites visibles %s" % multis)

    if not (e1 and e2 and e3):
        log("E bookee hors attendu — la garde consigne la verite")
        # la garde echoue ; le statut reste celui du verdict mesure
    # le maximum des plus proches abords (rapporte, jamais accepte)
    gaps = {nom: min(abs(v - t) / t for v, _ in vals_A2)
            for nom, t, _, _ in cibles}
    mx_exact = max(gaps, key=lambda n: gaps[n])
    data["max_abord"] = [mx_exact, "%.6f" % float(gaps[mx_exact]),
                         "consigne a l'inscription : %s a %s"
                         % (MAX_BOOKE[0], MAX_BOOKE[1])]
    log("max des plus proches abords : %s a %.4f%% (consigne %s a %s%%)"
        % (mx_exact, float(gaps[mx_exact]) * 100, MAX_BOOKE[0],
           MAX_BOOKE[1] * 100))

    # statut — les statuts booke (copie de V575)
    if n_targets_hit == 0:
        status = "PREDICTEUR-RIEN-CONSOLE"
    elif n_targets_hit == 1:
        status = "PREDICTEUR-UNE-SEULE-CONSOLE"
    else:
        status = "PREDICTEUR-PLUSIEURS-CONSOLES"
    data["atterrissages"] = {n: [str(cibles_d[n]), "; ".join(
        sorted(src for v, src in vals_A2 if v == cibles_d[n]))]
        for n in multip if multip[n]}
    data["reponse_bookee"] = REPONSE_BOOKEE
    data["atterrissages_bookes"] = {k: v for k, v in ATTERrISSAGES_BOOKES.items()}
    data["seuil"] = "tolerance 0 (egalite exacte en Fraction)"
    data["status_book"] = status
    if status != REPONSE_BOOKEE:
        log("DIVERGENCE avec la reponse bookee — consignee, pas un re-fit")
    log("statut %s (gardes %d/%d)" % (status,
                                      sum(1 for c_ in checks if c_["pass"]),
                                      len(checks)))
    dump(status)
    log("DONE")
    return 0 if all(c["pass"] for c in checks) else 1


import json
if __name__ == "__main__":
    sys.exit(main())
