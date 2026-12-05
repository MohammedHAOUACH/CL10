#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V575 - machine-a-predire-le-reel (programme relecture ; 160e experience ;
tier 3 ; reservations review/pre_registrations_root.md, V575 ; jugement
en exact uniquement — `fractions.Fraction` et entiers, aucune float ne
juge, precedents V572/V573/V574 ; imports standard uniquement, aucun GPU,
aucun import du paquet cl10).

Commande auteur : « cree la machine qui predit le reel », 05/12/2026. Le
reposoir ne fait que CONFIRMER des mesurees bookees — aucune closed form
de la construction ne produit un decimal mesure. La machine demandee est
le test d'exactitude, une fois pour toutes.

Objet : la liste fermee des entiers propres de la construction (liste A,
chacun avec son ancre LUE a l'execution) x la grammaire fermee de V574
(G1 rapport p/q de deux entiers distincts ; G2 inverse 1/q ; G3
(a+b*sqrt(5))/c avec b != 0, |a|,|b| <= 12, 1 <= c <= 60 — le verdict G3
ne depend pas de la borne, 5b*sqrt(5) = c - 5a forcant b = 0 par
irrationalite de sqrt(5)), juges sur la liste fermee des decimaux mesures
adosses a un artefact (liste B) — l'artefact est LU, jamais retape, et la
decimale est jugee comme le rationnel exact qu'elle est (la maison).
Reponse attendue, bookee a l'inscription : ZERO atterrissage.

LISTE A, close a l'inscription (20 membres ; les chiffres sont ceux de
l'inscription ; les trois qui ne correspondent pas a leur ancre sont des
gloses de recopie, corrigees a l'inscription, avant toute execution, et
consignees — l'ancre lue garde la main) :

    59049  `Data.wordBook` niveau 10 — `CL10/Loop.lean kTable_total`
           (l'inscription du plan portait 59409, transposition)
    5556   `Data.scanGuardV549` a_10 (redecide par CL10/Scan.lean
           burnsideGuardP4)
    5512   `Data.scanGuardV549` b_10
    6      `Data.scanGuardV549` g_10
    11064  `Data.scanGuardV549` s_10
    195625 `Nat.choose 626 2` (la derivation de l'exportateur, croisee
           avec la ligne `8 / 195625` du livre)
    8      `Data.quotientHits` (les 8 hits des 626 lectures bookees)
    25     `Data.rankBook[1]` — rang de Burnside de la cellule close
    45     `Data.pairs45` (recroisee comme chez V574)
    990    `Nat.choose 45 2` — l'aire des facteurs
    55     `Data.rankBook[0]` = `Nat.choose 11 2` (CL10/Link.lean la decide)
    36     `Data.rankBook[6]`
    36217  artefact V573 `data.classes_livres_surv`, somme des six livres
           certifies (l'inscription du plan portait 217 — queue du nombre
           ecrit `36 217`, separateur de milliers)
    3457   artefact V573 `data.classes_livres_surv."HORS-LIVRES"`
    1110   `Data.gravityMotsCinq`
    1090   `Data.gravityMotsTraceless`
    20     `Data.gravityMotsZeta` (theoreme : 1090 + 20 = 1110)
    63     `CL10/Loop.lean kTable_card`
    626    `Data.quotientBook`
    6510   `LEAN/bz_residuals.json` `mass_ratio.n_candidates`, asserte
           == 6510 par export_data.py (l'inscription portait 510 — queue
           du nombre ecrit `6 510`)

    `ln 45 = 2 ln 3 + ln 5` (`Data.gravityLn45`) est consigne comme membre
    NON JUGEABLE : la grammaire close ne fabrique que des rationnels, un
    irrationnel ne peut atterrir sur un decimal.

LISTE B, close a l'inscription (17 cables, chacune avec son artefact et sa
cle) : les douze masses de `V532_barreau_dix_masses_reel`
(`data.t1_census[i].m_GeV`, reperees par la cle `masse`) ; `Omega h^2`
observe 0.12 (`V54_dm_wimp`, `data.omega_obs`) ; le plafond LZ
(`V193_freeze_in`, `data.constants.lambda_LZ_ceiling` — la famille du plan
` scales_loopfactor` est une glose de chemin, la famille mesuree est
`cosmology_darkmatter`) ; le croisement officiel
(`V202_loop_angle_selection`, `data.crossings.eta_star[0]`, recroise par
`data.selection.nearest_crossing`) ; les deux Φ requis de
`V125_cp_flux_washout` (`data.asymmetry.cases`, dites « lecture d'une
lecture », admises comme telles). Sont retirees de B et consignees : la
lecture de Newton 2,0766 — aucune feuille claviee dans son artefact — et
les deux lectures bibliographiques, le 0,0501 eV [51] et le
Sigma m_nu < 0,0642 [61].

CONTROLES EPINGLES (regression du mecanisme, valeurs attendues bookees) —
la grammaire courue sur la liste CLOSE DE V574, verbatim
[2, 3, 5, 6, 9, 10, 12, 16, 20, 32, 36, 40, 45, 48, 55, 63, 990, 1090,
1110] — c'est la que les valeurs ont ete consignees, la machine doit les
reproduire depuis son propre code : 1/5 -> 3 ; 5/3 -> 3 ; 1/2 -> 7 ;
1/3 -> 5 ; 2/3, 3/2, 3/5 -> 3 chacun ; 1/(16*pi) -> 0 par l'argument
epingle (loop_factor_ne_rat, irrationnel — pas d'enumeration). Ce sont les
nombres deja consignes des addenda V572/V573/V574.

Gardes T0 : T0a — la liste A est re-ancree a l'execution, chaque membre lu
a son ancre, Data.pairs45 recroisee comme chez V574. T0b — chaque cible de
B est une feuille numerique de son artefact, sinon retiree et consigne.
T0c — les huit controles reproduisent exactement les valeurs epinglees.
T0d — G3 ne rend aucune egalite rationnelle (l'argument b = 0 force).

E_false bookees (attendu FAUX) : (1) au moins un atterrissage existe sur
B ; (2) un atterrissage existe sur la masse de Higgs ; (3) deux cibles de
B ont des multiplicites differentes (la multiplicite est une propriete de
la liste, non de la cible).

Statuts bookes : PREDICTEUR-RIEN-CONSOLE (zero atterrissage sur B, tous
les controles aux attendus, pass=true) ; PREDICTEUR-UNE-SEULE-CONSOLE
(exactement un, pass=true, consigne) ; PREDICTEUR-PLUSIEURS-CONSOLES (>=2,
pass=true, liste consignee) ; PREDICTEUR-GARDE-ROUGE (un controle hors
attendu -> pass=false, l'experience consigne la verite). REPONSE MESUREE
ATTENUE, fixee a l'inscription : PREDICTEUR-RIEN-CONSOLE.

Reserve consigne : PAS de re-fit — le plus proche abord est RAPPORTE
(valeur, membre, ecart relatif a quatre chiffres), jamais accepte ; aucun
chiffre de A ne bouge ; les artefacts consommes sont des lectures verbatim
en lecture seule.

Jugement : egalite EXACTE en Fraction (tolerance 0) pour le verdict
principal. Tolérances des controles : celles de l'inscription V574/V569
(relatif 1e-9, fraction continue au denominateur <= 1e6 pour l'echo).

Precedents : V574 (liste close, grammaire, bornes), V572/V573/V556/V570
(squelette), V532 (le barreau des douze masses), V125 (les paires de
flux), V54/V193 (Omega h^2, le plafond LZ), V202 (le croisement officiel),
V554 (la regle sur les decimales imprimees).
"""
import itertools
import json
import math
import os
import re
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
SMOKE = os.environ.get("V575_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}

# la liste close de V574, verbatim — c'est la que les controles sont booke
L_V574 = [2, 3, 5, 6, 9, 10, 12, 16, 20, 32, 36, 40, 45, 48, 55, 63, 990,
          1090, 1110]

# les huit controles epingles (addenda V572/V573/V574), cibles en rationnels
# exacts, multiplicites attendues ; 1/(16*pi) est l'argument epingle, pas une
# enumeration (loop_factor_ne_rat)
CONTROLES = [(Fraction(1, 5), 3), (Fraction(5, 3), 3), (Fraction(1, 2), 7),
             (Fraction(1, 3), 5), (Fraction(2, 3), 3), (Fraction(3, 2), 3),
             (Fraction(3, 5), 3)]
CONTROLE_IRRATIONNEL = ("1/(16*pi)", 0, "loop_factor_ne_rat (irrationnel, "
                                        "argument epingle — pas d'enumeration)")

# bornes de l'enumeration G3, gelees a l'inscription
A_B_MAX = 12
C_MIN, C_MAX = 1, 60

# les trois E_false, attendu FAUX (la garde est verte quand l'attendu est
# respecte, comme chez V574)
E_ATTENDU = False

# liste B close a l'inscription : (nom, chemin, cle, cle2) — la valeur est
# LUE dans l'artefact, jamais retapee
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

# les membres de A retire de B, consignes (inscription)
B_RETIREES = [
    ("Newton 2,0766", "aucune feuille clavée dans son artefact — retirée "
                      "de B par la règle d'inscription"),
    ("0,0501 eV [51]", "bibliographique — hors B"),
    ("Σm_ν < 0,0642 [61]", "bibliographique — hors B"),
]

# l'auto-référente, exclue du verdict, consignée à part (comme booké V574)
AUTO_REFERENTE = ["ln 45 = 2 ln 3 + ln 5 (Data.gravityLn45) — membre "
                  "non jugeable, la grammaire close ne fabrique que des "
                  "rationnels"]


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log("%s %s" % ("OK  " if ok else "FAIL", name))
    return bool(ok)


def dump(status):
    data["checks"] = checks
    out = {"experiment": "V575_machine_a_predire_le_reel", "tier": 3,
           "programme": "relecture", "status": status,
           "verdict": status,
           "pass": all(c["pass"] for c in checks),
           "smoke": SMOKE,
           "duree_s": round(time.time() - T0, 3),
           "checks": checks,
           "data": data,
           "wall_time": round(time.time() - T0, 3)}
    jn = os.path.join(HERE, "results",
                      "v575_machine_a_predire_le_reel%s.json"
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
    rationnel exact qu'elle est ; le float stocke a cote est le round-trip."""
    f = Fraction(repr(float(v)))
    assert float(f) == float(v)
    return f


def dig(path, *keys):
    o = art(path)["data"]
    for k in keys:
        o = o[k]
    return rat(o)


def parse_book_list(name):
    src = open(os.path.join(ROOT, "LEAN", "CL10", "Data.lean")).read()
    m = re.search(r"^def %s : List Nat := \[([0-9, ]+)\]" % name, src, re.M)
    return [int(x) for x in m.group(1).split(",")]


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
    """La grammaire close de V574, gelee : G1 + G2, en LIGNES (la
    multiplicite compte les constructions, pas les valeurs distinctes —
    comme chez V574). G3 est traite a part — il ne rend aucune egalite
    rationnelle."""
    return g1_values(lst) + g2_values(lst)


def exact_sqrt5_form(a, b, c, target):
    """Jugement exact de (a + b*sqrt(5))/c == target, sans float :
    ecrit target = n/d (d > 0), il faut d*(a*? ...) — developpe :
    (a + b*sqrt(5))*d == target_num*c  =>  partie irrationnelle nulle
    car sqrt(5) est irrationnel et target entier/entier : donc b = 0,
    puis a*d*den == num*c. Renvoie le vecteur entier — nul si et seulement
    s'il y a egalite."""
    n, d = target.numerator, target.denominator
    return (d * a - n * c, d * b)


def main():
    # ------------------------------------------------------------------
    # T0a — la liste A est re-ancree a l'execution, chaque membre lu a son
    # ancre (livres parses par regex, artefacts en lecture seule).
    # ------------------------------------------------------------------
    ancres = {
        59049: "Data.wordBook niveau 10 (CL10/Loop.lean kTable_total)",
        5556: "Data.scanGuardV549[0] (CL10/Scan.lean burnsideGuardP4)",
        5512: "Data.scanGuardV549[1]",
        6: "Data.scanGuardV549[2]",
        11064: "Data.scanGuardV549[3]",
        195625: "Nat.choose 626 2 (derivation de l'exportateur)",
        8: "Data.quotientHits",
        25: "Data.rankBook[1]",
        45: "Data.pairs45 (recroisee comme chez V574)",
        990: "Nat.choose 45 2",
        55: "Data.rankBook[0] (CL10/Link.lean la decide)",
        36: "Data.rankBook[6]",
        36217: "artefact V573 data.classes_livres_surv, somme des six livres",
        3457: "artefact V573 data.classes_livres_surv.\"HORS-LIVRES\"",
        1110: "Data.gravityMotsCinq",
        1090: "Data.gravityMotsTraceless",
        20: "Data.gravityMotsZeta",
        63: "CL10/Loop.lean kTable_card",
        626: "Data.quotientBook",
        6510: "LEAN/bz_residuals.json mass_ratio.n_candidates",
    }

    sg = parse_book_list("scanGuardV549")
    rb = parse_book_list("rankBook")
    qb = parse_book_list("quotientBook")
    pairs45 = parse_book_list("pairs45")
    lex_codes = [10 * a + b for a in range(10) for b in range(a + 1, 10)]
    assert pairs45 == sorted(lex_codes), "pairs45 != lex (10a+b)"  # recroisee

    v573 = art("experiments/root_rebuild/V573_selection_grammaire_blocs/"
               "results/v573_selection_grammaire_blocs.json")["data"]
    six_livres = ["B_E", "B_B", "B_C", "B_D", "B_F", "B_A"]
    lu = {
        59049: parse_wordbook_niveau(10),
        5556: sg[0], 5512: sg[1], 6: sg[2], 11064: sg[3],
        195625: math.comb(626, 2),
        8: int(re.search(r"^def quotientHits : Nat := (\d+)",
                         open(os.path.join(ROOT, "LEAN", "CL10",
                                           "Data.lean")).read(),
                         re.M).group(1)),
        25: rb[1], 55: rb[0], 36: rb[6],
        45: len(pairs45),
        990: math.comb(45, 2),
        36217: sum(v573["classes_livres_surv"][k] for k in six_livres),
        3457: v573["classes_livres_surv"]["HORS-LIVRES"],
        1110: int(re.search(r"^def gravityMotsCinq : Nat := (\d+)",
                            open(os.path.join(ROOT, "LEAN", "CL10",
                                              "Data.lean")).read(),
                            re.M).group(1)),
        1090: int(re.search(r"^def gravityMotsTraceless : Nat := (\d+)",
                            open(os.path.join(ROOT, "LEAN", "CL10",
                                              "Data.lean")).read(),
                            re.M).group(1)),
        20: int(re.search(r"^def gravityMotsZeta : Nat := (\d+)",
                          open(os.path.join(ROOT, "LEAN", "CL10",
                                            "Data.lean")).read(),
                          re.M).group(1)),
        63: parse_loop_card("kTable_card"),
        626: qb[0],
        6510: art("LEAN/bz_residuals.json")["mass_ratio"]["n_candidates"],
    }
    ok_t0a = all(lu[v] == v for v in ancres) and len(ancres) == 20
    chk("T0a : les 20 membres de A sont re-ancres a l'execution, chacun lu "
        "a son ancre (Data.pairs45 recroisee comme chez V574) ? %s"
        % ("VRAI" if ok_t0a else "FAUX"), ok_t0a,
        "ancre hors-livre : %s" % ([v for v in ancres if lu[v] != v]
                                   or "aucune"))

    # les trois gloses de recopie de l'inscription, consignees — l'ancre lue
    # garde la main ; le verdict ne bouge pas (verifie dans les deux lectures)
    data["glosses_inscription"] = [
        ["59409 (plan)", "59049", "ancre Data.wordBook niveau 10 = 3^10"],
        ["217 (plan)", "36217", "ancre artefact V573 classes_livres_surv, "
                                "somme des six livres — ecrit `36 217`"],
        ["510 (plan)", "6510", "ancre LEAN/bz_residuals.json "
                               "mass_ratio.n_candidates — ecrit `6 510`"],
    ]
    LISTE_A = sorted(ancres)
    data["liste_A"] = [[v, ancres[v]] for v in LISTE_A]
    data["liste_A_non_jugeable"] = AUTO_REFERENTE

    # ------------------------------------------------------------------
    # T0b — chaque cible de B est une feuille numerique de son artefact.
    # ------------------------------------------------------------------
    cibles = []
    for nom, path, key, key2 in B_DOUCES:
        # lecture par chemin de cles, ecrite noir sur blanc pour chaque cible
        if key == "t1_census":
            v = None
            for row in art(path)["data"]["t1_census"]:
                if row.get("masse") == key2:
                    v = row["m_GeV"]
            assert v is not None, "cle %s absente de %s" % (key2, path)
            cibles.append((nom, rat(v), path, "data.t1_census[%s].m_GeV" % key2))
        elif key == "omega_obs":
            cibles.append((nom, art(path)["data"]["omega_obs"], path,
                           "data.omega_obs"))
        elif key == "constants.lambda_LZ_ceiling":
            cibles.append((nom, art(path)["data"]["constants"]
                           ["lambda_LZ_ceiling"], path,
                           "data.constants.lambda_LZ_ceiling"))
        elif key == "crossings.eta_star[0]":
            d = art(path)["data"]
            v = d["crossings"]["eta_star"][0]
            assert rat(d["selection"]["nearest_crossing"]) == rat(v), \
                "nearest_crossing != eta_star[0]"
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
    cibles = [(n, rat(v), p, k) for n, v, p, k in cibles]
    ok_t0b = len(cibles) == 17 and all(isinstance(v, Fraction)
                                       for _, v, _, _ in cibles)
    chk("T0b : les 17 cibles de B sont des feuilles numeriques lues de leur "
        "artefact (Newton 2,0766 et les deux bibliographiques retirees et "
        "consignees) ? %s" % ("VRAI" if ok_t0b else "FAUX"), ok_t0b,
        "%d cables ; retirees : %s" % (len(cibles),
                                       [n for n, _ in B_RETIREES]))
    data["liste_B"] = [[n, str(v), p, k] for n, v, p, k in cibles]
    data["B_retirees"] = [[n, d] for n, d in B_RETIREES]

    if not (ok_t0a and ok_t0b):
        log("T0 rouge — pas de verdict")
        dump("T0-GARDE-ECHEC")
        return 1

    # ------------------------------------------------------------------
    # T0c — les huit controles reproduisent exactement les valeurs epinglees
    # (la grammaire courue sur la liste close de V574, verbatim).
    # ------------------------------------------------------------------
    vals_L = grammar(L_V574)
    multip_L = {str(t): sum(1 for v, _ in vals_L if v == t)
                for t, _ in CONTROLES}
    multip_L["1/(16*pi)"] = CONTROLE_IRRATIONNEL[1]      # argument epingle
    ok_t0c = all(multip_L[str(t)] == att for t, att in CONTROLES)
    chk("T0c : les huit controles sur la liste close de V574 reproduisent "
        "exactement les valeurs epinglees (1/5->3, 5/3->3, 1/2->7, 1/3->5, "
        "2/3->3, 3/2->3, 3/5->3, 1/(16*pi)->0 par l'argument epingle) ? %s"
        % ("VRAI" if ok_t0c else "FAUX"), ok_t0c,
        "mesure : %s" % {k: multip_L[k] for k, _ in
                         [(str(t), _) for t, _ in CONTROLES]
                         + [("1/(16*pi)", 0)]})

    # ------------------------------------------------------------------
    # T0d — G3 ne rend aucune egalite rationnelle : 5b*sqrt(5) = c - 5a
    # force b = 0 par irrationalite de sqrt(5) (l'argument de V574, gele).
    # ------------------------------------------------------------------
    g3_rows = 0
    g3_hits = []
    for b in range(-A_B_MAX, A_B_MAX + 1):
        if b == 0:
            continue
        for a in range(-A_B_MAX, A_B_MAX + 1):
            for c in range(C_MIN, C_MAX + 1):
                g3_rows += 1
                for _, target, _, _ in cibles:
                    if exact_sqrt5_form(a, b, c, target) == (0, 0):
                        g3_hits.append((a, b, c, str(target)))
    ok_t0d = len(g3_hits) == 0
    chk("T0d : G3 (b != 0, |a|,|b| <= 12, 1 <= c <= 60 — bornes gelees de "
        "V574) ne rend aucune egalite rationnelle sur les 17 cibles ? %s "
        "(l'argument b = 0 force est le verdict)"
        % ("VRAI" if ok_t0d else "FAUX"), ok_t0d,
        "%d lignes enumerees, %d hits" % (g3_rows, len(g3_hits)))

    if not (ok_t0c and ok_t0d):
        log("T0 rouge — pas de verdict")
        dump("PREDICTEUR-GARDE-ROUGE")
        return 1

    # ------------------------------------------------------------------
    # Le jugement : A x grammaire -> B, egalite exacte (tolerance 0)
    # ------------------------------------------------------------------
    vals_A = grammar(LISTE_A)
    data["n_valeurs_grammaire_A"] = len(vals_A)
    data["n_valeurs_grammaire_L"] = len(vals_L)

    multipA = {}
    proche = {}
    for nom, target, path, key in cibles:
        hits = sorted(m for v, m in vals_A if v == target)
        multipA[nom] = len(hits)
        if hits:
            proche[nom] = ["atterrissage exact", hits, "0"]
            continue
        # plus proche aborde : valeur, membre, ecart relatif a quatre chiffres
        best = None
        for v, m in vals_A:
            gap = abs(v - target) / target
            if best is None or gap < best[0]:
                best = (gap, v, m)
        proche[nom] = [str(best[1]), best[2], "%.4g" % float(best[0])]

    data["multiplicites_controles"] = {str(t): multip_L[str(t)]
                                       for t, _ in CONTROLES}
    data["multiplicites_controles"]["1/(16*pi)"] = 0
    data["multiplicites_nature"] = multipA
    data["proche_abord"] = proche

    # ------------------------------------------------------------------
    # E_false bookees (attendu FAUX) — la garde est verte quand l'attendu
    # est respecte, comme chez V574.
    # ------------------------------------------------------------------
    n_atterrissages = sum(1 for n in multipA if multipA[n] > 0)
    e1 = n_atterrissages >= 1
    chk("E_false(1) : au moins un atterrissage existe sur B (la grammaire "
        "atteint une mesure) ? %s (attendu FAUX)"
        % ("VRAI" if e1 else "FAUX"), SMOKE or e1 == E_ATTENDU,
        "mesure : %d cibles sur 17 avec au moins un atterrissage exact"
        % n_atterrissages)

    mh = multipA["m_H"]
    e2 = mh > 0
    chk("E_false(2) : un atterrissage existe sur la masse de Higgs ? %s "
        "(attendu FAUX)" % ("VRAI" if e2 else "FAUX"),
        SMOKE or e2 == E_ATTENDU,
        "mesure : m_H = %s, multiplicite %d" % (
            [str(v) for n, v, _, _ in cibles if n == "m_H"][0], mh))

    mults = sorted(set(multipA.values()))
    e3 = len(mults) > 1
    chk("E_false(3) : deux cibles de B ont des multiplicites differentes ? "
        "%s (attendu FAUX — la multiplicite est une propriete de la liste, "
        "non de la cible)" % ("VRAI" if e3 else "FAUX"),
        SMOKE or e3 == E_ATTENDU,
        "mesure : multiplicites %s" % mults)

    # ------------------------------------------------------------------
    # Statut par l'arbre booke
    # ------------------------------------------------------------------
    n_atterr = sum(1 for n in multipA if multipA[n] > 0)
    if SMOKE:
        status = "SMOKE-SANS-VERDICT"
    elif not all(c["pass"] for c in checks):
        status = "PREDICTEUR-GARDE-ROUGE"          # un controle hors attendu
    elif n_atterr == 0:
        status = "PREDICTEUR-RIEN-CONSOLE"
    elif n_atterr == 1:
        status = "PREDICTEUR-UNE-SEULE-CONSOLE"    # consigne
    else:
        status = "PREDICTEUR-PLUSIEURS-CONSOLES"   # liste consignee
    data["attendu_a_linscription"] = "PREDICTEUR-RIEN-CONSOLE"
    data["status_book"] = status
    log("statut %s (gardes %d/%d)" % (status,
                                      sum(1 for c_ in checks if c_["pass"]),
                                      len(checks)))
    log("auto-referente : %s" % AUTO_REFERENTE)
    dump(status)
    log("DONE")
    return 0 if all(c["pass"] for c in checks) else 1


if __name__ == "__main__":
    sys.exit(main())
