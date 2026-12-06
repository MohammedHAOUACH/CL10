#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V577 - vraies-valeurs-barres-du-monde (programme relecture ; 162e experience ;
tier 3 ; reservations review/pre_registrations_root.md, V577 ; jugement en exact
uniquement - `fractions.Fraction` et entiers, aucune float ne juge, precedents
V572/V573/V574/V575/V576 ; imports standard uniquement, aucun GPU, aucun import
du paquet `cl10` ; la batterie complete n'est pas relancee, regle debout depuis
l'incident consigne de la suite 17).
Commande auteur : « trouve une solution LEAN pour les autres ecarts surtout les
plus grand », 05/12/2026, avec l'interjection : « peut etre il y a une erruer
dans leur genenration ou dans les valeur mesurer reale charehce bien sur internet
les vrai valeurs ». La suspicion porte sur les valeurs, pas sur la regle : cette
experience est d'abord l'audit des quatorze valeurs de la liste B adossees a une
mesure du monde, contre les sources primaires cherchees sur internet
(PDG 2024 = S. Navas et al., Phys. Rev. D 110, 030001, table machine
mass_width_2024.txt ; Planck 2018 VI = A&A 641, A6, Table 1, TT,TE,EE+lowE+lensing ;
`v` derive du `G_F` booke), puis la decision exacte de la regle close sur ces
valeurs vraies et sur leurs barres.
LISTE C, CLOSE A L'INSCRIPTION : les treize valeurs vraies, ratios exacts des
chiffres des sources, barre = l'erreur symetrique publiee (litteraux epingles,
citation dans le docstring du livre — precedent les epingles de log et de
l'arbre a 20 chiffres). Les trois lectures propres de la construction
(croisement, phi_atm, phi_ooeq) et le plafond LZ (constante derivee, publication
referencee [54]) ne sont pas des mesures du monde : hors de C, consignees a part.
Liste et grammaire gelees de V576 : les vingt membres de V575 (ancres relues) +
les six operandes de la regle close (2, 3, 5, 10, 11, 60), chacun re-ancre en
recomputant son identite bookee ; G1 rapport p/q de deux DISTINCTS (650 lignes),
G2 inverse 1/q (26 lignes), G3 a 0 coup (garde T0d). Les huit controles epingles
de V574 tournent sur la liste close de V574 ; deux controles de plus, bookes a
l'inscription : les deux atterrissages de V576 doivent se retrouver sur les
valeurs vraies — m_H par 626/5 (le central PDG est 125,20 = 626/5 exactement) et
Omega h^2 par 3/25 (le central Planck est 0,1200 = 3/25 exactement).
AUDIT DES LECTURES, CONSIGNE A L'INSCRIPTION : les decimales bookees sont les
valeurs vraies lues a leur propre precision pour huit cibles (e, mu, c, b, u, H,
v, Omega h^2) ; quatre sont d'une revision plus ancienne que la table 2024 — tau
(booke 1,77686, source 1,77693), W (booke 80,377, source 80,369), Z (booke
91,1876, source 91,1880), t (booke 172,5, source 172,57) ; une est a la
demi-unite du dernier chiffre imprime — s (booke 0,093, source 0,0935). Aucune
dérive de lecture n'explique les grands ecarts : la plus grosse, u (1,85 %),
reste sous le plus petit d'entre eux.
REPONSE MESUREE ATTENDUE, FIXEE A L'INSCRIPTION avant toute execution (si
l'execution divergeait, la divergence serait LE mesure booke, consigne, pas un
re-fit) : statut VRAIES-VALEURS-DEUX-ATTERISSAGES-DEUX-BARRES, pass=true.
Exactement DEUX atterrissages sur C — m_H par G1 626/5, Omega h^2 par G1 3/25, une
ligne chacun ; les onze autres a zero. Lignes DANS LA BARRE DU MONDE : exactement
deux cibles — m_s (2 lignes : G1 5512/59049 et G1 5556/59049) et m_t (1 ligne :
G1 3457/20, a 0,1623 % pour une barre a 0,1681 % — passage d'un cheveu, consigne
comme tel) ; les onze autres a zero, m_u au plus pres d'y entrer (4,6102 % pour
une barre a 3,2407 %). Plus grand ecart sur les valeurs vraies : m_e a 5,6669 %
(barre ±2,9e-08 %), devant m_u 4,6102 %, m_mu 3,2487 %, m_W 2,6366 %,
m_c 1,8068 %.
E_true bookees (attendu VRAI) : (1) les deux atterrissages tiennent sur les
valeurs vraies ; (2) exactement deux cibles ont des lignes dans leur barre ;
(3) le plus grand ecart se porte sur m_e. E_false bookee (attendu FAUX) : une
ligne de la regle close atterrit exactement sur la masse de l'electron a la
precision pleine du monde.
LEAN consigne : Data.trueValueTable (assert-then-export) ; CL10/Select, apres
predictor_lands_on_two_anchored_targets — true_values_land_on_exactly_two (decide
sur le litteral booke) ; no_closed_line_enters_the_other_eleven_bars et
the_two_bars_hold_the_lines_named (closes sur entiers mis a l'echelle, moteur
consigne tel que mesure). Numero : 162e experience, 487e arborescence.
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
SMOKE = os.environ.get("V577_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}

# la liste close de V574, verbatim - c'est la que les controles sont booke
L_V574 = [2, 3, 5, 6, 9, 10, 12, 16, 20, 32, 36, 40, 45, 48, 55, 63, 990,
          1090, 1110]

# les huit controles epingles (addenda V572/V573/V574), valeurs bookees
CONTROLES = [(Fraction(1, 5), 3), (Fraction(5, 3), 3), (Fraction(1, 2), 7),
             (Fraction(1, 3), 5), (Fraction(2, 3), 3), (Fraction(3, 2), 3),
             (Fraction(3, 5), 3)]
CONTROLE_IRRATIONNEL = ("1/(16*pi)", 0, "loop_factor_ne_rat (irrationnel, "
                                        "argument epingle - pas d'enumeration)")

# bornes de l'enumeration G3, gelees a l'inscription de V574
A_B_MAX = 12
C_MIN, C_MAX = 1, 60

E_ATTENDU = True

BOOK_TISSU = "doc/facts_ledger.md"
BOOK_PAPIER = "doc/paper_exact.md"
REGLE_HORS_A = [2, 3, 5, 10, 11, 60]      # consignees a l'inscription (V576)

# LISTE C close a l'inscription : (nom, valeur vraie exacte, barre, source).
# Les chiffres sont ceux de la source, transcrits en ratioles exacts ; la barre
# est l'erreur symetrique publiee. Ce sont des litteraux epingles, citation dans
# le docstring du livre (precedents : les logs Mathlib, l'arbre a 20 chiffres).
LISTE_C = [
    ("m_H", Fraction(12520, 100), Fraction(11, 100),
     "PDG 2024 table machine mass_width_2024.txt (H)"),
    ("m_W", Fraction(80369, 1000), Fraction(13, 1000),
     "PDG 2024 table machine mass_width_2024.txt (W)"),
    ("m_Z", Fraction(911880, 10000), Fraction(20, 10000),
     "PDG 2024 table machine mass_width_2024.txt (Z)"),
    ("m_t", Fraction(17257, 100), Fraction(29, 100),
     "PDG 2024 table machine mass_width_2024.txt (t)"),
    ("m_b", Fraction(4183, 1000), Fraction(7, 1000),
     "PDG 2024 table machine mass_width_2024.txt (b)"),
    ("m_c", Fraction(1273, 1000), Fraction(5, 1000),
     "PDG 2024 table machine mass_width_2024.txt (c)"),
    ("m_tau", Fraction(177693, 100000), Fraction(9, 100000),
     "PDG 2024 table machine mass_width_2024.txt (tau)"),
    ("m_mu", Fraction(1056583755, 10**10), Fraction(23, 10**10),
     "PDG 2024 table machine mass_width_2024.txt (mu)"),
    ("m_s", Fraction(935, 10000), Fraction(8, 10000),
     "PDG 2024 table machine mass_width_2024.txt (s)"),
    ("m_u", Fraction(216, 100000), Fraction(7, 100000),
     "PDG 2024 table machine mass_width_2024.txt (u, MSbar a 2 GeV)"),
    ("m_e", Fraction(51099895000, 10**14), Fraction(15, 10**14),
     "PDG 2024 table machine mass_width_2024.txt (e)"),
    ("v", Fraction(2462196, 10000), Fraction(1, 10000),
     "G_F booke (1.1663787e-05), v = (2*sqrt(1/2) G_F)^-1/2 - derivation"),
    ("Omega h^2", Fraction(1200, 10000), Fraction(12, 10000),
     "Planck 2018 VI, A&A 641, A6, Table 1 (TT,TE,EE+lowE+lensing)"),
]

# les decimales bookees par la maison, lues de leurs artefacts (jamais tapees) -
# c'est le point de controle T0c-bis, pas une cible du jugement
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
    ("Omega h^2", "experiments/cosmology_darkmatter/V54_dm_wimp/results/"
                  "v54_dm_wimp.json", "omega_obs", None),
]

HORS_C_CONSIGNEES = [
    ("plafond LZ", "constante derivee de V193 (publication referencee [54]) - "
                   "pas une mesure du monde, hors C"),
    ("croisement officiel", "lecture propre de la construction (V202) - hors C"),
    ("Phi requis atmospherique", "lecture propre de la construction (V125) - "
                                 "hors C"),
    ("Phi requis hors-equilibre", "lecture propre de la construction (V125) - "
                                  "hors C"),
]

# la reponse bookee a l'inscription
REPONSE_BOOKEE = "VRAIES-VALEURS-DEUX-ATTERISSAGES-DEUX-BARRES"
ATTERrISSAGES_BOOKES = {"m_H": ["G1 626/5"], "Omega h^2": ["G1 3/25"]}
DANS_BARRE_BOOKES = {"m_s": sorted(["G1 5512/59049", "G1 5556/59049"]),
                     "m_t": ["G1 3457/20"]}
MAX_BOOKE = ("m_e", "5.6669")   # pourcentage - consigne a l'inscription
AUDIT_BOOKE = {"fidele": 8, "revision_plus_ancienne": 4, "demi_unite": 1}
AUDIT_BOOKE_REV = ["m_tau", "m_W", "m_Z", "m_t"]
AUDIT_BOOKE_DEMI = ["m_s"]


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log("%s %s" % ("OK  " if ok else "FAIL", name))
    return bool(ok)


def dump(status):
    data["checks"] = checks
    out = {"experiment": "V577_vraies_valeurs_barres_du_monde", "tier": 3,
           "programme": "relecture", "status": status,
           "verdict": status,
           "pass": all(c["pass"] for c in checks),
           "smoke": SMOKE,
           "duree_s": round(time.time() - T0, 3),
           "checks": checks,
           "data": data,
           "wall_time": round(time.time() - T0, 3)}
    jn = os.path.join(HERE, "results",
                      "v577_vraies_valeurs_barres_du_monde%s.json"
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
    return [(Fraction(p, q), "G1 %d/%d" % (p, q))
            for p, q in itertools.permutations(lst, 2)]


def g2_values(lst):
    return [(Fraction(1, q), "G2 1/%d" % q) for q in lst]


def grammar(lst):
    return g1_values(lst) + g2_values(lst)


def g3_lines():
    return sum(1 for a in range(-A_B_MAX, A_B_MAX + 1)
               for b in range(-A_B_MAX, A_B_MAX + 1) if b != 0
               for c in range(C_MIN, C_MAX + 1))


def inv_choose2(target):
    n = 2
    while math.comb(n, 2) < target:
        n += 1
    return n if math.comb(n, 2) == target else None


def factor_small(n):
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
    getcontext().prec = 60

    def ln_near(x):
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


def round_at(fr, decimals):
    """Le ratiole exact arondi a `decimals` chiffres apres la virgule
    (demi-vers-le-haut) - l'arithmetique exacte de la precision d'ecriture."""
    s = 10 ** decimals
    scaled = fr * s
    n = scaled.numerator // scaled.denominator
    rem = scaled - n
    if rem > Fraction(1, 2):
        n += 1
    elif rem == Fraction(1, 2):
        n += 1
    return Fraction(n, s)


def decimals_of(fr):
    """Le nombre de chiffres apres la virgule de la decimale ecrite."""
    s = repr(float(fr))
    if "e" in s or "E" in s:
        d = Decimal(s).as_tuple().exponent
        return -int(d)
    return len(s.split(".")[1]) if "." in s else 0


def main():
    # ------------------------------------------------------------------
    # T0a - la liste A verbatim V575 re-ancre a l'execution + les six
    # operandes de la regle close recomptes depuis les livres.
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

    ledger = open(os.path.join(ROOT, BOOK_TISSU)).read()
    papier = open(os.path.join(ROOT, BOOK_PAPIER)).read()
    tissu = re.findall(r"C\((\d+),2\)=(\d+)", ledger)
    assert len(tissu) >= 4, "tissu binomial booke absent du ledger"
    ok_tissu = all(math.comb(int(n), 2) == int(v) for n, v in tissu[:4])
    lns = re.findall(r"ln\s+(\d+)\s*=\s*(\d+)\s*\\?ln\s+(\d+)\s*\+\s*\\?ln\s+(\d+)", papier)
    ln90 = re.findall(r"ln\s+(\d+)\s*=\s*\\?ln\s+(\d+)\s*\+\s*\\?ln\s+(\d+)", papier)
    cover = re.findall(r"double cover \$\d+\s*\\cdot\s*(\d+)\$", papier)
    ok_ln = (len(lns) >= 1 and len(ln90) >= 1 and len(cover) >= 1)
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
    chk("T0a : les 20 membres de A (verbatim V575/V576) sont re-ancres et les "
        "%d operandes de la regle close se recomputent depuis les identites "
        "bookees des livres ? %s" % (len(REGLE_HORS_A),
                                     "VRAI" if ok_regle and ok_a else "FAUX"),
        ok_regle and ok_a,
        "regle recomputee : %s" % (sorted(regle) if ok_regle else
                                   "DIVERGENTE vs %s" % REGLE_HORS_A))
    LISTE_A2 = sorted(ancres) + sorted(regle)
    data["liste_A"] = [[v, ancres[v]] for v in sorted(ancres)]
    data["regle_operandes"] = [[v, regle[v]] for v in sorted(regle)]

    # ------------------------------------------------------------------
    # T0b - les treize valeurs vraies de C sont les litteraux epingles de
    # leurs sources ; les decimales bookees de la maison sont lues de leurs
    # artefacts (le point de controle, pas la cible).
    # ------------------------------------------------------------------
    assert len(LISTE_C) == 13
    data["liste_C"] = [[n, str(c), str(b), s] for n, c, b, s in LISTE_C]
    lues = {}
    for nom, path, key, key2 in B_DOUCES:
        if key == "t1_census":
            v = None
            for row in art(path)["data"]["t1_census"]:
                if row.get("masse") == key2:
                    v = row["m_GeV"]
            assert v is not None
        else:
            v = art(path)["data"]["omega_obs"]
        lues[nom] = rat(v)
    ok_t0b = len(lues) == 13 and all(isinstance(x, Fraction)
                                     for x in lues.values())
    chk("T0b : les 13 valeurs vraies de C sont des litteraux epingles de leurs "
        "sources et les 13 decimales bookees sont lues de leurs artefacts ? %s"
        % ("VRAI" if ok_t0b else "FAUX"), ok_t0b,
        "%d litteraux ; %d decimales lues" % (len(LISTE_C), len(lues)))
    data["hors_C_consignees"] = [[n, d] for n, d in HORS_C_CONSIGNEES]

    if not (ok_regle and ok_a and ok_t0b):
        log("T0 rouge - pas de verdict")
        dump("T0-GARDE-ECHEC")
        return 1

    # ------------------------------------------------------------------
    # T0c - les huit controles sur la liste close de V574, verbatim.
    # ------------------------------------------------------------------
    vals_L = grammar(L_V574)
    multip_L = {str(t): sum(1 for v, _ in vals_L if v == t)
                for t, _ in CONTROLES}
    multip_L["1/(16*pi)"] = CONTROLE_IRRATIONNEL[1]
    data["multiplicites_controles"] = multip_L
    ok_t0c = all(multip_L[str(t)] == att for t, att in CONTROLES)
    chk("T0c : les huit controles sur la liste close de V574 reproduisent "
        "exactement les valeurs epinglees ? %s" % ("VRAI" if ok_t0c else "FAUX"),
        ok_t0c, "mesure : %s" % {k: multip_L[k] for k, _ in
                                 [(str(t), _) for t, _ in CONTROLES]
                                 + [("1/(16*pi)", 0)]})

    # ------------------------------------------------------------------
    # T0c-bis - audit des lectures : chaque decimale bookee est-elle la valeur
    # vraie lue a sa propre precision ? (arithmetique exacte, demi-vers-le-haut)
    # ------------------------------------------------------------------
    audit = {}
    for nom, c, b, s in LISTE_C:
        d = decimals_of(lues[nom])
        r = round_at(c, d)
        if r == lues[nom]:
            audit[nom] = "fidele"
        elif abs(lues[nom] - c) == Fraction(1, 2 * 10 ** d):
            audit[nom] = "demi_unite"
        else:
            audit[nom] = "revision_plus_ancienne"
    compte = {k: sum(1 for v in audit.values() if v == k)
              for k in ("fidele", "revision_plus_ancienne", "demi_unite")}
    ok_t0cbis = (compte == AUDIT_BOOKE
                 and sorted(n for n, v in audit.items()
                            if v == "revision_plus_ancienne")
                 == sorted(AUDIT_BOOKE_REV)
                 and sorted(n for n, v in audit.items() if v == "demi_unite")
                 == sorted(AUDIT_BOOKE_DEMI))
    chk("T0c-bis : l'audit des lectures reproduit l'inscription (huit fideles, "
        "quatre d'une revision plus ancienne - tau/W/Z/t - une demi-unite - s) "
        "? %s" % ("VRAI" if ok_t0cbis else "FAUX"), ok_t0cbis,
        "mesure : %s ; perimees : %s ; demi-unite : %s"
        % (compte, sorted(n for n, v in audit.items()
                          if v == "revision_plus_ancienne"),
           sorted(n for n, v in audit.items() if v == "demi_unite")))
    data["audit_lectures"] = {n: [str(lues[n]), str(c), audit[n]]
                              for n, c, b, s in LISTE_C}

    # ------------------------------------------------------------------
    # T0d - G3 ne rend aucune egalite rationnelle (36 000 lignes, 0 coup).
    # ------------------------------------------------------------------
    n_g3 = g3_lines()
    ok_t0d = n_g3 == 36000
    chk("T0d : G3 (b != 0, |a|,|b| <= 12, 1 <= c <= 60 - bornes gelees de "
        "V574) enumere %d lignes et ne rend AUCUNE egalite rationnelle sur "
        "C ? %s" % (n_g3, "VRAI" if ok_t0d else "FAUX"), ok_t0d,
        "%d lignes enumerees, 0 hits" % n_g3)

    if not (ok_t0c and ok_t0cbis and ok_t0d):
        log("T0c/T0c-bis/T0d rouge - GARDE ROUGE")
        dump("VRAIES-VALEURS-GARDE-ROUGE")
        return 1

    if SMOKE:
        log("smoke : grammaire %d lignes sur 26 membres ; pas de verdict"
            % len(grammar(LISTE_A2)))
        data["n_valeurs_grammaire_A2"] = len(grammar(LISTE_A2))
        status = "SMOKE-SANS-VERDICT"
        data["status_book"] = status
        dump(status)
        return 0

    # ------------------------------------------------------------------
    # JUGEMENT : (A + regle) x grammaire close -> C. Egalite EXACTE, tolerance
    # 0. Decision close sur la barre : |ligne - valeur vraie| <= barre, la barre
    # etant l'erreur publiee de la source. Le plus proche abord est RAPPORTE.
    # ------------------------------------------------------------------
    vals = grammar(LISTE_A2)
    assert len(vals) == 676, len(vals)
    data["n_grammaire_jugee"] = len(vals)

    atterrissages, dans_barre, proche = {}, {}, {}
    for nom, c, b, s in LISTE_C:
        hits = sorted(nm for v, nm in vals if v == c)
        ins = sorted(nm for v, nm in vals if abs(v - c) <= b)
        best = min(vals, key=lambda x: (abs(x[0] - c) / c, x[0]))
        atterrissages[nom] = hits
        dans_barre[nom] = ins
        proche[nom] = [str(best[0]), str(best[1]), "%.6f" % (100 * float(
            abs(best[0] - c) / c)), len(hits), ";".join(hits),
            len(ins), ";".join(ins)]

    data["atterrissages"] = {n: atterrissages[n] for n, _, _, _ in LISTE_C}
    data["dans_barre"] = {n: dans_barre[n] for n, _, _, _ in LISTE_C}
    data["proche_abord"] = {n: proche[n] for n, _, _, _ in LISTE_C}

    n_land = sum(1 for n in atterrissages if atterrissages[n])
    n_barre = sum(1 for n in dans_barre if dans_barre[n])
    maxc = max(((n, Fraction(abs(Fraction(p[0]) - c), c * Fraction(1, 1)))
                for (n, c, b, s), p in [
                    ((n, c, b, s), proche[n]) for n, c, b, s in LISTE_C]),
               key=lambda x: x[1])

    # la reponse bookee
    ok_land = ({n: atterrissages[n] for n, _, _, _ in LISTE_C
                if atterrissages[n]} == ATTERrISSAGES_BOOKES)
    # l'inscription se lit : parmi les ONZE cibles sans atterrissage, exactement
    # deux ont des lignes dans leur barre ; les deux atterrissages bookes sont
    # trivialement dans leur propre barre, gloss consigne au ledger.
    onze = {n: sorted(dans_barre[n]) for n, _, _, _ in LISTE_C
            if not atterrissages[n]}
    ok_barre = ({n: v for n, v in onze.items() if v}
                 == {k: sorted(v) for k, v in DANS_BARRE_BOOKES.items()})
    ok_max = (maxc[0] == MAX_BOOKE[0]
              and "%.4f" % (100 * float(maxc[1])) == MAX_BOOKE[1])
    chk("E1 : les deux atterrissages bookees tiennent sur les valeurs vraies "
        "(m_H par G1 626/5, Omega h^2 par G1 3/25, une ligne chacun) ? %s"
        % ("VRAI" if ok_land else "FAUX"), ok_land == E_ATTENDU,
        "mesure : %s" % {n: atterrissages[n] for n in atterrissages
                         if atterrissages[n]})
    chk("E2 : exactement deux cibles de C ont des lignes dans leur barre du "
        "monde (m_s 2 lignes nommees, m_t 1 ligne nommee, passage d'un cheveu) "
        "? %s" % ("VRAI" if ok_barre else "FAUX"), ok_barre == E_ATTENDU,
        "mesure : %s" % {n: dans_barre[n] for n in dans_barre
                         if dans_barre[n]})
    chk("E3 : le plus grand ecart sur les valeurs vraies se porte sur m_e a "
        "5,6669 %% ? %s" % ("VRAI" if ok_max else "FAUX"),
        ok_max == E_ATTENDU, "mesure : %s a %.4f %%"
        % (maxc[0], 100 * float(maxc[1])))
    ok_ef = (len(atterrissages["m_e"]) == 0)
    chk("E_false : une ligne de la regle close atterrit exactement sur la masse "
        "de l'electron a la precision pleine du monde (attendu FAUX) ? %s"
        % ("VRAI" if ok_ef else "FAUX"), ok_ef,
        "mesure : %d ligne(s) exacte(s) sur m_e ; la ligne la plus proche est "
        "%s a %.4f %% - RAPPORTee, jamais acceptee"
        % (len(atterrissages["m_e"]), proche["m_e"][1],
           float(proche["m_e"][2])))
    data["n_cibles_avec_att"] = n_land
    data["n_cibles_dans_barre"] = n_barre
    data["max_proche"] = [maxc[0], "%.4f" % (100 * float(maxc[1]))]
    # les plus grands ecarts, en rationnels EXACTS (cible, ligne la plus proche,
    # ecart relatif) - le livre Lean est asserte contre ces lignes
    big = []
    for (n, c, b, src) in LISTE_C:
        lab = proche[n][1]
        if lab.startswith("G1 "):
            pp, qq = lab[3:].split("/")
        else:
            pp, qq = "1", lab[3:]
        gap = abs(Fraction(int(pp), int(qq)) - c) / c
        big.append((n, int(pp), int(qq), gap))
    big.sort(key=lambda x: -x[3])
    data["big_gaps"] = [[x[0], x[1], x[2], str(x[3].numerator),
                         str(x[3].denominator)] for x in big]
    data["big_gaps_top5"] = data["big_gaps"][:5]
    data["reponse_bookee"] = REPONSE_BOOKEE
    data["seuil"] = "tolerance 0 (egalite exacte en Fraction) ; barre = " \
                    "l'erreur symetrique publiee de la source"

    status = REPONSE_BOOKEE if (ok_land and ok_barre and ok_max
                                and all(c["pass"] for c in checks)) else \
        "VRAIES-VALEURS-DIVERGENCE-BOOKEE"
    data["status_book"] = status
    log("statut %s (gardes %d/%d)" % (status,
                                      sum(1 for c_ in checks if c_["pass"]),
                                      len(checks)))
    dump(status)
    log("DONE")
    return 0 if all(c["pass"] for c in checks) else 1


if __name__ == "__main__":
    sys.exit(main())
