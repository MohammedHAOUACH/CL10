#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V574 - principe-cinquiemes (programme relecture ; 159e experience ;
tier 3 ; reservations review/pre_registrations_root.md, V574 ; jugement
en exact uniquement — `fractions.Fraction` et entiers, aucune float ne
juge, precedent V572/V573 ; imports standard uniquement).

Commande auteur : « trouve le principe qui dise pourquoi η = 0.2 et pas
0.1981… ». 0.2 = 1/5 est la valeur DECLAREE du couplage
(`doc/paper_exact.md` ligne 50, « implemented value $g = 1/5$ ») ; la
preimage du reel est le croisement 0.1981004295290223 de la grille F10
(artefact officiel `V202_loop_angle_selection`, deja booke par V554). Le
papier dit « the filter stays unnameable » : ce que cet ordre demande est
un recensement DECISIONNEL — sur les entiers canoniques bookes, combien
de constructions structurelles exactes atteignent 1/5, et en existe-t-il
une — et une seule — qui la selectionne.

Grammaire close a l'inscription : G1 — rapport p/q de deux entiers
distincts de la liste L ; G2 — inverse 1/q d'un entier de L ; G3 — forme
`a + b*sqrt(5)` sur `c` avec b != 0 (entiers, c > 0), enumeree bornee
(|a|,|b| <= 12, 1 <= c <= 60 — le verdict G3 ne depend pas de la borne,
`5b*sqrt(5) = c - 5a` forçant b = 0 par irrationalite de sqrt(5)). Liste
L close a l'inscription (provenance des livres bookes, verifiee a
l'inscription) :

    2   poids de face `w_face_ratio_is_two` (CL10/Remedy.lean:196)
    3   nœuds Table 3 (3 nœuds de charge +1)
    5   rang Cartan — `cartanPlanes` (CL10/Clifford.lean:95)
    6   produit a six etages (cl10/supercell.py STAGES)
    9   blocs de l'ordre canonique (fig. 7 ; Data.stageBlockRotations) —
        9 blocs de tailles 9..1, moyenne 5 (addenda 05/12)
    10  10 directions Clifford (h_0..h_9)
    12  12 moments M et fenetres (la table des douze directions)
    16  Weyl 16
    20  mots-cinq de charge +5 (V474, hist. 1090/20)
    32  32 sous-espaces de poids communs
    36  tour booke (Data.rankBook)
    40  tour booke (40 moments de la grille pi/4)
    45  les 45 facteurs de l'horloge (Data.pairs45)
    48  tour booke (groupe octaedrique, Data doc)
    55  tour booke (Data.rankBook[0])
    63  classes de phase (artefact officiel V202)
    990 aires de facteurs (990 = C(45,2) ; C(11,2) = 55 est l'entree
        separate — addenda 05/12)
    1090 mots-cinq longueur 10 (V474)
    1110 1090 + 20 mots-cinq (V474, asserts de export_data.py)

La construction « 1/nombre-de-types-d'entree » (5 types, papier ligne 58)
est AUTO-REFERENTE (le couplage est l'un des types) : consignee a part,
exclue du verdict — choix booké a l'inscription. Tri des hits :
numerateur croissant, booké ici.

Statuts bookés : PRINCIPE-CINQUIEME-SOUS-DETERMINE (au moins deux
constructions canoniques distinctes atteignent 1/5 — toutes les gardes
aux attendus, pass=true) ; PRINCIPE-CINQUIEME-UNIQUE (exactement une —
garde E_false(1) declenchee, l'experience consigne la verite, pass=false) ;
PRINCIPE-CINQUIEME-ABSENT (zero — gardes aux attendus, pass=true).
Sonde consignee a l'inscription : plusieurs constructions (donc
sous-détermination), et aucune n'atteint le croisement.
"""
import itertools
import json
import os
import re
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
SMOKE = os.environ.get("V574_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}

CIBLE = Fraction(1, 5)                       # la valeur declaree, 1/5
CROISEMENT_IMPRIME = "0.1981004295290223"    # V202, regle V554
CROISEMENT = Fraction(1981004295290223, 10 ** 16)
CIBLE_V569 = Fraction(19894367886486918, 10 ** 18)   # 1/(16 pi) imprime
SEUIL_REL = Fraction(1, 10 ** 9)
ECHO_V569 = (18634, 936647)                  # l'atterrissage fige
DEN_ECHO = 10 ** 6                            # denominateur de la borne

# la liste L, close a l'inscription (voir le docstring pour la provenance)
L = [2, 3, 5, 6, 9, 10, 12, 16, 20, 32, 36, 40, 45, 48, 55, 63, 990,
     1090, 1110]

# bornes de l'enumeration G3, fixees a l'inscription
A_B_MAX = 12
C_MIN, C_MAX = 1, 60


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log("%s %s" % ("OK  " if ok else "FAIL", name))
    return bool(ok)


def dump(status):
    data["checks"] = checks
    out = {"experiment": "V574_principe_cinquiemes", "tier": 3,
           "programme": "relecture", "status": status,
           "pass": all(c["pass"] for c in checks),
           "smoke": SMOKE, "data": data,
           "wall_time": round(time.time() - T0, 3)}
    jn = os.path.join(HERE, "results",
                      "v574_principe_cinquiemes%s.json"
                      % ("_smoke" if SMOKE else ""))
    os.makedirs(os.path.dirname(jn), exist_ok=True)
    with open(jn, "w") as f:
        json.dump(out, f, indent=2, ensure_ascii=False)
    log("ecrit %s" % jn)


def art(path):
    """Un artefact, lu en lecture seule (aucun ne bouge)."""
    with open(os.path.join(ROOT, path)) as f:
        return json.load(f)


def exact_sqrt5_form(a, b, c):
    """Jugement exact de (a + b*sqrt(5))/c == 1/5, sans float :
    5a + 5b*sqrt(5) == c, done (5a - c) + 5b*sqrt(5) == 0 ; par
    irrationalite de sqrt(5) il faut 5b = 0 ET 5a = c. Renvoie le
    vecteur entier (5a - c, 5b) — nul si et seulem… s'il y a egalite."""
    return (5 * a - c, 5 * b)


def main():
    # ------------------------------------------------------------------
    # Gardes T0 avant tout calcul (figees a l'inscription)
    # ------------------------------------------------------------------

    # T0a — l'artefact officiel V202 rend le croisement 0.1981004295290223
    v202 = art(os.path.join("experiments", "scales_loopfactor",
                            "V202_loop_angle_selection", "results",
                            "v202_loop_angle_selection.json"))
    croise = v202["data"]["crossings"]["eta_star"][0]
    nearest = v202["data"]["selection"]["nearest_crossing"]
    ok_t0a = (Fraction(str(croise)) == CROISEMENT
              and Fraction(str(nearest)) == CROISEMENT)
    chk("T0a : l'artefact officiel V202 rend le croisement %s (relatif "
        "1e-9, regle V554), nearest_crossing identique ? %s"
        % (CROISEMENT_IMPRIME, "VRAI" if ok_t0a else "FAUX"), ok_t0a,
        "lu %s / %s" % (croise, nearest))

    # T0b — l'ordre canonique booke regrupe en exactement 9 groupes de 5
    # codes 10a+b : pairs45 parse de LEAN/CL10/Data.lean (la source que
    # Lean decide), recroisee par la derivation de l'exportateur.
    src = open(os.path.join(ROOT, "LEAN", "CL10", "Data.lean")).read()
    m = re.search(r"def pairs45 : List Nat := \[([0-9, ]+)\]", src)
    pairs45 = [int(x) for x in m.group(1).split(",")]
    assert len(pairs45) == 45, "Data.lean mal parse"
    lex_codes = [10 * a + b for a in range(10) for b in range(a + 1, 10)]
    assert pairs45 == sorted(lex_codes), "pairs45 != lex (10a+b)"  # croise
    canon = list(lex_codes)            # l'ordre canonique booke = lex
    groupes = [canon[b * 5:(b + 1) * 5] for b in range(9)]
    ok_t0b = (len(groupes) == 9 and all(len(g) == 5 for g in groupes)
              and all(sorted(g) == sorted(lex_codes[b * 5:(b + 1) * 5])
                      for b, g in enumerate(groupes)))
    chk("T0b : l'ordre canonique booke regrupe en exactement 9 groupes de "
        "5 codes 10a+b (croise Data.pairs45) ? %s"
        % ("VRAI" if ok_t0b else "FAUX"), ok_t0b,
        "groupes %s" % [g[0] for g in groupes])

    # T0c — l'artefact V569 fige l'atterrissage : seule l'entree
    # 18634/936647 est a 1e-9 relatif de la cible.
    v569 = art(os.path.join("experiments", "root_rebuild",
                            "V569_derive_boucle_scan_sans_parametre",
                            "results",
                            "v569_derive_boucle_scan_sans_parametre.json"))
    assert Fraction(str(v569["target"])) == CIBLE_V569
    assert Fraction(str(v569["tolerance_rel"])) == SEUIL_REL
    dans = []
    for l in v569["landings"]:
        if l["control"]:
            continue
        v = Fraction(str(l["value"]))
        rel = abs(v - CIBLE_V569) / CIBLE_V569
        if rel <= SEUIL_REL:
            dans.append((l["name"], v))
    ok_t0c = (len(dans) == 1
              and dans[0][1].limit_denominator(DEN_ECHO)
              == Fraction(*ECHO_V569))
    chk("T0c : l'artefact V569 fige l'atterrissage — seule l'entree "
        "%d/%d est a 1e-9 relatif de la cible (fraction continue au "
        "denominateur <= 1e6) ? %s"
        % (ECHO_V569[0], ECHO_V569[1], "VRAI" if ok_t0c else "FAUX"),
        ok_t0c, "entrees dans la fenetre : %s" % dans)

    if not (ok_t0a and ok_t0b and ok_t0c):
        log("trio T0 rouge — pas de verdict")
        dump("T0-GARDE-ECHEC")
        return 1

    # ------------------------------------------------------------------
    # Le recensement exact (aucune float ne juge)
    # ------------------------------------------------------------------

    # G1 — rapport p/q de deux entiers distincts de L
    g1 = [Fraction(p, q) for p, q in itertools.permutations(L, 2)]
    hits_g1 = [(p, q) for p, q in itertools.permutations(L, 2)
               if Fraction(p, q) == CIBLE]

    # G2 — inverse 1/q d'un entier de L
    g2 = [Fraction(1, q) for q in L]
    hits_g2 = [(1, q) for q in L if Fraction(1, q) == CIBLE]

    # G3 — (a + b*sqrt(5))/c, b != 0, bornee (bornes fixees a l'inscription)
    g3_hits = []
    g3_hits_b_zero = 0
    g3_rows = 0
    for b in range(-A_B_MAX, A_B_MAX + 1):
        if b == 0:
            continue
        for a in range(-A_B_MAX, A_B_MAX + 1):
            for c in range(C_MIN, C_MAX + 1):
                g3_rows += 1
                if exact_sqrt5_form(a, b, c) == (0, 0):
                    g3_hits.append((a, b, c))
    # le meme juge applique aux lignes b = 0 (le sens de l'egalite les
    # retrouve toutes : 5a = c) — le verdict G3 n depend pas de la borne
    for a in range(-A_B_MAX, A_B_MAX + 1):
        for c in range(C_MIN, C_MAX + 1):
            if exact_sqrt5_form(a, 0, c) == (0, 0):
                g3_hits_b_zero += 1

    data["liste_L"] = L
    data["g1_hits"] = ["%d/%d" % (p, q) for p, q in sorted(hits_g1)]
    data["g2_hits"] = ["1/%d" % q for p, q in sorted(hits_g2)]
    data["g3_hits_b_nonzero"] = ["(%d+%d*sqrt5)/%d" % h for h in g3_hits]
    data["g3_lignes_enumerees"] = g3_rows
    data["g3_hits_b_zero"] = g3_hits_b_zero
    data["g3_bornes"] = {"abs_a_b_max": A_B_MAX, "c_min": C_MIN,
                         "c_max": C_MAX}

    # Hits canoniques (G1 + G2), en chaînes exactes, tri par numerateur
    # croissant (tri booke a l'inscription).
    canon_hits = [(p, q) for p, q in hits_g1] + [(1, q) for p, q in hits_g2]
    canon_hits.sort(key=lambda pq: (pq[0], pq[1]))
    data["hits"] = [["%d/%d" % (p, q), "1/5"] for p, q in canon_hits]
    data["hits_tri_num"] = [[p, q] for p, q in canon_hits]
    data["n_canoniques"] = len(canon_hits)

    # La construction auto-referente, consignee a part, exclue du verdict
    data["auto_referente"] = [["1/5_des_cinq_types_d_entree_papier_l58",
                               "1/5"]]

    # ------------------------------------------------------------------
    # E_false bookees (attendu FAUX) — la garde est verte quand l'attendu
    # est respecte, comme dans V573.
    # ------------------------------------------------------------------

    n_canon = len(canon_hits)
    e1 = n_canon == 1
    chk("E_false(1) : exactement UNE construction canonique atteint 1/5 "
        "(le principe unique existe) ? %s (attendu FAUX)"
        % ("VRAI" if e1 else "FAUX"), SMOKE or not e1,
        "mesure : %d constructions canoniques" % n_canon)

    # (2) une construction canonique atteint exactement le croisement :
    # jugement exact sur les valeurs rationnelles de la grammaire close
    # (G1, G2 — G3 a partie irrationnelle ne peut egaler une decimale).
    rationnelles = g1 + g2
    e2 = any(v == CROISEMENT for v in rationnelles)
    chk("E_false(2) : une construction canonique atteint exactement le "
        "croisement %s ? %s (attendu FAUX)"
        % (CROISEMENT_IMPRIME, "VRAI" if e2 else "FAUX"), SMOKE or not e2,
        "%d valeurs rationnelles jugees" % len(rationnelles))

    e3 = len(g3_hits) > 0
    chk("E_false(3) : une construction G3 (partie sqrt5 non nulle) atteint "
        "1/5 — argument booké : 5b*sqrt5 = c - 5a force b = 0 par "
        "irrationalité de sqrt5 ? %s (attendu FAUX)"
        % ("VRAI" if e3 else "FAUX"), SMOKE or not e3,
        "%d lignes jugees, %d hits b!=0, %d lignes b=0 (rappel du sens de "
        "l'egalite)" % (g3_rows, len(g3_hits), g3_hits_b_zero))

    e4 = n_canon == 0
    chk("E_false(4) : 1/5 n'est atteint par AUCUNE construction ? %s "
        "(attendu FAUX)" % ("VRAI" if e4 else "FAUX"), SMOKE or not e4,
        "mesure : %d constructions canoniques" % n_canon)

    # ------------------------------------------------------------------
    # Statut par l'arbre booké
    # ------------------------------------------------------------------
    if SMOKE:
        status = "SMOKE-SANS-VERDICT"
    elif n_canon == 0:
        status = "PRINCIPE-CINQUIEME-ABSENT"
    elif n_canon == 1:
        status = "PRINCIPE-CINQUIEME-UNIQUE"   # E_false(1) declenchee
    else:
        status = "PRINCIPE-CINQUIEME-SOUS-DETERMINE"
    data["croisement_imprime"] = CROISEMENT_IMPRIME
    data["croisement_atteint"] = bool(e2)
    data["atterrissage_v569"] = "%d/%d" % ECHO_V569
    data["seuil_rel"] = "1e-9"
    data["status_book"] = status
    log("statut %s (gardes %d/%d)" % (status,
                                      sum(1 for c_ in checks if c_["pass"]),
                                      len(checks)))
    dump(status)
    log("DONE")
    return 0 if all(c["pass"] for c in checks) else 1


if __name__ == "__main__":
    sys.exit(main())
