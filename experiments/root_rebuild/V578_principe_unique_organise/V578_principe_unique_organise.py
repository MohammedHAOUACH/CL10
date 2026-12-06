#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V578 - principe-unique-organise (programme relecture ; 163e experience ;
tier 3 ; reservations review/pre_registrations_root.md, V578 ; jugement en
exact uniquement - `fractions.Fraction` et entiers, aucune float ne juge,
precedents V572/V573/V574/V575/V576/V577 ; imports standard uniquement, aucun
GPU, aucun import du paquet `cl10` ; la batterie complete n'est pas relancee,
regle debout depuis l'incident consigne de la suite 17).

Commande auteur : « trouve ce principe unique », 06/12/2026. Liste close
precedente : celle de V576 - la liste A de V575 (20 membres) plus les six
operandes bookees [2, 3, 5, 10, 11, 60], soit 26 nombres - croisee sur la liste
close L de V574 (19 membres), telle que bookee a l'inscription de V574.

La regle fermee maison est close ; son tissu arithmetique (precedent V576 :
arcs x -> C(x,2) quand les deux bouts sont dans la liste close, boucle separee)
est ferme : ses seuls arcs sont {(5,10), (10,45), (45,990), (11,55),
(626,195625)} plus le point fixe (3,3) booke comme boucle par l'addendum V574.
La chaine la plus longue descendue a l'interieur de la liste close - 5 -> 10 ->
45 -> 990, longueur 3 - a une racine UNIQUE ; les autres racines, 11 -> 55 et
626 -> 195625, sont de longueur 1 ; la boucle n'est pas une chaine (traitee a
part, comme l'addendum l'a traitee) ; le reste a longueur 0.

Grammaire close bookee de V574 reprise verbatim : G1 rapport p/q de deux membres
distincts, G2 inverse 1/q d'un membre, G3 forme `a + b*sqrt(5)` sur `c` avec
`b = 0` (entiers, `c > 0`, enumeree bornee |a|,|b| <= 12, 1 <= c <= 60) ;
jugement par forme reduite (`Fraction`), mecanismes dedupliques par lecture
reduite (precedent V574). Cible : la valeur declaree 1/5 uniquement ; le
croisement 0.1981004295290223 est garde, pas cible.

Propriete gelee a l'inscription (close, arithmetique, non back-fittee ; la
phrase du principe doit rester sans chiffres, audit 1028/134) : « P - un
mecanisme atteint la valeur declaree et son DENOMINATEUR est la racine unique de
la chaine maximale du tissu de la liste close ».

Attendus bookes comme mesure (figes a l'inscription, avant toute execution ;
l'arithmetique est close et deterministe ; l'experience mesure et confirme, elle
ne decide pas apres coup - motif exact du precedent V574) : mecanismes atteignant
1/5 sur la regle close (26) = exactement 4 : {(2,10), (5,25), (11,55), (1/5)} ;
d'entre eux, exactement UN verifie P : (1/5) - l'inverse de 5. Controle croise
gele sur la liste close de V574 (L, 19 membres) : mecanismes = exactement les 3
mesures par V574 {(2,10), (9/45), (1/5)} (correspondance octet par octet avec
l'artefact V574) ; tissu sur L : {(5,10), (10,45), (45,990), (9,36)} + boucle
(3,3) ; chaine maximale longueur 3 racinee en 5, unique (9 -> 36 longueur 1) ;
P selectionne exactement un : (1/5). Le MEME mecanisme unique des deux cotes.

Gardes T0 figees a l'inscription : T0a - la regle close (20 + 6) est byte-egale
aux artefacts V576 (`liste_A`, `regle_operandes`) et les mecanismes recomptes sur
elle = exactement les 4 bookes ; T0b - les arcs du tissu sur la regle close =
exactement {(5,10), (10,45), (45,990), (11,55), (626,195625)} + boucle (3,3), et
sur L exactement {(5,10), (10,45), (45,990), (9,36)} + boucle (3,3), aucuns
autres ; T0c - chaine maximale : longueur 3 racinee en 5 sur les deux listes,
strictement superieure aux autres longueurs (1, 1, 0) ; la boucle (3,3) consignee
a part ; T0d - les mecanismes sur L = exactement les 3 mesures de l'artefact V574
et ceux sur la regle close = exactement les 4 bookes.

E_false bookees (attendu FAUX) : (1) aucun mecanisme ne verifie P ; (2) au moins
deux ; (3) une construction atteint le croisement 0.1981004295290223 (recompte
sur les deux listes closes : 0 ; croix verifiee contre l'artefact V202 :
`crossings.eta_star[0]` et `selection.nearest_crossing`).

Hors criteres (booke, non juge) : les trois anatomies semantiques de V574
(independance, moyenne de la partition, choisi) restent enregistrees et hors
decision ; l'auto-reference (1/5 = 1/nombre de types d'entree, papier ligne 58)
reste exclue comme bookee.

Statuts bookes : `PRINCIPE-CINQUIEME-UNIQUE-P` (exactement un mecanisme verifie
P - reponse bookee comme mesure, pass=true) ; `PRINCIPE-CINQUIEME-SOUS-DETERMINE-P`
(>= 2) ; `PRINCIPE-CINQUIEME-ABSENT-P` (0 - garde verrouillee).
"""
import json
import os
import sys
import time
from math import comb
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
SMOKE = "--smoke" in sys.argv[1:]
T0 = time.time()
checks = []
data = {}

CIBLE = Fraction(1, 5)                       # la valeur declaree, 1/5
CROISEMENT_IMPRIME = "0.1981004295290223"    # V202, regle V554
CROISEMENT = Fraction(1981004295290223, 10 ** 16)

# la regle close de V576, byte-egale a ses artefacts (20 membres + 6 operandes)
LISTE_A_BOOKEE = [6, 8, 20, 25, 36, 45, 55, 63, 626, 990, 1090, 1110, 3457,
                  5512, 5556, 6510, 11064, 36217, 59049, 195625]
OPERANDES_BOOKES = [2, 3, 5, 10, 11, 60]
REGLE_BOOKEE = LISTE_A_BOOKEE + OPERANDES_BOOKES       # 26 nombres

# la liste close L de V574, verbatim de son artefact (19 membres)
L_BOOKEE = [2, 3, 5, 6, 9, 10, 12, 16, 20, 32, 36, 40, 45, 48, 55, 63, 990,
            1090, 1110]

# bornes de l'enumeration G3, gelees a l'inscription de V574
A_B_MAX = 12
C_MIN, C_MAX = 1, 60

# les attendus bookes comme mesure (figes a l'inscription, ci-dessus)
MECANISMES_BOOKES = {"regle": [(2, 10), (5, 25), (11, 55), (1, 5)],
                     "L": [(2, 10), (9, 45), (1, 5)]}
TISSU_BOOKE = {"regle": [(5, 10), (10, 45), (45, 990), (11, 55), (626, 195625)],
               "L": [(5, 10), (10, 45), (45, 990), (9, 36)]}
BOUCLE_BOOKEE = (3, 3)
CHAINE_BOOKEE = {"regle": [(3, 5), (1, 626), (1, 11)],
                 "L": [(3, 5), (1, 9)]}
P_BOOKEE = (1, 5)                              # le meme mecanisme des deux cotes

ANATOMIES_HORS_DECISION = [
    ["2/10", "le seul a lier deux entiers bookes independants (V574)"],
    ["9/45", "la taille moyenne de la partition (V574, garde T0b auto-referente)"],
    ["1/5", "l'inverse d'un 5 choisis (V574)"],
    ["1/5_des_cinq_types_d_entree_papier_l58",
     "l'auto-reference, exclue comme bookee (V574)"]]


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log("%s %s" % ("OK  " if ok else "FAIL", name))
    return bool(ok)


def dump(status):
    data["checks"] = checks
    out = {"experiment": "V578_principe_unique_organise", "tier": 3,
           "programme": "relecture", "status": status,
           "pass": all(c["pass"] for c in checks),
           "smoke": SMOKE, "data": data,
           "wall_time": round(time.time() - T0, 3)}
    jn = os.path.join(HERE, "results",
                      "v578_principe_unique_organise%s.json"
                      % ("_smoke" if SMOKE else ""))
    os.makedirs(os.path.dirname(jn), exist_ok=True)
    with open(jn, "w") as f:
        json.dump(out, f, indent=2, ensure_ascii=False)
    log("ecrit %s" % jn)


def art(path):
    """Un artefact, lu en lecture seule (aucun ne bouge)."""
    with open(os.path.join(ROOT, path)) as f:
        return json.load(f)


def lab(p, q):
    """La lecture d'un mecanisme, au format de l'artefact V574."""
    return "%d/%d" % (p, q)


def mechanisms(lst):
    """La grammaire close de V574 sur une liste close : G1 (rapport de deux
    membres DISTINCTS), G2 (inverse d'un membre), G3 `a + b*sqrt(5)` sur `c`
    avec `b = 0` - la forme reduite juge, et les lignes G3 dont la lecture est
    celle d'un mecanisme deja compte sont dedupliquee (precedent V574). Renvoie
    {(p, q): grammaires} sur la cible, et le compte des lignes G3 jugees."""
    s = sorted(lst)
    m = {}
    g3_rows = 0
    for p in s:
        for q in s:
            if p != q and Fraction(p, q) == CIBLE:
                m.setdefault((p, q), set()).add("G1")
    for q in s:
        if Fraction(1, q) == CIBLE:
            m.setdefault((1, q), set()).add("G2")
    for a in s:
        for c in s:
            if abs(a) > A_B_MAX or not (C_MIN <= c <= C_MAX):
                continue
            g3_rows += 1
            # 5a + 5b*sqrt(5) == c avec b = 0 : 5a == c (irrationalite de
            # sqrt(5), le sens de l'egalite est celui de V574)
            if b_zero_hit(a, c) and (a, c) not in m:
                m[(a, c)] = set()
            if b_zero_hit(a, c):
                m[(a, c)].add("G3")
    return m, g3_rows


def b_zero_hit(a, c):
    """Jugement exact de `(a + 0*sqrt(5))/c == 1/5` : `5a == c`."""
    return 5 * a == c


def crossing_count(lst):
    """Le croisement, compte separe (attendu 0 sur les deux listes closes)."""
    s = sorted(lst)
    n = 0
    for p in s:
        for q in s:
            if p != q and Fraction(p, q) == CROISEMENT:
                n += 1
    for q in s:
        if Fraction(1, q) == CROISEMENT:
            n += 1
    return n


def tissue(lst):
    """Le tissu binomial precedent V576 : arcs x -> C(x,2) quand les deux bouts
    sont dans la liste close ; la boucle x = C(x,2) est consignee a part."""
    s = set(lst)
    arcs, boucles = [], []
    for x in sorted(s):
        y = comb(x, 2)
        if y in s:
            (boucles if y == x else arcs).append((x, y))
    return sorted(arcs), sorted(boucles)


def chains(lst, arcs):
    """Les chaines descendues a l'interieur de la liste : longueur par racine
    (un noeud sans arc entrant), la boucle exclue - elle n'est pas une chaine."""
    s = set(lst)
    incoming = {b for _a, b in arcs}
    out = []
    for h in sorted(s):
        if h in incoming:
            continue
        n, cur = 0, h
        while True:
            nxt = [b for a, b in arcs if a == cur]
            if not nxt:
                break
            cur = nxt[0]
            n += 1
        if n > 0:
            out.append((n, h))
    return sorted(out, reverse=True)


def main():
    # ------------------------------------------------------------------
    # Les artefacts, lus en lecture seule
    # ------------------------------------------------------------------
    v576 = art(os.path.join("experiments", "root_rebuild",
                             "V576_regre_des_operandes_bores", "results",
                             "v576_regre_des_operandes_bores.json"))["data"]
    v574 = art(os.path.join("experiments", "root_rebuild",
                             "V574_principe_cinquiemes", "results",
                             "v574_principe_cinquiemes.json"))["data"]
    v202 = art(os.path.join("experiments", "scales_loopfactor",
                             "V202_loop_angle_selection", "results",
                             "v202_loop_angle_selection.json"))["data"]

    # la regle close (20 + 6) re-ancree sur les artefacts V576, byte-egale
    liste_A = [r[0] for r in v576["liste_A"]]
    operandes = [r[0] for r in v576["regle_operandes"]]
    regle = liste_A + operandes
    L = v574["liste_L"]
    ok_A = liste_A == LISTE_A_BOOKEE and operandes == OPERANDES_BOOKES
    ok_L = L == L_BOOKEE
    ok_reg = regle == REGLE_BOOKEE and len(regle) == 26 and len(L) == 19

    # le croisement, croise contre l'artefact V202 (la garde, pas la cible)
    croise = v202["crossings"]["eta_star"][0]
    nearest = v202["selection"]["nearest_crossing"]
    ok_croisee = (Fraction(str(croise)) == CROISEMENT
                  and Fraction(str(nearest)) == CROISEMENT)

    # ------------------------------------------------------------------
    # Le recensement exact (aucune float ne juge)
    # ------------------------------------------------------------------
    m_r, g3_r = mechanisms(regle)
    m_L, g3_L = mechanisms(L)
    t_r, b_r = tissue(regle)
    t_L, b_L = tissue(L)
    ch_r, ch_L = chains(regle, t_r), chains(L, t_L)
    croise_r, croise_L = crossing_count(regle), crossing_count(L)

    # la propriete gelee : le DENOMINATEUR du mecanisme est la racine unique
    # de la chaine maximale du tissu de la liste close
    def p_select(lst_m, ch):
        mx = max(n for n, _h in ch)
        racines = [h for n, h in ch if n == mx]
        strict = len(racines) == 1
        sel = sorted(k for k in lst_m if k[1] in racines) if strict else []
        return mx, racines, strict, sel
    mx_r, rac_r, strict_r, sel_r = p_select(m_r, ch_r)
    mx_L, rac_L, strict_L, sel_L = p_select(m_L, ch_L)

    data["regle_close"] = regle
    data["liste_L"] = L
    data["mecanismes_regle"] = sorted([lab(p, q) for p, q in m_r])
    data["mecanismes_L"] = sorted([lab(p, q) for p, q in m_L])
    data["mecanismes_regle_par_lecture"] = {
        lab(p, q): sorted(g) for (p, q), g in sorted(m_r.items())}
    data["mecanismes_L_par_lecture"] = {
        lab(p, q): sorted(g) for (p, q), g in sorted(m_L.items())}
    data["g3_lignes_jugees"] = {"regle": g3_r, "L": g3_L}
    data["tissu_regle"] = t_r
    data["tissu_L"] = t_L
    data["boucles"] = {"regle": b_r, "L": b_L}          # consignees a part
    data["chaines"] = {"regle": ch_r, "L": ch_L}
    data["chaine_maximale"] = {"regle": {"longueur": mx_r, "racines": rac_r},
                               "L": {"longueur": mx_L, "racines": rac_L}}
    data["P_selection"] = {"regle": sorted(lab(p, q) for p, q in sel_r),
                           "L": sorted(lab(p, q) for p, q in sel_L)}
    data["P_meme_mecanisme_des_deux_cotes"] = sorted(sel_r) == sorted(sel_L)
    data["croisement_imprime"] = CROISEMENT_IMPRIME
    data["croisement_attteint"] = {"regle": croise_r, "L": croise_L}
    data["anatomies_hors_decision"] = ANATOMIES_HORS_DECISION

    # ------------------------------------------------------------------
    # Gardes T0 figees a l'inscription
    # ------------------------------------------------------------------

    # T0a - la regle close (20 + 6) est byte-egale aux artefacts V576 et les
    # mecanismes recomptes sur elle sont exactement les 4 bookes.
    ok_t0a = (ok_A and ok_reg
              and sorted(m_r) == sorted(MECANISMES_BOOKES["regle"]))
    chk("T0a : la regle close (20 + 6) est byte-egale aux artefacts V576 "
        "(`liste_A`, `regle_operandes`) et les mecanismes recomptes sur elle "
        "sont exactement les 4 bookes ? %s"
        % ("VRAI" if ok_t0a else "FAUX"), ok_t0a,
        "mesure : %s" % sorted(lab(p, q) for p, q in m_r))

    # T0b - les arcs du tissu, exactement bookes des deux cotes, la boucle a
    # part, aucuns autres.
    ok_t0b = (t_r == sorted(TISSU_BOOKE["regle"]) and t_L == sorted(TISSU_BOOKE["L"])
              and b_r == [BOUCLE_BOOKEE] and b_L == [BOUCLE_BOOKEE])
    chk("T0b : les arcs du tissu sur la regle close sont exactement "
        "{(5,10), (10,45), (45,990), (11,55), (626,195625)} et sur L exactement "
        "{(5,10), (10,45), (45,990), (9,36)}, boucle (3,3) consignee a part, "
        "aucuns autres ? %s" % ("VRAI" if ok_t0b else "FAUX"), ok_t0b,
        "mesure : regle %s / L %s ; boucles %s / %s"
        % (t_r, t_L, b_r, b_L))

    # T0c - chaine maximale : longueur 3 racinee en 5 sur les deux listes,
    # strictement superieure aux autres longueurs ; la boucle consignee a part.
    ok_t0c = (ch_r == CHAINE_BOOKEE["regle"] and ch_L == CHAINE_BOOKEE["L"]
              and mx_r == mx_L == 3 and rac_r == rac_L == [5]
              and strict_r and strict_L)
    chk("T0c : chaine maximale de longueur 3 racinee en 5 sur les deux listes "
        "closes, strictement superieure aux autres longueurs (1, 1, 0 d'un "
        "cote, 1, 0 de l'autre), boucle (3,3) consignee a part ? %s"
        % ("VRAI" if ok_t0c else "FAUX"), ok_t0c,
        "mesure : regle %s ; L %s" % (ch_r, ch_L))

    # T0d - correspondance octet par octet avec l'artefact V574 : les mecanismes
    # sur L sont exactement ses 3 mesures ; ceux sur la regle close, les 4
    # bookes.
    hits574 = sorted(x[0] for x in v574["hits"])
    ok_t0d = (ok_L
              and sorted(lab(p, q) for p, q in m_L) == hits574
              and sorted(lab(p, q) for p, q in m_r)
              == sorted(lab(p, q) for p, q in MECANISMES_BOOKES["regle"]))
    chk("T0d : les mecanismes sur L sont exactement les 3 mesures de l'artefact "
        "V574 (correspondance octet par octet) et ceux sur la regle close "
        "exactement les 4 bookes ? %s" % ("VRAI" if ok_t0d else "FAUX"), ok_t0d,
        "lu V574 : %s ; mesure L : %s ; mesure regle : %s"
        % (hits574, sorted(lab(p, q) for p, q in m_L),
           sorted(lab(p, q) for p, q in m_r)))

    if not (ok_t0a and ok_t0b and ok_t0c and ok_t0d and ok_croisee):
        log("trio T0 rouge — pas de verdict")
        dump("T0-GARDE-ECHEC")
        return 1
    chk("T0x : l'artefact officiel V202 rend le croisement %s (garde, pas "
        "cible), `nearest_crossing` identique ? %s"
        % (CROISEMENT_IMPRIME, "VRAI" if ok_croisee else "FAUX"), ok_croisee,
        "lu %s / %s" % (croise, nearest))

    if SMOKE:
        log("smoke : %d mecanismes sur la regle, %d sur L ; pas de verdict"
            % (len(m_r), len(m_L)))
        dump("SMOKE-SANS-VERDICT")
        return 0

    # ------------------------------------------------------------------
    # E_false bookees (attendu FAUX) — la garde est verte quand l'attendu
    # est respecte, comme dans V574.
    # ------------------------------------------------------------------

    n_p = len(sel_r)
    e1 = n_p == 0
    chk("E_false(1) : AUCUN mecanisme ne verifie P ? %s (attendu FAUX)"
        % ("VRAI" if e1 else "FAUX"), not e1,
        "mesure : %d mecanisme(s) verifie(nt) P — %s"
        % (n_p, sorted(lab(p, q) for p, q in sel_r)))

    e2 = n_p >= 2
    chk("E_false(2) : au moins DEUX mecanismes verifient P ? %s (attendu FAUX)"
        % ("VRAI" if e2 else "FAUX"), not e2,
        "mesure : %d" % n_p)

    e3 = croise_r > 0 or croise_L > 0
    chk("E_false(3) : une construction atteint le croisement %s (recompte sur "
        "les deux listes closes) ? %s (attendu FAUX)"
        % (CROISEMENT_IMPRIME, "VRAI" if e3 else "FAUX"), not e3,
        "mesure : regle %d, L %d — le croisement reste atteint par zero "
        "construction (faits bookes V575/V576/V577)" % (croise_r, croise_L))

    # ------------------------------------------------------------------
    # Statut par l'arbre booke
    # ------------------------------------------------------------------
    if n_p == 0:
        status = "PRINCIPE-CINQUIEME-ABSENT-P"
    elif n_p == 1:
        status = "PRINCIPE-CINQUIEME-UNIQUE-P"
    else:
        status = "PRINCIPE-CINQUIEME-SOUS-DETERMINE-P"
    data["croisement_attteint_boole"] = bool(e3)
    data["statut_book"] = status
    log("statut %s (gardes %d/%d)" % (status,
                                      sum(1 for c_ in checks if c_["pass"]),
                                      len(checks)))
    dump(status)
    log("DONE")
    return 0 if all(c["pass"] for c in checks) else 1


if __name__ == "__main__":
    sys.exit(main())
