#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V571 - etoile-sextique-degres-2-4-6 (ordre auteur « execute le plan
pour arriver a un theoreme qui decrit la physique du monde reel en
LEAN » ; 156e experience ; reservation review/pre_registrations_root.md,
V571 ; idiome lecture-du-source de remedy_residuals.py recopie ;
aucune GPU).

L'etoile de saut certifiee (axes poids 1, douze diagonales de face
poids 2, coins poids 0 — hopLenSq_values, faceShell) egalise le moment
quartique (Remedy.quartIso_improved). OU atterrit l'anisotropie ?
Ici : hierarchie exacte M_2 ≡ 10, M_4 ≡ 6, et M_6 ANISOTROPE,
identite O_h fermee sum w (v.e)^6/|v|^6 = 15 (e.e)(sum e^4) - 11 sum
e^6 verifiee sur la grille {0,1,2}^3 entiere, valeurs bookees
(4, 19/4, 34/9, 112/25), ratios 18/17 et 171/136.

Statuts bookes : ETOILE-SEXTIQUE-CONSIGNEE / ETOILE-ISOTROPE-D6 /
rouge MESURE-HORS-CADRE (P1). E_false (attendu FAUX) : (1) valeur M6
hors livre ; (2) un point de grille manque l'identite ; (3) ratio
hors (18/17, 171/136).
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
SMOKE = os.environ.get("V571_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log("%s %s" % ("OK  " if ok else "FAIL", name))
    return bool(ok)


def dump(status):
    data["checks"] = checks
    out = {"experiment": "V571_etoile_sextique", "tier": 3,
           "programme": "relecture", "status": status,
           "pass": all(c["pass"] for c in checks),
           "smoke": SMOKE, "data": data,
           "wall_time": round(time.time() - T0, 3)}
    jn = os.path.join(HERE, "results",
                      "v571_etoile_sextique%s.json"
                      % ("_smoke" if SMOKE else ""))
    os.makedirs(os.path.dirname(jn), exist_ok=True)
    with open(jn, "w") as f:
        json.dump(out, f, indent=2, ensure_ascii=False)
    log("ecrit %s" % jn)


# ---------------------------------------------------------------- l'etoile
STAR_AX = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
STAR_FACE = [(1, 1, 0), (1, 0, 1), (0, 1, 1), (1, -1, 0), (1, 0, -1), (0, 1, -1),
             (-1, 1, 0), (-1, 0, 1), (0, -1, 1), (-1, -1, 0), (-1, 0, -1),
             (0, -1, -1)]
STAR_COIN = list(itertools.product((1, -1), repeat=3))
W_AX, W_FACE, W_COIN = 1, 2, 0
STAR_AXIAL = [(v, W_AX) for v in STAR_AX]
STAR = ([(v, W_AX) for v in STAR_AX] + [(v, W_FACE) for v in STAR_FACE]
        + [(v, W_COIN) for v in STAR_COIN])
TEST_DIRS = [("axis", (1, 0, 0)), ("face", (1, 1, 0)), ("body", (1, 1, 1)),
             ("mixed", (2, 1, 0))]
M6_ANCRE = {"axis": Fraction(4), "face": Fraction(19, 4),
            "body": Fraction(34, 9), "mixed": Fraction(112, 25)}


def len_sq(v):
    return sum(int(x) * int(x) for x in v)


def dot(u, e):
    return sum(int(a) * int(b) for a, b in zip(u, e))


def lean_face_shell():
    """Les douze triples de `def faceShell` (`CL10/Openings.lean`),
    lecture du source — idiome remedy_residuals.py:132 recopie."""
    src = open(os.path.join(ROOT, "LEAN", "CL10", "Openings.lean"),
               encoding="utf-8").read()
    i = src.index("def faceShell")
    blk = src[i:src.index("]", i)]
    return [tuple(int(x) for x in m)
            for m in re.findall(r"\((-?\d+),\s*(-?\d+),\s*(-?\d+)\)", blk)]


def momd(star, e, d):
    """M_d(e) = (sum_v w_v (v.e)^d / |v|^d) / (e.e)^(d/2), exact."""
    acc = Fraction(0)
    for v, w in star:
        acc += Fraction(int(w) * dot(v, e) ** d, len_sq(v) ** (d // 2))
    return acc / Fraction(len_sq(e) ** (d // 2))


def sextic_form(e):
    """15 (e.e)(sum e^4) - 11 sum e^6."""
    ee = len_sq(e)
    s4 = sum(int(x) ** 4 for x in e)
    s6 = sum(int(x) ** 6 for x in e)
    return 15 * ee * s4 - 11 * s6


def main():
    # ---- P1 : l'etoile se rejoue ----
    face_lean = lean_face_shell()
    p1 = (set(face_lean) == {tuple(v) for v in STAR_FACE}
          and len(STAR) == 26
          and sorted({len_sq(v) for v, _ in STAR}) == [1, 2, 3])
    chk("P1 : 26 directions, spectre hopLenSq [1,2,3], les douze "
        "diagonales = def faceShell (Openings.lean) ? %s"
        % ("VRAI" if p1 else "FAUX"), p1)

    # ---- P2 : M2 ≡ 10 et le tenseur 10 delta_ij ----
    m2 = {k: momd(STAR, e, 2) for k, e in TEST_DIRS}
    tens = []
    for i in range(3):
        for j in range(3):
            acc = Fraction(0)
            for v, w in STAR:
                acc += Fraction(int(w) * v[i] * v[j], len_sq(v))
            tens.append((i, j, acc))
    ten_ok = all(acc == (10 if i == j else 0) for i, j, acc in tens)
    p2 = all(v == 10 for v in m2.values()) and ten_ok
    chk("P2 : M_2 ≡ 10 sur les 4 directions (%s) et tenseur exact "
        "sum w v_i v_j / |v|^2 = 10 delta_ij (9 entrees) ? %s"
        % ({k: str(v) for k, v in m2.items()}, "VRAI" if p2 else "FAUX"), p2)

    # ---- P3 : M4 ≡ 6 et l'axial (2, 1, 2/3) ----
    m4 = {k: momd(STAR, e, 4) for k, e in TEST_DIRS}
    axial = {k: momd(STAR_AXIAL, e, 4) for k, e in TEST_DIRS}
    p3 = (all(v == 6 for v in m4.values())
          and axial["axis"] == 2 and axial["face"] == 1
          and axial["body"] == Fraction(2, 3))
    chk("P3 : M_4 ≡ 6 (quartique egalise, ancre Remedy) et axial "
        "rejoue (2, 1, 2/3) : %s ? %s"
        % ({k: str(v) for k, v in axial.items()},
           "VRAI" if p3 else "FAUX"), p3)

    # ---- P4 : M6 livre booke + identite sextique sur {0,1,2}^3 ----
    m6 = {k: momd(STAR, e, 6) for k, e in TEST_DIRS}
    p4v = all(m6[k] == M6_ANCRE[k] for k in M6_ANCRE)
    grille = [e for e in itertools.product((0, 1, 2), repeat=3)
              if e != (0, 0, 0)]
    if SMOKE:
        grille = grille[:8]
    manquants = [e for e in grille
                 if momd(STAR, e, 6) * len_sq(e) ** 3 != sextic_form(e)]
    p4 = p4v and not manquants
    chk("P4 : M_6 = %s (livre booke) et identite sextique "
        "15(e.e)(sum e^4) - 11 sum e^6 verifiee sur %d points de "
        "{0,1,2}^3 (0 manque) ? %s"
        % ({k: str(v) for k, v in m6.items()}, len(grille),
           "VRAI" if p4 else "FAUX"), p4)

    # ---- P5 : les ratios bookes ----
    r_ab = m6["axis"] / m6["body"]
    r_fb = m6["face"] / m6["body"]
    p5 = r_ab == Fraction(18, 17) and r_fb == Fraction(171, 136)
    chk("P5 : ratios anisotropes M6(axis)/M6(body) = %s = 18/17 et "
        "M6(face)/M6(body) = %s = 171/136 ? %s"
        % (r_ab, r_fb, "VRAI" if p5 else "FAUX"), p5)

    data["poids"] = {"axes": W_AX, "faces": W_FACE, "coins": W_COIN}
    data["m2"] = {k: str(v) for k, v in m2.items()}
    data["tenseur2"] = ["%d%d:%s" % (i, j, acc) for i, j, acc in tens]
    data["m4"] = {k: str(v) for k, v in m4.items()}
    data["m4_axial"] = {k: str(v) for k, v in axial.items()}
    data["m6"] = {k: str(v) for k, v in m6.items()}
    data["grille_sextique"] = {"n_points": len(grille),
                               "manquants": [list(e) for e in manquants]}
    data["ratios"] = {"axis_sur_body": str(r_ab), "face_sur_body": str(r_fb)}

    # ---- E_false bookees (attendu FAUX) ----
    e1 = not p4v
    chk("E_false(1) : une valeur M_6 sort du livre (4, 19/4, 34/9, "
        "112/25) ? %s (attendu FAUX)" % ("VRAI" if e1 else "FAUX"), not e1)
    e2 = bool(manquants)
    chk("E_false(2) : un point de la grille sextique manque l'identite ? "
        "%s (attendu FAUX)" % ("VRAI" if e2 else "FAUX"), not e2)
    e3 = not p5
    chk("E_false(3) : un ratio sort de (18/17, 171/136) ? %s "
        "(attendu FAUX)" % ("VRAI" if e3 else "FAUX"), not e3)

    isotrope_d6 = len(set(str(v) for v in m6.values())) == 1
    status = "ETOILE-ISOTROPE-D6" if isotrope_d6 else "ETOILE-SEXTIQUE-CONSIGNEE"
    if not p1:
        status = "MESURE-HORS-CADRE"
    if SMOKE:
        status = "SMOKE-SANS-VERDICT"
    log("statut %s (gardes %d/%d)" % (status,
                                      sum(1 for c_ in checks if c_["pass"]),
                                      len(checks)))
    dump(status if all(c["pass"] for c in checks) else "T0-GARDE-ECHEC")
    return 0 if all(c["pass"] for c in checks) else 1


if __name__ == "__main__":
    sys.exit(main())
