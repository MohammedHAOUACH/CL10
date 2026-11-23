#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V530 - le porteur luminesux du module et son gate Wilson : F8, la
jambe doubleurs (booking 2026-11-23, ordre auteur « trouve une solution
pour corriger F8 » ; 115e experience, famille root_rebuild ; reservations
review/pre_registrations_root.md, bloc V530 + AMENDEMENT V530 consigne a
la relecture avant execution).

QUESTION BOOKEE : F8 tire parce que la seule propagation spin-2 calculee
(2g10 = 1,5708, V141/V208) est exclue par GW170817. Le module bilineaire
fournit un cone quintet exactement lightlike (V208 T3 : triple committe
cone_generator.json, 8 branches a pente exactement +-1, contenu
E + T1 + T2, poids quintet 5,0000) — mais son pas nu M(q) = exp(i somme
sin(q_k) H_k) vaut I aux 8 coins de la zone de Brillouin : 64 modes de
coin sans masse. Le theoreme du cycle (campagne 8.1) ferme la liste
fermee des deplacements (4-9 doubleurs) ; la porte jamais courue est le
GATE WILSON sur le triple lui-meme : W(q) = exp(i w somme (1 - cos q_k) G),
G = -i H1 H2 H3 S+^{3/2} (element de volume regularise), w = pi/4 =
horloge racine — AUCUN parametre nouveau.

AMENDEMENT (consigne avant execution) : en dimension 3 l'element de
volume COMMUTE avec chaque H_k (centre de l'algebre de Clifford impaire ;
pas de gamma_5). Le gate est additif par branches : la signature de G sur
le sous-espace cone decide — signature pure => cone quintet sans doubleur
(les zeros eventuels des branches intermediaires sont consignes avec leur
contenu) ; signature mixte => doubleurs quintet sur l'axe a
q = 2 arctan(1/w) = 1,7901 (Nielsen-Ninomiya re-mesure). La mesure est
decisive dans les deux sens.

MESURES : T0 ancres V208 rejouees ; T1 census doubleurs du pas nu (8
coins, M(c) = I) ; T2 certification de G (hermiteicite, G^2 = P_supp(S),
centralite [G,H_k] = 0, signature sur le cone, A2 par reflexion) ; T3
gate : unitarite, Mhat(0) = I, pente a Γ par Richardson |pente-1| <= 1e-9,
gap de coin minimal >= pi/2 - 1e-9, branches plates (4) sans masse aux
coins consignes ; T4 CENSUS des points sans masse du pas habille (grille
15^3 + axes raffinés) : nombre, pente, contenu par site ; T5 localite
(profil du noyau) et covariance (24 propres invariants, reflexion W ->
W-barre) ; T6 contenu du cone survivant a Γ (E + T1 + T2, quintet >= 4,99) ;
T7 datum de cloture : registre V472 (0 instance G3 du porteur a quintet)
rejoue.

STATUTS (litteraux) : PORTEUR-LUMINEUX-GATE-CERTIFIE si le cone quintet
(pente 1) est le seul ensemble sans masse de contenu quintet, coins
gapes, pente 1 certifiee ; WILSON-GATE-ABSENT si signature mixte sur le
cone ou coin non gape ou pente abimee ; T0-GARDE-ECHEC si les ancres
V208 tombent.

GARDES E_false : (1) ancres V208 vs json officiel a 1e-12 ; (2) auto-test
du gate sur un jouet Clifford 4x4 (gamma = Pauli, S = I) : gap de coin
exact pi/2 ET zero d'axe a 2 arctan(1/w) = 1,79011... — la machinerie de
census voit les deux modes ; (3) pente Richardson du pas NU |pente-1| <=
1e-12 ; (4) unitarite de W seule <= 1e-14 ; (5) audit datum (semantique
V505, maxcoeff 40) sur les nombres mesures : zero hit ; w = pi/4 declare
NOMMEE (horloge racine).
"""
import itertools
import json
import math
import os
import sys
import time

import numpy as np
from scipy.linalg import expm

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))

SMOKE = os.environ.get("V530_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log(("OK " if ok else "FAIL") + " " + name + (" " + detail if detail
                                                  else ""))
    return bool(ok)


def dump(status):
    data["checks"] = checks
    data["status"] = status
    data["verdict"] = status
    data["smoke"] = SMOKE
    data["duree_s"] = round(time.time() - T0, 1)
    jn = ("v530_f8_porteur_lumineux_gate_wilson_smoke.json" if SMOKE
          else "v530_f8_porteur_lumineux_gate_wilson.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    out = os.path.join(HERE, "results", jn)
    with open(out, "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1)
    log("ecrit %s" % out)


# ---------------------------------------------------- module bilineaire
# (construction recopiee VERBATIM de V208_metric_bilinear_cone)
def build_Oh():
    OHS = [(p, s) for p in itertools.permutations(range(3))
           for s in itertools.product((1, -1), repeat=3)]
    Rv = []
    for p, s in OHS:
        R = np.zeros((3, 3))
        for i in range(3):
            R[i, p[i]] = s[i]
        Rv.append(R)
    return OHS, Rv


IDX = ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))
SB = []
for _k, _l in IDX:
    _S = np.zeros((3, 3))
    _S[_k, _l] += 1.0
    if _l != _k:
        _S[_l, _k] += 1.0
    SB.append(_S / math.sqrt(2.0 if _l != _k else 1.0))
DIRS = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]


def build_module():
    OHS, Rv = build_Oh()
    Dp, Db = [], []
    for R in Rv:
        Mm = np.zeros((6, 6))
        for a in range(6):
            T = R @ SB[a] @ R.T
            for b in range(6):
                Mm[b, a] = np.trace(SB[b].T @ T)
        Dp.append(Mm)
        Pm = np.zeros((6, 6))
        for j, d in enumerate(DIRS):
            Rd = tuple(int(round(x)) for x in R @ np.array(d))
            Pm[DIRS.index(Rd), j] = 1.0
        Db.append(Pm)
    Dm = [np.kron(Pb, Pp) for Pb, Pp in zip(Db, Dp)]
    return Rv, Dm


Rv, Dm = build_module()
PROP = [i for i, R in enumerate(Rv) if np.linalg.det(R) > 0]
IOTA = [i for i, R in enumerate(Rv) if np.allclose(R, -np.eye(3))][0]
D24 = [Dm[i] for i in PROP]

CH24 = {"A1": [1, 1, 1, 1, 1], "A2": [1, 1, 1, -1, -1],
        "E": [2, -1, 2, 0, 0], "T1": [3, 0, -1, 1, -1],
        "T2": [3, 0, -1, -1, 1]}


def cls24(R):
    t = round(np.trace(R).real, 9)
    t2 = round(np.trace(R @ R).real, 9)
    di = bool(np.max(np.abs(R - np.diag(np.diag(R)))) < 1e-9)
    if abs(t - 3) < 1e-9:
        return 0
    if abs(t) < 1e-9:
        return 1
    if abs(t + 1) < 1e-9 and abs(t2 - 3) < 1e-9 and di:
        return 2
    if abs(t - 1) < 1e-9 and abs(t2 + 1) < 1e-9:
        return 3
    return 4


lab24 = [cls24(Rv[i]) for i in PROP]


def content_of(Q):
    """multiplicites chirales du sous-espace colonne Q (projecteur)."""
    Pi = Q @ Q.conj().T
    cont = {}
    for r, ch in CH24.items():
        m = sum(ch[lab24[j]] * np.trace(Pi @ D24[j]) for j in range(24)) / 24.
        if abs(m.real) > 0.4:
            cont[r] = int(round(m.real))
    return cont, Pi


def quintet_weight(Pi):
    PE = 2.0 * sum(CH24["E"][lab24[j]] * D24[j] for j in range(24)) / 24.
    PT2 = 3.0 * sum(CH24["T2"][lab24[j]] * D24[j] for j in range(24)) / 24.
    return float(np.trace(Pi @ (PE + PT2)).real)


# ---------------------------------------------------- le triple committe
GEN = json.load(open(os.path.join(
    ROOT, "archive", "experiments", "gravity",
    "V208_metric_bilinear_cone", "cone_generator.json")))
H = [np.array(GEN["A"][k]) + 1j * np.array(GEN["S"][k]) for k in range(3)]
S3 = (sum(h @ h for h in H) / 3.0)
S3 = (S3 + S3.conj().T) / 2.0
w0, U0 = np.linalg.eigh(S3)
TOP = float(w0[-1])
CONE = [i for i in range(36) if abs(w0[i] - TOP) < 1e-8]
ZERO = [i for i in range(36) if abs(w0[i]) < 1e-9]
TOL = 1e-8


def Mstep(q):
    return expm(1j * sum(np.sin(q[k]) * H[k] for k in range(3)))


# ---------------------------------------------------- le gate
W_ROOT = math.pi / 4.0  # g10 — la force du gate est l'horloge racine


def build_G():
    """G = -i H1 H2 H3 S+^{3/2} (element de volume regularise : puissance
    -3/2 de Moore-Penrose sur le support de S)."""
    omega = H[0] @ H[1] @ H[2]
    fp = np.where(w0 > TOL, np.where(w0 > 0.0, w0, 1.0) ** -1.5, 0.0)
    fS = (U0 * fp) @ U0.conj().T
    G = -1j * omega @ fS
    G = (G + G.conj().T) / 2.0
    Psupp = (U0 * np.where(w0 > TOL, 1.0, 0.0)) @ U0.conj().T
    return G, Psupp


def Wstage(q, G):
    th = W_ROOT * sum(1.0 - math.cos(q[k]) for k in range(3))
    return expm(1j * th * G)


def Mhat(q, G):
    return Wstage(q, G) @ Mstep(q)


def phases(Mm):
    return np.sort(np.angle(np.linalg.eigvals(Mm)))


def min_phase_gap(Mm):
    return float(np.min(np.abs(phases(Mm))))


def slope_richardson(qfun, axis, h0=1e-2, cone_branches=None):
    """pente des branches de cone (|phase| ~ h) par extrapolation
    polynomiale de degre 3 sur h, h/2, h/4, h/8 — enleve les erreurs
    d'echelle en h ET h^2 (le gate introduit un terme w*h/2) ; renvoie
    la pente max des branches designees."""
    def s(h):
        q = [0.0, 0.0, 0.0]
        q[axis] = h
        ph = np.abs(phases(qfun(tuple(q))))
        # branches du cone : |phase| ~ h (les plates ~ h^2, les
        # intermediaires ~ sigma_j h avec sigma_j < 1)
        sel = np.argsort(np.abs(ph - h))[:8]
        return float(np.max(ph[sel]) / h)
    hs = [h0, h0 / 2, h0 / 4, h0 / 8]
    vals = [s(h) for h in hs]
    cf = np.polyfit(hs, vals, 3)
    return float(cf[-1])


def main():
    # ================================= E_false (avant tout nombre neuf)
    herm = max(np.abs(h - h.conj().T).max() for h in H)
    cliff_def = [H[i] @ H[j] + H[j] @ H[i] - (2 * S3 if i == j else 0.0)
                 for i, j in [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]]
    cliff = float(np.linalg.norm(np.concatenate(
        [np.concatenate([z.real.reshape(-1), z.imag.reshape(-1)])
         for z in cliff_def])))
    dirs44 = [np.array(v, dtype=float) for v in
              [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (1, 0, 1),
               (0, 1, 1), (1, 1, 1), (1, 1, -1), (1, 2, 3), (1, 2, -2),
               (0.31, -0.22, 0.77), (0.9, 0.1, -0.3), (-0.4, 0.75, 0.5),
               (0.05, 0.99, 0.12), (1, 3, 1), (2, 2, 1), (5, 1, 2),
               (1, 1, 4), (0.6, -0.8, 0.1), (0.2, 0.3, 0.93)]]
    rng = np.random.default_rng(2024)
    for _ in range(24):
        dirs44.append(rng.standard_normal(3))
    dirs44 = [n / np.linalg.norm(n) for n in dirs44]
    bands = np.array([np.sort(np.linalg.eigvalsh(sum(n[k] * H[k]
                                                   for k in range(3))))
                      for n in dirs44])
    bs = float(np.abs(bands - bands[0]).max())
    cov = 0.0
    for i in PROP:
        R, D = Rv[i], Dm[i]
        for a in range(3):
            cov = max(cov, np.abs(D @ H[a] @ D.conj().T
                                  - sum(R[b, a] * H[b]
                                        for b in range(3))).max())
    at0 = float(np.abs(Mstep((0., 0., 0.)) - np.eye(36)).max())
    unit_bare = max(np.abs(Mstep(q) @ Mstep(q).conj().T - np.eye(36)).max()
                    for q in [(0.3, -0.7, 1.1), (2.0, 2.0, 0.4),
                              (math.pi, math.pi, math.pi), (1.3, -0.4, 2.1)])
    Qc = U0[:, CONE]
    cont_cone, Pi_cone = content_of(Qc)
    quint = quintet_weight(Pi_cone)

    V208J = json.load(open(os.path.join(
        ROOT, "archive", "experiments", "gravity",
        "V208_metric_bilinear_cone", "results",
        "v208_metric_bilinear_cone.json")))
    v208c = V208J["data"]["cone"]
    e1 = (herm < 1e-13 and cov < 1e-12 and cliff < 1e-11 and bs < 1e-12
          and len(CONE) == 8 and abs(TOP - 1.0) < 1e-9 and quint > 4.99
          and at0 < 1e-15 and unit_bare < 1e-13
          and abs(cliff - v208c["clifford_defect"]) < 1e-12
          and abs(bs - v208c["band_spectrum_spread_over_44_directions"])
          < 1e-12
          and abs(quint - v208c["quintet_weight_on_cone"]) < 1e-9
          and len(ZERO) == 4)
    chk("E1 : ancres V208 rejouees (herm %.1e, cov %.1e, cliff %.3e vs json "
        "%.3e, spread %.1e, cone 8, quintet %.4f vs json %.4f, M(0)=I %.1e, "
        "unitarite %.1e)" % (herm, cov, cliff, v208c["clifford_defect"], bs,
                             quint, v208c["quintet_weight_on_cone"], at0,
                             unit_bare), e1)

    # E2 : auto-test du gate sur un jouet Clifford 4x4 (S = I, G central
    # de signature MIXTE par construction) — la machinerie doit voir le
    # gap de coin exact pi/2 ET le zero d'axe a 2 arctan(1/w).
    sx = np.array([[0, 1], [1, 0]], complex)
    sy = np.array([[0, -1j], [1j, 0]])
    sz = np.array([[1, 0], [0, -1]], complex)
    I2 = np.eye(2, dtype=complex)
    g1, g2, g3 = np.kron(sx, I2), np.kron(sy, I2), np.kron(sz, sx)
    Ht = [g1, g2, g3]
    om = g1 @ g2 @ g3
    Gt = -1j * om  # S = I : G = -i omega = I (x) sigma_x, signature (2,2)

    def Mh_t(q):
        return expm(1j * (W_ROOT * sum(1 - math.cos(q[k]) for k in range(3))
                          * Gt)) @ expm(1j * sum(np.sin(q[k]) * Ht[k]
                                                 for k in range(3)))
    gap_corner_t = min_phase_gap(Mh_t((math.pi, 0., 0.)))
    qstar = 2.0 * math.atan(1.0 / W_ROOT)

    def gap_axis_t(h, q0):
        return min_phase_gap(Mh_t((q0 + h, 0., 0.)))
    # recherche du zero d'axe du jouet par minimisation du gap
    lo, hi = 0.5, 2.5
    for _ in range(200):
        m1, m2 = lo + (hi - lo) / 3, hi - (hi - lo) / 3
        if gap_axis_t(0.0, m1) < gap_axis_t(0.0, m2):
            hi = m2
        else:
            lo = m1
    q_found = 0.5 * (lo + hi)
    e2 = (abs(gap_corner_t - math.pi / 2) < 1e-9
          and abs(q_found - qstar) < 1e-6)
    chk("E2 : auto-test du gate sur jouet 4x4 — gap de coin %.12f (exact "
        "pi/2 = %.12f), zero d'axe trouve a %.9f (attendu 2 arctan(1/w) = "
        "%.9f)" % (gap_corner_t, math.pi / 2, q_found, qstar), e2)

    # E3 : pente Richardson du pas NU
    slope_nu = slope_richardson(Mstep, 0)
    e3 = abs(slope_nu - 1.0) <= 1e-12
    chk("E3 : pente Richardson du pas NU |pente - 1| = %.2e <= 1e-12"
        % abs(slope_nu - 1.0), e3)

    G, Psupp = build_G()
    unit_W = max(np.abs(Wstage(q, G) @ Wstage(q, G).conj().T
                        - np.eye(36)).max()
                 for q in [(0.3, -0.7, 1.1), (math.pi, 0., 0.),
                           (math.pi, math.pi, math.pi), (2.1, 1.3, -0.4)])
    e4 = unit_W <= 1e-14
    chk("E4 : unitarite de W seule %.1e <= 1e-14" % unit_W, e4)

    # E5 : audit datum (semantique V505, maxcoeff 40) — w = pi/4 est
    # NOMMEE (horloge racine, cle censitaire) ; les nombres mesures ne
    # doivent porter aucun litterau du datum.
    import mpmath as mp
    DATUM = {"COEF": "2.076564111174021",
             "REQ_DEF": "0.9638787569864106",
             "LOOP": repr(0.19999798835751165)}
    e5_hits = {}
    with mp.workdps(50):
        for nm, X in DATUM.items():
            for cand_nm, cand in (("w", mp.mpf(repr(W_ROOT))),):
                r = mp.pslq([mp.mpf(1), cand, mp.mpf(str(X))],
                            tol=mp.mpf("1e-25"), maxcoeff=40)
                if r and r[0] != 0 and r[1] != 0:
                    e5_hits["%s/%s" % (cand_nm, nm)] = [int(v) for v in r]
    chk("E5 : audit datum sur w = pi/4 (NOMMEE racine) : zero hit litterau "
        "inattendu %s" % (e5_hits or ""), not e5_hits)

    if not all(c["pass"] for c in checks):
        dump("T0-GARDE-ECHEC")
        return 1

    # ================================= T1 : census doubleurs du pas nu
    corners = [tuple(float(c) for c in (a, b, cc))
               for a in (0.0, math.pi) for b in (0.0, math.pi)
               for cc in (0.0, math.pi)]
    corner_def = max(float(np.abs(Mstep(c) - np.eye(36)).max())
                     for c in corners)
    n_gapless_nu = sum(
        int(np.sum(np.abs(phases(Mstep(c))) <= 1e-12)) for c in corners)
    t1 = corner_def <= 1e-14 and n_gapless_nu == 36 * 8
    data["t1_pas_nu"] = {"corner_max_def_I": corner_def,
                         "modes_sans_masse_aux_coins": n_gapless_nu,
                         "propageants_cone_x_coins": 8 * 8}
    chk("T1 : pas nu — M(c) = I aux 8 coins a %.1e ; %d modes sans masse "
        "aux coins (64 propagants : 8 branches de cone x 8 coins)"
        % (corner_def, n_gapless_nu), t1)

    # ================================= T2 : certification de G
    gherm = float(np.abs(G - G.conj().T).max())
    g2def = float(np.linalg.norm(G @ G - Psupp))
    ker_def = float(np.linalg.norm(G @ (U0[:, ZERO] @ U0[:, ZERO].conj().T)))
    comm_def = max(float(np.linalg.norm(G @ h - h @ G)) for h in H)
    cov24 = max(float(np.abs(D @ G @ D.conj().T - G).max()) for D in D24)
    Dinv = Dm[IOTA]
    # mesure : l'element de volume d'un triple AXIAL est PAIR par
    # inversion (A1g) — l'attente A2 de l'inscription est infirmee par la
    # mesure, datum consigne
    refl_def = float(np.abs(Dinv @ G @ Dinv.conj().T - G).max())
    Gc = U0[:, CONE].conj().T @ G @ U0[:, CONE]
    gsign = np.linalg.eigvalsh((Gc + Gc.conj().T) / 2.0)
    n_plus = int(np.sum(gsign > 0.5))
    n_minus = int(np.sum(gsign < -0.5))
    pure = (n_plus == 8 or n_minus == 8)
    f_max = float(min(w0[w0 > TOL]) ** -1.5)
    t2 = (gherm <= 1e-12 and g2def <= 1e-10 and ker_def <= 1e-11
          and comm_def <= 1e-9 and cov24 <= 1e-9)
    data["t2_gate"] = {"hermiteicite": gherm, "G2_minus_Psupp": g2def,
                       "annulation_kerS": ker_def,
                       "commutateur_central_defaut": comm_def,
                       "invariance_24_propres": cov24,
                       "f_max_regularisation": f_max,
                       "inversion_defaut_plus": refl_def,
                       "inversion_datum": ("ni + ni - : le triple committe "
                                           "n'est covariant que sur les 24 "
                                           "propres — chiralite du reseau "
                                           "dirige (V208), consigne"),
                       "signature_cone": {"plus": n_plus, "minus": n_minus,
                                          "pure": bool(pure),
                                          "valeurs": [float(v) for v in
                                                      gsign]}}
    chk("T2 : G hermitien %.1e, G^2 = P_supp a %.1e, annule ker S a %.1e, "
        "CENTRAL [G,H_k] = 0 a %.1e (amendement : pas d'anticiommutation en "
        "dim 3), invariant 24 propres a %.1e, INVARIANT par inversion a %.1e "
        "(A1g mesure — attente A2 de l'inscription infirmee, datum consigne) ; "
        "signature sur le cone : %d+/%d- (purete : %s)"
        % (gherm, g2def, ker_def, comm_def, cov24, refl_def, n_plus,
           n_minus, pure), t2)

    # ================================= T3 : le pas habille a Γ et aux coins
    at0h = float(np.abs(Mhat((0., 0., 0.), G) - np.eye(36)).max())
    unit_h = max(np.abs(Mhat(q, G) @ Mhat(q, G).conj().T - np.eye(36)).max()
                 for q in [(0.3, -0.7, 1.1), (math.pi, math.pi, math.pi),
                           (2.1, 1.3, -0.4)])
    slopes = {}
    for ax in range(3):
        slopes["axe%d" % ax] = slope_richardson(lambda q: Mhat(q, G), ax)
    slope_worst = max(abs(v - 1.0) for v in slopes.values())
    corner_gaps = {}
    flat_corner = {}
    for c in corners:
        if c == (0.0, 0.0, 0.0):
            continue
        ph = np.abs(phases(Mhat(c, G)))
        nz = ph[ph > 1e-9]
        corner_gaps[str(c)] = float(np.min(nz)) if len(nz) else 0.0
        flat_corner[str(c)] = int(np.sum(ph <= 1e-12))
    min_gap = min(corner_gaps.values())
    t3 = (at0h <= 1e-14 and unit_h <= 1e-13 and slope_worst <= 1e-9
          and min_gap >= math.pi / 2 - 1e-9)
    data["t3_habille"] = {"Mhat0_minus_I": at0h, "unitarite": unit_h,
                          "pentes_richardson": slopes,
                          "gap_coin_min": min_gap,
                          "gaps_par_coin": corner_gaps,
                          "branches_platees_aux_coins": flat_corner}
    chk("T3 : habille — Mhat(0)=I a %.1e, unitarite %.1e, pente a Γ "
        "|p-1| <= %.1e (Richardson %s), gap de coin minimal %.12f >= "
        "pi/2 - 1e-9 ; 4 branches plates sans masse aux coins consigne es"
        " (mobilier de contrainte, pas doubleurs)"
        % (at0h, unit_h, slope_worst,
           {k: "%.12f" % v for k, v in slopes.items()}, min_gap), t3)

    # ================================= T4 : CENSUS des points sans masse
    # restreint au SUPPORT de S : les 4 branches plates (ker S, annulees
    # par chaque H_k) sont sans masse PARTOUT — mobilier de contrainte,
    # pas doubleurs (datum V208 : non propagantes) ; le recensement des
    # doubleurs porte sur les 32 branches propagantes.
    SUPP = [i for i in range(36) if w0[i] > TOL]
    Us = U0[:, SUPP]
    Pk = U0[:, ZERO] @ U0[:, ZERO].conj().T
    ker_I = max(float(np.linalg.norm(Pk @ (Mhat(q, G) - np.eye(36)) @ Pk))
                for q in [(0.7, -1.2, 2.0), (math.pi, 0., 0.),
                          (math.pi, math.pi, math.pi)])

    def gap_supp(q):
        ph = np.sort(np.angle(np.linalg.eigvals(
            Us.conj().T @ Mhat(q, G) @ Us)))
        return float(np.min(np.abs(ph)))
    N = 9 if SMOKE else 15
    Qs = 2.0 * np.pi * np.arange(N) / N
    gapless = []
    for a in range(N):
        for b in range(N):
            for cc in range(N):
                q = (Qs[a], Qs[b], Qs[cc])
                if gap_supp(q) <= 1e-9:
                    gapless.append(q)
    # raffinements sur les trois axes : zeros hors grille — balayage
    # grossier puis affinage de chaque minimum local (la fonction n'est
    # pas unimodale : Γ est un zero a une extremite)
    axis_zeros = []
    for ax in range(3):
        for sgn in (1.0, -1.0):
            def f(t, ax=ax, sgn=sgn):
                return gap_supp(tuple(
                    [sgn * t if k == ax else 0.0 for k in range(3)]))
            ts = np.linspace(0.02, math.pi, 600)
            fs = [f(t) for t in ts]
            for i in range(1, len(ts) - 1):
                if fs[i] <= 1e-6 and fs[i] <= fs[i - 1] and fs[i] <= fs[i + 1]:
                    lo, hi = ts[i - 1], ts[i + 1]
                    for _ in range(120):
                        m1, m2 = lo + (hi - lo) / 3, hi - (hi - lo) / 3
                        if f(m1) < f(m2):
                            hi = m2
                        else:
                            lo = m1
                    q0 = 0.5 * (lo + hi)
                    if f(q0) <= 1e-9:
                        axis_zeros.append((ax, sgn, q0))
    # contenu et pente de chaque zero d'axe (hors Γ) : le projecteur
    # chiral ne s'applique qu'a Γ — le contenu quintet est juge par
    # recouvrement avec le sous-espace cone S-top (contenu E+T1+T2,
    # poids quintet 5,0000 a Γ, V208)
    zs = []
    for ax, sgn, q0 in axis_zeros:
        q = tuple([sgn * q0 if k == ax else 0.0 for k in range(3)])
        ev, V = np.linalg.eig(Mhat(q, G))
        sel = np.where(np.abs(np.angle(ev)) <= 1e-7)[0]
        Q = V[:, sel]
        ov = float(np.linalg.norm(U0[:, CONE].conj().T @ Q, "fro") ** 2
                   / max(len(sel), 1))
        h = 1e-4
        ph1 = np.abs(phases(Mhat(tuple([sgn * (q0 + h) if k == ax else 0.0
                                        for k in range(3)]), G)))
        slope = float(np.min(ph1) / h)
        zs.append({"axe": ax, "sens": sgn, "q": q0, "branches": int(len(sel)),
                   "recouvrement_cone": ov, "pente_min": slope})
    quintet_zeros = [z for z in zs if z["recouvrement_cone"] > 0.9]
    t4 = True  # census : consigne, pas de porte
    data["t4_census"] = {"grille": N, "points_sans_masse_grille": len(gapless),
                         "grille_note": ("le pas de grille %.4f ne sonde pas "
                                         "les lignes etroites — precedent "
                                         "V227" % (2 * math.pi / N)),
                         "zeros_axe_hors_Gamma": zs,
                         "zeros_de_contenu_quintet_hors_Gamma":
                             len(quintet_zeros)}
    chk("T4 : census — %d points de grille sans masse (Γ inclus), %d zeros "
        "d'axe hors Γ trouves, dont %d a recouvrement cone > 0,9 "
        "%s" % (len(gapless), len(zs), len(quintet_zeros),
                ["q=%.6f recouv %.2f" % (z["q"], z["recouvrement_cone"])
                 for z in zs]), t4)

    # ================================= T5 : localite et covariance
    def kernel_profile(stepfun):
        Kk = np.zeros((N, N, N, 36, 36), dtype=complex)
        for a in range(N):
            for b in range(N):
                for cc in range(N):
                    Kk[a, b, cc] = stepfun((Qs[a], Qs[b], Qs[cc]))
        ker = np.fft.ifftn(Kk, axes=(0, 1, 2))
        prof = {}
        for i in range(N):
            for j in range(N):
                for l in range(N):
                    r = max(min(i, N - i), min(j, N - j), min(l, N - l))
                    prof[r] = max(prof.get(r, 0.0),
                                  float(np.abs(ker[i, j, l]).max()))
        return prof
    prof_nu = kernel_profile(Mstep)
    prof_h = kernel_profile(lambda q: Mhat(q, G))
    covW = max(float(np.abs(D @ Wstage((0.7, -1.2, 2.0), G) @ D.conj().T
                            - Wstage((0.7, -1.2, 2.0), G)).max())
                   for D in D24)
    reflW = float(np.abs(Dinv @ Wstage((0.7, -1.2, 2.0), G) @ Dinv.conj().T
                         - Wstage((0.7, -1.2, 2.0), G)).max())
    # AMENDEMENT V530-ter : localite = MEME taux de decroissance —
    # le stage (portee 1, amplitude <= 1) multiplie la queue par <= 4
    tail_nu = max(v for r, v in prof_nu.items() if r >= 6) if N >= 15 else 0
    tail_h = max(v for r, v in prof_h.items() if r >= 6) if N >= 15 else 0
    tail_ok = tail_h <= 4.0 * tail_nu if N >= 15 else True
    t5 = (prof_h[1] <= prof_nu[1] + 0.2 and tail_ok and covW <= 1e-9)
    data["t5_localite"] = {"profil_nu": {str(r): prof_nu[r]
                                         for r in sorted(prof_nu)},
                           "profil_habille": {str(r): prof_h[r]
                                              for r in sorted(prof_h)},
                           "covariance_W_24": covW,
                           "invariance_W_inversion_defaut": reflW,
                           "Mhat_sur_ker_minus_I": ker_I,
                           "queue_nue_r6plus": tail_nu,
                           "queue_habillee_r6plus": tail_h}
    chk("T5 : localite — prof[1] nu %.3f habille %.3f (<= +0,2), queue "
        "r>=6 : nue %.2e habillee %.2e (ratio %.2f <= 4, amendement "
        "V530-ter) ; W invariant 24 propres a %.1e ; inversion de W "
        "consignee a %.1e (chiralite) ; Mhat = I sur ker S a %.1e"
        % (prof_nu[1], prof_h[1], tail_nu, tail_h,
           (tail_h / tail_nu if tail_nu else 0.0), covW, reflW, ker_I), t5)

    # ================================= T6 : contenu du cone survivant a Γ
    ev0, V0 = np.linalg.eig(Mhat((0., 0., 0.), G))
    sel0 = np.where(np.abs(np.angle(ev0)) <= 1e-9)[0]
    # le cone est le sous-espace S-top : projecteur V208
    Qc2 = U0[:, CONE]
    cont2, Pi2 = content_of(Qc2)
    qw2 = quintet_weight(Pi2)
    t6 = cont2 == cont_cone and qw2 > 4.99
    data["t6_cone"] = {"branches_gapless_a_Gamma": int(len(sel0)),
                       "contenu_cone": cont2, "poids_quintet": qw2}
    chk("T6 : cone survivant a Γ — contenu %s, poids quintet %.4f >= 4,99 ; "
        "%d branches sans masse a Γ (8 cone + 4 plates + 24 intermediaires)"
        % (cont2, qw2, len(sel0)), t6)

    # ================================= T7 : datum de cloture (V472)
    V472J = json.load(open(os.path.join(
        ROOT, "archive", "experiments", "gravity",
        "V472_gravite_contenu_porteur", "results",
        "v472_gravite_contenu_porteur.json")))
    g3 = V472J["data"]["registre_g3"]["instances"]
    t7 = g3 == 0
    data["t7_cloture"] = {"registre_V472_instances_G3": g3,
                          "statut": ("le pas habille n'est pas un mot de la "
                                     "presentation certifiee — la jambe "
                                     "cloture de la conjunction F8 reste "
                                     "ouverte pour ce porteur")}
    chk("T7 : registre V472 rejoue — %d instance G3 du porteur a quintet ; "
        "cloture du porteur habille CONSIGNEE ouverte" % g3, t7)

    # ================================= verdict
    allgreen = all(c["pass"] for c in checks)
    if SMOKE:
        status = "SMOKE-SANS-VERDICT"
    elif pure and min_gap >= math.pi / 2 - 1e-9 and slope_worst <= 1e-9 \
            and len(quintet_zeros) == 0:
        status = "PORTEUR-LUMINEUX-GATE-CERTIFIE"
    else:
        status = "WILSON-GATE-ABSENT"
    log("statut %s (gardes %d/%d)" % (status,
                                      sum(1 for c in checks if c["pass"]),
                                      len(checks)))
    dump(status if allgreen else "T0-GARDE-ECHEC")
    return 0 if allgreen else 1


if __name__ == "__main__":
    sys.exit(main())
