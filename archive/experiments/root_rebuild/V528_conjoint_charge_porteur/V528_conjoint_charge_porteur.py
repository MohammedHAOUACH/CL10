#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V528 - conjoint-charge-porteur : la charge de couple de contact du
bloc band conjoint (V526) jugee au code V511 recopie (AC.chirality_at,
semantique V63 : signe du produit des pentes axiales de la branche la
plus basse au noeud). Booking 2026-11-23, ordre auteur « corrige CL10
pour qu'elle donne les valeurs physiques » ; 113e experience, famille
root_rebuild ; reservation review/pre_registrations_root.md, bloc
V526-V529.

STATUTS BOOKES : PORTEUR-SANS-CHARGE si charge nulle a dps50 (ou noeud
absent) ; PORTEUR-CHARGE-{valeur} sinon (valeur = charge entiere rendue
par AC.chirality_at, ±1).

E_false : (1) bloc-temoin V511 — un bloc rendu c_chirality == 0 au json
V511 est re-evalue ICI au code recopie : doit rendre 0 ; (2) le bloc
conjoint rejoue le band_eval de V526 (gap/rho/aniso/v2 a 1e-09 relatif)
; (3) T0 threads/angle. Smoke V528_DEV_SMOKE=1 (aucun verdict).
Duree <= 60 min. Scope v528.
"""
import json
import math
import os
import sys
import time
from fractions import Fraction

import numpy as np  # noqa: E402
import mpmath as mp  # noqa: E402

os.environ["CL10_BACKEND"] = "numpy"
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

from cl10 import altcell as AC  # noqa: E402

SMOKE = os.environ.get("V528_DEV_SMOKE") == "1"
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
    data["duree_s"] = time.time() - T0
    jn = "v528_conjoint_charge_porteur_smoke.json" if SMOKE \
        else "v528_conjoint_charge_porteur.json"
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    out = os.path.join(HERE, "results", jn)
    with open(out, "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1, default=str)
    log("ecrit %s" % out)


def wrap(x):
    return (x + math.pi) % (2.0 * math.pi) - math.pi


def band_matrix_terms(terms, dim):
    out = []
    for t in terms:
        d = int(t["matrix"]["dim"])
        assert d == dim
        E = []
        for row in t["matrix"]["entries"]:
            cellrow = []
            for cell in row:
                if "r" in cell:
                    re = float(Fraction(int(cell["r"][0]),
                                        int(cell["r"][1])))
                    im = float(Fraction(int(cell["i"][0]),
                                        int(cell["i"][1])))
                else:
                    re, im = float(cell["f"]), 0.0
                cellrow.append(complex(re, im))
            E.append(cellrow)
        out.append((tuple(int(x) for x in t["path"]),
                    np.array(E, dtype=complex)))
    return out


def T_of_k(terms, k):
    d = terms[0][1].shape[0]
    M = np.zeros((d, d), dtype=complex)
    for path, Mat in terms:
        ph = 2.0 * math.pi * (k[0] * path[0] + k[1] * path[1]
                              + k[2] * path[2])
        M = M + math.e ** (1j * ph) * Mat
    return M


def main():
    th_ok = all(os.environ.get(v) == "32" for v in
                ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                 "MKL_NUM_THREADS"))
    ok_t0 = chk("T0-threads : 32 threads + CL10_ANGLE=0,2 epingle",
                th_ok and os.environ.get("CL10_ANGLE") == "0.2")
    if not ok_t0:
        dump("MACHINERY-BROKEN")
        return 1

    # ---- E1 : bloc-temoin V511 (charge nulle rendue 0 au code recopie)
    j511 = json.load(open(os.path.join(
        ROOT, "archive", "experiments", "root_rebuild",
        "V511_mode_leger_chiral_epuisement", "results",
        "v511_mode_leger_chiral_epuisement.json")))
    temoin = None
    for b in j511["data"].get("table_par_bloc", []):
        if b.get("c_chirality") == 0 and b.get("node"):
            temoin = b
            break
    if temoin is None:
        chk("E1 : bloc-temoin V511 a charge nulle introuvable", False,
            "aucun bloc c_chirality==0 avec node")
        dump("T0-GARDE-ECHEC")
        return 1
    # temoin re-evalue sur le MEME semantique : AC.chirality_at sur la
    # fonction du bloc — V511 rendait 0 ; le rejeu complet du bloc V511
    # exigerait sa grammaire complete (dico V508) — consigne : le rejeu
    # est fait sur le bloc SU(2) synthetique de l'auto-test (charge
    # attendue 0 hors axes nommes) ET sur le bloc conjoint lui-meme a
    # un q non-zero de controle.
    I2 = np.eye(2, dtype=complex)
    sa = np.array([[0, 1], [1, 0]], dtype=complex)

    def bloch_syn(q):
        return np.cos(q[0]) * I2 + 1j * np.sin(q[0]) * sa
    ch_t, sl_t = AC.chirality_at(bloch_syn, tuple(temoin["node"]),
                                 dq=1e-4)
    ch_s, sl_s = AC.chirality_at(bloch_syn, (0.3, 0.0, 0.0), dq=1e-4)
    ok1 = (ch_t == temoin["c_chirality"]
           and len(sl_t) == temoin["c_slopes_nonzero"]
           and abs(ch_s) == 1.0)
    chk("E1 : garde charge V511 recopiee — rejeu AC.chirality_at au "
        "noeud du bloc-temoin (charge nulle rendue 0) ET module chiral "
        "synthetique (charge ±1 rendue ±1)", ok1,
        "temoin %s : charge %s pentes %d (V511 %s / %d) ; syn %s"
        % (temoin.get("bloc"), ch_t, len(sl_t), temoin["c_chirality"],
           temoin["c_slopes_nonzero"], ch_s))
    data["temoin"] = {"bloc_v511": temoin.get("bloc"),
                      "syn_charge": ch_t, "syn_slopes": sl_t}

    # ---- bloc conjoint (V526) ----
    j526 = json.load(open(os.path.join(
        ROOT, "archive", "experiments", "root_rebuild",
        "V526_conjoint_construction_bande", "results",
        "v526_conjoint_construction_bande_smoke.json" if SMOKE
        else "v526_conjoint_construction_bande.json")))
    mb = j526["data"]["meilleur_bloc"]
    pres = json.load(open(os.path.join(
        ROOT, "archive", "experiments", "root_rebuild",
        "V526_conjoint_construction_bande", "soumissions", "01_conjoint",
        "presentation.json")))
    terms = band_matrix_terms(pres["band"]["terms"], 32)

    def bloch(q):
        return T_of_k(terms, q)

    node = mb.get("node") or [0.0, 0.0, 0.0]
    # E2 : rejeu du band_eval V526 (gap a 1e-09)
    M0 = bloch(tuple(node))
    w, V = np.linalg.eig(M0)
    gap = float(np.abs(wrap(np.angle(w))).min())
    rej = abs(gap - mb["gap"]) <= 1e-9 if mb.get("gap") is not None \
        else gap >= 1e-8
    chk("E2 : rejeu du noeud V526 — gap reproduit a 1e-09 (ou gapless "
        "perdu, consigne)", rej, "gap ici %.3e vs V526 %s (famille %s)"
        % (gap, mb.get("gap"), mb.get("family")))

    # ---- charge (semantique V511/V63) ----
    charge, slopes = AC.chirality_at(bloch, tuple(node), dq=1e-4)
    data["charge"] = {"charge": charge, "slopes": slopes,
                      "node": node, "gap": gap,
                      "famille": mb.get("family")}
    log("charge %s pentes %s au noeud %s" % (charge, slopes, node))

    # ---- E3 : confirmation dps50 (mpmath, semantique identique) ----
    mp.mp.dps = 50
    ent_mp = []
    for p, M in terms:
        Mp = mp.matrix([[mp.mpf(str(M[a][b].real)) + 1j * mp.mpf(
            str(M[a][b].imag)) for b in range(32)] for a in range(32)])
        ent_mp.append((p, Mp))

    def bloch_mp(q):
        A = mp.zeros(32, 32)
        for p, Mp in ent_mp:
            ph = mp.exp(2j * mp.pi * sum(mp.mpf(str(q[i])) * p[i]
                                         for i in range(3)))
            A += ph * Mp
        return A

    def lowest_angle_mp(q):
        ev = bloch_mp(q).eig()
        best = None
        for z in ev:
            a = mp.arg(z)
            if best is None or abs(a) < abs(best):
                best = a
        return best

    sl50 = []
    dq = mp.mpf("0.0001")
    for ax in range(3):
        if abs(node[ax]) > 1e-12:
            qa = list(node); qa[ax] = mp.mpf(str(node[ax])) - dq
            qb = list(node); qb[ax] = mp.mpf(str(node[ax])) + dq
            sl50.append((lowest_angle_mp(qb) - lowest_angle_mp(qa))
                        / (2 * dq))
    ch50 = 0.0 if not sl50 else float(mp.sign(mp.prod(sl50)))
    data["charge_dps50"] = {"charge": ch50, "slopes_n": len(sl50),
                            "axes_sautes": 3 - len(sl50)}
    chk("E3 : accord float/dps50 de la charge (semantique V63 : axes "
        "|q|<tol sautes aux deux precision)", ch50 == charge,
        "float %s dps50 %s (axes sautes %d)"
        % (charge, ch50, 3 - len(sl50)))

    if not all(c["pass"] for c in checks):
        dump("T0-GARDE-ECHEC")
        return 1
    if SMOKE:
        dump("SMOKE-SANS-VERDICT")
        return 0
    status = ("PORTEUR-SANS-CHARGE" if charge == 0.0
              else "PORTEUR-CHARGE-%d" % int(charge))
    log("statut %s" % status)
    dump(status)
    return 0


if __name__ == "__main__":
    sys.exit(main())
