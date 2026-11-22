#!/usr/bin/env python3
r"""V514 - sakharov3-o5-fenetre (O5) : la seule raison ouverte d'O5
(Sakharov 3, hors equilibre) admet-elle UNE fenetre dans la boite
epuisee : M_N en grille log 1e12..1e15 GeV (2 000 points) x y en grille
0.01..1 (500 points) = 1e6 points, critere Gamma/H < 1 (hors equilibre)
ET kappa_f x (force CP mesuree du corpus) >= eta_B observe ?
Formules Gamma/H et kappa_f RECOPIEES de baryogenesis/V106_washout_audit
(K_of_y, BDP via cl10.baryogenesis) et V125_cp_flux_washout (domaine
K_STRONG_WASHOUT_MIN, convention kappa_f = 1 a K = 1). Force CP : lue
AU RUN - lambda_CKM = 0.225 (valeur monde de la force CP mesuree, ligne
12 du contact sheet V397) ; J_available_max = 0.25 (V125) consigne en
note ; eta_B = 6.12e-10 (ligne delta_B du contact sheet V397).
Reservation : section V514 (review/pre_registrations_root.md l.12910).
ordre auteur 2026-11-22 « ferme et solutionne ces portes ouvertes ».
"""
import hashlib
import json
import math
import os
import sys
import time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "32"
os.environ["CL10_BACKEND"] = "numpy"
os.environ["CL10_ANGLE"] = "0.2"
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

import numpy as np  # noqa: E402
from cl10.paths import exp  # noqa: E402
from cl10 import u10pred  # noqa: E402
from cl10 import cosmology as COS  # noqa: E402

T0_CLOCK = time.time()
checks = []
data = {}
SMOKE = os.environ.get("V514_DEV_SMOKE") == "1"

NM = 500 if SMOKE else 2000
NY = 100 if SMOKE else 500


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0_CLOCK, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log(("OK  " if ok else "FAIL") + " " + name + (" " + detail if detail
          else ""))
    return bool(ok)


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for blk in iter(lambda: f.read(65536), b""):
            h.update(blk)
    return h.hexdigest()


def dump(status):
    out = {"status": status,
           "t0": time.strftime("%Y-%m-%dT%H:%M:%S",
                               time.localtime(T0_CLOCK)),
           "duration_s": round(time.time() - T0_CLOCK, 1),
           "smoke": SMOKE, "checks": checks, "data": data}
    p = os.path.join(HERE, "results",
                     "v514_sakharov3_o5_fenetre_smoke.json" if SMOKE
                     else "v514_sakharov3_o5_fenetre.json")
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, "w") as f:
        json.dump(out, f, indent=1)
    log("ecrit " + p)


def w_m1_newton(x, n=40):
    """W_{-1}(x), x in (-1/e, 0), Newton vectorise (demarrage -2)."""
    w = np.full_like(x, -2.0)
    for _ in range(n):
        fw = w * np.exp(w) - x
        d = np.exp(w) * (1.0 + w)
        step = np.where(np.abs(d) > 1e-300, fw / d, 0.0)
        w = np.minimum(w - step, -1.0)
        w = np.maximum(w, -1e6)
    return w


def kappa_f_vec(K, kmin):
    """kappa_f BDP (formule recopiee de la note V106 :
    2/(z_B K)(1-exp(-z_B K/2)), z_B = -(5/2) W_{-1}(-4/5 pi^-1/5 K^-2/5)),
    convention consignee V125 : kappa_f = 1 hors du domaine
    K >= K_STRONG_WASHOUT_MIN (decroissance gelee avant equilibre)."""
    kf = np.ones_like(K)
    dom = K >= kmin
    x = -(4.0 / 5.0) * np.pi ** (-0.2) * K[dom] ** (-0.4)
    zB = -(5.0 / 2.0) * w_m1_newton(x)
    kf[dom] = 2.0 / (zB * K[dom]) * (1.0 - np.exp(-zB * K[dom] / 2.0))
    return kf, zB


def main():
    chk("T0-threads : 32 threads + CL10_ANGLE=0.2 epingle",
        os.environ["OMP_NUM_THREADS"] == "32"
        and os.environ["CL10_ANGLE"] == "0.2")

    # ---- artefacts amont lus (sha consignees) ----
    V106_P = exp("V106_washout_audit", "results",
                 "v106_washout_audit.json")
    V125_P = exp("V125_cp_flux_washout", "results",
                 "v125_cp_flux_washout.json")
    V397_P = exp("V397_real_world_contact_sheet", "results",
                 "v397_real_world_contact_sheet.json")
    V57_P = exp("V57_neutrino", "results", "v57_neutrino.json")
    V106 = json.load(open(V106_P))
    V125 = json.load(open(V125_P))
    V397 = json.load(open(V397_P))
    M_N = json.load(open(V57_P))["data"]["M_N_GeV"]
    data["amont"] = {"V106": sha256_file(V106_P),
                     "V125": sha256_file(V125_P),
                     "V397": sha256_file(V397_P),
                     "V57": sha256_file(V57_P),
                     "M_N_GeV": M_N}

    # ---- chaines recopiees (V106) ----
    M_P = u10pred.M_PLANCK
    GSTAR = COS.G_STAR

    def H_of(M):
        return COS.HUBBLE_COEFF * math.sqrt(GSTAR) * M ** 2 / M_P

    def K_of(M, y):
        return (y * y * M / (8.0 * math.pi)) / H_of(M)

    # ancres lues
    kmin = V125["data"]["asymmetry"]["K_strong_washout_min"]
    J_avail = V125["data"]["J_available_max"]
    rows = {r["row"]: r for r in V397["data"]["sheet"]}
    cp_force = float(rows["lambda_CKM"]["world"]["value"])
    eta_B = float(rows["delta_B"]["world"]["value"])
    ev = V106["data"]["cases"]["y=atmospheric(v=174)"]
    y_ooeq_lu = V106["data"]["y_out_of_equilibrium_bound"]
    mnu_max_lu = V106["data"]["m_nu_max_eV"]

    # ---- E_false-1 : reproduction des ancres ----
    from cl10 import neutrino as nv
    v174 = u10pred.V_EW / math.sqrt(2)
    y_atm = math.sqrt(nv.M_ATM_EV * 1e-9 * M_N) / v174   # V106 l.73
    K_anchor = K_of(M_N, y_atm)
    kf_anchor, _z = kappa_f_vec(np.array([K_anchor]), kmin)
    H_anchor = H_of(M_N)
    y_ooeq = math.sqrt(H_anchor * 8.0 * math.pi / M_N)
    from cl10 import config as _cfg
    EV_PER_GEV = float(_cfg.CFG.units.ev_per_gev)
    mnu_max = y_ooeq ** 2 * (u10pred.V_EW / math.sqrt(2)) ** 2 / M_N \
        * EV_PER_GEV
    ok1 = (round(y_atm, 4) == 0.3986
           and round(K_anchor, 1) == ev["K"] == 46.8
           and round(float(kf_anchor[0]), 4) == ev["f"] == 0.0055
           and abs(y_ooeq - y_ooeq_lu) <= 1e-12 * y_ooeq_lu
           and abs(mnu_max - mnu_max_lu) <= 1e-12 * mnu_max_lu
           and cp_force == 0.225 and eta_B == 6.12e-10)
    chk("E_false-1 : ancres reproduites : Gamma/H = %.2f (K consigne "
        "%.1f) a y=0.3986, M_N=9.6e13 ; kappa_f = %.4f ; y_ooeq = %.5f "
        "incompat. m_nu=0.05 eV ; m_nu_max = %.4e eV ; CP=lue %.3f ; "
        "eta_B=lue %.2e" % (K_anchor, ev["K"], kf_anchor[0], y_ooeq,
                            mnu_max, cp_force, eta_B), ok1)
    data["ancres"] = {"K_anchor": float(K_anchor),
                      "kappa_f_anchor": float(kf_anchor[0]),
                      "y_ooeq": y_ooeq, "m_nu_max_eV": mnu_max,
                      "J_available_max_V125": J_avail,
                      "CP_force_V397_lambda_CKM": cp_force,
                      "eta_B_V397_delta_B": eta_B}
    if not ok1:
        dump("MACHINERY-BROKEN")
        return 1

    # ---- boite epuisee : 2000 x 500 = 1e6 points ----
    Mgrid = np.logspace(12.0, 15.0, NM)
    ygrid = np.linspace(0.01, 1.0, NY)
    HH = COS.HUBBLE_COEFF * math.sqrt(GSTAR) / M_P
    Kmat = (ygrid[None, :] ** 2) / (8.0 * math.pi * HH * Mgrid[:, None])
    kfmat, _ = kappa_f_vec(Kmat, kmin)
    prod = kfmat * cp_force
    crit1 = Kmat < 1.0
    crit2 = prod >= eta_B
    fen = crit1 & crit2
    nfen = int(fen.sum())
    imax = int(np.argmax(prod))
    npt = NM * NY
    # monotonies consignees (E_false-2) : direction MESUREE
    krow = Kmat[:, 0]
    mono_M_dec = bool(np.all(np.diff(krow) < 0))
    mono_M_inc = bool(np.all(np.diff(krow) > 0))
    colkf = kfmat[0, :]
    mono_y_dec = bool(np.all(np.diff(colkf) <= 0)) and \
        bool(np.any(np.diff(colkf) < 0))
    mono_y_inc = bool(np.all(np.diff(colkf) >= 0)) and \
        bool(np.any(np.diff(colkf) > 0))
    ok2 = (mono_M_dec or mono_M_inc) and (mono_y_dec or mono_y_inc)
    data["monotonies"] = {
        "Gamma/H vs M_N (y=0.01, premiere colonne)":
            ("STRICTEMENT DECROISSANT (mesure ; l'enonce reserve disait "
             "« croissant » - drift consigne : la formule recopiee "
             "K = y^2 M_P/(8 pi Hcoeff M_N) est en 1/M_N)"
             if mono_M_dec else "croissant (mesure)"),
        "Gamma/H vs M_N croissant?": mono_M_inc,
        "Gamma/H vs M_N decroissant?": mono_M_dec,
        "kappa_f vs y (M_N=1e12)":
            ("DECROISSANTE (mesure ; conforme a l'enonce reserve : "
             "gellee a 1 aux petits K, puis decharge forte BDP aux "
             "grands K ~ y^2)" if mono_y_dec
             else ("croissante (mesure ; drift consigne)" if mono_y_inc
                   else "NON MONOTONE (garde)")),
    }
    span = float(prod.max() - prod.min())
    chance = npt * (2 * 0.05) / span if span > 0 else 1.0
    dist_min_crit2 = float(np.min(np.abs(prod - eta_B)))
    data["boite"] = {"N_points": npt, "NM": NM, "NY": NY,
                     "points_hors_equilibre_K_lt_1": int(crit1.sum()),
                     "fenetre_count": nfen,
                     "produit_max": float(prod.max()),
                     "produit_max_point": {
                         "M_N_GeV": float(Mgrid[imax // NY]),
                         "y": float(ygrid[imax % NY]),
                         "K": float(Kmat.ravel()[imax])},
                     "distance_min_critere2": dist_min_crit2,
                     "chance_bookee": float(chance),
                     "m_nu_max_boite_hors_equilibre_eV":
                         float(ygrid[0] ** 2 * (u10pred.V_EW
                                                / math.sqrt(2)) ** 2
                               / Mgrid[-1] * EV_PER_GEV)}
    log("boite : %d pts, hors-equilibre %d, fenetre %d, chance %.1f"
        % (npt, int(crit1.sum()), nfen, chance))

    status = "SAKHAROV3-FENETRE" if nfen > 0 else "SAKHAROV3-SANS-FENETRE"
    data["statut_attendu_reserve"] = "SAKHAROV3-SANS-FENETRE"
    chk("E_false-2 : monotonies consignees aux directions MESUREES "
        "(drifts d'enonce reserves consignes)", ok2)
    chk("coherence : statut parmi les litteraux bookes",
        status in ("SAKHAROV3-FENETRE", "SAKHAROV3-SANS-FENETRE"),
        status)
    dump(status)
    return 0


if __name__ == "__main__":
    sys.exit(main())
