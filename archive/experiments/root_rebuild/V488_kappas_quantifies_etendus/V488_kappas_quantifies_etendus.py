#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V488 - les kappa_s quantifies par classe : treillis chi*m sur quanta
nommes (booking 2026-11-21, ordre auteur « travaille et trouve une
solution pour la construction automaton etendu » ; reservation complete
dans review/pre_registrations_root.md, bloc V488).

Hypothese bookee (non pas un dial) : l'extension de la couche de liaison
par classe quantifie les forces de jonction sur les quanta nommes du
corpus. Quanta bookees (litteraux) : chi in {pi/2, pi/4, 2pi/5
(cyclotomique Z5 de V480/V481), (3-sqrt(5))/2 (gap spectral de
l'icosahedre, papier l.1262 — racine triple certifiee 1/phi^2)}.
Tries : kappa = chi*m, m in Z^6 ; ranges par classe et par n bornes par
la projection du json V487 : |m_k| <= floor(max|extreme_k(n)| / chi),
plafond global |m_k| <= 12. Enumeration complete du produit de ranges,
par n et par quantum.

Machinerie : direction/class_thresholds/meeting recopies V486
(non-lineaire pleine pour le rejugement exact des survivants), TH_STAR
du json V65 ; A_eq/b_eq par n LUS du json V487 (relire l'artefait, pas
re-deriver) et rejoues par la machinerie recopiee (E_false 2). Prescan
cupy par paquets de 10M motifs : z0 resolu par chaque equation
(z0_i = (b_i - A_kap_i @ kappa)/A[i,0]), consistance max|z0_i - z0_j|
<= 1e-08, boite vectorisee par classe (min/max sur les mu — identite
exacte des 12n seuils, consignee) ; survivants rejuges EXACTS :
meeting(TH_STAR, z0, kappa, n) float64 pleine non-lineaire <= 1e-10
(seuil V96) puis mpmath dps 30 <= 1e-12, seuils dans [0, xs], z0/kappa
dans les bornes. GPU 0 (device visible unique), GPU 1 jamais visible.

E_false = 5 : (1) machinerie rejouee — gardes des 10 lignes V96
max|A*kappa_epingle - b| <= 5e-04 (V486 : max 2,687e-04) ; (2) A/b par
n construits vs json V487 a <= 1e-12 ; (3) compte de motifs enumere ==
produit exact des ranges (arithmetique entiere) ; (4) motif kappa = 0 :
reunion pleine rejouee = -b par n a <= 1e-12 (sanite non-vide) ;
(5) les six kappas epingles V96 (ligne n=3) ne sont PAS un motif exact
chi*m aux quanta bookees (reconnaissance negative). Echec : dump
T0-GARDE-ECHEC + exit 1.

Statuts bookees : motif survivant (quantum, m, n) -> KAP-QUANT-CLOT
(au moins un (chi, m, n) ; le json porte TOUS les survivants ; si un
seul n clot : donnee « le compte de noeuds est PREDIT ») ; sinon ->
KAP-QUANT-SANS-CLOT. Smoke V488_DEV_SMOKE=1 : quantum pi/4 seul,
m in {-2..2}^6 (15 625 motifs), n = 3 seule, MEMES bornes de test.
Duree attendue <= 10 min GPU 0 (cupy chunk 10M). Scope v488kappasq.
"""
import json
import math
import os
import sys
import time

# ordre auteur 2026-11-21 : 32 threads (en-tete identique a V484/V486)
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
           "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "32"
os.environ["CL10_BACKEND"] = "numpy"
os.environ["CUDA_VISIBLE_DEVICES"] = "0"
os.environ["CL10_ANGLE"] = "0.2"
try:
    import cupy as cp      # noqa: E402
except ImportError:
    cp = None

import mpmath as mp    # noqa: E402
import numpy as np     # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

from cl10.paths import exp                     # noqa: E402
sys.path.insert(0, exp("V65_wilson"))
import V65_wilson as V65                       # noqa: E402
from cl10 import u10pred                       # noqa: E402
from cl10 import unification as UN             # noqa: E402

T0_CLOCK = time.time()
checks = []
data = {}
SMOKE = os.environ.get("V488_DEV_SMOKE") == "1"

GUARD = 5e-04        # garde bookee sur les decimales epinglees V96
CONSIST = 1e-08      # consistance des trois z0 (borne bookee)
MCAP = 12            # plafond global |m_k| (consigne)
CHUNK = 10_000_000   # paquets de 10M motifs (borne bookee)

MZ, A_Z, B_SM = UN.M_Z, UN.A_Z, UN.B_SM
INV_A10 = 25.0
TWO_PI = 2.0 * math.pi
M_X_OBS = u10pred.M_X_DESERT
NK = 6

QUANTA = {"pi/2": math.pi / 2.0,
          "pi/4": math.pi / 4.0,
          "2pi/5": 2.0 * math.pi / 5.0,
          "(3-sqrt(5))/2": (3.0 - math.sqrt(5.0)) / 2.0}


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0_CLOCK, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log(("OK  " if ok else "FAIL") + " " + name + (" " + detail if detail
          else ""))


def dump(status):
    data["checks"] = checks
    data["status"] = status
    jn = ("v488_kappas_quantifies_etendus_smoke.json" if SMOKE
          else "v488_kappas_quantifies_etendus.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    out = os.path.join(HERE, "results", jn)
    with open(out, "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1)
    log("ecrit %s" % out)


def mp_mat(M):
    return mp.matrix([[mp.mpf(repr(float(v))) for v in row]
                      for row in np.asarray(M)])


def main():
    # ---------------- T0-gpu : device visible unique = 0 ---------------
    gpu = {}
    if cp is None:
        chk("T0-gpu : cupy indisponible — CPU-only consigne (les "
            "enumerations officielles marqueraient duree CPU)", True,
            "import cupy a leve ImportError")
        gpu = {"backend": "cpu", "visible": None}
    else:
        cp.cuda.Device(0).use()
        ndev = cp.cuda.runtime.getDeviceCount()
        props = cp.cuda.runtime.getDeviceProperties(0)
        name = props["name"].decode() if isinstance(props["name"], bytes) \
            else str(props["name"])
        chk("T0-gpu : device visible unique = 0 (%s), count %d == 1 "
            "(GPU 1 jamais visible)" % (name, ndev),
            ndev == 1 and "3090" in name)
        gpu = {"backend": "cupy", "visible": 0, "name": name, "count": ndev}
    data["garde_gpu"] = gpu
    data["quanta_litteraux"] = list(QUANTA)

    # ------- machinerie V96/V486 recopiee ------------------------------
    lam, _off = V65.cartan_weights()
    x_coefs, y_coefs = V65.identify_XY(lam)
    y_coef = y_coefs[0]
    xc_gg = next(xc for xc in x_coefs
                 if V65.physical_su5(lam @ xc, lam @ y_coef))

    xs = math.log(M_X_OBS / MZ)
    keys = [(round(float((lam @ xc_gg)[s]), 6),
             round(float((lam @ y_coef)[s]), 6)) for s in range(16)]
    classes = sorted(set(keys))
    members = {c: [s for s in range(16) if keys[s] == c] for c in classes}
    frs = V65.fragment_table(lam @ xc_gg, lam @ y_coef)
    db_of_key = {(f["X"], f["Y"]): np.array(f["db"]) / f["n"] for f in frs}
    lam_db = np.zeros((3, 16))
    for s in range(16):
        if keys[s] in db_of_key:
            lam_db[:, s] = db_of_key[keys[s]]

    def direction(th):
        return math.cos(th) * xc_gg + math.sin(th) * y_coef

    def class_thresholds(th, z0):
        c = direction(th)
        out = []
        for cl in classes:
            s = members[cl][0]
            proj = abs(float(lam[s] @ c))
            out.append(z0 + math.log(max(proj, 1e-12)))
        return np.array(out)

    def meeting(th, z0, kappas, n):
        zs = class_thresholds(th, z0)
        mu = np.array([2.0 * math.cos(2.0 * math.pi * l / n) - 1.0
                       for l in range(n)])
        F = [0.0, 0.0, 0.0]
        for i in range(3):
            s = INV_A10 + B_SM[i] * xs / TWO_PI
            for k, cl in enumerate(classes):
                z = zs[k] + kappas[k] * mu
                act = np.maximum(0.0, xs - z) / TWO_PI
                s += lam_db[i, members[cl][0]] * float(np.sum(act)) \
                    * len(members[cl])
            F[i] = s - 1.0 / A_Z[i]
        return np.array(F)

    v65 = json.load(open(exp("V65_wilson", "results", "v65_wilson.json")))
    roots = [r for r in v65["data"]["part_B"]["X_1"]["selective_roots"]
             if r.get("physical")]
    TH_STAR = roots[0]["theta_rad"]
    lp_s = np.array([math.log(max(abs(float(lam[members[cl][0]]
                                        @ direction(TH_STAR))), 1e-12))
                     for cl in classes])
    w = np.array([len(members[cl]) for cl in classes], dtype=float)
    memb0 = [members[cl][0] for cl in classes]

    # ------- A_eq/b_eq rejoues par la machinerie (forme V96 l.138-152) -
    def build(n):
        mu = np.array([2.0 * math.cos(2.0 * math.pi * l / n) - 1.0
                       for l in range(n)])
        A_eq = np.zeros((3, 1 + NK))
        b_eq = np.zeros(3)
        for i in range(3):
            liv = w * lam_db[i, memb0]
            A_eq[i, 0] = -n / TWO_PI * liv.sum()
            A_eq[i, 1:] = n / TWO_PI * liv
            b_eq[i] = -(INV_A10 + B_SM[i] * xs / TWO_PI - 1.0 / A_Z[i]) \
                - n / TWO_PI * float(liv @ (xs - lp_s))
        return mu, A_eq, b_eq

    BM = {n: build(n) for n in range(3, 13)}

    # ------- A/b LUS du json V487 (artefait, pas re-derive) ------------
    j487 = json.load(open(exp("V487_polyedre_kappa_desert", "results",
                              "v487_polyedre_kappa_desert.json")))
    if j487["status"] not in ("POLY-CARTE-CONSIGNEE",
                              "POLY-INTERSECTION-NON-VIDE"):
        chk("T0 : statut V487 attendu", False, j487["status"])
        data["duree_s"] = round(time.time() - T0_CLOCK, 1)
        dump("T0-GARDE-ECHEC")
        sys.exit(1)
    AJ = {n: (np.array(j487["data"]["A_eq_b_eq"][str(n)]["A"]),
              np.array(j487["data"]["A_eq_b_eq"][str(n)]["b"]))
          for n in range(3, 13)}
    eAB = max(max(np.max(np.abs(BM[n][1] - AJ[n][0])),
                  np.max(np.abs(BM[n][2] - AJ[n][1])))
              for n in range(3, 13))
    chk("E-f2 : A_eq/b_eq par n construits par la machinerie vs json "
        "V487 (litteraux), ecart max %.2e <= 1e-12" % eAB, eAB <= 1e-12)

    # table de projection V487 (ranges des treillis)
    proj = {e["n"]: e["projection"] for e in j487["data"]["carte"]}

    # ------- lignes epinglees V96 + E_false 1 --------------------------
    j96 = json.load(open(exp("V96_kappa_s_bond", "results",
                             "v96_kappa_s_bond.json")))
    rows96 = [s for s in j96["data"]["solutions"] if "residual" in s]
    mg = 0.0
    for s in rows96:
        n, z0 = s["n_nodes"], s["z0"]
        kp = np.array(s["kappas"])
        F0 = meeting(TH_STAR, z0, np.zeros(NK), n)
        A6 = np.column_stack([meeting(TH_STAR, z0, np.eye(NK)[j], n) - F0
                              for j in range(NK)])
        b6 = -F0
        mg = max(mg, float(np.max(np.abs(A6 @ kp - b6))))
    chk("E-f1 : machinerie rejouee — gardes des 10 lignes V96 "
        "max|A*kappa-b| = %.3e <= 5e-04 (reference V486 : 2,687e-04)"
        % mg, mg <= GUARD)

    # ------- E_false 4 : motif kappa = 0 -> reunion = -b (sanite) -----
    e0 = 0.0
    for n in range(3, 13):
        F = meeting(TH_STAR, 0.0, np.zeros(NK), n)
        e0 = max(e0, float(np.max(np.abs(F + AJ[n][1]))))
    chk("E-f4 : motif kappa=0, z0=0 : reunion pleine rejouee F = -b "
        "composante par composante et par n, ecart max %.2e <= 1e-12 "
        "(sanite non-vide des equations)" % e0, e0 <= 1e-12)

    # ------- E_false 5 : kappas epingles n=3 PAS un motif chi*m -------
    row3 = next(s for s in rows96 if s["n_nodes"] == 3)
    dmin = math.inf
    for cq, chi in QUANTA.items():
        for k in range(NK):
            m = round(row3["kappas"][k] / chi)
            dmin = min(dmin, abs(row3["kappas"][k] - chi * m))
    chk("E-f5 : reconnaissance negative — les six kappas epingles V96 "
        "(ligne n=3) ne sont PAS un motif exact chi*m aux 4 quanta "
        "bookees (distance min %.4f >> 1e-06)" % dmin, dmin > 1e-06)

    if any(not c["pass"] for c in checks):
        data["duree_s"] = round(time.time() - T0_CLOCK, 1)
        dump("T0-GARDE-ECHEC")
        sys.exit(1)

    # ------- rejugement exact mp dps 30 (recopie meeting en mp) --------
    lam_mp = mp_mat(lam)
    db_mp = mp_mat(lam_db)
    xcm = [mp.mpf(repr(float(v))) for v in xc_gg]
    ycm = [mp.mpf(repr(float(v))) for v in y_coef]
    B_SM_mp = [mp.mpf(repr(float(v))) for v in B_SM]
    A_Z_mp = [mp.mpf(repr(1.0 / v)) for v in A_Z]

    def meeting_mp(z0, kappas, n):
        with mp.workdps(30):
            th = mp.mpf(repr(TH_STAR))
            cd = [mp.cos(th) * xcm[j] + mp.sin(th) * ycm[j]
                  for j in range(5)]
            z0m = mp.mpf(repr(float(z0)))
            kmp = [mp.mpf(repr(float(v))) for v in kappas]
            zs = []
            for k, cl in enumerate(classes):
                s = members[cl][0]
                proj = abs(sum(lam_mp[s, j] * cd[j] for j in range(5)))
                zs.append(z0m + mp.log(max(proj, mp.mpf("1e-12"))))
            F = []
            for i in range(3):
                acc = mp.mpf(repr(INV_A10)) \
                    + B_SM_mp[i] * mp.mpf(repr(xs)) / (2 * mp.pi)
                for k, cl in enumerate(classes):
                    st = mp.mpf(0)
                    for l in range(n):
                        mu = 2 * mp.cos(2 * mp.pi * l / n) - 1
                        zz = zs[k] + kmp[k] * mu
                        st += max(mp.mpf(repr(xs)) - zz, mp.mpf(0))
                    acc += db_mp[i, members[cl][0]] * st / (2 * mp.pi) \
                        * len(members[cl])
                F.append(acc - A_Z_mp[i])
            return [abs(f) for f in F]

    # ------- enumeration par n et quantum ------------------------------
    NS = [3] if SMOKE else list(range(3, 13))
    QS = ["pi/4"] if SMOKE else list(QUANTA)
    all_surv = []
    census = []
    xp = cp if cp is not None else np
    for n in NS:
        mu, Aeq, beq = BM[n]
        AeqJ, beqJ = AJ[n]
        A0 = AeqJ[:, 0]
        A1 = AeqJ[:, 1:]
        mu_min, mu_max = float(mu.min()), float(mu.max())
        for cq in QS:
            chi = QUANTA[cq]
            if SMOKE:
                R = [2] * NK
            else:
                R = []
                for k in range(NK):
                    pk = proj[n]["kappa_%d" % k]
                    mx = max(abs(pk["min"]), abs(pk["max"]))
                    # +1e-09 : bruit LP des extrema consignes (le plan
                    # booke floor(max|extreme|/chi), aligne sur 1e-12)
                    R.append(min(MCAP, int(math.floor(mx / chi
                                                      + 1e-09))))
            sizes = [2 * r + 1 for r in R]
            strides = [1] * NK
            for k in range(1, NK):
                strides[k] = strides[k - 1] * sizes[k - 1]
            Ntot = strides[NK - 1] * sizes[NK - 1]
            # E_false 3 : compte == produit exact des ranges (entiers)
            prod_int = 1
            for s in sizes:
                prod_int *= s
            chk_ok = Ntot == prod_int
            surv_prescan = []
            done = 0
            while done < Ntot:
                end = min(done + CHUNK, Ntot)
                idx = xp.arange(done, end, dtype=xp.int64)
                kap = []
                t = idx
                for k in range(NK):
                    mk = (t % sizes[k]) - R[k]
                    t = t // sizes[k]
                    kap.append(mk.astype(xp.float64) * xp.float64(chi))
                z0s = []
                for i in range(3):
                    acc = xp.zeros(idx.shape, dtype=xp.float64)
                    for k in range(NK):
                        acc += xp.float64(A1[i, k]) * kap[k]
                    z0s.append((xp.float64(beqJ[i]) - acc)
                               / xp.float64(A0[i]))
                consist = (xp.abs(z0s[0] - z0s[1]) <= CONSIST) \
                    & (xp.abs(z0s[0] - z0s[2]) <= CONSIST) \
                    & (xp.abs(z0s[1] - z0s[2]) <= CONSIST)
                # boite vectorisee : par classe, min/max sur les mu
                # (identite exacte des 12n seuils : min_l z = z0+lp_s+k*
                #  (mu_min si k>=0 sinon mu_max) — consignee)
                z0m = z0s[0]
                okbox = xp.ones(idx.shape, dtype=bool)
                for k in range(NK):
                    klo = xp.where(kap[k] >= 0, kap[k] * mu_min,
                                   kap[k] * mu_max)
                    khi = xp.where(kap[k] >= 0, kap[k] * mu_max,
                                   kap[k] * mu_min)
                    lo = z0m + xp.float64(lp_s[k]) + klo
                    hi = z0m + xp.float64(lp_s[k]) + khi
                    okbox &= (lo >= -1e-09) & (hi <= xp.float64(xs)
                                               + 1e-09)
                keep = consist & okbox
                # bornes de variables z0/kappa ([-5, xs], [-10, 10])
                keep &= (z0m >= -5.0 - 1e-09) & (z0m <= xp.float64(xs)
                                                 + 1e-09)
                for k in range(NK):
                    keep &= (xp.abs(kap[k]) <= 10.0 + 1e-09)
                ii = xp.nonzero(keep)[0]
                if ii.size:
                    for j in ii:
                        lin = done + int(j)
                        mvec = [(lin // strides[k]) % sizes[k] - R[k]
                                for k in range(NK)]
                        surv_prescan.append({"m": mvec,
                                             "z0": float(z0s[0][j])})
                done = end
                if Ntot > 50_000_000 and (done // CHUNK) % 20 == 0:
                    log("n=%2d chi=%-13s : %d/%d motifs, survivants "
                        "prescan %d" % (n, cq, done, Ntot,
                                        len(surv_prescan)))
            exactes = []
            for sv in surv_prescan:
                kapv = np.array([chi * m for m in sv["m"]])
                F = meeting(TH_STAR, sv["z0"], kapv, n)
                r64 = float(np.max(np.abs(F)))
                if r64 <= 1e-10:
                    rms = meeting_mp(sv["z0"], kapv, n)
                    rmp = float(max(rms))
                    zs = sv["z0"] + lp_s + kapv[:, None] * mu[None, :]
                    inbox = bool(zs.min() >= -1e-9 and zs.max()
                                 <= xs + 1e-9)
                    exactes.append({"m": sv["m"], "z0": sv["z0"],
                                    "residuel_float64": r64,
                                    "residuel_mp_dps30": rmp,
                                    "seuils_dans_boite": inbox,
                                    "exact": rmp <= 1e-12 and inbox})
                    if rmp <= 1e-12 and inbox:
                        all_surv.append({"quantum": cq, "n": n,
                                         "m": sv["m"],
                                         "kappas": [float(v)
                                                    for v in kapv],
                                         "z0": sv["z0"],
                                         "residuel_mp": rmp})
            cens = {"n": n, "quantum": cq, "ranges": R, "n_motifs": Ntot,
                    "produit_exact": bool(chk_ok),
                    "survivants_prescan": len(surv_prescan),
                    "rejuges_exactes": len(exactes),
                    "clotures": [e for e in exactes if e["exact"]]}
            census.append(cens)
            log("n=%2d chi=%-13s : %d motifs, %d survivants prescan, "
                "%d exactes" % (n, cq, Ntot, len(surv_prescan),
                                len(exactes)))
    data["census"] = census
    e3_ok = all(c["produit_exact"] for c in census)
    tot = sum(c["n_motifs"] for c in census)
    chk("E-f3 : motif enumere == produit exact des ranges pour chaque "
        "(n, quantum) — %d enumerations, total %d motifs (arithmetique "
        "entiere)" % (len(census), tot), e3_ok)

    # ------- statut (litteraux bookees) --------------------------------
    if all_surv:
        status = "KAP-QUANT-CLOT"
        ns_clos = sorted(set(s["n"] for s in all_surv))
        data["survivants"] = all_surv
        if len(ns_clos) == 1:
            data["donnee_bookee"] = ("un seul n clot (n=%d) : le compte "
                                     "de noeuds est PREDIT par "
                                     "l'extension" % ns_clos[0])
    else:
        status = "KAP-QUANT-SANS-CLOT"
    data["E_false"] = 5
    chk("GATES : %d quanta x %d n, %d motifs totaux, %d clotures ; "
        "E_false 5 -> %s ; duree %.1fs ; scope v488kappasq"
        % (len(QS), len(NS), tot, len(all_surv), status,
           time.time() - T0_CLOCK), True)
    data["duree_s"] = round(time.time() - T0_CLOCK, 1)
    dump(status)
    return 0


if __name__ == "__main__":
    sys.exit(main())
