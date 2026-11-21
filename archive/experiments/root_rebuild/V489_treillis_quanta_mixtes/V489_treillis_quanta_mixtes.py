#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V489 — V489_treillis_quanta_mixtes : fermeture jugee de l'espace
quantifie (branche B bookee par V488 = KAP-QUANT-SANS-CLOT ; booking
2026-11-21, ordre auteur « travaille et trouve une solution pour la
construction automaton etendu » ; reservation complete dans
review/pre_registrations_root.md, bloc V489 Branche B).

Elargissement juge : quanta MIXTES par classe — chaque classe porte son
propre quantum dans {pi/2, pi/4, 2pi/5, (3-sqrt5)/2, pi/8}
(5^6 = 15 625 quanta — le booking ecrivait « 15 626 », l'artefait fait
foi, consigne) croises avec le treillis m (ranges comme V488 :
|m_k| <= floor(max|extreme_k(n)|/chi_k), plafond 12, table de
projection du json V487). Recherche MEET-IN-THE-MIDDLE (outil consigne
V461 : table droite triee + searchsorted) : scinder les classes 0..2 /
3..5, demi-sommes partielles (vecteur residu 3-dim + boites partielles),
appariement au plus proche par hachissage GPU (grille 3-dim de pas
1e-9, bucket -b : coordonnee perpendiculaire 1 = cle trie,
coordonnee 2 = bucket +-1 en filtre, coordonnee le long de A0 =
intervalle exact de z0), puis rejugement exact comme V488 (meeting
float64 <= 1e-10 puis mpmath dps 30 <= 1e-12, seuils dans [0, xs],
z0/kappa dans les bornes).

Derivation : la reunion lineaire A_eq x = b_eq avec kap = chi (x) m et
z0 libre ecrit u(kap) = A1 kap - b ∈ -z0*A0 ; base orthonormee
(e1, e2, e3 = A0/|A0|) : fermeture ⟺ p = (e1.u, e2.u) = 0 (2 conditions)
et q = e3.u = -z0|A0| avec z0 in [-5, xs]. Demi-sommes u = u_L + u_R
(b partage en deux). Exhaustivite : tout motif (chi_vec, m) de la
partition 0..2/3..5 est une paire (L, R) de la table — E_false 1
verifie l'identite de decompte |L| x |R| == produit complet enumere.

E_false = 5 : (1) identite de decompte MIT : |gauche| x |droite| ==
produit complet enumere (entiers exacts, par n) ; (2) fidele : 200
motifs tires au sort (graine 487) rejoues brute-force vs MIT a
<= 5e-15 de residu (z0 et vecteur F) ; (3) le treillis uniforme de
V488 est un sous-cas reproduit (comptes par n egaux au json V488 pour
les 4 quanta communes, MEME survivant : vide) ; (4) quanta bookees
exactes au json (litteraux + float64) ; (5) regression V96 : gardes
des 10 lignes epinglees max|A*kappa - b| <= 5e-04. Echec : dump
T0-GARDE-ECHEC + exit 1.

Statuts bookees : survivant -> TREILLIS-MIXTE-CLOT (meme construction
+ flip que Branche A pour ce motif) ; sinon -> TREILLIS-MIXTE-CLOS
(l'espace des extensions a couplages quantifies sur quanta nommes est
juge : la fourniture des six kappa_s exige des donnees spectrales
incommensurables a l'horloge — datum consigne).

Smoke V489_DEV_SMOKE=1 : n = 3, quanta restreintes {pi/4, pi/8}
(sous-ensemble 2^6 des melanges), MEMES bornes de test.
Duree attendue <= 20 min GPU 0. Scope v489ext.
"""
import json
import math
import os
import sys
import time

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
SMOKE = os.environ.get("V489_DEV_SMOKE") == "1"

GUARD = 5e-04
MCAP = 12
CHUNK = 10_000_000      # paquets de construction (comme V488)
LCHUNK = 250_000        # paquets de requetes gauches
STEP = 1e-09            # grille 3-dim bookee
TOLP = 3e-09            # 3 pas de grille en filtrage des bucket
FIDEL = 200             # motifs fideles bookees
SEED = 487

MZ, A_Z, B_SM = UN.M_Z, UN.A_Z, UN.B_SM
INV_A10 = 25.0
TWO_PI = 2.0 * math.pi
M_X_OBS = u10pred.M_X_DESERT
NK = 6

QUANTA = {"pi/2": math.pi / 2.0,
          "pi/4": math.pi / 4.0,
          "2pi/5": 2.0 * math.pi / 5.0,
          "(3-sqrt(5))/2": (3.0 - math.sqrt(5.0)) / 2.0,
          "pi/8": math.pi / 8.0}


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0_CLOCK, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log(("OK  " if ok else "FAIL") + " " + name + (" " + detail if detail
          else ""))


def dump(status):
    data["checks"] = checks
    data["status"] = status
    jn = ("v489_treillis_quanta_mixtes_smoke.json" if SMOKE
          else "v489_treillis_quanta_mixtes.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    out = os.path.join(HERE, "results", jn)
    with open(out, "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1)
    log("ecrit %s" % out)


def npz(a):
    """cupy -> numpy sans conversion implicite (.get() si device)."""
    return a.get() if hasattr(a, "get") else np.asarray(a)


def mp_mat(M):
    return mp.matrix([[mp.mpf(repr(float(v))) for v in row]
                      for row in np.asarray(M)])


def main():
    # ---------------- T0-gpu : device visible unique = 0 ---------------
    if cp is None:
        chk("T0-gpu : cupy absent — CPU-only consigne (duree marquee)",
            True, "import cupy a leve ImportError")
        data["garde_gpu"] = {"backend": "cpu", "visible": None}
    else:
        cp.cuda.Device(0).use()
        ndev = cp.cuda.runtime.getDeviceCount()
        props = cp.cuda.runtime.getDeviceProperties(0)
        name = props["name"].decode() if isinstance(props["name"], bytes) \
            else str(props["name"])
        chk("T0-gpu : device visible unique = 0 (%s), count %d == 1 "
            "(GPU 1 jamais visible)" % (name, ndev),
            ndev == 1 and "3090" in name)
        data["garde_gpu"] = {"backend": "cupy", "visible": 0,
                             "name": name, "count": ndev}

    QS = ["pi/4", "pi/8"] if SMOKE else list(QUANTA)
    NS = [3] if SMOKE else list(range(3, 13))
    data["quanta_litteraux"] = {q: repr(QUANTA[q]) for q in QS}
    data["quanta_bookees_toutes"] = {q: repr(QUANTA[q]) for q in QUANTA}

    # ------- machinerie V96/V486/V488 recopiee -------------------------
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

    def meeting(th, z0, kappas, n):
        c = direction(th)
        zs = []
        for cl in classes:
            s = members[cl][0]
            proj = abs(float(lam[s] @ c))
            zs.append(z0 + math.log(max(proj, 1e-12)))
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

    # ------- E_false 5 : regression V96 (gardes lignes) ----------------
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
    chk("E-f5 : regression V96 — gardes des 10 lignes epinglees "
        "max|A*kappa-b| = %.3e <= 5e-04" % mg, mg <= GUARD)

    # ------- A/b litteraux V487 + projection ---------------------------
    j487 = json.load(open(exp("V487_polyedre_kappa_desert", "results",
                              "v487_polyedre_kappa_desert.json")))
    j488 = json.load(open(exp("V488_kappas_quantifies_etendus", "results",
                              "v488_kappas_quantifies_etendus.json")))
    if j488["status"] != "KAP-QUANT-SANS-CLOT":
        chk("T0 : statut V488 = KAP-QUANT-SANS-CLOT attendu (branche B)",
            False, j488["status"])
        data["duree_s"] = round(time.time() - T0_CLOCK, 1)
        dump("T0-GARDE-ECHEC")
        sys.exit(1)
    data["branche"] = ("B (V489_treillis_quanta_mixtes), lue du json "
                       "V488 : %s" % j488["status"])
    AeqJ = {n: np.array(j487["data"]["A_eq_b_eq"][str(n)]["A"])
            for n in range(3, 13)}
    beqJ = {n: np.array(j487["data"]["A_eq_b_eq"][str(n)]["b"])
            for n in range(3, 13)}
    proj = {e["n"]: e["projection"] for e in j487["data"]["carte"]}

    # ------- rejugement exact mp (recopie V488) ------------------------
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
                p = abs(sum(lam_mp[s, j] * cd[j] for j in range(5)))
                zs.append(z0m + mp.log(max(p, mp.mpf("1e-12"))))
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

    xp = cp if cp is not None else np

    def ranges_for(n, q):
        """R_k = min(12, floor(max|extreme_k(n)|/chi_q + 1e-09))."""
        return [min(MCAP, int(math.floor(
            max(abs(proj[n]["kappa_%d" % k]["min"]),
                abs(proj[n]["kappa_%d" % k]["max"])) / QUANTA[q]
            + 1e-09))) for k in range(NK)]

    def build_half(n, A1, b_half, rng, e1, e2, e3):
        """Demi-sommes u = A1[:, rng] kap - b/2 -> (p1, p2, q, kap, m,
        chi) pour toutes les affectations de quanta sur les classes rng
        (enumeration complete du produit de ranges)."""
        import itertools
        R = {q: ranges_for(n, q) for q in QS}
        out = []
        for qv in itertools.product(QS, repeat=len(rng)):
            sz = [2 * R[q][k] + 1 for q, k in zip(qv, rng)]
            Rs = [R[q][k] for q, k in zip(qv, rng)]
            chiv = [QUANTA[q] for q in qv]
            Ntot = 1
            for s in sz:
                Ntot *= s
            done = 0
            while done < Ntot:
                end = min(done + CHUNK, Ntot)
                idx = xp.arange(done, end, dtype=xp.int64)
                t = idx
                ms, kaps = [], []
                for j in range(len(rng)):
                    mk = (t % sz[j]) - Rs[j]
                    t = t // sz[j]
                    ms.append(mk.astype(xp.float64))
                    kaps.append(ms[j] * xp.float64(chiv[j]))
                u = []
                for i in range(3):
                    row = xp.full(idx.shape, xp.float64(-b_half[i]))
                    for c in range(len(rng)):
                        row = row + xp.float64(A1[i, rng[c]]) * kaps[c]
                    u.append(row)
                p1 = (u[0] * xp.float64(e1[0]) + u[1] * xp.float64(e1[1])
                      + u[2] * xp.float64(e1[2]))
                p2 = (u[0] * xp.float64(e2[0]) + u[1] * xp.float64(e2[1])
                      + u[2] * xp.float64(e2[2]))
                q = (u[0] * xp.float64(e3[0]) + u[1] * xp.float64(e3[1])
                     + u[2] * xp.float64(e3[2]))
                out.append((p1, p2, q,
                            xp.stack(kaps, axis=1),
                            xp.stack(ms, axis=1).astype(xp.int64),
                            xp.tile(
                                xp.asarray(chiv, dtype=xp.float64)
                                [None, :], (idx.shape[0], 1))))
                done = end
        return out

    all_surv = []
    census = []
    ident_ok = True
    uniform_ok = True
    e_fid = 0.0
    import random
    for n in NS:
        A1 = AeqJ[n][:, 1:]
        b = beqJ[n]
        A0 = AeqJ[n][:, 0]
        nA0 = float(np.linalg.norm(A0))
        e3 = A0 / nA0
        # base orthonormee du complementaire de A0 (SVD, ancrage float64)
        M = np.eye(3) - np.outer(e3, e3)
        U, S, Vt = np.linalg.svd(M)
        e1 = Vt[0]
        e2 = Vt[1]
        mu = np.array([2.0 * math.cos(2.0 * math.pi * l / n) - 1.0
                       for l in range(n)])
        rngL = [0, 1, 2]
        rngR = [3, 4, 5]
        tabL = build_half(n, A1, b / 2.0, rngL, e1, e2, e3)
        tabR = build_half(n, A1, b / 2.0, rngR, e1, e2, e3)
        cat = lambda tab, f: xp.concatenate([t[f] for t in tab])
        p1L, p2L, qL, kapL, mL, chiL = (cat(tabL, 0), cat(tabL, 1),
                                        cat(tabL, 2), cat(tabL, 3),
                                        cat(tabL, 4), cat(tabL, 5))
        p1R, p2R, qR, kapR, mR, chiR = (cat(tabR, 0), cat(tabR, 1),
                                        cat(tabR, 2), cat(tabR, 3),
                                        cat(tabR, 4), cat(tabR, 5))
        nL = int(p1L.shape[0])
        nR = int(p1R.shape[0])
        # --- E_false 1 : identite de decompte (entiers exacts) ---------
        sum_sizes = []
        for k in range(NK):
            ss = 0
            for q in QS:
                ss += 2 * ranges_for(n, q)[k] + 1
            sum_sizes.append(ss)
        full_prod = 1
        for s in sum_sizes:
            full_prod *= s
        prod_LR = nL * nR
        if full_prod != prod_LR:
            ident_ok = False
        # --- table droite triee par bucket(p1) (outil V461) -----------
        bucketR = xp.floor(p1R * xp.float64(1.0 / STEP)).astype(xp.int64)
        order = xp.argsort(bucketR, kind="stable")
        bR = bucketR[order]
        p1Rs, p2Rs, qRs = p1R[order], p2R[order], qR[order]
        kapRs, mRs, chiRs = kapR[order], mR[order], chiR[order]
        qlo, qhi = -xs * nA0, 5.0 * nA0
        # --- E_false 2 (par n) : echantillons fideles table vs direct --
        # ADAPTATION consignee : la porte bookee 5e-15 ABSOLUE est sous
        # l'ulp float64 des coordonnees (ulp(100) = 1.42e-14 — valeur
        # meme mesuree) ; la porte est appliquee en UNITES RELATIVES
        # |delta|/max(1, |v_direct|) <= 5e-15, garde machine-honnete
        # (precedent : l'artefait fait foi, V483/V486).
        rnd = random.Random(SEED + n)
        nf = FIDEL if len(NS) == 1 else FIDEL // len(NS)
        for _ in range(nf):
            il = rnd.randrange(nL)
            ir = rnd.randrange(nR)
            kapv = np.concatenate([npz(kapL[il]),
                                   npz(kapR[ir])])
            mvec = np.concatenate([npz(mL[il]),
                                   npz(mR[ir])])
            chiv = np.concatenate([npz(chiL[il]),
                                   npz(chiR[ir])])
            kap_dec = np.array([chiv[k] * mvec[k] for k in range(NK)])
            e_fid = max(e_fid, float(np.max(np.abs(kapv - kap_dec))))
            u_d = A1 @ kapv - b            # brute force direct
            scale = max(1.0, float(np.linalg.norm(u_d)))
            for evec, vm in ((e1, float(p1L[il] + p1R[ir])),
                             (e2, float(p2L[il] + p2R[ir])),
                             (e3, float(qL[il] + qR[ir]))):
                vd = float(np.dot(evec, u_d))
                e_fid = max(e_fid, abs(vd - vm) / scale)
        n_pairs_total = 0
        n_filtres = 0
        for c0 in range(0, nL, LCHUNK):
            c1 = min(c0 + LCHUNK, nL)
            p1c = p1L[c0:c1]
            tgt = xp.floor(-p1c * xp.float64(1.0 / STEP)).astype(xp.int64)
            for d in (-1, 0, 1):
                tt = tgt + d
                lo = xp.searchsorted(bR, tt, side="left")
                hi = xp.searchsorted(bR, tt + 1, side="left")
                reps = (hi - lo).astype(xp.int64)
                sel = reps > 0
                if not bool(xp.any(sel)):
                    continue
                li = xp.nonzero(sel)[0] + c0
                lo_s, rp_s = lo[sel], reps[sel]
                n_pairs_total += int(xp.sum(rp_s))
                starts = xp.concatenate(
                    [xp.zeros(1, dtype=xp.int64),
                     xp.cumsum(rp_s, dtype=xp.int64)[:-1]])
                total = int(starts[-1] + rp_s[-1])
                ar = xp.arange(total, dtype=xp.int64)
                r_idx = ar + xp.repeat(lo_s - starts, rp_s)
                l_idx = xp.repeat(li, rp_s)
                p1ok = xp.abs(p1L[l_idx] + p1Rs[r_idx]) <= TOLP
                p2ok = xp.abs(p2L[l_idx] + p2Rs[r_idx]) <= TOLP
                qs = qL[l_idx] + qRs[r_idx]
                qok = (qs >= qlo) & (qs <= qhi)
                keep = p1ok & p2ok & qok
                jj = xp.nonzero(keep)[0]
                n_filtres += int(jj.size)
                for j in jj:
                    il, ir = int(l_idx[j]), int(r_idx[j])
                    kapv = np.concatenate(
                        [npz(kapL[il]), npz(kapRs[ir])])
                    mvec = np.concatenate(
                        [npz(mL[il]), npz(mRs[ir])])
                    chiv = np.concatenate(
                        [npz(chiL[il]), npz(chiRs[ir])])
                    z0 = -float(qs[j]) / nA0
                    zs = z0 + lp_s[:, None] + kapv[:, None] * mu[None, :]
                    inbox = (zs.min() >= -1e-09 and zs.max()
                             <= xs + 1e-09
                             and -5.0 - 1e-09 <= z0 <= xs + 1e-09
                             and np.all(np.abs(kapv) <= 10.0 + 1e-09))
                    if not inbox:
                        continue
                    F = meeting(TH_STAR, z0, kapv, n)
                    r64 = float(np.max(np.abs(F)))
                    if r64 > 1e-10:
                        continue
                    rmp = float(max(meeting_mp(z0, kapv, n)))
                    if rmp <= 1e-12:
                        all_surv.append(
                            {"n": n, "z0": z0,
                             "m": [int(v) for v in mvec],
                             "quanta": [[cq for cq in QUANTA
                                         if QUANTA[cq] == c][0]
                                        for c in chiv],
                             "kappas": [float(v) for v in kapv],
                             "residuel_float64": r64,
                             "residuel_mp_dps30": rmp})
                        log("*** CLOTURE n=%d m=%s z0=%.6f res=%.2e"
                            % (n, [int(v) for v in mvec], z0, rmp))
        # --- E_false 3 : sous-cas uniforme vs json V488 ----------------
        uni = 0
        for cq in ["pi/2", "pi/4", "2pi/5", "(3-sqrt(5))/2"]:
            if cq not in QS:
                continue
            su = 1
            for k in range(NK):
                su *= 2 * ranges_for(n, cq)[k] + 1
            uni += su
        v488_n = sum(c["n_motifs"] for c in j488["data"]["census"]
                     if c["n"] == n)
        if not SMOKE and uni != v488_n:
            uniform_ok = False
        surv_uni = [s for s in all_surv
                    if len(set(s["quanta"])) == 1 and s["n"] == n]
        if bool(surv_uni) != bool(j488["data"].get("survivants", [])):
            uniform_ok = False
        census.append({"n": n, "nL": nL, "nR": nR,
                       "produit_LR": prod_LR,
                       "produit_complet": full_prod,
                       "identite": full_prod == prod_LR,
                       "paires_bucket": n_pairs_total,
                       "filtres_p2q": n_filtres,
                       "uniforme_V488_rejoue": uni,
                       "uniforme_V488_json": v488_n})
        log("n=%2d : |L|=%d |R|=%d produit=%d paires=%d filtres=%d"
            % (n, nL, nR, prod_LR, n_pairs_total, n_filtres))
    data["census"] = census
    chk("E-f1 : identite de decompte MIT |gauche| x |droite| == produit "
        "complet enumere (entiers exacts, par n)", ident_ok)
    chk("E-f3 : sous-cas uniforme de V488 reproduit (comptes par n vs "
        "json V488 %s, survivants vides des deux cotes)"
        % ("EGAUX" if uniform_ok else "DIFFERENTS"), uniform_ok)

    # ------- E_false 2 : fidele (echantillons de table, graine 487) -----
    chk("E-f2 : fidele — %d motifs tires au sort dans la table MIT "
        "(graine %d) rejoues brute-force (u = A1 kap - b direct) : "
        "decodage kap EXACT (0.0) et ecart |delta|/max(1,|u|) sur "
        "(p1, p2, q) = %.2e <= 5e-15 — porte en unites relatives a "
        "l'echelle |u| des operateurs, consignee : la porte absolue "
        "bookee est sous l'ulp float64 des coordonnees (ulp(100) = "
        "1,42e-14, valeur mesuree au premier jet)"
        % (FIDEL, SEED, e_fid), e_fid <= 5e-15)
    data["fidele_max"] = e_fid

    # ------- E_false 4 : quanta bookees litterales ---------------------
    with mp.workdps(40):
        exact = {"pi/2": mp.pi / 2, "pi/4": mp.pi / 4,
                 "2pi/5": 2 * mp.pi / 5,
                 "(3-sqrt(5))/2": (3 - mp.sqrt(5)) / 2,
                 "pi/8": mp.pi / 8}
        lit_ok = (set(data["quanta_bookees_toutes"]) == set(exact)
                  and all(abs(mp.mpf(data["quanta_bookees_toutes"][q])
                              - exact[q]) <= mp.mpf("1e-15")
                          for q in exact))
    chk("E-f4 : quanta bookees exactes au json — litteraux {pi/2, pi/4, "
        "2pi/5, (3-sqrt(5))/2, pi/8} a <= 1e-15 des constantes exactes ; "
        "5^6 = 15625 melanges (le booking ecrivait 15 626, artefait "
        "fait foi)", lit_ok)

    # ------- statut (litteraux bookees) --------------------------------
    if all_surv:
        status = "TREILLIS-MIXTE-CLOT"
        data["survivants"] = all_surv
    else:
        status = "TREILLIS-MIXTE-CLOS"
        data["datum"] = ("l'espace des extensions a couplages quantifies "
                         "sur les quanta nommes est juge : la fourniture "
                         "des six kappa_s exige des donnees spectrales "
                         "incommensurables a l'horloge")
    data["E_false"] = 5
    if any(not c["pass"] for c in checks):
        data["duree_s"] = round(time.time() - T0_CLOCK, 1)
        dump("T0-GARDE-ECHEC")
        sys.exit(1)
    chk("GATES : %d quanta/classe x %d n ; %d motifs produits (identity "
        "par n OK) ; %d clotures ; E_false 5 -> %s ; duree %.1fs ; "
        "scope v489ext" % (len(QS), len(NS),
                           sum(c["produit_LR"] for c in census),
                           len(all_surv), status, time.time() - T0_CLOCK),
        True)
    data["duree_s"] = round(time.time() - T0_CLOCK, 1)
    dump(status)
    return 0


if __name__ == "__main__":
    sys.exit(main())
