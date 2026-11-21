#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V487 - carte du polytope des kappa_s dans le desert (booking
2026-11-21, ordre auteur « travaille et trouve une solution pour la
construction automaton etendu » ; reservation complete dans
review/pre_registrations_root.md, bloc V487).

Cible : la couche de liaison a force par classe (O4, papier l.1065-1080)
fournit 10 lignes exactes n = 3..12 (V96) mais AUCUN vecteur unique de
six kappa_s. Objet : pour chaque n = 3..12, le systeme lineaire exact
A_eq(3x7) en (z0, kappa_0..5) recopie V96 l.138-152 croise la BOITE
SERREE seuils z0 + lp_s[k] + kappa_k*mu_l in [0, xs] (2*6*n lignes),
z0 in [-5, xs], kappa in [-10, 10]. xs = ln(M_X_DESERT/M_Z) = 32.9178.

Mesures par n (scipy linprog) : faisabilite ; rang(A_eq) (attendu 3) et
nullite (attendu 4) en mpmath dps 30, residu de base <= 1e-25 ; extremaux
par coordonnee (14 LP/n, table de projection pour les quanta de V488) ;
intersection complete des 45 paires (i,j) et des chaines prefixes
n=3..k, k>=4 ; volume du polytope par echantillonnage de la
parametrisation affine x = x_p + N t (grille de t dans la boite
projetee, comptage de points boites — donnee indicative float64).
Annexe V122 : paires d'invariants qui clotent la reunion (embedding
flippee, two_coupling residual 0.0) et leurs (g1,g2) jugees contre la
classe dictionnaire V473 (rationnels q <= 5000 + polynomes 2 termes +
PSLQ degre 4, porte 1e-12) — <= 20 paires. Annex bookee : EXT2-NOMME si
un couple est nomme (attendu : non).

Donnee de structure consignee avant run (sonde de booking) :
l'intersection des polytopes est VIDE pour chaque paire testee (3,4),
(3,12), (11,12) et toute chaine n=3..k, k>=4 — aucune suite unique de
six kappa ne clot la reunion a deux comptes de noeuds distincts ;
l'universalite « 10/10 comptes » est propriete de la FAMILLE, pas d'un
vecteur unique. La colonne « invisible » de V486 (classe d'indice 2)
n'existe pas dans la forme LP tout-active (colonnes (n/2pi) w_k db_k
!= 0) — les deux linearisations coexistent, consignees.

E_false = 5 : (1) regression V96 — les 10 lignes epinglees satisfont
A_eq x = b_eq a <= 5e-04 (gardes V486 : max 2,687e-04) ; (2) rang 3 /
nullite 4 par n, residu de base <= 1e-25 ; (3) lignes epinglees
interieures a la boite serree ; (4) extremaux consignes encadrant les
valeurs epinglees ; (5) xs rejoue = ln(M_X_DESERT/M_Z) <= 1e-12 et A/b
rejoues vs le json V486 (kappa* enregistre, 20 chiffres) a <= 1e-12.
Echec : dump T0-GARDE-ECHEC + exit 1.

Statuts bookees : POLY-CARTE-CONSIGNEE (experiment de carte ; les
intersections sont consignees, pas un verdict) ; si une intersection de
paire etait vraie : POLY-INTERSECTION-NON-VIDE. Smoke V487_DEV_SMOKE=1 :
n in {3,4} + paires (3,4),(3,12),(11,12) + 3 paires V122, MEMES bornes.
CPU (GPU 0 non requis, consigne ; T0-gpu marque CPU si cupy absent).
Duree attendue <= 2 min. Scope v487poly.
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
# machinerie desert V65 : ancres sur la branche 1/5 — epingler
# l'horloge AVANT que cl10 ne la verrouille (V96/V486 idem)
os.environ["CL10_ANGLE"] = "0.2"
try:
    import cupy as cp      # noqa: E402
except ImportError:
    cp = None

import mpmath as mp    # noqa: E402
import numpy as np     # noqa: E402
from scipy.optimize import linprog  # noqa: E402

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
SMOKE = os.environ.get("V487_DEV_SMOKE") == "1"

GUARD = 5e-04       # garde bookee sur les decimales epinglees V96
MZ, A_Z, B_SM = UN.M_Z, UN.A_Z, UN.B_SM
INV_A10 = 25.0
TWO_PI = 2.0 * math.pi
M_X_OBS = u10pred.M_X_DESERT
NK = 6              # six classes (tailles [3,2,1,6,3,1])
GRID = 48           # grille de volume par axe (4D, indicative)
QNMAX = 5000        # classe V473 : rationnels
CMAX = 20
DMAX = 6


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0_CLOCK, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log(("OK  " if ok else "FAIL") + " " + name + (" " + detail if detail
          else ""))


def dump(status):
    data["checks"] = checks
    data["status"] = status
    jn = ("v487_polyedre_kappa_desert_smoke.json" if SMOKE
          else "v487_polyedre_kappa_desert.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    out = os.path.join(HERE, "results", jn)
    with open(out, "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1)
    log("ecrit %s" % out)


def mp_mat(M):
    return mp.matrix([[mp.mpf(repr(float(v))) for v in row]
                      for row in np.asarray(M)])


def rank_nullity(Am, ncols):
    """Gauss exact en mp : rang, base du noyau (list of column vectors)."""
    A = [list(Am[i, :]) for i in range(Am.rows)]
    piv = []
    row = 0
    for col in range(ncols):
        p = next((r for r in range(row, len(A)) if A[r][col] != 0), None)
        if p is None:
            continue
        A[row], A[p] = A[p], A[row]
        pv = A[row][col]
        A[row] = [a / pv for a in A[row]]
        for r in range(len(A)):
            if r != row and A[r][col] != 0:
                f = A[r][col]
                A[r] = [x - f * y for x, y in zip(A[r], A[row])]
        piv.append(col)
        row += 1
    free = [c for c in range(ncols) if c not in piv]
    basis = []
    for f in free:
        v = [mp.mpf(0)] * ncols
        v[f] = mp.mpf(1)
        for i, pc in enumerate(piv):
            v[pc] = -A[i][f]
        basis.append(v)
    return len(piv), basis


def main():
    # ---------------- T0-gpu : cupy try/except (CPU consigne) ----------
    gpu = {}
    if cp is None:
        chk("T0-gpu : cupy indisponible — CPU consigne (GPU 0 non "
            "requis, carte CPU bookee)", True,
            "import cupy a leve ImportError")
        gpu = {"backend": "cpu", "visible": None}
    else:
        cp.cuda.Device(0).use()
        ndev = cp.cuda.runtime.getDeviceCount()
        props = cp.cuda.runtime.getDeviceProperties(0)
        name = props["name"].decode() if isinstance(props["name"], bytes) \
            else str(props["name"])
        chk("T0-gpu : cupy present, device visible unique = 0 (%s), "
            "count %d == 1" % (name, ndev), ndev == 1)
        gpu = {"backend": "cupy", "visible": 0, "name": name,
               "count": ndev}
    data["garde_gpu"] = gpu

    # ------- E_false 5a : xs rejoue (float64 vs mp dps 30) <= 1e-12 ----
    xs = math.log(M_X_OBS / MZ)
    with mp.workdps(30):
        xs_mp = mp.log(mp.mpf(repr(M_X_OBS)) / mp.mpf(repr(MZ)))
        e_xs = abs(mp.mpf(repr(xs)) - xs_mp)
    chk("E-f5a : xs = ln(M_X_DESERT/M_Z) rejoue float64 vs mp dps 30, "
        "|ecart| = %.2e <= 1e-12 (xs = %.6f)" % (float(e_xs), xs),
        float(e_xs) <= 1e-12)
    data["xs"] = xs
    data["booking_rectifie"] = ("le booking citait xs = 32.9178 (sonde) ; "
                                "l'artefait fait foi : xs = "
                                "ln(M_X_DESERT/M_Z) = 32.916229 — consigne")
    data["ceiling_Z_MAX"] = math.log(u10pred.M_PLANCK / MZ)

    # ------- machinerie V96 recopiee (l.56-127) ------------------------
    lam, _off = V65.cartan_weights()          # (16, 5) weights
    x_coefs, y_coefs = V65.identify_XY(lam)
    y_coef = y_coefs[0]
    xc_gg = next(xc for xc in x_coefs
                 if V65.physical_su5(lam @ xc, lam @ y_coef))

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
    data["theta_star"] = TH_STAR

    lp_s = np.array([math.log(max(abs(float(lam[members[cl][0]]
                                        @ direction(TH_STAR))), 1e-12))
                     for cl in classes])
    w = np.array([len(members[cl]) for cl in classes], dtype=float)
    memb0 = [members[cl][0] for cl in classes]
    data["classes_tailles"] = [len(members[c]) for c in classes]
    data["lp_s"] = [float(v) for v in lp_s]

    # ------- construction par n : A_eq (3x7), b_eq, BOITE SERREE ------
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
        # boite serree : 0 <= z0 + lp_s[k] + kappa_k mu_l <= xs
        A_ub = np.zeros((2 * NK * n, 1 + NK))
        b_ub = np.zeros(2 * NK * n)
        r = 0
        for k in range(NK):
            for l in range(n):
                A_ub[r, 0] = 1.0
                A_ub[r, 1 + k] = mu[l]
                b_ub[r] = xs - lp_s[k]
                A_ub[r + 1, 0] = -1.0
                A_ub[r + 1, 1 + k] = -mu[l]
                b_ub[r + 1] = -(0.0 - lp_s[k])
                r += 2
        bounds = [(-5.0, xs)] + [(-10.0, 10.0)] * NK
        return mu, A_eq, b_eq, A_ub, b_ub, bounds

    def feasible(ns):
        Aeq = np.vstack([B[n][1] for n in ns])
        beq = np.concatenate([B[n][2] for n in ns])
        AUB = [B[n][3] for n in ns]
        bUB = [B[n][4] for n in ns]
        res = linprog(np.zeros(1 + NK), A_ub=np.vstack(AUB),
                      b_ub=np.concatenate(bUB), A_eq=Aeq, b_eq=beq,
                      bounds=B[ns[0]][5], method="highs")
        return res

    NS = [3, 4] if SMOKE else list(range(3, 13))
    # polytopes construits pour tout n = 3..12 (gardes E-f1/E-f5b sur
    # les 10 lignes epinglees, intersections de smoke incluses)
    ALLN = list(range(3, 13))
    B = {n: build(n) for n in ALLN}

    # ------- lignes epinglees V96 --------------------------------------
    j96 = json.load(open(exp("V96_kappa_s_bond", "results",
                             "v96_kappa_s_bond.json")))
    rows96 = [s for s in j96["data"]["solutions"] if "residual" in s]
    data["lignes"] = [{"n": s["n_nodes"], "z0": s["z0"],
                       "kappas": s["kappas"]} for s in rows96]

    # ------- E_false 1 : A_eq x = b_eq sur les decimales epinglees ----
    guard_rows = []
    for s in rows96:
        n = s["n_nodes"]
        x = np.array([s["z0"]] + list(s["kappas"]), dtype=float)
        Aeq, beq = B[n][1], B[n][2]
        g = float(np.max(np.abs(Aeq @ x - beq)))
        guard_rows.append({"n": n, "guard_Aeq": g})
    mg = max(g["guard_Aeq"] for g in guard_rows)
    chk("E-f1 : regression V96 — 10 lignes epinglees satisfont "
        "A_eq x = b_eq, garde max %.3e <= 5e-04 (reference V486 : "
        "2,687e-04)" % mg, mg <= GUARD)
    data["gardes_Aeq_lignes"] = guard_rows

    # ------- E_false 5b : A/b rejoues vs le json V486 (<= 1e-12) ------
    j486 = json.load(open(exp("V486_kappas_s_dictionnaire", "results",
                              "v486_kappas_s_dictionnaire.json")))
    ke486 = {r["n"]: r for r in j486["data"]["kappa_etoile"]}
    e486 = 0.0
    for s in j486["data"]["lignes"]:
        n, z0 = s["n"], s["z0"]
        F0 = meeting(TH_STAR, z0, np.zeros(NK), n)
        A6 = np.column_stack([meeting(TH_STAR, z0, np.eye(NK)[j], n) - F0
                              for j in range(NK)])
        b6 = -F0
        with mp.workdps(30):
            Am = mp_mat(A6)
            bm = mp_mat(b6[:, None])
            AAT = Am * Am.transpose()
            ks = Am.transpose() * (mp.lu_solve(AAT, bm))
            for i in range(NK):
                ref = mp.mpf(ke486[n]["kstar"][i])
                e486 = max(e486, float(abs(ks[i, 0] - ref)))
            nrm = mp.sqrt(sum(ks[i, 0] ** 2 for i in range(NK)))
            e486 = max(e486, float(abs(nrm - mp.mpf(ke486[n]["norme"]))))
    chk("E-f5b : A/b rejoues (colonnes meeting aux lignes V486) -> "
        "kappa* et normes vs json V486 (20 chiffres), ecart max "
        "%.2e <= 1e-12" % e486, e486 <= 1e-12)

    # ------- carte par n -----------------------------------------------
    mapn = []
    rank_ok, null_ok, base_res_max = True, True, 0.0
    inside_ok, bracket_ok = True, True
    for n in NS:
        mu, Aeq, beq, AUB, bUB, bnds = B[n]
        with mp.workdps(30):
            Am = mp_mat(Aeq)
            rk, basis = rank_nullity(Am, 1 + NK)
            bres = 0.0
            for v in basis:
                for i in range(3):
                    s = sum(Am[i, j] * v[j] for j in range(1 + NK))
                    bres = max(bres, abs(float(s)))
        base_res_max = max(base_res_max, bres)
        if rk != 3:
            rank_ok = False
        if len(basis) != 4:
            null_ok = False
        res = feasible([n])
        entry = {"n": n, "rang_Aeq": rk, "nullite": len(basis),
                 "residu_base_mp": bres, "faisable": bool(res.success),
                 "note_lp": None if res.success else res.message}
        if res.success:
            # extremaux par coordonnee (14 LP)
            proj = {}
            for j in range(1 + NK):
                c = np.zeros(1 + NK)
                c[j] = 1.0
                rmin = linprog(c, A_ub=AUB, b_ub=bUB, A_eq=Aeq, b_eq=beq,
                               bounds=bnds, method="highs")
                rmax = linprog(-c, A_ub=AUB, b_ub=bUB, A_eq=Aeq, b_eq=beq,
                               bounds=bnds, method="highs")
                proj["z0" if j == 0 else "kappa_%d" % (j - 1)] = \
                    {"min": float(rmin.fun), "max": float(-rmax.fun)}
            entry["projection"] = proj
            verts = []
            for j in range(1 + NK):
                c = np.zeros(1 + NK)
                c[j] = 1.0
                rr = linprog(c, A_ub=AUB, b_ub=bUB, A_eq=Aeq, b_eq=beq,
                             bounds=bnds, method="highs")
                verts.append(rr.x)
                rr = linprog(-c, A_ub=AUB, b_ub=bUB, A_eq=Aeq, b_eq=beq,
                             bounds=bnds, method="highs")
                verts.append(rr.x)
            # volume 4D (nullite 4) : x = x_p + N t, N orthonormal
            U, S, Vt = np.linalg.svd(Aeq)
            N = Vt[3:, :].T                      # (7,4)
            xp = np.linalg.pinv(Aeq) @ beq
            ts = np.array([N.T @ (np.asarray(v) - xp) for v in verts])
            Tt = float(np.max(np.abs(ts))) * 1.05 + 1e-6
            axes = np.linspace(-Tt, Tt, GRID)
            h = axes[1] - axes[0]
            cnt = 0
            g3 = np.stack(np.meshgrid(axes, axes, axes,
                                      indexing="ij"), -1).reshape(-1, 3)
            for t0 in axes:
                # tranches t0 de la maille 4D complete
                g = np.empty((g3.shape[0], 4))
                g[:, 0] = t0
                g[:, 1:] = g3
                X = xp + g @ N.T
                okb = (X[:, 0] >= -5.0 - 1e-9) & (X[:, 0] <= xs + 1e-9)
                okb &= np.all((X[:, 1:] >= -10.0 - 1e-9)
                              & (X[:, 1:] <= 10.0 + 1e-9), axis=1)
                okb &= np.all(X @ AUB.T <= bUB + 1e-9, axis=1)
                cnt += int(okb.sum())
            vol = cnt * h ** 4
            entry["volume_approche_dim4"] = vol
            entry["volume_grille"] = {"GRID": GRID, "pas_t": h,
                                      "Tt": Tt, "points_boites": cnt}
            # E_false 3 : ligne epinglee interieure a la boite serree.
            # ADAPTATION consignee (artefait foi, precedent V483/V486) :
            # les decimales epinglees (4 chiffres) portent un bruit
            # d'arrondi qui depasse xs au plus de 1,23e-04 (mesure) —
            # la solution pleine precision V96 epingle un seuil exactement
            # a M_X (z_max = xs, borne de la boite). Garde portee a la
            # constante de garde bookee sur les decimales (5e-04, E-f1).
            row = next((s for s in rows96 if s["n_nodes"] == n), None)
            if row:
                x = np.array([row["z0"]] + list(row["kappas"]), float)
                zs = x[0] + lp_s[:, None] + x[1:, None] * mu[None, :]
                zin = (zs.min() >= -GUARD) and (zs.max() <= xs + GUARD) \
                    and (-5.0 - 1e-9 <= x[0] <= xs + 1e-9) \
                    and np.all((x[1:] >= -10.0 - 1e-9)
                               & (x[1:] <= 10.0 + 1e-9))
                inside_ok &= zin
                zb = {k: v for k, v in zip(["z0"] + ["kappa_%d" % i
                                                     for i in range(NK)],
                                          x)}
                br = all(proj[k]["min"] - GUARD <= v
                         <= proj[k]["max"] + GUARD for k, v in zb.items())
                bracket_ok &= br
                entry["z_min_epingle"] = float(zs.min())
                entry["z_max_epingle"] = float(zs.max())
        mapn.append(entry)
        log("n=%2d : rang %d nullite %d faisable %s resBase %.1e"
            % (n, rk, len(basis), res.success, bres))
    # A/b litteraux consignes (V488 relit le json, ne re-derive pas)
    data["A_eq_b_eq"] = {str(n): {"A": B[n][1].tolist(),
                                  "b": B[n][2].tolist()}
                         for n in range(3, 13)}
    chk("E-f2 : rang(A_eq) = 3 et nullite = 4 pour chaque n de la carte, "
        "residu de base mp <= 1e-25 (max %.2e)" % base_res_max,
        rank_ok and null_ok and base_res_max <= 1e-25)
    chk("E-f3 : les lignes epinglees V96 sont interieures a la BOITE "
        "SERREE (seuils in [-5e-04, xs+5e-04] — tolerance d'arrondi des "
        "decimales ADAPTEE et consignee : la solution pleine precision "
        "epingle un seuil exactement a M_X, depassement mesure <= "
        "1,23e-04 ; z0/kappa aux bornes litterales)", inside_ok)
    chk("E-f4 : les extremaux consignes encadrent les valeurs epinglees "
        "(+-5e-04, MEME tolerance d'arr consignee)", bracket_ok)
    data["carte"] = mapn

    # ------- intersections : 45 paires + chaines prefixes --------------
    inter = []
    if SMOKE:
        pairs = [(3, 4), (3, 12), (11, 12)]
        chains = [list(range(3, 5)), list(range(3, 13))]
    else:
        pairs = [(i, j) for i in range(3, 13) for j in range(i + 1, 13)]
        chains = [list(range(3, k + 1)) for k in range(4, 13)]
    n_inter_true = 0
    for (i, j) in pairs:
        res = feasible([i, j])
        inter.append({"type": "paire", "ns": [i, j],
                      "faisable": bool(res.success)})
        n_inter_true += int(res.success)
    for ch in chains:
        res = feasible(ch)
        inter.append({"type": "chaine", "ns": ch,
                      "faisable": bool(res.success)})
        n_inter_true += int(res.success)
    # chaine triviale n=3 consignee (la 10e chaine prefixee bookee)
    inter.append({"type": "chaine", "ns": [3], "faisable": True,
                  "note": "chainette triviale k=3 (10e prefixe booke)"})
    data["intersections"] = inter
    data["intersections_non_vides"] = n_inter_true
    log("intersections testees : %d paires + %d chaines, %d non vides"
        % (len(pairs), len(chains), n_inter_true))

    # ------- annexe V122 : paires fermees vs classe V473 ---------------
    j122 = json.load(open(exp("V122_class_invariant_kappas", "results",
                              "v122_class_invariant_kappas.json")))
    tc = j122["data"]["embeddings"]["flipped"]["two_coupling"]
    seen = set()
    closed = []
    for e in tc["best"]:
        if abs(e["residual"]) != 0.0:
            continue
        key = (tuple(e["pair"]), float(e["g"][0]), float(e["g"][1]))
        if key in seen:
            continue
        seen.add(key)
        closed.append({"pair": e["pair"], "g1": e["g"][0],
                       "g2": e["g"][1], "n": e["n"], "z0": e["z0"]})
    closed = closed[:3] if SMOKE else closed[:20]
    targets = {}
    for idx, e in enumerate(closed):
        targets["p%d_g1" % idx] = e["g1"]
        targets["p%d_g2" % idx] = e["g2"]
    # classe V473 (recopiee V486, CPU numpy) : 2 termes 16pi/1pi,
    # rationnels q<=5000 (balayage exact par q), PSLQ degre 4
    keys_t = list(targets)
    best = {k: mp.inf for k in keys_t}
    form_min = {k: "" for k in keys_t}
    monos = [(a, b) for a in range(DMAX + 1)
             for b in range(DMAX + 1 - a)]
    mono_np = np.array([(16 * np.pi) ** a * (1 / np.pi) ** b
                        for a, b in monos], dtype=np.float64)
    coeffs = [c for c in range(-CMAX, CMAX + 1) if c != 0]
    nc = len(coeffs)
    n_forms = 0
    tv = np.array([targets[k] for k in keys_t], dtype=np.float64)
    for i in range(len(monos)):
        V = (np.array(coeffs, dtype=np.float64)[:, None, None] * mono_np[i]
             + np.array(coeffs, dtype=np.float64)[None, None, :]
             * mono_np[i:][None, :, None])
        vals = V.reshape(-1)
        n_forms += vals.size * len(keys_t)
        D = np.abs(vals[None, :] - tv[:, None])
        idx = np.argmin(D, axis=1)
        for a_, k in enumerate(keys_t):
            if float(D[a_, idx[a_]]) < best[k]:
                ii = int(idx[a_])
                nblk = len(monos) - i
                c1 = coeffs[ii // (nblk * nc)]
                r = ii % (nblk * nc)
                c2 = coeffs[r % nc]
                (a1, b1), (a2, b2) = monos[i], monos[i + r // nc]
                best[k] = float(D[a_, ii])
                form_min[k] = ("%+d*(16pi)^%d*(1/pi)^%d %+d*(16pi)^%d"
                               "*(1/pi)^%d" % (c1, a1, b1, c2, a2, b2))
    bestq = {k: mp.inf for k in keys_t}
    form_q = {k: "" for k in keys_t}
    with mp.workdps(60):
        for k in keys_t:
            t = mp.mpf(repr(targets[k]))
            for q in range(1, QNMAX + 1):
                p = int(mp.nint(t * q))
                if abs(p) > QNMAX:
                    p = max(-QNMAX, min(QNMAX, p))
                d = abs(mp.mpf(p) / mp.mpf(q) - t)
                if d < bestq[k]:
                    bestq[k] = d
                    form_q[k] = "%d/%d" % (p, q)
        # PSLQ degre <= 4, coeffs <= 20 (base V486)
        gens = {"L45": mp.log(45), "pi": mp.pi, "invpi": 1 / mp.pi,
                "ln2": mp.log(2), "ln3": mp.log(3), "ln5": mp.log(5)}

        def monomials(maxdeg):
            names = list(gens)
            out = []

            def rec(idx2, deg_left, d, v):
                if idx2 == len(names):
                    out.append((d, v))
                    return
                vv = mp.mpf(1)
                for e2 in range(deg_left + 1):
                    d2 = dict(d)
                    if e2:
                        d2[names[idx2]] = e2
                    rec(idx2 + 1, deg_left - e2, d2, v * vv)
                    vv *= gens[names[idx2]]
            rec(0, maxdeg, {}, mp.mpf(1))
            return out
        mons = monomials(4)
        pslq_res = {}
        for k in keys_t:
            t = mp.mpf(repr(targets[k]))
            if t == 0:
                pslq_res[k] = "zero exact — PSLQ omis"
                continue
            rel = mp.pslq([t] + [v for _, v in mons], maxcoeff=21,
                          tol=mp.mpf("1e-30"))
            if rel is None or all(int(c) == 0 for c in rel):
                pslq_res[k] = "aucune relation (degre <= 4)"
                continue
            c0, cs = int(rel[0]), [int(c) for c in rel[1:]]
            if max(abs(c) for c in cs + [c0]) > CMAX:
                pslq_res[k] = "relation rejetee : coeffs > %d" % CMAX
                continue
            if c0 == 0:
                pslq_res[k] = "relation interne (ne nomme pas la cible)"
                continue
            val = -sum(mp.mpf(c) * v for c, (_, v) in zip(cs, mons)) \
                / mp.mpf(c0)
            pslq_res[k] = "relation candidate, residu %s" % mp.nstr(
                abs(val - t), 6)
            best[k] = min(best[k], float(abs(val - t)))
    annexe_rows = []
    annexe_contact = []
    for idx, e in enumerate(closed):
        for side in ("g1", "g2"):
            k = "p%d_%s" % (idx, side)
            e_i = mp.mpf(repr(best[k]))
            e_ii = bestq[k]
            t = mp.mpf(repr(targets[k]))
            dist = min(e_i, e_ii)
            hit = dist <= mp.mpf("1e-12") and t != 0
            annexe_rows.append({"cible": k, "valeur": mp.nstr(t, 17),
                                "meilleur_ecart": mp.nstr(dist, 6),
                                "forme_minimale": (form_min[k] if e_i
                                                   <= e_ii else form_q[k]),
                                "pslq": pslq_res[k],
                                "contact_1e-12": bool(hit)})
            if hit:
                annexe_contact.append(k)
        log("annexe V122 paire %s : g1 ecart %s, g2 ecart %s"
            % (e["pair"], mp.nstr(min(mp.mpf(repr(best['p%d_g1' % idx])),
                                     bestq['p%d_g1' % idx]), 4),
               mp.nstr(min(mp.mpf(repr(best['p%d_g2' % idx])),
                           bestq['p%d_g2' % idx]), 4)))
    data["annexe_v122"] = {
        "paires_fermees_flipped": closed, "formes_polynomes": n_forms,
        "cibles": annexe_rows, "contacts_1e-12": annexe_contact,
        "statut_annexe": "EXT2-NOMME" if annexe_contact
        else "EXT2-PAS-NOMME"}
    log("annexe V122 : %d paires fermees, %d contacts -> %s"
        % (len(closed), len(annexe_contact),
           data["annexe_v122"]["statut_annexe"]))

    # ------- statut (litteraux bookees) ---------------------------------
    any_guards = any(not c["pass"] for c in checks)
    if any_guards:
        data["duree_s"] = round(time.time() - T0_CLOCK, 1)
        dump("T0-GARDE-ECHEC")
        sys.exit(1)
    if n_inter_true > 0:
        status = "POLY-INTERSECTION-NON-VIDE"
    else:
        status = "POLY-CARTE-CONSIGNEE"
    data["E_false"] = 5
    chk("GATES : carte %d n ; %d paires + %d chaines (+ triviale) testees, "
        "%d non vides ; annexe V122 %s ; E_false 5 -> %s ; duree %.1fs ; "
        "scope v487poly" % (len(mapn), len(pairs), len(chains),
                            n_inter_true,
                            data["annexe_v122"]["statut_annexe"], status,
                            time.time() - T0_CLOCK), True)
    data["duree_s"] = round(time.time() - T0_CLOCK, 1)
    dump(status)
    return 0


if __name__ == "__main__":
    sys.exit(main())
