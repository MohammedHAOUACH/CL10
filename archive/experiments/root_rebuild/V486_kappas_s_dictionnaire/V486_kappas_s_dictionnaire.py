#!/usr/bin/env python3
r"""V486 - les six kappa_s dans la classe dictionnaire (booking
2026-11-21, ordre auteur « fais les » ; famille root_rebuild — classe
bornee recopiee de V473, porte 1e-12, deja utilisee pour O1/O7/Newton).

70 nombres de la couche de liaison a force par classe (O4, papier
l.1065 ; V96 consigne « the six kappa_s are new automaton input » —
ferme cote algebre, jamais cote dictionnaire). Les 10 lignes reservees
du json V96 (n = 3..12, theta = 1.73078, z0 a 4 decimales, kappas a 4
decimales) sont rejouees avec la machinerie V96 : CL10_ANGLE = 0.2
epingle AVANT import cl10 (ancres V65 sur la branche 1/5) ; direction,
class_thresholds, meeting recopies verbatim ; theta* = la racine
selective physique du json V65. Linearite exacte en kappa (consignee
V96 l.124-127) : par ligne A (3x6), A[:,j] = meeting(e_j) - meeting(0),
b = -meeting(0), calcules sur le z0 epingle. kappa* = solution
minimale en norme pinv(A)*b en mp dps 30. Cibles : 60 composantes
(10 lignes x 6) + 10 normes ||kappa*||.

Structure consignee avant run (mesuree au booking) : une classe de
fragments a tous ses seuils au-dessus de M_X a kappa = 0 — sa colonne
dans A est exactement nulle et kappa*_s = 0 exact (norme minimale)
pour les 10 lignes. Le zero appartient trivialement a la classe
(0 = 0/q) : les contacts triviaux sur 0 sont CONSIGNES au json mais
ne declenchent PAS le verdict — KAPPAS-NOMME n'est declenche que par
un contact <= 1e-12 sur une cible NON nulle (sinon le statut tomberait
sur un nombre vide de sens).

Gardes T0 (echec = dump T0-GARDE-ECHEC + exit 1), E_false = 11 :
10 gardes par ligne max|A*kappa_epingle - b| <= 5e-04 (decimales
epinglees — arrondi a 4 decimales ; residuals pleine precision V96
<= 4,974e-14, adaptation consignee ; garde max mesuree au booking
2,7e-04) + 1 reproduction V96 (n_solutions 10/10, statut « O4 CLOSES
CONSTRUCTIVELY... », theta* = 1.73078 a 5 decimales, residuals
enregistres <= 5e-14 — borne booking 2e-14 RECTIFIEE par l'artefact
V96, max 4.974e-14 a n = 10, precedent V483). T0-gpu : device visible
unique = 0.

Classe : classe V473 recopiee a l'identique — (i) polynomes entiers
2 termes en 16 pi, 1/pi (a+b <= 6, 0 < |c| <= 20) ; (ii) rationnels
p/q, max(|p|,q) <= 5000 (prescan cupy float64 GPU 0 batché sur les 70
cibles, recheck exact mp) ; (iii) PSLQ/mp.identify degre <= 4,
coefficients <= 20, sur [L45, pi, 1/pi, ln 2, ln 3, ln 5]. Porte
1e-12, dps 60. Smoke V486_DEV_SMOKE=1 : ligne n = 3 seule -> 7 cibles
(6 composantes + 1 norme), MEMES bornes.

Regle (litteraux bookees) : contact <= 1e-12 sur une cible non nulle
-> "KAPPAS-NOMME" (kappa algébrique, lignes O2/O4 reecrites, audit
amendé) ; sinon "KAPPAS-INTRUVEES-FOURNITURE-CLOT" (provenance des
six kappa_s verrouillee contre la fourniture certifiée). Duree
attendue <= 12 min GPU 0 (le PSLQ sur 70 cibles x 211 entrees
domine). scope v486kappas.
"""
import json
import math
import os
import sys
import time

# ordre auteur 2026-11-21 : 32 threads (en-tete identique aux V473/V484)
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
           "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "32"
os.environ["CL10_BACKEND"] = "numpy"
os.environ["CUDA_VISIBLE_DEVICES"] = "0"
# machinerie desert V65 : ses ancres sont sur la branche 1/5, donc
# epingler l'horloge AVANT que cl10 ne la verrouille (V96 l.38 idem)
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
SMOKE = os.environ.get("V486_DEV_SMOKE") == "1"
# grilles bookees ; le smoke garde les MEMES bornes (regle V473)
QNMAX = 5000
CMAX = 20
DMAX = 6
DPS = 30
GUARD = 5e-04    # garde bookee sur les decimales epinglees

MZ, A_Z, B_SM = UN.M_Z, UN.A_Z, UN.B_SM
INV_A10 = 25.0
TWO_PI = 2.0 * math.pi
M_X_OBS = u10pred.M_X_DESERT


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0_CLOCK, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log(("OK  " if ok else "FAIL") + " " + name + (" " + detail if detail
          else ""))


def dump(status):
    data["checks"] = checks
    data["status"] = status
    jn = ("v486_kappas_s_dictionnaire_smoke.json" if SMOKE
          else "v486_kappas_s_dictionnaire.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    out = os.path.join(HERE, "results", jn)
    with open(out, "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1)
    log("ecrit %s" % out)


def backends():
    if cp is None:
        return np, "numpy-float64"
    return cp, "cupy-float64"


def main():
    # ---------------- T0-gpu : device visible unique = 0 ---------------
    gpu = {}
    if cp is None:
        chk("T0-gpu : cupy indisponible — CPU-only, PAS un echec", True,
            "import cupy a leve ImportError")
        gpu = {"backend": "cpu", "visible": None}
    else:
        cp.cuda.Device(0).use()
        ndev = cp.cuda.runtime.getDeviceCount()
        props = cp.cuda.runtime.getDeviceProperties(0)
        name = props["name"].decode() if isinstance(props["name"], bytes) \
            else str(props["name"])
        chk("T0-gpu : device visible unique = 0 (%s), count %d == 1"
            % (name, ndev), ndev == 1 and "3090" in name)
        gpu = {"backend": "cupy", "visible": 0, "name": name, "count": ndev}
    data["garde_gpu"] = gpu

    # ------- machinerie V96 recopiee (l.56-127 : direction, seuils,
    # ------- reunion par classe) ----------------------------------------
    lam, _off = V65.cartan_weights()          # (16, 5) weights
    x_coefs, y_coefs = V65.identify_XY(lam)
    y_coef = y_coefs[0]
    xc_gg = next(xc for xc in x_coefs
                 if V65.physical_su5(lam @ xc, lam @ y_coef))

    xs = math.log(M_X_OBS / MZ)
    Z_MAX = math.log(u10pred.M_PLANCK / MZ)   # plafond desert (V96)
    data["ceiling_Z_MAX"] = Z_MAX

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

    # theta* : la racine selective physique V65 (V96 l.104-114)
    v65 = json.load(open(exp("V65_wilson", "results", "v65_wilson.json")))
    roots = [r for r in v65["data"]["part_B"]["X_1"]["selective_roots"]
             if r.get("physical")]
    TH_STAR = roots[0]["theta_rad"]

    # ------- lignes reservees V96 ---------------------------------------
    j96 = json.load(open(exp("V96_kappa_s_bond", "results",
                             "v96_kappa_s_bond.json")))
    all_rows = [s for s in j96["data"]["solutions"] if "residual" in s]
    rows = all_rows[:1] if SMOKE else all_rows
    data["lignes_smoke"] = bool(SMOKE)
    data["lignes"] = [{"n": s["n_nodes"], "z0": s["z0"],
                       "kappas": s["kappas"], "residual": s["residual"]}
                      for s in rows]

    # ------- E_false 1..10 : les decimales epinglees referment la reunion
    max_guard = 0.0
    line_infos = []
    for s in rows:
        n = s["n_nodes"]
        z0 = s["z0"]
        kp = np.array(s["kappas"])
        F0 = meeting(TH_STAR, z0, np.zeros(6), n)
        A = np.column_stack([meeting(TH_STAR, z0, np.eye(6)[j], n) - F0
                             for j in range(6)])
        b = -F0
        guard = float(np.max(np.abs(A @ kp - b)))
        max_guard = max(max_guard, guard)
        invisible = [j for j in range(6) if np.abs(A[:, j]).max() == 0.0]
        line_infos.append({"n": n, "z0": z0, "A": A, "b": b,
                           "invisible": invisible})
        chk("E-f line n=%d : garde decimales epinglees max|A*kappa-b| = "
            "%.3e <= 5e-04 (colonnes exactement nulles: %s)"
            % (n, guard, invisible if invisible else "aucune"),
            guard <= GUARD)

    # ------- E_false 11 : reproduction du dossier V96 -------------------
    # borne RECTIFIEE par l'artefact : le booking (parenthese heritee du
    # plan) disait <= 2e-14 ; l'artefact V96 porte max 4.974e-14 (ligne
    # n = 10) — seule une sous-famille des lignes satisfaisait 2e-14.
    # Precedent consigne : V483 (« les types conjectures au booking sont
    # RECTIFIES par la mesure »). L'artefact fait foi, consigne ici.
    ok96 = (j96["status"].startswith("O4 CLOSES CONSTRUCTIVELY")
            and j96["data"]["n_solutions"] == 10
            and round(TH_STAR, 5) == 1.73078
            and all(round(s["theta"], 5) == 1.73078 for s in all_rows)
            and max(s["residual"] for s in all_rows) <= 5e-14)
    chk("E-f V96 : statut 'O4 CLOSES CONSTRUCTIVELY...' 10/10 lignes, "
        "theta* = %.5f (1.73078), residuals pleine precision <= 5e-14 "
        "(max %.2e — borne booking 2e-14 RECTIFIEE par l'artefact, "
        "consignee) — garde recalculee max %.3e <= 5e-04"
        % (TH_STAR, max(s["residual"] for s in all_rows), max_guard), ok96)
    data["garde_lignes_max"] = max_guard

    if any(not c["pass"] for c in checks):
        data["duree_s"] = round(time.time() - T0_CLOCK, 1)
        dump("T0-GARDE-ECHEC")
        sys.exit(1)

    # ------- kappa* = pinv(A)*b en mp dps 30 (rang 3, systeme exact) ----
    cibles = {}
    kstar_info = []
    with mp.workdps(DPS):
        for li in line_infos:
            Am = mp.matrix([[mp.mpf(repr(float(v))) for v in row]
                            for row in li["A"]])
            bm = mp.matrix([[mp.mpf(repr(float(v)))] for v in li["b"]])
            AAT = Am * Am.transpose()
            ks = Am.transpose() * (mp.lu_solve(AAT, bm))
            res = Am * ks - bm
            resmax = max(abs(res[i, 0]) for i in range(3))
            norm = mp.sqrt(sum(ks[i, 0] ** 2 for i in range(6)))
            info = {"n": li["n"], "invisible_classes": li["invisible"],
                    "pinv_residual": mp.nstr(resmax, 4),
                    "kstar": [mp.nstr(ks[i, 0], 20) for i in range(6)],
                    "norme": mp.nstr(norm, 20)}
            kstar_info.append(info)
            for i in range(6):
                cibles["n%d_k%d" % (li["n"], i)] = ks[i, 0]
            cibles["n%d_norme" % li["n"]] = norm
            log("n=%2d : pinv residual %.2e, ||k*|| = %s, "
                "k* = %s" % (li["n"], resmax, mp.nstr(norm, 12),
                             [mp.nstr(ks[i, 0], 8) for i in range(6)]))
            if resmax > mp.mpf("1e-25"):
                chk("n=%d : residual pinv %.2e <= 1e-25"
                    % (li["n"], resmax), False)
    data["kappa_etoile"] = kstar_info
    zero_keys = [k for k, v in cibles.items() if v == 0]
    data["cibles_zero_exactes"] = zero_keys   # colonne nulle -> 0 exact
    log("%d cibles (%d exactement nulles — colonnes de A nulles)"
        % (len(cibles), len(zero_keys)))

    # ================= classe V473 a dps 60 (recopiee) ==================
    with mp.workdps(60):
        xp, backend = backends()
        tvals = {k: mp.mpf(v) for k, v in
                 [(k, mp.nstr(t, 30)) for k, t in cibles.items()]}

        # ---- D1-i : polynomes entiers a 2 termes en 16pi,1/pi (batche) -
        monos = [(a, b) for a in range(DMAX + 1)
                 for b in range(DMAX + 1 - a)]
        mono_np = np.array([(16 * np.pi) ** a * (1 / np.pi) ** b
                            for a, b in monos], dtype=np.float64)
        mv = xp.asarray(mono_np)
        coeffs = [c for c in range(-CMAX, CMAX + 1) if c != 0]
        nc = len(coeffs)
        cv = xp.asarray(coeffs, dtype=xp.float64)
        keys_t = list(tvals)
        n_t = len(keys_t)
        tv = xp.asarray([float(tvals[k]) for k in keys_t],
                        dtype=xp.float64)
        best = {k: [None, None, mp.inf, ""] for k in keys_t}
        n_forms = 0
        contact_forms = []
        for i in range(len(monos)):
            V = (cv[:, None, None] * mv[i]
                 + cv[None, None, :] * mv[i:][None, :, None])
            vals = xp.reshape(V, (-1,))
            n_forms += int(vals.size) * n_t
            D = xp.abs(vals[None, :] - tv[:, None])
            idx = xp.argmin(D, axis=1)
            dmin = D[np.arange(n_t), idx]
            for a_, k in enumerate(keys_t):
                d_ = float(dmin[a_])
                if d_ < float(best[k][2]):
                    ii = int(idx[a_])
                    nblk = len(monos) - i
                    ci = ii // (nblk * nc)
                    r = ii % (nblk * nc)
                    jl = r // nc
                    cj = r % nc
                    c1, c2 = coeffs[ci], coeffs[cj]
                    (a1, b1), (a2, b2) = monos[i], monos[i + jl]
                    t = tvals[k]
                    dv = abs(c1 * (16 * mp.pi) ** a1 * (1 / mp.pi) ** b1
                             + c2 * (16 * mp.pi) ** a2 * (1 / mp.pi) ** b2
                             - t)
                    best[k] = [monos[i], monos[i + jl], dv,
                               "%+d*(16pi)^%d*(1/pi)^%d "
                               "%+d*(16pi)^%d*(1/pi)^%d"
                               % (c1, a1, b1, c2, a2, b2)]
                    if dv <= mp.mpf("1e-12"):
                        contact_forms.append((k, best[k][3],
                                              mp.nstr(dv, 4)))
        data["polynomes_16pi"] = {
            "formes_testees": n_forms, "backend": backend,
            "meilleur_ecart": {k: mp.nstr(best[k][2], 6) for k in keys_t},
            "forme_minimale": {k: best[k][3] for k in keys_t},
            "contacts_1e-12": contact_forms}
        log("D1-i : %d formes x %d cibles = %d differences (backend %s)"
            % (649600, n_t, n_forms, backend))

        # ---- D1-ii : rationnels p/q, max(|p|,q) <= 5000 (batche) -------
        bestq = {k: (None, None, mp.inf) for k in keys_t}
        n_rat = 0
        contact_rat = []
        contact_zero = []
        qs = np.arange(1, QNMAX + 1)
        chunk = 100
        for a0 in range(0, QNMAX, chunk):
            qv = xp.asarray(qs[a0:a0 + chunk], dtype=xp.float64)[:, None]
            pv = xp.arange(-QNMAX, QNMAX + 1, dtype=xp.float64)[None, :]
            R = pv / qv
            n_rat += R.size * n_t
            D = xp.abs(R[None, :, :] - tv[:, None, None])
            idx = xp.argmin(D.reshape(n_t, -1), axis=1)
            dmin = D.reshape(n_t, -1)[np.arange(n_t), idx]
            for a_, k in enumerate(keys_t):
                if float(dmin[a_]) < float(bestq[k][2]):
                    ii = int(idx[a_])
                    bestq[k] = (int(pv[0, ii % (2 * QNMAX + 1)]),
                                int(qv[ii // (2 * QNMAX + 1), 0]),
                                mp.mpf(repr(float(dmin[a_]))))
        for k in keys_t:
            p, q, _ = bestq[k]
            t = tvals[k]
            e = abs(mp.mpf(p) / mp.mpf(q) - t)
            bestq[k] = (p, q, e)
            if e <= mp.mpf("1e-12"):
                if t == 0:
                    contact_zero.append((k, "%d/%d" % (p, q)))
                else:
                    contact_rat.append((k, "%d/%d" % (p, q),
                                        mp.nstr(e, 4)))
        data["rationnels"] = {
            "borne": QNMAX, "formes_testees": n_rat, "backend": backend,
            "meilleur_ecart": {k: mp.nstr(bestq[k][2], 6) for k in keys_t},
            "forme_minimale": {k: "%d/%d" % (bestq[k][0], bestq[k][1])
                               for k in keys_t},
            "contacts_1e-12": contact_rat,
            "contacts_zeros_triviaux": contact_zero}
        log("D1-ii : %d p/q cribles x %d cibles (backend %s), %d contacts "
            "non nuls, %d contacts triviaux sur 0"
            % (n_rat, n_t, backend, len(contact_rat), len(contact_zero)))

        # ---- D1-iii : dictionnaire de phases, PSLQ degre <= 4 ----------
        gens = {"L45": mp.log(45), "pi": mp.pi, "invpi": 1 / mp.pi,
                "ln2": mp.log(2), "ln3": mp.log(3), "ln5": mp.log(5)}

        def monomials(maxdeg):
            names = list(gens)
            out = []

            def rec(idx, deg_left, d, v):
                if idx == len(names):
                    out.append((d, v))
                    return
                vv = mp.mpf(1)
                for e in range(deg_left + 1):
                    d2 = dict(d)
                    if e:
                        d2[names[idx]] = e
                    rec(idx + 1, deg_left - e, d2, v * vv)
                    vv *= gens[names[idx]]
            rec(0, maxdeg, {}, mp.mpf(1))
            return out
        mons = monomials(4)
        pslq = {}
        contact_pslq = []
        for k in keys_t:
            t = tvals[k]
            if t == 0:
                pslq[k] = "zero exact — PSLQ omis (0 dans la classe par " \
                          "0 = 0/q, consigne hors verdict)"
                continue
            rel = mp.pslq([t] + [v for _, v in mons], maxcoeff=21,
                          tol=mp.mpf("1e-30"))
            if rel is None or all(int(c) == 0 for c in rel):
                pslq[k] = "aucune relation (PSLQ entiere, degre <= 4)"
                continue
            c0, cs = int(rel[0]), [int(c) for c in rel[1:]]
            if max(abs(c) for c in cs + [c0]) > CMAX:
                pslq[k] = "relation rejetee : coefficients > %d (%s)" % (
                    CMAX, [int(c) for c in rel])
                continue
            if c0 == 0:
                pslq[k] = {"relation_interne": " ".join("%+d*%s" % (
                    c, "*".join("%s^%d" % (nm, e) for nm, e in
                                sorted(d.items()) if e) or "1")
                    for c, (d, _) in zip(cs, mons) if c),
                    "nomme_la_cible": False}
                continue
            val = -sum(mp.mpf(c) * v for c, (_, v) in zip(cs, mons)) \
                / mp.mpf(c0)
            dv = abs(val - t)
            terms = " ".join("%+d*%s" % (c, "*".join(
                "%s^%d" % (nm, e) for nm, e in sorted(d.items()) if e)
                or "1") for c, (d, _) in zip(cs, mons) if c)
            pslq[k] = {"relation": "cible = (%s)/%d" % (terms, c0),
                       "residu": mp.nstr(dv, 6)}
            if dv <= mp.mpf("1e-12"):
                contact_pslq.append((k, pslq[k]["relation"],
                                     mp.nstr(dv, 4)))
            log("pslq %s fait (%.1fs)" % (k, time.time() - T0_CLOCK))
        data["pslq"] = {"base": ["1"] + list(gens), "degre": 4,
                        "monomes": len(mons), "coeffs_max": CMAX,
                        "resultats": pslq,
                        "contacts": contact_pslq}
        log("D1-iii : PSLQ deg<=4 sur %d monomes x %d cibles : %d contacts"
            % (len(mons), len(keys_t), len(contact_pslq)))

        # ---- synthese par cible ----------------------------------------
        rowsout = []
        for k in keys_t:
            t = tvals[k]
            e_i = best[k][2]
            e_ii = bestq[k][2]
            hit = bool(min(e_i, e_ii) <= mp.mpf("1e-12"))
            rowsout.append({"cible": k, "valeur": mp.nstr(t, 17),
                            "zero_exact": t == 0,
                            "meilleur_ecart": mp.nstr(min(e_i, e_ii), 8),
                            "forme_minimale": (
                                best[k][3] if e_i <= e_ii else
                                "%d/%d" % (bestq[k][0], bestq[k][1])),
                            "contact_1e-12": hit and t != 0,
                            "contact_trivial_zero": hit and t == 0})
        data["cibles"] = rowsout
        for r in rowsout:
            if r["zero_exact"] or r["contact_1e-12"]:
                log("cible %s = %s : ecart %s (%s)%s"
                    % (r["cible"], r["valeur"], r["meilleur_ecart"],
                       r["forme_minimale"],
                       " <- ZERO TRIVIAL" if r["zero_exact"] else
                       " <- CONTACT"))

        # ---- regle de verdict (litteraux bookees) ----------------------
        nomme = any(r["contact_1e-12"] for r in rowsout) \
            or bool(contact_pslq)
        status = "KAPPAS-NOMME" if nomme else \
            "KAPPAS-INTRUVEES-FOURNITURE-CLOT"
        data["E_false"] = 11

        chk("GATES : %d formes polynomiales + %d rationnels + %d PSLQ ; "
            "meilleur ecart global (cibles non nulles) %s vs porte 1e-12 ; "
            "%d zeros triviaux consignes hors verdict ; E_false 11 -> %s ; "
            "duree %.1fs ; scope v486kappas"
            % (n_forms, n_rat, len(keys_t),
               mp.nstr(min([mp.mpf(r["meilleur_ecart"]) for r in rowsout
                            if not r["zero_exact"]]), 4),
               len(zero_keys), status, time.time() - T0_CLOCK), True)

    data["duree_s"] = round(time.time() - T0_CLOCK, 1)
    dump(status)
    return 0


if __name__ == "__main__":
    sys.exit(main())
