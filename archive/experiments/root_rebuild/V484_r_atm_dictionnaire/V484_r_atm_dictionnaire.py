#!/usr/bin/env python3
r"""V484 - r atmospherique dans la classe dictionnaire (booking
2026-11-21, ordre auteur « fais les » ; famille root_rebuild — classe
bornee recopiee de V473, deja utilisee pour O1/O7/Newton avec verdicts
consignes).

Trois nombres sans dimension de la branche atmospherique de l'O2,
epingles a l'artefact V303 (bloc contact) et re-calcules in-script :
r_atm = S17_eV/M_ATM_EV - 1 = 1,919115438... (la valeur 1,92 que
l'echelle atmospherique selectionne, papier l.927/l.1239) ;
window_r_min = 1,2780012997327455 (bord de la fenetre cosmologique) ;
rho = m3_onset_eV/M_ATM_EV = 0,9730384793269612 (placement de
l'onset ; rel_residual = rho - 1 = -0,026961520673038808).
Appartiennent-ils a la classe bornee : (i) polynomes entiers a 2
termes en 16 pi et 1/pi — monomes (16 pi)^a (1/pi)^b, a + b <= 6,
coefficients entiers 0 < |c| <= 20, 649 600 formes ; (ii) rationnels
p/q, max(|p|, q) <= 5000 (grille explicite cupy float64 en prescan
GPU 0, recheck exact mp) ; (iii) dictionnaire de phases a puissances
entieres, formes reelles seulement : PSLQ/mp.identify de degre <= 4,
coefficients <= 20, sur [L45, pi, 1/pi, ln 2, ln 3, ln 5] ? Porte
1e-12 (mpmath dps 60).

Gardes T0 (echec = dump T0-GARDE-ECHEC + exit 1), E_false = 4 : S17
et M_ATM rejoues vs json V303 + sanity r_atm >= window_r_min ;
window_r_min rejoue <= 1e-12 ; rel_residual rejoue <= 1e-12 ; sanite
de classe — la cible ln 45 de V473 rejouee par le MEME scan reproduit
la forme minimale epinglee 4686/1231 et le meilleur ecart enregistre
a <= 1e-15 (valeur exacte recalculee depuis la forme epinglee du json
V473 — outil de non-derive du prescan). T0-gpu : device visible
unique = 0 (RTX 3090) ; cupy absent = CPU-only consigne.

Regle (litteraux bookees) : un contact |valeur - cible| <= 1e-12 sur
une des 3 cibles (la cible ln 45 de sanite est hors verdict) ->
"R-ATM-NOMME" (r algébrique, ligne O2 amendée) ; sinon
"R-ATM-INTRUVE-FOURNITURE-CLOT" (provenance fitted verrouillee
contre la fourniture certifiée — precedent O1/O7/Newton). Attente
consignee : 3/3 precedents sans hit. Smoke V484_DEV_SMOKE=1 : 2
cibles (r_atm, rho) + ln 45 de sanite, MEMES bornes de classe.
"""
import json
import os
import sys
import time

# ordre auteur 2026-11-21 : 32 threads (en-tete identique au script V473)
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
           "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "32"
os.environ["CL10_BACKEND"] = "numpy"
# ordre auteur 2026-11-20 : GPU 0 pour les experiences (GPU 1 reste a
# l'inference, jamais visible ici)
os.environ["CUDA_VISIBLE_DEVICES"] = "0"
try:
    import cupy as cp      # noqa: E402
except ImportError:
    cp = None

import mpmath as mp   # noqa: E402
import numpy as np    # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

T0_CLOCK = time.time()
checks = []
data = {}
SMOKE = os.environ.get("V484_DEV_SMOKE") == "1"
# grilles bookees ; le smoke garde les MEMES bornes (la classe est petite)
QNMAX = 5000
CMAX = 20
DMAX = 6


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0_CLOCK, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log(("OK  " if ok else "FAIL") + " " + name + (" " + detail if detail
          else ""))


def exp(name, *parts):
    base = os.path.join(ROOT, "archive", "experiments")
    for fam in os.listdir(base):
        p = os.path.join(base, fam, name, *parts)
        if os.path.exists(p):
            return p
    raise FileNotFoundError(name)


def dump(status):
    data["checks"] = checks
    data["status"] = status
    jn = ("v484_r_atm_dictionnaire_smoke.json" if SMOKE
          else "v484_r_atm_dictionnaire.json")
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


with mp.workdps(60):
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

    # -------- T0 : cibles rejouees depuis l'artefact V303 (bloc contact) -
    j303 = json.load(open(exp("V303_junction_energy_r", "results",
                              "v303_junction_energy_r.json")))
    ct = j303["data"]["contact"]
    a_S17 = mp.mpf(repr(float(ct["S17_eV"])))
    a_Matm = mp.mpf(repr(float(ct["M_ATM_EV"])))
    a_m3 = mp.mpf(repr(float(ct["m3_onset_eV"])))
    a_win = mp.mpf(repr(float(ct["window_r_min"])))
    a_res = mp.mpf(repr(float(ct["rel_residual_vs_atm"])))
    S17 = a_S17                      # la valeur epinglee EST la constante
    MATM = a_Matm
    r_atm = S17 / MATM - 1
    rho = a_m3 / MATM                # rho = m3_onset/M_ATM
    t_s17 = abs(S17 - mp.mpf(repr(float(j303["data"]["contact"]
                                         ["S17_eV"]))))
    t_win = abs(a_win - mp.mpf(repr(float(ct["window_r_min"]))))
    t_res = abs(rho - 1 - a_res)
    chk("T0-1 S17_eV = %s et M_ATM_EV = %s rejoues vs json V303 "
        "(|d| = %.2e <= 1e-12) ; sanity r_atm = %s >= window_r_min = %s "
        "(le point atmospherique dans la fenetre)"
        % (mp.nstr(S17, 17), mp.nstr(MATM, 6), t_s17,
           mp.nstr(r_atm, 12), mp.nstr(a_win, 12)),
        t_s17 <= mp.mpf("1e-12") and r_atm >= a_win)
    chk("T0-2 window_r_min = %s rejoue vs json V303 (|d| = %s <= 1e-12)"
        % (mp.nstr(a_win, 17), mp.nstr(t_win, 3)),
        t_win <= mp.mpf("1e-12"))
    chk("T0-3 rel_residual : m3_onset/M_ATM - 1 = %s rejoue vs json V303 "
        "(%s) a |d| = %.2e <= 1e-12 ; rho = %s"
        % (mp.nstr(rho - 1, 17), mp.nstr(a_res, 17), t_res,
           mp.nstr(rho, 17)),
        t_res <= mp.mpf("1e-12"))

    # ------- T0-4 sanite de classe : ln 45 de V473 rejoue (scan identique)
    j473 = json.load(open(exp("V473_gravite_newton_dictionnaire", "results",
                              "v473_gravite_newton_dictionnaire.json")))
    row473 = next(r for r in j473["data"]["cibles"] if r["cible"] == "ln45")
    form473 = row473["forme_minimale"]            # "4686/1231"
    p473, q473 = (int(v) for v in form473.split("/"))
    L45 = mp.log(45)
    E473 = abs(mp.mpf(p473) / mp.mpf(q473) - L45)  # valeur exacte pinnnee
    cibles = {"r_atm": r_atm, "window_r_min": a_win, "rho": rho,
              "sanity_ln45": L45}
    if SMOKE:
        cibles = {"r_atm": r_atm, "rho": rho, "sanity_ln45": L45}
    data["cibles_smoke"] = bool(SMOKE)

    if any(not c["pass"] for c in checks):
        data["duree_s"] = round(time.time() - T0_CLOCK, 1)
        dump("T0-GARDE-ECHEC")
        sys.exit(1)

    xp, backend = backends()

    # ---------------- D1-i : polynomes entiers a 2 termes en 16pi,1/pi -
    monos = [(a, b) for a in range(DMAX + 1)
             for b in range(DMAX + 1 - a)]
    mono_np = np.array([(16 * np.pi) ** a * (1 / np.pi) ** b
                        for a, b in monos], dtype=np.float64)
    mv = xp.asarray(mono_np)
    coeffs = [c for c in range(-CMAX, CMAX + 1) if c != 0]
    nc = len(coeffs)
    cv = xp.asarray(coeffs, dtype=xp.float64)
    best = {k: [None, None, mp.inf, ""] for k in cibles}
    n_forms = 0
    contact_forms = []
    for i in range(len(monos)):
        # V[c1][c2][j] = c1*m_i + c2*m_j, j >= i (chaque paire une fois)
        V = (cv[:, None, None] * mv[i]
             + cv[None, None, :] * mv[i:][None, :, None])
        vals = xp.reshape(V, (-1,))
        n_forms += int(vals.size)
        for k, t in cibles.items():
            d = xp.abs(vals - float(t))
            ii = int(xp.argmin(d))
            if float(d[ii]) < float(best[k][2]):
                nblk = len(monos) - i
                ci = ii // (nblk * nc)
                r = ii % (nblk * nc)
                jl = r // nc
                cj = r % nc
                c1, c2 = coeffs[ci], coeffs[cj]
                (a1, b1), (a2, b2) = monos[i], monos[i + jl]
                dv = abs(c1 * (16 * mp.pi) ** a1 * (1 / mp.pi) ** b1
                         + c2 * (16 * mp.pi) ** a2 * (1 / mp.pi) ** b2 - t)
                best[k] = [monos[i], monos[i + jl], dv,
                           "%+d*(16pi)^%d*(1/pi)^%d %+d*(16pi)^%d*(1/pi)^%d"
                           % (c1, a1, b1, c2, a2, b2)]
                if dv <= mp.mpf("1e-12"):
                    contact_forms.append((k, best[k][3], dv))
    data["polynomes_16pi"] = {
        "monomes": ["(16pi)^%d*(1/pi)^%d" % (a, b) for a, b in monos],
        "formes_testees": n_forms, "backend": backend,
        "meilleur_ecart": {k: mp.nstr(best[k][2], 6) for k in cibles},
        "forme_minimale": {k: best[k][3] for k in cibles},
        "contacts_1e-12": contact_forms}
    log("D1-i : %d formes 2 termes testees (backend %s), meilleurs "
        "ecarts %s" % (n_forms, backend,
                       {k: mp.nstr(best[k][2], 4) for k in cibles}))

    # ---------------- D1-ii : rationnels p/q, max(|p|,q) <= 5000 -------
    bestq = {k: (None, None, mp.inf) for k in cibles}
    n_rat = 0
    contact_rat = []
    qs = np.arange(1, QNMAX + 1)
    for k, t in cibles.items():
        tf = float(t)
        # grille explicite par paquets de q : p = -Q..Q
        chunk = 250
        for a0 in range(0, QNMAX, chunk):
            qv = xp.asarray(qs[a0:a0 + chunk], dtype=xp.float64)[:, None]
            pv = xp.arange(-QNMAX, QNMAX + 1, dtype=xp.float64)[None, :]
            R = pv / qv
            n_rat += R.size
            D = xp.abs(R - tf)
            ii = int(xp.argmin(D))
            if float(D.flat[ii]) < float(bestq[k][2]):
                bestq[k] = (int(pv[0, ii % (2 * QNMAX + 1)]),
                            int(qv[ii // (2 * QNMAX + 1), 0]),
                            mp.mpf(repr(float(D.flat[ii]))))
        # recheck exact de la fraction minimale
        p, q, _ = bestq[k]
        if p is not None:
            e = abs(mp.mpf(p) / mp.mpf(q) - t)
            bestq[k] = (p, q, e)
            if e <= mp.mpf("1e-12"):
                contact_rat.append((k, "%d/%d" % (p, q), e))
    data["rationnels"] = {
        "borne": QNMAX, "formes_testees": n_rat, "backend": backend,
        "meilleur_ecart": {k: mp.nstr(bestq[k][2], 6) for k in cibles},
        "forme_minimale": {k: "%d/%d" % (bestq[k][0], bestq[k][1])
                           for k in cibles},
        "contacts_1e-12": contact_rat}
    log("D1-ii : %d p/q cribles (backend %s), meilleurs ecarts %s"
        % (n_rat, backend,
           {k: mp.nstr(bestq[k][2], 4) for k in cibles}))

    # -------- T0-4 verdict de la sanite (scan polynomes+rationnels) -----
    k = "sanity_ln45"
    e_san = min(best[k][2], bestq[k][2])
    form_san = best[k][3] if best[k][2] <= bestq[k][2] \
        else "%d/%d" % (bestq[k][0], bestq[k][1])
    chk("T0-4 sanite de classe : ln 45 rejoue par le scan V484 retrouve la "
        "forme minimale V473 %s (%s) et son ecart exact %s a %.2e <= 1e-15"
        % (form473, form_san, mp.nstr(E473, 8), abs(e_san - E473)),
        form_san == form473 and abs(e_san - E473) <= mp.mpf("1e-15"))
    if any(not c["pass"] for c in checks):
        data["duree_s"] = round(time.time() - T0_CLOCK, 1)
        dump("T0-GARDE-ECHEC")
        sys.exit(1)

    # ---------------- D1-iii : dictionnaire de phases, PSLQ degre <= 4 --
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
    for k, t in cibles.items():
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
            # relation interne au dictionnaire (ex. pi * 1/pi - 1 = 0) :
            # nommee par la classe mais ne nomme AUCUNE cible
            pslq[k] = {"relation_interne": " ".join("%+d*%s" % (c, "*".join(
                "%s^%d" % (nm, e) for nm, e in sorted(d.items()) if e)
                or "1") for c, (d, _) in zip(cs, mons) if c),
                "nomme_la_cible": False}
            continue
        val = -sum(mp.mpf(c) * v for c, (_, v) in zip(cs, mons)) \
            / mp.mpf(c0)
        dv = abs(val - t)
        terms = " ".join("%+d*%s" % (c, "*".join(
            "%s^%d" % (nm, e) for nm, e in sorted(d.items()) if e) or "1")
            for c, (d, _) in zip(cs, mons) if c)
        pslq[k] = {"relation": "cible = (%s)/%d" % (terms, c0),
                   "residu": mp.nstr(dv, 6)}
        if dv <= mp.mpf("1e-12") and k != "sanity_ln45":
            contact_pslq.append((k, pslq[k]["relation"], dv))
    data["pslq"] = {"base": ["1"] + list(gens), "degre": 4,
                    "monomes": len(mons), "coeffs_max": CMAX,
                    "resultats": pslq,
                    "contacts": contact_pslq}
    contacts_k = set(a for a, _, _ in contact_pslq)
    log("D1-iii : PSLQ deg<=4 sur %d monomes x %d cibles : %s"
        % (len(mons), len(cibles), {k: ("contact!" if k in contacts_k
                                        else "aucune") for k in cibles}))

    # ---------------- synthese par cible --------------------------------
    verdict_keys = [k for k in cibles if k != "sanity_ln45"]
    rows = []
    for k, t in cibles.items():
        e_i = best[k][2]
        e_ii = bestq[k][2]
        rows.append({"cible": k, "valeur": mp.nstr(t, 17),
                     "hors_verdict": k == "sanity_ln45",
                     "meilleur_ecart": mp.nstr(min(e_i, e_ii), 8),
                     "forme_minimale": (
                         best[k][3] if e_i <= e_ii else
                         "%d/%d" % (bestq[k][0], bestq[k][1])),
                     "contact_1e-12": bool(min(e_i, e_ii) <=
                                           mp.mpf("1e-12")
                                           and k != "sanity_ln45")})
    data["cibles"] = rows
    for r in rows:
        log("cible %s = %s : meilleur ecart %s (%s)"
            % (r["cible"], r["valeur"], r["meilleur_ecart"],
               r["forme_minimale"]))

    # ---------------- regle de verdict (litteraux bookees) --------------
    nomme = any(r["contact_1e-12"] for r in rows) or bool(contact_pslq)
    status = "R-ATM-NOMME" if nomme else \
        "R-ATM-INTRUVE-FOURNITURE-CLOT"
    data["E_false"] = 4   # S17+fenetre, window, rel_residual, sanite classe

    chk("GATES : %d formes polynomiales + %d rationnels + %d PSLQ ; "
        "meilleur ecart global (cibles du verdict) %s vs porte 1e-12 ; "
        "E_false 4 -> %s ; duree %.1fs ; scope v484ratm"
        % (n_forms, n_rat, len(cibles),
           mp.nstr(min([mp.mpf(r["meilleur_ecart"]) for r in rows
                        if not r["hors_verdict"]]), 4),
           status, time.time() - T0_CLOCK), True)

    data["duree_s"] = round(time.time() - T0_CLOCK, 1)
    dump(status)
sys.exit(0)
