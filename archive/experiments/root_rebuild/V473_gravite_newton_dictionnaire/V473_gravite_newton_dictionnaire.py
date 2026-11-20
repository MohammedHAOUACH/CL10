#!/usr/bin/env python3
r"""V473 - gravite : Newton dans la classe dictionnaire (booking
2026-11-20, ordre auteur « trouve tous les solution pour qur la gravity de
la theorie devien solide et correcte » + « utilise les 32 thread et le gpu
0 », 58e experience ; famille root_rebuild — c'est la classe bornee du
papier, O7/Table 7, deja utilisee pour O1/O3/O7).

Cinq valeurs nommees du secteur gravite (§9.3, l.823-827) :
ln 45 = 3,8066624897703196 ; 4 ln 45 = 15,226649959081278 (le facteur de
gap de Bekenstein 15,2 du papier) ; G_cell = 1/(4 ln 45) = 6,5674e-02 ;
16 pi G_cell = 3,3012 ; et le rapport de gap 15,2266 / 6,6 = 2,30706.
Sont-elles NOMMEES par la classe bornee : (i) polynomes entiers a 2 termes
en 16 pi et 1/pi — monomes (16 pi)^a (1/pi)^b, a + b <= 6, coefficients
entiers 0 < |c| <= 20 ; (ii) rationnels p/q, max(|p|, q) <= 5000 (grille
explicite) ; (iii) dictionnaire de phases a puissances entieres, formes
reelles seulement : PSLQ/mp.identify de degre <= 4, coefficients <= 20,
sur [L45, pi, 1/pi, ln 2, ln 3, ln 5] ? Porte 1e-12 (mpmath dps 60 ;
grilles vectorisees cupy float64 en pre-scan sur GPU 0, exactitude
finale mpmath).

Gardes T0 (echec = dump T0-GARDE-ECHEC + exit 1) : ln 45 rejoue <= 1e-12
(ancre §9.3 ; adaptation consignee : le json V289 ne porte pas ln 45,
l'artefact V208 le porte sous newton/bond_entropy_ln45_from_V129) ;
4 ln 45 = facteur de gap nomme au papier (15,2) rejoue ; G_cell et
16 pi G_cell rejoues depuis §9.3 (json V208 newton/*). T0-gpu : device
visible unique = 0 (RTX 3090) ; cupy absent = CPU-only consigne.

Regle (litteraux bookees) : un contact |valeur - cible| <= 1e-12 ->
"NEWTON-NOMME" ; sinon "NEWTON-CONDITIONNEL-CONSIGNE". E_false = 4 cibles
+ 1 rapport de gap = 5.
"""
import json
import os
import sys
import time

# ordre auteur 2026-11-20 : 32 threads (en-tete identique au script V469)
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
           "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "32"
os.environ["CL10_BACKEND"] = "numpy"
# ordre auteur 2026-11-20 : GPU 0 pour les experiences (remplace
# l'ordre V448 GPU 1 ; GPU 1 reste a l'infrence, jamais visible ici)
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
SMOKE = os.environ.get("V473_DEV_SMOKE") == "1"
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
    jn = ("v473_gravite_newton_dictionnaire_smoke.json" if SMOKE
          else "v473_gravite_newton_dictionnaire.json")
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

    # ---------------- T0 : cibles rejouees depuis §9.3 -----------------
    j208 = json.load(open(exp("V208_metric_bilinear_cone", "results",
                              "v208_metric_bilinear_cone.json")))
    nw = j208["data"]["newton"]
    L45 = mp.log(45)
    a_ln45 = mp.mpf(repr(float(nw["bond_entropy_ln45_from_V129"])))
    a_4ln45 = mp.mpf(repr(float(nw["bekenstein_deficit_factor_4ln45"])))
    a_G = mp.mpf(repr(float(nw["G_in_cell_units_1_over_4ln45"])))
    a_16piG = mp.mpf(repr(float(nw["sixteen_pi_G"])))
    GAPCOR = mp.mpf("6.6")   # gap de Bekenstein apres correction de
                             # sommet, nomme au contexte du booking
    t_ln45 = abs(L45 - a_ln45)
    t_4ln45 = abs(4 * L45 - a_4ln45)
    t_G = abs(1 / (4 * L45) - a_G)
    t_16piG = abs(16 * mp.pi / (4 * L45) - a_16piG)
    chk("T0 ln 45 = %s rejoue vs json V208 (ancre §9.3 ; le json V289 ne "
        "porte pas ln 45 — l'artefact V208 newton/bond_entropy_"
        "ln45_from_V129 porte 3,8066624897703196, adaptation consignee) ; "
        "|d| = %.2e <= 1e-12" % (mp.nstr(L45, 17), t_ln45),
        t_ln45 <= mp.mpf("1e-12"))
    chk("T0 4 ln 45 = %s rejoue vs papier 15,2266 / json %s (|d| = %.2e "
        "<= 1e-12) ; G_cell = %s vs json %s (|d| = %.2e) ; 16 pi G = %s "
        "vs json %s (|d| = %.2e)"
        % (mp.nstr(4 * L45, 12), mp.nstr(a_4ln45, 12), t_4ln45,
           mp.nstr(1 / (4 * L45), 10), mp.nstr(a_G, 10), t_G,
           mp.nstr(16 * mp.pi / (4 * L45), 10), mp.nstr(a_16piG, 10),
           t_16piG),
        t_4ln45 <= mp.mpf("1e-12") and t_G <= mp.mpf("1e-12")
        and t_16piG <= mp.mpf("1e-12"))

    if any(not c["pass"] for c in checks):
        data["duree_s"] = round(time.time() - T0_CLOCK, 1)
        dump("T0-GARDE-ECHEC")
        sys.exit(1)

    cibles = {"ln45": L45, "4ln45": 4 * L45,
              "G_cell": 1 / (4 * L45), "16piG_cell": 16 * mp.pi / (4 * L45),
              "rapport_gap": 4 * L45 / GAPCOR}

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
        if dv <= mp.mpf("1e-12"):
            contact_pslq.append((k, pslq[k]["relation"], dv))
    data["pslq"] = {"base": ["1"] + list(gens), "degre": 4,
                    "monomes": len(mons), "coeffs_max": CMAX,
                    "resultats": pslq,
                    "contacts": contact_pslq}
    contacts_k = set(a for a, _, _ in contact_pslq)
    log("D1-iii : PSLQ deg<=4 sur %d monomes x 5 cibles : %s"
        % (len(mons), {k: ("contact!" if k in contacts_k else "aucune")
                       for k in cibles}))

    # ---------------- synthese par cible --------------------------------
    rows = []
    for k, t in cibles.items():
        e_i = best[k][2]
        e_ii = bestq[k][2]
        e_iii = mp.inf
        rows.append({"cible": k, "valeur": mp.nstr(t, 17),
                     "meilleur_ecart": mp.nstr(min(e_i, e_ii, e_iii), 8),
                     "forme_minimale": (
                         best[k][3] if e_i <= e_ii else
                         "%d/%d" % (bestq[k][0], bestq[k][1])),
                     "contact_1e-12": bool(min(e_i, e_ii) <=
                                           mp.mpf("1e-12"))})
    data["cibles"] = rows
    for r in rows:
        log("cible %s = %s : meilleur ecart %s (%s)"
            % (r["cible"], r["valeur"], r["meilleur_ecart"],
               r["forme_minimale"]))

    # ---------------- regle de verdict (litteraux bookees) --------------
    nomme = any(r["contact_1e-12"] for r in rows) or bool(contact_pslq)
    status = "NEWTON-NOMME" if nomme else "NEWTON-CONDITIONNEL-CONSIGNE"
    data["E_false"] = 5   # 4 cibles + 1 rapport de gap (booking)

    chk("GATES : %d formes polynomiales + %d rationnels + 5 PSLQ ; "
        "meilleur ecart global %s vs porte 1e-12 ; E_false 5 -> %s ; "
        "duree %.1fs ; scope v473gravite"
        % (n_forms, n_rat,
           mp.nstr(min([mp.mpf(r["meilleur_ecart"]) for r in rows]), 4),
           status, time.time() - T0_CLOCK), True)

    data["duree_s"] = round(time.time() - T0_CLOCK, 1)
    dump(status)
sys.exit(0)
