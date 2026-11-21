#!/usr/bin/env python3
r"""V485 - echelles du desert : les e-folds fitted dans la classe
dictionnaire (booking 2026-11-21, ordre auteur « fais les » ; famille
root_rebuild — classe bornee recopiee de V473, porte 1e-12, deja
utilisee pour O1/O7/Newton).

Six e-folds sans dimension autour des deux seuils fitted de la
solution du desert (O4, papier l.1040 « the two fitted numbers of the
desert solution »). Les deux reunions sont RE-SOLUES in-script (pas
seulement lues du json V412) avec la machinerie mp dps 30 de V412 :
constantes epinglees M_Z = 91.1876, A_Z = (0.0169, 0.0338, 0.118),
B_SM = (4.1, -3.1666666666666665, -7), M_P = 1.22089e19, INV_A10 =
25, contenu 3x(10+10bar) + 1x(1,2), Cramer exact. Cotes : alpha_X =
1/25 (adoptee) et alpha_X = pi/64 (racine). Cibles : pour chaque
cote z_X = ln(M_P/M_X), z_10 = ln(M_X/M_10), z_12 = ln(M_X/M_(1,2))
-> {6,5327, 21,0815, 9,7759} (adoptee) et {4,5941, 28,1899,
-1,3713} (pi64). Adaptation consignee au booking : le booking citait
{5,6065, 14,3399, -1,3646} entre parentheses pour le cote pi64 ; la
rejoue sur les artefacts epingles montre que ces nombres ne sortent
pas de la formule bookee (ni des artefacts V237/V412, ni d'aucune
reunion en alpha_X balaye) — la formule aux valeurs re-solues fait
foi, l'artefact est juge.

Classe : classe V473 recopiee a l'identique — (i) polynomes entiers
2 termes en 16 pi, 1/pi (a+b <= 6, 0 < |c| <= 20) ; (ii) rationnels
p/q, max(|p|,q) <= 5000 (prescan cupy float64 GPU 0, recheck exact
mp) ; (iii) PSLQ/mp.identify degre <= 4, coefficients <= 20, sur
[L45, pi, 1/pi, ln 2, ln 3, ln 5]. Porte 1e-12, dps 60.

Gardes T0 (echec = dump T0-GARDE-ECHEC + exit 1), E_false = 5 :
reunion 1/25 rejouee vs json V412 <= 1e-13 relatif ; reunion pi64
rejouee <= 1e-13 relatif ; tau (desert 1,785375788944315e36 / racine
2,7648796282114365e39 / marge Super-K 115203.3178...) <= 1e-12 ;
matching V237 (dz10 = -5.136700563421241, dz12 = 13.097478575754943,
Cramer 2x2 a M_X epinglee) <= 1e-12 vs jsons V412 et V237 ;
identite d'horloge (pi/64)/0.04005 = 1.2256525646027596 <= 1e-12.
T0-gpu : device visible unique = 0.

Regle (litteraux bookees) : contact <= 1e-12 sur une des 6 cibles ->
"DESERT-NOMME" (seuil du desert algébrique, O2/O4 amendés) ; sinon
"DESERT-ECHELLES-INTRUVEES-FOURNITURE-CLOT" (fourniture fitted closee
comme O1/O7). Smoke V485_DEV_SMOKE=1 : 2 cibles (z_X adoptee, z_12
pi64), MEMES bornes de classe.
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

from cl10 import config as CFG              # noqa: E402
from cl10 import unification as UN          # noqa: E402
from cl10 import u10pred                    # noqa: E402
from cl10.paths import exp                  # noqa: E402

T0_CLOCK = time.time()
checks = []
data = {}
SMOKE = os.environ.get("V485_DEV_SMOKE") == "1"
# grilles bookees ; le smoke garde les MEMES bornes (regle V473)
QNMAX = 5000
CMAX = 20
DMAX = 6
DPS = 30


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0_CLOCK, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log(("OK  " if ok else "FAIL") + " " + name + (" " + detail if detail
          else ""))


def dump(status):
    data["checks"] = checks
    data["status"] = status
    jn = ("v485_desert_echelle_dictionnaire_smoke.json" if SMOKE
          else "v485_desert_echelle_dictionnaire.json")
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


def M(x):
    """pinned float -> mp at dps 30 (the pinned value IS the constant)"""
    return x if isinstance(x, mp.mpf) else mp.mpf(repr(x))


def solve_meeting(mp_alpha_x):
    """the three meeting equations, unknowns (x, zA, zB), mp Cramer
    (recopie V412 l.81-99)"""
    Rws, rhs = [], []
    for i in range(3):
        Rws.append([B_SM[i] + NA * DA[i] + NB * DB[i], -NA * DA[i],
                    -NB * DB[i]])
        rhs.append((1 / A_Z[i] - 1 / mp_alpha_x) * TWO_PI)
    det = mp.det([[Rws[r][c] for c in range(3)] for r in range(3)])
    cols = []
    for col in range(3):
        Mc = [[(Rws[r][c2] if c2 != col else rhs[r]) for c2 in range(3)]
              for r in range(3)]
        cols.append(mp.det(Mc) / det)
    x, zA, zB = cols
    return MZ * mp.e ** x, MZ * mp.e ** zA, MZ * mp.e ** zB


with mp.workdps(DPS):
    TWO_PI = 2 * mp.pi
    MZ = M(UN.M_Z)
    A_Z = [M(a) for a in UN.A_Z]
    B_SM = [M(b) for b in UN.B_SM]
    A10 = M(UN.ALPHA_10)
    M_P = M(UN.M_P)
    INV_A10 = 1 / A10                       # exactly 25 at the pinned repr
    DA = [M(6) / 5, M(2), M(2)]             # 10+10bar Dirac pair
    DB = [M(2) / 5, M(2) / 3, M(0)]         # (1,2) pair
    NA, NB = 3, 1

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

    # ------------- les deux reunions, re-solues in-script ---------------
    mx, m10, m12 = solve_meeting(A10)
    AXpi = mp.pi / 64
    mxp, m10p, m12p = solve_meeting(AXpi)

    # -------- E_false 1+2 : reproduction vs json V412 <= 1e-13 rel ------
    j412 = json.load(open(exp("V412_o4_core_exact_mp", "results",
                              "v412_o4_core_exact_mp.json")))
    mm = j412["data"]["meeting_mp"]
    pp = j412["data"]["pi64_mp"]

    def relm(a, b):
        return abs(M(a) - M(b)) / abs(M(b))
    r_meet = [relm(mx, mm["M_X_GeV"]), relm(m10, mm["M_10_GeV"]),
              relm(m12, mm["M_(1,2)_GeV"])]
    chk("T0-1 reunion adoptee (alpha_X = 1/25) re-solue : M_X = %.6e, "
        "M_10 = %.6e, M_(1,2) = %.6e GeV rejouent le json V412 a "
        "max %.2e <= 1e-13 relatif" % (mx, m10, m12, max(r_meet)),
        max(r_meet) <= mp.mpf("1e-13"))
    r_pi = [relm(mxp, pp["M_X_GeV"]), relm(m10p, pp["M_10_GeV"]),
            relm(m12p, pp["M_(1,2)_GeV"])]
    chk("T0-2 reunion racine (alpha_X = pi/64) re-solue : M_X = %.6e, "
        "M_10 = %.6e, M_(1,2) = %.6e GeV rejouent le json V412 a "
        "max %.2e <= 1e-13 relatif" % (mxp, m10p, m12p, max(r_pi)),
        max(r_pi) <= mp.mpf("1e-13"))

    # -------- E_false 3 : tau (formule V412, constantes epinglees) ------
    MPR = M(u10pred.M_P_ROBSON)
    GS, SY = M(u10pred.GEV_TO_S), M(u10pred.S_TO_YR)

    def tau_of(Mx, ax):
        return (Mx ** 4 / (ax ** 2 * MPR ** 5)) * GS / SY

    tau_desert = tau_of(mx, A10)
    tau_root = tau_of(mxp, AXpi)
    ceil_tau = M(CFG.CFG["bounds"]["tau_p_e_pi_superk_yr"])
    tm = j412["data"]["tau_mp"]
    r_tau = [relm(tau_desert, tm["tau_desert_yr"]),
             relm(tau_root, tm["tau_root_pi64_yr"]),
             relm(tau_root / ceil_tau, tm["root_margin"])]
    data["tau"] = {"tau_desert_yr": float(tau_desert),
                   "tau_root_pi64_yr": float(tau_root),
                   "ceiling_superk_yr": float(ceil_tau),
                   "root_margin": float(tau_root / ceil_tau)}
    chk("T0-3 tau : desert %s yr, racine %s yr, marge Super-K %.1f rejouent "
        "le json V412 a max %.2e <= 1e-12 relatif"
        % (mp.nstr(tau_desert, 8), mp.nstr(tau_root, 8),
           tau_root / ceil_tau, max(r_tau)),
        max(r_tau) <= mp.mpf("1e-12"))

    # -------- E_false 4 : matching V237 (Cramer 2x2, M_X epinglee) ------
    v237 = json.load(open(exp("V237_desert_threshold_matching", "results",
                              "v237_desert_threshold_matching.json")))
    art237 = v237["data"]
    MXF = M(CFG.CFG["desert"]["m_x_closed_gev"])
    xfix = mp.log(MXF / MZ)
    C = [(1 / A_Z[i] - 1 / AXpi) * TWO_PI
         - xfix * (B_SM[i] + NA * DA[i] + NB * DB[i]) for i in range(3)]
    Rw = [[-NA * DA[i], -NB * DB[i]] for i in range(3)]
    Mm = [[Rw[0][0] - Rw[1][0], Rw[0][1] - Rw[1][1]],
          [Rw[1][0] - Rw[2][0], Rw[1][1] - Rw[2][1]]]
    vv = [C[0] - C[1], C[1] - C[2]]
    d2 = mp.det(Mm)
    zA2 = mp.det([[vv[0], Mm[0][1]], [vv[1], Mm[1][1]]]) / d2
    zB2 = mp.det([[Mm[0][0], vv[0]], [Mm[1][0], vv[1]]]) / d2
    xpref = [mp.log(mp.mpf("1.2e7") / MZ), mp.log(mp.mpf("1.0e12") / MZ)]
    dz10, dz12 = zA2 - xpref[0], zB2 - xpref[1]
    t_dz = [abs(dz10 - M(pp["dz10_efolds"])),
            abs(dz12 - M(pp["dz12_efolds"])),
            abs(dz10 - M(art237["matching"]["dz10_efolds"])),
            abs(dz12 - M(art237["matching"]["dz12_efolds"]))]
    data["matching_v237"] = {"dz10_efolds": float(dz10),
                             "dz12_efolds": float(dz12)}
    chk("T0-4 matching V237 re-solu : dz10 = %.15f, dz12 = %.15f e-folds "
        "rejouent les jsons V412 et V237 a max %.2e <= 1e-12"
        % (dz10, dz12, max(t_dz)), max(t_dz) <= mp.mpf("1e-12"))

    # -------- E_false 5 : identite d'horloge (pin V397) -----------------
    pins = json.load(open(os.path.join(ROOT, "archive", "experiments",
                                       "root_rebuild",
                                       "V397_real_world_contact_sheet",
                                       "world_pins_2026_11_07.json")))
    meet_pin = M(pins["alpha_X_meeting"]["value"])      # 0.04005
    ratio_clock = AXpi / meet_pin
    r_clock = abs(ratio_clock - M(j412["data"]["clock_identity"]
                                  ["pi64_over_meeting"]))
    data["clock_identity"] = {"pi64_over_meeting": float(ratio_clock)}
    chk("T0-5 identite d'horloge : (pi/64)/pin(0.04005) = %s rejoue le json "
        "V412 a %.2e <= 1e-12" % (mp.nstr(ratio_clock, 17), r_clock),
        r_clock <= mp.mpf("1e-12"))

    # ---------------- cibles (e-folds sans dimension) -------------------
    allc = {"zX_adoptee": mp.log(M_P / mx),
            "z10_adoptee": mp.log(mx / m10),
            "z12_adoptee": mp.log(mx / m12),
            "zX_pi64": mp.log(M_P / mxp),
            "z10_pi64": mp.log(mxp / m10p),
            "z12_pi64": mp.log(mxp / m12p)}
    if SMOKE:
        allc = {"zX_adoptee": allc["zX_adoptee"],
                "z12_pi64": allc["z12_pi64"]}
    data["cibles_smoke"] = bool(SMOKE)
    data["cibles_valeurs"] = {k: mp.nstr(v, 17) for k, v in allc.items()}

    if any(not c["pass"] for c in checks):
        data["duree_s"] = round(time.time() - T0_CLOCK, 1)
        dump("T0-GARDE-ECHEC")
        sys.exit(1)

# ------------------ classe V473 a dps 60 (recopiee) ---------------------
with mp.workdps(60):
    cibles = {k: mp.mpf(mp.nstr(v, 30)) for k, v in allc.items()}
    xp, backend = backends()

    # --------- D1-i : polynomes entiers a 2 termes en 16pi,1/pi ---------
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

    # ---------------- D1-ii : rationnels p/q, max(|p|,q) <= 5000 --------
    bestq = {k: (None, None, mp.inf) for k in cibles}
    n_rat = 0
    contact_rat = []
    qs = np.arange(1, QNMAX + 1)
    for k, t in cibles.items():
        tf = float(t)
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

    # ---------- D1-iii : dictionnaire de phases, PSLQ degre <= 4 --------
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
    log("D1-iii : PSLQ deg<=4 sur %d monomes x %d cibles : %s"
        % (len(mons), len(cibles), {k: ("contact!" if k in contacts_k
                                        else "aucune") for k in cibles}))

    # ---------------- synthese par cible --------------------------------
    rows = []
    for k, t in cibles.items():
        e_i = best[k][2]
        e_ii = bestq[k][2]
        rows.append({"cible": k, "valeur": mp.nstr(t, 17),
                     "meilleur_ecart": mp.nstr(min(e_i, e_ii), 8),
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
    status = "DESERT-NOMME" if nomme else \
        "DESERT-ECHELLES-INTRUVEES-FOURNITURE-CLOT"
    data["E_false"] = 5

    chk("GATES : %d formes polynomiales + %d rationnels + %d PSLQ ; "
        "meilleur ecart global %s vs porte 1e-12 ; E_false 5 -> %s ; "
        "duree %.1fs ; scope v485desert"
        % (n_forms, n_rat, len(cibles),
           mp.nstr(min([mp.mpf(r["meilleur_ecart"]) for r in rows]), 4),
           status, time.time() - T0_CLOCK), True)

    data["duree_s"] = round(time.time() - T0_CLOCK, 1)
    dump(status)
sys.exit(0)
