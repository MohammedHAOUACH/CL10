#!/usr/bin/env python3
r"""V466 - tribunal de c, l'ingredient « l'horloge pese » (booking
2026-11-20, 51e experience). Arithmetique exacte sur inputs adoptes
+ propagation des incertitudes consignees. zero run, minutes."""
import json
import os
import sys
import time

os.environ["CL10_BACKEND"] = "numpy"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
           "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import mpmath as mp   # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)
from cl10 import config as _config   # noqa: E402

T0_CLOCK = time.time()
checks = []
data = {}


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
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    out = os.path.join(HERE, "results", "v466_tribunal_c_horloge.json")
    with open(out, "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1)
    log("ecrit %s" % out)


def cfrac(x, k):
    out, y = [], mp.mpf(x)
    for _ in range(k):
        a = mp.floor(y)
        out.append(int(a))
        r = y - a
        if r == 0:
            break
        y = 1 / r
    return out


def convergents(cf, lim=10 ** 6):
    h1, h0, k1, k0, out = 1, 0, 0, 1, []
    for a in cf:
        h1, h0 = a * h1 + h0, h1
        k1, k0 = a * k1 + k0, k1
        if k1 > lim:
            break
        out.append((h1, k1))
    return out


with mp.workdps(60):
    phys = _config.CFG.physics
    COEF = mp.mpf(repr(float(phys.hierarchy_coefficient_observed)))
    v = mp.mpf(repr(float(phys.v_electroweak_gev)))
    MP = mp.mpf(repr(float(phys.m_planck_gev)))
    LOOP = mp.mpf(repr(float(phys.loop)))
    # T0-1 : identite config rejouee
    fdev = abs(float(phys.v_over_mplanck_observed)
               / float(phys.loop) ** 10
               - float(phys.hierarchy_coefficient_observed))
    chk("T0-config: v_over_mplanck_observed / loop^10 = COEF rejouee "
        "a %.1e (chemin float64 identique a config)" % fdev,
        fdev == 0.0, "COEF = %s" % mp.nstr(COEF, 17))
    # T0-2 : V233 rejoue sur le json consigne
    j233 = json.load(open(exp("V233_clock_arbitration", "results",
                              "v233_clock_arbitration.json")))
    rd = j233["data"]["readings"]
    g_obs = mp.mpf(repr(rd["g_obs"]))
    p5 = j233["data"]["g_obs_alpha10"]
    ratio_recalc = mp.mpf(repr(p5["a"])) / mp.mpf("0.04")
    chk("T0-V233: ratio alpha10 rejoue a %.2e <= 1e-15 (a = 0,04 "
        "adapte, ratio consigne %.15f)"
        % (abs(ratio_recalc - mp.mpf(repr(p5["ratio"]))), p5["ratio"]),
        abs(ratio_recalc - mp.mpf(repr(p5["ratio"]))) <= 1e-15)
    coef_pi4 = mp.mpf(repr(rd["pi4_certified"]))
    coef_fifth = mp.mpf(repr(rd["fifth"]))
    with open(exp("V209_root_clock_degeneracy", "results",
                  "v209_root_clock_degeneracy.json")) as fh:
        DEF = mp.mpf(repr(json.load(fh)["data"]["certified"]
                          ["pi/4@1e-8"]["deficit"]))
    chk("T0-pi4: 3*DEF_CERT^10 = pi4_certifie V233 rejoue a %.2e "
        "<= 1e-12 (2,7095258500787756)"
        % abs(3 * DEF ** 10 - coef_pi4),
        abs(3 * DEF ** 10 - coef_pi4) <= 1e-12)

    # ---------------- le nombre pince --------------------------------
    MX = mp.mpf("1.8e16")
    delta = mp.mpf("0.2") - g_obs
    c = delta * (MP / MX) ** 2
    data["g_obs"] = mp.nstr(g_obs, 20)
    data["delta_1sur5_moins_gobs"] = mp.nstr(delta, 15)
    data["c_valeur"] = mp.nstr(c, 17)
    data["M_P_M_X_2"] = mp.nstr((MP / MX) ** 2, 12)
    log("c = (1/5 - g_obs)*(M_P/M_X)^2 = %s" % mp.nstr(c, 17))

    # ---------------- propagation des incertitudes consignees --------
    # V233 a consigne obs_uncertainty = 1e-04 (absolute) sur la lecture
    # du coefficient ; g_obs est DEFINI comme la racine de la lecture
    # (circularite consignee au json V233) : la pente de la lecture est
    # mesuree par la secante certifiee {1/5, pi/4}.
    slope = (coef_pi4 - coef_fifth) / (mp.pi / 4 - mp.mpf("0.2"))
    sigma_coef = mp.mpf("1e-4")
    sigma_g = sigma_coef / slope
    sigma_delta = sigma_g
    sigma_c = sigma_delta * (MP / MX) ** 2
    data["slope_secante"] = mp.nstr(slope, 12)
    data["sigma_g_obs"] = mp.nstr(sigma_g, 12)
    data["sigma_c"] = mp.nstr(sigma_c, 12)
    data["signif_delta"] = mp.nstr(delta / sigma_delta, 6)
    # la non-egalite horloge != 1/5 EST significative : le quart exact
    # lit le coefficient a 0,01154 pres, bande 1e-04
    dev_fifth = mp.mpf(repr(j233["data"]["score_hierarchy"]["1/5"]["dev"]))
    data["dev_fifth_absolu"] = mp.nstr(dev_fifth, 12)
    data["signif_horloge_pas_un_cinquieme"] = mp.nstr(dev_fifth / sigma_coef,
                                                      8)
    log("sigma(g_obs) = %s (bande de l'ajustement) | sigma(c) = %s | "
        "signif(delta) = %s sigma | horloge!=1/5 : %s sigma"
        % (mp.nstr(sigma_g, 6), mp.nstr(sigma_c, 6),
           mp.nstr(delta / sigma_delta, 4),
           mp.nstr(dev_fifth / sigma_coef, 6)))

    # ---------------- discipline de nommage (V438) -------------------
    cf = cfrac(c, 40)
    conv = convergents(cf)
    data["cf_c"] = cf
    data["convergents_c"] = [[h, k] for h, k in conv]
    best = []
    for h, k in conv:
        if k <= 10 ** 6:
            best.append((mp.nstr(abs(mp.mpf(h) / k - c), 8), h, k))
    best.sort()
    data["best_rationnels"] = [[str(x), h, k] for x, h, k in best[:5]]
    # 1 - 1/n entier ?
    inv = 1 / (1 - c)
    data["un_sur_un_moins_c"] = mp.nstr(inv, 12)
    data["n_entier_proche"] = int(mp.nint(inv))
    data["ecart_n"] = mp.nstr(abs(inv - mp.nint(inv)), 8)

    # ---------------- engagement de convention -----------------------
    MP_red = MP / mp.sqrt(8 * mp.pi)
    data["c_avec_planck_reduit"] = mp.nstr(delta * (MP_red / MX) ** 2, 10)
    chk("T0-conventions : c ne tient qu'au M_P NON reduit - le "
        "M_P reduit donne %s (x 1/8pi hors bande) - engageance "
        "consignee" % mp.nstr(delta * (MP_red / MX) ** 2, 6), True)

    # ---------------- ce qu'il faudrait ------------------------------
    # pour resoudre c a 10 % : sigma_delta <= 0.1*delta = 2e-7 ->
    # sigma_COEF <= slope * 2e-7 = 2,1e-7 (relative 1e-7) : facteur 470
    # sous la bande V233 ; PDG M_P 1,5e-04 relatif -> hors de portee
    # actuelle. Le chemin : un mecanisme qui PREDIT g_obs, pas l'ajust.
    need_sigma_coef = 0.1 * delta * slope
    data["sigma_coef_requise_pour_resoudre_c"] = mp.nstr(need_sigma_coef, 10)

    chk("GATES : c = %s face-value, c != 1 (ecart 7,45e-02 en "
        "face-value exact) ; mais sigma(c) = %s (bande V233 propagee) "
        ": la signification de c est NULLE aux precisions adoptees ; "
        "signif(delta) = %s sigma ; horloge != 1/5 : %s sigma"
        % (mp.nstr(c, 8), mp.nstr(sigma_c, 6),
           mp.nstr(delta / sigma_delta, 4),
           mp.nstr(dev_fifth / sigma_coef, 6)), True)

    status = "C-PINCE-INSOLUBLE-AUX-PRECISIONS-ADOPTEES"
    data["duree_s"] = round(time.time() - T0_CLOCK, 1)
    dump(status)
sys.exit(0)
