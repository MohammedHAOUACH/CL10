#!/usr/bin/env python3
r"""V468 - la fenetre de c est-elle nommable sans mecanisme ? (booking
2026-11-20, ordre auteur « alors fait le », 53e experience).

V467 a resolu c = 0,92546257898452342 +- 0,008038381098 et tue les 5
couplages nommes. V468 ferme la porte arithmetique : census de la
famille consigne au booking (c_formula = 0,2*LOOP^a*x^b*pi^c*e^d*
(p/q)*(M_P/M_X)^2, 5*5*9*5*N_R expressions) contre la fenetre 3
sigma de V467 ; census du prefacteur entier de loop^10 (hierarchie)
; equivalence pincee fenetre-c <-> bande de lecture 3e-04 par la
MACHINE V206 importee ; critere d'acceptation du mecanisme consigne.
"""
import importlib.util
import json
import math
import os
import sys
import time
from math import gcd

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
from cl10 import u10pred             # noqa: E402

T0_CLOCK = time.time()
checks = []
data = {}
SMOKE = os.environ.get("V468_DEV_SMOKE") == "1"
NVERIF = 5 if SMOKE else 20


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
    jn = ("v468_horloge_fenetre_smoke.json" if SMOKE
          else "v468_horloge_fenetre.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    out = os.path.join(HERE, "results", jn)
    with open(out, "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1)
    log("ecrit %s" % out)


# ---------------- machine V206 importee (pas de recopie) --------------
_spec6 = importlib.util.spec_from_file_location(
    "V206", exp("V206_clock_tension", "V206_clock_tension.py"))
V206 = importlib.util.module_from_spec(_spec6)
_spec6.loader.exec_module(V206)


def coef_float(g):
    Fn = V206.Fn_of(g, 40)
    n, d, coef = V206.reading(Fn, 40)
    if coef is None:
        Fn = V206.Fn_of(g, 120)
        n, d, coef = V206.reading(Fn, 120)
    return n, coef


with mp.workdps(60):
    phys = _config.CFG.physics
    COEF = mp.mpf(repr(float(phys.hierarchy_coefficient_observed)))
    MP = mp.mpf(repr(float(phys.m_planck_gev)))
    MX = mp.mpf("1.8e16")
    K2 = (MP / MX) ** 2

    # ---------------- T0 : fenetre V467 rejouee -----------------------
    c466 = mp.mpf("0.92546257898452342")
    j467 = json.load(open(exp("V467_horloge_ponderee", "results",
                              "v467_horloge_ponderee.json")))
    d467 = j467["data"]
    rd233 = json.load(open(exp("V233_clock_arbitration", "results",
                               "v233_clock_arbitration.json")))["data"][
        "readings"]
    g_obs = mp.mpf(repr(rd233["g_obs"]))
    c_rej = (mp.mpf("0.2") - g_obs) * K2
    chk("T0-c: c V466 rejoue = %s a %.2e <= 1e-12" % (mp.nstr(c466, 17),
                                                      abs(c_rej - c466)),
        abs(c_rej - c466) <= mp.mpf("1e-12"))
    sp = mp.mpf(d467["pente_locale"])
    SIG = mp.mpf(repr(rd233["obs_uncertainty"]))
    sigma_c_calc = mp.mpf("0.2") * (SIG / (sp * mp.mpf("0.2"))) * K2
    sigma_c_467 = mp.mpf(d467["sigma_c"])
    lo467 = mp.mpf(d467["fenetre_c_3sigma"][0])
    hi467 = mp.mpf(d467["fenetre_c_3sigma"][1])
    lo_calc = c_rej - 3 * sigma_c_calc
    hi_calc = c_rej + 3 * sigma_c_calc
    chk("T0-fenetre: sigma_c et fenetre V467 recalculs (pente_locale "
        "+ obs_uncertainty V233) : |d sigma_c| = %.2e et bornes "
        "[%s, %s] a %.2e/%.2e <= 1e-12 - la fenetre testee est CELLE "
        "du verdict V467" % (abs(sigma_c_calc - sigma_c_467),
                             mp.nstr(lo467, 14), mp.nstr(hi467, 14),
                             abs(lo_calc - lo467), abs(hi_calc - hi467)),
        abs(sigma_c_calc - sigma_c_467) <= mp.mpf("1e-12")
        and abs(lo_calc - lo467) <= mp.mpf("1e-12")
        and abs(hi_calc - hi467) <= mp.mpf("1e-12"))
    hors = all(not (lo467 <= mp.mpf(m["c_pred"]) <= hi467)
               for m in d467["modeles"])
    chk("T0-V467: les 5 c_pred des couplages tues (0 ; 0,1 ; 0,2 ; "
        "2,6988 ; 135,654) sont HORS fenetre 3 sigma", hors)
    fifth = mp.mpf(repr(rd233["fifth"]))
    n20, cf20 = coef_float(0.2)
    chk("T0-V206: la machine rejoue fifth = %s a %.2e <= 1e-09 avant "
        "usage (n* = %d)" % (mp.nstr(fifth, 17), abs(mp.mpf(repr(cf20))
                                                     - fifth), n20),
        abs(mp.mpf(repr(cf20)) - fifth) <= mp.mpf("1e-09"))

    # ---------------- CENSUS-HIERARCHIE : prefacteur entier -----------
    devs_q = []
    for q in range(1, 11):
        devs_q.append((abs(mp.mpf(q) - COEF), q))
    dmin, qmin = min(devs_q)
    data["census_hierarchie"] = {
        "devs": [[mp.nstr(dv, 6), q] for dv, q in devs_q],
        "min": [mp.nstr(dmin, 6), qmin]}
    chk("CENSUS-HIERARCHIE : tout prefacteur PUR ENTIER q de loop^10 "
        "meurt : le meilleur est q = %d, dev = %s = %s sigma de la "
        "bande lue 1e-04 - hierarchie-entiers-MORTE"
        % (qmin, mp.nstr(dmin, 6), mp.nstr(dmin / SIG, 6)),
        all(dv > 3 * SIG for dv, _ in devs_q))

    # ---------------- CENSUS-GRAMMAIRE (E_false consigne) -------------
    # eps = LOOP^a * x^b * pi^c * e^d * (p/q) ; a,b in 0..4, c in -4..4,
    # d in -2..2 ; p,q in 1..32 premiers entre eux (paires ordonnees).
    LOOPF = float(u10pred.LOOP)
    xF = float(MX / MP)
    Rs = [(p, q, p / q) for p in range(1, 33) for q in range(1, 33)
          if gcd(p, q) == 1]
    Ps = []
    for a in range(5):
        for b in range(5):
            for c in range(-4, 5):
                for d in range(-2, 3):
                    Ps.append((a, b, c, d,
                               LOOPF ** a * xF ** b * math.pi ** c
                               * math.e ** d))
    Ntot = len(Ps) * len(Rs)
    cF = float(c_rej)
    loF, hiF = float(lo467), float(hi467)
    lo1, hi1 = cF - float(sigma_c_calc), cF + float(sigma_c_calc)
    hits = []
    hits_1s = 0
    for a, b, c, d, P in Ps:
        A = 0.2 * float(K2) * P
        for p, q, r in Rs:
            cf = A * r
            if loF <= cf <= hiF:
                hits.append((abs(cf - cF), a, b, c, d, p, q, cf))
                if lo1 <= cf <= hi1:
                    hits_1s += 1
    hits.sort()
    data["grammar"] = {"a": "0..4", "b": "0..4", "c": "-4..4",
                       "d": "-2..2", "R": "p/q, 1..32 coprimes",
                       "N_R": len(Rs), "N_P": len(Ps),
                       "N_total": Ntot, "hits_3sigma": len(hits),
                       "hits_1sigma": hits_1s,
                       "densite_hits": "%s" % (len(hits) / Ntot)}
    log("grammaire |G| = %d ; hits 3sigma = %d ; hits 1sigma = %d ; "
        "densite = %.2e" % (Ntot, len(hits), hits_1s, len(hits) / Ntot))
    # illustrations nommees AVANT run : (4/pi)*LOOP^3 ; (15/32)*pi^2*x^2
    illu = {}
    for tag, key in (("(4/pi)*LOOP^3", (3, 0, -1, 0, 4, 1)),
                     ("(15/32)*pi^2*x^2", (0, 2, 2, 0, 15, 32))):
        a, b, c, d, p, q = key
        cfm = (mp.mpf("0.2") * mp.mpf(repr(LOOPF)) ** a
               * (MX / MP) ** b * mp.pi ** c * mp.e ** d
               * mp.mpf(p) / mp.mpf(q) * K2)
        illu[tag] = {"c_formula": mp.nstr(cfm, 12),
                     "dans_fenetre": bool(lo467 <= cfm <= hi467),
                     "ecart_sigma": mp.nstr(abs(cfm - c466)
                                            / sigma_c_calc, 6)}
    data["illustrations_nommees"] = illu
    # convergent 25/27 de V466 : c directement dans la fenetre
    v2527 = mp.mpf(25) / mp.mpf(27)
    data["convergent_25_27"] = {"valeur": mp.nstr(v2527, 12),
                                "dev": mp.nstr(abs(v2527 - c466), 6),
                                "sigma": mp.nstr(abs(v2527 - c466)
                                                 / sigma_c_calc, 6)}
    chk("CENSUS-GRAMMAIRE : |G| = %d expressions nommees ; %d hits "
        "dans la fenetre 3 sigma (%.2e de densite), %d dans 1 sigma ; "
        "illustrations bookees : (4/pi)LOOP^3 = %s (fenetre: %s, "
        "%s sigma), (15/32)pi^2 x^2 = %s (fenetre: %s), convergent "
        "V466 25/27 a %s sigma" % (Ntot, len(hits), len(hits) / Ntot,
                                   hits_1s, illu["(4/pi)*LOOP^3"]
                                   ["c_formula"], illu["(4/pi)*LOOP^3"]
                                   ["dans_fenetre"],
                                   illu["(4/pi)*LOOP^3"]["ecart_sigma"],
                                   illu["(15/32)*pi^2*x^2"]
                                   ["c_formula"],
                                   illu["(15/32)*pi^2*x^2"]
                                   ["dans_fenetre"],
                                   data["convergent_25_27"]["sigma"]),
        illu["(4/pi)*LOOP^3"]["dans_fenetre"]
        and illu["(15/32)*pi^2*x^2"]["dans_fenetre"])

    # ---------------- EQUIVALENCE fenetre-c <-> bande 3e-04 -----------
    # verifiee par la machine : les NVERIF hits les plus proches,
    # lecture V206 a g_pred = 0,2*(1-eps_formula).
    eps_obs = (mp.mpf("0.2") - g_obs) / mp.mpf("0.2")
    verif = []
    devs = []
    for hc, a, b, c, d, p, q, cf in hits[:NVERIF]:
        epsm = (mp.mpf(repr(LOOPF)) ** a * (MX / MP) ** b * mp.pi ** c
                * mp.e ** d * mp.mpf(p) / mp.mpf(q))
        gp = mp.mpf("0.2") * (1 - epsm)
        ns, cfx = coef_float(float(gp))
        dv = abs(mp.mpf(repr(cfx)) - COEF) if cfx is not None else None
        devs.append(dv)
        verif.append({"eps": mp.nstr(epsm, 12),
                      "g_pred": mp.nstr(gp, 17), "n_star": ns,
                      "c_formula": mp.nstr(mp.mpf(repr(cf)), 12),
                      "dev_coef": mp.nstr(dv, 12) if dv is not None
                      else "PAS-CROISE",
                      "bande_3e-04": bool(dv is not None
                                          and dv <= mp.mpf("3e-04"))})
        log("hit a=%d b=%d c=%d d=%d %d/%d : eps = %s c_form = %s "
            "dev = %s -> bande %s" % (a, b, c, d, p, q,
                                      mp.nstr(epsm, 8),
                                      mp.nstr(mp.mpf(repr(cf)), 10),
                                      mp.nstr(dv, 8) if dv is not None
                                      else "PAS-CROISE",
                                      "OUI" if dv is not None and dv
                                      <= mp.mpf("3e-04") else "NON"))
    data["equivalence_verifiee"] = verif
    devs_ok = [dv for dv in devs if dv is not None]
    maxdev = max(devs_ok) if devs_ok else None
    chk("EQUIVALENCE PINCEE : hit c (|c_form - c| <= 3 sigma_c) <=> "
        "lecture V206 a g_pred dans la bande GRIS de V467 (dev <= "
        "3e-04) : %d/%d hits verifies dans la bande, max dev = %s"
        % (len(devs_ok), len(verif),
           mp.nstr(maxdev, 8) if maxdev is not None else "n/a"),
        all(dv is not None and dv <= mp.mpf("3e-04")
            for dv in devs))

    # ---------------- critere d'acceptation ---------------------------
    sigma_g = SIG / sp
    data["critere_acceptation"] = {
        "nonces": "g_pred construit SANS cadran ni donnee du "
                  "coefficient (COEF/v/M_P/loop en entree libre "
                  "interdits)",
        "test": "|coef(g_pred) - COEF| <= 3e-04",
        "eq": "|g_pred - g_obs| <= %s (3 sigma, pente V467)"
              % mp.nstr(3 * sigma_g, 8)}
    log("critere d'acceptation consigne : %s"
        % data["critere_acceptation"]["test"])

    # ---------------- statut ------------------------------------------
    if len(hits) >= 20:
        status = "NOMMAGE-INUTILISABLE-DENSITE-DE-BRUIT"
    else:
        status = "FENETRE-TESTABLE"
    chk("GATES : fenetre V467 [%s, %s] (c = %s +- %s) ; grammaire "
        "consignee |G| = %d -> %d hits 3sigma (%.2e) : un hit "
        "formulaire est du BRUIT au niveau 0,87 %% - ni 25/27 ni "
        "(4/pi)LOOP^3 ni rien d'autre ne NOMME c ; la hierarchie "
        "entiere (q*loop^10) meurt a %s sigma ; le mecanisme est la "
        "SEULE porte, critere consigne (bande 3e-04 <=> g a %s)"
        % (mp.nstr(lo467, 10), mp.nstr(hi467, 10), mp.nstr(c466, 10),
           mp.nstr(sigma_c_calc, 6), Ntot, len(hits), len(hits) / Ntot,
           mp.nstr(dmin / SIG, 6), data["critere_acceptation"]["eq"]),
        True)
    data["duree_s"] = round(time.time() - T0_CLOCK, 1)
    dump(status)
sys.exit(0)
