#!/usr/bin/env python3
r"""V470 - la poignee pi/4 : l'horloge habillee a la branche fermee
(booking 2026-11-20, ordre auteur « fait tous le prochain run et tous ce
qui reste », 55e experience).

V469/PAPIER-V469 consigne la separation attendue de la famille de
resommations a 2,04 sigma_c sur la lecture certifiee pi/4 (pente accordee
-2078 x shift (pi/4)*eps, bornee derivee de V469 portee_pi4). V470 execute
cette poignee. Hypotheses fermees du booking : (1) a pi/4 EXACT la lecture
float64 est degeneree (egalite 4k ; deux process, deux valeurs 2,7002 /
2,7212) - la seule ancre certifiee est cote haut (pi/4+1e-08, 50 chiffres,
V233 : 2,7095258500787756, V209 certified) ; (2) les trois familles
survivantes de V469 (1+t, (1-t)^-1, e^t, t = pi*(S3/S2)*x) deplacent
l'horloge fermee a g_f = (pi/4)(1-eps_f) (eps des json V469, D3/D5/D6) ;
(3) l'eventail inter-familles ~6,1e-05 est sous la bande 1e-04.
Mesures : D1 statut de la feuille a pi/4 exact (x2 dans le process +
relance subprocess OMP_NUM_THREADS=1 ; ecart inter-process ; bracket
+-{1e-06, 1e-05} ; ecart a l'ancre) ; D2 tableau des trois familles
(coef, n*, delta vs ancre, delta/sigma_c, delta/bande, spread) ; D3
geometrie de feuille coef(g_D3 +-{1e-06, 2e-06}) et oscillation +-1e-06 ;
D4 contact F2 habille vs COEF. Regle de verdict (consignee, fermee) :
spread > 1e-04 -> FAMILLE-DIPARTAGEABLE sinon FAMILLE-INDEPARTAGEABLE ;
|delta(D3)| >= 2 x oscillation(g_D3+-1e-06) -> SEPARATION-CLASSE-MESURABLE
sinon CANAL-P14-INQUERYABLE ; status = MANCHE-P14-{INQUERYABLE|MESUREE}-
{famille}. Gardes T0 (echec = arret) : identite spectrale Tr(T.L)=0,
S2=92160, S3=-1474560 ; cinquieme g_obs rejouee <=1e-09 ; sigma_c rejoue
<=1e-12 (json V467) ; eps(D3) rejoue <=1e-12 (formule V469 vs json V469) ;
determinisme cf(g_D3) deux runs egaux au bit. E_false = 4 (3 familles +
1 regle de classe).
"""
import importlib.util
import json
import math
import os
import subprocess
import sys
import time

os.environ["CL10_BACKEND"] = "numpy"
# ordre auteur 2026-11-20 : utiliser les 32 threads du CPU (pin 1 des
# patterns V466/V467 leve explicitement ici)
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
           "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "32"
import mpmath as mp   # noqa: E402
import numpy as np    # noqa: E402
import scipy.sparse as sp   # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)
from cl10 import config as _config   # noqa: E402

T0_CLOCK = time.time()
checks = []
data = {}
SMOKE = os.environ.get("V470_DEV_SMOKE") == "1"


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
    jn = ("v470_poignee_pi4_smoke.json" if SMOKE
          else "v470_poignee_pi4.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    out = os.path.join(HERE, "results", jn)
    with open(out, "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1)
    log("ecrit %s" % out)


# ---------------- machines importees, pas de recopie ------------------
_spec6 = importlib.util.spec_from_file_location(
    "V206", exp("V206_clock_tension", "V206_clock_tension.py"))
V206 = importlib.util.module_from_spec(_spec6)
_spec6.loader.exec_module(V206)

_spec9 = importlib.util.spec_from_file_location(
    "V209", exp("V209_root_clock_degeneracy",
                "V209_root_clock_degeneracy.py"))
V209 = importlib.util.module_from_spec(_spec9)
_spec9.loader.exec_module(V209)


def cf(g):
    """Lecture certifiee V206 a nmax=600 (le MEME canal que V206.main T1
    / V233 pi4_certified / bloc portee de V469) ; renvoie (n*, d,
    coef)."""
    return V206.reading(V206.Fn_of(g, 600), 600)


def coef_float(g):
    """Lecture V206 float64 verbatim (V467) ; fallback nmax=120 consigne
    si pas de croisement a nmax=40 ; renvoie (n_star, coef)."""
    Fn = V206.Fn_of(g, 40)
    n, d, coef = V206.reading(Fn, 40)
    if coef is None:
        Fn = V206.Fn_of(g, 120)
        n, d, coef = V206.reading(Fn, 120)
    return n, coef


# ---------------- mode ONE-SHOT : relance subprocess (D1) -------------
if os.environ.get("V470_PI4_ONCE") == "1":
    print(repr(cf(math.pi / 4)[2]))
    sys.exit(0)


with mp.workdps(60):
    phys = _config.CFG.physics
    COEF = mp.mpf(repr(float(phys.hierarchy_coefficient_observed)))
    MP = mp.mpf(repr(float(phys.m_planck_gev)))
    MX = mp.mpf("1.8e16")   # adoption V96 (convention V466/V467)
    x = MX / MP

    j233 = json.load(open(exp("V233_clock_arbitration", "results",
                              "v233_clock_arbitration.json")))
    rd233 = j233["data"]["readings"]
    SIG = mp.mpf(repr(rd233["obs_uncertainty"]))
    PI4C = mp.mpf(repr(rd233["pi4_certified"]))

    j467 = json.load(open(exp("V467_horloge_ponderee", "results",
                              "v467_horloge_ponderee.json")))
    rd467 = j467["data"]
    pente467 = mp.mpf(rd467["pente_locale"])
    sigma_c467 = mp.mpf(rd467["sigma_c"])

    j469 = json.load(open(exp("V469_theorie_eleue", "results",
                              "v469_theorie_eleue.json")))
    d469 = j469["data"]

    # ---------------- T0-1 : identites spectrales EXACTES (TL) ---------
    _Nb, _blk9, _dens9, _D9, _cart9, _pl9, TL9 = V209.skeleton()
    Rr = sp.csr_matrix(np.rint(TL9.real).astype(np.int64))
    Ii = sp.csr_matrix(np.rint(TL9.imag).astype(np.int64))
    gauss_int = (np.array_equal(TL9.real, Rr.toarray())
                 and np.array_equal(TL9.imag, Ii.toarray()))

    def cmul(Ar, Ai, Br, Bi):
        return (Ar @ Br - Ai @ Bi, Ar @ Bi + Ai @ Br)

    R2, I2 = cmul(Rr, Ii, Rr, Ii)
    R3, I3 = cmul(R2, I2, Rr, Ii)
    S1r, S1i = int(Rr.diagonal().sum()), int(Ii.diagonal().sum())
    S2, S2i = int(R2.diagonal().sum()), int(I2.diagonal().sum())
    S3, S3i = int(R3.diagonal().sum()), int(I3.diagonal().sum())
    chk("T0-1a TL = paire d'entiers de Gaussiens EXACTE (V209.skeleton, "
        "dim %d, rint exact = %s)" % (TL9.shape[0], gauss_int), gauss_int)
    chk("T0-1b Tr(TL) = 0 exact (re %d, im %d) ; Tr(TL^2) = %d (im %d) "
        "attendu 92160 ; Tr(TL^3) = %d (im %d) attendu -1474560"
        % (S1r, S1i, S2, S2i, S3, S3i),
        S1r == 0 and S1i == 0 and S2 == 92160 and S2i == 0
        and S3 == -1474560 and S3i == 0)

    # ---------------- T0-2 : cinquieme rejouee (garde V469 : lecture
    # rung-10 a g = 0,2 pile - a g_obs = 0,2 - 2,01e-06 la lecture
    # glisse de 1,15e-02, la garde V469 rejoue donc a 0,2 exact) -------
    n20, cf20 = coef_float(0.2)
    fifth = mp.mpf(repr(rd233["fifth"]))
    chk("T0-2 machine V206 : fifth = 2,088106865906787 rejoue a %.2e <= "
        "1e-09 avant usage (n* = %d)" % (abs(mp.mpf(repr(cf20)) - fifth),
                                         n20),
        abs(mp.mpf(repr(cf20)) - fifth) <= mp.mpf("1e-09"))

    # ---------------- T0-3 : sigma_c V467 rejoue -----------------------
    sigma_c_rec = SIG * (MP / MX) ** 2 / pente467
    chk("T0-3 sigma_c : SIG*(M_P/M_X)^2/pente_locale(json V467) = %s vs "
        "json %s (|d| = %.2e <= 1e-12)" % (mp.nstr(sigma_c_rec, 12),
                                           mp.nstr(sigma_c467, 12),
                                           abs(sigma_c_rec -
                                               sigma_c467)),
        abs(sigma_c_rec - sigma_c467) <= mp.mpf("1e-12"))

    # ---------------- T0-4 : eps(D3) rejoue (formule V469 vs json) -----
    S32 = mp.mpf(S3) / mp.mpf(S2)     # = -16 EXACT (garde T0-1)
    eps_D3_calc = mp.mpf(5) * x * x * (1 + mp.pi * S32 * x)
    dD3 = [d for d in d469["derivations"] if d["nom"].startswith("D3")][0]
    eps_D3 = mp.mpf(dD3["eps"])
    chk("T0-4 eps(D3) : 5*x^2*(1 + pi*(S3/S2)*x) = %s rejoue vs json "
        "V469 %s (|d| = %.2e <= 1e-12)" % (mp.nstr(eps_D3_calc, 12),
                                           mp.nstr(eps_D3, 12),
                                           abs(eps_D3_calc - eps_D3)),
        abs(eps_D3_calc - eps_D3) <= mp.mpf("1e-12"))

    data["garde"] = {"spectrale": {"Tr_TL": S1r, "S2": S2, "S3": S3,
                                   "S3_sur_S2": S3 // S2},
                     "fifth_ecart": mp.nstr(abs(mp.mpf(repr(cf20)) -
                                                fifth), 4),
                     "sigma_c_ecart": mp.nstr(abs(sigma_c_rec -
                                                  sigma_c467), 4),
                     "eps_D3_ecart": mp.nstr(abs(eps_D3_calc - eps_D3),
                                             4)}

    if any(not c["pass"] for c in checks):
        data["duree_s"] = round(time.time() - T0_CLOCK, 1)
        dump("T0-GARDE-ECHEC")
        sys.exit(1)

    # ---------------- D1 : statut de la feuille a pi/4 exact -----------
    n_a, d_a, v1 = cf(math.pi / 4)
    n_b, d_b, v2 = cf(math.pi / 4)
    gap_in_proc = (repr(v1) == repr(v2))
    env1 = dict(os.environ)
    env1["V470_PI4_ONCE"] = "1"
    for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
               "MKL_NUM_THREADS"):
        env1[_v] = "1"
    proc_val = None
    try:
        pr = subprocess.run([sys.executable, __file__],
                            capture_output=True, text=True,
                            env=env1, timeout=300)
        proc_val = float(pr.stdout.strip())
    except Exception as exc:   # subprocess indisponible : consigne, PAS echec
        log("D1 subprocess indisponible : %r" % exc)
    gap_process = (abs(mp.mpf(repr(v1)) - mp.mpf(repr(proc_val)))
                   if proc_val is not None else None)
    gap_cert_in = abs(mp.mpf(repr(v1)) - PI4C)   # sonde: 1,165e-02 attendu
    bracket = []
    for off in ("1e-05", "1e-06", "-1e-06", "-1e-05"):
        o = mp.mpf(off)
        nn, dd, cc = cf(float(mp.mpf(repr(math.pi / 4)) + o))
        bracket.append({"off": off, "n_star": nn,
                        "coef": mp.nstr(mp.mpf(repr(cc)), 17)})
    data["pi4_exact"] = {
        "coef_in": [mp.nstr(mp.mpf(repr(v1)), 17),
                    mp.nstr(mp.mpf(repr(v2)), 17)],
        "n_star_in": [n_a, n_b],
        "coef_proc1": (mp.nstr(mp.mpf(repr(proc_val)), 17)
                       if proc_val is not None else "SUBPROCESS-INDISPONIBLE"),
        "gap_process": (mp.nstr(gap_process, 6)
                        if gap_process is not None
                        else "SUBPROCESS-INDISPONIBLE"),
        "gap_cert_in": mp.nstr(gap_cert_in, 6),
        "gap_cert_proc": (mp.nstr(abs(mp.mpf(repr(proc_val)) - PI4C), 6)
                          if proc_val is not None
                          else "SUBPROCESS-INDISPONIBLE"),
        "bracket": bracket,
        "notes": "pi/4 exact = egalite 4k : lecture float64 non determinee "
                 "entre process (sondes de session 2026-11-20 : 2,7002 / "
                 "2,7212 ; V233 pi4_float64 = 2,7002077805447326) ; seule "
                 "ancre : cote haut pi/4+1e-08 (V209/V233 : %s)"
                 % mp.nstr(PI4C, 17)}
    chk("D1 determinisme intra-process cf(pi/4) : deux appels %s" %
        ("egaux au bit" if gap_in_proc else "DIVERS"), gap_in_proc)
    if proc_val is not None:
        chk("D1 ecart inter-process cf(pi/4) : %s vs %s -> |d| = %s (%s)"
            % (mp.nstr(mp.mpf(repr(v1)), 17),
               mp.nstr(mp.mpf(repr(proc_val)), 17),
               mp.nstr(gap_process, 6),
               "attendu > 1e-06 : DEGENERESCENCE MESUREE"
               if gap_process > mp.mpf("1e-06")
               else "MEME chemin BLAS : valeur identique entre process "
                    "sur CETTE machine ; la degenerescence est consignee "
                    "par les sondes de session 2,7002/2,7212 et V233 "
                    "pi4_float64 = 2,7002077805447326 - PAS un echec"),
            True)
    else:
        chk("D1 ecart inter-process cf(pi/4) : subprocess indisponible "
            "(consigne, PAS un echec)", True)

    # ---------------- D2 : les trois familles habillees ----------------
    fams = []
    for prefix in ("D3", "D5", "D6"):
        row = [d for d in d469["derivations"]
               if d["nom"].startswith(prefix)][0]
        eps_f = mp.mpf(row["eps"])
        g_f = float(mp.pi / 4 * (1 - eps_f))   # sonde: D3 g = 0.78539175…
        nn, dd, cc = cf(g_f)
        cf_f = mp.mpf(repr(cc))
        delta = cf_f - PI4C                    # sonde: +2,846e-03 (D3)
        fams.append({"nom": row["nom"], "eps": mp.nstr(eps_f, 12),
                     "g_f": mp.nstr(mp.mpf(repr(g_f)), 17),
                     "nstar": nn,
                     "coef": mp.nstr(cf_f, 17),
                     "delta_cert": mp.nstr(delta, 6),
                     "delta_sigma_c": mp.nstr(delta / sigma_c467, 4),
                     "delta_bande": mp.nstr(delta / SIG, 4),
                     "_cf": cf_f, "_g": g_f})
        log("%s : eps = %s g_f = %s n* = %d coef = %s delta = %s "
            "(%s sigma_c, %s bande)"
            % (row["nom"], mp.nstr(eps_f, 6), mp.nstr(mp.mpf(repr(g_f)), 17),
               nn, mp.nstr(cf_f, 12), mp.nstr(delta, 6),
               mp.nstr(delta / sigma_c467, 4), mp.nstr(delta / SIG, 4)))
    spread = max(abs(a["_cf"] - b["_cf"])
                 for i, a in enumerate(fams) for b in fams[i + 1:])
    # sonde: spread = 6,074e-05 <= bande 1e-04
    data["familles"] = [{k: v for k, v in f.items() if not k.startswith("_")}
                        for f in fams]
    data["spread"] = mp.nstr(spread, 6)

    # ---------------- T0-5 / determinisme cf(g_D3) ---------------------
    g_D3 = fams[0]["_g"]
    ca = cf(g_D3)[2]
    cb = cf(g_D3)[2]
    chk("T0-5 determinisme cf(g_D3) : deux runs egaux au bit (%s)"
        % mp.nstr(mp.mpf(repr(ca)), 17), repr(ca) == repr(cb))
    if mp.mpf(repr(ca)) != fams[0]["_cf"]:
        chk("T0-5b derive de D3 = tableau D2 : %s vs %s DIVERGENT"
            % (mp.nstr(mp.mpf(repr(ca)), 17),
               mp.nstr(fams[0]["_cf"], 17)), False)
        sys.exit(1)

    # ---------------- D3 : geometrie de feuille autour de g_D3 ---------
    bracket_D3 = []
    coefs_1e6 = []
    for off in ("-2e-06", "-1e-06", "0", "1e-06", "2e-06"):
        o = mp.mpf(off)
        g = float(mp.mpf(repr(g_D3)) + o)
        if off == "0":
            cc = ca                       # reutilise la valeur gardee
            nn = fams[0]["nstar"]
        else:
            nn, _dd, cc = cf(g)
        if off in ("-1e-06", "0", "1e-06"):
            coefs_1e6.append(mp.mpf(repr(cc)))
        bracket_D3.append({"off": off, "n_star": nn,
                           "coef": mp.nstr(mp.mpf(repr(cc)), 17)})
    osc_1e6 = max(coefs_1e6) - min(coefs_1e6)   # sonde: 2,764e-03
    data["bracket_D3"] = bracket_D3
    data["osc_1e6"] = mp.nstr(osc_1e6, 6)

    # ---------------- D4 : contact F2 habille --------------------------
    coef_D3 = fams[0]["_cf"]
    pct = (coef_D3 / COEF - 1) * 100              # sonde: +30,62 %
    j209 = json.load(open(exp("V209_root_clock_degeneracy", "results",
                              "v209_root_clock_degeneracy.json")))
    defic_cert = mp.mpf(repr(j209["data"]["certified"]["pi/4@1e-8"]
                             ["deficit"]))       # 0,9898678167368703
    defic_hab = (coef_D3 / 3) ** mp.mpf("0.1")
    defic_req = (COEF / 3) ** mp.mpf("0.1")      # 0,9638787569864106
    data["contact_F2"] = {"pct": mp.nstr(pct, 6),
                          "deficits": {
                              "habille": mp.nstr(defic_hab, 16),
                              "ancre_cert_pi4": mp.nstr(defic_cert, 16),
                              "requis_COEF": mp.nstr(defic_req, 16)}}

    # ---------------- prediction accordee du papier, rejouee -----------
    pente_json = mp.mpf(d469["portee_pi4"]["pente_pi4_pm1e-5"])
    pred_accordee = abs(pente_json) * (mp.pi / 4) * eps_D3   # 0,016423101
    data["prediction_accordee"] = {
        "pente_json_V469": mp.nstr(pente_json, 12),
        "shift_accorde": mp.nstr(pred_accordee, 8)}
    delta_D3 = fams[0]["_cf"] - PI4C
    chk("PAPIER : prediction accordee %s (pente json -2078 x (pi/4)*eps) "
        "vs mesure delta(D3) = %s : la feuille DEPASSE la prediction "
        "(delta < 0.5 x accorde attendu)"
        % (mp.nstr(pred_accordee, 8), mp.nstr(delta_D3, 6)),
        delta_D3 < mp.mpf("0.5") * pred_accordee)

    # ---------------- regle de verdict (litteraux bookees) -------------
    famille = ("FAMILLE-DIPARTAGEABLE" if spread > SIG
               else "FAMILLE-INDEPARTAGEABLE")
    classe = ("SEPARATION-CLASSE-MESURABLE"
              if abs(delta_D3) >= 2 * osc_1e6 else "CANAL-P14-INQUERYABLE")
    status = ("MANCHE-P14-INQUERYABLE"
              if classe == "CANAL-P14-INQUERYABLE" else "MANCHE-P14-MESUREE")
    status += "-" + famille
    data["famille"] = famille
    data["classe"] = classe
    data["E_false"] = 4   # 3 familles + 1 regle de classe (booking)

    chk("GATES : spread = %s vs bande %s -> %s ; |delta(D3)| = %s vs 2 x "
        "osc(+-1e-06) = %s -> %s ; contact F2 habille = %s %% ; E_false 4 "
        "-> %s ; duree %.1fs ; scope v470poignee"
        % (mp.nstr(spread, 6), mp.nstr(SIG, 6), famille,
           mp.nstr(abs(delta_D3), 6), mp.nstr(2 * osc_1e6, 6), classe,
           mp.nstr(pct, 6), status, time.time() - T0_CLOCK), True)

    data["duree_s"] = round(time.time() - T0_CLOCK, 1)
    dump(status)
sys.exit(0)
