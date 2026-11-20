#!/usr/bin/env python3
r"""V467 - l'horloge pese : pente locale, correction de V466, tribunal
des couplages nommes (booking 2026-11-20, ordre auteur « fait le fait
tous », 52e experience).

V466 a propage l'incertitude V233 (sigma_coef = 1e-04) avec la pente
SECANTE {1/5, pi/4} = 1,0615 -> sigma(g_obs) = 9,42e-05 : c =
0,92546257898452342 declare insoluble (0,021 sigma). Mais V233 donne
0,01154275473295474 / 2,0116e-06 ~ 5,7e+03 : la lecture est ~5700x
plus raide localement a la racine. Si la pente locale se confirme,
sigma(g_obs) = 1e-04/pente ~ 1,7e-08 : c est resoluble a ~1 % et les
couplages gravitaires NOMMES a zero cadran deviennent testables.

(1) pente locale par difference centrale +-2e-06 sur la MACHINE V206
(float64, importee sans recopie) ; (2) tribunal de 5 modeles nommes
eps in {0, x^2/2, x^2, LOOP*x, x}, x = M_X/M_P, g_pred = 0,2*(1-eps),
dev = |coef(g_pred) - COEF| : SURVIT <= 1e-04, GRIS <= 3e-04, sinon
MEURT (PAS-CROISE a nmax=120 = MEURT consigne) ; (3) branches bookées
: critere pente locale >= 100 (A raide / B douce).
"""
import importlib.util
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
from cl10 import u10pred             # noqa: E402

T0_CLOCK = time.time()
checks = []
data = {}
SMOKE = os.environ.get("V467_DEV_SMOKE") == "1"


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
    jn = ("v467_horloge_ponderee_smoke.json" if SMOKE
          else "v467_horloge_ponderee.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    out = os.path.join(HERE, "results", jn)
    with open(out, "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1)
    log("ecrit %s" % out)


# ---------------- machines importees, pas de recopie ------------------
# V206 : la lecture float64 (Fn_of/first_crossing/reading) ; main() est
# garde sous __main__, exec_module sans effet de bord de run.
_spec6 = importlib.util.spec_from_file_location(
    "V206", exp("V206_clock_tension", "V206_clock_tension.py"))
V206 = importlib.util.module_from_spec(_spec6)
_spec6.loader.exec_module(V206)

# V209 : le ladder mp certifie (ceye/cmm/tr_AB/skeleton) pour le
# recoupement deux moteurs.
_spec9 = importlib.util.spec_from_file_location(
    "V209", exp("V209_root_clock_degeneracy",
                "V209_root_clock_degeneracy.py"))
V209 = importlib.util.module_from_spec(_spec9)
_spec9.loader.exec_module(V209)

LOOP = float(u10pred.LOOP)   # seuil de croisement (comme V464/V465)
with open(exp("V209_root_clock_degeneracy", "results",
              "v209_root_clock_degeneracy.json")) as fh:
    DEF_CERT = float(json.load(fh)["data"]["certified"]
                     ["pi/4@1e-8"]["deficit"])


def coef_float(g):
    """Lecture V206 float64 verbatim ; fallback nmax=120 consigne si
    pas de croisement a nmax=40 ; renvoie (n_star, coef)."""
    Fn = V206.Fn_of(g, 40)
    n, d, coef = V206.reading(Fn, 40)
    if coef is None:
        Fn = V206.Fn_of(g, 120)
        n, d, coef = V206.reading(Fn, 120)
    return n, coef


# ---------------- ladder certifie (V464/V465 verbatim, T0 nu) --------
_GC = {}


def mp_ladder_shift(angle_expr, nmax, dps, planes, blocks, dens, cart,
                    shift_term=None, shift_eig=None):
    with mp.workdps(dps + 6):
        txt = str(angle_expr)
        g = (mp.mpf(txt) if txt.replace('.', '', 1).replace('-', '', 1)
             .isdigit() else eval(txt, {"mp": mp, "mpf": mp.mpf,
                                        "pi": mp.pi, "sqrt": mp.sqrt}))
        cosv, sinv = mp.cos(g), mp.sin(g)
        key = (txt, dps)
        if key not in _GC:
            G0 = V209.ceye(V209.D_S, mp.mpf(1), mp.mpf(0))
            for T in planes:
                Fm = [[((cosv if a == b else mp.mpf(0)) + sinv * t[1],
                        (mp.mpf(0) if a == b else mp.mpf(0))
                        - sinv * t[0])
                       for b, t in enumerate(row)]
                      for a, row in enumerate(T)]
                G0 = V209.cmm(G0, Fm)
            _GC[key] = G0
        G = _GC[key]
        Mx = [[(mp.mpf(0), mp.mpf(0))] * V209.D_S
              for _ in range(V209.D_S)]
        Mterms = {}
        for e in V209.EIGS:
            pc, ps = mp.cos(g / 2 * e), mp.sin(g / 2 * e)
            Bm, Cm = blocks[e]
            acc = [[(pc * Bm[a][b] - ps * Cm[a][b],
                     pc * Cm[a][b] + ps * Bm[a][b])
                    for b in range(V209.D_S)]
                   for a in range(V209.D_S)]
            Ma = V209.cmm(acc, G)
            inv = 1 / (dens[e] * V209.D_L)
            Ma = [[(inv * Ma[a][b][0], inv * Ma[a][b][1])
                   for b in range(V209.D_S)] for a in range(V209.D_S)]
            Mterms[e] = Ma                      # exposed: J_Ae per booking
            Mx = [[(Mx[a][b][0] + Ma[a][b][0], Mx[a][b][1] + Ma[a][b][1])
                   for b in range(V209.D_S)] for a in range(V209.D_S)]
        if shift_eig is not None:
            alpha, e = shift_eig
            Ma = Mterms[e]
            Mx = [[(Mx[a][b][0] + alpha * Ma[a][b][0],
                    Mx[a][b][1] + alpha * Ma[a][b][1])
                   for b in range(V209.D_S)] for a in range(V209.D_S)]
        if shift_term is not None:
            alpha, mat = shift_term
            Mx = [[(Mx[a][b][0] + alpha * mp.mpf(float(z.real)),
                    Mx[a][b][1] + alpha * mp.mpf(float(z.imag)))
                   for b, z in enumerate(row)]
                  for a, row in enumerate(mat)]
        X = V209.cmm(Mx, G)
        Xp, Gp = (V209.ceye(V209.D_S, mp.mpf(1), mp.mpf(0)),
                  V209.ceye(V209.D_S, mp.mpf(1), mp.mpf(0)))
        out = {}
        for n in range(1, nmax + 1):
            Xp = V209.cmm(Xp, X)
            Gp = V209.cmm(Gp, G)
            cG = sum((mp.sqrt(A * A + B * B) for A, B in
                      V209.tr_AB(Gp, cart)), mp.mpf(0))
            cX = sum((mp.sqrt(A * A + B * B) for A, B in
                      V209.tr_AB(Xp, cart)), mp.mpf(0))
            out[n] = {"cnorm_G": cG, "cnorm_X": cX,
                      "F": (cX / cG) if cG != 0 else None}
        first_crossing = None
        for n in range(190, min(215, nmax) + 1):
            Fn = out.get(n, {}).get("F")
            if Fn is not None and 1e-9 < abs(Fn) <= LOOP:
                first_crossing = n
                break
        return out, first_crossing, Mterms


with mp.workdps(60):
    phys = _config.CFG.physics
    COEF = mp.mpf(repr(float(phys.hierarchy_coefficient_observed)))
    MP = mp.mpf(repr(float(phys.m_planck_gev)))
    LOOPM = mp.mpf(repr(LOOP))
    MX = mp.mpf("1.8e16")

    # ---------------- T0-config : identite rejouee -------------------
    fdev = abs(float(phys.v_over_mplanck_observed)
               / float(phys.loop) ** 10
               - float(phys.hierarchy_coefficient_observed))
    chk("T0-config: v_over_mplanck_observed / loop^10 = COEF rejouee "
        "a %.1e (chemin float64 identique a config)" % fdev,
        fdev == 0.0, "COEF = %s" % mp.nstr(COEF, 17))

    # ---------------- T0-V233 rejoue par la MACHINE V206 --------------
    j233 = json.load(open(exp("V233_clock_arbitration", "results",
                              "v233_clock_arbitration.json")))
    rd = j233["data"]["readings"]
    fifth = mp.mpf(repr(rd["fifth"]))
    g_obs = mp.mpf(repr(rd["g_obs"]))
    SIG = mp.mpf(repr(rd["obs_uncertainty"]))
    coef_pi4 = mp.mpf(repr(rd["pi4_certified"]))
    score_dev = mp.mpf(repr(j233["data"]["score_hierarchy"]
                            ["1/5"]["dev"]))
    data["sigma_coef_consignee"] = mp.nstr(SIG, 6)
    n20, cf20 = coef_float(0.2)
    data["n_star_0sur2"] = n20
    data["coef_float64_0sur2"] = mp.nstr(mp.mpf(repr(cf20)), 17)
    chk("T0-V233a: la MACHINE V206 rejoue fifth = %s a %.2e <= 1e-09 "
        "(n* = %d)" % (mp.nstr(fifth, 17),
                       abs(mp.mpf(repr(cf20)) - fifth), n20),
        abs(mp.mpf(repr(cf20)) - fifth) <= mp.mpf("1e-09"))
    dev20 = mp.mpf(repr(cf20)) - COEF
    chk("T0-V233b: controle du tribunal - dev(0,2) = |coef - COEF| = "
        "le datum V233 score_hierarchy 1/5 : |%.2e - %s| = %.2e <= "
        "1e-12" % (dev20, mp.nstr(score_dev, 17), abs(dev20 -
                                                     score_dev)),
        abs(dev20 - score_dev) <= mp.mpf("1e-12"))
    # racine de coef_float(g) - COEF par bissection (crochets V206 :
    # g_cross du rung 10 = 0,20013 ; coin inferieur 0,19999)
    lo, hi = mp.mpf("0.19999"), mp.mpf("0.20013")
    flo = coef_float(float(lo))[1]
    fhi = coef_float(float(hi))[1]
    if flo is None or fhi is None:
        # debranchement consigne au booking : elargir seulement ici
        lo, hi = mp.mpf("0.199"), mp.mpf("0.201")
        flo = coef_float(float(lo))[1]
        fhi = coef_float(float(hi))[1]
    flo = mp.mpf(repr(flo)) - COEF if flo is not None else None
    fhi = mp.mpf(repr(fhi)) - COEF if fhi is not None else None
    bracket_ok = flo is not None and fhi is not None and flo < 0 < fhi
    chk("T0-bissection: crochet [%s, %s] en signe (f(lo) = %s < 0 < "
        "f(hi) = %s)" % (mp.nstr(lo, 6), mp.nstr(hi, 6),
                         mp.nstr(flo, 10) if flo is not None else "None",
                         mp.nstr(fhi, 10) if fhi is not None else "None"),
        bracket_ok)
    g_root = None
    if bracket_ok:
        for _ in range(60):
            mid = (lo + hi) / 2
            fm = coef_float(float(mid))[1]
            if fm is None:
                break
            if mp.mpf(repr(fm)) - COEF < 0:
                lo = mid
            else:
                hi = mid
        g_root = (lo + hi) / 2
        data["g_root_bissection"] = mp.nstr(g_root, 20)
        chk("T0-V233c: racine bissee = readings.g_obs V233 : |%s - %s| "
            "= %.2e <= 1e-09" % (mp.nstr(g_root, 17), mp.nstr(g_obs, 17),
                                 abs(g_root - g_obs)),
            abs(g_root - g_obs) <= mp.mpf("1e-09"))
    else:
        chk("T0-V233c: racine non bracketee - chk avorton", False)

    # ---------------- T0-f_10 -----------------------------------------
    f10m = mp.mpf(repr(float(phys.f_10_measured)))
    F10root = abs(V206.Fn_of(float(g_root), 12)[10]) if g_root else None
    chk("T0-f_10: |F_10(g_obs)| vs physics.f_10_measured %s : ecart "
        "%.2e <= 2e-05" % (mp.nstr(f10m, 8),
                           abs(mp.mpf(repr(F10root)) - f10m)
                           if F10root is not None else mp.inf),
        F10root is not None
        and abs(mp.mpf(repr(F10root)) - f10m) <= mp.mpf("2e-05"))

    # ---------------- T0-c V466 rejoue --------------------------------
    c_rej = (mp.mpf("0.2") - g_obs) * (MP / MX) ** 2
    c466 = mp.mpf("0.92546257898452342")
    data["c_valeur_rejouee"] = mp.nstr(c_rej, 17)
    data["M_P_M_X_2"] = mp.nstr((MP / MX) ** 2, 12)
    chk("T0-c: (0,2 - g_obs)*(M_P/M_X)^2 = %s rejoue a %.2e <= 1e-12 "
        "(V466 face-value)" % (mp.nstr(c466, 17), abs(c_rej - c466)),
        abs(c_rej - c466) <= mp.mpf("1e-12"))

    # ---------------- T0-recoupement deux moteurs (skip SMOKE) --------
    # le ladder mp certifie V209 doit lire la MEME partition que la
    # machine float64 V206 a 0,2 et a g_obs (rung n* attendu 10).
    if not SMOKE and g_root is not None:
        _Nb, blocks9, dens9, _D9, cart9, planes9, _TL9 = V209.skeleton()
        tc = time.time()
        with mp.workdps(56):
            A0 = [[(mp.mpf((k * 7 + j) % 7) + 1, mp.mpf((k * 3 + j) % 5))
                   for j in range(32)] for k in range(32)]
            for _ in range(10):
                A0 = V209.cmm(A0, A0)
        cmm10 = time.time() - tc
        DPS = 50 if cmm10 <= 30.0 else 40
        log("DPS=%d (cmm10 %.1fs) SMOKE=%s" % (DPS, cmm10, SMOKE))
        out0, cross0, _ = mp_ladder_shift("pi/4+1e-8", 208, DPS, planes9,
                                          blocks9, dens9, cart9)
        chk("T0-ancre-V209: le ladder certifie nu rejoue a pi/4+1e-8 "
            "(dps %d) : first_crossing_n = %d (feuille 208), deficit "
            "%.16f vs feuille %.16f (|d| = %.2e <= 1e-9)"
            % (DPS, cross0, abs(float(out0[208]["F"])) / LOOP, DEF_CERT,
               abs(abs(float(out0[208]["F"])) / LOOP - DEF_CERT)),
            cross0 == 208
            and abs(abs(float(out0[208]["F"])) / LOOP - DEF_CERT) <= 1e-9)

        def mp_ncross(out, nmax):
            for n in range(2, nmax + 1):
                F = out.get(n, {}).get("F")
                if F is not None and 1e-12 < abs(F) < LOOP:
                    return n
            return None
        angA = "0.2"
        angB = mp.nstr(g_root, 20)
        outA, _cA, _ = mp_ladder_shift(angA, 40, DPS, planes9, blocks9,
                                       dens9, cart9)
        outB, _cB, _ = mp_ladder_shift(angB, 40, DPS, planes9, blocks9,
                                       dens9, cart9)
        nA, nB = mp_ncross(outA, 40), mp_ncross(outB, 40)
        nB6 = coef_float(float(g_root))[0]
        data["recoupement"] = {
            "n_star_mp": {"0.2": nA, "g_root": nB},
            "n_star_float64": {"0.2": n20, "g_root": nB6}}
        tgtA = (fifth / 3) ** mp.mpf("0.1")
        tgtB = (COEF / 3) ** mp.mpf("0.1")
        dA = abs(abs(outA[10]["F"]) / LOOP - tgtA)
        dB = abs(abs(outB[10]["F"]) / LOOP - tgtB)
        data["recoupement"]["def_mp"] = {"0.2": mp.nstr(
            abs(outA[10]["F"]) / LOOP, 17),
            "g_root": mp.nstr(abs(outB[10]["F"]) / LOOP, 17),
            "ecarts": [mp.nstr(dA, 6), mp.nstr(dB, 6)]}
        chk("T0-recoupement: les DEUX moteurs lisent la meme partition "
            "au rung 10 (n* mp = %s/%s vs float64 %s/%s) : def_mp(0,2) "
            "= %.16f vs (fifth/3)^0.1 (|d| = %.2e <= 1e-06) ; def_mp"
            "(g_obs) = %.16f vs (COEF/3)^0.1 (|d| = %.2e <= 1e-06)"
            % (nA, nB, n20, nB6, float(abs(outA[10]["F"]) / LOOP), dA,
               float(abs(outB[10]["F"]) / LOOP), dB),
            dA <= mp.mpf("1e-06") and dB <= mp.mpf("1e-06"))
    else:
        log("T0-recoupement deux moteurs : SKIP (SMOKE=%s ou racine "
            "absente)" % SMOKE)

    # ---------------- la pente LOCALE ---------------------------------
    h = mp.mpf("2e-6")
    cph = coef_float(float(g_root + h))[1]
    cmh = coef_float(float(g_root - h))[1]
    sp = (mp.mpf(repr(cph)) - mp.mpf(repr(cmh))) / (2 * h)
    slope_sec = (coef_pi4 - fifth) / (mp.pi / 4 - mp.mpf("0.2"))
    data["pente_locale"] = mp.nstr(sp, 12)
    data["pente_secante_V466"] = mp.nstr(slope_sec, 12)
    data["ratio_pentes"] = mp.nstr(sp / slope_sec, 10)
    log("pente locale = %s | secante V466 = %s | ratio = %s"
        % (mp.nstr(sp, 10), mp.nstr(slope_sec, 10),
           mp.nstr(sp / slope_sec, 8)))
    chk("GATES-pente: pente locale %.1f (difference centrale +-2e-06) "
        "vs secante V466 %.4f - critere consigne (>= 100) : BRANCHE %s"
        % (float(sp), float(slope_sec), "A (raide)" if sp >= 100 else
           "B (douce)"), True)

    # ---------------- le tribunal des couplages NOMMES ----------------
    x = MX / MP
    MODELES = [
        ("lapse-1 (module, g00=-1)", mp.mpf(0)),
        ("redshift patch stationnaire x^2/2", x * x / 2),
        ("redshift plein x^2", x * x),
        ("lineaire boucle LOOP*x", LOOPM * x),
        ("e-fold un pas x", x),
    ]
    data["x_MX_sur_MP"] = mp.nstr(x, 12)
    data["modeles"] = []
    surv = 0
    gris = 0
    for nom, eps in MODELES:
        gp = mp.mpf("0.2") * (1 - eps)
        n_star, cf = coef_float(float(gp))
        c_pred = mp.mpf("0.2") * eps * (MP / MX) ** 2
        if cf is None:
            dev = None
            verd = "MEURT"      # PAS-CROISE a nmax=120 = MEURT consigne
            croise = "PAS-CROISE"
        else:
            dev = abs(mp.mpf(repr(cf)) - COEF)
            verd = ("SURVIT" if dev <= SIG else
                    "GRIS" if dev <= 3 * SIG else "MEURT")
            croise = "OK"
        if verd == "SURVIT":
            surv += 1
        if verd == "GRIS":
            gris += 1
        data["modeles"].append({
            "nom": nom, "eps": mp.nstr(eps, 12),
            "g_pred": mp.nstr(gp, 17), "n_star": n_star,
            "coef": mp.nstr(mp.mpf(repr(cf)), 17) if cf is not None
            else "PAS-CROISE",
            "dev": mp.nstr(dev, 12) if dev is not None else "PAS-CROISE",
            "c_pred": mp.nstr(c_pred, 12), "verdict": verd,
            "croisement": croise})
        log("modele %-38s eps = %-12s g_pred = %s n* = %-4s dev = "
            "%-12s c_pred = %-12s -> %s"
            % (nom, mp.nstr(eps, 6), mp.nstr(gp, 17), n_star,
               mp.nstr(dev, 10) if dev is not None else "PAS-CROISE",
               mp.nstr(c_pred, 8), verd))
    chk("T0-tribunal-controle: le modele lapse-1 (eps=0) rejoue le "
        "datum V233 : dev = %s = 0,01154275473295474 -> MEURT (115 "
        "sigma)" % data["modeles"][0]["dev"],
        data["modeles"][0]["verdict"] == "MEURT")

    # ---------------- fenetre et statut -------------------------------
    eps_obs = (mp.mpf("0.2") - g_root) / mp.mpf("0.2")
    sigma_g = SIG / sp
    sigma_eps = SIG / (abs(sp) * mp.mpf("0.2"))
    sigma_c = mp.mpf("0.2") * sigma_eps * (MP / MX) ** 2
    data["eps_obs"] = mp.nstr(eps_obs, 12)
    data["sigma_g_obs_corrige"] = mp.nstr(sigma_g, 12)
    data["sigma_eps"] = mp.nstr(sigma_eps, 12)
    data["sigma_c"] = mp.nstr(sigma_c, 12)
    data["fenetre_eps_3sigma"] = [mp.nstr(eps_obs - 3 * sigma_eps, 12),
                                  mp.nstr(eps_obs + 3 * sigma_eps, 12)]
    data["fenetre_c_3sigma"] = [mp.nstr(c_rej - 3 * sigma_c, 14),
                                mp.nstr(c_rej + 3 * sigma_c, 14)]
    data["c_resolu_pm_sigma"] = "%s +- %s" % (mp.nstr(c_rej, 17),
                                              mp.nstr(sigma_c, 10))
    data["sigma_g_obs_V466_secante"] = mp.nstr(SIG / slope_sec, 12)
    if sp >= 100:
        data["branche"] = "A (raide)"
        status = ("C-PINCE-RESOLU-GRAVITE-NOMMEE-MORTE" if surv == 0
                  else "GRAVITE-NOMMEE-SURVITANTE")
    else:
        data["branche"] = "B (douce)"
        status = "GRAVITE-BORNEE-FENETRE-EP"
    data["addenda_v466_0_requis"] = sp >= 100
    chk("GATES : tribunal des 5 couplages nommes - %d SURVIT, %d GRIS ; "
        "pente locale %s (secante V466 %s) ; sigma(g_obs) = %s (vs "
        "9,42e-05 propage par la secante) ; c = %s ; fenetre c 3sigma "
        "= [%s, %s] ; fenetre eps 3sigma = [%s, %s] ; BRANCHE %s -> %s"
        % (surv, gris, mp.nstr(sp, 8), mp.nstr(slope_sec, 8),
           mp.nstr(sigma_g, 6), data["c_resolu_pm_sigma"],
           data["fenetre_c_3sigma"][0], data["fenetre_c_3sigma"][1],
           data["fenetre_eps_3sigma"][0], data["fenetre_eps_3sigma"][1],
           data["branche"], status), True)

    data["duree_s"] = round(time.time() - T0_CLOCK, 1)
    dump(status)
sys.exit(0)
