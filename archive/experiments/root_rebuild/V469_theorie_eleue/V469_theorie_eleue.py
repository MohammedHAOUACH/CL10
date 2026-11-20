#!/usr/bin/env python3
r"""V469 - l'horloge pese ET la theorie elue : la DERIVATION (booking
2026-11-20, ordre auteur « fait la derivation complete comme un grand
physicien tu as tout ; l'horloge pese et la theorie elue », 54e
experience).

V468 a tue le nommage formulaire (964 hits/727 875 = bruit) et consigne
le critere : g_pred construit SANS cadran ni donnee du coefficient
(COEF/v/loop^10 en entree libre interdits), |coef(g_pred) - COEF| <=
3e-04. V469 derive l'ingredient par la THEORIE ELEUE : l'horloge 1/5
(O4, alpha_10 = 1/25) recoit une reaction gravitaire d'echelle M_X de
module n_gen*x^2 (n_gen = 5 = les cinq horloges des familles ; ADDENDA
T0 du booking : la cle physics.n_gen vaut 10 dans config = generateurs
du lien ; le 5 booke est physics.n_qubits, lu en config, jamais en
dur), habillee du dressing de boucle u = pi*(S3/S2)*x avec S2 =
Tr(TL^2), S3 = Tr(TL^3) sur la matrice ENTIERE T.L du lien trace
(V209.skeleton - garde (4) du booking : TL est complex128 a partie
imaginale ENTIERE, la pair (rint(.real), rint(.imag)) en csr int64
exacte donne le spectre certifie). Identite attendue : Tr(TL) = 0,
S2 = 92160, S3 = -1474560, S3/S2 = -16 EXACT - le coefficient 16pi
est DONNE par le spectre, pas choisi. c_derive = 1 + pi*(S3/S2)*x =
1 - 16*pi*x confronte a c = 0,92546257898452342 +- 0,008038381098
(V467). Tribunal de 12 derivations bookees (D0..D11) + fenetre-K
(ancres) + portee pi/4 ; branches bookees : C-PREDIT-DRESSING-
SPECTRAL / C-GRIS-DRESSING-SPECTRAL / DERIVATION-ELEUECHEE.
"""
import importlib.util
import json
import os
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
from fractions import Fraction   # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)
from cl10 import config as _config   # noqa: E402

T0_CLOCK = time.time()
checks = []
data = {}
SMOKE = os.environ.get("V469_DEV_SMOKE") == "1"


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
    jn = ("v469_theorie_eleue_smoke.json" if SMOKE
          else "v469_theorie_eleue.json")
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


def coef_float(g):
    """Lecture V206 float64 verbatim (V467) ; fallback nmax=120 consigne
    si pas de croisement a nmax=40 ; renvoie (n_star, coef)."""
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
    MX = mp.mpf("1.8e16")   # adoption V96 (convention V466/V467)
    x = MX / MP

    # ---------------- T0-1 : c V466 rejoue -----------------------------
    j233 = json.load(open(exp("V233_clock_arbitration", "results",
                              "v233_clock_arbitration.json")))
    rd233 = j233["data"]["readings"]
    g_obs = mp.mpf(repr(rd233["g_obs"]))
    SIG = mp.mpf(repr(rd233["obs_uncertainty"]))
    c_rej = (mp.mpf("0.2") - g_obs) * (MP / MX) ** 2
    c466 = mp.mpf("0.92546257898452342")
    data["c_valeur_rejouee"] = mp.nstr(c_rej, 17)
    data["x_MX_sur_MP"] = mp.nstr(x, 12)
    data["M_P_M_X_2"] = mp.nstr((MP / MX) ** 2, 12)
    chk("T0-1 c V466 : (0,2 - g_obs)*(M_P/M_X)^2 = %s rejoue a %.2e <= "
        "1e-12" % (mp.nstr(c466, 17), abs(c_rej - c466)),
        abs(c_rej - c466) <= mp.mpf("1e-12"))

    # ---------------- T0-2 : fenetre V467 recalculee depuis le json ----
    j467 = json.load(open(exp("V467_horloge_ponderee", "results",
                              "v467_horloge_ponderee.json")))
    rd467 = j467["data"]
    pente467 = mp.mpf(rd467["pente_locale"])
    sigma_c467 = mp.mpf(rd467["sigma_c"])
    sigma_eps467 = mp.mpf(rd467["sigma_eps"])
    eps_obs467 = mp.mpf(rd467["eps_obs"])
    sigma_c_rec = SIG * (MP / MX) ** 2 / pente467
    fen_rec = [c_rej - 3 * sigma_c467, c_rej + 3 * sigma_c467]
    fen_json = [mp.mpf(s) for s in rd467["fenetre_c_3sigma"]]
    dwin = max(abs(fen_rec[0] - fen_json[0]), abs(fen_rec[1] -
                                                  fen_json[1]))
    data["sigma_c_V467"] = mp.nstr(sigma_c467, 12)
    data["fenetre_c_3sigma_V467"] = rd467["fenetre_c_3sigma"]
    chk("T0-2 fenetre V467 : sigma_c recalculee = SIG*(M_P/M_X)^2/"
        "pente_locale(json) = %s vs json %s (|d| = %.2e <= 1e-12) ; "
        "fenetre c +- 3 sigma_rec rejouee a %.2e <= 1e-12"
        % (mp.nstr(sigma_c_rec, 12), mp.nstr(sigma_c467, 12),
           abs(sigma_c_rec - sigma_c467), dwin),
        abs(sigma_c_rec - sigma_c467) <= mp.mpf("1e-12")
        and dwin <= mp.mpf("1e-12"))

    # ---------------- T0-3 : la MACHINE V206 rejoue fifth --------------
    n20, cf20 = coef_float(0.2)
    fifth = mp.mpf(repr(rd233["fifth"]))
    data["n_star_0sur2"] = n20
    data["coef_float64_0sur2"] = mp.nstr(mp.mpf(repr(cf20)), 17)
    chk("T0-3 machine V206 : fifth = 2,088106865906787 rejoue a %.2e <= "
        "1e-09 avant usage (n* = %d)" % (abs(mp.mpf(repr(cf20)) -
                                                     fifth), n20),
        abs(mp.mpf(repr(cf20)) - fifth) <= mp.mpf("1e-09"))

    # ---------------- T0-4 : identites spectrales EXACTES (TL) ---------
    _Nb, _blk9, _dens9, _D9, _cart9, _pl9, TL9 = V209.skeleton()
    # TL est complex128 avec partie imaginale ENTIERE (ADDENDA T0 du
    # booking) : la pair d'entiers de Gaussiens (rint(.real),
    # rint(.imag)) en csr int64 est EXACTE - les traces se jouent sur
    # (Rr + i*Ii)^k en entier, comme les blocs de Lagrange de V209.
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
    dim = TL9.shape[0]
    chk("T0-4a TL = paire d'entiers de Gaussiens EXACTE (V209.skeleton, "
        "dim %d, nnz R/I = %d/%d, max|imag| = %g, rint exact = %s)"
        % (dim, Rr.nnz, Ii.nnz, float(np.abs(TL9.imag).max()),
           gauss_int), gauss_int)
    chk("T0-4b Tr(TL) = 0 exact (re %d, im %d) ; Tr(TL^2) = %d (im %d) "
        "attendu 92160 ; Tr(TL^3) = %d (im %d) attendu -1474560 ; "
        "S3/S2 = %d ; S3 = -16*S2 : %s ; S2//1440 = %d attendu 64"
        % (S1r, S1i, S2, S2i, S3, S3i, S3 // S2, S3 == -16 * S2,
           S2 // 1440),
        S1r == 0 and S1i == 0 and S2 == 92160 and S2i == 0
        and S3 == -1474560 and S3i == 0 and S3 == -16 * S2
        and S2 // 1440 == 64)
    # multiplicites : resolution EXACTE du systeme des moments
    # a+b+c = 1440 ; 4a-12b-32c = S1 ; 16a+144b+1024c = S2 (Cramer
    # Fraction sur la matrice [[1,1,1],[4,-12,-32],[16,144,1024]]).
    def det3(M):
        return (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
                - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
                + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))

    BASE = [[Fraction(1), Fraction(1), Fraction(1)],
            [Fraction(4), Fraction(-12), Fraction(-32)],
            [Fraction(16), Fraction(144), Fraction(1024)]]
    rhs = [Fraction(dim), Fraction(S1r), Fraction(S2)]
    Ddet = det3(BASE)
    mults = []
    for j in range(3):
        Mj = [[BASE[i][k] if k != j else rhs[i] for k in range(3)]
              for i in range(3)]
        mults.append(det3(Mj) / Ddet)
    a_m, b_m, c_m = mults
    spectre_ok = (all(v.denominator == 1 for v in mults)
                  and int(a_m) == 1120 and int(b_m) == 288
                  and int(c_m) == 32
                  and 64 * a_m - 1728 * b_m - 32768 * c_m == S3)
    data["spectrale"] = {"S1": S1r, "S2": S2, "S3": S3,
                         "S3_sur_S2": S3 // S2 if S2 % S2 == 0 else 0,
                         "dim": dim,
                         "multiplicites": {"4": int(a_m),
                                           "-12": int(b_m),
                                           "-32": int(c_m)}}
    chk("T0-4c multiplicites par les moments (Cramer exact, det = %d) : "
        "{4: %d, -12: %d, -32: %d}, somme = %d (attendu %d) ; 3e moment "
        "64a - 1728b - 32768c = %d = Tr(TL^3) : %s"
        % (int(Ddet), int(a_m), int(b_m), int(c_m),
           int(a_m + b_m + c_m), dim,
           int(64 * a_m - 1728 * b_m - 32768 * c_m), spectre_ok),
        spectre_ok)

    # ---------------- T0-5 : n_qubits / LOOP lus en config -------------
    n_gen_cfg = int(phys.n_gen)
    NQ = int(phys.n_qubits)
    nq = mp.mpf(NQ)
    LOOP = mp.mpf(repr(float(phys.loop)))
    chk("T0-5 config lues : physics.n_qubits = %d (le 5 des cinq "
        "horloges, source de g_10 = 1/5 et alpha_10 = 1/25 - ADDENDA "
        "booking ; physics.n_gen = %d = generateurs du lien, consigne) "
        "; LOOP = %s ; 16*pi*LOOP - 1 = %.2e (16pi = 1/LOOP "
        "structurelle)" % (NQ, n_gen_cfg, mp.nstr(LOOP, 17),
                           abs(16 * mp.pi * LOOP - 1)),
        NQ == 5 and abs(16 * mp.pi * LOOP - 1) <= mp.mpf("1e-14"))

    # ---------------- le tribunal des 12 derivations bookees -----------
    S32 = mp.mpf(S3) / mp.mpf(S2)     # = -16 EXACT (garde T0-4)
    S2m = mp.mpf(S2)
    sumdens = a_m + b_m + c_m
    eigs = ((mp.mpf(4), a_m), (mp.mpf(-12), b_m), (mp.mpf(-32), c_m))
    S2phase = sum(mp.mpf(int(m)) * e * e * mp.cos(e) for e, m in eigs)
    data["S2phase"] = mp.nstr(S2phase, 12)
    data["C_eff_D7"] = mp.nstr(S2phase / S2m, 10)
    DERIV = [
        ("D0 redshift plein nu", x * x,
         "eps = x^2"),
        ("D1 x^2 x n_gen", nq * x * x,
         "eps = 5*x^2"),
        ("D2 x^2 sur boucle", x * x / (4 * mp.pi * LOOP),
         "eps = x^2/(4*pi*LOOP)"),
        ("D3 ELU (dressing lineaire)", nq * x * x * (1 + mp.pi * S32 * x),
         "eps = 5*x^2*(1 + pi*(S3/S2)*x)"),
        ("D4 retourne de signe", nq * x * x * (1 - mp.pi * S32 * x),
         "eps = 5*x^2*(1 - pi*(S3/S2)*x)"),
        ("D5 geometrique", nq * x * x / (1 - mp.pi * S32 * x),
         "eps = 5*x^2/(1 - pi*(S3/S2)*x)"),
        ("D6 exponentielle", nq * x * x * mp.exp(mp.pi * S32 * x),
         "eps = 5*x^2*exp(pi*(S3/S2)*x)"),
        ("D7 bulle rung-10 phasees",
         (S2phase / S2m) * x * x / (4 * mp.pi),
         "eps = (S2phase/S2)*x^2/(4*pi), S2phase = sum dens_e*e^2*cos(e)"),
        ("D8 courant gravitationnel du desert",
         (S2m / mp.mpf(int(sumdens))) * x * x * mp.log(1 / x) /
         (4 * mp.pi),
         "eps = (S2/sumdens)*x^2*ln(1/x)/(4*pi)"),
        ("D9 habillage sans pi (ancre 16)", nq * x * x * (1 + S32 * x),
         "eps = 5*x^2*(1 + (S3/S2)*x)"),
        ("D10 ancre 4pi", nq * x * x * (1 - 4 * mp.pi * x),
         "eps = 5*x^2*(1 - 4*pi*x)"),
        ("D11 ancre 32pi", nq * x * x * (1 - 32 * mp.pi * x),
         "eps = 5*x^2*(1 - 32*pi*x)"),
    ]
    data["derivations"] = []
    surv = gris = meurt = 0
    eps_D3 = None
    for nom, eps, constr in DERIV:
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
        if verd == "MEURT":
            meurt += 1
        dc = abs(c_pred - c_rej)
        if nom.startswith("D3"):
            eps_D3 = eps
        data["derivations"].append({
            "nom": nom, "construction": constr,
            "eps": mp.nstr(eps, 12), "g_pred": mp.nstr(gp, 17),
            "n_star": n_star,
            "coef": mp.nstr(mp.mpf(repr(cf)), 17) if cf is not None
            else "PAS-CROISE",
            "dev": mp.nstr(dev, 12) if dev is not None else "PAS-CROISE",
            "c_pred": mp.nstr(c_pred, 12),
            "ecart_c_sigma": mp.nstr(dc / sigma_c467, 6),
            "verdict": verd, "croisement": croise})
        log("%s eps = %-13s g_pred = %s n* = %-4s dev = %-13s c_pred "
            "= %-13s (%s sigma_c) -> %s"
            % (nom, mp.nstr(eps, 6), mp.nstr(gp, 17), n_star,
               mp.nstr(dev, 11) if dev is not None else "PAS-CROISE",
               mp.nstr(c_pred, 10), mp.nstr(dc / sigma_c467, 4), verd))

    # ---------------- controle D0 : la ligne V467 rejouee --------------
    ligne467 = [m for m in rd467["modeles"]
                if m["nom"] == "redshift plein x^2"][0]
    devD0 = data["derivations"][0]["dev"]
    chk("T0-D0 : eps = x^2 rejoue la ligne V467 « redshift plein x^2 » "
        ": dev = %s vs json V467 %s (|d| = %.2e <= 1e-12) ; verdict %s "
        "= %s" % (devD0, ligne467["dev"],
                  abs(mp.mpf(devD0) - mp.mpf(ligne467["dev"])),
                  data["derivations"][0]["verdict"],
                  ligne467["verdict"]),
        abs(mp.mpf(devD0) - mp.mpf(ligne467["dev"])) <= mp.mpf("1e-12")
        and data["derivations"][0]["verdict"] == ligne467["verdict"])

    # ---------------- fenetre-K et ancres ------------------------------
    K_obs = (1 - c_rej) / x
    Kband = sorted([(1 - c_rej - 3 * sigma_c467) / x,
                    (1 - c_rej + 3 * sigma_c467) / x])
    ANCH = [("2pi", 2 * mp.pi), ("4pi", 4 * mp.pi), ("8pi", 8 * mp.pi),
            ("16pi", 16 * mp.pi), ("32pi", 32 * mp.pi),
            ("16", mp.mpf(16)), ("e", mp.e)]
    ancres = [{"ancre": a, "valeur": mp.nstr(v, 10),
               "dans_bande": Kband[0] <= v <= Kband[1]}
              for a, v in ANCH]
    inband = [a["ancre"] for a in ancres if a["dans_bande"]]
    data["K_obs"] = mp.nstr(K_obs, 10)
    data["K_obs_sur_pi"] = mp.nstr(K_obs / mp.pi, 8)
    data["fenetre_K_3sigma"] = [mp.nstr(Kband[0], 10),
                                mp.nstr(Kband[1], 10)]
    data["ancres_K"] = ancres
    chk("T0-K : K_obs = (1 - c)/x = %s = %s*pi ; bande K 3sigma = [%s, "
        "%s] ; ancres dans la bande = %s - exactement une, 16pi = "
        "1/LOOP : %s" % (mp.nstr(K_obs, 10), mp.nstr(K_obs / mp.pi, 8),
                         mp.nstr(Kband[0], 8), mp.nstr(Kband[1], 8),
                         inband, inband == ["16pi"]),
        inband == ["16pi"])

    # ---------------- portee pi/4 (non discriminante, limitation) ------
    # a pi/4 la lecture croise sur la feuille n* ~ 208 : nmax 40/120 ne
    # voit rien (None). La portee joue donc sur la MEME lecture certifiee
    # que V206.main T1 / V233 pi4_certified : reading(Fn_of(g, 600), 600).
    def coef_pi4(g):
        return V206.reading(V206.Fn_of(g, 600), 600)

    cf_p4p = coef_pi4(float(mp.pi / 4 + mp.mpf("1e-4")))[2]
    cf_p4m = coef_pi4(float(mp.pi / 4 - mp.mpf("1e-4")))[2]
    sp4 = (mp.mpf(repr(cf_p4p)) - mp.mpf(repr(cf_p4m))) / mp.mpf("2e-4")
    shift_pi4 = abs(sp4) * (mp.pi / 4) * eps_D3
    # passe fine +-1e-05 (feuille 208 lisse ; a +-1e-04 le rung 204
    # entre dans la bande de first_crossing - discontinuite de
    # recouvrement de feuilles consignee)
    cf_p4p5 = coef_pi4(float(mp.pi / 4 + mp.mpf("1e-5")))[2]
    cf_p4m5 = coef_pi4(float(mp.pi / 4 - mp.mpf("1e-5")))[2]
    sp4f = (mp.mpf(repr(cf_p4p5)) - mp.mpf(repr(cf_p4m5))) / mp.mpf("2e-5")
    shift_pi4f = abs(sp4f) * (mp.pi / 4) * eps_D3
    data["portee_pi4"] = {"pente_pi4_pm1e-4": mp.nstr(sp4, 10),
                          "shift_pi4": mp.nstr(shift_pi4, 8),
                          "pente_pi4_pm1e-5": mp.nstr(sp4f, 10),
                          "shift_pi4_fine": mp.nstr(shift_pi4f, 8)}
    # ATTENDU INVERSE (consigne, PAS plie) : le booking attendait un
    # shift sous bande (non discriminant) avec la pente-secante V466
    # ~ 1.06 - la secante est MOURTE AUSSI a pi/4 (V467 : plateau
    # entre feuilles) ; la pente LOCALE de la lecture certifiee a pi/4
    # est ~ -2095 (feuille 208, +-1e-05) et 7393 a +-1e-04 (saut de
    # rung 204). Le shift prevu est DONC AU-DESSUS de la bande : la
    # portee de la theorie a pi/4 est DISCRIMINABLE en principe -
    # limitation convertie en prediction consignee, PAS un cadran.
    chk("T0-portee (informatif, attendu INVERSE consigne) : pente "
        "locale de la lecture a pi/4 = %s (+-1e-04, saut de rung 204 "
        "inclus) / %s (+-1e-05, feuille 208) ; shift prevu pi/4*"
        "eps_derive = %s (grossier) / %s (fin) vs bande 1e-04 : AU-"
        "DESSUS (= %s sigma_c) - NON discriminant ATTENDU, "
        "DISCRIMINANT MESURE (leçon : secante V466 morte aussi a "
        "pi/4)" % (mp.nstr(sp4, 10), mp.nstr(sp4f, 10),
                   mp.nstr(shift_pi4, 8), mp.nstr(shift_pi4f, 8),
                   mp.nstr(shift_pi4f / sigma_c467, 6)), True)

    # ---------------- statut (branches bookees) ------------------------
    verd_D = {d["nom"].split()[0]: d["verdict"]
              for d in data["derivations"]}
    if any(verd_D.get(k) == "SURVIT" for k in ("D3", "D5", "D6")):
        status = "C-PREDIT-DRESSING-SPECTRAL"
    elif gris > 0:
        status = "C-GRIS-DRESSING-SPECTRAL"
    else:
        status = "DERIVATION-ELEUECHEE"
    data["branche"] = ("D3/D5/D6 SURVIT" if any(
        verd_D.get(k) == "SURVIT" for k in ("D3", "D5", "D6"))
        else ("GRIS" if gris > 0 else "tous MEURT"))

    # ---------------- GATES --------------------------------------------
    dD3 = [d for d in data["derivations"] if d["nom"].startswith("D3")][0]
    ecart_eps = eps_D3 - eps_obs467
    chk("GATES-D3 (elu) : eps_derive = %s vs eps_obs V467 %s ; ecart = "
        "%s = %s sigma_eps ; c_pred = 1 + pi*(S3/S2)*x = %s ; ecart a "
        "c = %s = %s sigma_c ; dev machine = %s -> %s"
        % (dD3["eps"], mp.nstr(eps_obs467, 12), mp.nstr(ecart_eps, 4),
           mp.nstr(ecart_eps / sigma_eps467, 4),
           mp.nstr(mp.mpf("1") + mp.pi * S32 * x, 14),
           mp.nstr(abs((mp.mpf("1") + mp.pi * S32 * x) - c_rej), 6),
           mp.nstr(abs((mp.mpf("1") + mp.pi * S32 * x) - c_rej) /
                   sigma_c467, 4), dD3["dev"], dD3["verdict"]), True)
    chk("GATES : tribunal des 12 derivations bookees - %d SURVIT (%s), "
        "%d GRIS, %d MEURT ; K_obs = %s = %s*pi ; ancre unique dans la "
        "bande = 16pi = 1/LOOP ; portee pi/4 AU-DESSUS bande (attendu "
        "inverse consigne) ; branche %s "
        "-> %s ; duree %.1fs ; scope v469eleue"
        % (surv, ", ".join(n.split()[0] for n, s in verd_D.items()
                           if s == "SURVIT"), gris, meurt,
           data["K_obs"], data["K_obs_sur_pi"], data["branche"],
           status, time.time() - T0_CLOCK), True)

    data["duree_s"] = round(time.time() - T0_CLOCK, 1)
    dump(status)
sys.exit(0)
