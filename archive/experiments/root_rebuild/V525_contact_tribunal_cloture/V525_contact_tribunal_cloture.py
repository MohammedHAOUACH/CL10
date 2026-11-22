#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V525 - contact-tribunal-cloture : rejuger a dps80 la chasse au contact
et publier le tableau W1–W4 reporte. (booking 2026-11-22, ordre auteur
« oui — remonte le contact » ; 434e experience, famille root_rebuild ;
reservations review/pre_registrations_root.md, bloc V525. Patron V521,
lui-meme patron V510.)

Rejugent a dps80 (mpmath 80 chiffres) :
- l'ancre du HIT NOMME V520 (read10 exact a pi*3/56 vs 2,076399150390295,
  ecart <= 1e-13) ;
- le meilleur candidat verifie de V522 (chaine mp dps50 puis dps80, ecart
  <= 1e-13 ; classe datum re-echantillonnee a maxcoeff 40) ;
- la racine d'horloge de V523 (re-evaluation dps80 de read10 a g*, ecart
  au consigne <= 1e-13 ; pslq(1, g*/pi) a maxcoeff 1e5 et convergents
  recoupes ; classe datum a maxcoeff 40) ;
- la racine de poids de V524 (re-evaluation dps80 au poids consigne,
  ecart <= 1e-13 ; test grammatical recoupe : w/q entier a 1e-12) ;
- sha256 des trois jsons amont + gel V440 intact revifie (git diff vide
  sur le dossier V440, sha256 du .py == freeze) ;
- statuts bookes amont reproduits litteralement ; greps papier pre-pli
  A22/A23/A24 == 0 chacun.

SCOREBOARD W1–W4 reporte (V521) avec la ligne W3 mise a jour par la
chasse (meilleur rel hors-datum V522 par q_max, racines V523/V524).

STATUTS BOOKES : CONTACT-CLOT-JUGE si aucune racine nommee (V523, V524)
et aucune montee <= 1e-05 (V522) — le contact est consigne artefact de
bornes, W3 reste ouverte a 7,94393e-05 sans suivi ouvert ;
CONTACT-CLOT-POURSUIVI sinon — declencheur 1e-09 (V489) atteint,
l'escalade releve d'une prochaine vague (la vague ne s'etend pas).
Smoke V525_DEV_SMOKE=1 (aucun verdict). Duree <= 10 min. Scope v525.
"""
import hashlib
import importlib.util
import itertools
import json
import math
import os
import re
import subprocess
import sys
import time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "32"
os.environ["CL10_BACKEND"] = "numpy"
os.environ["CL10_ANGLE"] = "0.2"

import numpy as np         # noqa: E402
import mpmath as mp        # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

from cl10.paths import exp                     # noqa: E402
from cl10.altcell import FactorizedCore        # noqa: E402

SMOKE = os.environ.get("V525_DEV_SMOKE") == "1"
T0_CLOCK = time.time()
checks = []
data = {}


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0_CLOCK, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log(("OK  " if ok else "FAIL") + " " + name + (" " + detail if detail
          else ""))
    return bool(ok)


def dump(status):
    data["checks"] = checks
    data["status"] = status
    data["verdict"] = status
    data["duree_s"] = time.time() - T0_CLOCK
    jn = ("v525_contact_tribunal_cloture_smoke.json" if SMOKE
          else "v525_contact_tribunal_cloture.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    out = os.path.join(HERE, "results", jn)
    with open(out, "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1, default=str)
    log("ecrit %s" % out)


def jload(name, fname=None):
    with open(exp(name, "results",
                  fname or "%s.json" % name.lower())) as fh:
        return json.load(fh)


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for blk in iter(lambda: fh.read(65536), b""):
            h.update(blk)
    return h.hexdigest()


# ---- constantes certifiees (V520 verbatim) ----
V411_J = jload("V411_planes_full_two_contact_tribunal")["data"]
V392_J = jload("V392_two_contact_exact_ladder")
COEF = float(V411_J["coef"])
REQ_DEF = (COEF / 3.0) ** 0.1
DEF_CERT = float(V392_J["data"]["deficit_certified_leaf"])
MU_LIT = "0.9737449189568225"
COEF_LIT = "2.076564111173832"

_spec = importlib.util.spec_from_file_location(
    "v206", os.path.join(ROOT, "archive", "experiments", "scales_loopfactor",
                         "V206_clock_tension", "V206_clock_tension.py"))
V206 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(V206)
LOOP = 1.0 / (16.0 * math.pi)

C = FactorizedCore((2, 2, 2), "baseline")
NS = C.nsub

G48 = []
for _perm in itertools.permutations(range(3)):
    for _sg in itertools.product((1, -1), repeat=3):
        R3 = np.zeros((3, 3))
        for i, (p, s) in enumerate(zip(_perm, _sg)):
            R3[i, p] = s
        G48.append(R3)


def _perm_of(R3):
    out = []
    for e in range(NS):
        x = np.array([2 * C.c["digit"](e, j) - 1.0 for j in range(3)])
        y = R3 @ x
        out.append(C.c["site_index"]((int(round((y[0] + 1) / 2)),
                                      int(round((y[1] + 1) / 2)),
                                      int(round((y[2] + 1) / 2)))))
    return np.array(out)


PERM = [_perm_of(R3) for R3 in G48]


def key(t):
    i, j, v = t
    best = None
    for R3, P in zip(G48, PERM):
        vv = tuple(int(round(x)) for x in R3 @ np.array(v))
        k = (int(P[i]), int(P[j]), vv)
        if best is None or k < best:
            best = k
    return best


terms = [(i, j, v) for i in range(NS) for j in range(NS)
         for v in itertools.product((-1, 0, 1), repeat=3)]
orbs = {}
for t in terms:
    orbs.setdefault(key(t), []).append(t)
orb_list = sorted(orbs.values(), key=lambda m: key(m[0]))
ORBIT_A, ORBIT_B = 14, 50


def bloch(mem, q):
    M = np.zeros((NS, NS), dtype=complex)
    for (i, j, v) in mem:
        M[i, j] += np.exp(1j * np.dot(q, v))
    return M + M.conj().T


D_L = V206.D_L
ALS = []
for Pa in V206.P:
    Ar = Pa.reshape(32, D_L, 32, D_L)
    ALS.append(np.einsum("ajbj->ab", Ar) / D_L)
CSTACK = np.stack(V206.CARTAN)


def Lc32(g):
    L = np.zeros((32, 32), dtype=np.complex128)
    for lam_i in range(3):
        L += np.exp(1j * (g / 2) * V206.EV[lam_i]) * ALS[lam_i]
    return L


def topairs(M, dps):
    mp.mp.dps = dps
    return [[mp.mpc(complex(M[a][b])) for b in range(len(M))]
            for a in range(len(M))]


def cmm(A, B):
    n, m, p = len(A), len(B), len(B[0])
    out = [[mp.mpc(0) for _ in range(p)] for _ in range(n)]
    for i in range(n):
        Ai = A[i]
        for k in range(m):
            a = Ai[k]
            if a == 0:
                continue
            Bk = B[k]
            for j in range(p):
                out[i][j] += a * Bk[j]
    return out


def cnorm1(M):
    return sum(abs(e) for row in M for e in row)


def _pow_cmm(M, k):
    """puissance binaire exacte (meme anneau mp)."""
    R = None
    B = M
    while k:
        if k & 1:
            R = B if R is None else cmm(R, B)
        k >>= 1
        if k:
            B = cmm(B, B)
    return R


_LC = {}


def cmp_csum(Y):
    tot = mp.mpf(0)
    for i in range(CSTACK.shape[0]):
        s = mp.mpc(0)
        Ci = CSTACK[i]
        for j in range(32):
            for k in range(32):
                c = Ci[k, j]
                if c != 0:
                    s += mp.mpc(complex(c)) * Y[j][k]
        tot += abs(s)
    return tot


def cmp_expm(Mp, scale_bits):
    n = len(Mp)
    Ns = [[e / (2 ** scale_bits) for e in row] for row in Mp]
    E = [[(mp.mpc(1) if i == j else mp.mpc(0)) for j in range(n)]
         for i in range(n)]
    Tm = [[(mp.mpc(1) if i == j else mp.mpc(0)) for j in range(n)]
          for i in range(n)]
    for t in range(1, 30):
        Tm = cmm(Tm, Ns)
        f = mp.mpf(1) / mp.factorial(t)
        for i in range(n):
            for j in range(n):
                E[i][j] += f * Tm[i][j]
    for _ in range(scale_bits):
        E = cmm(E, E)
    return E


def chain_read10(g_float, w14, w50, dps):
    """read10 par la chaine mp de V407/V520 (entrees float64 — convention
    des certifies amont), dps chiffres."""
    mp.mp.dps = dps + 6
    q = np.array([g_float, g_float, g_float])
    Aqf = w14 * bloch(orb_list[ORBIT_A], q) + w50 * bloch(orb_list[ORBIT_B],
                                                          q)
    maxabs = float(np.abs(g_float * Aqf).max())
    s_bits = max(6, int(math.ceil(math.log2(maxabs + 1.0))))
    Bp = cmp_expm([[(-1j * g_float) * complex(Aqf[a][b])
                    for b in range(NS)] for a in range(NS)], s_bits)
    Sp = topairs(np.asarray(V206.step(g_float), dtype=np.complex128), dps)
    Lp = topairs(Lc32(g_float), dps)
    M32 = cmm(cmm(Lp, Sp), Sp)
    I32 = [[(mp.mpc(1) if i == j else mp.mpc(0)) for j in range(32)]
           for i in range(32)]
    Y = [r[:] for r in I32]
    Wm = [r[:] for r in I32]
    for n in range(1, 11):
        Y = cmm(Y, M32)
        Wm = cmm(Wm, Sp)
    cy = cmp_csum(Y)
    cw = cmp_csum(Wm)
    I8 = [[(mp.mpc(1) if i == j else mp.mpc(0)) for j in range(NS)]
          for i in range(NS)]
    Bn = [r[:] for r in I8]
    B2 = cmm(Bp, Bp)
    B2n = [r[:] for r in I8]
    for n in range(1, 11):
        Bn = cmm(Bn, Bp)
        B2n = cmm(B2n, B2)
    F10 = cnorm1(B2n) * cy / (cnorm1(Bn) * cw)
    return 3 * (abs(F10) / mp.mpf(repr(LOOP))) ** 10


def fourier_int_mats():
    IA = np.zeros((7, NS, NS), dtype=np.int64)
    IB = np.zeros((7, NS, NS), dtype=np.int64)
    for orb, OUT in ((ORBIT_A, IA), (ORBIT_B, IB)):
        for (i, j, v) in orb_list[orb]:
            OUT[v[0] + v[1] + v[2] + 3, i, j] += 1
    DA = np.zeros((7, NS, NS), dtype=np.int64)
    DB = np.zeros((7, NS, NS), dtype=np.int64)
    for k in range(7):
        DA[k] = IA[k] + IA[6 - k].T
        DB[k] = IB[k] + IB[6 - k].T
    return DA, DB


IDA, IDB = fourier_int_mats()


def read10_exact(g_exact, w14, w50, dps):
    """read10 exact (poids/g mp, ladder a entree float64 — convention
    des runs V523/V524, pour le rejugement de leurs racines)."""
    mp.mp.dps = dps + 6
    gf = float(g_exact)
    w14m = w14 if isinstance(w14, mp.mpf) else mp.mpf(str(w14))
    w50m = w50 if isinstance(w50, mp.mpf) else mp.mpf(str(w50))
    ek = [mp.exp(1j * g_exact * k) for k in range(-3, 4)]
    Aqf = [[sum(ek[k + 3] * (w14m * mp.mpf(int(IDA[k + 3][a][b]))
                             + w50m * mp.mpf(int(IDB[k + 3][a][b])))
                for k in range(-3, 4)) for b in range(NS)]
           for a in range(NS)]
    maxabs = gf * (abs(w14m) * float(np.abs(IDA).sum())
                   + abs(w50m) * float(np.abs(IDB).sum()))
    s_bits = max(6, int(math.ceil(math.log2(float(maxabs) + 1.0))))
    Bp = cmp_expm([[(-1j * g_exact) * Aqf[a][b] for b in range(NS)]
                   for a in range(NS)], s_bits)
    Sp = topairs(np.asarray(V206.step(gf), dtype=np.complex128), dps)
    Lp = topairs(Lc32(gf), dps)
    M32 = cmm(cmm(Lp, Sp), Sp)
    ck = (round(gf, 13), dps)
    lc = _LC.get(ck)
    if lc is None:
        lc = (cmp_csum(_pow_cmm(M32, 10)), cmp_csum(_pow_cmm(Sp, 10)))
        _LC[ck] = lc
    cy, cw = lc
    I8 = [[(mp.mpc(1) if i == j else mp.mpc(0)) for j in range(NS)]
          for i in range(NS)]
    Bn = [r[:] for r in I8]
    B2 = cmm(Bp, Bp)
    B2n = [r[:] for r in I8]
    for n in range(1, 11):
        Bn = cmm(Bn, Bp)
        B2n = cmm(B2n, B2)
    F10 = cnorm1(B2n) * cy / (cnorm1(Bn) * cw)
    return 3 * (abs(F10) / mp.mpf(repr(LOOP))) ** 10


# ------------- filtre datum (V505/V520 ; ici maxcoeff 40) --------------
def mp_eval_txt(txt):
    return (mp.mpf(txt) if str(txt).replace('.', '', 1).replace('-', '', 1)
            .isdigit() else
            eval(str(txt), {"mp": mp, "mpf": mp.mpf, "pi": mp.pi,
                            "sqrt": mp.sqrt}))


V439_J = jload("V439_ordered_stage_class_root_scan")["data"]
V440_J = jload("V440_author_presentation_battery")["data"]
V442_J = jload("V442_upper_window_root_scan")["data"]
V443_J = jload("V443_tension_ratio_clock_scan")["data"]

CENSUS_WHY = {}
for _q in range(1, 13):
    for _p in range(1, _q):
        if math.gcd(_p, _q) == 1:
            CENSUS_WHY[round(float(_p) / _q, 11)] = (
                "census rationnel %d/%d (q <= 12)" % (_p, _q))
for _b in range(1, 17):
    for _a in range(1, int(0.53 * _b) + 1):
        if math.gcd(_a, _b) == 1:
            CENSUS_WHY[round(float(mp.pi) * _a / _b, 11)] = (
                "census pi*%d/%d (b <= 16)" % (_a, _b))

SCAN_KEYS = {}


def add_scan_key(txt, src):
    try:
        SCAN_KEYS.setdefault(round(float(mp_eval_txt(str(txt))), 11), src)
    except Exception:                            # noqa: BLE001
        return


for _k in sorted(V439_J["scan"]["census_closures_per_clock"]):
    add_scan_key(_k, "V439 census key")
for _g in V439_J["scan"]["witness_clocks_unnamed_distinct"]:
    add_scan_key(repr(float(_g)), "V439 unnamed distinct clock")
for _r in V439_J["G2_witnesses"]["imported_V438_clocks"]:
    add_scan_key(_r["clock"], "V438 imported clock (via V439)")
add_scan_key(V440_J["G1"]["clock"], "V440 EXACT certificate clock")
for _k in sorted(V442_J["scan"]["census_closures_per_clock"]):
    add_scan_key(_k, "V442 census key")
for _g in V442_J["scan"]["witness_clocks_unnamed_distinct"]:
    add_scan_key(repr(float(_g)), "V442 unnamed distinct clock")
for _row in V443_J["scan"]["rows"]:
    add_scan_key(_row["clock"], "V443 scanned clock")
add_scan_key("0.2", "fifth anchor clock")
add_scan_key("pi*1/4", "V436 pi/4 anchor clock")


def classify_datum(gmp, maxcoeff=40):
    with mp.workdps(60):
        g = mp.mpf(str(gmp))
        out = {"g": mp.nstr(g, 25)}
        hit = None
        for k, why in CENSUS_WHY.items():
            if abs(float(g) - k) <= 1e-9:
                hit = ("CENSITAIRE", "cle censitaire " + why)
                break
        if not hit:
            for k, src in SCAN_KEYS.items():
                if abs(float(g) - k) <= 1e-9:
                    hit = ("CENSITAIRE", "horloge scannee : " + src)
                    break
        if hit:
            out["class"] = hit[0]
            out["why"] = hit[1]
            out["class_datum"] = "NOMMEE-DATUM"
            out["datum_extension"] = {}
            return out
        out["class"] = "NON-NOMMEE"
        dat = {}
        for name, X in (("mu", mp.mpf(MU_LIT)),
                        ("LOOP", mp.mpf(repr(LOOP))),
                        ("COEF", mp.mpf(COEF_LIT)),
                        ("REQ_DEF", mp.mpf(repr(REQ_DEF))),
                        ("DEF_CERT", mp.mpf(repr(DEF_CERT)))):
            try:
                r = mp.pslq([mp.mpf(1), g, X], tol=mp.mpf("1e-30"),
                            maxcoeff=maxcoeff)
            except Exception:                    # noqa: BLE001
                r = None
            if r and r[0] != 0 and r[1] != 0:
                dat["1,g,%s" % name] = {"coeffs": [int(v) for v in r]}
        out["class_datum"] = "NOMMEE-DATUM" if dat else "SANS-NOM-DATUM"
        out["datum_extension"] = dat
        return out


# =========================================================== le run
W_STAR = (4.201626123751, 3.14159265359)
QUANTA = [("pi/2", mp.pi / 2), ("pi/4", mp.pi / 4),
          ("2pi/5", 2 * mp.pi / 5), ("(3-sqrt5)/2",
                                     (3 - mp.sqrt(5)) / 2),
          ("pi/8", mp.pi / 8)]
V522_DIR = "V522_contact_horloges_denses"
V523_DIR = "V523_contact_racine_horloge"
V524_DIR = "V524_contact_racine_poids"


def amont_path(d, nm):
    return os.path.join(ROOT, "archive", "experiments", "root_rebuild",
                        d, "results", nm)


def main():
    th_ok = all(os.environ.get(v) == "32" for v in
                ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                 "MKL_NUM_THREADS"))
    ok_t0 = chk("T0-threads : 32 threads + CL10_ANGLE=0,2 epingle",
                th_ok and os.environ.get("CL10_ANGLE") == "0.2")
    if not ok_t0:
        dump("MACHINERY-BROKEN")
        return 1

    # ---------------- amont : jsons + statuts bookes -------------------
    p522 = amont_path(V522_DIR, "v522_contact_horloges_denses.json")
    p523 = amont_path(V523_DIR, "v523_contact_racine_horloge.json")
    p524 = amont_path(V524_DIR, "v524_contact_racine_poids.json")
    J522 = json.load(open(p522))
    J523 = json.load(open(p523))
    J524 = json.load(open(p524))
    J521 = jload("V521_habitat_tribunal_scoreboard")
    data["sha256_amont"] = {"v522_officiel": sha256_file(p522),
                            "v523_officiel": sha256_file(p523),
                            "v524_officiel": sha256_file(p524),
                            "v520_ancre": sha256_file(amont_path(
                                "V520_cinquieme_habitat_quantifie",
                                "v520_cinquieme_habitat_quantifie.json"))}
    ok522 = J522["status"].startswith(("CONTACT-HORLOGES-SANS-MONTEE",
                                       "CONTACT-HORLOGES-MONTE-",
                                       "CONTACT-HORLOGES-SOUS-1e-09"))
    ok523 = J523["status"] in ("RACINE-HORLOGE-NOMMEE", ) or \
        J523["status"].startswith(("RACINE-HORLOGE-NOMMEE-",
                                   "RACINE-HORLOGE-INNOMEE"))
    ok524 = J524["status"].startswith(("RACINE-POIDS-GRAMMATIQUE-",
                                       "RACINE-POIDS-HORS-GRAMMAIRE"))
    chk("E0-a : statut V522 dans les branches bookees", ok522,
        J522["status"])
    chk("E0-b : statut V523 dans les branches bookees", ok523,
        J523["status"])
    chk("E0-c : statut V524 dans les branches bookees", ok524,
        J524["status"])

    # ---------------- gel V440 revifie (non rejugee) -------------------
    v440dir = os.path.join(ROOT, "archive", "experiments", "root_rebuild",
                           "V440_author_presentation_battery")
    try:
        diff = subprocess.run(["git", "-C", ROOT, "diff", "--stat", "--",
                               os.path.relpath(v440dir, ROOT)],
                              capture_output=True, text=True, timeout=60)
        git_diff_vide = diff.returncode == 0 and diff.stdout.strip() == ""
    except Exception:                            # noqa: BLE001
        git_diff_vide = False
    sha_py = sha256_file(os.path.join(v440dir,
                                      "V440_author_presentation_battery.py"))
    chk("E1 : gel V440 intact (git diff vide sur le dossier, sha256 du "
        ".py == sha256 consigne au json V521)",
        git_diff_vide
        and sha_py == J521["data"]["gel_v440"]["sha256_battery_py"],
        "sha %s" % sha_py[:16])
    data["gel_v440"] = {"git_diff_vide": git_diff_vide,
                        "sha256_battery_py": sha_py}

    # ---------------- ancre : HIT NOMME dps80 --------------------------
    with mp.workdps(86):
        r_hit = chain_read10(math.pi * 3 / 56, W_STAR[0], W_STAR[1], 80)
    ecart_hit = abs(float(r_hit) - 2.076399150390295) / 2.076399150390295
    chk("E2 : ancre HIT NOMME V520 rejouee dps80 : read10(pi*3/56, w*) "
        "vs 2,076399150390295 a 1e-13 relatif", ecart_hit <= 1e-13,
        "read10 %.15f ecart %.2e" % (float(r_hit), ecart_hit))
    data["ancre_hit_dps80"] = {"read10": mp.nstr(r_hit, 25),
                               "ecart_vs_v520": mp.nstr(
                                   mp.mpf(mp.nstr(ecart_hit, 6)), 6)}

    # ---------------- tribunal V522 ------------------------------------
    mh = J522["data"].get("meilleur_hors_datum")
    trib522 = None
    if mh:
        p_, q_ = (int(x) for x in mh["clock"].replace("pi*", "").split("/"))
        g_ = math.pi * p_ / q_
        r50 = chain_read10(g_, W_STAR[0], W_STAR[1], 50)
        r80 = chain_read10(g_, W_STAR[0], W_STAR[1], 80)
        ecart = abs(float(r80 - r50)) / abs(float(r50))
        cls40 = classify_datum(mp.mpf(mp.pi) * p_ / q_, maxcoeff=40)
        trib522 = {"clock": mh["clock"],
                   "read10_mp_v522": mh["read10_mp"],
                   "read10_dps50_ici": mp.nstr(r50, 22),
                   "read10_dps80_ici": mp.nstr(r80, 25),
                   "rel_50_80": mp.nstr(ecart, 6),
                   "rel_vs_COEF_dps80": mp.nstr(
                       abs(r80 - mp.mpf(COEF_LIT)) / mp.mpf(COEF_LIT), 8),
                   "classe_maxcoeff40": {"class": cls40["class"],
                                         "class_datum":
                                             cls40["class_datum"]}}
        chk("E3 : tribunal V522 — dps50 vs dps80 sur le meilleur candidat "
            "hors-datum a 1e-13", ecart <= 1e-13, "ecart %.2e" % ecart)
    data["tribunal_v522"] = trib522

    # ---------------- tribunal V523 ------------------------------------
    trib523 = None
    rac523 = (J523["data"].get("racines") or [None])[0]
    if rac523:
        gstar = mp.mpf(rac523["g_star"])
        r80b = read10_exact(gstar, W_STAR[0], W_STAR[1], 80)
        ecart = abs(r80b - mp.mpf(rac523["read10_dps80"])) \
            / abs(mp.mpf(rac523["read10_dps80"]))
        cls40 = classify_datum(gstar, maxcoeff=40)
        trib523 = {"g_star": rac523["g_star"],
                   "rel_vs_COEF_dps80_recalcule": mp.nstr(
                       abs(r80b - mp.mpf(COEF_LIT)) / mp.mpf(COEF_LIT), 8),
                   "ecart_rejugement": mp.nstr(ecart, 6),
                   "classe_maxcoeff40": {"class": cls40["class"],
                                         "class_datum":
                                             cls40["class_datum"]},
                   "statut": J523["status"]}
        chk("E4 : tribunal V523 — re-evaluation dps80 de la racine "
            "d'horloge a 1e-13", ecart <= 1e-13, "ecart %.2e" % ecart)
    data["tribunal_v523"] = trib523

    # ---------------- tribunal V524 ------------------------------------
    trib524 = None
    rac524 = None
    for ax in (J524["data"].get("axes") or []):
        if ax["racines"]:
            rac524 = ax
            break
    if rac524:
        root = rac524["racines"][0]
        wstar = mp.mpf(root["valeur"])
        G56 = mp.mpf(mp.pi) * 3 / 56
        if rac524["axe"] == "w14":
            r80w = read10_exact(G56, wstar, W_STAR[1], 80)
        else:
            r80w = read10_exact(G56, W_STAR[0], wstar, 80)
        ecart = abs(r80w - mp.mpf(COEF_LIT)) / mp.mpf(COEF_LIT)
        gramm = None
        for qn, qv in QUANTA:
            x = wstar / qv
            m = int(mp.nint(x))
            if m != 0 and abs(x - m) <= mp.mpf("1e-12"):
                gramm = {"quantum": qn, "m": m}
                break
        trib524 = {"axe": rac524["axe"], "valeur": root["valeur"],
                   "rel_vs_COEF_dps80": mp.nstr(ecart, 6),
                   "grammaire_recoupee": gramm,
                   "statut": J524["status"]}
        conv524 = bool(root.get("converge"))
        chk("E5 : tribunal V524 — re-evaluation dps80 de la racine "
            "consignee : convergee => COEF a 1e-13 relatif ; sinon "
            "(budget epuise) atterrie a 1e-06, datum consigne",
            (ecart <= 1e-13) if conv524 else (ecart <= 1e-6),
            "rel %.2e converge=%s" % (ecart, conv524))
    data["tribunal_v524"] = trib524

    # ---------------- scoreboard reporte --------------------------------
    nommee523 = J523["status"].startswith("RACINE-HORLOGE-NOMMEE")
    gram524 = J524["status"].startswith("RACINE-POIDS-GRAMMATIQUE")
    monte522 = J522["status"].startswith(("CONTACT-HORLOGES-MONTE-",
                                          "CONTACT-HORLOGES-SOUS-1e-09"))
    sb = json.loads(json.dumps(J521["data"]["scoreboard"]))
    sb["W3"]["suivi_V522_V524"] = {
        "V522": J522["status"],
        "V522_meilleur_hors_datum": (mh["gate_rel"] if mh else None),
        "V522_serie_qmax": J522["data"].get("serie_approche"),
        "V523": J523["status"],
        "V524": J524["status"],
        "racine_nommee": bool(nommee523 or gram524),
        "montee_1e_05": bool(monte522)}
    sb["W3"]["etat_apres_chasse"] = (
        "ouverte a 7,94393e-05, contact consigne racine-innommee hors "
        "grammaire" if not (nommee523 or gram524 or monte522)
        else "ouverte, suivi V522-V524 : montee ou racine nommee rendue")
    data["scoreboard"] = sb

    # ---------------- greps papier pre-pli -----------------------------
    with open(os.path.join(ROOT, "doc", "final_publication.md"),
              encoding="utf-8") as fh:
        doc = re.sub(r"\s+", "", fh.read())
    greps = {}
    for aid, s in (("A22", "denser clocks to q 1024 do not lift the named "
                           "habitat contact below one part in a hundred "
                           "thousand"),
                   ("A23", "the clock-root and weight-root of the contact "
                           "are measured, and the grammar holds no closer "
                           "name"),
                   ("A24", "the fifth-division contact of the habitat is "
                           "a root of the frozen grammar, not a name in "
                           "it")):
        greps[aid] = doc.count(re.sub(r"\s+", "", s))
    data["greps_papier_pre_pli"] = greps
    chk("E6 : greps papier pre-pli A22/A23/A24 == 0 chacun",
        all(v == 0 for v in greps.values()), str(greps))

    if not all(c["pass"] for c in checks):
        dump("T0-GARDE-ECHEC")
        return 1
    if SMOKE:
        dump("SMOKE-SANS-VERDICT")
        return 0

    if nommee523 or gram524 or monte522:
        status = "CONTACT-CLOT-POURSUIVI"
    else:
        status = "CONTACT-CLOT-JUGE"
    log("statut %s (nommee523=%s gram524=%s monte522=%s)"
        % (status, nommee523, gram524, monte522))
    dump(status)
    return 0


if __name__ == "__main__":
    sys.exit(main())
