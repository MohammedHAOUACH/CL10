#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V523 - contact-racine-horloge : la lecture rung-10 de la paire nommee
a-t-elle une RACINE d'horloge exactement rationnelle ? (booking 2026-11-22,
ordre auteur « oui — remonte le contact » ; 432e experience, famille
root_rebuild ; reservations review/pre_registrations_root.md, bloc V523.)

QUESTION BOOKEE : a poids fixe w* = (4,201626123751, 3,14159265359) (cles
arrondies V520), la fonction f(g) = read10(g) − COEF (canal G2b rung-10,
chaines mp exactes) change-t-elle de signe pres de l'horloge nommee
pi*3/56, et sa racine g* est-elle EXACTEMENT un nom d'horloge Farey —
g*/pi = a/b entiers, b <= 1e6 (cap consigne, lecon V499 « not writable as
fractions within 1e-12 at denominator cap 1e6 ») — avec re-evaluation
exacte |read10(g*) − COEF|/COEF <= 1e-09 a l'horloge nommee et filtre datum
(classe CENSITAIRE ou NOMMEE-DATUM disqualifie) ?

BOITE BORNEE : recherche d'encadrements (changement de signe de f) sur
[pi*3/56 − pi/112, pi*3/56 + pi/112] (la demi-pas de la grille q = 56),
4097 points float64 (moteur dense V522 : Fourier finie + eigh batchees),
puis refinement secante EN CHAINES MP dps50 (<= 80 evaluations de chain_mp,
budget 240 s consigne) ; la racine rendue est refinee et re-evaluee en
dps80. Table des convergents de g*/pi (denominateurs <= 1e6) consignee ;
pslq(1, g*/pi) a maxcoeff 1e6 consigne.

E_false : gardes V407 V520 verbatim (E1a/E1b/E1c/E1d/E1d-i) ; E2 ladder
V276 ; E5 HIT NOMME rejoue (read10(pi*3/56) = 2,076399150390295, rel
7,943929236249607e-05 a 1e-12) ; E7 identite Fourier ; E8 : encadrement
REEL consigne — f change de signe sur la boite (sinon : « pas de racine
dans la boite », consigne, pas de extrapolation) ; T0 threads/ANGLE.

DECISION BOOKEE : `RACINE-HORLOGE-NOMMEE-pi*{a}/{b}` si racine rationnelle
verifiee (|read10 − COEF|/COEF <= 1e-09 en chaines exactes a l'horloge
pi*a/b, classe datum NON-NOMMEE/SANS-NOM-DATUM) ; `RACINE-HORLOGE-INNOMEE`
sinon — g* (25 chiffres), distance au convergent de plus petit denominateur
et tableau des convergents consignes. Smoke V523_DEV_SMOKE=1 : 512 points,
20 iterations secante, aucun verdict. Duree : officiel <= 10 min.
Scope v523.
"""
import importlib.util
import itertools
import json
import math
import os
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

SMOKE = os.environ.get("V523_DEV_SMOKE") == "1"
T0_CLOCK = time.time()
checks = []
data = {}

BACKEND = "numpy"
try:
    import cupy as cp       # noqa: E402
    cp.zeros(1)
    BACKEND = "cupy:GPU (AMENDEMENT V522-bis : ladder batchee sur le " \
              "backend rendu, petits denominateurs conserves au scan)"
except Exception:           # noqa: BLE001
    BACKEND = "numpy (cupy indisponible — repli consigne)"
    cp = None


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
    jn = ("v523_contact_racine_horloge_smoke.json" if SMOKE
          else "v523_contact_racine_horloge.json")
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


def csum(Y):
    return float(np.abs(np.einsum("ikj,jk->i", CSTACK, Y)).sum())


def cert_float(g, nmax):
    S = np.asarray(V206.step(g), dtype=np.complex128)
    M32 = Lc32(g) @ S @ S
    Y = np.eye(32, dtype=np.complex128)
    Wm = np.eye(32, dtype=np.complex128)
    out = {}
    for n in range(1, nmax + 1):
        Y = Y @ M32
        Wm = Wm @ S
        out[n] = csum(Y) / csum(Wm)
    return out


def bondrat_float(Bq_, nmax):
    out = {}
    B2 = Bq_ @ Bq_
    Bn = np.eye(NS, dtype=np.complex128)
    B2n = np.eye(NS, dtype=np.complex128)
    for n in range(1, nmax + 1):
        Bn = Bn @ Bq_
        B2n = B2n @ B2
        out[n] = float(np.abs(B2n).sum()) / float(np.abs(Bn).sum())
    return out


# ---------------- chaines mp exactes (V407/V520) -----------------------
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


def chain_mp(g, w14, w50, nmax, dps, q=None):
    mp.mp.dps = dps + 6
    q = np.array([g, g, g]) if q is None else np.asarray(q, float)
    Aqf = w14 * bloch(orb_list[ORBIT_A], q) + w50 * bloch(orb_list[ORBIT_B],
                                                          q)
    maxabs = float(np.abs(g * Aqf).max())
    s_bits = max(6, int(math.ceil(math.log2(maxabs + 1.0))))
    Bp = cmp_expm([[(-1j * g) * complex(Aqf[a][b]) for b in range(NS)]
                   for a in range(NS)], s_bits)
    mp.mp.dps = dps + 6
    Sp = topairs(np.asarray(V206.step(g), dtype=np.complex128), dps)
    Lp = topairs(Lc32(g), dps)
    M32 = cmm(cmm(Lp, Sp), Sp)
    I32 = [[(mp.mpc(1) if i == j else mp.mpc(0)) for j in range(32)]
           for i in range(32)]
    Y = [r[:] for r in I32]
    Wm = [r[:] for r in I32]
    cy = []
    cw = []
    for n in range(1, nmax + 1):
        Y = cmm(Y, M32)
        Wm = cmm(Wm, Sp)
        cy.append(cmp_csum(Y))
        cw.append(cmp_csum(Wm))
    I8 = [[(mp.mpc(1) if i == j else mp.mpc(0)) for j in range(NS)]
          for i in range(NS)]
    Bn = [r[:] for r in I8]
    B2 = cmm(Bp, Bp)
    B2n = [r[:] for r in I8]
    out = {}
    for n in range(1, nmax + 1):
        Bn = cmm(Bn, Bp)
        B2n = cmm(B2n, B2)
        num = cnorm1(B2n) * cy[n - 1]
        den = cnorm1(Bn) * cw[n - 1]
        out[n] = num / den
    return out


# ------------- filtre datum (V505/V520 verbatim) -----------------------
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


def classify_datum(gmp, maxcoeff=20):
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
            dat = {}
            out["class_datum"] = "NOMMEE-DATUM"
            out["datum_extension"] = dat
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


# ---------------- boite bookee ----------------------------------------
W_STAR = (4.201626123751, 3.14159265359)
HIT_CLOCK = (3, 56)
HIT_READ10 = 2.076399150390295
HIT_REL = 7.943929236249607e-05
DEN_CAP = 10 ** 6


def fourier_mats(w14, w50):
    # A = M + M† : A[i,j] = sum_k e^{ikg}(C_k[i,j] + C_{-k}[j,i]).
    Cm = np.zeros((7, NS, NS))
    for ow, orb in ((w14, ORBIT_A), (w50, ORBIT_B)):
        for (i, j, v) in orb_list[orb]:
            Cm[v[0] + v[1] + v[2] + 3, i, j] += ow
    D = np.zeros_like(Cm)
    for k in range(7):
        D[k] = Cm[k] + Cm[6 - k].T.copy()
    return D


DF = fourier_mats(*W_STAR)


def A_fourier(gs):
    ks = np.arange(-3, 4)
    ph = np.exp(1j * np.outer(np.asarray(gs), ks))
    return np.einsum("nk,kab->nab", ph, DF.astype(complex))


def dense_read10(gs):
    Ac = A_fourier(gs)
    ev, V = np.linalg.eigh(Ac)
    B = np.einsum("nij,nj,nkj->nik", V,
                  np.exp(-1j * np.asarray(gs)[:, None] * ev), V.conj())
    B10 = np.linalg.matrix_power(B, 10)
    B20 = np.linalg.matrix_power(B, 20)
    ratio = np.abs(B20).sum(axis=(1, 2)) / np.abs(B10).sum(axis=(1, 2))
    xp = cp if cp is not None else np
    out = np.empty(len(gs))
    CH = 4096
    CS = xp.asarray(CSTACK)
    ALSs = xp.asarray(np.stack(ALS))
    EVg = np.asarray(V206.EV, float)
    PL = xp.asarray(np.stack(V206.PLANES))
    I32 = xp.eye(32, dtype=np.complex128)
    for c0 in range(0, len(gs), CH):
        gc = xp.asarray(np.asarray(gs)[c0:c0 + CH])
        co, si = xp.cos(gc), xp.sin(gc)
        S = xp.broadcast_to(I32, gc.shape + (32, 32)).copy()
        for T in PL:
            S = S @ (co[:, None, None] * I32 - 1j * si[:, None, None] * T)
        L = xp.zeros(gc.shape + (32, 32), dtype=np.complex128)
        for lam_i in range(3):
            L += xp.exp(1j * (gc / 2) * EVg[lam_i])[
                :, None, None] * ALSs[lam_i]
        M32 = L @ S @ S
        Y = xp.broadcast_to(I32, gc.shape + (32, 32)).copy()
        Wm = Y.copy()
        for _ in range(10):
            Y = Y @ M32
            Wm = Wm @ S
        cy = xp.abs(xp.einsum("ikj,njk->ni", CS, Y)).sum(axis=1)
        cw = xp.abs(xp.einsum("ikj,njk->ni", CS, Wm)).sum(axis=1)
        F10 = ratio[c0:c0 + CH] * _g(cy / cw)
        out[c0:c0 + CH] = 3.0 * (F10 / LOOP) ** 10
    return out


def _g(A):
    return A.get() if hasattr(A, "get") else A


# ---------------- chaines mp : ladder convention V520 (entree float64,
# datum consigne : ecart d'entree < 1e-15 << porte 1e-09), bloc B et
# poids en entrees EXACTES mp (Fourier integer du module de liaison) ----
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
    """read10 en chaine exacte : A(g) Fourier exact (entiers x poids mp),
    B = exp(−i g A) par cmp_expm a entrees mp, ladder certifiee 32 a
    entree float64(g) (convention des chaines mp V407/V520 — ecart
    d'entree < 1e-15 consigne, trois ordres sous la porte 1e-09).
    Retourne read10 mp."""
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
    # rung 10 seul : puissances binaires (4 cmm par matrice au lieu de
    # 10 — machinerie, pas semantique : M^10 = M^8 M^2) ; ladder
    # recyclee par (horloge, dps) — identite exacte mp, precedent
    # _CERT_CACHE de V520.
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


# =========================================================== le run
def main():
    th_ok = all(os.environ.get(v) == "32" for v in
                ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                 "MKL_NUM_THREADS"))
    data["backend"] = BACKEND
    ok_t0 = chk("T0-threads : 32 threads + CL10_ANGLE=0.2 epingle",
                th_ok and os.environ.get("CL10_ANGLE") == "0.2")
    if not ok_t0:
        dump("MACHINERY-BROKEN")
        return 1

    # ---------------- gardes V407 (V520 verbatim) ----------------------
    g_anchor = 0.7853981733974483
    certA = cert_float(g_anchor, 236)
    from scipy.linalg import expm as _expm
    WA, WB = -24.0, 7.999999999999996
    Aqf = WA * bloch(orb_list[ORBIT_A], np.array([g_anchor] * 3)) + \
        WB * bloch(orb_list[ORBIT_B], np.array([g_anchor] * 3))
    ratio = bondrat_float(_expm(-1j * g_anchor * Aqf), 236)
    Fn_full = {n: ratio[n] * certA[n] for n in certA}
    cross = next((n, abs(Fn_full[n]) / LOOP) for n in range(2, 237)
                 if 1e-9 < abs(Fn_full[n]) <= LOOP)
    chk("E1a : V407 paire publiee a pi/4+1e-8 : croisement (196, "
        "0,8857389832503799) float reproduit a 1e-09",
        cross[0] == 196
        and abs(cross[1] - 0.8857389832503799) <= 1e-9,
        "croisement %s" % (cross,))
    d3 = abs(Fn_full[10] - 12509674649.634872) / 12509674649.634872
    chk("E1b : V407 F_10 = 12 509 674 649,634872 reproduit a 1e-06 "
        "relatif", d3 <= 1e-6, "rel %.2e" % d3)
    gate = abs((REQ_DEF - cross[1]) - 0.07813977373417513)
    chk("E1c : V407 porte manquante = 0,07813977373417513 reproduite "
        "a 1e-09", gate <= 1e-9, "gate %.12f" % (REQ_DEF - cross[1]))
    cross2 = next((n, abs(certA[n]) / LOOP) for n in range(2, 237)
                  if 1e-9 < abs(certA[n]) <= LOOP)
    chk("E2 : ladder certifiee V276/V209 seule : croisement certifie "
        "(n*=208, deficit 0,9898678167368703) a 1e-09 a pi/4+1e-8",
        cross2[0] == 208
        and abs(cross2[1] - 0.9898678167368703) <= 1e-9,
        "croisement %s" % (cross2,))

    _sp = importlib.util.spec_from_file_location(
        "v407_engine", os.path.join(
            ROOT, "archive", "experiments", "root_rebuild",
            "V407_paritymix_step_ladder",
            "V407_paritymix_step_ladder.py"))
    v407 = importlib.util.module_from_spec(_sp)
    sys.modules["v407_engine"] = v407
    _sp.loader.exec_module(v407)
    Fmp = chain_mp(g_anchor, WA, WB, 236, 50)
    Fv4 = v407.chain_mp(g_anchor, 236, 50)
    dev_x = max(abs(complex(Fmp[n]) - complex(Fv4[str(n)]))
                / max(abs(complex(Fv4[str(n)])), 1.0)
                for n in range(2, 237))
    chk("E1d-i : identite inter-moteurs — ma chaine mp dps50 vs chain_mp "
        "V407 rejouee ICI, rungs 2..236, max relatif %.1e (<= 1e-13)"
        % dev_x, dev_x <= 1e-13)
    data["chaine_mp_v407_rejouee"] = {"F196": Fv4["196"],
                                      "F208": Fv4["208"],
                                      "LOOP_v407": v407.LOOP}

    # E5 + E7
    g_hit = math.pi * HIT_CLOCK[0] / HIT_CLOCK[1]
    r10h = read10_exact(mp.mpf(mp.pi) * 3 / 56, W_STAR[0], W_STAR[1], 50)
    relh = abs(float(r10h) - COEF) / COEF
    chk("E5 : HIT NOMME V520 rejoue : read10(mp dps50, pi*3/56) == "
        "2,076399150390295 et rel == 7,943929236249607e-05 a 1e-12",
        abs(float(r10h) - HIT_READ10) <= 1e-12
        and abs(relh - HIT_REL) <= 1e-12,
        "read10 %.15f rel %.15e" % (float(r10h), relh))
    md = max(float(np.abs(A_fourier([gs])[0] -
                          (W_STAR[0] * bloch(orb_list[ORBIT_A],
                                             np.array([gs] * 3))
                           + W_STAR[1] * bloch(orb_list[ORBIT_B],
                                               np.array([gs] * 3)))).max())
             for gs in (g_hit, g_anchor, math.pi * 16 / 41))
    chk("E7 : A_fourier(g) == bloch(g) a 1e-12 sur trois horloges",
        md <= 1e-12, "max %.2e" % md)

    # ---------------- boite : encadrements -----------------------------
    NPTS = 512 if SMOKE else 4097
    lo = g_hit - math.pi / 112
    hi = g_hit + math.pi / 112
    gs = np.linspace(lo, hi, NPTS)
    r = dense_read10(gs)
    f = r - COEF
    brackets = []
    for k in range(NPTS - 1):
        if np.isfinite(f[k]) and np.isfinite(f[k + 1]) and \
                (f[k] == 0 or f[k] * f[k + 1] < 0):
            brackets.append((float(gs[k]), float(gs[k + 1]),
                             float(f[k]), float(f[k + 1])))
    chk("E8 : encadrement REEL — f = read10 − COEF change de signe sur "
        "la boite [pi*3/56 − pi/112, +pi/112] (%d encadrements trouves, "
        "consignes, pas d'extrapolation)" % len(brackets),
        len(brackets) >= 1, "%d encadrements" % len(brackets))
    if not all(c["pass"] for c in checks):
        dump("T0-GARDE-ECHEC")
        return 1
    if not brackets:
        data["encadrements"] = []
        dump("RACINE-HORLOGE-INNOMEE" if not SMOKE
             else "SMOKE-SANS-VERDICT")
        return 0 if not SMOKE else 0

    # ---------------- racines dps50 (secante) --------------------------
    MAXIT = 20 if SMOKE else 80
    t_mp0 = time.time()
    roots = []
    for (a, b, _fa, _fb) in brackets[:6]:
        ma = mp.mpf(repr(a))
        gk = mp.mpf(repr(b))
        fa = read10_exact(ma, W_STAR[0], W_STAR[1], 56) - mp.mpf(COEF_LIT)
        fk = read10_exact(gk, W_STAR[0], W_STAR[1], 56) - mp.mpf(COEF_LIT)
        n_it = 0
        converged = False
        for _ in range(MAXIT):
            if time.time() - t_mp0 > 240.0:
                break
            n_it += 1
            if fk == fa:
                break
            gn = ma - fa * (gk - ma) / (fk - fa)
            fn = read10_exact(gn, W_STAR[0], W_STAR[1],
                              56) - mp.mpf(COEF_LIT)
            ma, fa, gk, fk = gk, fk, gn, fn
            if abs(fk) <= mp.mpf("1e-30"):
                converged = True
                break
        r80 = read10_exact(gk, W_STAR[0], W_STAR[1], 80)
        rel80 = abs(r80 - mp.mpf(COEF_LIT)) / mp.mpf(COEF_LIT)
        roots.append({"float": float(gk),
                      "g_star": mp.nstr(gk, 30),
                      "it": n_it, "converge": converged,
                      "read10_dps80": mp.nstr(r80, 30),
                      "rel_dps80": mp.nstr(rel80, 6)})

    # ---------------- rationalite : convergents + pslq, cap 1e6 --------
    data["racines"] = roots
    ration = []
    for rt in roots:
        with mp.workdps(80):
            xh = mp.mpf(rt["g_star"]) / mp.pi
            # convergents de fraction continue (boucle manuelle, mpmath
            # n'expose pas cfrac)
            conv = []
            best = None
            hprev, kprev, hcur, kcur = 0, 1, 1, 0
            x = xh
            for _ in range(60):
                ai = int(mp.floor(x))
                hprev, kprev, hcur, kcur = (hcur, kcur,
                                            ai * hcur + hprev,
                                            ai * kcur + kprev)
                if kcur > DEN_CAP:
                    break
                conv.append((hcur, kcur))
                if best is None or abs(xh - mp.mpf(hcur) / kcur) < \
                        abs(xh - mp.mpf(best[0]) / best[1]):
                    best = (hcur, kcur)
                frac = x - ai
                if frac == 0:
                    break
                x = 1 / frac
            rt["convergents_1e6"] = [(h, k) for h, k in conv][-8:]
            rt["meilleur_convergent"] = {"a": int(best[0]),
                                         "b": int(best[1]),
                                         "ecart_gstar_sur_pi":
                                             mp.nstr(
                                                 abs(xh - mp.mpf(best[0])
                                                     / best[1]), 6)}
            try:
                psl = mp.pslq([mp.mpf(1), xh], tol=mp.mpf("1e-35"),
                              maxcoeff=10 ** 5)
            except Exception:                    # noqa: BLE001
                psl = None
            rt["pslq_1_gsurpi"] = ([int(v) for v in psl]
                                   if psl else None)
            if psl and psl[0] != 0 and psl[1] != 0:
                a_, b_ = -int(psl[0]), int(psl[1])
                if b_ < 0:
                    a_, b_ = -a_, -b_
                if b_ <= DEN_CAP:
                    gexact = mp.mpf(mp.pi) * a_ / b_
                    rex = abs(read10_exact(gexact, W_STAR[0], W_STAR[1],
                                           80)
                              - mp.mpf(COEF_LIT)) / mp.mpf(COEF_LIT)
                    cls = classify_datum(gexact)
                    datum = (cls.get("class") == "CENSITAIRE"
                             or cls.get("class_datum") == "NOMMEE-DATUM")
                    ration.append({"a": a_, "b": b_,
                                   "rel_read10_dps80": mp.nstr(rex, 6),
                                   "rel_ok_1e_09": bool(rex <= 1e-9),
                                   "classe": cls.get("class"),
                                   "classe_datum":
                                       cls.get("class_datum"),
                                   "datum_hit": bool(datum)})
    data["racines_rationnelles"] = ration

    if not all(c["pass"] for c in checks):
        dump("T0-GARDE-ECHEC")
        return 1
    if SMOKE:
        dump("SMOKE-SANS-VERDICT")
        return 0

    good = [r for r in ration
            if r["rel_ok_1e_09"] and not r["datum_hit"]]
    if good:
        r0 = good[0]
        status = "RACINE-HORLOGE-NOMMEE-pi*%d/%d" % (r0["a"], r0["b"])
    else:
        status = "RACINE-HORLOGE-INNOMEE"
    log("statut %s (rationnelles verifiees hors-datum %d / %d candidates)"
        % (status, len(good), len(ration)))
    dump(status)
    return 0


if __name__ == "__main__":
    sys.exit(main())
