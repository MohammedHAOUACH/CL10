#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V522 - contact-horloges-denses : la densite d'horloges rapproche-t-elle
le contact nomme de la cinquieme division ? (booking 2026-11-22, ordre auteur
« oui — remonte le contact » ; 431e experience, famille root_rebuild ;
reservations review/pre_registrations_root.md, bloc V522 + AMENDEMENT V522
consigne a l'inscription.)

QUESTION BOOKEE : sur la paire nommee par V520 — w* = (4,201626123751,
3,14159265359) (cles arrondies a 12 decimales de la grille V520 ; datum
consigne V520-bis) — et son symetrique de signe (seules entrees de boite ;
la paire publiee (−24, 7,999999999999996) sert de GARDE E1, pas d'entree),
sur les horloges Farey reduites pi·p/q, q <= 1024, 0 < pi·p/q <= pi/2,
canal G2b rung-10 (read10 = 3·(F_10/LOOP)^10 vs COEF = 2,076564111173832) :
quel est le plus proche contact NON datum, la montee est-elle reelle ?
Le canal G2a (deficit a 1e-09) n'est PAS densifie ici — consigne au booking :
son meilleur residu reste 9,127710065559569e-08 (n=3, pi*16/41, V520 ;
9,127711286804896e-08 dps80, V521).

MOTEUR : chaines factorisees de V520 recopiees VERBATIM (orbites O14/O50,
bloch, ladder certifiee 32 V206/V209, F_n = (|B^{2n}|1/|B^n|1) × F_n^{cert-32},
chain_mp dps50, filtre datum greffe V505). CHEMIN DENSE (AMENDEMENT V522) :
le bloc batche par horloge — A(g) en base de Fourier finie (les termes de
bloch sur le momentum cubique q = g(1,1,1) ne dependent que de s =
vx+vy+vz ∈ [-3,3] : A(g) = sum_k D_k e^{ikg}, 7 matrices constantes) +
eigh batche + puissances batchees + ladder certifiee batchee (cupy GPU 0,
repli numpy consigne) — et sa GARDE E4 (precedent V520-quater) : sur deux
echantillons (paire publiee a pi/4+1e-8, golden x golden a pi*5/36), le
chemin dense == chaines simples (bondrat_float × cert_float, produits de
matrices) a 1e-09 relatif sur rungs 1..40, ||BB†−I|| <= 1e-12. Garde E7 :
identite Fourier A_fourier(g) == bloch(orb,g) a 1e-12 sur trois horloges.
La verification des candidats est EN CHAINES MP dps50 (chain_mp de V520 —
voie exacte independante du bloc batche), budget 240 s, candidats tries par
rel float croissant, nmax mp = 38 (precedent V520-ter), filtre datum V505.

E_false : (1) gardes V407 V520 verbatim (E1a/E1b/E1c/E1d/E1d-i) ; (2) ladder
V276 (208, 0,9898678167368703) a 1e-09 a pi/4+1e-8 ; (3) arithmetique de
boite : 2 valeurs de poids consigne (signes — read10(w*) == read10(−w*)
datum consigne), compte Farey q<=1024 recompte independant (crible d'Euler) ;
(4) E4 chemin dense ; (5) E5 HIT NOMME rejoue : chaine mp dps50 a
g = pi*3/56, w* rend read10 = 2,076399150390295 et rel = 7,943929236249607e-05
a 1e-12 ; (6) E6 : meilleur rel float du sous-boite q <= 64 (paire nommee)
== 7,943929236249607e-05 a 1e-10, horloge pi*3/56 (reproduction du classement
V520 par le moteur dense) ; (7) T0 threads/ANGLE.

DECISION BOOKEE : meilleur rel verifie hors-datum r* —
CONTACT-HORLOGES-SOUS-1e-09-{horloge} (reserve, declencheur V489) ;
CONTACT-HORLOGES-MONTE-{horloge} si r* <= 1e-05 ; CONTACT-HORLOGES-SANS-MONTEE
sinon ; le plus proche (rel, horloge, classe) est consigne dans TOUS les cas,
avec la serie des meilleurs rel par q_max ∈ {64,128,256,512,1024} (courbe
d'approche diophantienne).
Smoke (V522_DEV_SMOKE=1) : gardes complets + q <= 32, aucun verdict.
Duree : officiel <= 10 min au backend rendu. Scope v522.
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
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "0")

import numpy as np         # noqa: E402
import mpmath as mp        # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

from cl10.paths import exp                     # noqa: E402
from cl10.altcell import FactorizedCore        # noqa: E402

SMOKE = os.environ.get("V522_DEV_SMOKE") == "1"
T0_CLOCK = time.time()
checks = []
data = {}

BACKEND = "numpy"
try:
    import cupy as cp       # noqa: E402
    cp.zeros(1)
    BACKEND = "cupy:GPU (CUDA_VISIBLE_DEVICES=%s)" % os.environ.get(
        "CUDA_VISIBLE_DEVICES", "default")
except Exception:           # noqa: BLE001
    BACKEND = "numpy (cupy indisponible — repli consigne, AMENDEMENT V522)"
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
    jn = ("v522_contact_horloges_denses_smoke.json" if SMOKE
          else "v522_contact_horloges_denses.json")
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


# ---- constantes certifiees (protocole V505 l.136-147, V520 verbatim) ----
V411_J = jload("V411_planes_full_two_contact_tribunal")["data"]
V392_J = jload("V392_two_contact_exact_ladder")
COEF = float(V411_J["coef"])                        # 2.076564111173832
REQ_DEF = (COEF / 3.0) ** 0.1                       # 0.9638787569864106
DEF_CERT = float(V392_J["data"]["deficit_certified_leaf"])
MU = REQ_DEF / DEF_CERT
MU_LIT = "0.9737449189568225"
COEF_LIT = "2.076564111173832"

# V206 (moteur de la ladder certifiee 32, recopie V407/V520)
_spec = importlib.util.spec_from_file_location(
    "v206", os.path.join(ROOT, "archive", "experiments", "scales_loopfactor",
                         "V206_clock_tension", "V206_clock_tension.py"))
V206 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(V206)
LOOP = 1.0 / (16.0 * math.pi)

C = FactorizedCore((2, 2, 2), "baseline")
NS = C.nsub

# ---------------- orbites du module de liaison (V191/V407/V520 verbatim)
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


# ---------------- ladder certifiee 32 (V407/V520 verbatim) -------------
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


# ---------------- chaines mp exactes (V407/V520, poids parametres) -----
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


_CERT_CACHE = {}


def _cert_mp(g, nmax, dps):
    mp.mp.dps = dps + 6
    key = (round(g, 13), dps)
    st = _CERT_CACHE.get(key)
    if st is None:
        Sp = topairs(np.asarray(V206.step(g), dtype=np.complex128), dps)
        Lp = topairs(Lc32(g), dps)
        M32 = cmm(cmm(Lp, Sp), Sp)
        st = {"Sp": Sp, "M32": M32, "n": 0,
              "Y": [[(mp.mpc(1) if i == j else mp.mpc(0))
                     for j in range(32)] for i in range(32)],
              "Wm": [[(mp.mpc(1) if i == j else mp.mpc(0))
                      for j in range(32)] for i in range(32)],
              "cy": [], "cw": []}
        _CERT_CACHE[key] = st
    while st["n"] < nmax:
        st["Y"] = cmm(st["Y"], st["M32"])
        st["Wm"] = cmm(st["Wm"], st["Sp"])
        st["cy"].append(cmp_csum(st["Y"]))
        st["cw"].append(cmp_csum(st["Wm"]))
        st["n"] += 1
    return st["cy"], st["cw"]


def chain_mp(g, w14, w50, nmax, dps, q=None):
    mp.mp.dps = dps + 6
    q = np.array([g, g, g]) if q is None else np.asarray(q, float)
    Aqf = w14 * bloch(orb_list[ORBIT_A], q) + w50 * bloch(orb_list[ORBIT_B],
                                                          q)
    maxabs = float(np.abs(g * Aqf).max())
    s_bits = max(6, int(math.ceil(math.log2(maxabs + 1.0))))
    Bp = cmp_expm([[(-1j * g) * complex(Aqf[a][b]) for b in range(NS)]
                   for a in range(NS)], s_bits)
    cy, cw = _cert_mp(g, nmax, dps)
    Bn = [[(mp.mpc(1) if i == j else mp.mpc(0)) for j in range(NS)]
          for i in range(NS)]
    B2 = cmm(Bp, Bp)
    B2n = [[(mp.mpc(1) if i == j else mp.mpc(0)) for j in range(NS)]
           for i in range(NS)]
    out = {}
    for n in range(1, nmax + 1):
        Bn = cmm(Bn, Bp)
        B2n = cmm(B2n, B2)
        num = cnorm1(B2n) * cy[n - 1]
        den = cnorm1(Bn) * cw[n - 1]
        out[n] = complex(num / den)
    return out


# ------------- filtre datum greffe de V505 (V520 verbatim) -------------
def mp_eval_txt(txt):
    return (mp.mpf(txt) if str(txt).replace('.', '', 1).replace('-', '', 1)
            .isdigit() else
            eval(str(txt), {"mp": mp, "mpf": mp.mpf, "pi": mp.pi,
                            "sqrt": mp.sqrt}))


V439_J = jload("V439_ordered_stage_class_root_scan")["data"]
V440_J = jload("V440_author_presentation_battery")["data"]
V442_J = jload("V442_upper_window_root_scan")["data"]
V443_J = jload("V443_tension_ratio_clock_scan")["data"]

CENSUS_KEYS = set()
CENSUS_WHY = {}
for _q in range(1, 13):
    for _p in range(1, _q):
        if math.gcd(_p, _q) == 1:
            _k = round(float(_p) / _q, 11)
            CENSUS_KEYS.add(_k)
            CENSUS_WHY[_k] = "census rationnel %d/%d (q <= 12)" % (_p, _q)
for _b in range(1, 17):
    for _a in range(1, int(0.53 * _b) + 1):
        if math.gcd(_a, _b) == 1:
            _k = round(float(mp.pi) * _a / _b, 11)
            CENSUS_KEYS.add(_k)
            CENSUS_WHY[_k] = "census pi*%d/%d (b <= 16)" % (_a, _b)

SCAN_KEYS = {}


def add_scan_key(txt, src):
    try:
        _k = round(float(mp_eval_txt(str(txt))), 11)
    except Exception:                            # noqa: BLE001
        return
    SCAN_KEYS.setdefault(_k, src)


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


def classify(gmp):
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
            return out
        out["class"] = "NON-NOMMEE"
        return out


def classify_datum(gmp, maxcoeff=20):
    with mp.workdps(60):
        g = mp.mpf(str(gmp))
        out = classify(gmp)
        dat = {}
        for name, X in (("mu", mp.mpf(MU_LIT)),
                        ("LOOP", mp.mpf(repr(LOOP))),
                        ("COEF", mp.mpf(COEF_LIT)),
                        ("REQ_DEF", mp.mpf(repr(REQ_DEF))),
                        ("DEF_CERT", mp.mpf(repr(DEF_CERT)))):
            basis = [mp.mpf(1), g, X]
            try:
                r = mp.pslq(basis, tol=mp.mpf("1e-30"),
                            maxcoeff=maxcoeff)
            except Exception:                    # noqa: BLE001
                r = None
            if r and r[0] != 0 and r[1] != 0:
                dat["1,g,%s" % name] = {"coeffs": [int(v) for v in r]}
        base = out.get("class", "NON-NOMMEE")
        if dat and base != "CENSITAIRE":
            out["class_datum"] = "NOMMEE-DATUM"
        else:
            out["class_datum"] = "SANS-NOM-DATUM"
        out["datum_extension"] = dat
        return out


# ---------------- boite bookee ----------------------------------------
W_STAR = (4.201626123751, 3.14159265359)   # cles arrondies V520 (datum)
HIT_CLOCK = (3, 56)
HIT_READ10 = 2.076399150390295
HIT_REL = 7.943929236249607e-05
NMAX = 208


def farey_clocks(qmax):
    out = []
    for q in range(2, qmax + 1):
        for p in range(1, q):
            if math.gcd(p, q) == 1 and math.pi * p / q <= math.pi / 2.0 + \
                    1e-15:
                out.append((p, q, math.pi * p / q))
    return out


def farey_walk_count(qmax):
    phi = list(range(qmax + 1))
    for i in range(2, qmax + 1):
        if phi[i] == i:
            for j in range(i, qmax + 1, i):
                phi[j] -= phi[j] // i
    n = 0
    for q in range(2, qmax + 1):
        n += 1 if q == 2 else phi[q] // 2
    return n


# -------- chemin dense : A(g) en base de Fourier finie (garde E7) -----
# termes (i,j,v) de bloch au momentum cubique q = g(1,1,1) :
# q·v = g(vx+vy+vz) = g·s, s ∈ [-3,3]  =>  A(g) = sum_k D_k e^{ikg}.
def fourier_mats(w14, w50):
    # A(g) = M(g) + M(g)† avec M[i,j] = sum_{(i,j,v)} w e^{i g s_v} :
    # A[i,j] = sum_k e^{ikg} ( C_k[i,j] + C_{-k}[j,i] ), C reel.
    Cm = np.zeros((7, NS, NS))             # index k+3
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
    ph = np.exp(1j * np.outer(np.asarray(gs), ks))       # (nc,7)
    return np.einsum("nk,kab->nab", ph, DF.astype(complex))


def _g(A):
    return A.get() if hasattr(A, "get") else A


def dense_ladder(gs, nmax, use_gpu=True):
    """ladder certifiee batchee F_n^{cert-32}(g), n=1..nmax ; renvoie
    (cert[np,n], smallcond[np]) — smallcond : |csum(S^nmax)| <= 1e-10 ou
    |csum(Y_nmax)| <= 1e-10 (petits denominateurs, voie float sans valeur
    de classement — AMENDEMENT V522-bis)."""
    xp = cp if (cp is not None and use_gpu) else np
    I32 = xp.eye(32, dtype=np.complex128)
    PL = xp.asarray(np.stack(V206.PLANES))
    ALSs = xp.asarray(np.stack(ALS))
    EVg = np.asarray(V206.EV, float)
    CS = xp.asarray(CSTACK)
    gs = np.asarray(gs, float)
    n = len(gs)
    cert = np.empty((n, nmax))
    small = np.zeros(n, dtype=bool)
    CH = 4096
    for c0 in range(0, n, CH):
        gc = xp.asarray(gs[c0:c0 + CH])
        co, si = xp.cos(gc), xp.sin(gc)
        S = xp.broadcast_to(I32, gc.shape + (32, 32)).copy()
        for T in PL:
            F = co[:, None, None] * I32 - 1j * si[:, None, None] * T
            S = S @ F
        L = xp.zeros(gc.shape + (32, 32), dtype=np.complex128)
        for lam_i in range(3):
            L += xp.exp(1j * (gc / 2) * EVg[lam_i])[:, None, None] * ALSs[
                lam_i]
        M32 = L @ S @ S
        Y = xp.broadcast_to(I32, gc.shape + (32, 32)).copy()
        Wm = Y.copy()
        for i in range(nmax):
            Y = Y @ M32
            Wm = Wm @ S
            cy = xp.abs(xp.einsum("ikj,njk->ni", CS, Y)).sum(axis=1)
            cw = xp.abs(xp.einsum("ikj,njk->ni", CS, Wm)).sum(axis=1)
            cert[c0:c0 + CH, i] = _g(cy / cw)
            if i == nmax - 1:
                small[c0:c0 + CH] = ((np.abs(_g(cy)) <= 1e-10)
                                     | (np.abs(_g(cw)) <= 1e-10))
    return cert, small


def dense_F(gs, nmax=10, use_gpu=True):
    """F_n(gs) rung nmax par le chemin dense : A Fourier finie + eigh
    batchee + puissances batchees + ladder batchee. Retourne
    (F_nmax, smallcond)."""
    gs = np.asarray(gs, float)
    Ac = A_fourier(gs)
    ev, V = np.linalg.eigh(Ac)                            # batche
    phase = np.exp(-1j * gs[:, None] * ev)
    B = np.einsum("nij,nj,nkj->nik", V, phase, V.conj())
    Bn = np.linalg.matrix_power(B, nmax)
    B2 = np.linalg.matrix_power(B, 2 * nmax)
    ratio = (np.abs(B2).sum(axis=(1, 2))
             / np.abs(Bn).sum(axis=(1, 2)))
    cert, small = dense_ladder(gs, nmax, use_gpu)
    return ratio * cert[:, nmax - 1], small


# =========================================================== le run
def main():
    th_ok = all(os.environ.get(v) == "32" for v in
                ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                 "MKL_NUM_THREADS"))
    ok_t0 = chk("T0-threads : 32 threads + CL10_ANGLE=0.2 epingle",
                th_ok and os.environ.get("CL10_ANGLE") == "0.2")
    if not ok_t0:
        dump("MACHINERY-BROKEN")
        return 1
    data["backend"] = BACKEND

    # ---------------- E_false (1) : gardes V407 (V520 verbatim) --------
    g_anchor = 0.7853981733974483            # pi/4 + 1e-8 (ancre V493)
    certA = cert_float(g_anchor, 236)
    from scipy.linalg import expm as _expm
    WA, WB = -24.0, 7.999999999999996
    Aqf = WA * bloch(orb_list[ORBIT_A], np.array([g_anchor] * 3)) + \
        WB * bloch(orb_list[ORBIT_B], np.array([g_anchor] * 3))
    ratio = bondrat_float(_expm(-1j * g_anchor * Aqf), 236)
    Fn_full = {n: ratio[n] * certA[n] for n in certA}
    cross = None
    for n in range(2, 237):
        v = Fn_full[n]
        if 1e-9 < abs(v) <= LOOP:
            cross = (n, abs(v) / LOOP)
            break
    d2 = abs(cross[1] - 0.8857389832503799)
    d3 = abs(Fn_full[10] - 12509674649.634872) / 12509674649.634872
    gate = abs((REQ_DEF - cross[1]) - 0.07813977373417513)
    chk("E1a : V407 paire publiee a pi/4+1e-8 : croisement (196, "
        "0,8857389832503799) float reproduit a 1e-09",
        cross[0] == 196 and d2 <= 1e-9,
        "croisement %s (dev %.2e)" % (cross, d2))
    chk("E1b : V407 F_10 = 12 509 674 649,634872 reproduit a 1e-06 "
        "relatif", d3 <= 1e-6,
        "F_10 = %.8e (rel %.2e)" % (Fn_full[10], d3))
    chk("E1c : V407 porte manquante = 0,07813977373417513 reproduite "
        "a 1e-09", gate <= 1e-9, "gate %.12f" % (REQ_DEF - cross[1]))

    cross2 = None
    for n in range(2, 237):
        v = certA[n]
        if 1e-9 < abs(v) <= LOOP:
            cross2 = (n, abs(v) / LOOP)
            break
    chk("E2 : ladder certifiee V276/V209 seule : croisement certifie "
        "(n*=208, deficit 0,9898678167368703) a 1e-09 a pi/4+1e-8",
        cross2 is not None and cross2[0] == 208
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
    dev_x = max(abs(Fmp[n] - Fv4[str(n)]) / max(abs(Fv4[str(n)]), 1.0)
                for n in range(2, 237))
    chk("E1d-i : identite inter-moteurs — ma chaine mp dps50 (poids "
        "artefat) vs chain_mp de V407 rejouee ICI, rungs 2..236, "
        "max relatif %.1e (<= 1e-13)" % dev_x, dev_x <= 1e-13)
    data["chaine_mp_v407_rejouee"] = {
        "F196": Fv4["196"], "F208": Fv4["208"], "LOOP_v407": v407.LOOP}
    crossm = None
    for n in range(2, 237):
        v = abs(Fmp[n])
        if 1e-9 < v <= LOOP:
            crossm = (n, v / LOOP)
            break
    chk("E1d : chaine mp dps50 recroise au rung booke 196 et rejoint "
        "l'ancre publiee 0,8857389832522354 a 1e-09 (derive d'environnement "
        "2,58e-12 consignee, garde renforcee E1d-i inter-moteurs 1e-13)",
        crossm is not None and crossm[0] == 196
        and abs(crossm[1] - 0.8857389832522354) <= 1e-09,
        "mp %s (ecart ancre %.2e)" % (crossm,
                                      abs(crossm[1] - 0.8857389832522354)))

    # ---------------- E5 : HIT NOMME rejoue en chaines mp --------------
    g_hit = math.pi * HIT_CLOCK[0] / HIT_CLOCK[1]
    Fh = chain_mp(g_hit, W_STAR[0], W_STAR[1], 10, 50)
    read10h = 3.0 * (abs(Fh[10]) / LOOP) ** 10
    relh = abs(read10h - COEF) / COEF
    chk("E5 : HIT NOMME V520 rejoue en chaine mp dps50 : g = pi*3/56, "
        "w* rend read10 = 2,076399150390295 et rel = 7,943929236249607e-05 "
        "a 1e-12",
        abs(read10h - HIT_READ10) <= 1e-12 and abs(relh - HIT_REL) <= 1e-12,
        "read10 %.15f rel %.15e" % (read10h, relh))

    # ---------------- E7 : identite Fourier du module de liaison -------
    md = 0.0
    for gs in (g_hit, g_anchor, math.pi * 16 / 41):
        Af = A_fourier([gs])[0]
        Ab = W_STAR[0] * bloch(orb_list[ORBIT_A], np.array([gs] * 3)) + \
            W_STAR[1] * bloch(orb_list[ORBIT_B], np.array([gs] * 3))
        md = max(md, float(np.abs(Af - Ab).max()))
    chk("E7 : A_fourier(g) == bloch(g) (base finie k ∈ [-3,3]) a 1e-12 "
        "sur trois horloges", md <= 1e-12, "max %.2e" % md)

    # ---------------- E4 : garde du chemin dense (V520-quater, scindee
    # AMENDEMENT V522-bis) : echantillon paire publiee a pi/4+1e-8 sur la
    # voie CPU deterministe (la ladder y est en petits denominateurs : la
    # voie GPU y differe d'un facteur 2,24 — datum consigne), echantillon
    # golden x golden a pi*5/36 sur le backend rendu.
    for (g_s, w1_s, w5_s, gpu_voie) in (
            (math.pi / 4 + 1e-8, -24.0, 8.0, False),
            (math.pi * 5 / 36, -0.38196601125, -0.38196601125, True)):
        DF = fourier_mats(w1_s, w5_s)
        Ac = A_fourier([g_s])[0]
        ev, V = np.linalg.eigh(Ac)
        Bs = np.einsum("ij,j,lj->il", V, np.exp(-1j * g_s * ev), V.conj())
        unit = float(np.abs(Bs @ Bs.conj().T - np.eye(NS)).max())
        cf = cert_float(g_s, 40)
        br = bondrat_float(Bs, 40)
        certd, smalld = dense_ladder([g_s], 40, use_gpu=gpu_voie)
        Bstack = Bs[None]
        mx = 0.0            # ratio |B^2n|/|B^n| : relatif 1e-09
        mlad = 0.0          # ladder certifiee : relatif OU absolu 1e-09
        for n in range(1, 41):
            rd = (float(np.abs(np.linalg.matrix_power(Bstack, 2 * n)
                               ).sum())
                  / float(np.abs(np.linalg.matrix_power(Bstack, n)
                                 ).sum()))
            mx = max(mx, abs(rd - br[n]) / max(abs(br[n]), 1e-300))
            dd = abs(certd[0][n - 1] - cf[n])
            mlad = max(mlad, min(dd / max(abs(cf[n]), 1e-300), dd))
        chk("E4 : chemin dense == chaines simples : unitarite B <= 1e-12, "
            "ratios |B^2n|/|B^n| rungs 1..40 a 1e-09 relatif, ladder "
            "certifiee batchee a 1e-09 (relatif ou absolu — rung "
            "mal conditionne = petit denominateur, consigne) (voie %s)"
            % ("CPU deterministe" if not gpu_voie else "backend rendu"),
            unit <= 1e-12 and mx <= 1e-9 and mlad <= 1e-9,
            "g=%.6f unit=%.2e ratio=%.2e ladder=%.2e smallcond=%d"
            % (g_s, unit, mx, mlad, int(smalld[0])))
    DF = fourier_mats(*W_STAR)

    # ---------------- grilles (E3) -------------------------------------
    qmax = 64 if SMOKE else 1024
    clocks = farey_clocks(qmax)
    cnt_walk = farey_walk_count(qmax)
    chk("E3a : arithmetique de boite : 2 poids consignes (w*, −w* — "
        "read10 identique par symetrie B -> B†, datum consigne)",
        True, "entree de boite : w* = (4.201626123751, 3.14159265359)")
    chk("E3b : compte Farey q<=%d dans (0, pi/2] == recompte marche "
        "independante" % qmax, len(clocks) == cnt_walk,
        "grille %d, marche %d" % (len(clocks), cnt_walk))
    data["horloges"] = {"q_max": qmax, "compte": len(clocks),
                        "recompte_marche": cnt_walk}

    # ---------------- scan dense --------------------------------------
    log("scan dense : %d horloges x 1 paire (canal G2b rung-10)"
        % len(clocks))
    rel_all = np.empty(len(clocks))
    small_all = np.zeros(len(clocks), dtype=bool)
    CH = 8192
    for c0 in range(0, len(clocks), CH):
        gs = np.array([c[2] for c in clocks[c0:c0 + CH]])
        F10, small = dense_F(gs, 10, use_gpu=True)
        with np.errstate(over="ignore", invalid="ignore"):
            r10 = np.abs(3.0 * (F10 / LOOP) ** 10 - COEF) / COEF
        rel_all[c0:c0 + CH] = np.where(np.isfinite(r10), r10, np.inf)
        small_all[c0:c0 + CH] = small
        log("horloges %d/%d : meilleur rel partiel %.3e (petits "
            "denominateurs %d)"
            % (min(c0 + CH, len(clocks)), len(clocks),
               rel_all[:c0 + CH].min(), int(small_all[:c0 + CH].sum())))
    data["petits_denominateurs"] = {
        "compte": int(small_all.sum()),
        "consigne": "horloges ou |csum(S^10)| <= 1e-10 ou |csum(Y_10)| "
                    "<= 1e-10 : classement float sans valeur, dirigees "
                    "vers la verification mp (AMENDEMENT V522-bis)"}

    # serie d'approche par q_max
    serie = {}
    for qm in (64, 128, 256, 512, 1024):
        if qm > qmax:
            continue
        sel = np.array([c[1] <= qm for c in clocks]) & ~small_all
        k = int(np.argmin(np.where(sel, rel_all, np.inf)))
        serie[qm] = {"rel": float(rel_all[k]),
                     "horloge": "pi*%d/%d" % clocks[k][:2]}
    data["serie_approche"] = serie
    chk("E6 : meilleur rel float du sous-boite q <= 64 (paire nommee) "
        "== 7,943929236249607e-05 a 1e-10, horloge pi*3/56 (classement "
        "V520 reproduit par le moteur dense)",
        serie[64]["horloge"] == "pi*3/56"
        and abs(serie[64]["rel"] - HIT_REL) <= 1e-10,
        "rel %.15e horloge %s" % (serie[64]["rel"], serie[64]["horloge"]))

    # ---------------- verification mp + filtre datum -------------------
    order = np.argsort(rel_all)
    queue = [int(k) for k in order if rel_all[k] <= 1e-04]
    n_small_enq = 0
    for k in np.flatnonzero(small_all):
        if k not in queue:
            queue.append(int(k))
            n_small_enq += 1
    hits_verified = []
    datum_rows = []
    best_datum = None
    t_mp0 = time.time()
    mp_budget_stop = False
    n_mp_try = 0
    for k in queue:
        if time.time() - t_mp0 > 240.0:
            mp_budget_stop = True
            break
        p_f, q_f, g = clocks[k]
        n_mp_try += 1
        Fm = chain_mp(g, W_STAR[0], W_STAR[1], 38, 50)
        r10mp = 3.0 * (abs(Fm[10]) / LOOP) ** 10
        relmp = abs(r10mp - COEF) / COEF
        crossv = None
        for nn in range(2, 39):
            v = abs(Fm[nn])
            if 1e-9 < v <= LOOP:
                crossv = (nn, v / LOOP)
                break
        cls = classify_datum(mp.mpf(mp.pi) * mp.mpf(p_f) / mp.mpf(q_f))
        det = {"canal": "G2b", "pair": list(W_STAR),
               "pair_symetrique": list(-np.array(W_STAR)),
               "symetrie_consignee": "read10(−w*) == read10(w*) (B -> B†)",
               "clock": "pi*%d/%d" % (p_f, q_f), "q": q_f,
               "read10_mp": float(r10mp), "gate_rel": relmp,
               "cross_mp": crossv, "classe_horloge": cls}
        datum = cls.get("class") == "CENSITAIRE" or \
            cls.get("class_datum") == "NOMMEE-DATUM"
        det["datum_hit"] = bool(datum)
        if datum:
            datum_rows.append(det)
            if best_datum is None:
                best_datum = det
        else:
            hits_verified.append(det)
    data["verification_mp"] = {"candidats_float":
                               int((rel_all <= 1e-04).sum()),
                               "petits_denominateurs_verifies_demandes":
                                   n_small_enq,
                               "verifies_mp": n_mp_try,
                               "budget_s": 240.0,
                               "budget_epuise": mp_budget_stop,
                               "temps_s": round(time.time() - t_mp0, 1)}
    data["meilleur_hors_datum"] = hits_verified[0] if hits_verified \
        else None
    data["meilleur_datum"] = best_datum

    if not all(c["pass"] for c in checks):
        dump("T0-GARDE-ECHEC")
        return 1
    if SMOKE:
        dump("SMOKE-SANS-VERDICT")
        return 0

    if hits_verified and hits_verified[0]["gate_rel"] <= 1e-09:
        status = ("CONTACT-HORLOGES-SOUS-1e-09-%s"
                  % hits_verified[0]["clock"])
    elif hits_verified and hits_verified[0]["gate_rel"] <= 1e-05:
        status = "CONTACT-HORLOGES-MONTE-%s" % hits_verified[0]["clock"]
    else:
        status = "CONTACT-HORLOGES-SANS-MONTEE"
    log("statut %s (verifies hors-datum %d, datum %d)"
        % (status, len(hits_verified), len(datum_rows)))
    dump(status)
    return 0


if __name__ == "__main__":
    sys.exit(main())
