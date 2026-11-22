#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V524 - contact-racine-poids : la lecture rung-10 a-t-elle une RACINE
dans la grammaire de poids ? (booking 2026-11-22, ordre auteur « oui —
remonte le contact » ; 433e experience, famille root_rebuild ; reservations
review/pre_registrations_root.md, bloc V524.)

QUESTION BOOKEE : a horloge fixe pi*3/56 (l'horloge nommee du contact
V520), la fonction f(w) = read10(w) − COEF (canal G2b rung-10, chaines mp)
change-t-elle de signe le long de chaque coordonnee de poids — w14 libre
(w50 fixe a 3,14159265359), puis w50 libre (w14 fixe a 4,201626123751) —
et la racine est-elle un NOM de la grammaire, w = q·m avec q ∈ {pi/2,
pi/4, 2pi/5, (3−sqrt5)/2, pi/8}, m entier |m| <= 1e6 (cap consigne),
re-evaluation exacte |read10 − COEF|/COEF <= 1e-09 au poids nomme ?

MOTEUR : chaines factorisees V520 recopiees (ladder certifiee a entree
float64(g) — convention V407/V520, ecart d'entree < 1e-15 consigne ; bloc
B et poids en entrees exactes mp via la base de Fourier finie du module
de liaison, garde E7 d'identite avec bloch). Balayage float64 2001 points
par axe (moteur dense : eigh batchees + ladder batchee sur le backend
rendu, precedent AMENDEMENT V522-bis), encadrement par changement de
signe (E8, pas d'extrapolation), secante dps50 (<= 80 evaluations par
racine, budget total 240 s consigne), dps80 a la racine.

E_false : gardes V407 V520 verbatim (E1a/E1b/E1c/E1d/E1d-i) ; E2 ladder
V276 ; E5 HIT NOMME rejoue (read10(pi*3/56, w*) = 2,076399150390295, rel
7,943929236249607e-05 a 1e-12) ; E7 identite Fourier ; E8 encadrements
reels consignes par axe ; T0 threads/ANGLE.

DECISION BOOKEE : `RACINE-POIDS-GRAMMATIQUE-{quantum}*{m}` si une
coordonnee racine est q·m (|w*/q − m| <= 1e-12 — seuil booke, la racine
epinglee a ~1e-15 par le bruit de ladder float64 — 1 <= |m| <= 1e6) et
re-evaluee <= 1e-09 en chaines exactes ; `RACINE-POIDS-HORS-GRAMMAIRE`
sinon — racines (25 chiffres), convergents de w*/q (denominateurs <= 1e6)
et plus proches ecarts-a-la-grammaire consignes. Smoke V524_DEV_SMOKE=1 :
201 points par axe, 20 iterations, aucun verdict. Duree : officiel <=
10 min. Scope v524.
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

SMOKE = os.environ.get("V524_DEV_SMOKE") == "1"
T0_CLOCK = time.time()
checks = []
data = {}

BACKEND = "numpy"
try:
    import cupy as cp       # noqa: E402
    cp.zeros(1)
    BACKEND = "cupy:GPU (AMENDEMENT V522-bis : ladder batchee sur le " \
              "backend rendu)"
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
    jn = ("v524_contact_racine_poids_smoke.json" if SMOKE
          else "v524_contact_racine_poids.json")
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
    """chaine factorisee exacte mp (V407/V520 verbatim, poids parametres
    — voie float64 d'entree, pour la garde d'identite E1d-i)."""
    mp.mp.dps = dps + 6
    q = np.array([g, g, g]) if q is None else np.asarray(q, float)
    Aqf = w14 * bloch(orb_list[ORBIT_A], q) + w50 * bloch(orb_list[ORBIT_B],
                                                          q)
    maxabs = float(np.abs(g * Aqf).max())
    s_bits = max(6, int(math.ceil(math.log2(maxabs + 1.0))))
    Bp = cmp_expm([[(-1j * g) * complex(Aqf[a][b]) for b in range(NS)]
                   for a in range(NS)], s_bits)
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


# ---------------- Fourier integer du module de liaison ----------------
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
    """read10 exact : A(g) Fourier entiers x poids mp, B par cmp_expm a
    entrees mp, ladder certifiee a entree float64(g) (convention
    V407/V520, ecart d'entree < 1e-15 consigne)."""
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
    # rung 10 seul : puissances binaires + ladder recyclee par (horloge,
    # dps) (ici l'horloge est FIXE pi*3/56 — machinerie, precedent
    # _CERT_CACHE V520)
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


# ---------------- boite bookee ----------------------------------------
W_STAR = (4.201626123751, 3.14159265359)
HIT_CLOCK = (3, 56)
HIT_READ10 = 2.076399150390295
HIT_REL = 7.943929236249607e-05
M_CAP = 10 ** 6
G_MP = mp.mpf(mp.pi) * HIT_CLOCK[0] / HIT_CLOCK[1]
QUANTA = [("pi/2", lambda: mp.pi / 2),
          ("pi/4", lambda: mp.pi / 4),
          ("2pi/5", lambda: 2 * mp.pi / 5),
          ("(3-sqrt5)/2", lambda: (3 - mp.sqrt(5)) / 2),
          ("pi/8", lambda: mp.pi / 8)]


def fourier_mats(w14, w50):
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


def dense_read10_w(vals, axis):
    """read10 float64 par le chemin dense, horloge FIXE pi*3/56, poids
    varie le long de l'axe (axis 0: w14, axis 1: w50)."""
    qc = np.array([math.pi * HIT_CLOCK[0] / HIT_CLOCK[1]] * 3)
    Xg = bloch(orb_list[ORBIT_A], qc)
    Yg = bloch(orb_list[ORBIT_B], qc)
    vals = np.asarray(vals, float)
    if axis == 0:
        A = (vals[:, None, None] * Xg[None]
             + W_STAR[1] * Yg[None][0])
    else:
        A = (W_STAR[0] * Xg[None][0]
             + vals[:, None, None] * Yg[None])
    ev, V = np.linalg.eigh(A)
    g0 = qc[0]
    B = np.einsum("nij,nj,nkj->nik", V, np.exp(-1j * g0 * ev), V.conj())
    B10 = np.linalg.matrix_power(B, 10)
    B20 = np.linalg.matrix_power(B, 20)
    ratio = np.abs(B20).sum(axis=(1, 2)) / np.abs(B10).sum(axis=(1, 2))
    cert10 = cert_float(g0, 10)[10]
    return 3.0 * (ratio * cert10 / LOOP) ** 10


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
    chk("E5 : HIT NOMME V520 rejoue : read10(mp, pi*3/56) == "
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

    # ---------------- boite : deux axes, encadrements ------------------
    NPTS = 201 if SMOKE else 2001
    t_mp0 = time.time()
    MAXIT = 20 if SMOKE else 80
    axes_out = []
    grammar_hits = []
    for axis in (0, 1):
        v0 = W_STAR[axis]
        vals = np.linspace(v0 - 0.5, v0 + 0.5, NPTS)
        r = dense_read10_w(vals, axis)
        f = r - COEF
        brackets = []
        for k in range(NPTS - 1):
            if np.isfinite(f[k]) and np.isfinite(f[k + 1]) and \
                    (f[k] == 0 or f[k] * f[k + 1] < 0):
                brackets.append((float(vals[k]), float(vals[k + 1])))
        chk("E8-axis%d : encadrement REEL — f = read10 − COEF change de "
            "signe sur [%.6f, %.6f] (%d encadrements consignes, pas "
            "d'extrapolation)" % (axis, v0 - 0.5, v0 + 0.5,
                                  len(brackets)),
            len(brackets) >= 1, "%d encadrements" % len(brackets))
        axis_roots = []
        for (a, b) in brackets[:4]:
            ma = mp.mpf(repr(a))
            gk = mp.mpf(repr(b))

            def fw(w):
                if axis == 0:
                    return (read10_exact(G_MP, w, W_STAR[1], 56)
                            - mp.mpf(COEF_LIT))
                return (read10_exact(G_MP, W_STAR[0], w, 56)
                        - mp.mpf(COEF_LIT))
            fa = fw(ma)
            fk = fw(gk)
            n_it = 0
            converged = False
            for _ in range(MAXIT):
                if time.time() - t_mp0 > 240.0:
                    break
                n_it += 1
                if fk == fa:
                    break
                gn = ma - fa * (gk - ma) / (fk - fa)
                fn = fw(gn)
                ma, fa, gk, fk = gk, fk, gn, fn
                if abs(fk) <= mp.mpf("1e-30"):
                    converged = True
                    break
            with mp.workdps(80):
                if axis == 0:
                    r80 = read10_exact(G_MP, gk, W_STAR[1], 80)
                else:
                    r80 = read10_exact(G_MP, W_STAR[0], gk, 80)
                rel80 = abs(r80 - mp.mpf(COEF_LIT)) / mp.mpf(COEF_LIT)
            wstar = gk
            entry = {"valeur": mp.nstr(wstar, 25),
                     "float": float(wstar),
                     "it": n_it, "converge": converged,
                     "rel_dps80": mp.nstr(rel80, 6),
                     "grammaire": []}
            with mp.workdps(70):
                for qn, qf in QUANTA:
                    qv = qf()
                    x = wstar / qv
                    m = int(mp.nint(x))
                    ecart = abs(x - m)
                    entry["grammaire"].append(
                        {"quantum": qn, "m_plus_proche": m,
                         "ecart_wsurq_minus_m": mp.nstr(ecart, 4)})
                    # seuil booke : entier a 1e-12 pres (la racine est
                    # epinglee a ~1e-15 par le bruit de la ladder float64
                    # — convention V520, datum consigne)
                    if m != 0 and abs(m) <= M_CAP and ecart <= mp.mpf(
                            "1e-12"):
                        wnom = qv * m
                        if axis == 0:
                            rex = abs(read10_exact(G_MP, wnom, W_STAR[1],
                                                   80)
                                      - mp.mpf(COEF_LIT)) / mp.mpf(
                                          COEF_LIT)
                        else:
                            rex = abs(read10_exact(G_MP, W_STAR[0], wnom,
                                                   80)
                                      - mp.mpf(COEF_LIT)) / mp.mpf(
                                          COEF_LIT)
                        grammar_hits.append({
                            "axe": axis, "quantum": qn, "m": m,
                            "w_nomme": "%s*%d" % (qn, m),
                            "rel_read10_dps80": mp.nstr(rex, 6),
                            "rel_ok_1e_09": bool(rex <= 1e-9)})
            axis_roots.append(entry)
        axes_out.append({"axe": ("w14" if axis == 0 else "w50"),
                         "racines": axis_roots,
                         "encadrements": brackets[:8]})
    data["axes"] = axes_out
    data["racines_grammaticales"] = grammar_hits

    if not all(c["pass"] for c in checks):
        dump("T0-GARDE-ECHEC")
        return 1
    if SMOKE:
        dump("SMOKE-SANS-VERDICT")
        return 0

    good = [h for h in grammar_hits if h["rel_ok_1e_09"]]
    if good:
        h0 = good[0]
        status = "RACINE-POIDS-GRAMMATIQUE-%s*%d" % (h0["quantum"],
                                                     h0["m"])
    else:
        status = "RACINE-POIDS-HORS-GRAMMAIRE"
    log("statut %s (racines grammaticales verifiees %d)"
        % (status, len(good)))
    dump(status)
    return 0


if __name__ == "__main__":
    sys.exit(main())
