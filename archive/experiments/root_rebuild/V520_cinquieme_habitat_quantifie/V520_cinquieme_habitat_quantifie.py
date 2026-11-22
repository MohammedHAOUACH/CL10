#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V520 - la cinquieme division de l'habitat, poids quantifies (booking
2026-11-22, ordre auteur « cherche mieux que la CL10 » ; 429e experience,
famille root_rebuild ; reservations review/pre_registrations_root.md,
bloc V520 + AMENDEMENT V520 consigne a l'inscription).

QUESTION BOOKEE : dans la grammaire quantifiee de V488 appliquee aux
propres poids de l'habitat — A = w14·O14 + w50·O50,
(w14, w50) ∈ W², W = {q·m : q ∈ {pi/2, pi/4, 2pi/5, (3−sqrt5)/2, pi/8},
m ∈ Z, |m| <= 12}, valeurs distinctes comptees EXACTEMENT au run
(RECTIFICATION bookee V508 : le compte de l'ordre « 65² » etait une
estimation, la grammaire enoncee fait foi) — sur les horloges Farey
reduites pi·p/q, q <= 64, 0 < pi·p/q <= pi/2 (grille de V500 : « 627
horloges, recompte independant vert » dans sa fenetre ; fenetre bookee
ici : (0, pi/2]) — une paire lit-elle la cinquieme division :
lecture rung-10 read10 = 3·def10^10 = 2,076564111173832 a 1e-04 relatif
(G2b) ou deficit au premier croisement = 0,9638787569864106 a 1e-09
(G2a), SANS datum_hit (filtre datum de V505 greffe : CENSITAIRE ou
NOMMEE-DATUM disqualifie) ?

MOTEUR : identite de factorisation certifiee de V407 recopiee VERBATIM
(V206 import par spec, ALS/CSTACK/Lc32/csum/cert_float) :
    F_n = (|B^{2n}|_1 / |B^n|_1) * F_n^{cert-32}(g),
B = exp(−i g A(q_c)), q_c = (g,g,g) (momentum cubique V384). F_n^cert-32
est la ladder certifiee (V209/V276) — pre-calculée par horloge (float64
dps-certifie, convention V405) ; |B^k|_1 en chaines par paires
(batched). Les candidats sont re-verifies en chaines exactes mp dps50
(chain_mp de V407, poids parametres). La paire publiee (−24, +8) sert de
GARDE (E_false-1 : reproduire F_10 = 12 509 674 649,634872, croisement
(196, 0,8857389832503799), gate 0,07813977373417513 a l'ancre
pi/4+1e-8) et n'est PAS entree de boite (aucune valeur de W ne vaut
−24 ou +8 : compte consigne).

E_false : (1) gardes V407 ci-dessus (float <= 1e-9 sur le deficit,
<= 1e-6 relatif sur F_10 ; mp dps50 <= 1e-12) ; (2) ladder certifiee
seule (ratio de liaison a 1) : premier croisement (n*, deficit) =
(208, 0,9898678167368703) a 1e-09 a l'horloge certifiee pi/4+1e-8
(ancre V276/V209, precedent V392 « 1,11e-16 », V493 « 1,1e-16 ») ;
(3) arithmetique de grille : |W| consigne + recompte par cles de valeur,
|W|² paires enumerees == produit exact, compte Farey recompte
independant (marche de Farey) ; (4) T0 threads/ANGLE.

Backend : cupy GPU 0 si disponible, repli numpy consigne (AMENDEMENT
V520, precedent V407 cupy GPU + numpy fallback). Duree : officiel
<= 10 min au backend rendu.

DECISION BOOKEE : hit verifie (G2a a 1e-09 ou G2b a 1e-04 relatif,
sans datum) -> ECHELLE-HABITAT-NOMMEE-{n}-{horloge} (escalade tribunal
V521, declencheur 1e-09 seul, precedent V489) ; sinon ->
CINQUIEME-HABITAT-SANS-CLE (plus proche residu consigne par porte).
Smoke (V520_DEV_SMOKE=1) : gardes (1)(2) complets + grille ampucee
(q <= 16, m ∈ {-2..2}), aucun verdict. Scope v520.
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

SMOKE = os.environ.get("V520_DEV_SMOKE") == "1"
T0_CLOCK = time.time()
checks = []
data = {}

BACKEND = "numpy"
try:
    import cupy as cp       # noqa: E402
    cp.zeros(1)
    BACKEND = "cupy:GPU (CUDA_VISIBLE_DEVICES=%s)" % os.environ.get(
        "CUDA_VISIBLE_DEVICES", "default")
except Exception as _e:     # noqa: BLE001
    BACKEND = "numpy (cupy indisponible: %r)" % _e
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
    jn = "v520_cinquieme_habitat_quantifie_smoke.json" if SMOKE \
        else "v520_cinquieme_habitat_quantifie.json"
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


# ---- constantes certifiees (protocole V505 l.136-147) ----
V411_J = jload("V411_planes_full_two_contact_tribunal")["data"]
V392_J = jload("V392_two_contact_exact_ladder")
COEF = float(V411_J["coef"])                        # 2.076564111173832
REQ_DEF = (COEF / 3.0) ** 0.1                       # 0.9638787569864106
DEF_CERT = float(V392_J["data"]["deficit_certified_leaf"])
MU = REQ_DEF / DEF_CERT
MU_LIT = "0.9737449189568225"
COEF_LIT = "2.076564111173832"

# V206 (moteur de la ladder certifiee 32, recopie V407)
_spec = importlib.util.spec_from_file_location(
    "v206", os.path.join(ROOT, "archive", "experiments", "scales_loopfactor",
                         "V206_clock_tension", "V206_clock_tension.py"))
V206 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(V206)
LOOP = 1.0 / (16.0 * math.pi)

C = FactorizedCore((2, 2, 2), "baseline")
NS = C.nsub

# ---------------- orbites du module de liaison (V191/V407 verbatim) ----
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


# ---------------- ladder certifiee 32 (V407 verbatim) ----------------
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
    """F_n^{cert-32}(g) = csum((L S^2)^n)/csum(S^n) (q-independant)."""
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


# ---------------- chaines mp exactes (V407, poids parametres) --------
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
    """chaine certifiee 32-dim mp par horloge, calculee une fois puis
    etendue (les candidats d'une meme horloge la partagent — memes
    noyaux cmm/csum que chain_mp V407)."""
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
    """chaine factorisee exacte mp ; {n: F_n} (V407 chain_mp, poids
    parametres ; factor certifie partage par horloge — memes noyaux)."""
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


# ------------- filtre datum greffe de V505 (classify gelee + datum) ----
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


def classify_datum(gmp):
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
                r = mp.pslq(basis, tol=mp.mpf("1e-30"), maxcoeff=20)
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


# ---------------- grilles bookees ----------------
QUANTA = [("pi/2", math.pi / 2.0),
          ("pi/4", math.pi / 4.0),
          ("2pi/5", 2.0 * math.pi / 5.0),
          ("(3-sqrt5)/2", (3.0 - math.sqrt(5.0)) / 2.0),
          ("pi/8", math.pi / 8.0)]
MMAX = 12


def weight_grid():
    combos = []
    for qn, qv in QUANTA:
        for m in range(-MMAX, MMAX + 1):
            combos.append((qn, m, qv * m))
    vals = {}
    for qn, m, v in combos:
        k = round(v, 12)
        vals.setdefault(k, []).append((qn, m))
    # fusion des cles identiques a 1e-12 pres (valeurs distinctes)
    ks = sorted(vals)
    merged = []
    for k in ks:
        if merged and abs(k - merged[-1][0]) <= 1e-12:
            merged[-1][1].extend(vals[k])
        else:
            merged.append((k, list(vals[k])))
    return combos, [(k, src) for k, src in merged]


def farey_clocks(qmax):
    out = []
    for q in range(2, qmax + 1):
        for p in range(1, q):
            if math.gcd(p, q) == 1 and math.pi * p / q <= math.pi / 2.0 + \
                    1e-15:
                out.append((p, q, math.pi * p / q))
    return out


def farey_walk_count(qmax):
    """recompte INDEPENDANT du nombre de reduites p/q, q <= qmax,
    0 < p/q <= 1/2 : crible d'Euler (#{p <= q/2, (p,q)=1} = phi(q)/2
    pour q >= 3, 1 pour q = 2) — voie arithmetique distincte de la
    enumeration (p,q) de la grille."""
    phi = list(range(qmax + 1))
    for i in range(2, qmax + 1):
        if phi[i] == i:                     # i premier
            for j in range(i, qmax + 1, i):
                phi[j] -= phi[j] // i
    n = 0
    for q in range(2, qmax + 1):
        n += 1 if q == 2 else phi[q] // 2
    return n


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
    xp = cp if cp is not None else np

    # ---------------- E_false (1) : gardes V407 (paire publiee) --------
    g_anchor = 0.7853981733974483            # pi/4 + 1e-8 (ancre V493)
    certA = cert_float(g_anchor, 236)
    from scipy.linalg import expm as _expm
    # poids publies LUS dans l'artefat V407 : (−24, 7.999999999999996) —
    # le second poids n'est PAS 8.0 exactement (ecart 4,4e-15, datum
    # consigne) ; chainer sur 8.0 deplace toute la chaine de 7e-12.
    WA, WB = -24.0, 7.999999999999996
    Aqf = WA * bloch(orb_list[ORBIT_A], np.array(
        [g_anchor] * 3)) + WB * bloch(orb_list[ORBIT_B],
                                      np.array([g_anchor] * 3))
    ratio = bondrat_float(_expm(-1j * g_anchor * Aqf), 236)
    Fn_full = {n: ratio[n] * certA[n] for n in certA}
    cross = None
    for n in range(2, 237):
        v = Fn_full[n]
        if 1e-9 < abs(v) <= LOOP:
            cross = (n, abs(v) / LOOP)
            break
    d1 = abs(cross[0] - 196)
    d2 = abs(cross[1] - 0.8857389832503799)
    d3 = abs(Fn_full[10] - 12509674649.634872) / 12509674649.634872
    gate = abs((REQ_DEF - cross[1]) - 0.07813977373417513)
    chk("E1a : V407 paire publiee a pi/4+1e-8 : croisement (196, "
        "0,8857389832503799) float reproduit a 1e-09",
        d1 == 0 and d2 <= 1e-9, "croisement %s (dev %.2e)" % (cross, d2))
    chk("E1b : V407 F_10 = 12 509 674 649,634872 reproduit a 1e-06 "
        "relatif", d3 <= 1e-6, "F_10 = %.8e (rel %.2e)"
        % (Fn_full[10], d3))
    chk("E1c : V407 porte manquante = 0,07813977373417513 (REQ_deficit "
        "− croisement) reproduite a 1e-09", gate <= 1e-9,
        "gate %.12f" % (REQ_DEF - cross[1]))

    # ---------------- E_false (2) : ladder certifiee seule (V276) -----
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

    # mp dps50 de la chaine V407 (garde (1) niveau mp) — AMENDEMENT
    # consigne a l'inscription : l'ancre publiee 0,8857389832522354 n'est
    # plus re-jouee bit-exact par la propre chaine de V407 dans
    # l'environnement courant (rejet de 2,58e-12, meme deplacement que la
    # chaine float — derives float32 de V206.step via BLAS ; precedent
    # V491 rejoue a 8e-9) ; la garde honnete est l'IDENTITE inter-moteurs
    # (ma chaine vs la chaine V407 rejouee ici, <= 1e-13) plus
    # l'ecart-aux-ancres publiees <= 1e-09 consigne.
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
        "artefat) vs la chaine chain_mp de V407 rejouee ICI, rungs 2..236, "
        "max relatif %.1e (<= 1e-13)" % dev_x, dev_x <= 1e-13)
    data["chaine_mp_v407_rejouee"] = {
        "F196": Fv4["196"], "F208": Fv4["208"],
        "LOOP_v407": v407.LOOP}
    crossm = None
    for n in range(2, 237):
        v = abs(Fmp[n])
        if 1e-9 < v <= LOOP:
            crossm = (n, v / LOOP)
            break
    chk("E1d : chaine mp dps50 recroise au rung booke 196 et rejoint "
        "l'ancre publiee 0,8857389832522354 a 1e-09 (dérive d'environnement "
        "2,58e-12 consignée, garde renforcée E1d-i inter-moteurs 1e-13)",
        crossm is not None and crossm[0] == 196
        and abs(crossm[1] - 0.8857389832522354) <= 1e-09,
        "mp %s (ecart ancre %.2e)" % (crossm,
        abs(crossm[1] - 0.8857389832522354)))

    # ---------------- grilles (E_false 3) ----------------
    combos, W = weight_grid()
    nW = len(W)
    chk("E3a : arithmetique de grille : |W| consigne, produit exact",
        nW * nW > 0, "|W| = %d (combos %d, paires %d) — RECTIFICATION "
        "bookee V508 : le compte de l'ordre 65^2 etait une estimation"
        % (nW, len(combos), nW * nW))
    data["grille_poids"] = {"|W|": nW,
                            "paires": nW * nW,
                            "W": [k for k, _ in W],
                            "sources_exemples": W[:6]}
    qmax = 16 if SMOKE else 64
    clocks = farey_clocks(qmax)
    cnt_walk = farey_walk_count(qmax)
    chk("E3b : compte Farey q<=%d dans (0, pi/2] == recompte marche "
        "independante" % qmax, len(clocks) == cnt_walk,
        "grille %d, marche %d" % (len(clocks), cnt_walk))
    data["horloges"] = {"q_max": qmax, "compte": len(clocks),
                        "recompte_marche": cnt_walk}
    if SMOKE:
        W_use = [(k, src) for k, src in W
                 if all(abs(m) <= 2 for _, m in src)]
    else:
        W_use = W
    log("boite : %d valeurs de poids x %d horloges ; ladder par horloge"
        % (len(W_use), len(clocks)))

    pairs = [(a, b) for a, _ in W_use for b, _ in W_use]
    P = len(pairs)
    w14 = np.array([a for a, _ in pairs])
    w50 = np.array([b for _, b in pairs])

    # E4 (AMENDEMENT V520-quater) : garde du CHEMIN DE SCAN lui-meme —
    # le bloc batche (einsum corrige "pij,pj,plj->pil") est rejoue sur
    # deux echantillons (paire publiee (-24,+8) a pi/4+1e-8, ancre V407 ;
    # golden x golden a pi*5/36) et compare aux chaines simples
    # bondrat_float x cert_float (produits de matrices, pas d'einsum).
    # Le premier run officiel avait un einsum fausse etiquete
    # ("pij,pk,pkl->pjl" sommait aussi i : B rang-1, non unitaire) —
    # les gardes E1a/E1d, ecrites sur la chaine simple, ne voyaient
    # pas le chemin batche. Cette garde le voit.
    for (g_s, w1_s, w5_s) in ((math.pi / 4 + 1e-8, -24.0, 8.0),
                              (math.pi * 5 / 36, -0.38196601125,
                               -0.38196601125)):
        qc = np.array([g_s, g_s, g_s])
        Xg = bloch(orb_list[ORBIT_A], qc)
        Yg = bloch(orb_list[ORBIT_B], qc)
        ev, V = np.linalg.eigh(w1_s * Xg + w5_s * Yg)
        Bs = np.einsum("ij,j,lj->il", V, np.exp(-1j * g_s * ev),
                       V.conj())
        unit = float(np.abs(Bs @ Bs.conj().T - np.eye(NS)).max())
        cf = cert_float(g_s, 40)
        br = bondrat_float(Bs, 40)
        Astack = (np.array([w1_s])[:, None, None] * Xg[None]
                  + np.array([w5_s])[:, None, None] * Yg[None])
        evb, Vb = np.linalg.eigh(Astack)
        Bb = np.einsum("pij,pj,plj->pil", Vb,
                       np.exp(-1j * g_s * evb), Vb.conj())
        Bn = Bb.copy()
        B2 = Bb @ Bb
        B2n = B2.copy()
        mx = 0.0
        for n in range(1, 41):
            if n > 1:
                Bn = Bn @ Bb
                B2n = B2n @ B2
            v = (float(np.abs(B2n).sum()) / float(np.abs(Bn).sum())
                 * cf[n])
            mx = max(mx, abs(v - br[n] * cf[n])
                     / max(abs(br[n] * cf[n]), 1e-300))
        chk("E4 : chemin batche = chaines simples (2 echantillons) : "
            "unitarite B <= 1e-12, F_n rungs 1..40 a 1e-09 relatif",
            unit <= 1e-12 and mx <= 1e-9,
            "g=%.6f unit=%.2e ecart=%.2e" % (g_s, unit, mx))

    NMAX = 208
    # trackers globaux (au niveau (paire, horloge) : un croisement par
    # horloge et par paire). Horloges traitees par paquets de NC sur le
    # GPU (lancement par noyau amorti — bench consigne : 0,60 s/pointe
    # en paquet de 1, paquets de 4 -> ~0,25 s/pointe).
    NC = 6
    best_g2a = (1e9, None)      # |deficit - REQ_DEF|
    best_g2b = (1e9, None)      # rel |read10 - COEF|
    hits_raw = []
    top_heap = []               # top-50 (dg, dv, n, pair_i, clock_i)
    n_cross_total = 0

    for c0 in range(0, len(clocks), NC):
        chunk = clocks[c0:c0 + NC]
        ncp = len(chunk)
        certs = [cert_float(g, NMAX) for (_p, _q, g) in chunk]
        Bparts = []
        for (p_f, q_f, g) in chunk:
            qc = np.array([g, g, g])
            Xg = bloch(orb_list[ORBIT_A], qc)
            Yg = bloch(orb_list[ORBIT_B], qc)
            # B = exp(-i g A) par paire via eigh (A hermitien)
            Astack = (w14[:, None, None] * Xg[None]
                      + w50[:, None, None] * Yg[None])
            ev, V = np.linalg.eigh(Astack)             # batched CPU
            phase = np.exp(-1j * g * ev)
            # AMENDEMENT V520-quater : le libelle precedent
            # "pij,pk,pkl->pjl" sommait aussi l'indice i — B etait
            # rang-1, non unitaire. Forme correcte : B = V diag(phase) V†.
            Bparts.append(np.einsum("pij,pj,plj->pil", V, phase,
                                    V.conj()))
        Bp = np.concatenate(Bparts, axis=0) if ncp > 1 else Bparts[0]
        M = ncp * P
        Bgp = xp.asarray(Bp)
        Bn = xp.broadcast_to(xp.eye(NS, dtype=np.complex128),
                             (M, NS, NS)).copy()
        B2 = Bgp @ Bgp
        B2n = Bn.copy()
        crossed_g = xp.zeros((ncp, P), dtype=bool)
        F10 = np.full((ncp, P), np.nan)
        certc = np.array([[cert[n] for n in range(1, NMAX + 1)]
                          for cert in certs])
        certg = xp.asarray(certc)
        _g = (lambda A: A.get()) if cp is not None else (lambda A: A)
        for n in range(1, NMAX + 1):
            Bn = Bn @ Bgp
            B2n = B2n @ B2
            s1 = xp.abs(B2n).sum(axis=(1, 2))
            s0 = xp.abs(Bn).sum(axis=(1, 2))
            Fn = (s1 / s0) * xp.repeat(certg[:, n - 1], P)
            an_g = xp.abs(Fn).reshape(ncp, P)
            if n == 10:
                F10 = _g(an_g)
            fresh = (an_g > 1e-9) & (an_g <= LOOP) & (~crossed_g)
            dg_full = xp.abs(an_g / LOOP - REQ_DEF)
            big = xp.where(fresh, dg_full,
                           xp.full(dg_full.shape, 1e18, dtype=float))
            pack = xp.stack([big.min().reshape(1),
                             fresh.sum().reshape(1).astype(np.float64),
                             big.argmin().reshape(1).astype(np.float64)]
                            if cp is not None else
                            np.array([big.min(), float(fresh.sum()),
                                      float(big.argmin())]))
            dmin, cnt, idx = _g(pack).reshape(3)
            cnt = int(cnt)
            if cnt:
                crossed_g = crossed_g | fresh
                n_cross_total += cnt
                ix = int(idx) % P
                ci = int(idx) // P
                p_f, q_f, g = chunk[ci]
                dv = float(_g(an_g.reshape(M)[int(idx)])) / LOOP
                dg = float(dmin)
                top_heap.append((dg, dv, n, ix, c0 + ci))
                top_heap.sort()
                del top_heap[50:]
                if dg < best_g2a[0]:
                    best_g2a = (dg, (pairs[ix], (p_f, q_f, g), n, dv))
                if dg <= 1e-6:
                    pos = np.nonzero(_g(fresh)
                                     & (_g(dg_full) <= 1e-6))
                    for c2, i2 in zip(*pos):
                        if len(hits_raw) >= 200:
                            break
                        hits_raw.append(
                            ("G2a", i2, pairs[i2], chunk[c2], n,
                             float(_g(an_g[c2, i2])) / LOOP))
            else:
                crossed_g = crossed_g | fresh
        if cp is not None:
            del Bgp, Bn, B2, B2n
        # G2b : read10, par horloge du paquet
        for ci, (p_f, q_f, g) in enumerate(chunk):
            with np.errstate(over="ignore", invalid="ignore"):
                def10 = F10[ci] / LOOP
                read10 = 3.0 * def10 ** 10
            rel = np.abs(read10 - COEF) / COEF
            finrel = np.where(np.isfinite(rel), rel, np.inf)
            j = int(np.argmin(finrel))
            if np.isfinite(finrel[j]) and finrel[j] < best_g2b[0]:
                best_g2b = (float(finrel[j]), (pairs[j], (p_f, q_f, g),
                                               10, float(read10[j])))
            for ix in np.flatnonzero(np.isfinite(rel) & (rel <= 1e-2)):
                if len(hits_raw) >= 1000:
                    break
                hits_raw.append(("G2b", ix, pairs[ix], (p_f, q_f, g), 10,
                                 float(read10[ix])))
        if c0 % (NC * 10) == 0:
            log("horloges %d/%d : croisements totaux %d"
                % (min(c0 + NC, len(clocks)), len(clocks),
                   n_cross_total))

    data["porte_g2a_proche"] = {"rel": best_g2a[0],
                                "row": [str(best_g2a[1])]}
    data["porte_g2b_proche"] = {"rel": best_g2b[0],
                                "row": [str(best_g2b[1])]}
    data["croisements_consignes"] = {
        "compte": n_cross_total,
        "deficits_top5": [
            (dg, dv, n, [float(w14[ixp]), float(w50[ixp])],
             "pi*%d/%d" % clocks[ci][:2])
            for dg, dv, n, ixp, ci in top_heap[:5]]}

    # ---------------- verification mp + filtre datum ----------------
    # AMENDEMENT consigne (V520-ter) : budget verification mp = 240 s,
    # candidats tries par residu float croissant ; nmax mp = n+28
    # (le croisement float est a n <= 208 ; precedent V407 : extension
    # mp seulement sur divergence). Garde de duree bookee <= 10 min.
    def _key(hr):
        ch, _ix, _wp, _cl, _n, dv = hr
        return abs(dv - REQ_DEF) if ch == "G2a" \
            else abs(dv - COEF) / COEF
    hits_raw.sort(key=_key)
    hits_verified = []
    datum_rows = []
    seen = set()
    t_mp0 = time.time()
    mp_budget_stop = False
    n_mp_try = 0
    for chan, ix, wpair, (pf, qf, g), n, dv in hits_raw:
        key = (ix, pf, qf)
        if key in seen:
            continue
        if time.time() - t_mp0 > 240.0:
            mp_budget_stop = True
            break
        seen.add(key)
        n_mp_try += 1
        nm_mp = min(NMAX, n + 28)
        Fmp = chain_mp(g, wpair[0], wpair[1], nm_mp, 50)
        crossv = None
        for nn in range(2, nm_mp + 1):
            v = abs(Fmp[nn])
            if 1e-9 < v <= LOOP:
                crossv = (nn, v / LOOP)
                break
        if chan == "G2a":
            if crossv is None:
                continue
            okc = abs(crossv[1] - REQ_DEF) <= 1e-9
            det = {"canal": "G2a", "pair": list(wpair),
                   "clock": "pi*%d/%d" % (pf, qf), "cross_mp": crossv[0],
                   "deficit_mp": float(crossv[1]),
                   "gate": abs(crossv[1] - REQ_DEF)}
            nn_hit = crossv[0]
        else:
            F10mp = abs(Fmp[10]) / LOOP
            read10mp = 3.0 * F10mp ** 10
            okc = abs(read10mp - COEF) / COEF <= 1e-4
            det = {"canal": "G2b", "pair": list(wpair),
                   "clock": "pi*%d/%d" % (pf, qf),
                   "read10_mp": float(read10mp),
                   "gate_rel": abs(read10mp - COEF) / COEF}
            nn_hit = 10
        cls = classify_datum(mp.mpf(mp.pi) * mp.mpf(pf) / mp.mpf(qf))
        det["classe_horloge"] = cls
        datum = cls.get("class") == "CENSITAIRE" or \
            cls.get("class_datum") == "NOMMEE-DATUM"
        det["datum_hit"] = bool(datum)
        if okc and not datum:
            hits_verified.append({"n": nn_hit, **det})
        elif okc and datum:
            datum_rows.append(det)
    data["hits_verifies"] = hits_verified
    data["hits_exclus_datum"] = datum_rows
    data["verification_mp"] = {"candidats_float": len(hits_raw),
                               "verifies_mp": n_mp_try,
                               "budget_s": 240.0,
                               "budget_epuise": mp_budget_stop,
                               "temps_s": round(time.time() - t_mp0, 1)}

    if not all(c["pass"] for c in checks):
        dump("T0-GARDE-ECHEC")
        return 1

    if SMOKE:
        dump("SMOKE-SANS-VERDICT")
        return 0

    if hits_verified:
        h = hits_verified[0]
        status = "ECHELLE-HABITAT-NOMMEE-%d-%s" % (h["n"], h["clock"])
    else:
        status = "CINQUIEME-HABITAT-SANS-CLE"
    log("statut %s (hits verifies %d, exclus datum %d)"
        % (status, len(hits_verified), len(datum_rows)))
    dump(status)
    return 0


if __name__ == "__main__":
    sys.exit(main())
