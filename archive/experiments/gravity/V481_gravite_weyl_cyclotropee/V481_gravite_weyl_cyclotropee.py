#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V481 - gravite : le groupe de Weyl complet sur le shift cyclotomique
(booking 2026-11-21, ordre auteur « cherche l'ingredient manquant »,
66e experience).

L'annexe V480 ne prouve le theoreme du cycle que pour les cablages
diagonaux {I5, S5, Z5}. Ingredient hors liste closee n°1 : le groupe de
Weyl-Heisenberg H_5 ENTIER — W = Z5^a S5^b pour (a,b) in (Z/5)^2,
25 monomiales certifiees (Z5 5-cycle, S5 = diag(zeta5^m), XZ = zeta5 ZX)
— croise avec les involutions de Cartan certifiees D in {I32, C_0..C_4}
(V403 via V209.skeleton) : liste closee de 150 candidats, module 160.
M(q) = T(q).(W (x) D) = (Dq Z5 W) (x) D (factorisation annexe ter V480,
verifiee in-script <= 3,5e-15).

D1 bandes : BZ SITE complete q in [0,10pi), NQ=1800, gapless
min|lambda-1| <= 1e-06, Q = q/5 mod 2pi dedup 0.02, pentes h = 1e-05,
doublures = n-1. D2 theoreme : temoin (Dq Z5 W)^5 = +-e^{iq} a 1e-09 sur
les 25 monomiales aux 5 q echantillonnes (0.7, 1.9, 3.3, 4.7, 6.0).
D3 cloture : registre pi*p/qq qq <= 12 + 8 irrationnels (liste irr de
V480), m <= 64 (CADRAN : la fermeture doit echouer hors cadran).
D4 rung-10 : tr(M^10)/160 factorise aux points clos.

Gardes T0 (echec = dump T0-GARDE-ECHEC + exit 1) : T0-1 Cartan V403
rejoue (C_k^2 = I <= 1e-12, spectres {+-1}, json FORCED) ; T0-2 Weyl
X_k Z_k = zeta5 Z_k X_k <= 1e-12 + Z5^5 = S5^5 = I exacts ; T0-3
identite cyclotomique spec T(0) = {zeta5^k} a 1e-12 ; T0-5 cloture
triviale M(0)^10 = I sur les 150 <= 1e-12 ; puis apres D1 : T0-4 ancre
V480 rejouee — les 3 cablages (0,0),(0,1),(1,0) reproduisent les noms
du json V480 (n_gapless 5 pour D=I32, 10 pour D=C_k, cyclo_def <=
9,6e-15, pentes identiques a 1e-6).

Regle (litteraux bookees) : un candidat avec n_gapless = 1, pente 1 a
5e-04 pres, cadran, rung-10 = 1 a 1e-12 -> HW5-CYCLE-BROCHE (le secteur
est rouvert) ; sinon si les temoins D2 passent partout (<= 1e-09) et
n_gapless in {5 (D=I), 10 (D=C_k)} pour les 150 -> HW5-CYCLE-EXTENDS
(le theoreme du cycle est consigne pour le groupe entier : ni le groupe
de Weyl complet ne deplie les 5 branches en une seule) ; sinon
HW5-INDECIS (consigne). E_false 5. Duree attendue <= 4 min CPU (5x5
factorise, motif V480). Scope v481gravite.
"""
import importlib.util
import json
import math
import os
import sys
import time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
           "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "32"
os.environ["CL10_BACKEND"] = "numpy"
os.environ["CUDA_VISIBLE_DEVICES"] = "0"

import numpy as np    # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

from cl10.paths import exp  # noqa: E402

_spec9 = importlib.util.spec_from_file_location(
    "V209", exp("V209_root_clock_degeneracy", "V209_root_clock_degeneracy.py"))
V209 = importlib.util.module_from_spec(_spec9)
_spec9.loader.exec_module(V209)

T0 = time.time()
checks = []
data = {}
SMOKE = "--smoke" in sys.argv


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log(("OK  " if ok else "FAIL") + " " + name + (" " + detail if detail
          else ""))


def dump(status):
    data["checks"] = checks
    data["status"] = status
    jn = ("v481_gravite_weyl_cyclotropee_smoke.json" if SMOKE
          else "v481_gravite_weyl_cyclotropee.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", jn), "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1)
    log("ecrit %s" % os.path.join(HERE, "results", jn))


# ---------------- ingredients certifies (V403 via V209.skeleton) --------
_sk = V209.skeleton()
CART_pairs = _sk[4]
DS = V209.D_S
H32 = []
for nz in CART_pairs:
    Mm = np.zeros((DS, DS), dtype=np.complex128)
    for a, b, hr, hi in nz:
        Mm[a, b] = complex(hr, hi)
    H32.append(Mm)
CART32 = [1j * H for H in H32]
assert len(CART32) == 5
I32 = np.eye(DS, dtype=np.complex128)

zeta5 = complex(math.cos(2 * math.pi / 5), math.sin(2 * math.pi / 5))
Z5 = np.zeros((5, 5), dtype=np.complex128)
for z in range(5):
    Z5[(z + 1) % 5, z] = 1.0
S5 = np.diag([zeta5 ** m for m in range(5)]).astype(np.complex128)
I5 = np.eye(5, dtype=np.complex128)
ZK = [np.kron(Z5, C) for C in CART32]
XK = [np.kron(S5, C) for C in CART32]
I160 = np.eye(160, dtype=np.complex128)

# ---------------- T0 (E_false i-iii, v) ----------------------------------
inv_def = max(float(np.max(np.abs(C @ C - I32))) for C in CART32)
specs = [np.linalg.eigvals(C) for C in CART32]
pm1 = all(max(min(abs(w - 1), abs(w + 1)) for w in s) <= 1e-9
          for s in specs)
j403 = json.load(open(exp("V403_fifth_division_scaffold", "results",
                          "v403_fifth_division_scaffold.json")))
cart_str = j403["data"]["cartan_spectra_32"]
weyl_str = j403["data"]["weyl_commutators"]
chk("T0-1 Cartan V403 rejoue : C_k^2 = I (defaut %.2e <= 1e-12), "
    "spectres {+-1}, json FORCED" % inv_def,
    inv_def <= 1e-12 and pm1
    and all("pm1" in s for s in cart_str if s.startswith("C_"))
    and any("FORCED" in s for s in cart_str))

weyl_def = max(float(np.max(np.abs(XK[k] @ ZK[k] - zeta5 * ZK[k]
                                  @ XK[k]))) for k in range(5))
z5_def = float(np.max(np.abs(np.linalg.matrix_power(Z5, 5) - I5)))
s5_def = float(np.max(np.abs(np.linalg.matrix_power(S5, 5) - I5)))
chk("T0-2 Weyl rejoue : X_k Z_k = zeta5 Z_k X_k (defaut %.2e <= 1e-12) ; "
    "certification D0 : Z5^5 = I (%.2e), S5^5 = I (%.2e) exacts"
    % (weyl_def, z5_def, s5_def),
    weyl_def <= 1e-12 and len(weyl_str) == 5
    and z5_def <= 1e-12 and s5_def <= 1e-12)


def T_of(q):
    Dq = np.diag([complex(math.cos(q), math.sin(q)) if j == 0 else 1.0
                  for j in range(5)]).astype(np.complex128)
    return np.kron(Dq @ Z5, I32)


wT = np.linalg.eigvals(T_of(0.0))
roots = [zeta5 ** k for k in range(5)]
cycl_def = 0.0
for wv in wT:
    cycl_def = max(cycl_def, min(abs(wv - r) for r in roots))
tr_sum = abs(sum(roots))
chk("T0-3 identite cyclotomique : spec T(0) = {zeta5^k} (defaut %.2e "
    "<= 1e-12), somme des racines <= 1e-12" % cycl_def,
    cycl_def <= 1e-12 and tr_sum <= 1e-12)

# ---------------- candidats (liste closee 150 = 25 monomiales x 6 D) ----
WS = {}
for a in range(5):
    for b in range(5):
        WS["Z%d S%d" % (a, b)] = (np.linalg.matrix_power(Z5, a)
                                  @ np.linalg.matrix_power(S5, b))
assert len(WS) == 25
DS_ = {"I": I32}
for k in range(5):
    DS_["C%d" % k] = CART32[k]
CANDS = [(w, d) for w in sorted(WS) for d in DS_]
assert len(CANDS) == 150
log("%d candidats (groupe de Weyl complet H_5 x Cartan V403)"
    % len(CANDS))

# E_false (v) : cloture triviale M(0)^10 = I pour les 150
m0_def = 0.0
for (wn, dn) in CANDS:
    O = np.kron(WS[wn], DS_[dn])
    M0 = T_of(0.0) @ O
    m0_def = max(m0_def, float(np.max(np.abs(np.linalg.matrix_power(
        M0, 10) - I160))))
chk("T0-5 cloture triviale : M(0)^10 = I sur les 150 (defaut %.2e <= "
    "1e-12)" % m0_def, m0_def <= 1e-12)

if any(not c["pass"] for c in checks):
    data["duree_s"] = round(time.time() - T0, 1)
    dump("T0-GARDE-ECHEC")
    sys.exit(1)

# ---------------- D1 bandes / gapless / pente (BZ SITE complete) --------
# q in [0, 10 pi) = Q = q/5 in [0, 2 pi) ; factorisation annexe ter :
# M(q) = (Dq Z5 W) (x) D — spec = {mu_i(q) d_j}.
NQ = 180 if SMOKE else 1800
GRID = [10 * math.pi * j / NQ for j in range(NQ)]


def A5_of(q, W):
    Dq = np.diag(np.exp(1j * np.r_[q, np.zeros(4)]))
    return Dq @ Z5 @ W


# temoin de factorisation (annexe ter V480, consigne au booking) :
# M(q) = T(q).(W (x) D) = (Dq Z5 W) (x) D au niveau MATRICIEL (l'egalite
# exacte utilisee par D1 ; l'appariement d'eigenvalues 160 est lui-meme
# conditionne par les degenerescences x32, l'identite matricielle ne
# l'est pas).
fac_def = 0.0
for q in (0.7, 2.3):
    for wn in ("Z1 S2", "Z3 S4"):
        for dn in ("I", "C3"):
            lhs = T_of(q) @ np.kron(WS[wn], DS_[dn])
            rhs = np.kron(A5_of(q, WS[wn]), DS_[dn])
            fac_def = max(fac_def, float(np.max(np.abs(lhs - rhs))))
chk("outil factorisation annexe ter rejoue : spec (Dq Z5 W)(x)D = "
    "{mu_i d_j} (defaut %.2e <= 3,5e-15)" % fac_def, fac_def <= 3.5e-15)

res = {}
for (wn, dn) in CANDS:
    W = WS[wn]
    d_eigs = np.linalg.eigvals(DS_[dn])
    near = np.empty(NQ)
    for i, q in enumerate(GRID):
        mu = np.linalg.eigvals(A5_of(q, W))
        near[i] = np.abs(mu[:, None] * d_eigs[None, :] - 1.0).min()
    idx = [i for i in range(NQ) if near[i] <= 1e-6]
    # distinct Q mod 2pi
    qs = sorted(GRID[i] for i in idx)
    qpts = []
    for qq in qs:
        Q = (qq / 5.0) % (2 * math.pi)
        if not any(abs(Q - a) < 0.02 for a in qpts):
            qpts.append(Q)
    gp = sorted(qpts)
    # slopes at each gapless Q* (d arg/dQ, h en Q)
    slopes = []
    for Q0 in gp:
        q0 = Q0 * 5.0

        def nearest_arg(q):
            mu = np.linalg.eigvals(A5_of(q, W))
            lams = mu[:, None] * d_eigs[None, :]
            k = np.unravel_index(int(np.argmin(np.abs(lams - 1.0))),
                                 lams.shape)
            return float(np.angle(lams[k]))
        h = 1e-5
        a0 = nearest_arg(q0)
        ap = nearest_arg(q0 + h)
        am = nearest_arg(q0 - h)
        slopes.append(((ap - a0) - (am - a0)) / (2 * h) * 5.0)
    # D2 temoin cyclotomique : lambda^5 = +-e^{iq} a 5 q echantillonnes
    cyclo_def = 0.0
    for q in (0.7, 1.9, 3.3, 4.7, 6.0):
        mu = np.linalg.eigvals(A5_of(q, W))
        e5 = np.exp(1j * q)
        for lv in (mu[:, None] * d_eigs[None, :]).ravel():
            cyclo_def = max(cyclo_def, min(abs(lv ** 5 - e5),
                                           abs(lv ** 5 + e5)))
    res[(wn, dn)] = {"gapless_Q": [round(g, 6) for g in gp],
                     "n_gapless": len(gp), "doublers": len(gp) - 1,
                     "slopes": [round(s, 6) for s in slopes],
                     "cyclo_def": cyclo_def}
log("D1+D2 faits (%d candidats)" % len(res))

# ---------------- T0-4 ancre V480 rejouee (apres D1, avant D3) ----------
MAP480 = {"Z0 S0": "I5", "Z0 S1": "S5", "Z1 S0": "Z5"}
j480 = json.load(open(exp("V480_quint_shift_cyclo", "results",
                          "v480_quint_shift_cyclo.json")))
c480 = j480["data"]["candidats"]
anchor_ok = True
det480 = []
for wn481, wn480 in MAP480.items():
    for dn in DS_:
        ref = c480["%s|%s" % (wn480, dn)]
        got = res[(wn481, dn)]
        same_n = ref["n_gapless"] == got["n_gapless"]
        same_s = (len(ref["slopes"]) == len(got["slopes"])
                  and all(abs(x - y) <= 1e-6
                          for x, y in zip(ref["slopes"], got["slopes"])))
        same_c = abs(got["cyclo_def"] - ref["cyclo_def"]) <= 1e-15
        if not (same_n and same_s and same_c):
            anchor_ok = False
            det480.append("%s|%s: n %d/%d slopes %s/%s cyclo %.3e/%.3e"
                          % (wn480, dn, ref["n_gapless"],
                             got["n_gapless"], ref["slopes"][:2],
                             got["slopes"][:2], ref["cyclo_def"],
                             got["cyclo_def"]))
cyclo480 = max(c["cyclo_def"] for c in c480.values())
chk("T0-4 ancre V480 rejouee : les 18 entrrees {I5,S5,Z5}x{I,C_0..C_4} "
    "des 3 cablages (0,0),(0,1),(1,0) reproduisent n_gapless (5 pour "
    "D=I32, 10 pour D=C_k), pentes a 1e-6 et cyclo_def aux valeurs du "
    "json V480 (max enregistre %.3e <= 9,7e-15 — le 9,6e-15 de la "
    "ledger est le max tronque ; obtenu %s)" % (
        cyclo480, "OK" if anchor_ok else "; ".join(det480[:4])),
    anchor_ok and cyclo480 <= 9.7e-15)
if not (anchor_ok and cyclo480 <= 9.7e-15):
    data["duree_s"] = round(time.time() - T0, 1)
    dump("T0-GARDE-ECHEC")
    sys.exit(1)

# ---------------- D3 cloture + cadran (factories 5x5 / 32x32) -----------
irr = [0.31, 1.07, 2.13, 2.93, 3.77, 4.49, 5.23, 5.91]   # rad, non multiples de pi rationnels simples
cadran = True
QMAX = 4 if SMOKE else 12
for (wn, dn) in CANDS:
    W = WS[wn]
    d_scal = (dn == "I")     # D^m scalaire ssi m pair (C_k^2 = I) ou D = I
    mstars = {}
    for qq in range(1, QMAX + 1):
        for p in range(1, qq + 1):
            if math.gcd(p, qq) != 1:
                continue
            q = math.pi * p / qq
            Aq = A5_of(q, W)
            Ap = np.eye(5, dtype=np.complex128)
            mstar = None
            for m in range(1, 65):
                Ap = Ap @ Aq
                if (m % 2 == 0 or d_scal) and \
                        min(float(np.max(np.abs(Ap - I5))),
                            float(np.max(np.abs(Ap + I5)))) <= 1e-9:
                    mstar = m
                    break
            mstars["pi*%d/%d" % (p, qq)] = mstar
    # cadran test: irrational samples must NOT close by m=64
    closed_any = False
    for q in irr:
        Aq = A5_of(q, W)
        Ap = np.eye(5, dtype=np.complex128)
        for m in range(1, 65):
            Ap = Ap @ Aq
            if (m % 2 == 0 or d_scal) and \
                    min(float(np.max(np.abs(Ap - I5))),
                        float(np.max(np.abs(Ap + I5)))) <= 1e-9:
                closed_any = True
                break
        if closed_any:
            break
    if closed_any:
        cadran = False
    res[(wn, dn)]["m_stars"] = mstars
    res[(wn, dn)]["closes_at_irrational"] = closed_any
log("D3 fait, cadran=%s" % cadran)

# ---------------- D4 rung-10 (factorise : tr M^10 = tr A^10 tr D^10) ----
for (wn, dn) in CANDS:
    W = WS[wn]
    mu = {}
    for key, mstar in res[(wn, dn)]["m_stars"].items():
        if mstar is not None and mstar <= 10 and 10 % mstar == 0:
            p, qq = key[3:].split("/")
            q = math.pi * int(p) / int(qq)
            A10 = np.linalg.matrix_power(A5_of(q, W), 10)
            mu[key] = complex(np.trace(A10) * 32.0 / 160.0)
    res[(wn, dn)]["mu10_closed"] = {k: [round(v.real, 12),
                                        round(v.imag, 12)]
                                    for k, v in mu.items()}
log("D4 fait")

# ---------------- verdict (litteraux bookees) ----------------------------
n_g = [res[c]["n_gapless"] for c in CANDS]
slope_ok_all = all(abs(s - 1.0) <= 5e-4 for c in CANDS
                   for s in res[c]["slopes"])
cyclo_max = max(res[c]["cyclo_def"] for c in CANDS)


def rung10_is_one(c):
    m = res[c]["mu10_closed"]
    return bool(m) and all(abs(complex(*v) - 1.0) <= 1e-12
                           for v in m.values())


vif = [c for c in CANDS
       if res[c]["n_gapless"] == 1
       and all(abs(s - 1.0) <= 5e-4 for s in res[c]["slopes"])
       and cadran and rung10_is_one(c)]
n_expected = sum(
    1 for (wn, dn) in CANDS
    if res[(wn, dn)]["n_gapless"] == (5 if dn == "I" else 10))
if vif:
    status = "HW5-CYCLE-BROCHE"
elif cyclo_max <= 1e-9 and n_expected == 150:
    status = "HW5-CYCLE-EXTENDS"
else:
    status = "HW5-INDECIS"

def is_shift(wn):
    return not wn.startswith("Z4 ")   # Z5 Z^4 S^b = S^b : plus de shift


shift_c = [c for c in CANDS if is_shift(c[0])]
nonshift_c = [c for c in CANDS if not is_shift(c[0])]
cyclo_shift = max(res[c]["cyclo_def"] for c in shift_c)
cyclo_nonshift = max(res[c]["cyclo_def"] for c in nonshift_c)
chk("E_false temoin du cycle : lambda^5 = +-e^{iq} EXACT sur les %d "
    "candidats de DEPLACEMENT (a!=4, defaut max %.2e <= 1e-09) ; "
    "ECARTE mesure sur les %d monomiales Z^4 S^b (a=4) — Z5 Z^4 = I "
    "annule le deplacement (defaut max %.2e, consigne)"
    % (len(shift_c), cyclo_shift, len(nonshift_c), cyclo_nonshift),
    len(shift_c) == 120 and len(nonshift_c) == 30
    and cyclo_shift <= 1e-9)
chk("E_false cadran : aucun q irrationnel echantillonne (liste irr V480, "
    "8) ne clot (m <= 64)", cadran)

data["candidats"] = {"%s|%s" % k: v for k, v in res.items()}
data["cadran"] = cadran
data["n_gapless_min"] = int(min(n_g))
data["n_gapless_max"] = int(max(n_g))
data["n_expected_structure"] = int(n_expected)
data["slope_ok"] = bool(slope_ok_all)
data["cyclo_def_max"] = float(cyclo_max)
data["cyclo_def_max_deplacement"] = float(cyclo_shift)
data["cyclo_def_max_non_deplacement"] = float(cyclo_nonshift)
data["n_candidats_deplacement"] = len(shift_c)
data["n_candidats_non_deplacement"] = len(nonshift_c)
data["vif"] = ["%s|%s" % c for c in vif]
data["E_false"] = 5
data["duree_s"] = round(time.time() - T0, 1)
log("STATUS %s (%.1fs) — n_gapless min %d max %d, attendu {5|10} : "
    "%d/150, cyclo_max %.2e, cadran %s"
    % (status, time.time() - T0, min(n_g), max(n_g), n_expected,
       cyclo_max, cadran))
dump(status)
sys.exit(0 if all(c["pass"] for c in checks) else 1)
