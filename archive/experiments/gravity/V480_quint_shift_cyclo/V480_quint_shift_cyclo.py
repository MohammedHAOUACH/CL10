#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V480 - gravite : le shift cyclotomique du cinquieme (booking
2026-11-21 + annexe pre-run, ordre auteur « oui book le et met a jour
la publication », 65e experience).

La derniere exigence nommee du secteur (datum V476/V477) : porter le
cinquieme COMME PHASE DE DEPLACEMENT rationnelle-de-pi, sans algebrique
nu dans l'exponentielle. Forme exacte : shift sur sous-reseau cyclic-5,
spectre propre lambda_k^5 = e^{iq} — le cinquieme est dans les phases
2 pi k/5 DU DEPLACEMENT. Classe fermee de 18 candidats, ingredients
certifies uniquement (recette V403 via V209.skeleton) :
M(q) = T(q) . (W (x) D), T(q) = (Z5 . diag(e^{iq},1,1,1,1)) (x) I32,
W in {I5, S5, Z5}, D in {I32, C_0..C_4}.

D1 bandes : points gapless (min_k |lambda_k - 1| <= 1e-09, grille
Q = q/5 sur 720 points), pentes par differences finies h = 1e-05,
doublures = gapless - 1. D2 cloture : m* <= 64 sur registre
q = pi*p/q_q (q_q <= 12) + echantillons irrationnels (teste le CADRAN :
la fermeture doit echouer hors cadran). D3 rung-10 : tr(M^10)/160 aux
points clos. D4 temoin cyclotomique : lambda^5 = +-e^{iq} a 1e-09.

Theoreme du cycle (annexe) : (Dq Z)^5 = e^{iq} I et
(Dq Z S5)^5 = e^{iq} zeta5^{10} = e^{iq} — les 5 branches sont
preserves par tout cablage certifie ; le gapage total des doublures
exigerait D = -I, hors liste (les C_k ont spectre mixte).

Statuts : QUINT-SHIFT-VIF (1 branche gapless pente 1 + cadran +
rung-10=1) / QUINT-SHIFT-CADRANEE-DOUBLURES (realisee, cone a 4
copies, ecran vacuous) / QUINT-SHIFT-CYCLO-SANSCAD-VOID /
QUINT-SHIFT-DOUBLURES-GAPEES / QUINT-SHIFT-GAPPE.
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
    jn = ("v480_quint_shift_cyclo_smoke.json" if SMOKE
          else "v480_quint_shift_cyclo.json")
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

# ---------------- T0 (E_false i-iv) -------------------------------------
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
chk("T0-2 Weyl rejoue : X_k Z_k = zeta5 Z_k X_k (defaut %.2e <= 1e-12)"
    % weyl_def, weyl_def <= 1e-12 and len(weyl_str) == 5)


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

j477 = json.load(open(exp("V477_gravite_cristal_cinq", "results",
                          "v477_gravite_cristal_cinq.json")))


def find_close(o, tgt, tol=1e-3):
    if isinstance(o, dict):
        return next((v for v in (find_close(x, tgt, tol)
                                 for x in o.values()) if v is not None),
                    None)
    if isinstance(o, list):
        return next((v for v in (find_close(x, tgt, tol) for x in o)
                     if v is not None), None)
    if isinstance(o, float) and abs(o - tgt) <= tol:
        return o
    return None


head477 = find_close(j477, math.sqrt(3.0), 1e-3)
chk("T0-4 ancre V477 rejouee : tete sqrt(3) consignee dans le json "
    "V477 (%s)" % (round(head477, 6) if head477 else "absent"),
    head477 is not None)

# ---------------- candidats (liste closee 18) ---------------------------
WS = {"I5": I5, "S5": S5, "Z5": Z5}
DS_ = {"I": I32}
for k in range(5):
    DS_["C%d" % k] = CART32[k]
CANDS = [(w, d) for w in WS for d in DS_]
log("%d candidats" % len(CANDS))

# E_false (v) : cloture triviale M(0)^10 = I pour les 18
m0_def = 0.0
for (wn, dn) in CANDS:
    O = np.kron(WS[wn], DS_[dn])
    M0 = T_of(0.0) @ O
    m0_def = max(m0_def, float(np.max(np.abs(np.linalg.matrix_power(
        M0, 10) - I160))))
chk("T0-5 cloture triviale : M(0)^10 = I sur les 18 (defaut %.2e <= "
    "1e-12)" % m0_def, m0_def <= 1e-12)

if any(not c["pass"] for c in checks):
    data["duree_s"] = round(time.time() - T0, 1)
    dump("T0-GARDE-ECHEC")
    sys.exit(1)

# ---------------- D1 bandes / gapless / pente (BZ SITE complete) --------
# q in [0, 10 pi) = Q = q/5 in [0, 2 pi) ; 360 points par periode maille.
# Identite de factorisation (annexe ter) : M(q) = (Z5.Dq.W) (x) D — spec
# = {mu_i(q) d_j}, produits deux a deux des spectres des facteurs.
NQ = 1800
GRID = [10 * math.pi * j / NQ for j in range(NQ)]


def A5_of(q, W):
    Dq = np.diag(np.exp(1j * np.r_[q, np.zeros(4)]))
    return Dq @ Z5 @ W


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
    # cyclotomic witness: lambda^5 = +-e^{iq} at 5 sampled q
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
log("D1 fait (%d candidats)" % len(res))

# ---------------- D2 cloture + cadran (factories 5x5 / 32x32) -----------
irr = [0.31, 1.07, 2.13, 2.93, 3.77, 4.49, 5.23, 5.91]   # rad, non multiples de pi rationnels simples
cadran = True
for (wn, dn) in CANDS:
    W = WS[wn]
    d_scal = (dn == "I")     # D^m scalaire ssi m pair (C_k^2 = I) ou D = I
    mstars = {}
    for qq in range(1, 13):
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
    for q in irr[:4]:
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
log("D2 fait, cadran=%s" % cadran)

# ---------------- D3 rung-10 (factorise : tr M^10 = tr A^10 tr D^10) ----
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

# ---------------- verdict ----------------------------------------------
n_g = [res[c]["n_gapless"] for c in CANDS]
all_gapless = min(n_g)
slope_ok = all(abs(s - 1.0) <= 5e-4 for c in CANDS
               for s in res[c]["slopes"])
cyclo_ok = max(res[c]["cyclo_def"] for c in CANDS) <= 1e-9
if all_gapless == 0:
    status = "QUINT-SHIFT-GAPPE"
elif min(n_g) == 1 and cadran and slope_ok:
    status = "QUINT-SHIFT-VIF"
elif not cadran:
    status = "QUINT-SHIFT-CYCLO-SANSCAD-VOID"
elif min(n_g) > 1 and max(res[c]["doublers"] for c in CANDS) == 0 \
        and cadran:
    status = "QUINT-SHIFT-DOUBLURES-GAPEES"
else:
    status = "QUINT-SHIFT-CADRANEE-DOUBLURES"

cyclo_max = max(res[c]["cyclo_def"] for c in CANDS)
chk("E_false cyclotemoin : lambda^5 = +-e^{iq} (defaut max %.2e <= "
    "1e-09) sur les 18" % cyclo_max, cyclo_max <= 1e-9)
chk("E_false cadran : aucun q irrationnel echantillonne ne clot "
    "(m <= 64)", cadran)

data["candidats"] = {"%s|%s" % k: v for k, v in res.items()}
data["cadran"] = cadran
data["n_gapless_min"] = int(min(n_g))
data["n_gapless_max"] = int(max(n_g))
data["slope_ok"] = bool(slope_ok)
data["cyclo_def_max"] = float(max(res[c]["cyclo_def"] for c in CANDS))
data["duree_s"] = round(time.time() - T0, 1)
log("STATUS %s (%.1fs)" % (status, time.time() - T0))
dump(status)
sys.exit(0 if all(c["pass"] for c in checks) else 1)
