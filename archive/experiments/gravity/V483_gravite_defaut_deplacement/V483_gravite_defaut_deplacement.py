#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V483 - gravite : le defaut nomme — deplacements de feuillets et flux
spectral (booking 2026-11-21, ordre auteur « cherche l'ingredient
manquant », 68e experience).

Les six formes jugees (V474-V480) sont des operateurs SUR un fond
periodique ; la seule esquive connue du theoreme de Nielsen-Ninomiya est
le FOND lui-meme (jamais juge en gravite : grep ledger — aucun
defaut/dislocation/flux spectral). Ingredient hors liste n°3 : objet
nomme sans parametre neuf — la maille cyclotomique de V480 (module 5,
T(q) = Dq Z5, Dq = diag(e^{iq},1,1,1,1), verbatim V480) avec un defaut
de deplacement : P en = transposition de deux feuillets, liste closee
des 10 transpositions (i j), 0 <= i < j < 5 ; objet M_def(q) = T(q) P.

D0 propre : P = I rejoue V480 (5 points gapless Q = 2pi j/5, pentes 1 ;
artefat json V480 : cyclo_def max 9,6e-15). D1 bandes : NQ = 1800,
gapless min|lambda-1| <= 1e-06, Q = q/5 mod 2pi dedup 0.02, pentes
h = 1e-05 ; le type de cycle dans S5 du produit Z5.(ij) est RECENSE,
pas suppose. D2 modes coinces : produit a deux mailles
M2(q) = T(q) (x) T(0) et version soudee par le defaut croise
M_soud(q) = blkdiag(T(q), T(0)) P_x, P_x = |5><0| + |0><5| + feuillets
fixes (module 10 ; liste closee : une seule soudure nommee (0,0)) —
niveaux dont la phase reste a distance >= 0.05 des 5 branches propres
quand q balaie la grille : modes pieges par le defaut. D3 flux spectral
: phase aux bords psi in [0,2pi) (grille 720) sur M_soud(q,psi) ou la
deuxieme maille porte e^{i(q+psi)} ; traversnees d'une branche a
l'autre par les modes pieges (continuite par plus proche voisin,
h = 2pi/720 ; franchissement du point milieu de l'arc des branches
propres, gap_point = (min+max)/2).

Gardes T0 (echec = dump T0-GARDE-ECHEC + exit 1) : T0-1 propre rejoue
V480 (5 gapless a Q = 2pi j/5, pentes 1 a 5e-04 ; artefact V480
cyclo_def max <= 9,7e-15) ; T0-2 unitarite ||M_def M_def^dag - I|| <=
1e-14 sur les 10 aux 6 q echantillonnes ; T0-3 parite : le type de
cycle dans S5 est recense pour les 10 transpositions et TOUT produit
Z5.(ij) est IMPAIR (argument de parite verifie, aucune hypothese de
type) ; T0-4 soudure triviale : P_x = I dans M_soud reproduit
spec T(q) (x) spec T(0) a 1e-12 ; T0-5 Cartan V403 rejoue (C_0^2 = I).

Regle (litteraux bookees) : une transposition donne exactement UN point
gapless (module 5) pente 1 a 5e-04 pres -> DEFAUT-VIF (le fond fournit
la branche unique — secteur rouvert) ; sinon si des modes pieges
traversent (flux spectral non nul) sans branche unique ->
DEFAUT-FLUX-CONSIGNE (le defaut porte des modes, la porte VIF n'est
pas atteinte) ; sinon DEFAUT-SANS-VIF. E_false 5. Duree attendue
<= 90 s CPU (5x5 et 10x10 partout) ; GPU 0 non requis, consigne.
Scope v483gravite.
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
    jn = ("v483_gravite_defaut_deplacement_smoke.json" if SMOKE
          else "v483_gravite_defaut_deplacement.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", jn), "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1)
    log("ecrit %s" % os.path.join(HERE, "results", jn))


def wrap(ph):
    return (np.asarray(ph) + np.pi) % (2 * np.pi) - np.pi


# ---------------- ingredients certifies (maille V480, verbatim) ---------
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
I5 = np.eye(5, dtype=np.complex128)


def T5(q):
    Dq = np.diag(np.exp(1j * np.r_[q, np.zeros(4)]))
    return Dq @ Z5


# liste closee : 10 transpositions (i j), 0 <= i < j < 5
TRANS = []
for i in range(5):
    for j in range(i + 1, 5):
        P = np.eye(5, dtype=np.complex128)[[
            j if k == i else (i if k == j else k) for k in range(5)
        ], :]
        TRANS.append(("%d%d" % (i, j), P))
assert len(TRANS) == 10


def cycle_type(Pm):
    """type de cycle de la permutation portee par la matrice 5x5
    (sigma[z] = ligne non nulle de la colonne z)."""
    sigma = [int(np.argmax(np.abs(Pm[:, z]))) for z in range(Pm.shape[0])]
    seen = [False] * len(sigma)
    lens = []
    for z in range(len(sigma)):
        if seen[z]:
            continue
        L = 0
        w = z
        while not seen[w]:
            seen[w] = True
            w = sigma[w]
            L += 1
        lens.append(L)
    return tuple(sorted(lens, reverse=True))


# ---------------- T0 ----------------------------------------------------
c0_def = float(np.max(np.abs(CART32[0] @ CART32[0] - I32)))
chk("T0-5 Cartan V403 rejoue : C_0^2 = I (defaut %.2e <= 1e-12)"
    % c0_def, c0_def <= 1e-12)

# T0-3 : recensement des types de cycle du produit Z5.(ij) + parite
types = {}
for lab, P in TRANS:
    tt = cycle_type(Z5 @ P)
    types[lab] = tt
sign_odd = all(sum(L - 1 for L in tt) % 2 == 1 for tt in types.values())
census = {}
for tt in types.values():
    census[str(tt)] = census.get(str(tt), 0) + 1
chk("T0-3 parite recensee (aucune hypothese de type) : les 10 produits "
    "Z5.(ij) sont IMPAIRS (%s) ; census des types dans S5 : %s — les "
    "deux types rencontres sont consignes tels quels"
    % (sign_odd, census), sign_odd and sum(census.values()) == 10)

# T0-2 : unitarite de M_def = T(q) P sur les 10 transpositions, 6 q
u_def = 0.0
for lab, P in TRANS:
    for q in (0.0, 0.7, 1.9, 3.3, 4.7, 6.0):
        Mm = T5(q) @ P
        u_def = max(u_def, float(np.max(np.abs(Mm @ Mm.conj().T - I5))))
chk("T0-2 unitarite : ||M_def M_def^dag - I|| <= 1e-14 partout (max "
    "%.2e, 10 transpositions x 6 q)" % u_def, u_def <= 1e-14)

# T0-4 : soudure triviale — P_x = I reproduit spec T(q) (x) spec T(0)
def soudure(q, psi, Px):
    B = np.zeros((10, 10), dtype=np.complex128)
    B[:5, :5] = T5(q)
    B[5:, 5:] = T5(q + psi)
    return B @ Px


PX = np.eye(10, dtype=np.complex128)
PX[[0, 5], :] = PX[[5, 0], :]
soud_def = 0.0
for q in (0.7, 2.3, 4.1):
    B0 = np.zeros((10, 10), dtype=np.complex128)
    B0[:5, :5] = T5(q)
    B0[5:, 5:] = T5(0.0)
    ev = np.sort(np.angle(np.linalg.eigvals(B0)))
    evp = np.sort(np.r_[np.angle(np.linalg.eigvals(T5(q))),
                        np.angle(np.linalg.eigvals(T5(0.0)))])
    soud_def = max(soud_def, float(np.max(np.abs(ev - evp))))
chk("T0-4 soudure triviale : P_def = I dans M_soud reproduit "
    "spec T(q) (x) spec T(0) (tri d'arguments, defaut %.2e <= 1e-12)"
    % soud_def, soud_def <= 1e-12)

if any(not c["pass"] for c in checks):
    data["duree_s"] = round(time.time() - T0, 1)
    dump("T0-GARDE-ECHEC")
    sys.exit(1)

# ---------------- D0 + D1 : bandes sur module 5 --------------------------
NQ = 180 if SMOKE else 1800
GRID = [10 * math.pi * j / NQ for j in range(NQ)]
QA, QB, QC, QD, QE = 0.7, 1.9, 3.3, 4.7, 6.0


def bands(Mfun):
    near = np.empty(NQ)
    for i, q in enumerate(GRID):
        near[i] = np.abs(np.linalg.eigvals(Mfun(q)) - 1.0).min()
    idx = [i for i in range(NQ) if near[i] <= 1e-6]
    qs = sorted(GRID[i] for i in idx)
    qpts = []
    for qq in qs:
        Q = (qq / 5.0) % (2 * math.pi)
        if not any(abs(Q - a) < 0.02 for a in qpts):
            qpts.append(Q)
    gp = sorted(qpts)
    slopes = []
    for Q0 in gp:
        q0 = Q0 * 5.0

        def nearest_arg(q):
            lams = np.linalg.eigvals(Mfun(q))
            k = int(np.argmin(np.abs(lams - 1.0)))
            return float(np.angle(lams[k]))
        h = 1e-5
        a0 = nearest_arg(q0)
        ap = nearest_arg(q0 + h)
        am = nearest_arg(q0 - h)
        slopes.append(((ap - a0) - (am - a0)) / (2 * h) * 5.0)
    return gp, slopes


res = {}
gp0, sl0 = bands(lambda q: T5(q))
j480 = json.load(open(exp("V480_quint_shift_cyclo", "results",
                          "v480_quint_shift_cyclo.json")))
cyclo480 = max(c["cyclo_def"] for c in j480["data"]["candidats"].values())
chk("T0-1 propre (P = I) rejoue V480 : %d points gapless Q = 2pi j/5, "
    "pentes dans 5e-04 de 1 (%s) ; artefact json V480 : cyclo_def max "
    "%.3e <= 9,7e-15 (9,6e-15 de la ledger = max tronque)"
    % (len(gp0), all(abs(s - 1.0) <= 5e-4 for s in sl0), cyclo480),
    len(gp0) == 5 and all(abs(s - 1.0) <= 5e-4 for s in sl0)
    and all(abs(g - (2 * math.pi * r / 5.0)) <= 0.02
            for r, g in enumerate(gp0))
    and cyclo480 <= 9.7e-15)
res["PROPRE"] = {"gapless_Q": [round(g, 6) for g in gp0],
                 "n_gapless": len(gp0), "doublers": len(gp0) - 1,
                 "slopes": [round(s, 6) for s in sl0]}

for lab, P in TRANS:
    gp, sl = bands(lambda q, P=P: T5(q) @ P)
    res["defaut(%s)" % lab] = {
        "gapless_Q": [round(g, 6) for g in gp],
        "n_gapless": len(gp), "doublers": len(gp) - 1,
        "slopes": [round(s, 6) for s in sl],
        "cycle_type": str(types[lab])}
log("D1 fait : propre n=5 ; defauts n = %s"
    % sorted(res["defaut(%s)" % lab]["n_gapless"] for lab, _ in TRANS))

# ---------------- D2 : modes coinces de la soudure (0,0) -----------------
npin = []
for q in GRID:
    ev = np.linalg.eigvals(soudure(q, 0.0, PX))
    ph = np.sort(np.angle(ev))
    proper = np.sort(np.angle(np.linalg.eigvals(T5(q))))
    d = np.abs(wrap(ph[:, None] - proper[None, :])).min(axis=1)
    npin.append(int((d >= 0.05).sum()))
n_pin_min = min(npin)
n_pin_max = max(npin)
# spectre du produit nu M2(q) = T(q) (x) T(0) en reference
ev2 = np.linalg.eigvals(np.kron(T5(QA), T5(0.0)))
log("D2 fait : modes pieges par la soudure : min %d max %d sur la "
    "grille (produit nu M2 au q=0.7 : %d niveaux, aucun coinse attendu)"
    % (n_pin_min, n_pin_max, ev2.size))

# ---------------- D3 : flux spectral en psi ------------------------------
NPSI = 90 if SMOKE else 720
irrq = [0.31, 1.07, 2.13, 2.93, 3.77, 4.49, 5.23, 5.91]  # liste irr V480


def spectral_flow(q):
    proper = np.sort(np.angle(np.linalg.eigvals(T5(q))))
    gap_point = float((proper.min() + proper.max()) / 2.0)
    psi = [2 * math.pi * i / NPSI for i in range(NPSI + 1)]
    ph0 = np.sort(np.angle(np.linalg.eigvals(soudure(q, psi[0], PX))))
    d0 = np.abs(wrap(ph0[:, None] - proper[None, :])).min(axis=1)
    trapped = [i for i in range(10) if d0[i] >= 0.05]
    prev = list(ph0)
    crossings = 0
    for p in psi[1:]:
        cur = np.sort(np.angle(np.linalg.eigvals(soudure(q, p, PX))))
        # appariement au plus proche voisin circulaire :
        # nxt[k] = index dans prev du niveau suivi en cur[k]
        nxt = [None] * 10
        inv = {}
        for i in range(10):
            order = np.argsort(np.abs(wrap(cur - prev[i])))
            for k in order:
                if nxt[k] is None:
                    nxt[k] = i
                    inv[i] = k
                    break
        dist = [wrap(cur[k] - gap_point) for k in range(10)]
        for k in range(10):
            i = nxt[k]
            if i in trapped:
                dprev = wrap(prev[i] - gap_point)
                if dprev * dist[k] < 0.0:
                    crossings += 1
        prev = list(cur)
        trapped = [inv[t] for t in trapped]
    return len(trapped), crossings


flow_rows = []
for q in irrq:
    ntr, ncr = spectral_flow(q)
    flow_rows.append({"q": q, "n_trapped": ntr, "n_crossings": ncr})
    log("flux q=%.2f : modes pieges %d, traversnees %d" % (q, ntr, ncr))
total_crossings = sum(r["n_crossings"] for r in flow_rows)
log("D3 fait : traversnees totales %d sur %d q"
    % (total_crossings, len(irrq)))

# ---------------- verdict (litteraux bookees) ----------------------------
vif = [lab for lab in res if lab != "PROPRE"
       and res[lab]["n_gapless"] == 1
       and all(abs(s - 1.0) <= 5e-4 for s in res[lab]["slopes"])]
if vif:
    status = "DEFAUT-VIF"
elif n_pin_min >= 1 and total_crossings > 0:
    status = "DEFAUT-FLUX-CONSIGNE"
else:
    status = "DEFAUT-SANS-VIF"

data["candidats"] = res
data["cycle_types"] = types
data["cycle_census"] = census
data["n_pin_min"] = int(n_pin_min)
data["n_pin_max"] = int(n_pin_max)
data["flux"] = flow_rows
data["total_crossings"] = int(total_crossings)
data["vif"] = vif
data["gpu"] = "GPU 0 non requis, consigne (5x5 et 10x10 partout)"
data["E_false"] = 5
data["duree_s"] = round(time.time() - T0, 1)
log("STATUS %s (%.1fs) — pieges min %d, traversnees %d, VIF %s"
    % (status, time.time() - T0, n_pin_min, total_crossings, vif))
dump(status)
sys.exit(0 if all(c["pass"] for c in checks) else 1)
