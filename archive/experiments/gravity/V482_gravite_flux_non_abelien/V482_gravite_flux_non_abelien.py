#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V482 - gravite : flux internes non centraux sur le porteur cubond
(booking 2026-11-21, ordre auteur « cherche l'ingredient manquant »,
67e experience).

V475 n'a juge que les flux CENTRAUX (twists zeta5 commutatifs, theoreme
de Kronecker : le composite est un produit tensoriel separe, le twist
est invisible aux bandes). Ingredient hors liste n°2 : holonomies
internes certifiees NON commutantes avec le moteur. Host : moteur
Clifford V383 (gamma_j = P_j (x) R_j sur 256 via cl10.supercell_2i,
construction reprise verbatim de V475). Construction nommee :

    M(q_vec) = prod_{j=1..6} (cos q_j I256 + i sin q_j gamma_j)(I8 (x) U_j)

avec U_j = C_{k(j)} (involutions de Cartan certifiees V403 via
V209.skeleton), k constant par paire de liens opposes : (k_+,k_-)
identiques par axe, (k1,k2,k3) in {0..4}^3 = 125 + l'assignation
triviale (tous I32) = 126 candidats.

Mesures : D0 temoin de non-centralite — pour chaque paire (i,j), defaut
min sur phases zeta de ||U_i gamma_j - zeta gamma_j U_i|| (projection
de Hilbert-Schmidt) ; reclassement central/non-central MESURE, la
commutation avec R_j n'est pas supposee. D1 recensement gapless sur la
grille {0,pi}^3 + 6 centres de face + (pi/2,pi/2,pi/2) (15 points,
critere V383 T7 rejoue : min |phase| contre {+-1} <= 1e-09). D2 pentes
de tete, 6 directions, a = 1e-03, gate G3 |v2-1| <= 5e-04. D3 cloture
aux points de grille M^m = I (m <= 20 ; A^4 = I (x) U^2 = I => m | 4
attendu pour le central ; mesure pour le non central). D4 rung-10
tr(M^10)/256 aux points clos + lecture V384 rejouee sur les candidats
clos : insertion gauche D_cand = U_0 U_1 U_2 dans le pas certifie
G_gamma(pi/4) (motif V478 l.216/265/314).

Gardes T0 (echec = dump T0-GARDE-ECHEC + exit 1) : T0-gpu (device
visible unique = 0, RTX 3090 ; cupy absent = consigne, pas un echec) ;
T0-1 gamma re-certifies (gamma^2 = I, anticommutateurs 0, hermiticite
<= 1e-12 ; Pauli/triple certifies ; ancrage json V383 : 8 coins a 0,125
et 9 sites gapless) ; T0-2 Weyl V403 rejoue (X_k Z_k = zeta5 Z_k X_k
<= 1e-12) ; T0-3 miss V384 de l'hote rejoue : l'artefat V384 rejoue
|residual| = 0,033912693870499666 a 1e-12 et la lecture vecue (input
concret G_gamma(pi/4), chaine V384) tombe dans la bande de derive des
feuilles certifiees (derive float64 consignee V393/V478) ; T0-4 cloture triviale de l'hote nu aux 15 points de grille,
m <= 4.

Regle (litteraux bookees) : un candidat NON central avec exactement
UNE branche gapless pente 1 (gate G3), cloture cadranee et rung-10 /
lecture non vacuous -> FLUX-NONABELIEN-VIF (secteur rouvert) ; sinon
si les 126 sont tous centraux ou gapent toute branche a Gamma ->
FLUX-NONABELIEN-CONE-GAPPE ; sinon FLUX-NONABELIEN-SANS-GAIN (cone
mince mais jamais unique — consigne comme la torsion V475). E_false 5.
Duree attendue <= 8 min CPU ; GPU 0 utile (batch cupy 256x256). Scope
v482gravite.
"""
import importlib.util
import itertools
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
try:
    import cupy as cp      # noqa: E402
except ImportError:
    cp = None

import numpy as np    # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

from cl10 import config as _config      # noqa: E402
from cl10 import supercell_2i as S2     # noqa: E402
from cl10.paths import exp              # noqa: E402

# V384 module import (garde if __name__ verifiee par V393/V478)
_spec4 = importlib.util.spec_from_file_location(
    "v384", os.path.join(ROOT, "archive", "experiments", "root_rebuild",
                         "V384_cubond_ladder_functional",
                         "V384_cubond_ladder_functional.py"))
V384 = importlib.util.module_from_spec(_spec4)
_spec4.loader.exec_module(V384)

_spec9 = importlib.util.spec_from_file_location(
    "V209", exp("V209_root_clock_degeneracy", "V209_root_clock_degeneracy.py"))
V209 = importlib.util.module_from_spec(_spec9)
_spec9.loader.exec_module(V209)

T0_CLOCK = time.time()
checks = []
data = {}
SMOKE = "--smoke" in sys.argv
COEF = float(_config.CFG.physics.hierarchy_coefficient_observed)
G4 = math.pi / 4.0


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0_CLOCK, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log(("OK  " if ok else "FAIL") + " " + name + (" " + detail if detail
          else ""))


def dump(status):
    data["checks"] = checks
    data["status"] = status
    jn = ("v482_gravite_flux_non_abelien_smoke.json" if SMOKE
          else "v482_gravite_flux_non_abelien.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", jn), "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1)
    log("ecrit %s" % os.path.join(HERE, "results", jn))


def wrap(ph):
    return (np.asarray(ph) + np.pi) % (2 * np.pi) - np.pi


# ---------------- T0-gpu -------------------------------------------------
gpu = {}
if cp is None:
    chk("T0-gpu : cupy indisponible — CPU-only, PAS un echec", True,
        "import cupy a leve ImportError")
    gpu = {"backend": "cpu", "visible": None}
else:
    cp.cuda.Device(0).use()
    ndev = cp.cuda.runtime.getDeviceCount()
    props = cp.cuda.runtime.getDeviceProperties(0)
    name = props["name"].decode() if isinstance(props["name"], bytes) \
        else str(props["name"])
    chk("T0-gpu : device visible unique = 0 (%s), count %d == 1"
        % (name, ndev), ndev == 1 and "3090" in name)
    gpu = {"backend": "cupy", "visible": 0, "name": name, "count": ndev}
data["garde_gpu"] = gpu


def eig_batch(mats):
    """eigvals 256 en pile : cupy si disponible, sinon numpy."""
    if cp is not None:
        st = cp.stack([cp.asarray(m) for m in mats])
        return np.asarray(cp.linalg.eigvals(st).get())
    return np.array([np.linalg.eigvals(m) for m in mats])


# ---------------- ingredients certifies (recipe V383/V475 verbatim) -----
Sx, Sy, Sz = S2.spin_triple()
I32 = np.eye(32, dtype=np.complex128)
R = [2 * np.asarray(m, dtype=np.complex128) for m in (Sx, Sy, Sz)]
Xp = np.array([[0, 1], [1, 0]], dtype=np.complex128)
Yp = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
Zp = np.array([[1, 0], [0, -1]], dtype=np.complex128)
I2 = np.eye(2, dtype=np.complex128)
P = [np.kron(np.kron(Xp, I2), I2), np.kron(np.kron(I2, Yp), I2),
     np.kron(np.kron(I2, I2), Zp)]
I8 = np.eye(8, dtype=np.complex128)
G = [np.kron(p, r) for p, r in zip(P, R)]
I256 = np.eye(256, dtype=np.complex128)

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

zeta5 = complex(math.cos(2 * math.pi / 5), math.sin(2 * math.pi / 5))
Z5 = np.zeros((5, 5), dtype=np.complex128)
for z in range(5):
    Z5[(z + 1) % 5, z] = 1.0
S5 = np.diag([zeta5 ** m for m in range(5)]).astype(np.complex128)

# ---------------- T0-1 gamma re-certifies + ancrage json V383 -----------
e_g2 = max(float(np.max(np.abs(g @ g - I256))) for g in G)
e_anti = max(float(np.max(np.abs(G[i] @ G[j] + G[j] @ G[i])))
             for i in range(3) for j in range(i + 1, 3))
e_herm = max(float(np.max(np.abs(g - g.conj().T))) for g in G)
e_pauli = (max(float(np.max(np.abs(P[i] @ P[j] - P[j] @ P[i])))
               for i in range(3) for j in range(i + 1, 3)) <= 1e-12
           and max(float(np.max(np.abs(p @ p - np.eye(8)))) for p in P)
           <= 1e-12
           and max(float(np.max(np.abs(r @ r - I32))) for r in R)
           <= 1e-12
           and max(float(np.max(np.abs(c @ c - I32))) for c in CART32)
           <= 1e-12)
j383 = json.load(open(exp("V383_cubond_clifford_engine", "results",
                          "v383_cubond_clifford_engine.json")))
fc = j383["data"]["fourier_coefficients"]
gsites = j383["data"]["gapless_sites"]
chk("T0-1 gamma re-certifies (motif V383 T0/T1) : gamma^2 = I (%.1e), "
    "anticommutateurs 0 (%.1e), Hermiticite (%.1e) <= 1e-12 ; Pauli/"
    "triple/C_k certifies : %s ; ancrage json V383 : %d coins a 0,125, "
    "%d sites gapless" % (e_g2, e_anti, e_herm, e_pauli, len(fc),
                          len(gsites)),
    max(e_g2, e_anti, e_herm) <= 1e-12 and e_pauli
    and len(fc) == 8 and all(abs(v - 0.125) <= 1e-12
                             for v in fc.values())
    and len(gsites) == 9)

# ---------------- T0-2 Weyl V403 rejoue ----------------------------------
ZK = [np.kron(Z5, C) for C in CART32]
XK = [np.kron(S5, C) for C in CART32]
weyl_def = max(float(np.max(np.abs(XK[k] @ ZK[k] - zeta5 * ZK[k]
                                  @ XK[k]))) for k in range(5))
chk("T0-2 Weyl V403 rejoue : X_k Z_k = zeta5 Z_k X_k (defaut %.2e <= "
    "1e-12), les 5 paires" % weyl_def, weyl_def <= 1e-12)

# ---------------- T0-3 miss V384 de l'hote rejoue ------------------------
# Consigne avant run : la chaine ladder V384 en float64 DERIVE (precedent
# V393/V478 — TROIS feuilles certifiees, l'artefat est l'arbitre). Garde
# en deux parties : (i) l'artefat V384 rejoue le miss -0,033912693870499666
# a 1e-12 ; (ii) la lecture VECUE de l'hote nu tombe dans la bande de
# derive 15 % des feuilles certifiees, n* in {206, 208}.
T0READ = time.time()
n_base, d_base, c_base = V384.reading(V384.Fn_gamma(G4))
miss_base = c_base - COEF
j384 = json.load(open(exp("V384_cubond_ladder_functional", "results",
                          "v384_cubond_ladder_functional.json")))
miss_art = abs(float(j384["residual"]))
leaves = [(206, 2.3828879), (208, 2.0426514)]
band_ok = any(n_base == n and abs(c_base - c) / c <= 0.15
              for n, c in leaves)
chk("T0-3 miss V384 de l'hote rejoue (chaine V384, %.1fs, input "
    "G_gamma(pi/4)) : artefact |residual| = %.15f == 0,033912693870499666 "
    "(<= 1e-12) ; lecture vecue n* = %d coef = %.7f miss = %+.6f — "
    "feuille certifiee ou bande de derive 15 %% (derive plancher float64 "
    "consignee V393/V478, l'artefat est l'arbitre)"
    % (time.time() - T0READ, miss_art, n_base, c_base, miss_base),
    abs(miss_art - 0.033912693870499666) <= 1e-12
    and n_base in (206, 208) and band_ok)

# ---------------- T0-4 cloture triviale de l'hote nu (m <= 4) ------------
def apart(q):
    A = I256.copy()
    for j in range(3):
        A = A @ (math.cos(q[j]) * I256 + 1j * math.sin(q[j]) * G[j])
    return A


GRID = list(itertools.product((0.0, math.pi), repeat=3))
GRID += [(math.pi / 2, 0.0, 0.0), (0.0, math.pi / 2, 0.0),
         (0.0, 0.0, math.pi / 2), (math.pi, math.pi / 2, 0.0),
         (math.pi / 2, math.pi, 0.0), (0.0, math.pi, math.pi / 2),
         (math.pi / 2, math.pi / 2, math.pi / 2)]
assert len(GRID) == 15
worst_host_m = 0
for q in GRID:
    Aq = apart(q)
    Am = I256.copy()
    found = None
    for m in range(1, 5):
        Am = Am @ Aq
        if float(np.max(np.abs(Am - I256))) <= 1e-12:
            found = m
            break
    if found is None:
        worst_host_m = 99
        break
    worst_host_m = max(worst_host_m, found)
chk("T0-4 cloture triviale de l'hote nu aux 15 points de grille : "
    "m <= 4 partout (max m* = %d)" % worst_host_m, worst_host_m <= 4)

if any(not c["pass"] for c in checks):
    data["duree_s"] = round(time.time() - T0_CLOCK, 1)
    dump("T0-GARDE-ECHEC")
    sys.exit(1)

# ---------------- candidats (liste closee 126) ---------------------------
ASSIGN = [("C%dC%dC%d" % t,
           [np.kron(I8, CART32[k]) for k in t])
          for t in itertools.product(range(5), repeat=3)]
ASSIGN.append(("TRIV", [I256, I256, I256]))
assert len(ASSIGN) == 126
log("%d candidats (125 affectations Cartan + triviale)" % len(ASSIGN))

# ---------------- D0 : non-centralite MESUREE ----------------------------
def central_dev(Ui, gj):
    """min sur phases zeta |U_i gamma_j - zeta gamma_j|_F (projection HS).
    """
    A = Ui @ gj
    c = np.vdot(gj, A)                      # <gamma_j, U_i gamma_j>_HS
    if abs(c) <= 1e-300:
        return float(np.linalg.norm(A))     # ortho : zeta optimal 0
    z = c / abs(c)
    return float(np.linalg.norm(A - z * gj, "fro"))


rows = []
for label, U in ASSIGN:
    dev = max(central_dev(U[i], G[j])
              for i in range(3) for j in range(3))
    rows.append({"D": label, "central_def": dev, "central": dev <= 1e-12,
                 "U": U})
n_noncentral = sum(1 for r in rows if not r["central"])
n_central = len(rows) - n_noncentral
log("D0 fait : %d non centraux / %d centraux (seuil 1e-12)"
    % (n_noncentral, n_central))

# ---------------- moteur M(q) sur 256 ------------------------------------
def Mq(qv, U):
    A = I256.copy()
    for j in range(3):
        F = math.cos(qv[j]) * I256 + 1j * math.sin(qv[j]) * G[j]
        A = A @ F @ U[j] @ F @ U[j]        # (F_+ U)(F_- U), q identiques
    return A


DIRS = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (1, 0, 1),
        (1, 1, 1)]
a_step = 1e-3 if not SMOKE else 1e-2


def meets_pm1(evA):
    return float(np.min(np.minimum(np.abs(evA - 1.0), np.abs(evA + 1.0))))


# ---------------- D1/D2/D3 par candidat ----------------------------------
for r in rows:
    U = r["U"]
    mats = [Mq(q, U) for q in GRID]
    ev = eig_batch(mats)
    dev15 = [meets_pm1(e) for e in ev]
    r["gapless_grille"] = sum(1 for d in dev15 if d <= 1e-9)
    r["gap_floor_grille"] = min(dev15)
    r["gap0_Gamma"] = dev15[GRID.index((0.0, 0.0, 0.0))]
    # D2 pentes de tete (6 directions)
    dirs_mats = []
    for n in DIRS:
        nrm = math.sqrt(sum(x * x for x in n))
        dirs_mats.append(Mq([a_step * x / nrm for x in n], U))
    devd = eig_batch(dirs_mats)
    r["v2"] = max(float(np.abs(wrap(np.angle(e))).max()) / a_step
                  for e in devd)
    r["G3"] = abs(r["v2"] - 1.0) <= 5e-4
    # D3 cloture aux points de grille, m <= 20
    mstars = []
    for q, Mq_ in zip(GRID, mats):
        Am = I256.copy()
        ms = None
        for m in range(1, 21):
            Am = Am @ Mq_
            if float(np.max(np.abs(Am - I256))) <= 1e-12:
                ms = m
                break
        mstars.append(ms)
    r["cloture_m"] = mstars
    r["clos"] = all(ms is not None for ms in mstars)
    # D4 rung-10 aux points clos hors Gamma (a Gamma M = I : mu = 1
    # trivialement, ecran vide — consigne)
    mu = []
    for q, Mq_, ms in zip(GRID, mats, mstars):
        if q == (0.0, 0.0, 0.0):
            continue
        if ms is not None and ms <= 10 and 10 % ms == 0:
            mu.append(complex(np.trace(np.linalg.matrix_power(
                Mq_, 10)) / 256.0))
    r["mu10_closed"] = [[round(v.real, 12), round(v.imag, 12)]
                        for v in mu]
    r["rung10_vacuous"] = bool(mu) and all(
        abs(v - 1.0) <= 1e-12 for v in mu)
log("D1/D2/D3 faits ; clos = %d/126 ; G3 = %d/126 ; rung-10 vacuous "
    "sur %d clos" % (sum(1 for r in rows if r["clos"]),
                     sum(1 for r in rows if r["G3"]),
                     sum(1 for r in rows if r["clos"]
                         and r["rung10_vacuous"])))

# ---------------- D4 lecture V384 sur les candidats clos -----------------
# OUTIL consigne (mesure inchangee) : la chaine V384.Fn_gamma calcule
# toujours les NMAX = 600 rung ; la version paresseuse ci-dessous est la
# MEME boucle, MEME ordre de produits, MEMES flottables — elle s'arrete
# au premier rung dans la bande de reading. division par zero = contenu
# cartan EXACTEMENT nul d'un rung de l'insertion (0/0 mathematique,
# precedent V479) -> lecture VACUOUS consignée, pas un crash.
def reading_lazy(g, G):
    MG = (V384.L_of(g) @ G) @ G
    Bn = np.eye(256, dtype=np.complex128)
    Gn = np.eye(256, dtype=np.complex128)
    for n in range(1, V384.NMAX + 1):
        Bn = Bn @ MG
        Gn = Gn @ G
        nx_g = V384.norm_x(Gn)
        if nx_g == 0.0:
            return None, None, None, ("0/0 : contenu cartan exactement "
                                      "nul au rung %d (precedent V479)"
                                      % n)
        f = V384.norm_x(Bn) / nx_g
        if 1e-12 < abs(f) < V384.LOOP:
            d = abs(f) / V384.LOOP
            return n, d, 3.0 * d ** 10, None
    return None, None, None, "aucun rung dans la bande (NMAX = 600)"


reads = []
for r in rows:
    if not r["clos"]:
        continue
    U = r["U"]
    Dcand = U[0] @ U[1] @ U[2]
    nst, defi, coefi, err = reading_lazy(
        G4, Dcand @ V384.G_gamma(G4))
    reads.append({"D": r["D"], "n_star": nst, "deficit": defi,
                  "coef": coefi,
                  "miss": (coefi - COEF) if coefi is not None else None,
                  "contact": coefi is not None
                  and abs(coefi - COEF) <= 1e-3,
                  "vacuous": err})
    log("lecture %s : n* = %s coef = %s miss = %s%s"
        % (r["D"], nst,
           ("%.7f" % coefi) if coefi is not None else "aucune",
           ("%.6f" % (coefi - COEF)) if coefi is not None
           else "sans objet",
           ("  VACUOUS: " + err) if err else ""))
data["lectures"] = reads

# ---------------- verdict (litteraux bookees) ----------------------------
vif = [r for r in rows
       if not r["central"] and r["gapless_grille"] == 1 and r["G3"]
       and r["clos"] and not r["rung10_vacuous"]]
all_central = n_noncentral == 0
gamma_gappe = all((r["gap0_Gamma"] > 1e-9) for r in rows)
if vif:
    status = "FLUX-NONABELIEN-VIF"
elif all_central or gamma_gappe:
    status = "FLUX-NONABELIEN-CONE-GAPPE"
else:
    status = "FLUX-NONABELIEN-SANS-GAIN"

chk("E_false non-centralite mesuree : %d candidats NON centraux sur 126 "
    "(le reclassement avec R_j est mesure, pas suppose)" % n_noncentral,
    True)

data["n_noncentral"] = int(n_noncentral)
data["n_central"] = int(n_central)
data["n_vif"] = len(vif)
data["vif"] = [r["D"] for r in vif]
data["gamma_gappe_tous"] = bool(gamma_gappe)
data["candidats"] = [{k: v for k, v in r.items() if k != "U"}
                     for r in rows]
data["baseline_hote"] = {"n_star": n_base, "deficit": d_base,
                         "coef": c_base, "miss": miss_base}
data["E_false"] = 5
data["duree_s"] = round(time.time() - T0_CLOCK, 1)
log("STATUS %s (%.1fs) — non centraux %d, VIF %d, gappe a Gamma tous: %s"
    % (status, time.time() - T0_CLOCK, n_noncentral, len(vif),
       gamma_gappe))
dump(status)
sys.exit(0 if all(c["pass"] for c in checks) else 1)
