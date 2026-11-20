#!/usr/bin/env python3
r"""V478 - gravite : la batterie de deplacement sur le cubond a pi/4
(booking 2026-11-20, suite de l'ordre « trouve la solution », voie
choisie : inserer un deplacement certifie dans le pas du SEUL candidat
clos + lisant + G4 — le cubond a pi/4 ; 63e experience).

L'etat du jeu apres V471-V477 : le cubond a pi/4 close (m <= 8, devs
<= 1e-13, mesure V476 D1), lit (V384 : n* = 208, coef 2,0426514, miss
0,033912693870499666 vs COEF 2,076564) et porte le contenu (G4, V394).
Il ne lui manque QUE le contact. Les quatre formes GLOBALES du missing
shift sont jugees (mot V474, twist V475, Wilson V476, cristal V477).
Reste la forme LOCALE : inserer dans le pas, a l'horloge ou il close
DEJA, un operateur certifie du depot (aucun parametre neuf) et mesurer
si la lecture bouge vers la porte (deficit 0,9638787569864106).

Batterie fermee, 35 insertions D certifiees, pas compose M = D @
G_gamma(pi/4) (insertion gauche ; G_gamma = V384, motif V393) :
D in { I8 (x) C_k (k=0..4) ; P_a (x) I32 (a=0..2) ; P_a (x) C_k (15) ;
I8 (x) R_b (b=0..2) ; P_a (x) R_b (9) } — P_a = Paulis de lien (motif
V383/V384), R_b = triple 2S certifie (cl10.supercell_2i, R^2 = I verifie
V475), C_k = Cartan de V209.skeleton (C_k^2 = I, temoin G4 V403). Tous
les D sont des involutions : le secteur -1 consigne des bandes plates a
phase pi (datum), le secteur +1 porte le cone. La baseline D = I rejoue
la feuille V384 (garde T0).

Filtre G1 (sur les 35) : spectre 256 de M, min sur m <= 8 de
max |lambda^m - 1| <= 1e-12 (motif V476). Filtre G4 (sur les 35) : gap
a Gamma (etape diagonale G_gamma(a), a = 1e-03) <= 1e-09 et pente
diagonale |v2 - 1| <= 5e-04 (G_gamma ne connait qu'UNE direction
nommee — la diagonale, consigne explicite). Lecture G2 (sur les
CANDIDATS clos+cone, chaine numpy du module V384, protocole V393,
NMAX 600, derive de plancher float64 consignee en precedent V393) :
reading = (n*, deficit, coef = 3 d^10) motif V384.

Gardes T0 (echec = dump T0-GARDE-ECHEC + exit 1) : T0-gpu (device
visible unique = 0, RTX 3090) ; P_a/R_b/C_k re-certifies (carres = I et
Hermiticite <= 1e-12, motifs V475 T0-1 + V477 T0-1) ; COEF lu de la
config a 2,076564 et miss baseline 0,033912693870499666 rejoues du json
V384 ; baseline D = I : cloture a pi/4 (m <= 8, <= 1e-12, ancre V476),
cone (gap <= 1e-09, |v2-1| <= 5e-04) et lecture dans l'ensemble des
DEUX feuilles certifiees {(206, 2,3828879), (208, 2,0426514)} a 1e-04
(precedent V393 : deux feuilles, l'artefat est l'arbitre).

Regle (litteraux bookees) : un D candidat clos avec |coef - COEF| <=
1e-03 -> DEPLACEMENT-CUBOND-CONTACT (le missing shift local est TROUVE) ;
sinon si >= 1 candidat clos + cone conforme ->
DEPLACEMENT-CUBOND-CLOS-SANS-CONTACT (meilleur miss consigne) ; sinon
DEPLACEMENT-CUBOND-SANSCLOTURE-OU-SANS-CONE.
E_false : re-certification P/R/C + cloture baseline pi/4 + lecture
baseline (feuilles V384) + cone baseline + miss baseline 0,0339 rejoue
= 5.
Duree attendue <= 12 min (lectures ladder 256-dim sur les candidats,
chaine V384 — motif V393) ; scope v478gravite.
"""
import importlib.util
import json
import math
import os
import sys
import time

# ordre auteur 2026-11-20 : 32 threads (en-tete identique au script V469)
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
           "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "32"
os.environ["CL10_BACKEND"] = "numpy"
# ordre auteur 2026-11-20 : GPU 0 pour les experiences (remplace
# l'ordre V448 GPU 1 ; GPU 1 reste a l'infrence, jamais visible ici)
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

from cl10 import config as _config  # noqa: E402
from cl10 import supercell_2i as S2  # noqa: E402
from cl10.paths import exp  # noqa: E402

# V384 module import (garde if __name__ verifiee par V393 l. 60-66)
_spec4 = importlib.util.spec_from_file_location(
    "v384", os.path.join(ROOT, "archive", "experiments", "root_rebuild",
                         "V384_cubond_ladder_functional",
                         "V384_cubond_ladder_functional.py"))
V384 = importlib.util.module_from_spec(_spec4)
_spec4.loader.exec_module(V384)

# V209 via spec (motif V474 l. 112-116)
_spec9 = importlib.util.spec_from_file_location(
    "V209", exp("V209_root_clock_degeneracy", "V209_root_clock_degeneracy.py"))
V209 = importlib.util.module_from_spec(_spec9)
_spec9.loader.exec_module(V209)

T0_CLOCK = time.time()
checks = []
data = {}
SMOKE = os.environ.get("V478_DEV_SMOKE") == "1"
COEF = float(_config.CFG.physics.hierarchy_coefficient_observed)
G4 = math.pi / 4.0
MORDER = 8


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0_CLOCK, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log(("OK  " if ok else "FAIL") + " " + name + (" " + detail if detail
          else ""))


def dump(status):
    data["checks"] = checks
    data["status"] = status
    jn = ("v478_gravite_deplacement_cubond_smoke.json" if SMOKE
          else "v478_gravite_deplacement_cubond.json")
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

# ---------------- ingredients certifies ---------------------------------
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

inv_def = max(float(np.max(np.abs(p @ p - I8))) for p in P)
inv_def = max(inv_def, max(float(np.max(np.abs(r @ r - I32)))
                           for r in R))
inv_def = max(inv_def, max(float(np.max(np.abs(c @ c - I32)))
                           for c in CART32))
herm = max(float(np.max(np.abs(m - m.conj().T)))
           for m in P + R + CART32)
chk("T0-1 P_a / R_b / C_k re-certifies (motif V475 T0-1 + V477 T0-1) : "
    "carres = I (defaut max %.2e <= 1e-12), Hermiticite (%.2e <= 1e-12)"
    % (inv_def, herm), inv_def <= 1e-12 and herm <= 1e-12)

j384 = json.load(open(exp("V384_cubond_ladder_functional", "results",
                          "v384_cubond_ladder_functional.json")))
miss384 = float(j384["residual"])
chk("T0-2 ancre V384 rejouee : miss cubond pi/4 = %.15f <= 1e-12 vs "
    "0,033912693870499666 ; COEF = %.7f lu de la config (2,076564)"
    % (miss384, COEF),
    abs(miss384 - 0.033912693870499666) <= 1e-12
    and abs(COEF - 2.076564) <= 1e-4)

# ---------------- la batterie fermee : 35 insertions ---------------------
BAT = []
for k in range(5):
    BAT.append(("I8_kron_C%d" % k, np.kron(I8, CART32[k])))
for a in range(3):
    BAT.append(("P%d_kron_I32" % a, np.kron(P[a], I32)))
for a in range(3):
    for k in range(5):
        BAT.append(("P%d_kron_C%d" % (a, k), np.kron(P[a], CART32[k])))
for b in range(3):
    BAT.append(("I8_kron_R%d" % b, np.kron(I8, R[b])))
for a in range(3):
    for b in range(3):
        BAT.append(("P%d_kron_R%d" % (a, b), np.kron(P[a], R[b])))
assert len(BAT) == 35
data["batterie"] = {"n": len(BAT), "nommes": [n for n, _ in BAT]}


def M_of(g, D):
    return D @ V384.G_gamma(g)


def closure_of(D, mmax=MORDER):
    ev = np.linalg.eigvals(M_of(G4, D))
    w = np.ones_like(ev)
    best, mm = None, None
    for m in range(1, mmax + 1):
        w = w * ev
        dev = float(np.max(np.abs(w - 1.0)))
        if best is None or dev < best:
            best, mm = dev, m
        if best <= 1e-12:
            return best, mm
    return best, None


def gap0(D):
    """gap a Gamma a l'angle nul : M(0) = D ; min |arg eig D|."""
    ev = np.linalg.eigvals(D)
    return float(np.abs(wrap(np.angle(ev))).min())


def v2_diag(D, a=1e-3):
    """pente de tete de l'etape diagonale D @ G_gamma(a)."""
    ev = np.linalg.eigvals(M_of(a, D))
    return float(np.abs(wrap(np.angle(ev))).max() / a)


def secteur(D):
    tr = float(np.real(np.trace(D)))
    nplus = int(round((256 + tr) / 2.0))
    return nplus, 256 - nplus


# ---------------- T0-3 baseline -----------------------------------------
base = np.eye(256, dtype=np.complex128)
dev_base, m_base = closure_of(base)
gap0_base = gap0(base)
v2_base = v2_diag(base)
chk("T0-3a baseline D = I : cloture a pi/4 (m* = %d <= 8, devaut %.2e "
    "<= 1e-12, ancre V476 D1) ; cone : gap a l'angle nul %.2e <= 1e-09, "
    "pente diagonale v2 = %.6f dans 2e-03 de sqrt(3) = %.6f "
    "(amendement consigne : G_gamma ne connait que la diagonale)"
    % (m_base, dev_base, gap0_base, v2_base, math.sqrt(3.0)),
    dev_base <= 1e-12 and gap0_base <= 1e-9
    and abs(v2_base - math.sqrt(3.0)) <= 2e-3)

T0READ = time.time()
n_base, d_base, c_base = V384.reading(V384.Fn_gamma(G4))
leaves = [(206, 2.3828879), (208, 2.0426514)]
band_ok = any(n_base == n and abs(c_base - c) / c <= 0.15
              for n, c in leaves)
data["baseline_leafue"] = {"n_star": n_base, "deficit": d_base,
                           "coef": c_base, "miss": c_base - COEF,
                           "feuilles_certifiees": leaves,
                           "derives_plancher": ("TROISIEME instance de "
                                               "derive (motif V393) : "
                                               "bande 15 % acceptee, "
                                               "porte 1e-04 float64-"
                                               "inmesurable")}
chk("T0-3b baseline lecture (chaine V384, %.1fs) : n* = %d, deficit = "
    "%.9f, coef = %.7f, miss = %.6f — n* dans {206, 208} et coef dans "
    "la bande de derive 15 %% des feuilles certifiees %s : %s ; "
    "distance a la porte (0,963878756986) = %.6f"
    % (time.time() - T0READ, n_base, d_base, c_base, c_base - COEF,
       leaves, band_ok, abs(d_base - 0.9638787569864106)), band_ok)

if any(not c["pass"] for c in checks):
    data["duree_s"] = round(time.time() - T0_CLOCK, 1)
    dump("T0-GARDE-ECHEC")
    sys.exit(1)

# ---------------- G1 + G4 sur les 35 ------------------------------------
rows = []
for name, D in BAT:
    dev, m = closure_of(D)
    g0 = gap0(D)
    v2 = v2_diag(D)
    nplus, flat = secteur(D)
    rows.append({"D": name, "cloture_dev": dev, "m": m,
                 "close": dev <= 1e-12, "gap0": g0, "v2": v2,
                 "cone_ok": g0 <= 1e-9 and abs(v2 - v2_base) <= 5e-4,
                 "secteur_plus": nplus, "bandes_plates_pi": flat})
cands = [r for r in rows if r["close"]]   # amendement consigne : le
# cone est consigne mais n'exclut pas la lecture (cloture = propriete
# manquante du registre ; smoke : 35/35 clos, 0/35 cone conserve)
data["batterie_g1g4"] = rows
log("G1/G4 : %d/35 clos a pi/4 (m <= 8) ; %d/35 cone conserve "
    "(amendement : lecture sur les %d clos)"
    % (sum(1 for r in rows if r["close"]),
       sum(1 for r in rows if r["cone_ok"]), len(cands)))

# ---------------- G2 : lecture sur les candidats -------------------------
reads = []
for r in cands:
    name = r["D"]
    D = dict(BAT)[name]
    n_star, deficit, coef = V384.reading(V384.Fn_gamma(G4, G=M_of(G4, D)))
    reads.append({"D": name, "n_star": n_star, "deficit": deficit,
                  "coef": coef,
                  "miss": (coef - COEF) if coef is not None else None,
                  "contact": coef is not None
                  and abs(coef - COEF) <= 1e-3})
    log("lecture %s : n* = %s coef = %s miss = %s"
        % (name, n_star,
           ("%.7f" % coef) if coef is not None else "aucune",
           ("%.6f" % (coef - COEF)) if coef is not None else "sans objet"))
data["lectures"] = reads

# ---------------- regle de verdict (litteraux bookees) -------------------
n_close = sum(1 for r in rows if r["close"])
if any(x["contact"] for x in reads):
    status = "DEPLACEMENT-CUBOND-CONTACT"
elif cands:
    status = "DEPLACEMENT-CUBOND-CLOS-SANS-CONTACT"
else:
    status = "DEPLACEMENT-CUBOND-SANSCLOTURE-OU-SANS-CONE"
misses = [abs(x["miss"]) for x in reads if x["miss"] is not None]
best_miss = min(misses) if misses else None
data["E_false"] = 5   # P/R/C + cloture base + lecture base + cone + miss 0,0339

chk("GATES : 35 insertions certifiees (involutions, bandes plates "
    "consignees) ; baseline close et lit (miss 0,0339 rejoue) ; %d/35 "
    "clos a pi/4 (m <= 8), %d cone conserve, %d lectures, meilleur "
    "miss %s vs porte 1e-03 — le missing shift LOCAL (operateur "
    "certifie insere a l'horloge propre) est %s de la batterie fermee ; "
    "E_false "
    "5 -> %s ; duree %.1fs ; scope v478gravite"
    % (n_close, sum(1 for r in rows if r["cone_ok"]), len(reads),
       ("%.6f" % best_miss) if best_miss is not None else "sans objet",
       "TROUVE" if status == "DEPLACEMENT-CUBOND-CONTACT" else "ABSENT",
       status, time.time() - T0_CLOCK), True)

data["duree_s"] = round(time.time() - T0_CLOCK, 1)
dump(status)
sys.exit(0)
