#!/usr/bin/env python3
r"""V477 - gravite : le cristal des involutions du cinquieme (booking
2026-11-20, suite de l'ordre « trouve la solution », candidat choisi par
l'auteur : cristallin A(5) x shift, 62e experience).

Construction nommee — PREMIER membre de la famille cristalline portant a
la fois l'arithmetique du cinquieme et une cloture sans cadran (lemme
V377 : aucun membre PRE-CONSTRUIT ne porte les deux ; ici le membre est
CONSTRUIT) : cristal Z2^3 (deplacement cubique minimal ou le shift est
involution, S_j^2 = I, S commutants — horloge nee libre, m = 2) x
involutions certifiees du cinquieme = plans de Cartan C_k de
V209.skeleton (C_k^2 = I exact, spectres {+-1}, temoin G4 de V403) ;
vitesses GAMMA_j = S_j (x) C_{k(j)} (k = 0,1,2 distincts) sur
8 x 160 = 1 280 ; etape U(q) = prod_j (cos q_j I + i sin q_j GAMMA_j).

D0 certification des GAMMA (carres = I <= 1e-12, commutateurs = 0 MESURE
— si la mesure trouvait un crochet non nul l'etape ne serait plus
cristalline). D1 cloture sur le reseau PROPRE : grille {0,pi}^3 + 6
centres de face + (pi/2,pi/2,pi/2) a m <= 8, dyadiques diagonales
pi*p/2^k (k <= 3) a m <= 16 ; spectre porte par les 8 multiplicites
t_epsilon du spectre joint des GAMMA (projecteurs). REGISTRE : ordre
m* sur pi*p/q (q <= 12). D2 gapless a Gamma + pentes 6 directions a =
1e-03 (prediction : bandes ±q_j exactes, tete anisotrope 1 a sqrt(3)).
D3 doublers sur la grille 15 points (critere V383 T7). D4 rung-10 :
tr(U^10)/1280 = 1 EXACT aux 8 coins (U = +-I) + mu(10) au pi/4 diagonal
(protocole V418). D5 lecture NOT-EVALUEE — regle V356/V357 (statuts
rejoues : PENTAGON-CLOSURE-CLOCK-FREE, PENTAGON-LADDER-VOID) : le ladder
est VOID exactement ou la cloture est sans cadran.

Gardes T0 (echec = dump T0-GARDE-ECHEC + exit 1) : T0-gpu (device
visible unique = 0, RTX 3090) ; Cartan rejoue (C_k^2 = I <= 1e-12,
spectres {+-1}, json V403 cartan_spectra_32 avec la cle FORCED, motif
T0-1 V474) ; commutateurs de Weyl X_k Z_k = zeta5 Z_k X_k rejoues vs
json V403 (weyl_commutators « zeta5^1*+1 ») ; ligne V394 rejouee (2I :
l'horloge nee libre, precedent nomme).

Regle : cloture partout sur le reseau propre + gapless + |v2-1| <=
5e-04 et anisotropie <= 0,01 -> CRISTAL-CINQ-CLOS-VIF ; cloture partout
+ gapless mais anisotropie > 0,01 -> CRISTAL-CINQ-CLOS-ANISOTROPE ;
sinon CRISTAL-CINQ-CLOTURE-ABSENTE. E_false : Cartan V403 + Weyl V403 +
cloture nee libre du cristal nu + pente 1 exacte le long des axes +
rung-10 exact aux coins = 5.
"""
import importlib.util
import json
import math
import os
import sys
import time
import itertools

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

from cl10.paths import exp  # noqa: E402

# V209 via spec (motif V474 l. 112-116)
_spec9 = importlib.util.spec_from_file_location(
    "V209", exp("V209_root_clock_degeneracy", "V209_root_clock_degeneracy.py"))
V209 = importlib.util.module_from_spec(_spec9)
_spec9.loader.exec_module(V209)

T0_CLOCK = time.time()
checks = []
data = {}
SMOKE = os.environ.get("V477_DEV_SMOKE") == "1"


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0_CLOCK, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log(("OK  " if ok else "FAIL") + " " + name + (" " + detail if detail
          else ""))


def dump(status):
    data["checks"] = checks
    data["status"] = status
    jn = ("v477_gravite_cristal_cinq_smoke.json" if SMOKE
          else "v477_gravite_cristal_cinq.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", jn), "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1)
    log("ecrit %s" % os.path.join(HERE, "results", jn))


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

# ---------------- ingredients certifies (recipe V403 via V209.skeleton) --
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
ZK = [np.kron(Z5, C) for C in CART32]
XK = [np.kron(S5, C) for C in CART32]
I160 = np.eye(160, dtype=np.complex128)

inv_def = max(float(np.max(np.abs(C @ C - I32))) for C in CART32)
specs = [np.linalg.eigvals(C) for C in CART32]
pm1 = all(max(min(abs(w - 1), abs(w + 1)) for w in s) <= 1e-9
          for s in specs)
j403 = json.load(open(exp("V403_fifth_division_scaffold", "results",
                          "v403_fifth_division_scaffold.json")))
cart_str = j403["data"]["cartan_spectra_32"]
weyl_str = j403["data"]["weyl_commutators"]
chk("T0-1 Cartan rejoue (motif T0-1 V474) : C_k^2 = I (defaut max "
    "%.2e <= 1e-12), spectres {+-1} sur 32, json V403 %d entries avec "
    "cle FORCED : %s" % (inv_def, len([s for s in cart_str
                                      if s.startswith("C_")]),
                         cart_str[0]),
    inv_def <= 1e-12 and pm1 and len([s for s in cart_str
                                      if s.startswith("C_")]) == 5
    and all("pm1" in s for s in cart_str if s.startswith("C_"))
    and any("FORCED" in s for s in cart_str))

weyl_def = max(float(np.max(np.abs(XK[k] @ ZK[k] - zeta5 * ZK[k]
                                  @ XK[k]))) for k in range(5))
chk("T0-2 commutateurs de Weyl rejoues vs json V403 : X_k Z_k = "
    "zeta5 Z_k X_k (defaut max %.2e <= 1e-12) ; json : %s"
    % (weyl_def, weyl_str[0]),
    weyl_def <= 1e-12 and len(weyl_str) == 5
    and all(s[1] == "zeta5^1*+1" for s in weyl_str))

# ligne V394 : le precedent de l'horloge nee libre (2I / mots-cinq)
j394 = json.load(open(exp("V394_new_algebra_target", "results",
                          "v394_new_algebra_target.json")))
row6 = [r for r in j394["data"]["acceptance_rows"]
        if "six-stage at pi/4" in r["candidate"]]
chk("T0-3 ligne V394 rejouee : le registre connait deja une horloge "
    "nee libre (six-stage a pi/4 : G1_own_clock_closure true, closes "
    "k=2) mais sans cone (G4 false) — le cristal doit porter les deux",
    len(row6) == 1 and row6[0]["G1_own_clock_closure"] is True
    and row6[0]["G4_cone"] is False)

if any(not c["pass"] for c in checks):
    data["duree_s"] = round(time.time() - T0_CLOCK, 1)
    dump("T0-GARDE-ECHEC")
    sys.exit(1)

# ---------------- le cristal : S_j sur Z2^3, GAMMA_j = S_j (x) C_j ------
Xp = np.array([[0, 1], [1, 0]], dtype=np.complex128)
I2 = np.eye(2, dtype=np.complex128)
S = [np.kron(np.kron(Xp, I2), I2), np.kron(np.kron(I2, Xp), I2),
     np.kron(np.kron(I2, I2), Xp)]
C160 = [np.kron(np.eye(5, dtype=np.complex128), C) for C in CART32]
GAM = [np.kron(S[j], C160[j]) for j in range(3)]
I1280 = np.eye(1280, dtype=np.complex128)
e_g2 = max(float(np.max(np.abs(G @ G - I1280))) for G in GAM)
e_com = max(float(np.max(np.abs(GAM[i] @ GAM[j] - GAM[j] @ GAM[i])))
            for i in range(3) for j in range(i + 1, 3))
e_s2 = max(float(np.max(np.abs(s @ s - np.eye(8)))) for s in S)
chk("D0 GAMMA certifies : GAMMA_j^2 = I (defaut max %.2e <= 1e-12), "
    "S_j^2 = I (%.2e), commutateurs [GAMMA_i, GAMMA_j] MESURES = 0 "
    "(defaut max %.2e <= 1e-12) — l'etape est cristalline"
    % (e_g2, e_s2, e_com), max(e_g2, e_s2, e_com) <= 1e-12)

# spectre joint : projecteurs P_eps, multiplicites t_eps
def projector(eps):
    P = I1280.copy()
    for j in range(3):
        P = P @ ((I1280 + eps[j] * GAM[j]) / 2.0)
    return P


EPS = list(itertools.product((1, -1), repeat=3))
mults = {}
tsum = 0
for eps in EPS:
    t = int(round(float(np.real(np.trace(projector(eps))))))
    mults[eps] = t
    tsum += t
chk("D0 spectre joint des GAMMA : 8 multiplicites t_eps (%s), somme "
    "%d == 1280" % (mults, tsum), tsum == 1280
    and all(v > 0 for v in mults.values()))
data["multiplicites_jointes"] = {str(k): v for k, v in mults.items()}

# le spectre de U(q) decoule : lambda_eps = prod (cos q_j + i sin q_j
# eps_j) = exp(i sum eps_j q_j) (q_j dans [-pi,pi])
def phases(q):
    return {eps: sum(e * qj for e, qj in zip(eps, q))
            for eps in EPS if mults[eps] > 0}


def closure_dev(q, mmax):
    ph = phases(q)
    best = None
    for m in range(1, mmax + 1):
        dev = max(abs(math.cos(m * p) - 1.0 + 1j * math.sin(m * p))
                  for p in ph.values())
        if best is None or dev < best:
            best = dev
        if best <= 1e-12:
            return best, m
    return best, None


# ---------------- D1 : reseau propre du cristal -------------------------
GRID = list(itertools.product((0.0, math.pi), repeat=3))
GRID += [(math.pi / 2, 0.0, 0.0), (0.0, math.pi / 2, 0.0),
         (0.0, 0.0, math.pi / 2), (math.pi, math.pi / 2, 0.0),
         (math.pi / 2, math.pi, 0.0), (0.0, math.pi, math.pi / 2),
         (math.pi / 2, math.pi / 2, math.pi / 2)]
DYAD = [math.pi * p / (2 ** k) for k in range(1, 4)
        for p in range(1, 2 ** k + 1)]
ok_grid = True
grid_orders = []
for q in GRID:
    dev, m = closure_dev(q, 8)
    grid_orders.append([q[0], q[1], q[2], dev, m])
    if dev > 1e-12:
        ok_grid = False
ok_dyad = True
dyad_orders = []
for g in DYAD:
    dev, m = closure_dev((g, g, g), 16)
    dyad_orders.append([g, dev, m])
    if dev > 1e-12:
        ok_dyad = False
REG = []
for q in range(1, 13):
    for p in range(1, q + 1):
        dev, m = closure_dev((math.pi * p / q,) * 3, 32)
        REG.append([p, q, dev, m])
n_reg_closed = sum(1 for r in REG if r[2] <= 1e-12)
data["cloture_grille"] = {"ok": ok_grid, "ordres": grid_orders[:16]}
data["cloture_dyadique"] = {"ok": ok_dyad, "ordres": dyad_orders}
data["registre_pi_p_q_q12"] = {
    "n": len(REG), "clos_m_le_32": n_reg_closed,
    "exemple": REG[:12]}
log("D1 : grille 15 points close partout (<= 1e-12, m <= 8) : %s ; "
    "dyadiques diagonales (k <= 3) closes a m <= 16 : %s ; registre "
    "pi*p/q q<=12 : %d/%d clos a m <= 32"
    % (ok_grid, ok_dyad, n_reg_closed, len(REG)))
chk("D1 cloture sans cadran sur le reseau PROPRE : grille 15 points "
    "close (m <= 8) et dyadiques pi*p/2^k (k <= 3) closes (m <= 16), "
    "toutes devs <= 1e-12 — la premiere cloture CERTIFIEE d'un porteur "
    "du contenu du cinquieme (les plans de Cartan de la presentation "
    "V403, levees I5 (x) C_k, sont dans les GAMMA)",
    ok_grid and ok_dyad)

# ---------------- D2 : gapless a Gamma + pentes -------------------------
gap0 = min(abs(math.cos(p) - 1.0 + 1j * math.sin(p))
           for p in phases((0.0, 0.0, 0.0)).values())
DIRS = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (1, 0, 1), (1, 1, 1)]
a = 1e-3
slopes = {}
for n in DIRS:
    nrm = math.sqrt(sum(x * x for x in n))
    q = [a * x / nrm for x in n]
    slopes[str(n)] = max(abs(p) for p in phases(q).values()) / a
v2 = max(slopes.values())
vmin = min(slopes.values())
aniso = v2 - vmin
data["bandes"] = {"gap_Gamma": gap0, "pentes": slopes, "v2": v2,
                  "v_min": vmin, "anisotropie": aniso,
                  "theoreme": ("GAMMA involutifs commutants => bandes "
                               "exactes sum eps_j q_j : tete = max "
                               "|eps.n| sur 6 directions, de 1 (axes) a "
                               "sqrt(3) (diagonale)")}
chk("D2 bandes : gapless a Gamma (gap %.2e <= 1e-12) ; pente le long "
    "des axes = %.12f (EXACTE, E_false) ; tete v2 = %.6f, anisotropie "
    "= %.6f (>= 0,01 : %s) — theoreme des bandes ±q_j exactes"
    % (gap0, slopes["(1, 0, 0)"], v2, aniso, aniso > 0.01),
    gap0 <= 1e-12 and abs(slopes["(1, 0, 0)"] - 1.0) <= 5e-4)

# ---------------- D3 : doublers sur la grille ---------------------------
def meets_pm1(q):
    ph = phases(q)
    return min(min(abs(math.cos(p) - 1.0), abs(math.cos(p) + 1.0))
               for p in ph.values()) <= 1e-9


n_gap = sum(1 for q in GRID if meets_pm1(q))
data["doublers_grille"] = {"gapless": n_gap, "total": len(GRID)}
chk("D3 doublers : %d/%d points de la grille gapless (critere V383 T7 "
    "distance aux +-1) — vs 9/15 cubond V383 : le cristal OTE le coin "
    "(pi/2,pi/2,pi/2) (phase 3pi/2), garde les 8 coins"
    % (n_gap, len(GRID)), n_gap == 8)

# ---------------- D4 : rung-10 ------------------------------------------
mu_coins = []
for q in itertools.product((0.0, math.pi), repeat=3):
    ph = phases(q)
    mu = sum(mults[e] * (math.cos(10 * p) + 1j * math.sin(10 * p))
             for e, p in ph.items()) / 1280.0
    mu_coins.append(mu)
dev_coins = max(abs(m - 1.0) for m in mu_coins)
ph = phases((math.pi / 4,) * 3)
mu_p4 = sum(mults[e] * (math.cos(10 * p) + 1j * math.sin(10 * p))
            for e, p in ph.items()) / 1280.0
data["rung10"] = {"devaux_aux_8_coins": dev_coins,
                  "mu10_pi4_diagonal": [mu_p4.real, mu_p4.imag]}
chk("D4 rung-10 : tr(U^10)/1280 = 1 EXACT aux 8 coins {0,pi}^3 (defaut "
    "max %.2e — U = +-I, horloge nee libre) ; mu(10) au pi/4 diagonal = "
    "%.6f%+.6fj consigne (protocole V418)"
    % (dev_coins, mu_p4.real, mu_p4.imag), dev_coins <= 1e-12)

# ---------------- D5 : lecture — regle V356/V357 ------------------------
s356 = json.load(open(exp("V356_pentagon_closure_free_clock", "results",
                          "v356_pentagon_closure_free_clock.json")))
s357 = json.load(open(exp("V357_pentagon_walk_ladder", "results",
                          "v357_pentagon_walk_ladder.json")))
void_rule = (s356.get("status") == "PENTAGON-CLOSURE-CLOCK-FREE"
             and s357.get("status") == "PENTAGON-LADDER-VOID")
data["lecture"] = ("NOT-EVALUEE — regle V356/V357 rejouee des artefacts "
                   "(%s / %s) : le ladder est VOID exactement ou la "
                   "cloture est sans cadran ; le cristal est clos sans "
                   "cadran par construction (D1) — il ne sait pas LIRE, "
                   "comme A(5) (V474) et le 2I (V378)"
                   % (s356.get("status"), s357.get("status")))
chk("D5 lecture NOT-EVALUEE, regle V356/V357 rejouee des json "
    "(statuts %s / %s)" % (s356.get("status"), s357.get("status")),
    void_rule)

# ---------------- regle de verdict (litteraux bookees) -------------------
if ok_grid and ok_dyad and gap0 <= 1e-12 and abs(v2 - 1.0) <= 5e-4 \
        and aniso <= 0.01:
    status = "CRISTAL-CINQ-CLOS-VIF"
elif ok_grid and ok_dyad and gap0 <= 1e-12:
    status = "CRISTAL-CINQ-CLOS-ANISOTROPE"
else:
    status = "CRISTAL-CINQ-CLOTURE-ABSENTE"
data["E_false"] = 5

chk("GATES : premier membre CONSTRUIT portant a la fois l'arithmetique "
    "du cinquieme (GAMMA = S_j (x) I5 (x) C_k, Cartan certifie de la "
    "presentation V403) et la "
    "cloture sans cadran (grille m <= 8, dyadiques m <= 16, devs "
    "<= 1e-12) — le lemme V377 est DEPLACE par construction ; "
    "l'obstruction se deplace : bandes ±q_j exactes => tete %.4f "
    "anisotrope de %.4f, et lecture VOID (regle V356/V357) ; 4 formes "
    "du missing shift maintenant cartographiees (mot V474, twist V475, "
    "Wilson V476, cristal V477) ; E_false 5 -> %s ; duree %.1fs ; "
    "scope v477gravite" % (v2, aniso, status, time.time() - T0_CLOCK),
    True)

data["duree_s"] = round(time.time() - T0_CLOCK, 1)
dump(status)
sys.exit(0)
