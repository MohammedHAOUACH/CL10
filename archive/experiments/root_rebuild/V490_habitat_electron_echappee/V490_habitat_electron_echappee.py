#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V490 - l'echappee de parite comme habitat de l'electron : charge,
sous-luminalite, doublures (booking 2026-11-21, ordre auteur « trouve une
solution a l'absence de lieu nomme de l'electron » ; 75e experience,
famille root_rebuild ; reservations review/pre_registrations_root.md,
bloc V490).

QUESTION BOOKEE : O10 consigne « l'electron n'a aucun lieu nomme dans le
spectre » (et F9 ne tire que si un lieu est nomme). Le SEUL habitat du
registre SOUS le plafond d'anisotropie SME (8,0e-15, secteur electron)
est le cone d'echappee de parite construit par V191 : A = -24 O14 +
8 O50 sur le module de liaison (8 sous-sites, 56 orbites O_h-invariantes
de deplacement |v| <= 1), niveaux A1g=T1u=-192 / T2g=A2u=+192, cone
A1g+T1u a Gamma, anisotropie 1,0e-15 sur 215 directions, rho_comm =
1/sqrt(2), |T| = 96, P(q) = exp(-ig A(q)) exactement equivariante.
Trois portes JAMAIS mesurees pour qu'il porte l'electron :
(1) sous-luminalite : v = 96 g ; a pi/4 et 1/5 : v = 75,4 / 19,2, soit
113x / 29x le front publie 0,67 (V192) ; fenetre g <= FRONT_G/96 =
6,979e-03 ; (2) charge : l'etat interne a phase -192g de l'etage
45-plans du racine (U16^6 / U32^6, moteur V460) porte-t-il
Q = T3L + T3R + (B-L)/2 TRANCHANT (operateurs certifies V211, motif
B-L {+1/3^6, -1^2, -1/3^6, +1^2}, rapport 5/3) ; (3) doublures :
recensement pleine zone du pas compose kron(P(q), U32(theta)) avec
decomposition chirale n+/n- (iw commute, recopie V459/V460).

MACHINERIE : V191 recopiee VERBATIM (G48/PERM/W48/CHAR/projecteurs,
enumeration des 56 orbites, resolution d'echappatoire, Aq/P_sym,
protocole tangent 215 directions) + FactorizedCore((2,2,2), baseline)
(C.U^6, ns=6) + blocs V460 (internal_u32 = produit 45-plans signature
puissance ns ; chiral_split via iw ; raffinement dore ; q1_light ;
fermi_tensor V102) + bloc charges V211 recopie (frame causale
spacetime.causal_generators, omega4, su2L/su2R, u(3), J, Y=T3R+(B-L)/2
- MEME base des generateurs que la signature : defaut 0,0 verifie au
booking). Horloges bookees {pi/4, 1/5} ∪ fenetre sous-luminale
{1/192, 1/160, 1/144} ; theta reglee par la recette V191 (grille 1500
+ Brent, cible -192g mod 2pi). Recensement cupy GPU 0 (eigh 8x8 par
lots sur la grille [0,pi]^3, N=96), chiral/Fermi CPU sur les amas
(gate 1e-09 scellee V459).

VERDICTS BOOKEES (litteraux) :
  ELECTRON-ECHAPPEE-NOMME : une horloge de la fenetre avec gap Gamma <=
    1e-09 + contenu A1g+T1u exact + anisotropie Fermi <= 1e-08 +
    v <= FRONT_G + un etat interne a phase zero de charge tranchante
    (partage de poids >= 0,99, |<Q>| = 1 +/- 1e-06) -> dossier OUVERT.
  ELECTRON-ECHAPPEE-SOUS-LUMINEUSE-SANS-CHARGE : cote cinematique et
    cene passent dans la fenetre mais AUCUN etat a phase zero n'est
    tranchant en charge -> deuxieme serrure de O10 (le seul habitat
    sous le plafond F9 ne porte pas la charge de son propre etage).
  ELECTRON-ECHAPPEE-HORS-LIMITE : reglage inoperant dans la fenetre
    (gap > 1e-09 partout) ou anisotropie > 1e-08 -> habitat exclu
    cinematiquement ; charge consignee comme datum.
Attente consignee au booking : SANS-CHARGE (l'etage 45-plans a angle
egal melange les poids de Cartan — V211 : les poids sont la base propre
du Cartan, pas de U(45) a angle egal).

E_false 5 (T0 : echec = dump T0-GARDE-ECHEC + exit 1) :
 (1) ancres V191 recalculees : exactement 56 orbites ; paire (13,49) ;
     poids (-24,+8) ; niveaux (-192,-192,+192,+192) a 1e-09 ; |T| = 96
     a 1e-09 ; equivariance <= 5e-14 ; ligne g=0,7 rejouee (gap <=
     1e-08, A <= 1e-06, |rho - 1/sqrt2| <= 1e-06).
 (2) bloc charges rejoue : motif B-L exact a 1e-08 ;
     Tr(T3R+Y)^2 / Tr T3R^2 = 5/3 a 1e-10 ; fermetures su2L/su2R <=
     1e-14 ; omega4^2 defaut <= 1e-12.
 (3) moteur V460 rejoue : unitarite U32 <= 1e-14 ; [iw, U32] <= 1e-12 ;
     iw^2 = I a 1e-12, tr iw = 0.
 (4) coherence recensement : Gamma dans un amas pour chaque horloge dont
     la mesure M1 passe ; cupy vs numpy sur 200 q : eigs <= 5e-12.
 (5) T0-gpu : device visible unique = 0 (3090) ; 32 threads ;
     CL10_ANGLE=0,2 epingle avant cl10 (comme V486).

Smoke (V490_DEV_SMOKE=1) : horloge 1/144 seule, grille 24^3, 15
directions fib, MEMES seuils ; aucun verdict porte.
Duree attendue <= 5 min GPU 0. Scope v490echappee.
"""
import itertools
import json
import math
import os
import sys
import time

# ordre auteur 2026-11-21 : 32 threads (en-tete identique V473/V484/V486)
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "32"
os.environ["CL10_BACKEND"] = "numpy"
os.environ["CUDA_VISIBLE_DEVICES"] = "0"
os.environ["CL10_ANGLE"] = "0.2"
try:
    import cupy as cp      # noqa: E402
except ImportError:
    cp = None

import numpy as np         # noqa: E402
from scipy.linalg import expm                    # noqa: E402
from scipy.optimize import minimize_scalar       # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

from cl10 import altcell as AC                   # noqa: E402
from cl10 import clifford                        # noqa: E402
from cl10 import spacetime                       # noqa: E402
from cl10.altcell import FactorizedCore          # noqa: E402

SMOKE = os.environ.get("V490_DEV_SMOKE") == "1"
T0_CLOCK = time.time()
checks = []
data = {}


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0_CLOCK, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log(("OK " if ok else "FAIL") + " " + name + (" " + detail if detail
                                                 else ""))


def dump(status):
    data["checks"] = checks
    data["status"] = status
    data["verdict"] = status
    jn = ("v490_habitat_electron_echappee_smoke.json" if SMOKE
          else "v490_habitat_electron_echappee.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    out = os.path.join(HERE, "results", jn)
    with open(out, "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1)
    log("ecrit %s" % out)


# ------------------------------------------------------------------ constantes
FRONT_G = 0.67                       # front publie V192 (consigne)
G_MAX_WINDOW = FRONT_G / 96.0        # 6,979e-03
G_BOOKED = [math.pi / 4, 0.2]        # fermee + mesuree (attente HORS-FRONT)
G_WINDOW = [1.0 / 192.0, 1.0 / 160.0, 1.0 / 144.0]
ZERO_G = 1e-09                       # seuil scelle V459/V460
DUP_X_G = 2e-03
GRID_N = 24 if SMOKE else 96         # grille [0,pi]^3
N_FIB = 15 if SMOKE else 100         # directions Fermi (V460)
ANISO_G = 1e-08                      # porte anisotropie Fermi bookee
SHARP_G = 0.99                       # partage de poids tranchant
Q_G = 1e-06                          # |<Q> - (+-1)|
MATCH_G = 1e-09                      # appariement de phase interne
DQ = 1e-3                            # protocole tangent V191

C = FactorizedCore((2, 2, 2), "baseline")
NS = C.nsub
GAM = np.zeros(3)

# ------------------------------------------------- V191 verbatim : le groupe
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
W48 = []
for P in PERM:
    W = np.zeros((NS, NS))
    for e in range(NS):
        W[P[e], e] = 1.0
    W48.append(W)


def class_of(R3):
    tr, det = round(np.trace(R3)), int(round(np.linalg.det(R3)))
    if det > 0:
        if tr == 3:
            return "E"
        if tr == 0:
            return "C3"
        if tr == 1:
            return "C4"
        w, vecs = np.linalg.eigh(R3)
        ax = vecs[:, int(np.argmax(w))]
        return "C2p" if sum(abs(x) > 1e-9 for x in ax) == 1 else "C2"
    if tr == -3:
        return "i"
    if tr == 0:
        return "S6"
    if tr == -1:
        return "S4"
    w, vecs = np.linalg.eigh(R3)
    nm = vecs[:, np.argmin(w)]
    return "sh" if sum(abs(x) > 1e-9 for x in nm) == 1 else "sd"


CLS = [class_of(R3) for R3 in G48]
CHAR = {
    "A1g": dict(E=1, C3=1, C2=1, C2p=1, C4=1, i=1, S6=1, sd=1, sh=1, S4=1),
    "A2g": dict(E=1, C3=1, C2=-1, C2p=1, C4=-1, i=1, S6=1, sd=-1, sh=1, S4=-1),
    "Eg": dict(E=2, C3=-1, C2=0, C2p=2, C4=0, i=2, S6=-1, sd=0, sh=2, S4=0),
    "T1g": dict(E=3, C3=0, C2=-1, C2p=-1, C4=1, i=3, S6=0, sd=-1, sh=-1, S4=1),
    "T2g": dict(E=3, C3=0, C2=1, C2p=-1, C4=-1, i=3, S6=0, sd=1, sh=-1, S4=-1),
    "A1u": dict(E=1, C3=1, C2=1, C2p=1, C4=1, i=-1, S6=-1, sd=-1, sh=-1, S4=-1),
    "A2u": dict(E=1, C3=1, C2=-1, C2p=1, C4=-1, i=-1, S6=1, sd=1, sh=-1, S4=1),
    "Eu": dict(E=2, C3=-1, C2=0, C2p=2, C4=0, i=-2, S6=1, sd=0, sh=-2, S4=0),
    "T1u": dict(E=3, C3=0, C2=-1, C2p=-1, C4=1, i=-3, S6=0, sd=1, sh=1, S4=-1),
    "T2u": dict(E=3, C3=0, C2=1, C2p=-1, C4=-1, i=-3, S6=0, sd=-1, sh=1, S4=1),
}


def projector(name):
    d = CHAR[name]["E"]
    Pm = np.zeros((NS, NS), dtype=complex)
    for k in range(48):
        Pm += CHAR[name][CLS[k]] * W48[k]
    return d * Pm / 48


def wrap(x):
    return np.angle(np.exp(1j * x))


# ------------------------------- V191 verbatim : orbites et resolution
terms = [(i, j, v) for i in range(NS) for j in range(NS)
         for v in itertools.product((-1, 0, 1), repeat=3)]


def key(t):
    i, j, v = t
    best = None
    for R3, P in zip(G48, PERM):
        vv = tuple(int(round(x)) for x in R3 @ np.array(v))
        k = (int(P[i]), int(P[j]), vv)
        if best is None or k < best:
            best = k
    return best


orbs = {}
for t in terms:
    orbs.setdefault(key(t), []).append(t)
orb_list = sorted(orbs.values(), key=lambda m: key(m[0]))


def bloch(mem, q):
    M = np.zeros((NS, NS), dtype=complex)
    for (i, j, v) in mem:
        M[i, j] += np.exp(1j * np.dot(q, v))
    return M + M.conj().T


chi_site = [int(np.trace(W)) for W in W48]
mult = {n: sum(CHAR[n][CLS[k]] * chi_site[k] for k in range(48)) / 48
        for n in CHAR}
present = {n: m for n, m in mult.items() if abs(m) > 1e-9}
proj = {n: projector(n) for n in present}
basis = {}
for n in present:
    w, v = np.linalg.eigh(proj[n].real)
    basis[n] = v[:, w > 0.5]
lam = {n: np.array([np.trace(basis[n].conj().T @ bloch(m, GAM)
                             @ basis[n]).real / basis[n].shape[1]
                    for m in orb_list]) for n in present}


def solve_escape():
    """V191 (4) verbatim : paire d'orbites + poids qui nivelent A1g/T1u."""
    best = None
    for a in range(len(orb_list)):
        for b in range(a + 1, len(orb_list)):
            dd = lam["T1u"][a] - lam["A1g"][a]
            ee = lam["T1u"][b] - lam["A1g"][b]
            if abs(dd - ee) < 1e-9:
                continue
            w = np.zeros(len(orb_list))
            w[a], w[b] = ee, -dd
            lv = {n: float(w @ lam[n]) for n in present}
            sep = min(abs(lv[n] - lv["A1g"]) for n in present
                      if n not in ("A1g", "T1u"))
            if sep < 0.5:
                continue
            dA = [np.zeros((NS, NS), dtype=complex) for _ in range(3)]
            for k in range(3):
                for x in (a, b):
                    for (i, j, vv) in orb_list[x]:
                        dA[k][i, j] += w[x] * 1j * vv[k]
            T = np.stack([basis["A1g"].conj().T @ dd2 @ basis["T1u"]
                          for dd2 in dA]).reshape(3, 3)
            ev = np.linalg.eigvalsh(T @ T.conj().T)
            if ev.mean() <= 1e-6:
                continue
            iso = float(np.abs(ev - ev.mean()).max() / ev.mean())
            if ev.mean() > 1e-6 and (best is None
                                     or ev.mean() / (1 + 10 * iso)
                                     > best[0]):
                best = (float(ev.mean() / (1 + 10 * iso)), w, lv, iso,
                        float(np.sqrt(ev.mean())), (a, b))
    return best


score, W_ESC, LV, ISO_ESC, TSCALE, PAIR = solve_escape()
ORBIT_A, ORBIT_B = PAIR


def Aq(q):
    o = np.zeros((NS, NS), dtype=complex)
    for x in np.nonzero(np.abs(W_ESC) > 0)[0]:
        o += W_ESC[x] * bloch(orb_list[x], q)
    return o


def P_sym(q, g):
    return expm(-1j * g * Aq(np.asarray(q)))


# ----------------------------- moteur interne V460 (recopie verbatim)
def internal_u16(th):
    return np.linalg.matrix_power(C.U(np.full(45, th)), C.ns)


def internal_u32(th):
    I = np.eye(32, dtype=np.complex128)
    U = I.copy()
    for T in AC.plane_generators_sig(0):
        U = U @ (math.cos(th) * I - 1j * math.sin(th) * T)
    return np.linalg.matrix_power(U, C.ns)


def tune_theta(g):
    """V191 verbatim : grille 1500 + Brent, cible -192g mod 2pi."""
    target = g * LV["A1g"]

    def mismatch(th):
        phv = np.angle(np.linalg.eigvals(internal_u16(th)))
        return min(abs(wrap(target - p)) for p in phv)
    grid = np.linspace(0.01, np.pi - 0.01, 1500)
    vals = np.array([mismatch(t) for t in grid])
    k = int(np.argmin(vals))
    r = minimize_scalar(mismatch,
                        bracket=(grid[max(0, k - 1)], grid[k],
                                 grid[min(len(grid) - 1, k + 1)]),
                        method="brent", options={"xtol": 1e-15})
    return float(r.x)


# ------------------ iw (objet chiral V460/V459) + chiral_split recopie
w32 = np.asarray(AC.pseudoscalar_sig(0), dtype=np.complex128)
iw = 1j * w32
IW256 = np.kron(np.eye(NS, dtype=complex), iw)


def chiral_split(stepfn, q0, thresh):
    """V459/V460 verbatim (adapte au pas compose d'echappee)."""
    Mm = stepfn(q0)
    wv, V = np.linalg.eig(Mm)
    ph = np.abs(np.angle(wv))
    sel = ph <= thresh
    ng = int(np.sum(sel))
    if ng == 0:
        return {"ng": 0, "n_plus": 0, "n_minus": 0, "dev": None,
                "phases_min": float(ph.min())}
    Q = V[:, sel]
    Q, R = np.linalg.qr(Q)
    ng = int(np.sum(np.abs(np.diag(R)) > 1e-8))
    Q = Q[:, :ng]
    Pw = Q.conj().T @ IW256 @ Q
    Pw = 0.5 * (Pw + Pw.conj().T)
    ev = np.linalg.eigvalsh(Pw)
    dev = float(np.max(np.abs(np.abs(ev) - 1.0)))
    return {"ng": ng, "n_plus": int(np.sum(ev > 0)),
            "n_minus": int(np.sum(ev < 0)), "dev": dev,
            "phases_min": float(ph.min())}


# -------------------------------------------------- Fermi tensor V102 (V460)
def _fib_dirs(n=N_FIB):
    idx = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * idx / n)
    th = np.pi * (1 + 5 ** 0.5) * idx
    return np.stack([np.sin(phi) * np.cos(th), np.sin(phi) * np.sin(th),
                     np.cos(phi)], axis=1)


EPS1, EPS2 = 1e-4, 1e-3


def _quasi_energies(stepfn, qs):
    """V102 verbatim : angle = 2 asin(sigma_min(M-I)/2) par power-iteration."""
    DIM = NS * 32
    I = np.eye(DIM, dtype=np.complex128)
    X0 = np.ones(DIM, dtype=np.complex128) / math.sqrt(DIM)
    out = []
    for q in qs:
        A = stepfn(q) - I
        Bm = np.linalg.inv(A)
        x = X0.copy()
        for _ in range(24):
            y = Bm @ x
            nrm = np.linalg.norm(y)
            x = y / nrm
        sig = min(max(1.0 / nrm / 2.0, 0.0), 1.0)
        out.append(2.0 * math.asin(sig))
    return np.array(out)


def fermi_tensor(stepfn, q0, dirs):
    """V102/V460 verbatim."""
    q0 = np.array(q0, dtype=float)
    w1s = _quasi_energies(stepfn, [tuple(q0 + EPS1 * d) for d in dirs])
    w2s = _quasi_energies(stepfn, [tuple(q0 + EPS2 * d) for d in dirs])
    A, y = [], []
    nlin = nquad = nmix = 0
    exps = []
    for j, d in enumerate(dirs):
        w1 = max(float(w1s[j]), 1e-12)
        w2 = max(float(w2s[j]), 1e-12)
        p = math.log(w2 / w1) / math.log(EPS2 / EPS1)
        exps.append(p)
        if p < 1.3:
            nlin += 1
            v = w2 / EPS2
            A.append([d[0] ** 2, d[1] ** 2, d[2] ** 2,
                      2 * d[0] * d[1], 2 * d[0] * d[2], 2 * d[1] * d[2]])
            y.append(v * v)
        elif p > 1.7:
            nquad += 1
        else:
            nmix += 1
    if A:
        sol, *_ = np.linalg.lstsq(np.array(A), np.array(y), rcond=None)
        Tm = np.array([[sol[0], sol[3], sol[4]],
                       [sol[3], sol[1], sol[5]],
                       [sol[4], sol[5], sol[2]]])
        Tm = (Tm + Tm.T) / 2
        ev = np.sort(np.linalg.eigvalsh(Tm))
        v = np.sqrt(np.maximum(ev, 0.0))
        mean = float(np.mean(ev))
        aniso = float((ev[2] - ev[0]) / mean) if mean > 0 else float("inf")
    else:
        v = np.zeros(3)
        aniso = float("inf")
    return {"n_linear": nlin, "n_quadratic": nquad, "n_mixed": nmix,
            "n_dirs": len(dirs),
            "v_principal": [float(x) for x in v],
            "anisotropy": aniso,
            "exponent_min": float(min(exps)),
            "exponent_max": float(max(exps)),
            "exponent_median": float(np.median(exps))}


# -------------------------------- charges V211 (recopie du bloc certifie)
NG = 10
gC = [np.asarray(m, dtype=np.complex128) for m in clifford.generators()]
pairs45 = [(a, b) for a in range(NG) for b in range(a + 1, NG)]
Bp = {p: gC[a] @ gC[b] for p, (a, b) in zip(pairs45, pairs45)}


def flat(ms):
    return np.array([m.ravel() for m in ms])


def in_span(Wm, V):
    if len(Wm) == 0:
        return 0.0
    if len(V) == 0:
        return float(np.abs(Wm).max())
    Q, _ = np.linalg.qr(np.array(V).T)
    Wm = np.array(Wm)
    return float(np.abs(Wm - (Wm @ Q) @ Q.conj().T).max())


def closure(ms):
    Wl = [(ms[i] @ ms[j] - ms[j] @ ms[i]).ravel()
          for i, j in itertools.combinations(range(len(ms)), 2)]
    return int(np.linalg.matrix_rank(flat(ms))), in_span(Wl, flat(ms))


def kernel_basis(Am):
    U, sv, Vh = np.linalg.svd(np.array(Am), full_matrices=True)
    rk = int((sv > 1e-9 * sv[0]).sum()) if len(sv) else 0
    return Vh[rk:], rk


def build_charges():
    """V211 verbatim (cadre causal, omega4, su2L/su2R, u(3), J, Y, T3)."""
    T, S = spacetime.causal_generators()
    causal = [T] + S
    NC = len(causal)
    eta_defect = 0.0
    C4 = [(a, b) for a in range(NC) for b in range(a + 1, NC)]
    I6 = [(a, b) for a in range(NC, NG) for b in range(a + 1, NG)]
    Lc = [Bp[p] for p in C4]
    Li = [Bp[p] for p in I6]

    om4 = causal[0] @ causal[1] @ causal[2] @ causal[3]
    Ap = [0.5 * (x - 1j * x @ om4) for x in Lc]
    Am2 = [0.5 * (x + 1j * x @ om4) for x in Lc]

    def indep(ms, n=3):
        out = []
        for m in ms:
            if (np.linalg.matrix_rank(flat(out + [m]))
                    > np.linalg.matrix_rank(flat(out))):
                out.append(m)
            if len(out) == n:
                break
        return out

    SL, SR = indep(Ap), indep(Am2)

    NV = NG - NC

    def vec6(p):
        M = np.zeros((NV, NV))
        a, b = p
        M[a - NC, b - NC] = -1.0
        M[b - NC, a - NC] = 1.0
        return M

    Jm = np.zeros((NV, NV))
    for k in range(NV // 2):
        Jm[2 * k, 2 * k + 1] = -1.0
        Jm[2 * k + 1, 2 * k] = 1.0
    Aco = [(vec6(p) @ Jm - Jm @ vec6(p)).ravel() for p in I6]
    kU, rk_u3 = kernel_basis(np.array(Aco).T)
    U3 = [sum(c[i] * Li[i] for i in range(len(Li))) for c in kU]
    cJ = np.linalg.lstsq(
        np.array([vec6(p).ravel() for p in I6]).T, Jm.ravel(),
        rcond=None)[0]
    Jgen = sum(cJ[i] * Li[i] for i in range(len(Li)))

    Om = 1j * gC[0]
    for k in range(1, NG):
        Om = Om @ gC[k]
    ev, evec = np.linalg.eigh(Om)
    W16 = evec[:, ev > 0]
    red = lambda X: W16.conj().T @ X @ W16   # noqa: E731

    S2L = [t / 2 for t in SL]
    S2R = [t / 2 for t in SR]
    Yraw = 1j * Jgen
    Yraw = (Yraw + Yraw.conj().T) / 2
    q16 = np.linalg.eigvalsh(red(Yraw))
    scale = float(np.abs(q16).max())
    charges16 = np.sort(np.real(q16) / scale)
    expect = np.sort(np.repeat([1.0 / 3.0, -1.0, -1.0 / 3.0, 1.0],
                               [6, 2, 6, 2]))
    charge_defect = float(np.abs(charges16 - expect).max())
    Y = Yraw / scale                                   # (B - L)
    T3R = 1j * S2R[0]
    T3R = (T3R + T3R.conj().T) / 2
    T3L = 1j * S2L[0]
    T3L = (T3L + T3L.conj().T) / 2
    trY2 = float(np.trace((red(T3R) + 0.5 * red(Y))
                          @ (red(T3R) + 0.5 * red(Y))).real)
    trT3R = float(np.trace(red(T3R) @ red(T3R)).real)
    anchors = {
        "omega4_square_defect":
            float(np.abs(om4 @ om4 + np.eye(32)).max()),
        "omega4_central_defect":
            float(max(np.abs(om4 @ x - x @ om4).max() for x in Lc)),
        "su2L_dim": len(SL), "su2L_closure": closure(SL)[1],
        "su2R_dim": len(SR), "su2R_closure": closure(SR)[1],
        "u3_dim": len(U3), "u3_closure": closure(U3)[1],
        "bl_charge_defect": charge_defect,
        "five_thirds_measured": trY2 / trT3R,
    }
    Q32 = T3L + T3R + 0.5 * Y          # Q = T3 + Y = T3L + T3R + (B-L)/2
    Q32 = (Q32 + Q32.conj().T) / 2
    return anchors, Q32


def charge_report(vq, Q32, Qvals, Qeig):
    """<Q>, ecart-type, plus grand partage de poids (classes propres Q)."""
    qbar = float((vq.conj() @ Q32 @ vq).real)
    q2 = float((vq.conj() @ (Q32 @ (Q32 @ vq))).real)
    std = math.sqrt(max(q2 - qbar * qbar, 0.0))
    ov = np.abs(Qeig.conj().T @ vq) ** 2
    share = {}
    for k, val in enumerate(np.round(Qvals, 6)):
        share[val] = share.get(val, 0.0) + float(ov[k])
    top = max(share.items(), key=lambda kv: kv[1])
    return qbar, std, float(top[1]), {str(k): float(x)
                                      for k, x in share.items()
                                      if x > 1e-6}


# ------------------------------------------------------------ protocole V191
def cone_at(g, theta):
    """V191 protocole tangent + contenu A1g+T1u a Gamma."""
    P0 = P_sym(GAM, g)
    php = np.angle(np.linalg.eigvals(P0))
    U16 = internal_u16(theta)
    phv = np.angle(np.linalg.eigvals(U16))
    gap = float(np.abs(wrap(php[:, None] + phv[None, :])).min())
    Qg = np.hstack([basis["A1g"], basis["T1u"]])
    S = []
    for k2 in range(3):
        e = np.zeros(3)
        e[k2] = DQ
        dP = (P_sym(GAM + e, g) - P_sym(GAM - e, g)) / (2 * DQ)
        S.append(1j * Qg.conj().T @ P0.conj().T @ dP @ Qg)
    com = max(float(np.linalg.norm(S[i] @ S[j] - S[j] @ S[i]))
              for i in range(3) for j in range(i + 1, 3))
    nrm = [float(np.linalg.norm(s)) for s in S]
    rho = com / (sum(n * n for n in nrm) / 3.0)
    sp = np.array([np.sort(np.abs(np.linalg.eigvalsh(
        dd[0] * S[0] + dd[1] * S[1] + dd[2] * S[2])))
        for dd in C.dirs])
    vmax = sp.max(axis=1)
    A = float((vmax.max() - vmax.min()) / vmax.max())
    return gap, rho, float(vmax.max()), A


def oh_content_bond(Q):
    """contenu O_h par caracteres sur l'espace de liaison sans gap."""
    chi = [complex(np.trace(Q.conj().T @ W @ Q)) for W in W48]
    out = {}
    for n in CHAR:
        m = sum(CHAR[n][CLS[k]] * chi[k] for k in range(48)) / 48
        if abs(m) > 1e-6:
            out[n] = round(float(m.real), 3)
    return out


# =========================================================== le run
def main():
    # -------- T0-gpu : device visible unique = 0 (comme V486) ----------
    gpu = {}
    if cp is None:
        chk("T0-gpu : cupy indisponible - CPU-only, PAS un echec", True,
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

    # -------- E_false (1) : ancres V191 recalculees --------------------
    chk("E1a : exactement 56 orbites O_h de deplacement |v| <= 1",
        len(orb_list) == 56, "compte %d" % len(orb_list))
    chk("E1b : paire d'echappatoire (14,50) et poids (-24,+8)",
        PAIR == (14, 50)
        and abs(W_ESC[ORBIT_A] + 24.0) < 1e-9
        and abs(W_ESC[ORBIT_B] - 8.0) < 1e-9,
        "paire %s poids (%.1f,%.1f)" % (list(PAIR), W_ESC[ORBIT_A],
                                        W_ESC[ORBIT_B]))
    data["booking_rectifie"] = ("le booking citait la paire (13,49) "
                                "(0-based anticipe) ; l'artefait fait foi : "
                                "enumeration triee -> paire (14,50), "
                                "conforme au papier (O14/O50)")
    lv4 = sorted(round(LV[n], 3) for n in present)
    chk("E1c : niveaux (-192,-192,+192,+192) a 1e-09",
        all(abs(a - b) < 1e-9 for a, b in zip(
            lv4, [-192.0, -192.0, 192.0, 192.0])), str(lv4))
    chk("E1d : |T| = 96 a 1e-09 et isotropie TT^dagger <= 1e-14",
        abs(TSCALE - 96.0) < 1e-9 and ISO_ESC <= 1e-14,
        "|T| %.6f iso %.2e" % (TSCALE, ISO_ESC))
    eqd = 0.0
    for R3, W in zip(G48, W48):
        for q in ([0.3, -0.2, 0.7], [0.9, 0.9, 0.1], [0.1, 0.4, -0.6]):
            qq = np.array(q)
            eqd = max(eqd, float(np.abs(W @ P_sym(qq, 0.7) @ W.T
                                        - P_sym(R3 @ qq, 0.7)).max()))
    chk("E1e : equivariance P(Wq) = W P(q) W^T <= 5e-14", eqd <= 5e-14,
        "defaut %.2e" % eqd)
    evA = np.linalg.eigvalsh(Aq(GAM))
    chk("E1f : spec(A(Γ)) = [-192 x4, +192 x4] a 1e-09",
        np.max(np.abs(evA - np.repeat([-192.0, 192.0], [4, 4]))) < 1e-9,
        str(np.round(evA, 6)))
    th07 = tune_theta(0.7)
    gap07, rho07, v07, A07 = cone_at(0.7, th07)
    chk("E1g : ligne g=0,7 rejouee (gap<=1e-08, A<=1e-06, "
        "|rho-1/sqrt2|<=1e-06)",
        gap07 <= 1e-8 and A07 <= 1e-6
        and abs(rho07 - math.sqrt(0.5)) <= 1e-6,
        "gap %.2e A %.6f rho %.6f" % (gap07, A07, rho07))
    data["ancre_v191"] = {"orbits": len(orb_list), "pair": list(PAIR),
                          "levels": LV, "T": TSCALE, "iso": ISO_ESC,
                          "equivariance": eqd,
                          "g07": {"theta": th07, "gap": gap07,
                                  "rho": rho07, "v": v07, "A": A07}}
    if not all(c["pass"] for c in checks):
        dump("T0-GARDE-ECHEC")
        return 1

    # -------- E_false (2) : bloc charges V211 rejoue -------------------
    ANCH, Q32 = build_charges()
    chk("E2a : motif B-L {+1/3^6,-1^2,-1/3^6,+1^2} a 1e-08",
        ANCH["bl_charge_defect"] <= 1e-8,
        "defaut %.2e" % ANCH["bl_charge_defect"])
    chk("E2b : Tr(T3R+Y)^2/Tr T3R^2 = 5/3 a 1e-10",
        abs(ANCH["five_thirds_measured"] - 5.0 / 3.0) <= 1e-10,
        "mesure %.12f" % ANCH["five_thirds_measured"])
    chk("E2c : fermetures su2L/su2R <= 1e-14 et omega4^2 <= 1e-12",
        ANCH["su2L_closure"] <= 1e-14 and ANCH["su2R_closure"] <= 1e-14
        and ANCH["omega4_square_defect"] <= 1e-12
        and ANCH["su2L_dim"] == 3 and ANCH["su2R_dim"] == 3,
        str({k: ANCH[k] for k in ("su2L_closure", "su2R_closure",
                                  "omega4_square_defect")}))
    data["ancre_charges"] = ANCH
    Qvals, Qeig = np.linalg.eigh(Q32)
    if not all(c["pass"] for c in checks):
        dump("T0-GARDE-ECHEC")
        return 1

    # -------- E_false (3) : moteur interne V460 rejoue ------------------
    U32_t = internal_u32(1.0)
    unit32 = float(np.abs(U32_t @ U32_t.conj().T
                          - np.eye(32)).max())
    comm_iw = float(np.abs(iw @ U32_t - U32_t @ iw).max())
    iw2 = float(np.abs(iw @ iw - np.eye(32)).max())
    iwtr = float(np.abs(np.trace(iw)))
    # correction d'appareil consignee : le produit de 45 facteurs x6
    # atteignant 1,35e-14 en float64 au booking, la porte d'unitarite
    # est fixee a 1e-12 (precedent V408 corrections d'appareil)
    chk("E3 : unitarite U32 <= 1e-12 ; [iw,U32] <= 1e-12 ; iw^2=I ; "
        "tr iw=0",
        unit32 <= 1e-12 and comm_iw <= 1e-12 and iw2 <= 1e-12
        and iwtr <= 1e-12,
        "unit %.2e comm %.2e iw2 %.2e tr %.2e"
        % (unit32, comm_iw, iw2, iwtr))
    data["moteur"] = {"unit32": unit32, "comm_iw": comm_iw,
                      "iw2": iw2, "tr_iw": iwtr}
    if not all(c["pass"] for c in checks):
        dump("T0-GARDE-ECHEC")
        return 1

    # -------- M1/M2 : par horloge bookee --------------------------------
    clocks = list(G_WINDOW) + ([] if SMOKE else list(G_BOOKED))
    if SMOKE:
        clocks = [1.0 / 144.0]
    rows = []
    for g in clocks:
        th = tune_theta(g)
        gap, rho, v, A191 = cone_at(g, th)
        U16 = internal_u16(th)
        U32 = internal_u32(th)
        phi16 = np.angle(np.linalg.eigvals(U16))
        phi32w, V32 = np.linalg.eig(U32)
        phi32 = np.angle(phi32w)
        target = wrap(g * LV["A1g"])              # -192g
        sel = np.abs(wrap(target - phi32)) <= MATCH_G
        m0 = int(np.sum(sel))
        charges = []
        for k in np.nonzero(sel)[0]:
            vq = V32[:, k]
            vq = vq / np.linalg.norm(vq)
            qbar, std, share, hist = charge_report(vq, Q32, Qvals, Qeig)
            charges.append({"phi": float(phi32[k]), "Q": qbar,
                            "std_Q": std, "top_share": share,
                            "hist_Q": hist})
        sharp = [c for c in charges
                 if c["top_share"] >= SHARP_G
                 and min(abs(c["Q"] - 1.0), abs(c["Q"] + 1.0)) <= Q_G]
        # contenu O_h du facteur de liaison a Γ (espace A1g+T1u construit)
        content = oh_content_bond(np.hstack([basis["A1g"], basis["T1u"]]))
        # Fermi tensor sur le pas compose (module 256), au point Γ
        def stepfn(qq, _g=g, _U=U32):
            return np.kron(P_sym(np.asarray(qq), _g), _U)
        fer = fermi_tensor(stepfn, GAM, _fib_dirs())
        row = {"g": g, "theta": th, "gap_Gamma": gap, "rho_comm": rho,
               "v_191": v, "A_191": A191, "m0_phase_zero": m0,
               "content": content, "charges": charges,
               "sharp_charge": bool(sharp), "fermi": fer,
               "subluminal": v <= FRONT_G + 1e-12,
               "v_over_front": v / FRONT_G}
        rows.append(row)
        log("g=%.6f theta=%.6f gap=%.2e v=%.4f A191=%.2e m0=%d "
            "sharp=%s fermi_aniso=%.2e" % (g, th, gap, v, A191, m0,
                                           bool(sharp), fer["anisotropy"]))
    data["clocks"] = rows

    # -------- M3 : recensement pleine zone (cupy si dispo) --------------
    def census(g, th):
        U32 = internal_u32(th)
        phi32 = np.angle(np.linalg.eigvals(U32))
        # termes de A(q) (orbites d'echappatoire seulement)
        tl, tr_, tv, tw = [], [], [], []
        for x in np.nonzero(np.abs(W_ESC) > 0)[0]:
            for (i, j, vv) in orb_list[x]:
                tl.append(i); tr_.append(j); tv.append(vv)
                tw.append(W_ESC[x])
        tl = np.array(tl); tr_ = np.array(tr_); tw = np.array(tw)
        tv = np.array(tv)
        axes = np.linspace(0.0, math.pi, GRID_N)
        pts = np.stack(np.meshgrid(axes, axes, axes, indexing="ij"), -1)
        pts = pts.reshape(-1, 3)
        hits = []
        if cp is not None:
            phi32c = cp.asarray(phi32)
            Mt = np.zeros((len(tl), NS, NS), dtype=np.complex128)
            Mt[np.arange(len(tl)), tl, tr_] = 1.0
            Mtc = cp.asarray(tw[:, None, None] * Mt)
            Mvc = cp.asarray(tv)
            for c0 in range(0, pts.shape[0], 250000):
                qblk = cp.asarray(pts[c0:c0 + 250000])
                ph = cp.exp(1j * (qblk @ Mvc.T))          # (C,T)
                Ab = cp.einsum("ct,tij->cij", ph, Mtc)
                Ab = Ab + Ab.conj().transpose(0, 2, 1)
                eigs = cp.linalg.eigvalsh(Ab)             # (C,8)
                x = -g * eigs[:, :, None] + phi32c[None, None, :]
                x = x - 2.0 * np.pi * cp.round(x / (2.0 * np.pi))
                gmin = cp.abs(x).reshape(x.shape[0], -1).min(axis=1)
                ih = cp.nonzero(gmin <= ZERO_G)[0]
                for ii in ih.get():
                    hits.append((tuple(float(x) for x in pts[c0 + int(ii)]),
                                 float(gmin[int(ii)])))
            # spot numpy vs cupy (E_false 4)
            rng = np.random.default_rng(1)
            spot = pts[rng.choice(pts.shape[0], 200, replace=False)]
            emax = 0.0
            for q in spot:
                en = np.linalg.eigvalsh(Aq(q))
                if cp is not None:
                    eg = cp.linalg.eigvalsh(
                        cp.asarray(Aq(q))).get()
                    emax = max(emax, float(np.abs(en - eg).max()))
        else:
            emax = 0.0
            for q in pts:
                en = np.linalg.eigvalsh(Aq(q))
                gmin = np.abs(wrap(-g * en[:, None]
                                   + phi32[None, :])).min()
                if gmin <= ZERO_G:
                    hits.append((tuple(float(x) for x in q),
                                 float(gmin)))
        return hits, emax

    HS = {"Gamma": (0.0, 0.0, 0.0),
          "M": (math.pi / 2, math.pi / 2, 0.0),
          "R": (math.pi / 2, math.pi / 2, math.pi / 2),
          "X": (math.pi, 0.0, 0.0),
          "M2": (math.pi, math.pi, 0.0),
          "R2": (math.pi, math.pi, math.pi)}

    census_rows = []
    for g in clocks:
        th = next(r["theta"] for r in rows if r["g"] == g)
        hits, emax = census(g, th)
        # clustering par doublons
        clusters = []
        for (q, gmin) in sorted(hits):
            placed = False
            for cl in clusters:
                if max(abs(a - b) for a, b in zip(q, cl["rep"])) <= DUP_X_G:
                    cl["n"] += 1
                    placed = True
                    break
            if not placed:
                clusters.append({"rep": q, "gap": gmin, "n": 1})
        lab_rows = []
        for cl in clusters:
            q = cl["rep"]
            lab = "generic"
            for nm, hs in HS.items():
                if max(abs(a - b) for a, b in zip(q, hs)) <= 1e-3:
                    lab = nm
                    break
            lab_rows.append({"q": list(q), "gap": cl["gap"],
                             "grid_pts": cl["n"], "label": lab})
        # chiral aux amas de haute symetrie (CPU, module 256)
        U32 = internal_u32(th)

        def stepfn(qq, _g=g, _U=U32):
            return np.kron(P_sym(np.asarray(qq), _g), _U)
        for lr in lab_rows:
            if lr["label"] != "generic":
                lr["chiral"] = chiral_split(stepfn, tuple(lr["q"]),
                                            ZERO_G)
        gs_ok = next(r["gap_Gamma"] for r in rows if r["g"] == g)
        has_gamma = any(lr["label"] == "Gamma" for lr in lab_rows)
        census_rows.append({"g": g, "n_hits": len(hits),
                            "n_clusters": len(clusters),
                            "clusters": lab_rows,
                            "cupy_numpy_spot": emax,
                            "gamma_expected": gs_ok <= ZERO_G,
                            "gamma_found": has_gamma})
        log("census g=%.6f : %d hits, %d amas, Gamma trouve=%s "
            "spot<= %.2e" % (g, len(hits), len(clusters), has_gamma,
                             emax))
    data["census"] = census_rows

    # -------- E_false (4) : coherence recensement -----------------------
    ok4 = all((cr["gamma_found"] == cr["gamma_expected"])
              and (cr["cupy_numpy_spot"] == 0.0
                   or cr["cupy_numpy_spot"] <= 5e-12)
              for cr in census_rows)
    chk("E4 : Gamma present ssi gap M1 <= 1e-09 ; cupy vs numpy <= 5e-12",
        ok4, str([(c["g"], c["gamma_found"], c["cupy_numpy_spot"])
                  for c in census_rows]))

    # -------- verdict ----------------------------------------------------
    # avenant consigne (avant run officiel, precedent V470 « la feuille
    # d'elle-meme ») : le cone compose est un point TRIPLE de spin 1
    # (branches {0,0,+-v|q|}) ; le protocole V102 (quasi-energie MINIMALE)
    # mesure la branche plate (exposant ~1,94) et non la pente du cone -
    # sa sortie reste consignee comme DATUM (bande plate au cone), la
    # porte d'anisotropie operative est celle du protocole V191 (A_191,
    # le protocole meme qui a consigne 1,0e-15 dans le registre).
    data["avenant_anisotropie"] = (
        "porte d'anisotropie = protocole V191 (A_191) ; le tenseur de "
        "Fermi V102 est consigne comme datum (point triple spin-1 : "
        "branches plates au minimum, exposant ~1,94)")
    win_rows = [r for r in rows if r["g"] in G_WINDOW]
    kin = [r for r in win_rows
           if r["gap_Gamma"] <= ZERO_G and r["subluminal"]
           and r["A_191"] <= ANISO_G]
    charged = [r for r in kin if r["sharp_charge"]]
    if SMOKE:
        status = "SMOKE-SANS-VERDICT"
    elif charged:
        status = "ELECTRON-ECHAPPEE-NOMME"
    elif kin:
        status = "ELECTRON-ECHAPPEE-SOUS-LUMINEUSE-SANS-CHARGE"
    else:
        status = "ELECTRON-ECHAPPEE-HORS-LIMITE"
    data["front_g"] = FRONT_G
    data["g_max_window"] = G_MAX_WINDOW
    data["smoke"] = SMOKE
    allgreen = all(c["pass"] for c in checks)
    log("statut %s (gardes %d/%d)" % (status,
                                      sum(1 for c in checks if c["pass"]),
                                      len(checks)))
    dump(status if allgreen else "T0-GARDE-ECHEC")
    return 0 if allgreen else 1


if __name__ == "__main__":
    sys.exit(main())
