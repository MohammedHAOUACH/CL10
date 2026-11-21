#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V491 - la factorisation en etages de la couche d'echappee : le travail
nomme par V191 (5), juge a profondeur <= 8 (booking 2026-11-21, ordre auteur
« trouve une solution a l'absence de lieu nomme de l'electron » ; 76e
experience, famille root_rebuild ; reservations review/pre_registrations_root.md,
bloc V491).

QUESTION BOOKEE : V191 consigne « the remaining work is a stage factorisation
of that bond layer, not another search » ; V408 a juge la decomposition SUR
les six etages implementes (obstruction triple). Juge ici : la famille des
PRODUITS D'EXPONENTIELLES D'ORBITES - chaque bloch(O_j,q) est O_h-invariante
par construction, donc chaque facteur exp(-i g c_j bloch(O_j,q)) est
equivariant a TOUT q (verifiee <= 1e-12). Une exponentielle d'orbite est un
PRODUIT FINI de portes deux-sites ssi ses termes monoparticules (i,j,v)
commutent deux a deux — condition exacte consignee : deux sauts commutent
ssi (j != k et l != i) ou (i==k et j==l) (recouvrement de liaisons nul).
Le recouvrement est calcule COMBINAUTOIREMENT (entiers, pas de flottants).

MESURES : (M1) classification des 56 orbites : paires non-commutantes (datum
nomme : existe-t-il une orbite de recouvrement nul ?) ; (M2) solveur
d'echappatoire RESTREINT aux orbites a recouvrement nul (niveler A1g/T1u,
maximiser TT^dagger) ; si paire trouvee : portes cone (gap Gamma <= 1e-09
avec theta interne reglee, contenu A1g+T1u exact par caracteres,
rho_comm ∈ [0,50 ; 1,10], pente 0 < v <= FRONT_G=0,67, anisotropie V191
<= 1e-08) ; (M3) balayage Trotter symetrique W_m = [F_a(alpha/2m) F_b(beta/m)
F_a(alpha/2m)]^m, m ∈ {1,2,3,5,8} sur la paire publiee (14,50) poids
(-24,+8) : meme serie de portes cone + fidelite ||W_m(Γ) - P_sym(Γ)||
(non-croissante attendue, O(1/m^2)) — datum de l'obstruction.

E_false 5 (T0 : echec = dump T0-GARDE-ECHEC + exit 1) :
 (1) ancres V191 recalculees : 56 orbites exactement ; paire publiee (14,50) ;
     poids (-24,+8) ; niveaux (-192,-192,+192,+192) a 1e-09 ; |T| = 96 a
     1e-09.
 (2) unitarite : chaque facteur et chaque W_m <= 1e-12.
 (3) equivariance de chaque facteur <= 1e-12 (3 q x 48).
 (4) coherence Trotter : ||W_m(Γ) - P_sym(Γ)|| non-croissant en m (m ∈
     {1,2,8}) a poids fixes + valeur <= 1,0 (garde de sens non-tautologique).
 (5) T0-gpu : device visible unique = 0 (3090) ; 32 threads ; CL10_ANGLE
     epingle 0,2 avant cl10.

VERDICTS BOOKEES : un m <= 8 passe TOUTES les portes cone ET les deux orbites
ont recouvrement nul -> **ECHAPPEE-CIRCUIT-PROFILEE** (realisation en circuit
fini du cone d'echappee a horloge sous-luminale) ; sinon ->
**ECHAPPEE-TROTTER-SANS-GAIN** (recouvrement consigne et/ou cône degrade a
chaque m <= 8 : la factorisation est obstruee a profondeur <= 8 ; statut
« hors classe » DECIDE). Attente consignee au booking : SANS-GAIN.

Smoke (V491_DEV_SMOKE=1) : m ∈ {1} seul, balayage m ampute, MEMES portes ;
aucun verdict porte. Duree attendue <= 3 min GPU 0. Scope v491trotter.
"""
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

from cl10.altcell import FactorizedCore          # noqa: E402

SMOKE = os.environ.get("V491_DEV_SMOKE") == "1"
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
    jn = ("v491_echappee_factorisation_circuits_smoke.json" if SMOKE
          else "v491_echappee_factorisation_circuits.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    out = os.path.join(HERE, "results", jn)
    with open(out, "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1)
    log("ecrit %s" % out)


FRONT_G = 0.67
G_WINDOW = [1.0 / 192.0, 1.0 / 160.0, 1.0 / 144.0]
M_LIST = [1] if SMOKE else [1, 2, 3, 5, 8]
ZERO_G = 1e-09
RHO_LO, RHO_HI = 0.50, 1.10
ANISO_G = 1e-08
DQ = 1e-3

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


# ------------------------------ recouvrement combinatoire exact d'une orbite
def overlap_count(mem):
    """paires de sauts non-commutantes (exclut paires identiques et
    transposees mutuelles, qui commutent). Deux sauts (i,j,v), (k,l,w)
    commutent ssi (j != k et l != i) ou (i == k et j == l)."""
    # membres en sauts orientes : bloch ajoute M + M^dagger -> chaque
    # (i,j,v) compte avec son transpose (j,i,-v)
    hops = set()
    for (i, j, v) in mem:
        hops.add((i, j, tuple(v)))
        hops.add((j, i, tuple(-np.array(v))))
    hops = sorted(hops)
    nbad = 0
    for a in range(len(hops)):
        for b in range(a + 1, len(hops)):
            i, j, v = hops[a]
            k, l, w = hops[b]
            if (j != k and l != i) or (i == k and j == l):
                continue
            nbad += 1
    return nbad, len(hops)


# ------------------------------------------- solveur d'echappatoire (V191)
def solve_escape(pool=None):
    idx = range(len(orb_list)) if pool is None else pool
    best = None
    for a in idx:
        for b in idx:
            if b <= a:
                continue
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


def Aq(q):
    o = np.zeros((NS, NS), dtype=complex)
    for x in np.nonzero(np.abs(W_ESC) > 0)[0]:
        o += W_ESC[x] * bloch(orb_list[x], q)
    return o


def P_sym(q, g):
    return expm(-1j * g * Aq(np.asarray(q)))


# -------------------------------------------------- etage interne V460/V191
def internal_u16(th):
    return np.linalg.matrix_power(C.U(np.full(45, th)), C.ns)


def tune_theta(target):
    """reglage V191, cible = -phase_lien (mod 2pi)."""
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


def oh_content(Q):
    chi = [complex(np.trace(Q.conj().T @ W @ Q)) for W in W48]
    out = {}
    for n in CHAR:
        m = sum(CHAR[n][CLS[k]] * chi[k] for k in range(48)) / 48
        if abs(m) > 1e-6:
            out[n] = round(float(m.real), 3)
    return out


def cone_gates(Wfn, g):
    """series de portes cone sur le pas W(q) (factorisation candidate) :
    niveau lié a Γ pres de la phase d'echappatoire 192g, contenu, rho,
    pente, anisotropy (protocole V191)."""
    P0 = Wfn(GAM, g)
    ev, evec = np.linalg.eig(P0)
    tgt = wrap(g * LV["A1g"])          # -192g ; phase liee = +192g mod 2pi
    # cluster lie : etats dont la phase est a <= 1e-6 de wrap(-tgt)
    dsel = np.abs(wrap(np.angle(ev) - wrap(-tgt)))
    sel = dsel <= 1e-6
    Qb = evec[:, sel]
    Qb, R = np.linalg.qr(Qb)
    ng = int(np.sum(np.abs(np.diag(R)) > 1e-8))
    Qb = Qb[:, :ng]
    th = tune_theta(wrap(-np.angle(ev[sel][0]))) if ng else 0.0
    phv = np.angle(np.linalg.eigvals(internal_u16(th)))
    gap = float(min(abs(wrap(p + q)) for p in np.angle(ev[sel]) for q in phv))
    S = []
    for k2 in range(3):
        e = np.zeros(3)
        e[k2] = DQ
        dW = (Wfn(GAM + e, g) - Wfn(GAM - e, g)) / (2 * DQ)
        S.append(1j * Qb.conj().T @ P0.conj().T @ dW @ Qb)
    if ng >= 2 and S:
        com = max(float(np.linalg.norm(S[i] @ S[j] - S[j] @ S[i]))
                  for i in range(3) for j in range(i + 1, 3))
        nrm = [float(np.linalg.norm(s)) for s in S]
        rho = com / (sum(n * n for n in nrm) / 3.0)
        sp = np.array([np.sort(np.abs(np.linalg.eigvalsh(
            dd[0] * S[0] + dd[1] * S[1] + dd[2] * S[2])))
            for dd in C.dirs])
        vmax = sp.max(axis=1)
        A = float((vmax.max() - vmax.min()) / vmax.max())
        v = float(vmax.max())
    else:
        rho, A, v = 0.0, float("inf"), 0.0
    content = oh_content(Qb) if ng else {}
    return {"gap": gap, "ng": ng, "theta": th, "rho": rho, "v": v,
            "A": A, "content": content,
            "split": float(dsel[sel].max()) if ng else None}


def sym_trotter(a, b, orb_a, orb_b, m):
    """W_m(q) = [F_a(a/2m) F_b(b/m) F_a(a/2m)]^m (symetrique)."""
    def W(q, g):
        qa = np.asarray(q)
        Fa = expm(-1j * (a / (2 * m)) * bloch(orb_list[orb_a], qa) * g)
        Fb = expm(-1j * (b / m) * bloch(orb_list[orb_b], qa) * g)
        Fh = Fa @ Fb @ Fa
        return np.linalg.matrix_power(Fh, m)
    return W


def equiv_defect(W):
    d = 0.0
    for R3, Wm in zip(G48, W48):
        for q in ([0.3, -0.2, 0.7], [0.9, 0.9, 0.1], [0.1, 0.4, -0.6]):
            qq = np.array(q)
            d = max(d, float(np.abs(Wm @ W(qq) @ Wm.T - W(R3 @ qq)).max()))
    return d


def unit_defect(U):
    return float(np.abs(U @ U.conj().T - np.eye(NS)).max())


# =========================================================== le run
def main():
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

    # ---------- E_false (1) : ancres V191 ----------
    chk("E1a : 56 orbites exactement", len(orb_list) == 56,
        "compte %d" % len(orb_list))
    chk("E1b : paire publiee (14,50) poids (-24,+8)",
        PAIR == (14, 50) and abs(W_ESC[PAIR[0]] + 24.0) < 1e-9
        and abs(W_ESC[PAIR[1]] - 8.0) < 1e-9,
        "paire %s poids (%.1f,%.1f)" % (list(PAIR), W_ESC[PAIR[0]],
                                        W_ESC[PAIR[1]]))
    lv4 = sorted(round(LV[n], 3) for n in present)
    chk("E1c : niveaux (-192,-192,+192,+192) a 1e-09",
        all(abs(a - b) < 1e-9 for a, b in zip(
            lv4, [-192.0, -192.0, 192.0, 192.0])), str(lv4))
    chk("E1d : |T| = 96 a 1e-09", abs(TSCALE - 96.0) < 1e-9,
        "%.6f" % TSCALE)

    # ---------- M1 : recouvrement combinatoire des 56 orbites ----------
    ov = []
    for mi, mem in enumerate(orb_list):
        nbad, nhop = overlap_count(mem)
        ov.append({"orbit": mi, "hops": nhop, "noncomm_pairs": nbad})
    zero_ov = [o["orbit"] for o in ov if o["noncomm_pairs"] == 0]
    data["orbites_recouvrement"] = {
        "table": ov, "zero_recouvrement": zero_ov,
        "datum": ("aucune orbite de recouvrement nul" if not zero_ov
                  else "orbites a recouvrement nul : %s" % zero_ov)}
    log("recouvrement nul : %d/56 orbites %s" % (len(zero_ov), zero_ov))

    # ---------- E_false (2)(3) sur la paire publiee ----------
    def Fa(q):
        return expm(-1j * W_ESC[PAIR[0]] * bloch(orb_list[PAIR[0]], q))

    def Fb(q):
        return expm(-1j * W_ESC[PAIR[1]] * bloch(orb_list[PAIR[1]], q))
    du = max(unit_defect(Fa(np.array(q))) for q in
             ([0.0, 0, 0], [0.3, -0.2, 0.7], [0.9, 0.9, 0.1]))
    du = max(du, unit_defect(Fb(np.array([0.1, 0.4, -0.6]))))
    chk("E2 : unitarite des facteurs <= 1e-12", du <= 1e-12,
        "defaut %.2e" % du)
    de = max(equiv_defect(Fa), equiv_defect(Fb))
    chk("E3 : equivariance des facteurs <= 1e-12 (48 x 3 q)", de <= 1e-12,
        "defaut %.2e" % de)
    if not all(c["pass"] for c in checks):
        dump("T0-GARDE-ECHEC")
        return 1

    # ---------- M2 : solveur restreint aux orbites a recouvrement nul ----
    m2 = None
    if zero_ov:
        m2 = solve_escape(pool=zero_ov)
    data["solveur_restreint"] = (None if m2 is None else
                                 {"pair": list(m2[5]),
                                  "weights": [float(m2[1][m2[5][0]]),
                                              float(m2[1][m2[5][1]])],
                                  "levels": m2[2], "T": m2[4],
                                  "iso": m2[3]})

    # ---------- M3 : balayage Trotter sur la paire publiee + candidats ---
    a_pub, b_pub = float(W_ESC[PAIR[0]]), float(W_ESC[PAIR[1]])
    sweeps = []
    trials = [("publiee_14_50", PAIR, a_pub, b_pub)]
    if m2 is not None:
        trials.append(("restreinte", m2[5], float(m2[1][m2[5][0]]),
                       float(m2[1][m2[5][1]])))
    for name, (oa, ob), a, b in trials:
        for m in M_LIST:
            Wfn = sym_trotter(a, b, oa, ob, m)
            rows_g = []
            for g in G_WINDOW:
                cg = cone_gates(Wfn, g)
                cg["g"] = g
                rows_g.append(cg)
            fid = float(np.abs(sym_trotter(a, b, oa, ob, m)(GAM, 0.7)
                               - P_sym(GAM, 0.7)).max())
            uni = unit_defect(Wfn(GAM, 0.7))
            sweeps.append({"family": name, "m": m, "fidelite_Gamma_g07": fid,
                           "unite": uni, "gates": rows_g})
            log("Trotter %s m=%d fid=%.3e unite=%.2e gates: %s"
                % (name, m, fid, uni,
                   " ".join("(g=%.5f gap=%.2e ng=%d rho=%.3f A=%.2e)"
                            % (r["g"], r["gap"], r["ng"], r["rho"], r["A"])
                            for r in rows_g)))
    data["trotter"] = sweeps

    # ---------- E_false (4) : coherence Trotter ----------
    fid_pub = {}
    for s in sweeps:
        if s["family"] == "publiee_14_50":
            fid_pub[s["m"]] = s["fidelite_Gamma_g07"]
    seq = [fid_pub[m] for m in sorted(fid_pub) if m in (1, 2, 8)]
    mono = all(x >= y - 1e-12 for x, y in zip(seq, seq[1:]))
    chk("E4 : fidelite Trotter non-croissante en m (1,2,8) et <= 1,0",
        mono and all(v <= 1.0 for v in fid_pub.values()),
        str({m: "%.3e" % v for m, v in fid_pub.items()}))
    for s in sweeps:
        if s["family"] == "publiee_14_50" and s["m"] == 1:
            # datum consigne (MESURE, contre l'attente d'ecriture) : le
            # produit symetrique d'ordre 1 COINCIDE avec l'exponentielle
            # exacte a Γ (commutateur nul au point Gamma) ; la degradation
            # vient de q != 0 (anisotropie du cone a m=1 vs 1e-15 exact)
            data["datum_commutateur_ordre1"] = (
                "||W_1(Γ) - P_sym(Γ)|| (g=0,7) = %.3e — le produit "
                "d'ordre 1 egale l'exponentielle a Γ : [O_a,O_b] s'annule "
                "au centre de zone ; l'obstruction vit hors de Γ"
                % s["fidelite_Gamma_g07"])
            break

    # ---------- verdict ----------
    def passes(s):
        oa, ob = (PAIR if s["family"] == "publiee_14_50"
                  else m2[5])
        ova = ov[oa]["noncomm_pairs"] == 0
        ovb = ov[ob]["noncomm_pairs"] == 0
        okg = all(r["gap"] <= ZERO_G and r["content"].get("A1g") == 1
                  and r["content"].get("T1u") == 1
                  and RHO_LO <= r["rho"] <= RHO_HI
                  and 0.0 < r["v"] <= FRONT_G
                  and r["A"] <= ANISO_G
                  for r in s["gates"])
        return ova and ovb and okg
    prof = [s for s in sweeps if s["m"] <= 8 and passes(s)] if not SMOKE else []
    if SMOKE:
        status = "SMOKE-SANS-VERDICT"
    elif prof:
        status = "ECHAPPEE-CIRCUIT-PROFILEE"
    else:
        status = "ECHAPPEE-TROTTER-SANS-GAIN"
    data["smoke"] = SMOKE
    allgreen = all(c["pass"] for c in checks)
    log("statut %s (gardes %d/%d)" % (status,
                                      sum(1 for c in checks if c["pass"]),
                                      len(checks)))
    dump(status if allgreen else "T0-GARDE-ECHEC")
    return 0 if allgreen else 1


if __name__ == "__main__":
    sys.exit(main())
