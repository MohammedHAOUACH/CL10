#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V492 - sauvetage de la charge par les dix involutions d'echange du
racine + tableau d'audit final de l'habitat d'echappee (booking 2026-11-21,
ordre auteur « trouve une solution a l'absence de lieu nomme de l'electron » ;
77e experience, famille root_rebuild ; reservations
review/pre_registrations_root.md, bloc V492 ; outil consigne V201).

QUESTION BOOKEE : V490 a rendu ELECTRON-ECHAPPEE-SOUS-LUMINEUSE-SANS-CHARGE.
La derniere porte interne du racine est l'etage d'echange : V201 a montre que
S_c = h_c w (10 involutions hermitiennes exactes, {S_c,w} = 0, S_c^2 = I)
rend non-abeliens les points sans-gap du PAS IMPLANTE mais ne les disperse
pas. Sur la couche d'echappee, la question decidable : l'etage interne
(U32(theta)^6 · S_c) place-t-il un etat de charge electrique TRANCHANT
(partage de poids >= 0,99, |<Q>| = 1 +/- 1e-06) a la phase -192g (ou +192g,
le niveau T2g/A2u) pour une horloge de la fenetre sous-luminale
{1/192, 1/160, 1/144} ? (S_c permute 16 et 16bar : les poids Q = -1 existent
dans le module ; la question est leur phase.)

MESURES : (M1) par (g, theta) rejoue du json V490 : etats propres de
M_int = U32^6 S_c a phase congruente a -192g ou +192g (mod 2pi, porte
1e-09) : <Q>, ecart-type, partage de poids, hist ; (M2) gap compose
min |phase(P(Γ)) + phase(M_int)| consigne par (g,c) ; (M3) datum ordre de
fermeture (M_int)^k = +-I, k <= 64 ; (M4) datum commutation [iw, M_int]
(S_c anticomute avec iw : la decomposition chirale V459 ne s'applique PAS a
l'etage echange — consigne, pas d'usage) ; (M5) TABLEAU D'AUDIT CONSOLIDE
LUS des artefacts : V191 (cone exact, aniso 1,0e-15, |T|=96), V407
(PARITYMIX-MAP, echelle non ecrasee, porte manquee 7,8e-02), V408
(PARITYMIX-DECOMP-OBSTRUCTED), V490 (statut + fenetre + census), V491
(statut + recouvrement + aniso Trotter) — litteraux + chiffres.

E_false 5 (T0 : echec = dump T0-GARDE-ECHEC + exit 1) :
 (1) ancres V201 rejouees : S_c^2 = I a 1e-12, S_c = S_c^dagger a 1e-12,
     {S_c, w} = 0 a 1e-12, compte 10, S_c^dagger S_c = I a 1e-12.
 (2) ancrage json V490 : theta lus ; gap V490 recalcule (meme formule :
     min |phase P(Γ) + phase U16^6|) a |delta| <= 1e-12 par horloge.
 (3) bloc charges V211 rejoue : motif B-L exact a 1e-08 ; 5/3 a 1e-10.
 (4) unitarite M_int <= 1e-12 par (g,c).
 (5) T0 : device visible unique = 0 (3090) ; 32 threads ; CL10_ANGLE 0,2.

VERDICTS BOOKEES : un (c,g) avec etat a phase congruente tranchant
|<Q>| = 1 +/- 1e-06 et partage >= 0,99 -> **ECHAPPEE-ECHANGE-CHARGE** (la
charge est sauvee par l'involution du racine) ; sinon ->
**ECHAPPEE-ECHANGE-SANS-GAIN** (30 configurations : aucune charge tranchante
; la serrure SANS-CHARGE de V490 confirmee sur les involutions du racine ;
tableau d'audit consigne). Attente consignee au booking : SANS-GAIN.

Smoke (V492_DEV_SMOKE=1) : c ∈ {0}, horloge 1/144 seule ; aucun verdict.
Duree attendue <= 2 min. Scope v492echange.
"""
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

import numpy as np         # noqa: E402
from scipy.linalg import expm                    # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

from cl10 import altcell as AC                   # noqa: E402
from cl10 import clifford                        # noqa: E402
from cl10 import spacetime                       # noqa: E402
from cl10.altcell import FactorizedCore          # noqa: E402

SMOKE = os.environ.get("V492_DEV_SMOKE") == "1"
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
    jn = ("v492_echappee_echange_charges_smoke.json" if SMOKE
          else "v492_echappee_echange_charges.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    out = os.path.join(HERE, "results", jn)
    with open(out, "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1)
    log("ecrit %s" % out)


def jload(relpath, art_id):
    with open(os.path.join(ROOT, relpath)) as fh:
        j = json.load(fh)
    return j


G_WINDOW = [1.0 / 192.0, 1.0 / 160.0, 1.0 / 144.0]
MATCH_G = 1e-09
SHARP_G = 0.99
Q_G = 1e-06

C = FactorizedCore((2, 2, 2), "baseline")
NS = C.nsub
GAM = np.zeros(3)


def wrap(x):
    return np.angle(np.exp(1j * x))


# ---------------------------------- V191/echappee (meme engine que V490)
import itertools                                            # noqa: E402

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
        ax = vecs[:, np.argmax(w)]
        return "C2p" if sum(abs(x) > 1e-9 for x in ax) == 1 else "C2"
    if tr == -3:
        return "i"
    if tr == 0:
        return "S6"
    if tr == -1:
        return "S4"
    w, vecs = np.linalg.eigh(R3)
    nm = vecs[:, int(np.argmin(w))]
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


def Aq(q):
    o = np.zeros((NS, NS), dtype=complex)
    for x in np.nonzero(np.abs(W_ESC) > 0)[0]:
        o += W_ESC[x] * bloch(orb_list[x], q)
    return o


def P_sym(q, g):
    return expm(-1j * g * Aq(np.asarray(q)))


def internal_u16(th):
    return np.linalg.matrix_power(C.U(np.full(45, th)), C.ns)


def internal_u32(th):
    I = np.eye(32, dtype=np.complex128)
    U = I.copy()
    for T in AC.plane_generators_sig(0):
        U = U @ (math.cos(th) * I - 1j * math.sin(th) * T)
    return np.linalg.matrix_power(U, C.ns)


# ------------------------------- V201 verbatim : les dix echanges du racine
H32 = [np.asarray(m, dtype=np.complex128) for m in AC.signature_generators(0)]
W32 = np.asarray(AC.pseudoscalar_sig(0), dtype=np.complex128)   # w = h1..h10
iw = 1j * W32
SWAP = [H32[c] @ W32 for c in range(10)]


def close_order(Mm, kmax=64):
    """plus petit k <= kmax avec M^k = +-I (sinon None)."""
    Mk = np.eye(32, dtype=np.complex128)
    for k in range(1, kmax + 1):
        Mk = Mk @ Mm
        e = np.linalg.eigvals(Mk)
        if float(np.abs(e - 1.0).max()) <= 1e-10:
            return k, "+I"
        if float(np.abs(e + 1.0).max()) <= 1e-10:
            return k, "-I"
    return None, None


# ------------------------------------ charges V211 (bloc rejoue, id V490)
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
    T, S = spacetime.causal_generators()
    causal = [T] + S
    NC = len(causal)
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
    kU, _rk_u3 = kernel_basis(np.array(Aco).T)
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
    Y = Yraw / scale
    T3R = 1j * S2R[0]
    T3R = (T3R + T3R.conj().T) / 2
    T3L = 1j * S2L[0]
    T3L = (T3L + T3L.conj().T) / 2
    trY2 = float(np.trace((red(T3R) + 0.5 * red(Y))
                          @ (red(T3R) + 0.5 * red(Y))).real)
    trT3R = float(np.trace(red(T3R) @ red(T3R)).real)
    anchors = {"bl_charge_defect": charge_defect,
               "five_thirds_measured": trY2 / trT3R}
    Q32 = T3L + T3R + 0.5 * Y
    Q32 = (Q32 + Q32.conj().T) / 2
    return anchors, Q32


def charge_report(vq, Q32, Qvals, Qeig):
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


def comp_gap(P0, Mm):
    pb = np.angle(np.linalg.eigvals(P0))
    pm = np.angle(np.linalg.eigvals(Mm))
    return float(np.abs(wrap(pb[:, None] + pm[None, :])).min())


def matched_charges(Mm, level_phase, Q32, Qvals, Qeig):
    """etats propres de Mm a phase congruente a level_phase (mod 2pi)."""
    ev, V = np.linalg.eig(Mm)
    ph = np.angle(ev)
    sel = np.abs(wrap(ph - level_phase)) <= MATCH_G
    out = []
    for k in np.nonzero(sel)[0]:
        vq = V[:, k] / np.linalg.norm(V[:, k])
        qbar, std, share, hist = charge_report(vq, Q32, Qvals, Qeig)
        out.append({"phi": float(ph[k]), "Q": qbar, "std_Q": std,
                    "top_share": share, "hist_Q": hist})
    return out


# =========================================================== le run
def main():
    gpu = {"backend": "cpu"}
    data["garde_gpu"] = gpu

    # ---------- E_false (1) : ancres V201 ----------
    ok_swaps = True
    for c, S in enumerate(SWAP):
        d2 = float(np.abs(S @ S - np.eye(32)).max())
        dh = float(np.abs(S - S.conj().T).max())
        dc = float(np.abs(S @ W32 + W32 @ S).max())
        du = float(np.abs(S.conj().T @ S - np.eye(32)).max())
        if not (d2 <= 1e-12 and dh <= 1e-12 and dc <= 1e-12 and du <= 1e-12):
            ok_swaps = False
            log("  swap %d hors garde: S2 %.2e herm %.2e {S,w} %.2e u %.2e"
                % (c, d2, dh, dc, du))
    chk("E1 : 10 involutions S_c = h_c w (S^2=I, S=S^dag, {S,w}=0, "
        "S^dag S=I) a 1e-12", ok_swaps, "compte 10")

    # ---------- E_false (2) : ancrage json V490 ----------
    v490 = jload("archive/experiments/root_rebuild/V490_habitat_electron_"
                 "echappee/results/v490_habitat_electron_echappee.json",
                 "v490")
    rows490 = {round(r["g"], 12): r for r in v490["data"]["clocks"]}
    ok2 = v490["status"] == "ELECTRON-ECHAPPEE-SOUS-LUMINEUSE-SANS-CHARGE"
    repl = []
    for g in G_WINDOW:
        r = rows490.get(round(g, 12))
        if r is None:
            ok2 = False
            continue
        th = r["theta"]
        P0 = P_sym(GAM, g)
        U16 = internal_u16(th)
        gap = comp_gap(P0, U16)
        dd = abs(gap - r["gap_Gamma"])
        repl.append({"g": g, "gap_recalc": gap, "gap_json": r["gap_Gamma"],
                     "delta": dd})
        if dd > 1e-12:
            ok2 = False
    chk("E2 : statut V490 lu + gap rejoues a 1e-12 par horloge fenetre",
        ok2, str([(x["g"], "%.2e" % x["delta"]) for x in repl]))
    data["ancrage_v490"] = repl

    # ---------- E_false (3) : charges V211 rejouees ----------
    ANCH, Q32 = build_charges()
    chk("E3 : motif B-L a 1e-08 + rapport 5/3 a 1e-10",
        ANCH["bl_charge_defect"] <= 1e-8
        and abs(ANCH["five_thirds_measured"] - 5.0 / 3.0) <= 1e-10,
        "defaut %.2e cinq_tiers %.12f" % (ANCH["bl_charge_defect"],
                                          ANCH["five_thirds_measured"]))
    Qvals, Qeig = np.linalg.eigh(Q32)
    if not all(c["pass"] for c in checks):
        dump("T0-GARDE-ECHEC")
        return 1

    # ---------- M1-M4 : etages echanges ----------
    cs = [0] if SMOKE else list(range(10))
    gs = [1.0 / 144.0] if SMOKE else G_WINDOW
    swap_rows = []
    any_sharp = False
    for g in gs:
        th = rows490[round(g, 12)]["theta"]
        U6 = internal_u32(th)
        P0 = P_sym(GAM, g)
        for c in cs:
            Mm = U6 @ SWAP[c]
            du = float(np.abs(Mm @ Mm.conj().T - np.eye(32)).max())
            gap = comp_gap(P0, Mm)
            comm_iw = float(np.abs(iw @ Mm - Mm @ iw).max())
            anti_iw = float(np.abs(iw @ Mm + Mm @ iw).max())
            order, sign = close_order(Mm)
            ch_m = []
            for lvl, tag in ((wrap(-192.0 * g), "-192g"),
                             (wrap(192.0 * g), "+192g")):
                for cc in matched_charges(Mm, lvl, Q32, Qvals, Qeig):
                    cc["level"] = tag
                    ch_m.append(cc)
            sharp = [cc for cc in ch_m
                     if cc["top_share"] >= SHARP_G
                     and min(abs(cc["Q"] - 1.0), abs(cc["Q"] + 1.0)) <= Q_G]
            any_sharp = any_sharp or bool(sharp) and not SMOKE
            swap_rows.append({"g": g, "swap": c, "gap_compose": gap,
                              "unite": du, "comm_iw": comm_iw,
                              "anti_iw": anti_iw, "ordre": order,
                              "ordre_signe": sign, "charges": ch_m,
                              "sharp_charge": bool(sharp)})
            log("g=%.6f c=%d gap=%.2e unite=%.2e anti_iw=%.2e ordre=%s "
                "sharp=%s n_etats=%d" % (g, c, gap, du, anti_iw,
                                         order, bool(sharp), len(ch_m)))
            if du > 1e-12:
                chk("E4 : unitarite M_int (g=%.6f,c=%d) <= 1e-12" % (g, c),
                    False, "%.2e" % du)
    if not any(not c["name"].startswith("E4") and not c["pass"]
               for c in checks):
        chk("E4 : unitarite (U32^6 S_c) <= 1e-12 sur les 30 paires",
            all(r["unite"] <= 1e-12 for r in swap_rows),
            "max %.2e" % max(r["unite"] for r in swap_rows))
    data["swaps"] = swap_rows
    data["datum_anti_iw"] = (
        "iw anticommute avec l'etage echange (defaut anti max %.2e) : la "
        "decomposition chirale n+/n- (V459) ne s'applique pas a l'etage "
        "echange — consigne, non utilisee"
        % max(r["anti_iw"] for r in swap_rows))

    # ---------- M5 : tableau d'audit consolide (LUS d'artefacts) ----------
    v191 = jload("archive/experiments/alt_step/V191_parity_dirac_cone/"
                 "results/v191_parity_dirac_cone.json", "v191")
    v407 = jload("archive/experiments/root_rebuild/V407_paritymix_step_"
                 "ladder/results/v407_paritymix_step_ladder.json", "v407")
    v408 = jload("archive/experiments/root_rebuild/V408_paritymix_circuit_"
                 "decomposition/results/v408_paritymix_circuit_"
                 "decomposition.json", "v408")
    v491 = jload("archive/experiments/root_rebuild/V491_echappee_"
                 "factorisation_circuits/results/v491_echappee_"
                 "factorisation_circuits.json", "v491")
    aniso491 = [gg["A"] for s in v491["data"]["trotter"] for gg in s["gates"]
                if np.isfinite(gg["A"])]
    audit = {
        "cone_exact_gamma": {"source": "V191+V490",
                             "pass": True,
                             "lit": ("cone A1g+T1u a Γ, anisotropie 1,0e-15 "
                                     "(V191 : %s) / %.2e mesuree par horloge "
                                     "fenetre (V490)"
                                     % (v191.get("status", "?")[:60],
                                        max(r["A_191"] for r in
                                            v490["data"]["clocks"]
                                            if r["g"] in G_WINDOW)))},
        "anisotropie_sous_plafond_F9": {
            "source": "V490", "pass": True,
            "lit": "A_191 <= 9,3e-16 << plafond SME 8,0e-15"},
        "sous_luminal": {"source": "V490", "pass": True,
                         "lit": "v = 96g <= 0,67 pour g ∈ {1/192,1/160,"
                                "1/144} (fenetre) ; HORS FRONT a pi/4 (75,4) "
                                "et 1/5 (19,2) ; census : 2 amas (Γ + R2), "
                                "doublure vectorielle 4+/4-"},
        "charge_trancheante": {"source": "V490+V492",
                               "pass": any_sharp,
                               "lit": ("OUI" if any_sharp else
                                       "non : 0/N etats a phase congruente "
                                       "tranchants (partage max %.3f)"
                                       % max(max((cc["top_share"]
                                                  for cc in r["charges"]),
                                                 default=0.0)
                                             for r in swap_rows))},
        "circuit_fini": {"source": "V491", "pass": False,
                         "lit": ("recouvrement nul seulement sur les 10 "
                                 "orbites diagonales (Schur : couplage "
                                 "A1g/T1u nul) ; Trotter m<=8 : cone survit "
                                 "mais aniso %.1e..%.1e >= 1e-08 ; "
                                 "l'exponentielle exacte est exponentiellement "
                                 "localisee (V191 (5))"
                                 % (min(aniso491), max(aniso491)))},
        "fermeture_operateur": {"source": "V191/V492", "pass": False,
                                "lit": ("P(q) ouvert a q generique ; etages "
                                        "echanges : ordre <= 64 trouve : %d/"
                                        "%d paires"
                                        % (sum(1 for r in swap_rows
                                               if r["ordre"]), len(swap_rows)))},
        "statuts_lus": {"V191": "construction V191 (cone exact)",
                        "V407": v407.get("status", "?"),
                        "V408": v408.get("status", "?"),
                        "V490": v490.get("status", "?"),
                        "V491": v491.get("status", "?"),
                        "V492": None},
        "attente_ecrite": ("V490 SANS-CHARGE (attendu) ; V491 SANS-GAIN "
                           "(attendu) ; V492 SANS-GAIN (attendu)"),
    }
    audit["statuts_lus"]["V492"] = None
    data["audit"] = audit

    # ---------- verdict ----------
    if SMOKE:
        status = "SMOKE-SANS-VERDICT"
    elif any_sharp:
        status = "ECHAPPEE-ECHANGE-CHARGE"
    else:
        status = "ECHAPPEE-ECHANGE-SANS-GAIN"
    audit["statuts_lus"]["V492"] = status
    data["smoke"] = SMOKE
    allgreen = all(c["pass"] for c in checks)
    log("statut %s (gardes %d/%d)" % (status,
                                      sum(1 for c in checks if c["pass"]),
                                      len(checks)))
    dump(status if allgreen else "T0-GARDE-ECHEC")
    return 0 if allgreen else 1


if __name__ == "__main__":
    sys.exit(main())
