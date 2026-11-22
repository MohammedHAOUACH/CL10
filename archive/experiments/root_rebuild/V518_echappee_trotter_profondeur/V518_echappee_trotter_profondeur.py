#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V518 - l'echelle de profondeur Trotter de la couche d'echappee au-dela
de 8 : la limite mesuree de V491 (m <= 8, aucune entree sous l'anisotropie
1e-08 ; « le 9e-16 exact exige m -> infini » consigne) est-elle prolongee
par un m <= 55 ? (booking 2026-11-22, ordre auteur « cherche mieux que la
CL10 » ; 427e experience, famille root_rebuild ; reservations
review/pre_registrations_root.md, bloc V518.)

QUESTION BOOKEE : existe-t-il m ∈ {1,2,3,5,8,13,21,34,55} dont le produit
symetrique d'orbites W_m = [F_a(a/2m) F_b(b/m) F_a(a/2m)]^m (famili
publiee_14_50, A = -24·O14 + 8·O50, moteur V491 recopie VERBATIM) passe
gap < 1e-08 ET anisotropie A < 1e-08 ET rho > 0,5 aux trois horloges de
l'habitat g ∈ {1/192, 1/160, 1/144} ? Mesures aux memes points que
/data/trotter du json officiel V491 (theta regle au protocole V491) :
gap, multiplicite ng, rho, anisotropie A, contenu de caractere ; fidelite
au point unique (Gamma, g=0,7) conservee pour le record. Pas de grille de
fidelite 9^6 (reservee hors cette vague) : CPU seul.

E_false 3 (echec = dump T0-GARDE-ECHEC + exit 1) :
 (1) rejouer depuis le json officiel V491 les 15 entrees (m,g),
     m ∈ {1,2,3,5,8} : |gap - gap_pub| <= 1e-12, |rho - rho_pub| <= 1e-12,
     |A - A_pub| <= 5e-12 ; poids (-24,+8) ; niveaux
     (-192,-192,+192,+192) a 1e-09 ; |T| = 96 a 1e-09 ; 56 orbites.
     AMENDEMENT consigne au booking (V517 precedent) : la garde
     « A >= 1,2e-08 aux points publies » contredit sa source (A publie
     minimal 1,1559423348342333e-08 a m=8, g=1/192) ; la garde amendee
     rejoue les valeurs publiees elles-memes et consigne datum
     min A_pub >= 1,15e-08 (aucun m <= 8 publie sous la porte 1e-08).
 (2) ancrage V191 rejoue (protocole verbatim alt_step/
     V191_parity_dirac_cone) : TT† bloc A1g/T1u = 16 I (defaut
     d'isotropie 5,551115123125785e-16 <= 5,6e-16, valeurs propres a
     1e-12 du json V191) ; cone exact aux 7 g de V191 :
     min gap 2,8526514483928622e-11 a 1e-12, min A <= 1,1e-15,
     rho_comm 0,7071067811865478 a 1e-12.
 (3) T0 : 32 threads + CL10_ANGLE=0,2 epingle (chk V511 recopie) ;
     unitarite de chaque W_m <= 1e-12.

DECISION BOOKEE : premier m (ordre croissant) avec gap < 1e-08 ET
A < 1e-08 ET rho > 0,5 aux trois horloges -> statut
ECHAPPEE-PASSE-SEUIL-{m} (porte W1 ouverte, m* alimente V519) ; sinon ->
ECHAPPEE-PROFONDEUR-SANS-PASSE (V519 soumettra m = 8, instance publiee).

Smoke (V518_DEV_SMOKE=1) : garde (1) complete (m ∈ {1,2,3,5,8} rejoues)
+ m = 13 mesure, aucun verdict. Duree attendue <= 10 min CPU.
Scope v518.
"""
import itertools
import json
import os
import sys
import time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "32"
os.environ["CL10_BACKEND"] = "numpy"
os.environ["CL10_ANGLE"] = "0.2"

import numpy as np         # noqa: E402
from scipy.linalg import expm                    # noqa: E402
from scipy.optimize import minimize_scalar       # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

from cl10.altcell import FactorizedCore          # noqa: E402

SMOKE = os.environ.get("V518_DEV_SMOKE") == "1"
T0_CLOCK = time.time()
checks = []
data = {}


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0_CLOCK, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log(("OK " if ok else "FAIL") + " " + name + (" " + detail if detail
                                                 else ""))
    return bool(ok)


def dump(status):
    data["checks"] = checks
    data["status"] = status
    data["verdict"] = status
    data["duree_s"] = time.time() - T0_CLOCK
    jn = ("v518_echappee_trotter_profondeur_smoke.json" if SMOKE
          else "v518_echappee_trotter_profondeur.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    out = os.path.join(HERE, "results", jn)
    with open(out, "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1)
    log("ecrit %s" % out)


G_WINDOW = [1.0 / 192.0, 1.0 / 160.0, 1.0 / 144.0]
M_REPLAY = [1, 2, 3, 5, 8]
M_LIST = [1, 2, 3, 5, 8, 13] if SMOKE else [1, 2, 3, 5, 8, 13, 21, 34, 55]
GAP_G = 1e-08            # porte W1 (gap), amendee de ZERO_G=1e-09 (V491)
ANISO_G = 1e-08          # porte W1 (anisotropie)
RHO_G = 0.5              # porte W1 (rho)
DQ = 1e-3

C = FactorizedCore((2, 2, 2), "baseline")
NS = C.nsub
GAM = np.zeros(3)

# ------------------- V491 verbatim : le groupe O_h sur le module de sites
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


# --------------------- solveur d'echappatoire V191 (reproduction des poids)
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
    """series de portes cone sur le pas W(q) (protocole V491/V191)."""
    P0 = Wfn(GAM, g)
    ev, evec = np.linalg.eig(P0)
    tgt = wrap(g * LV["A1g"])          # -192g ; phase liee = +192g mod 2pi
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


def unit_defect(U):
    return float(np.abs(U @ U.conj().T - np.eye(NS)).max())


# ---------------- V191 verbatim : ancrage TT† du couplage lineaire A1g/T1u
def v191_linear_coupling():
    cnt = 0
    best = (0.0, None, None)
    for oi, mem in enumerate(orb_list):
        dA = [np.zeros((NS, NS), dtype=complex) for _ in range(3)]
        for (i, j, v) in mem:
            for k in range(3):
                dA[k][i, j] += 1j * v[k]
        T = np.stack([basis["A1g"].conj().T @ dd @ basis["T1u"]
                      for dd in dA])
        nrm = float(np.sqrt((np.abs(T) ** 2).sum()))
        if nrm > 1e-12:
            cnt += 1
        if nrm > best[0]:
            Tm = T.reshape(3, -1)          # rows = direction k
            best = (nrm, oi, np.linalg.eigvalsh(Tm @ Tm.conj().T))
    iso = float(np.abs(best[2] - best[2].mean()).max() / best[2].mean())
    return {"orbits": cnt, "isotropy_defect": iso,
            "TTdag": [float(x) for x in best[2]]}


def v191_cone_rows():
    """lignes du cône exact V191 (P_sym, pas Trotter) aux 7 g publiés."""
    DIRS = C.dirs
    rows = []
    for g in (0.02, 0.05, 0.1, 0.2, 0.4, 0.7, 1.0):
        target = g * LV["A1g"]

        def mismatch(th):
            phv = np.angle(np.linalg.eigvals(np.linalg.matrix_power(
                C.U(np.full(45, th)), C.ns)))
            return min(abs(wrap(target - p)) for p in phv)
        grid = np.linspace(0.01, np.pi - 0.01, 1500)
        vals = np.array([mismatch(t) for t in grid])
        k = int(np.argmin(vals))
        r = minimize_scalar(mismatch, bracket=(grid[max(0, k - 1)],
                                               grid[k],
                                               grid[min(len(grid) - 1,
                                                        k + 1)]),
                            method="brent", options={"xtol": 1e-15})
        th = float(r.x)
        Vm = np.linalg.matrix_power(C.U(np.full(45, th)), C.ns)
        phv = np.angle(np.linalg.eigvals(Vm))
        php = np.angle(np.linalg.eigvals(P_sym(GAM, g)))
        gap = float(np.abs(wrap(php[:, None] + phv[None, :])).min())

        Qg = np.hstack([basis["A1g"], basis["T1u"]])
        P0 = P_sym(GAM, g)
        S = []
        for k2 in range(3):
            e = np.zeros(3)
            e[k2] = DQ
            dP = (P_sym(GAM + e, g) - P_sym(GAM - e, g)) / (2 * DQ)
            S.append(1j * Qg.conj().T @ P0.conj().T @ dP @ Qg)
        nrm = [float(np.linalg.norm(s)) for s in S]
        com = max(float(np.linalg.norm(S[i] @ S[j] - S[j] @ S[i]))
                  for i in range(3) for j in range(i + 1, 3))
        rho = com / (sum(n * n for n in nrm) / 3.0)
        sp = np.array([np.sort(np.abs(np.linalg.eigvalsh(
            dd[0] * S[0] + dd[1] * S[1] + dd[2] * S[2])))
            for dd in DIRS])
        vmax = sp.max(axis=1)
        A = float((vmax.max() - vmax.min()) / vmax.max())
        rows.append(dict(g=g, theta=th, gap=gap, A=A, rho_comm=rho,
                         v=float(vmax.max())))
    return rows


# =========================================================== le run
def main():
    th_ok = all(os.environ.get(v) == "32" for v in
                ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                 "MKL_NUM_THREADS"))
    ok_t0 = chk("T0-threads : 32 threads + CL10_ANGLE=0.2 epingle",
                th_ok and os.environ.get("CL10_ANGLE") == "0.2")
    if not ok_t0:
        dump("T0-GARDE-ECHEC")
        return 1
    data["garde_gpu"] = {"backend": "cpu", "cupy": "absent (CPU seul booke)"}

    # ---------- E_false (1) : ancres V191/V491 ----------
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

    jn491 = os.path.join(ROOT, "archive", "experiments", "root_rebuild",
                         "V491_echappee_factorisation_circuits", "results",
                         "v491_echappee_factorisation_circuits.json")
    with open(jn491) as fh:
        pub = json.load(fh)
    pub_rows = {}
    for s in pub["data"]["trotter"]:
        if s["family"] == "publiee_14_50":
            pub_rows[s["m"]] = {round(r["g"], 12): r for r in s["gates"]}
    chk("E1e : 15 entrees publiees V491 chargees (m ∈ {1,2,3,5,8}, 3 g)",
        set(pub_rows) == {1, 2, 3, 5, 8}
        and all(len(v) == 3 for v in pub_rows.values()))

    # ---------- le balayage de profondeur (garde (1) + mesure) ----------
    a_pub, b_pub = float(W_ESC[PAIR[0]]), float(W_ESC[PAIR[1]])
    sweeps = []
    replay_dev = {"gap": 0.0, "rho": 0.0, "A": 0.0}
    A_min_pub = float("inf")
    for m in M_LIST:
        Wfn = sym_trotter(a_pub, b_pub, PAIR[0], PAIR[1], m)
        rows_g = []
        for g in G_WINDOW:
            cg = cone_gates(Wfn, g)
            cg["g"] = g
            rows_g.append(cg)
            if m in M_REPLAY:
                rp = pub_rows[m][round(g, 12)]
                replay_dev["gap"] = max(replay_dev["gap"],
                                        abs(cg["gap"] - rp["gap"]))
                replay_dev["rho"] = max(replay_dev["rho"],
                                        abs(cg["rho"] - rp["rho"]))
                replay_dev["A"] = max(replay_dev["A"], abs(cg["A"] - rp["A"]))
                A_min_pub = min(A_min_pub, rp["A"])
        fid = float(np.abs(sym_trotter(a_pub, b_pub, PAIR[0], PAIR[1], m)
                           (GAM, 0.7) - P_sym(GAM, 0.7)).max())
        uni = unit_defect(Wfn(GAM, 0.7))
        sweeps.append({"family": "publiee_14_50", "m": m,
                       "fidelite_Gamma_g07": fid, "unite": uni,
                       "gates": rows_g})
        log("Trotter m=%d fid=%.3e unite=%.2e gates: %s"
            % (m, fid, uni,
               " ".join("(g=%.5f gap=%.2e ng=%d rho=%.3f A=%.2e v=%.4f)"
                        % (r["g"], r["gap"], r["ng"], r["rho"], r["A"],
                           r["v"]) for r in rows_g)))
    data["trotter"] = sweeps

    chk("E2a : replay V491 gap a <= 1e-12 (15 entrees)",
        replay_dev["gap"] <= 1e-12, "max |d gap| = %.2e" % replay_dev["gap"])
    chk("E2b : replay V491 rho a <= 1e-12", replay_dev["rho"] <= 1e-12,
        "max |d rho| = %.2e" % replay_dev["rho"])
    chk("E2c : replay V491 A a <= 5e-12 (amendement booking)",
        replay_dev["A"] <= 5e-12, "max |d A| = %.2e" % replay_dev["A"])
    chk("E2d : datum amendement - min A publie >= 1,15e-08 (aucun m <= 8 "
        "sous la porte 1e-08)", A_min_pub >= 1.15e-08,
        "min A_pub = %.6e" % A_min_pub)
    uni_max = max(s["unite"] for s in sweeps)
    chk("E2e : unitarite de chaque W_m <= 1e-12", uni_max <= 1e-12,
        "max %.2e" % uni_max)

    # ---------- E_false (2) : ancrage V191 rejoue ----------
    with open(os.path.join(ROOT, "archive", "experiments", "alt_step",
                           "V191_parity_dirac_cone", "results",
                           "v191_parity_dirac_cone.json")) as fh:
        v191 = json.load(fh)
    lc = v191["data"]["linear_coupling"]["A1g/T1u"]
    lc_new = v191_linear_coupling()
    data["v191_linear_coupling"] = {"publie": lc, "rejoue": lc_new}
    chk("E3a : TT† A1g/T1u = 16 I a 1e-12 (valeurs propres rejouees)",
        lc_new["orbits"] == lc["orbits"]
        and max(abs(a - b) for a, b in zip(lc_new["TTdag"], lc["TTdag"]))
        <= 1e-12,
        "TT† %s (defaut isotropie %.2e)" % (["%.12f" % x
                                             for x in lc_new["TTdag"]],
                                            lc_new["isotropy_defect"]))
    chk("E3b : defaut d'isotropie TT† <= 5,6e-16 (ancre 5,551115123125785e-16)",
        lc_new["isotropy_defect"] <= 5.6e-16,
        "rejoue %.6e publie %.6e" % (lc_new["isotropy_defect"],
                                     lc["isotropy_defect"]))
    rows191 = v191_cone_rows()
    pub191 = {r["g"]: r for r in v191["data"]["construction"]["rows"]}
    dgap = max(abs(r["gap"] - pub191[r["g"]]["gap"]) for r in rows191)
    drho = max(abs(r["rho_comm"] - pub191[r["g"]]["rho_comm"])
               for r in rows191)
    Amin = min(r["A"] for r in rows191)
    data["v191_cone_rows"] = rows191
    chk("E3c : cone exact V191 - gap rejoue a 1e-12 sur les 7 g "
        "(ancre 2,8526514483928622e-11)",
        dgap <= 1e-12
        and abs(min(r["gap"] for r in rows191) - 2.8526514483928622e-11)
        <= 1e-12,
        "max |d gap| = %.2e ; min gap rejoue %.6e"
        % (dgap, min(r["gap"] for r in rows191)))
    chk("E3d : cone exact V191 - anisotropie min <= 1,1e-15 "
        "(ancre 1,0408348985470997e-15)", Amin <= 1.1e-15,
        "min A rejoue %.6e publie %.6e"
        % (Amin, v191["cone_anisotropy"]))
    chk("E3e : cone exact V191 - rho_comm a 1e-12 (ancre 0,7071067811865478)",
        drho <= 1e-12 and abs(min(r["rho_comm"] for r in rows191)
                              - 0.7071067811865478) <= 1e-12,
        "max |d rho| = %.2e" % drho)

    if not all(c["pass"] for c in checks):
        dump("T0-GARDE-ECHEC")
        return 1

    # ---------- decision bookee ----------
    def passes(s):
        return all(r["gap"] < GAP_G and r["A"] < ANISO_G and r["rho"] > RHO_G
                   for r in s["gates"])
    prof = [s for s in sweeps if passes(s)]
    if SMOKE:
        status = "SMOKE-SANS-VERDICT"
    elif prof:
        mstar = min(s["m"] for s in prof)
        status = "ECHAPPEE-PASSE-SEUIL-%d" % mstar
        data["m_etoile"] = mstar
    else:
        status = "ECHAPPEE-PROFONDEUR-SANS-PASSE"
    data["passent"] = [{"m": s["m"],
                        "gates": {round(r["g"], 12):
                                  {"gap": r["gap"], "A": r["A"],
                                   "rho": r["rho"]}
                                  for r in s["gates"]}}
                       for s in prof]
    data["meilleur_par_famille"] = {
        "publiee_14_50": {
            "m_min_A": min(sweeps, key=lambda s: max(r["A"]
                                                     for r in s["gates"]))
            ["m"],
            "A_min_par_g": {
                round(g, 12): min(r["A"] for s in sweeps
                                  for r in s["gates"] if r["g"] == g)
                for g in G_WINDOW}}}
    data["smoke"] = SMOKE
    allgreen = all(c["pass"] for c in checks)
    log("statut %s (gardes %d/%d)" % (status,
                                      sum(1 for c in checks if c["pass"]),
                                      len(checks)))
    dump(status if allgreen else "T0-GARDE-ECHEC")
    return 0 if allgreen else 1


if __name__ == "__main__":
    sys.exit(main())
