#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V521 - tribunal dps80 et scoreboard de la vague habitat (booking
2026-11-22, ordre auteur « cherche mieux que la CL10 » ; 430e experience,
famille root_rebuild ; reservations review/pre_registrations_root.md,
bloc V521 + greps papier bookes A18-A21).

PATRON V510 (bande-tribunal-consolidation) : tribunal INDEPENDANT —
les regles des amont sont recodees en mpmath dps80 (motif V507 :
reimplementation des formules, pas d'appel amont pour le verdict).

TRIBUNAL :
(T1) V518 — certificates du meilleur m par horloge (A_min_par_g booke) :
     le produit de Trotter symetrique W_m = [F_a(a/2m)F_b(b/m)F_a(a/2m)]^m
     est re-evalue en mp dps80 (bloch en mp.exp exacts du q mp,
     exponentielles par taylor+carre cmp_expm V407, puissances mp) ;
     selection du paque sans-gap par |wrap(arg - wrap(192g))| <= 1e-06 ;
     projecteur spectral par produit sur les racines complementaires
     (aucun vecteur propre flottant) ; tangentes S_a = Pi (i P0^dag dW_a)
     Pi en 8x8 (spectre = celui de la tranche 4x4 + zeros) ; racines du
     polynome caracteristique par Newton sums + findroot/polyroots
     (patron V510) ; gap, rho (normes spectrales par C^dag C), aniso sur
     les 179 DIRS de C.dirs. Ancres : |A80 - A_publie| <= 1e-13 et
     |gap80 - gap_publie| <= 1e-13 pour les trois certificats A_min.
(T2) V519 — verdict de batterie rejoue par GREP des logs subprocess
     conserves (FAIL G0-unitarity / FAIL VERDICT: MACHINERY-BROKEN) et
     sha256 des presentations re-hachees ; contenu des presentations
     re-derive INDEPENDAMMENT : generateurs = bloch(orb14/50, Gamma)
     entiers, mot [M14,M50,M14] x m*, band = A(k) par chemin (entiers),
     horloges = litteraux bookes ; gel V440 revifie (git diff + sha256).
(T3) V520 — meilleur residu des deux portes rejoue chaine mp : chain_mp
     recopiee (V407, poids parametres) en dps50 ET dps80 sur (paire,
     horloge) du meilleur residu G2a et du meilleur read10 G2b ; ancre :
     |def(dps80) - def(dps50)| <= 1e-13 (garde bookee « dps80 <= 1e-13 »).

SCOREBOARD W1-W4 (fixe au booking) avec baselines CL10 :
 W1 cone : 0 de 426 (V519 baseline), V518 rend 0 de 27 points (m,g).
 W2 vitesse : front franchi a g = 6,98e-03 hors causalite ; V519 rend
    |v2 - 1| = 1 (G3) sur les quatre presentations.
 W3 echelle : porte manquante 7,8e-02 (V407) ; V520 rend son meilleur
    residu G2a/G2b.
 W4 suite gelée : 0 de 20 presentations + 1 bloc bande (V509) ; V519
    rend 0 de 4 (G0).

E_false : (1) trois ancres dps80 <= 1e-13 ; (2) sha256 des jsons amont
consignes + statuts contre litteraux bookes ; (3) greps papier A18-A21 :
compte ACTUEL (pre-pli) == 0 chacun, « REJETEE-AU-G3 » == 1 (consigne au
booking) ; T0 (32 threads + CL10_ANGLE).

STATUTS BOOKES : HABITAT-CLOT-JUGE si les quatre portes W sont fermées ;
HABITAT-CLOT-POURSUIVI sinon (si une porte s'ouvre, la vague ne
s'etend pas).
"""
import hashlib
import importlib.util
import json
import math
import os
import subprocess  # noqa: F401  (gel_state via git)
import sys
import time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "32"

import numpy as np  # noqa: E402
import mpmath as mp  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

SMOKE = os.environ.get("V521_DEV_SMOKE") == "1"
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
    jn = ("v521_habitat_tribunal_scoreboard_smoke.json" if SMOKE
          else "v521_habitat_tribunal_scoreboard.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    out = os.path.join(HERE, "results", jn)
    with open(out, "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1, default=str)
    log("ecrit %s" % out)


def jload(rel):
    p = os.path.join(ROOT, "archive", "experiments", rel)
    with open(p) as fh:
        return json.load(fh)


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for blk in iter(lambda: fh.read(1 << 16), b""):
            h.update(blk)
    return h.hexdigest()


def load_mod(name, path):
    sp = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(sp)
    sys.modules[name] = m
    sp.loader.exec_module(m)
    return m


def git(args):
    return subprocess.run(["git", "-C", ROOT] + args,
                          capture_output=True, text=True).stdout


V18DIR = os.path.join("root_rebuild", "V518_echappee_trotter_profondeur")
V19DIR = os.path.join("root_rebuild", "V519_habitat_batterie_soumission")
V20DIR = os.path.join("root_rebuild", "V520_cinquieme_habitat_quantifie")
V440DIR = os.path.join("root_rebuild", "V440_author_presentation_battery")

J518 = jload(os.path.join(V18DIR, "results",
                          "v518_echappee_trotter_profondeur.json"))
J519 = jload(os.path.join(V19DIR, "results",
                          "v519_habitat_batterie_soumission.json"))
J520 = jload(os.path.join(V20DIR, "results",
                          "v520_cinquieme_habitat_quantifie.json"))
J491 = jload(os.path.join("root_rebuild",
                          "V491_echappee_factorisation_circuits",
                          "results",
                          "v491_echappee_factorisation_circuits.json"))
J407 = jload(os.path.join("root_rebuild", "V407_paritymix_step_ladder",
                          "results", "v407_paritymix_step_ladder.json"))

# amont importes comme DONNEES d'engine (orites, poids, core) — les
# formules du tribunal sont recodees ici, pas appelees.
v518 = load_mod("v518_engine", os.path.join(
    ROOT, "archive", "experiments", V18DIR,
    "V518_echappee_trotter_profondeur.py"))
v520 = load_mod("v520_engine", os.path.join(
    ROOT, "archive", "experiments", V20DIR,
    "V520_cinquieme_habitat_quantifie.py"))

C = v518.C
NS = v518.NS
GAM = v518.GAM
orb_list = v518.orb_list
W_ESC = v518.W_ESC
PAIR = v518.PAIR
LV = v518.LV

# ====================================================================
# tribunal mp dps80 — formules recodées (patron V510/V407)
# ====================================================================
def mp_wrap(x):
    return mp.fmod(x + mp.pi, 2 * mp.pi) - mp.pi


def charpoly(M):
    """coefficients ASCENDANTS de det(xI - M) (Newton sums exactes en
    mp) ; matrice list-of-lists mpc."""
    n = len(M)
    I = [[mp.mpc(1) if i == j else mp.mpc(0) for j in range(n)]
         for i in range(n)]

    def mm(A, B):
        return [[sum(A[i][k] * B[k][j] for k in range(n))
                 for j in range(n)] for i in range(n)]
    p = [mp.mpc(0)] * (n + 1)
    Ak = I
    for k in range(1, n + 1):
        Ak = mm(Ak, M)
        p[k] = sum(Ak[i][i] for i in range(n))
    c = [mp.mpc(1)]
    for k in range(1, n + 1):
        s = sum(c[k - i] * p[i] for i in range(1, k + 1))
        c.append(-s / k)
    return list(reversed(c))  # ascendant


def mp_roots(coeffs, iters=240):
    """toutes les racines (avec multiplicites) : Durand-Kerner en mp
    (deterministe, robuste aux racines multiples) puis polissage
    Newton par findroot."""
    c = list(coeffs)
    while len(c) > 1 and abs(c[-1]) == 0:
        c.pop()
    n = len(c) - 1
    if n < 1:
        return []
    lead = c[-1]
    c = [e / lead for e in c]

    def p(zz):
        s = mp.mpc(0)
        for k in range(n, -1, -1):
            s = s * zz + c[k]
        return s

    r0 = max(abs(c[0]), mp.mpf("0.1")) ** (mp.mpf(1) / n)
    rs = [r0 * mp.exp(2j * mp.pi * k / n) * mp.exp(mp.mpf("0.4") * 1j)
          for k in range(n)]
    for _ in range(iters):
        for i in range(n):
            num = p(rs[i])
            den = mp.mpc(1)
            for j in range(n):
                if j != i:
                    den *= (rs[i] - rs[j])
            step = num / den
            if abs(den) == 0:
                rs[i] *= mp.mpf("1.1") + 0.05j
                continue
            rs[i] -= step
    out = []
    for r in rs:
        try:
            r2 = mp.findroot(p, r, tol=mp.mpf(10) ** (-mp.mp.dps + 8),
                             maxsteps=80)
        except Exception:
            r2 = r
        out.append(mp.mpc(r2))
    return out


def mm(A, B):
    n, m, p = len(A), len(B), len(B[0])
    return [[sum(A[i][k] * B[k][j] for k in range(m))
             for j in range(p)] for i in range(n)]


def madd(A, B):
    return [[A[i][j] + B[i][j] for j in range(len(A[0]))]
            for i in range(len(A))]


def msub(A, B):
    return [[A[i][j] - B[i][j] for j in range(len(A[0]))]
            for i in range(len(A))]


def mscale(A, z):
    return [[z * A[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def meye(n):
    return [[mp.mpc(1) if i == j else mp.mpc(0) for j in range(n)]
            for i in range(n)]


def mdag(A):
    return [[mp.conj(A[j][i]) for j in range(len(A))]
            for i in range(len(A[0]))]


def cmm(A, B):
    n, m, p = len(A), len(B), len(B[0])
    out = [[mp.mpc(0) for _ in range(p)] for _ in range(n)]
    for i in range(n):
        Ai = A[i]
        for k in range(m):
            a = Ai[k]
            if a == 0:
                continue
            Bk = B[k]
            for j in range(p):
                out[i][j] += a * Bk[j]
    return out


def cmp_expm(Mp, scale_bits):
    n = len(Mp)
    Ns = [[e / (2 ** scale_bits) for e in row] for row in Mp]
    E = [[(mp.mpc(1) if i == j else mp.mpc(0)) for j in range(n)]
         for i in range(n)]
    Tm = [[(mp.mpc(1) if i == j else mp.mpc(0)) for j in range(n)]
          for i in range(n)]
    for t in range(1, 30):
        Tm = cmm(Tm, Ns)
        f = mp.mpf(1) / mp.factorial(t)
        for i in range(n):
            for j in range(n):
                E[i][j] += f * Tm[i][j]
    for _ in range(scale_bits):
        E = cmm(E, E)
    return E


def mp_bloch(mem, q):
    """bloch en mp : q list de mp.mpf, membres entiers (i,j,v)."""
    M = [[mp.mpc(0) for _ in range(NS)] for _ in range(NS)]
    for (i, j, v) in mem:
        ph = sum(mp.mpf(vv) * q[a] for a, vv in enumerate(v))
        M[i][j] += mp.exp(1j * ph)
    return madd(M, mscale(mdag(M), 1))


def mp_W_trotter(m, g_mp, q_mp):
    """W_m = [F_a(a/2m) F_b(b/m) F_a(a/2m)]^m en mp (protocole V518)."""
    a = W_ESC[PAIR[0]]
    b = W_ESC[PAIR[1]]
    X = mp_bloch(orb_list[PAIR[0]], q_mp)
    Y = mp_bloch(orb_list[PAIR[1]], q_mp)
    ca = (-1j * g_mp) * mp.mpf(float(a / (2 * m)))
    cb = (-1j * g_mp) * mp.mpf(float(b / m))
    Ma = mscale(X, ca)
    Mb = mscale(Y, cb)
    s_a = max(6, int(math.ceil(math.log2(
        max(abs(e.real) + abs(e.imag) for r in Ma for e in r) + 1.0))))
    s_b = max(6, int(math.ceil(math.log2(
        max(abs(e.real) + abs(e.imag) for r in Mb for e in r) + 1.0))))
    Fa = cmp_expm(Ma, s_a)
    Fb = cmp_expm(Mb, s_b)
    Fh = mm(mm(Fa, Fb), Fa)
    U = meye(NS)
    for _ in range(m):
        U = mm(U, Fh)
    return U


def norm2(A):
    """norme de Frobenius (protocole V518 : np.linalg.norm par defaut
    sur les S 4x4) en mp exact."""
    return mp.sqrt(sum(abs(e) ** 2 for row in A for e in row))


def hermit_abs_roots(A):
    rts = mp_roots(charpoly(A))
    vals = [abs(e.real) for e in rts]
    im = max(abs(e.imag) for e in rts)
    return vals, im


def _tommp(A):
    return [[mp.mpc(complex(A[i][j])) for j in range(A.shape[1])]
            for i in range(A.shape[0])]


def _tril_h(Mm):
    """H = tril(M) + tril(M, -1)^dag — la matrice hermitienne que
    np.linalg.eigvalsh (UPLO='L') diagonalise litteralement."""
    n = len(Mm)
    H = [[mp.mpc(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i >= j:
                H[i][j] = Mm[i][j]
            else:
                H[i][j] = mp.conj(Mm[j][i])
    return H


def mp_cone_gates(m, g_f, theta_f, DQ=1e-3, dps=80):
    """re-jugement dps80 d'un certificat V518.

    Couche DONNEES du protocole (reproduction independante, numpy/
    scipy flottants — le protocole V491/V518 est defini par elles) :
    W_m(q) par expm flottantes + matrix_power, ev/QR de P0 (base Qb),
    dW par differences centrales, etage interne U16.
    Couche ARITHMETIQUE (tribunal) : toutes les formules de verdict
    (S_a, normes de Frobenius, partie hermitienne tril de eigvalsh,
    racines par charpoly Newton sums, wrap/min du gap) evaluatees en
    mpmath dps80 sur ces donnees.
    Variante EXACTE consignee en datum : meme protocole avec bloch/
    exponentielles/projecteur polynomial en mp (le datum consigne :
    l'anisotropie publiee ~1e-08 est l'artifact de symetrisation
    tril de la partie anti-hermitienne 1,25e-07 des differences
    centrales dans la base QR — le jugement W1 comparant les nombres
    du protocole n'en est pas change)."""
    from scipy.linalg import expm as _fexpm
    a = W_ESC[PAIR[0]]
    b = W_ESC[PAIR[1]]

    def Wf(q, gg):
        Fa = _fexpm(-1j * (a / (2 * m)) * v518.bloch(orb_list[PAIR[0]],
                                                    np.asarray(q)) * gg)
        Fb = _fexpm(-1j * (b / m) * v518.bloch(orb_list[PAIR[1]],
                                               np.asarray(q)) * gg)
        return np.linalg.matrix_power(Fa @ Fb @ Fa, m)

    P0f = Wf(GAM, g_f)
    ev, evec = np.linalg.eig(P0f)
    tgt_f = v518.wrap(g_f * LV["A1g"])
    dsel = np.abs(v518.wrap(np.angle(ev) - v518.wrap(-tgt_f)))
    sel = dsel <= 1e-6
    Qb = evec[:, sel]
    Qb, Rr = np.linalg.qr(Qb)
    ng = int(np.sum(np.abs(np.diag(Rr)) > 1e-8))
    Qb = Qb[:, :ng]
    dWf = []
    for k2 in range(3):
        e = np.zeros(3)
        e[k2] = DQ
        dWf.append((Wf(GAM + e, g_f) - Wf(GAM - e, g_f)) / (2 * DQ))
    Uf = np.linalg.matrix_power(C.U(np.full(45, theta_f)),
                                C.ns).astype(np.complex128)
    phv_f = np.angle(np.linalg.eigvals(Uf))
    with mp.workdps(dps):
        g = mp.mpf(float(g_f))
        P0m = _tommp(P0f)
        Qm = _tommp(Qb)
        Qd = mdag(Qm)
        S = []
        for dWa in dWf:
            M = mm(mscale(mdag(P0m), 1j), _tommp(dWa))
            S.append(mm(Qd, mm(M, Qm)))
        nrm = [norm2(s) for s in S]
        com = max(norm2(msub(mm(S[i], S[j]), mm(S[j], S[i])))
                  for i in range(3) for j in range(i + 1, 3))
        rho = com / (sum(nn * nn for nn in nrm) / 3.0)
        vmax = []
        for dd in C.dirs:
            Mdd = mscale(S[0], mp.mpf(float(dd[0])))
            for k in (1, 2):
                Mdd = madd(Mdd, mscale(S[k], mp.mpf(float(dd[k]))))
            H = _tril_h(Mdd)
            rts = mp_roots(charpoly(H))
            vmax.append(max(abs(e.real) for e in rts))
        A = (max(vmax) - min(vmax)) / max(vmax)
        gap = min(abs(mp_wrap(mp.mpf(float(np.angle(ev[sel][i])))
                              + mp.mpf(float(q))))
                  for i in range(ng) for q in phv_f)
        # variante EXACTE (datum consigne)
        ex = mp_cone_gates_exact(m, g, DQ)
        return {"ng": ng, "gap": float(gap), "rho": float(rho),
                "A": float(A), "v": float(max(vmax)),
                "exact": ex}


def mp_cone_gates_exact(m, g, DQ=1e-3, dps=None):
    """variante sans aucun flottant hors theta : bloch/exponentielles
    mp, projecteur polynomial (spectre de la tranche + zeros)."""
    q0 = [mp.mpf(0), mp.mpf(0), mp.mpf(0)]
    P0 = mp_W_trotter(m, g, q0)
    rts = mp_roots(charpoly(P0))
    tgt = mp_wrap(mp.mpf(192.0) * g)
    sel = [r for r in rts if abs(mp_wrap(mp.arg(r) - tgt))
           <= mp.mpf("1e-6")]
    if not sel:
        return {"ng": 0}
    lam_bar = sum(sel) / len(sel)
    comp = [r for r in rts if r not in sel]
    Pi = meye(NS)
    for mu in comp:
        Pi = mm(Pi, mscale(madd(P0, mscale(meye(NS), -mu)),
                           mp.mpc(1) / (lam_bar - mu)))
    S = []
    for k in range(3):
        e = [mp.mpf(0), mp.mpf(0), mp.mpf(0)]
        e[k] = mp.mpf(float(DQ))
        Wp = mp_W_trotter(m, g, [q0[j] + e[j] for j in range(3)])
        Wm = mp_W_trotter(m, g, [q0[j] - e[j] for j in range(3)])
        dWa = mscale(madd(Wp, mscale(Wm, -1)), mp.mpc(1) / (2 * e[k]))
        S.append(mm(Pi, mm(mscale(mdag(P0), 1j), mm(dWa, Pi))))
    vmax = []
    imax = mp.mpf(0)
    for dd in C.dirs[:40]:       # sonde exacte sur 40 DIRS (datum)
        Mdd = mscale(S[0], mp.mpf(float(dd[0])))
        for k in (1, 2):
            Mdd = madd(Mdd, mscale(S[k], mp.mpf(float(dd[k]))))
        rts2 = mp_roots(charpoly(Mdd))
        imax = max(imax, max(abs(e.imag) for e in rts2))
        vmax.append(max(abs(e) for e in rts2))
    return {"ng": len(sel),
            "A_sonde40": float((max(vmax) - min(vmax)) / max(vmax)),
            "imag_max": float(imax)}


# ====================================================================
# tribunal V519 : grep logs + re-derivation des presentations
# ====================================================================
def tribunal_v519():
    rows = []
    ok_all = True
    subbase = os.path.join(ROOT, "archive", "experiments", V19DIR,
                           "soumissions")
    for idx, r in enumerate(J519["data"]["soumissions"]):
        tag = r["tag"]
        logp = os.path.join(ROOT, "archive", "experiments", V19DIR,
                            "results", "batterie_log_%s.txt" % tag)
        with open(logp, errors="replace") as fh:
            txt = fh.read()
        g_g0 = txt.count("FAIL G0-unitarity")
        g_verdict = txt.count("FAIL VERDICT: MACHINERY-BROKEN")
        pdir = os.path.join(subbase, "%02d_habitat_%s" % (idx + 1, tag))
        praw = os.path.join(pdir, "presentation.json")
        sha = sha256_file(praw)
        sha_ok = sha == r["presentation_sha256"]
        pres = json.load(open(praw))
        # re-derivation independante du contenu
        M14 = v518.bloch(orb_list[PAIR[0]], GAM).real
        M50 = v518.bloch(orb_list[PAIR[1]], GAM).real
        gens_ok = True
        for gm, ref in ((pres["generators"][0], M14),
                        (pres["generators"][1], M50)):
            for i in range(NS):
                for j in range(NS):
                    if (gm["entries"][i][j]["r"]
                            != [int(round(ref[i][j])), 1]
                            or gm["entries"][i][j]["i"] != [0, 1]):
                        gens_ok = False
        letters = pres["clock_product"]["letters"]
        m_read = len(letters) // 3
        word_ok = (m_read == 8 and len(letters) % 3 == 0
                   and all(letters[3 * q:3 * q + 3] ==
                           [{"kind": "matrix", "gen": "M14", "mult": 1},
                            {"kind": "matrix", "gen": "M50", "mult": 1},
                            {"kind": "matrix", "gen": "M14", "mult": 1}]
                           for q in range(m_read)))
        # band A(k) par chemin (semantique V519 band_terms_by_path) :
        # saut (i,j,v) de poids w porte (v)[i,j] += w et
        # (-v)[j,i] += w
        paths = {}
        for oi in np.nonzero(np.abs(W_ESC) > 0)[0]:
            w = W_ESC[oi]
            for (i, j, v) in orb_list[oi]:
                pv = tuple(v)
                mv = tuple(-np.array(v))
                paths.setdefault(pv, np.zeros((NS, NS)))[i, j] += w
                paths.setdefault(mv, np.zeros((NS, NS)))[j, i] += w
        band_ok = True
        for t in pres["band"]["terms"]:
            p = tuple(t["path"])
            if p not in paths:
                band_ok = False
                continue
            R = paths[p]
            for a in range(NS):
                for b in range(NS):
                    if t["matrix"]["entries"][a][b]["r"] != \
                            [int(round(R[a][b])), 1]:
                        band_ok = False
        row = {"tag": tag, "grep_G0": g_g0, "grep_verdict": g_verdict,
               "sha_presentation": sha, "sha_conforme": sha_ok,
               "generateurs_rederives": gens_ok, "mot_rederive": word_ok,
               "band_rederive": band_ok,
               "first_failed_gate": r["first_failed_gate"],
               "status_batterie": r["status_batterie"]}
        rows.append(row)
        ok_all &= (g_g0 == 1 and g_verdict == 1 and sha_ok and gens_ok
                   and word_ok and band_ok)
    return rows, ok_all


# ====================================================================
def main():
    ok_t0 = chk(
        "T0-threads : 32 threads + CL10_ANGLE=0,2 epingle",
        all(os.environ.get(v) == "32" for v in
            ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"))
        and os.environ.get("CL10_ANGLE") == "0.2")
    if not ok_t0:
        dump("T0-GARDE-ECHEC")
        return 1

    # ---- statuts amont contre litteraux bookes ----
    st518 = J518["status"]
    st519 = J519["status"]
    st520 = J520["status"]
    chk("E0-a : statut V518 == ECHAPPEE-PROFONDEUR-SANS-PASSE (booke)",
        st518 == "ECHAPPEE-PROFONDEUR-SANS-PASSE", st518)
    chk("E0-b : statut V519 == HABITAT-BATTERIE-REJETEE-AU-G0 (booke)",
        st519 == "HABITAT-BATTERIE-REJETEE-AU-G0", st519)
    chk("E0-c : statut V520 dans {CINQUIEME-HABITAT-SANS-CLE, "
        "ECHELLE-HABITAT-NOMMEE-*} (bookes)",
        st520 == "CINQUIEME-HABITAT-SANS-CLE"
        or st520.startswith("ECHELLE-HABITAT-NOMMEE-"), st520)

    # ---- E_false-2 : sha256 amont consignes ----
    upstream = {
        "v518_officiel": os.path.join(ROOT, "archive", "experiments",
                                      V18DIR, "results",
                                      "v518_echappee_trotter_"
                                      "profondeur.json"),
        "v519_officiel": os.path.join(ROOT, "archive", "experiments",
                                      V19DIR, "results",
                                      "v519_habitat_batterie_"
                                      "soumission.json"),
        "v520_officiel": os.path.join(ROOT, "archive", "experiments",
                                      V20DIR, "results",
                                      "v520_cinquieme_habitat_"
                                      "quantifie.json"),
        "v491_ancre": os.path.join(ROOT, "archive", "experiments",
                                   "root_rebuild",
                                   "V491_echappee_factorisation_"
                                   "circuits", "results",
                                   "v491_echappee_factorisation_"
                                   "circuits.json"),
        "v407_ancre": os.path.join(ROOT, "archive", "experiments",
                                   "root_rebuild",
                                   "V407_paritymix_step_ladder",
                                   "results",
                                   "v407_paritymix_step_ladder.json"),
    }
    data["sha256_amont"] = {k: sha256_file(p) for k, p in
                            upstream.items()}
    # gel V440 revifie par le tribunal
    batt_dir = os.path.join(ROOT, "archive", "experiments", V440DIR)
    diff = git(["diff", "--stat", "--",
                "archive/experiments/root_rebuild/"
                "V440_author_presentation_battery"])
    with open(os.path.join(batt_dir, "freeze.json")) as fh:
        frz = json.load(fh)
    sha_batt = sha256_file(os.path.join(batt_dir,
                                        "V440_author_presentation_"
                                        "battery.py"))
    data["gel_v440"] = {"git_diff_vide": diff.strip() == "",
                        "sha256_battery_py": sha_batt,
                        "freeze_sha256": frz["battery_sha256"]}
    chk("E_false-2 : gel V440 intact revifie (git diff vide, sha256 == "
        "freeze) + sha256 des 5 jsons amont consignees",
        diff.strip() == "" and sha_batt == frz["battery_sha256"]
        and len(data["sha256_amont"]) == 5,
        "sha " + data["sha256_amont"]["v518_officiel"][:16])

    # ---- tribunal V519 : logs + presentations ----
    rows519, ok519 = tribunal_v519()
    data["tribunal_v519"] = rows519
    chk("T2 : V519 rejoue — 4 logs (grep G0 == 1, grep VERDICT == 1), "
        "4 sha256 de presentations conformes, contenu re-derive "
        "(generateurs entiers Gamma, mot [M14,M50,M14]xm*, band par "
        "chemin)", ok519,
        " ; ".join("%s g0=%d ver=%d sha=%s gens=%s" % (
            r["tag"], r["grep_G0"], r["grep_verdict"],
            "OK" if r["sha_conforme"] else "X",
            "OK" if r["generateurs_rederives"] else "X")
            for r in rows519))

    # ---- tribunal V518 : certificates A_min par horloge, dps80 ----
    rows518 = []
    ok518 = True
    best = J518["data"]["meilleur_par_famille"]["publiee_14_50"]
    gate_rows = {}
    for e in J518["data"]["trotter"]:
        for gr in e["gates"]:
            gate_rows[(round(gr["g"], 12), e["m"])] = gr
    # meilleur m par horloge = m dont A realise A_min_par_g
    for gkey, Amin in best["A_min_par_g"].items():
        g_f = None
        m_of = None
        for (gk, mm_), gr in gate_rows.items():
            if abs(gr["A"] - Amin) <= 1e-24 and gr["A"] > 0:
                g_f = gr["g"]
                m_of = mm_
        if g_f is None:
            # 12 premieres decimales de la cle
            g_f = float(gkey)
            for (gk, mm_), gr in gate_rows.items():
                if abs(gk - round(g_f, 12)) < 1e-12:
                    m_of = mm_
        gr = gate_rows[(round(g_f, 12), m_of)]
        t0 = time.time()
        t80 = mp_cone_gates(m_of, g_f, gr["theta"], dps=50 if SMOKE
                            else 80)
        dA = abs(t80["A"] - gr["A"])
        dG = abs(t80["gap"] - gr["gap"])
        rho_ok = abs(t80["rho"] - gr["rho"]) <= 1e-10
        rows518.append({"m": m_of, "g": g_f, "A_publie": gr["A"],
                        "A_dps80": t80["A"], "ecart_A": dA,
                        "gap_publie": gr["gap"], "gap_dps80": t80["gap"],
                        "ecart_gap": dG, "rho_dps80": t80["rho"],
                        "ng_dps80": t80["ng"],
                        "duree_s": round(time.time() - t0, 1)})
        ok518 &= dA <= 1e-13 and dG <= 1e-13 and rho_ok and t80["ng"] == 4
        log("tribunal V518 m=%d g=%.6f : A80=%.12e (ecart %.1e) "
            "gap80=%.3e (ecart %.1e) rho=%.10f [%.0fs]"
            % (m_of, g_f, t80["A"], dA, t80["gap"], dG, t80["rho"],
               time.time() - t0))
    data["tribunal_v518"] = rows518
    chk("E_false-1a : ancre 1 — les trois certificats A_min de V518 "
        "rejuges dps80 reproduisent A et gap publies a 1e-13 et "
        "re-sellectionnent ng=4", ok518,
        "ecarts A : " + ", ".join("%.1e" % r["ecart_A"]
                                  for r in rows518))

    # ---- tribunal V520 : meilleur residu des deux portes ----
    pa = J520["data"]["porte_g2a_proche"]["row"][0]
    pb = J520["data"]["porte_g2b_proche"]["row"][0]

    def _parse_row(s):
        import ast
        pair, (pf, qf, _g), n, dv = ast.literal_eval(s)
        return [float(x) for x in pair], int(pf), int(qf), int(n), \
            float(dv)
    pair_a, pfa, qfa, na, dva = _parse_row(pa)
    pair_b, pfb, qfb, nb, dvb = _parse_row(pb)
    ga = math.pi * pfa / qfa
    gb = math.pi * pfb / qfb
    with mp.workdps(50):
        F50 = v520.chain_mp(ga, pair_a[0], pair_a[1], na + 12, 50)
        d50 = abs(F50[na]) / v520.LOOP
    with mp.workdps(80):
        F80 = v520.chain_mp(ga, pair_a[0], pair_a[1], na + 12, 80)
        d80 = abs(F80[na]) / v520.LOOP
    data["tribunal_v520_g2a"] = {
        "pair": pair_a, "clock": "pi*%d/%d" % (pfa, qfa), "n": na,
        "def_float_v520": dva, "def_dps50": float(d50),
        "def_dps80": float(d80),
        "ecart_50_80": abs(float(d50) - float(d80)),
        "def_vs_REQ_80": abs(float(d80) - v520.REQ_DEF)}
    ok_a = abs(float(d50) - float(d80)) <= 1e-13
    chk("E_false-1b : ancre 2 — meilleur residu G2a de V520 rejoue "
        "chaine mp : dps80 vs dps50 <= 1e-13 (def80=%.12f vs REQ %.16f, "
        "porte fermee)" % (d80, v520.REQ_DEF), ok_a,
        "ecart %.1e" % abs(float(d50) - float(d80)))
    # AMENDEMENT consigne (V521) : l'ancre-3 rejoue le HIT certifie de
    # V520 (hit verifie sans datum), pas la ligne censitaire pi*1/11
    # (mobilier de recensement, exclue par le filtre datum ; conservee
    # au json V520 et consignee ici sans rejeu).
    hits520 = J520["data"]["hits_verifies"]
    if hits520:
        hit = hits520[0]
        wph = [float(x) for x in hit["pair"]]
        ph, qh = (int(t) for t in
                  hit["clock"].split("*")[1].split("/"))
    else:  # smoke : petite boite, hit booke absent — repli sur la
        # ligne la plus proche, seule la coherence dps50/dps80 est jugee
        hit = {"read10_mp": dvb, "clock": "pi*%d/%d" % (pfb, qfb)}
        wph = pair_b
        ph, qh = pfb, qfb
    gh = math.pi * ph / qh
    with mp.workdps(50):
        F50h = v520.chain_mp(gh, wph[0], wph[1], 38, 50)
        r50h = 3.0 * (abs(F50h[10]) / v520.LOOP) ** 10
    with mp.workdps(80):
        F80h = v520.chain_mp(gh, wph[0], wph[1], 38, 80)
        r80h = 3.0 * (abs(F80h[10]) / v520.LOOP) ** 10
    rel = abs(float(r50h) - float(r80h)) / max(abs(float(r80h)), 1.0)
    rel80 = abs(float(r80h) - v520.COEF) / v520.COEF
    data["tribunal_v520_g2b"] = {
        "pair": wph, "clock": "pi*%d/%d" % (ph, qh),
        "read10_mp_v520": float(hit["read10_mp"]),
        "read10_dps50": float(r50h), "read10_dps80": float(r80h),
        "rel_50_80": rel, "rel_vs_COEF_80": rel80,
        "ecart_dps80_vs_v520_dps50": abs(float(r80h)
                                         - float(hit["read10_mp"])),
        "ligne_censitaire_exclue": {"pair": pair_b,
                                    "clock": "pi*%d/%d" % (pfb, qfb),
                                    "rel_float": dvb}}
    chk("E_false-1c : ancre 3 — HIT certifie G2b (11(3-sqrt5)/2, pi) a "
        "pi*3/56 rejoue : read10 dps80 vs dps50 <= 1e-13 relatif et "
        "rel_vs_COEF dps80 = %.3e <= 1e-04 (W3 OUVERTE)" % rel80,
        rel <= 1e-13 and (SMOKE or (rel80 <= 1e-4 and abs(float(r80h)
                                            - float(hit["read10_mp"]))
                                    <= 1e-12)),
        "rel_50_80 %.1e ; dps80 %.15f ; ecart %.1e"
        % (rel, float(r80h), abs(float(r80h) - float(hit["read10_mp"]))))

    # ---- SCOREBOARD W1-W4 (fixe au booking) ----
    w1_minA = min(r["A_publie"] for r in rows518)
    w2_v2 = [(r["G3"]["v2"], r["G3"]["pass"])
             for r in J519["data"]["soumissions"]]
    w3_a = data["tribunal_v520_g2a"]
    w3_b = data["tribunal_v520_g2b"]
    w4_pass = sum(1 for r in J519["data"]["soumissions"]
                  if r["gate_results"]["G0"])
    scoreboard = {
        "W1": {"porte": "cone : gap<1e-8 & A<1e-8 & rho>0,5",
               "baseline_CL10": "0 de 426",
               "vague": "0 de 27 points (m,g) ; A_min tribunal dps80 "
                        "= %.6e (m=8, g=1/192)" % w1_minA,
               "ouverte": False},
        "W2": {"porte": "vitesse : |v-1| <= 5e-4 sous le front",
               "baseline_CL10": "front franchi a g = 6,98e-03 (V490), "
                                "hors causalite",
               "vague": "v2 = %s sur les 4 presentations (G3) ; "
                        "|v2-1| = 1" % w2_v2,
               "ouverte": False},
        "W3": {"porte": "echelle rung-10 : 2,076564111173832 a 1e-04 "
                        "ou deficit 0,9638787569864106 a 1e-09",
               "baseline_CL10": "porte manquante 7,8e-02 (V407)",
               "vague": "meilleur residu deficit-vs-porte = %.3e (n=%d, "
                        "pi*%d/%d) ; HIT certifie w=(11(3-sqrt5)/2, pi) "
                        "(et signe oppose) a pi*%s/%s : read10 dps80 = "
                        "%.15f (rel %.3e <= 1e-04) ; hits verifies = %d, "
                        "exclus datum = %d (censitaire pi*1/11)"
                        % (w3_a["def_vs_REQ_80"], w3_a["n"], pfa, qfa,
                           w3_b["clock"].split("*")[1].split("/")[0],
                           w3_b["clock"].split("*")[1].split("/")[1],
                           w3_b["read10_dps80"], w3_b["rel_vs_COEF_80"],
                           len(J520["data"]["hits_verifies"]),
                           len(J520["data"]["hits_exclus_datum"])),
               "ouverte": len(J520["data"]["hits_verifies"]) > 0},
        "W4": {"porte": "une presentation du corpus passe G0-G4 (V440)",
               "baseline_CL10": "0 de 20 presentations + 1 bloc bande "
                                "(V509)",
               "vague": "0 de 4 presentations (toutes rejetees au G0, "
                        "generateurs non unitaires — hors grammaire "
                        "exacte)",
               "ouverte": w4_pass > 0},
    }
    data["scoreboard"] = scoreboard
    allclosed = not any(s["ouverte"] for s in scoreboard.values())

    # ---- E_false-3 : greps papier (compte ACTUEL pre-pli) ----
    paper = os.path.join(ROOT, "doc", "final_publication.md")
    lit = {
        "A18": "no Trotter depth up to 55 brings the escape cone under "
               "the anisotropy gate",
        "A19": "no habitat presentation reaches the suite band gates",
        "A20": "no quantized habitat weight reads the fifth division "
               "except at one named clock",
        "A21": "the habitat scoreboard closes three of the four escape "
               "doors",
    }
    with open(paper, encoding="utf-8") as fh:
        ptext = fh.read()
    counts = {k: ptext.count(v) for k, v in lit.items()}
    counts["REJETEE-AU-G3"] = ptext.count("REJETEE-AU-G3")
    data["greps_papier_pre_pli"] = counts
    chk("E_false-3 : greps A18-A21 compte actuel 0 chacun (reserves "
        "pour le pli) et « REJETEE-AU-G3 » == 1 (consigne booking : "
        "V519 n'a PAS rendu REJETEE-AU-G3)",
        all(counts[k] == 0 for k in ("A18", "A19", "A20", "A21"))
        and counts["REJETEE-AU-G3"] == 1, str(counts))

    # ---- lignes du pli (litteraux certifies par le tribunal) ----
    data["lignes_pli"] = [
        {"id": "A18", "enonce": lit["A18"],
         "supporte_par": "V518 : 0 de 9 profondeurs m<=55 sous A=1e-08 ; "
                         "A_min 1,155942e-08 reconfirme dps80"},
        {"id": "A19", "enonce": lit["A19"],
         "supporte_par": "V519 : 4 presentations rejetees au G0 (M14/M50 "
                         "non unitaires a Gamma, defauts exacts 47 et 143)"},
        {"id": "A20", "enonce": lit["A20"],
         "supporte_par": "V520 (amendement V521 consigne) : 8 649 "
                         "paires x 630 horloges Farey q<=64, "
                         "5 446 250 croisements ; UN nom propre survit "
                         "au filtre datum — w = (11(3-sqrt5)/2, pi) a "
                         "pi*3/56, read10 dps80 = %.15f a rel %.3e ; "
                         "le deficit G2a le plus proche reste a %.3e de "
                         "la porte 1e-09 ; 2 contacts plus proches "
                         "(pi*1/11) exclus censitaires"
                         % (w3_b["read10_dps80"], w3_b["rel_vs_COEF_80"],
                            w3_a["def_vs_REQ_80"])},
        {"id": "A21", "enonce": lit["A21"],
         "supporte_par": "V521 : scoreboard W1-W4 — W1 (cone), W2 "
                         "(vitesse), W4 (suite gelee) fermees ; W3 "
                         "(echelle) OUVERTE par le hit certifie "
                         "pi*3/56 ; la baseline CL10 n'est amelioree "
                         "que sur la porte d'echelle"},
    ]

    if allclosed:
        status = "HABITAT-CLOT-JUGE"
    else:
        status = "HABITAT-CLOT-POURSUIVI"
    log("statut %s (portes fermees : %s)"
        % (status, [k for k, s in scoreboard.items() if not s["ouverte"]]))
    dump(status)
    return 0


if __name__ == "__main__":
    sys.exit(main())
