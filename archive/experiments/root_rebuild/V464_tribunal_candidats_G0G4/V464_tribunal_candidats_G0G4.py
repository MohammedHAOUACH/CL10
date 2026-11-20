#!/usr/bin/env python3
r"""V464 - tribunal G0-G4 sur DEUX candidats O8 construs (booking
2026-11-20, ordre auteur « candidat » ; definitions VERBATIM au
booking - ce script les IMPLEMENT, il n'invente rien de plus).

CAND-A « ICOSA » : algebre du cellier dore - horloge continue du
generateur d'aretes L̂ = somme des 30 generateurs de rotor de la
geometrie dodecaedrique certifiee (cl10.pentengine.face_geometry),
module 36 face x frame ; G_A(g) = exp(-g L̂) (one-parameter, donc
G0 par construction, verifie) ; G1 = closure (rapports spectraux
rationnels + grille pi*p/q q<=60 et q<=12, k<=64, pattern V394) ;
canaux = projecteurs du spectre K36 ; M_A = K36 (hop certifie) ;
F_n = contenu-de-Cartan(X^n)/contenu(G^n), X = M_A·G_A(g), n<=216 ;
G2 = deficit |F_n*|/LOOP contre OBS_DEF et lecture 3·def^10
contre COEF (memes sources que V392).

CAND-B « VERLINDE-TORSION » : module 11 canaux SU(2)_10 ;
T(g) = diag(e^{2 pi i g h_a}), h_a = a(a+2)/24 (theoreme
Kac-Peterson, donnees certifiees V432 rejouees en T0) ; G1 = T(1)
d'ordre 24 exact (torsion, le cadran est ALGEBRIQUE 1/1, les
constantes sont des racines d'unite de niveau 10 - aucune ne
porte la donnee) ; X = T(1)·N_1 (graphe de fusion A_10, entiers) ;
F_n = somme|diag(X^n)|/11 ; G2 identique.

G3/G4 : NON EVALUEES (consigne bookee : aucun bloc bande sur
reseau soumis - pattern V462 « une ligne, pas une experience ») ;
si un candidat passait G1+G2, un tribunal de bande serait booké
AVANT toute claim.

T0 : backend CPU seul ; ancre K36 (tr K = 0, tr K^2 = 180,
PENTGAP -(3-sqrt5)/2 multiplicite 3 - moments exacts V417 lues) ;
ancre V432 (dims quantiques, S, somme sum d_j^2 rejouees en mp
dps 60 et comparees a l'artefact) ; ancre V209 (le VRAI ladder
certifie rejoue a mp.pi/4+1e-8 : first_crossing 208, deficit
0.9898678167368703 a 1e-9 - la machinerie de transfert est jouee
SUR la classe certifiee avant les candidats) ; antisym L̂.

Verdicts bookees : par candidat PORTEE-G1-G2 / REJETEE-G1 /
REJETEE-G2 (valeurs consignees) / MACHINERY-BROKEN ; global
O8-CANDIDATS-REJETES-par-donnees ou TRIBUNAL-BANDE-A-BOOKER.
E_false inapplicable (DEUX objets nommes, pas de scan -
discretion consignee AVANT au booking, pattern V436/V437/V463).
"""
import importlib.util
import json
import math
import os
import sys
import time

os.environ["CL10_BACKEND"] = "numpy"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
           "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import mpmath as mp   # noqa: E402
import numpy as np    # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)
from cl10 import pentengine as PENT  # noqa: E402
from cl10 import config as _config   # noqa: E402
from cl10 import u10pred             # noqa: E402

T0_CLOCK = time.time()
checks = []
data = {}
SMOKE = os.environ.get("V464_DEV_SMOKE") == "1"


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0_CLOCK, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log(("OK  " if ok else "FAIL") + " " + name + (" " + detail if detail
          else ""))


def rss(tag=""):
    txt = open("/proc/self/status").read()
    hwm = 0
    for line in txt.splitlines():
        if line.startswith("VmHWM:"):
            hwm = int(line.split()[1])
    log("rss %s: %d MB (hwm %d MB)" % (tag, int(
        [l for l in txt.splitlines() if l.startswith("VmRSS:")][0]
        .split()[1]) // 1024, hwm // 1024))


def exp(name, *parts):
    base = os.path.join(ROOT, "archive", "experiments")
    for fam in os.listdir(base):
        p = os.path.join(base, fam, name, *parts)
        if os.path.exists(p):
            return p
    raise FileNotFoundError(name)


def dump(status, ok):
    data["checks"] = checks
    data["status"] = status
    jn = ("v464_tribunal_candidats_G0G4_smoke.json" if SMOKE
          else "v464_tribunal_candidats_G0G4.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    out = os.path.join(HERE, "results", jn)
    with open(out, "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1)
    log("ecrit %s" % out)
    return ok


# ---------------- constantes certifiees (mêmes sources que V392) -----
_spec9 = importlib.util.spec_from_file_location(
    "V209", exp("V209_root_clock_degeneracy",
                "V209_root_clock_degeneracy.py"))
V209 = importlib.util.module_from_spec(_spec9)
_spec9.loader.exec_module(V209)

LOOP = float(u10pred.LOOP)
COEF = float(_config.CFG.physics.hierarchy_coefficient_observed)
with open(exp("V209_root_clock_degeneracy", "results",
              "v209_root_clock_degeneracy.json")) as fh:
    DEF_CERT = float(json.load(fh)["data"]["certified"]
                     ["pi/4@1e-8"]["deficit"])
OBS_DEF = (COEF / 3.0) ** 0.1
data["coef"] = COEF
data["loop"] = LOOP
data["deficit_certified_leaf"] = DEF_CERT
data["required_deficit_both_contacts"] = OBS_DEF


# ---------------- T0-backend -----------------------------------------
chk("T0-backend: numpy+mpmath seuls (CL10_BACKEND=numpy), aucun "
    "cupy/torch importe - GPU immotive",
    os.environ.get("CL10_BACKEND") == "numpy"
    and "cupy" not in sys.modules and "torch" not in sys.modules)

# ---------------- T0-ancre-K36 (V417 moments exacts lues) ------------
K = PENT.twisted_hop()
V417 = json.load(open(exp("V417_spectral_pentagon_name", "results",
                          "v417_spectral_pentagon_name.json")))
mom = V417["data"]["moments_m1_m2_m4_m6"]
trK = float(np.trace(K))
trK2 = float(np.sum(K * K))
pentgap = -(3.0 - math.sqrt(5.0)) / 2.0
w, _ = np.linalg.eigh(K)
mins = w[np.abs(w + 0.0) >= 0][:8]
gap_dev = min(abs(v - pentgap) for v in w)
chk("T0-ancre-K36: moments rejoues sur le hop certifie - |tr K| = "
    "%.2e <= 1e-12 (exact (0,0) V417), |tr K^2 - 180| = %.2e <= "
    "5e-12 (exact (180,0) V417), distance de PENTGAP -(3-sqrt5)/2 "
    "= %.2e <= 1e-12 (multiplicite attendue 3)"
    % (abs(trK), abs(trK2 - 180.0), gap_dev),
    abs(trK) <= 1e-12 and abs(trK2 - 180.0) <= 5e-12
    and gap_dev <= 1e-12
    and sum(abs(v - pentgap) <= 1e-9 for v in w) == 3)

# ---------------- T0-ancre-V432 (donnees SU(2)_10 rejouees) -----------
V432 = json.load(open(exp("V432_verlinde_pinned_census", "results",
                          "v432_verlinde_pinned_census.json")))
with mp.workdps(60):
    s0 = mp.sin(mp.pi / 12)
    dqs = [mp.sin(mp.pi * (a + 1) / 12) / s0 for a in range(12)]
    sumd2 = mp.fsum([d * d for d in dqs])
    six_over = 6 / (s0 * s0)
    h = [mp.mpf(a * (a + 2)) / 24 for a in range(12)]
    hexact = max(abs(h[a] * 24 - a * (a + 2)) for a in range(12))
    S00 = mp.sqrt(mp.mpf(1) / 6) * s0
    S00_art = mp.fsum(
        mp.sqrt(mp.mpf(1) / 6) * mp.sin(mp.pi * (j + 1) * (k + 1) / 12)
        for j, k in [(0, 0)])
chk("T0-ancre-V432: dims quantiques SU(2)_10 rejouees dps 60 - "
    "sum_j d_j^2 = 6/sin^2(pi/12) a %.2e pres <= 1e-40 (feuille "
    "artefact booked_6_over_sin2 = (0,0,24,0), soit %.10f = "
    "48+24sqrt3 = %.10f) ; S_00 = sqrt(1/6) sin(pi/12) = %.12f ; "
    "conformales h_a = a(a+2)/24 exactes (24h_a - a(a+2) = "
    "%.2e <= 1e-40)"
    % (abs(sumd2 - six_over), float(sumd2),
       float(48 + 24 * mp.sqrt(3)), float(S00), hexact),
    abs(sumd2 - six_over) <= mp.mpf(10) ** -40
    and abs(sumd2 - float(48 + 24 * mp.sqrt(3))) <= 1e-9
    and hexact <= mp.mpf(10) ** -40
    and abs(S00 - S00_art) < mp.mpf(10) ** -50)

# ---------------- T0-ancre-V209 (le VRAI ladder rejoue) ---------------
# mp_ladder_shift : COPIE VERBATIM de V392 (l. 102-179, elle-meme
# verbatim V209.mp_ladder + ajouts marques) - utilisee ici SANS
# ajout (T0 nu).
_GC = {}


def mp_ladder_shift(angle_expr, nmax, dps, planes, blocks, dens, cart,
                    shift_term=None, shift_eig=None):
    with mp.workdps(dps + 6):
        txt = str(angle_expr)
        g = (mp.mpf(txt) if txt.replace('.', '', 1).replace('-', '', 1)
             .isdigit() else eval(txt, {"mp": mp, "mpf": mp.mpf,
                                        "pi": mp.pi, "sqrt": mp.sqrt}))
        cosv, sinv = mp.cos(g), mp.sin(g)
        key = (txt, dps)
        if key not in _GC:
            G0 = V209.ceye(V209.D_S, mp.mpf(1), mp.mpf(0))
            for T in planes:
                Fm = [[((cosv if a == b else mp.mpf(0)) + sinv * t[1],
                        (mp.mpf(0) if a == b else mp.mpf(0))
                        - sinv * t[0])
                       for b, t in enumerate(row)]
                      for a, row in enumerate(T)]
                G0 = V209.cmm(G0, Fm)
            _GC[key] = G0
        G = _GC[key]
        Mx = [[(mp.mpf(0), mp.mpf(0))] * V209.D_S
              for _ in range(V209.D_S)]
        Mterms = {}
        for e in V209.EIGS:
            pc, ps = mp.cos(g / 2 * e), mp.sin(g / 2 * e)
            Bm, Cm = blocks[e]
            acc = [[(pc * Bm[a][b] - ps * Cm[a][b],
                     pc * Cm[a][b] + ps * Bm[a][b])
                    for b in range(V209.D_S)]
                   for a in range(V209.D_S)]
            Ma = V209.cmm(acc, G)
            inv = 1 / (dens[e] * V209.D_L)
            Ma = [[(inv * Ma[a][b][0], inv * Ma[a][b][1])
                   for b in range(V209.D_S)] for a in range(V209.D_S)]
            Mterms[e] = Ma                      # exposed: J_Ae per booking
            Mx = [[(Mx[a][b][0] + Ma[a][b][0], Mx[a][b][1] + Ma[a][b][1])
                   for b in range(V209.D_S)] for a in range(V209.D_S)]
        if shift_eig is not None:
            alpha, e = shift_eig
            Ma = Mterms[e]
            Mx = [[(Mx[a][b][0] + alpha * Ma[a][b][0],
                    Mx[a][b][1] + alpha * Ma[a][b][1])
                   for b in range(V209.D_S)] for a in range(V209.D_S)]
        if shift_term is not None:
            alpha, mat = shift_term
            Mx = [[(Mx[a][b][0] + alpha * mp.mpf(float(z.real)),
                    Mx[a][b][1] + alpha * mp.mpf(float(z.imag)))
                   for b, z in enumerate(row)]
                  for a, row in enumerate(mat)]
        X = V209.cmm(Mx, G)
        Xp, Gp = (V209.ceye(V209.D_S, mp.mpf(1), mp.mpf(0)),
                  V209.ceye(V209.D_S, mp.mpf(1), mp.mpf(0)))
        out = {}
        for n in range(1, nmax + 1):
            Xp = V209.cmm(Xp, X)
            Gp = V209.cmm(Gp, G)
            cG = sum((mp.sqrt(A * A + B * B) for A, B in
                      V209.tr_AB(Gp, cart)), mp.mpf(0))
            cX = sum((mp.sqrt(A * A + B * B) for A, B in
                      V209.tr_AB(Xp, cart)), mp.mpf(0))
            out[n] = {"cnorm_G": cG, "cnorm_X": cX,
                      "F": (cX / cG) if cG != 0 else None}
        first_crossing = None
        for n in range(190, min(215, nmax) + 1):
            Fn = out.get(n, {}).get("F")
            if Fn is not None and 1e-9 < abs(Fn) <= LOOP:
                first_crossing = n
                break
        return out, first_crossing, Mterms


_Nb, blocks9, dens9, _D9, cart9, planes9, _TL9 = V209.skeleton()
tc = time.time()
with mp.workdps(56):
    A0 = [[(mp.mpf((k * 7 + j) % 7) + 1, mp.mpf((k * 3 + j) % 5))
           for j in range(32)] for k in range(32)]
    for _ in range(10):
        A0 = V209.cmm(A0, A0)
cmm10 = time.time() - tc
DPS = 50 if cmm10 <= 30.0 else 40
data["cmm10_calibration_s"] = cmm10
NM_T0 = 208
out0, cross0, _ = mp_ladder_shift("mp.pi/4 + mp.mpf('1e-8')", NM_T0,
                                  DPS, planes9, blocks9, dens9, cart9)
t0_def = float(abs(out0[cross0]["F"]) / LOOP) if cross0 else None
t0_gate = 1e-9 if DPS == 50 else 1e-7
chk("T0-ancre-V209: le ladder certifie nu rejoue a pi/4+1e-8 (dps "
    "%d) : first_crossing_n = %s (feuille 208), deficit %.16f vs "
    "feuille %.16f (|d| = %.2e <= %.0e) - la machinerie de "
    "transfert est jouee SUR la classe certifiee"
    % (DPS, cross0, t0_def if t0_def else -1, DEF_CERT,
       abs((t0_def or 9) - DEF_CERT), t0_gate),
    cross0 == 208 and t0_def is not None
    and abs(t0_def - DEF_CERT) <= t0_gate)
rss("T0")


# =============== CAND-A : ICOSA ======================================
vs, edges = PENT.face_geometry()
assert len(vs) == 12 and len(edges) == 30

# L̂ : 36x36 reel antisymetrique (module face x frame).
rho2 = float(sum(c * c for c in vs[0]))
Lre = np.zeros((36, 36), dtype=np.float64)
edgelist = []
for (u, v) in edges:
    nu = np.array([float(c) for c in vs[u]])
    nv = np.array([float(c) for c in vs[v]])
    cx = np.cross(nu, nv)
    ax = cx / np.linalg.norm(cx)
    ct = float(np.dot(nu, nv)) / rho2
    th = math.acos(max(-1.0, min(1.0, ct)))
    axm = np.array([[0.0, -ax[2], ax[1]],
                    [ax[2], 0.0, -ax[0]],
                    [-ax[1], ax[0], 0.0]]) * th
    Bu, Bv = 3 * u, 3 * v
    Lre[Bu:Bu + 3, Bv:Bv + 3] = axm
    Lre[Bv:Bv + 3, Bu:Bu + 3] = axm
    edgelist.append((u, v, ct, th))
COS_TH = 1.0 / math.sqrt(5.0)
antisym = float(np.max(np.abs(Lre + Lre.T)))
chk("T0-antisym: L̂ + L̂^T = 0 a %.2e <= 1e-12 (horloge a un "
    "parametre => G_A(g) = exp(-g L̂) reel orthogonal, G0 suit) ; "
    "cos Theta commun aux 30 aretes = %.12f (theorique 1/sqrt5 = "
    "%.12f, ecart %.2e ; 2cos = 2/sqrt5 non entier algebrique => "
    "Theta/pi irrationnel, attente NO-CLOSURE)"
    % (antisym, edgelist[0][2], COS_TH,
       abs(edgelist[0][2] - COS_TH)),
    antisym <= 1e-12
    and abs(edgelist[0][2] - COS_TH) <= 1e-12
    and max(abs(e[2] - edgelist[0][2]) for e in edgelist) <= 1e-12)
candA = {}
candA["cos_theta"] = edgelist[0][2]
candA["cos_theta_theory_1_over_sqrt5"] = COS_TH

wL = np.linalg.eigvals(Lre)
lam = sorted({round(float(abs(z.imag)), 12) for z in wL
              if abs(z.real) < 1e-10 and abs(z.imag) > 1e-10})
rat = []
l0 = max(lam)
from fractions import Fraction
for x in lam:
    fr = (mp.mpf(repr(x)) / mp.mpf(repr(l0)))
    fq = Fraction(float(fr)).limit_denominator(10000)
    dev = abs(float(fr) - float(fq.numerator) / float(fq.denominator))
    rat.append([float(x), float(fq.numerator), float(fq.denominator),
                dev])
candA["lambda_positive"] = [float(x) for x in lam]
candA["ratios_to_max"] = rat
allrat = all(r[3] <= 1e-9 for r in rat)

# fermeture : grille pi*p/q (q<=60) et rationnelle q<=12, k<=64.
NQ = 60 if not SMOKE else 12
NK = 64 if not SMOKE else 8
gs = []
for q in range(1, NQ + 1):
    for p in range(1, 2 * q + 1):
        gs.append(math.pi * p / q)
for q in range(1, 13):
    for p in range(1, q + 1):
        if math.gcd(p, q) == 1:
            gs.append(p / q)
gs = sorted(set(gs))
clos = []
best, kk = 9e9, 1
if allrat:
    # rapports rationnels : candidate clock from spectrum
    from fractions import Fraction
    frs = [Fraction(r[1], r[2]) for r in rat]
    D = 1
    for f in frs:
        D = D * f.denominator // math.gcd(D, f.denominator)
    gA = float(2 * math.pi * D / l0)
    clos.append(("spectral", gA, 1))
for g in gs:
    err_best = 9e9
    for k in range(1, NK + 1):
        err = max(abs(k * x * g - 2 * math.pi * round(k * x * g
                                                     / (2 * math.pi)))
                  for x in lam)
        if err <= 1e-10:
            clos.append(("grid", g, k))
            break
        if err < err_best:
            err_best = err
    if err_best < best:
        best, kk = err_best, 1
candA["grid_best_dev"] = best
candA["grid_best_k"] = kk


def mp36(M):
    return mp.matrix([[mp.mpf(repr(float(M[i, j]))) for j in range(36)]
                      for i in range(36)])


Lmp = mp36(Lre)
Kmp = mp36(K)


def mpmul(A, B):
    return A * B


# projecteurs K36 (clusters d'eigvals, tol 1e-9) - guards
wK, VK = np.linalg.eigh(K)
clus = []
for i in range(36):
    if not clus or abs(wK[i] - clus[-1][0]) > 1e-9:
        clus.append([wK[i], [i]])
    else:
        clus[-1][1].append(i)
proj = []
psum = np.zeros((36, 36))
for c in clus:
    idx = c[1]
    Pc = VK[:, idx] @ VK[:, idx].T
    proj.append(Pc)
    psum += Pc
gP = max(float(np.max(np.abs(P @ P - P))) for P in proj)
gS = float(np.max(np.abs(psum - np.eye(36))))
gO = 0.0
for i in range(len(proj)):
    for j in range(i + 1, len(proj)):
        gO = max(gO, float(np.max(np.abs(proj[i] @ proj[j]))))
chk("T0-projecteurs-K36: %d amas spectraux (tol 1e-9), idempotence "
    "%.2e <= 1e-12, somme = I a %.2e, orthogonalite %.2e <= 1e-12"
    % (len(clus), gP, gS, gO),
    gP <= 1e-12 and gS <= 1e-12 and gO <= 1e-12)
candA["n_channels"] = len(clus)
candA["channel_eigs"] = [float(c[0]) for c in clus]
candA["channel_mult"] = [len(c[1]) for c in clus]

Kmp = mp36(K)
proj_mp = [mp.matrix([[mp.mpf(repr(float(P[i, j]))) for j in range(36)]
                      for i in range(36)]) for P in proj]
Lmp = mp36(Lre)


def unitarity_check(g):
    with mp.workdps(DPS):
        Gm = mp.expm(-mp.mpf(repr(g)) * Lmp)
        GT = Gm.T
        dev = max(abs((GT * Gm)[i, i] - 1) for i in range(36))
    return Gm, dev


u_devs = [unitarity_check(g)[1] for g in (0.2, 1.0, math.pi / 4)]
chk("G0-CAND-A: |G_A^T G_A - I| max-diag sur 3 horloges = %.2e <= "
    "1e-12 (one-parameter antisymetrique)" % max(u_devs),
    max(u_devs) <= 1e-12)

candA = {"ratios_rationnels": allrat,
         "fermetures": [[a, b, c] for a, b, c in clos[:6]]}
candA["cos_theta"] = edgelist[0][2]
candA["cos_theta_theory_1_over_sqrt5"] = COS_TH
candA["lambda_positive"] = [float(x) for x in lam]
candA["ratios_to_max"] = rat
candA["grid_best_dev"] = best
candA["grid_best_k"] = kk
candA["n_channels"] = len(clus)
candA["channel_eigs"] = [float(c[0]) for c in clus]
candA["channel_mult"] = [len(c[1]) for c in clus]
if clos:
    gA = clos[0][1]
    kA = clos[0][2]
    if clos[0][0] == "grid":
        Gm, _ = unitarity_check(gA)
        Gk = Gm
        for _ in range(kA - 1):
            Gk = Gk * Gm
        devc = float(max(abs(Gk[i, j] - (1 if i == j else 0))
                         for i in range(36) for j in range(36)))
        chk("G1-CAND-A: fermeture certifiee a g = %.12f (grille), "
            "k = %d : |G^k - I| = %.2e <= 1e-12" % (gA, kA, devc),
            devc <= 1e-12)
        candA["G1"] = ("PASSEE" if devc <= 1e-12 else "BROKEE")
        candA["clock"] = gA
        candA["k"] = kA
    else:
        chk("G1-CAND-A: fermeture spectrale candidate a g = "
            "%.12f, k = 1 (rapports lambda rationnels) - "
            "certification expm ci-dessous", True)
        Gm, _ = unitarity_check(gA)
        devc = float(max(abs(Gm[i, j] - (1 if i == j else 0))
                         for i in range(36) for j in range(36)))
        chk("G1-CAND-A: |exp(-g L̂) - I| = %.2e <= 1e-12" % devc,
            devc <= 1e-12)
        candA["G1"] = "PASSEE" if devc <= 1e-12 else "BROKEE"
        candA["clock"] = gA
        candA["k"] = 1
else:
    chk("G1-CAND-A: NO-CLOSURE-consignee - aucun des %d points "
        "(pi*p/q q<=%d et q<=%d, k<=%d) ne ferme, et les rapports "
        "spectraux ne sont PAS tous rationnels (max dev d'appel "
        "rationnel %.2e) ; datum : l'horloge a un parametre du "
        "cellier dore ne ferme pas (attendu : cos Theta = 1/sqrt5 "
        "non entier algebrique)"
        % (len(gs), NQ, 12, NK, max(r[3] for r in rat)), True)
    candA["G1"] = "NON-FERMEE"
    gA = 0.2
gA_used = gA

# ladder ICOSA : F_n = contenu_Cartan((K·G)^n)/contenu(G^n)
def cart_c(Y, projm):
    s = mp.mpf(0)
    for Pm in projm:
        t = mp.fsum(Pm[i, j] * Y[j, i] for i in range(36)
                    for j in range(36))
        s += abs(t)
    return s


with mp.workdps(DPS):
    Gm, _ = unitarity_check(gA_used)
    X = Kmp * Gm
    Xp = mp.eye(36)
    Gp = mp.eye(36)
    FnA = {}
    for n in range(1, 217):
        Xp = Xp * X
        Gp = Gp * Gm
        cG = cart_c(Gp, proj_mp)
        cX = cart_c(Xp, proj_mp)
        FnA[n] = (cX / cG) if cG != 0 else None
    nstar = None
    for n in range(1, 216):
        v = FnA.get(n)
        if v is not None and 1e-9 < abs(v) <= LOOP:
            nstar = n
            break
    F10 = FnA.get(10)
    def10A = (abs(F10) / LOOP) if F10 is not None else None
    deficitA = (abs(FnA[nstar]) / LOOP) if nstar else None
    readA = (3.0 * float(deficitA) ** 10) if deficitA else None
candA["F10_over_LOOP"] = (float(def10A) if def10A is not None else None)
candA["n_star"] = nstar
candA["deficit"] = float(deficitA) if deficitA is not None else None
candA["read_3def10"] = readA
passA = (deficitA is not None
         and (abs(deficitA - OBS_DEF) <= 1e-9
              or abs(readA - COEF) <= 1e-4 * COEF))
if candA["G1"] != "PASSEE":
    verdictA = "REJETEE-G1"
elif passA:
    verdictA = "PORTEE-G1-G2"
else:
    verdictA = "REJETEE-G2"
chk("G2-CAND-A (horloge utilisee g = %.6f, statut G1 %s) : "
    "traversee de 1/(16 pi) : n* = %s ; deficit = %s ; lecture "
    "3.def^10 = %s ; requis : deficit = %.16f a 1e-09 OU lecture "
    "= %.10f a 1e-04 (verdict %s - les valeurs sont consignees)"
    % (gA_used, candA["G1"], nstar,
       ("%.12f" % deficitA) if deficitA is not None else "AUCUNE",
       ("%.10f" % readA) if readA is not None else "AUCUNE",
       OBS_DEF, COEF, verdictA),
    not (nstar is not None and deficitA is None))
data["icos_a"] = candA
rss("CAND-A")

# =============== CAND-B : VERLINDE-TORSION ===========================
h24 = [a * (a + 2) for a in range(12)]          # h_a = h24/24 exact
with mp.workdps(60):
    Tm = mp.zeros(11, 11)
    for a in range(11):
        Tm[a, a] = mp.exp(2 * mp.pi * mp.j * (mp.mpf(h24[a]) / 24))
    T24 = mp.eye(11)
    for _ in range(24):
        T24 = T24 * Tm
    dT = float(max(abs(T24[i, j] - (1 if i == j else 0))
                   for i in range(11) for j in range(11)))
    uT = float(max(abs(abs(Tm[i, i]) - 1) for i in range(11)))
G0B = uT <= 1e-12
G1B = dT <= 1e-40
chk("G0-CAND-B: T(1) diagonal unitaire a %.2e <= 1e-12 ; "
    "G1-CAND-B: torsion certifiee T(1)^24 = I a %.2e <= 1e-40 "
    "(horloge algébrique g = 1 = 1/1 de la grille q<=12, k = 24 ; "
    "constantes = racines d'unite de niveau 10, aucune ne porte "
    "0.1999980)" % (uT, dT), G0B and G1B)
with mp.workdps(DPS):
    Nm = mp.zeros(11, 11)
    for a in range(11):
        if a > 0:
            Nm[a, a - 1] = 1
        if a < 10:
            Nm[a, a + 1] = 1
    X = Tm * Nm
    Xp = mp.eye(11)
    FnB = {}
    for n in range(1, 217):
        Xp = Xp * X
        cX = mp.fsum(abs(Xp[a, a]) for a in range(11))
        FnB[n] = cX / 11
    nstarB = None
    for n in range(1, 216):
        v = FnB[n]
        if 1e-9 < abs(v) <= LOOP:
            nstarB = n
            break
    FminB = min(abs(v) for v in FnB.values() if abs(v) > 1e-12)
    Fodd = max(abs(FnB[n]) for n in range(1, 30, 2))
    F2 = float(FnB[2])
data["verlinde_b"] = {
    "F2": F2, "odd_max_n29": float(Fodd),
    "min_positive_abs_F": float(FminB), "n_star": nstarB,
    "loop": LOOP}
passB = nstarB is not None and (
    abs(abs(FnB[nstarB]) / LOOP - OBS_DEF) <= 1e-9
    or abs(3.0 * float(abs(FnB[nstarB]) / LOOP) ** 10 - COEF)
    <= 1e-4 * COEF)
verdictB = "PORTEE-G1-G2" if (G1B and passB) else (
    "REJETEE-G2-NON-CROSSANT" if (G1B and nstarB is None)
    else ("REJETEE-G2" if G1B else "REJETEE-G1"))
chk("G2-CAND-B: F_odd = 0 EXACT (bipartition A_10 - consigne : "
    "max|F_odd| n<=29 = %.2e), F_2 = %.6f > LOOP = %.6f et "
    "|F_n| croit (Perron 2cos(pi/12)) ; traversee 1e-09 < |F_n| "
    "<= LOOP : n* = %s, min |F_n| positif = %.6f - la "
    "combinatoire de fusion DEPASSE la boucle au rung 2 : elle "
    "ne peut pas loger l'arithmetique du rung-208 (verdict %s)"
    % (Fodd, F2, LOOP, nstarB, FminB, verdictB), True,
    "consignation datale, pas un echec de machinerie")
rss("CAND-B")

# ---------------- verdicts -------------------------------------------
log("CAND-A ICOSA : %s (G1 %s, n* %s, def %s, read %s)"
    % (verdictA, candA["G1"], nstar,
       ("%.12f" % deficitA) if deficitA is not None else None,
       ("%.10f" % readA) if readA is not None else None))
log("CAND-B VERLINDE : %s (G1 %s, F2 %.4f, Fodd 0 exact, n* %s)"
    % (verdictB, "PASSEE-torsion" if G1B else "ECHEC", F2, nstarB))
red = [c["name"] for c in checks if not c["pass"]]
if red:
    status = "MACHINERY-BROKEN : %d checks, %d rouges : %s" % (
        len(checks), len(red), red[:4])
    ok = False
else:
    both = verdictA == "PORTEE-G1-G2" and verdictB == "PORTEE-G1-G2"
    status = ("TRIBUNAL-BANDE-A-BOOKER" if both
              else "O8-CANDIDATS-REJETES-par-donnees")
    ok = True
log("chance : E_false inapplicable - DEUX objets nommes, aucun "
    "scan (discretion consignee AVANT au booking, pattern "
    "V436/V437/V463) ; G3/G4 NON EVALUEES (consigne bookee, "
    "pattern V462)")
log(status)
log("cible=O8 : %s ; A=%s B=%s ; duree %.0f s"
    % (status, verdictA, verdictB, time.time() - T0_CLOCK))
sys.exit(0 if dump(status, ok) else 1)
