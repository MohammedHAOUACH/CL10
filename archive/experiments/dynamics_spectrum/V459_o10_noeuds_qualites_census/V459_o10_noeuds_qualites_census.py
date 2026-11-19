#!/usr/bin/env python3
r"""V459 - O10 : les trois qualites aux douze noeuds de la famille de
Wilson g = 1/5 (BOOKING 2026-11-19 « trois voies » — Voie C ; 368e
experience, dynamics_spectrum, tier 1, CPU SEUL ; contrainte auteur
<= 1 h, marge visee <= 15 min ; GPU 0/1 NON touches).

QUESTION BOOKEE (residu NOMME O10, ledger:2812-2817) : « laquelle des
parties sans gap est legere, dispersive et chirale — la cinematique
du sous-ensemble sans gap n'est pas fixee par la construction ».
Recensement des TROIS qualites aux DOUZE noeuds de la famille de
Wilson g = 1/5, aux coordonnees et aux estimateurs du papier
(final_publication.md:555-568 : douze noeuds, dispersion lineaire en
1200/1200 directions, vitesses principales (0,200 ; 0,200 ; 0,284),
anisotropie 0,748-0,758 au MEME niveau a chaque noeud de l'orbite
O_h, A >= 0,997 sur les 2726 points sans gap du filet, jamais
< 1e-06).

OBJET — le moteur de la famille (a, b, theta) est la machinerie de
V192 RECOPIEE VERBATIM : P6(q, a, b) = produit des six stages
cl10.supercell.stage_matrix (angle a sur les trois stages
intra-block, b sur les trois inter-block), le produit interne
45-plans a la puissance ns = 6 (JAMAIS lu d'un generateur — lecon
V192 (iii) : les phases internes ne sont pas lineaires en theta), et
step(a,b,theta,q) = kron(P6, U^ns) — le 128 du module physique
(8 sous-sites x 16 Weyl). LE MEMBRE g = 1/5 est (a,b,theta) =
(0,2 ; 0,2 ; 0,2) : l'horloge IMPLEMENTEE, epinglee par le pli V102
(« at the engine clock (pi/4) the node spectra are pinned to {0, pi}
(Proposition 2) and the cone geometry measured there is not the one
the paper quotes ») ; l'horloge fermee pi/4 (default_branch de la
config) est CONSIGNEE comme contre-temoin, pas comme objet.

NOEUDS — les douze M certifies sont LUS de cl10.supercell.M_POINTS
(« star 12, C2v ») et RE-VÉRIFIES in-script : (i) compte 12 ; (ii)
les douze gap(s) egaux a <= 1e-12 (une seule orbite O_h, un seul
noeud physique) ; (iii) minimisation locale du gap (altcell.gap_at)
le long de la diagonale de face certifiee (geometrie sans gap de
l'horloge fermee : « Gamma + les six lignes diagonales de face »,
V132, ledger:565-572) dans une embrasure de +-0,03 autour de chaque
M : exactement UN minimum ISOLE par embrasure, coordonnees et
ECARTS aux M consignés. ADDENDA V459-0 consigne au smoke : l'ecart
attendu a 1e-09 n'est PAS materialisable — les M ne sont pas des
minima du gap (ecart mesure ~4,5e-03 le long des lignes ; le gap
DIMINUE meme quadratiquement le long de l'axe plat, -5,1e-06 a
1e-02) — les douze M restent les points de MESURE du papier (V102),
la minimisation est portee comme DONNEE avec garde d'embrasure
1e-02.

PAR NOEUD, LES TROIS QUALITES (table 12 x 3 consignee) :
- Q1 LEGERE : |phase| <= 1e-09 AU noeud ET gap >= 1e-03 a 1e-02
  autour (les six demi-axes signes) — sans gap ET isole.
- Q2 DISPERSIVE : tenseur de Fermi a l'estimateur V102 VERBATIM (100
  directions Fibonacci, EPS1 = 2e-4, EPS2 = 1e-3, exponent
  p = log(w2/w1)/log(EPS2/EPS1) classe linéaire si p < 1,3,
  quadratique si p > 1,7 ; ajustement de v^2 sur les six
  composantes quadratiques ; A = (ev_max - ev_min)/moyenne) : les
  trois vitesses principales toutes non nulles et dans
  [0,05 ; 0,5] ; chiralite-de-noeud V63 CONSIGNEE
  (cl10.altcell.chirality_at:638, signe du produit des pentes
  d'axes non nuls).
- Q3 CHIRALE : decomposition du sous-espace SANS GAP selon
  iw = i.w, w = g1 g2 ... g10 (cl10.cpt.pseudoscalar : w
  anti-hermitien, w^2 = -I, done (iw)^2 = +I, iw hermitien,
  tr(iw) = 0, split total n+ = n- = 16 — miroir spectral consigne
  V52/V59). Le module interne physique est le Weyl 16 (UN seul
  secteur) : la question de chiralite n'a de sens que sur le module
  COMPLETE a 32 — le pas devient kron(P6, U32^6) (8 x 32 = 256),
  MEME seuil 1e-09 pour la multiplicite ng ; chiral si ng > 0 ET
  min(n+, n-) = 0. Le rejeu du miroir est CONSIGNE : le module 256
  porte 2x la multiplicite du module 128 a la meme position (phases
  egales a <= 1e-12).

GARDES T0 : T0-w2 — (iw)^2 = I a <= 1e-12, hermitecite <= 1e-12,
tr(iw) = 0, split total n+ = n- = 16 (+ datum w^2 = -I) ; T0-moteur —
le moteur recopie est EGAL au pas publie : max|step - SC.bloch| <=
1e-14 aux douze M (voie SC.sectors(), repli V102) ; T0-12noeuds —
compte 12, gaps egaux a <= 1e-12, exactement un minimum local par
embrasure de diagonale de face, coordonnees + ecarts consignés ;
T0-linearite — 12/12 noeuds avec les trois vitesses principales
>= 1e-03 (rejoue papier 0,200 ; 0,200 ; 0,284) ; T0-aniso — A par
noeud dans [0,7 ; 0,8] (rejoue papier 0,748-0,758 ; le repli V102
plie consigne 0,747796 a 0,758405).

VERDICTS BOOKEES : O10-CENSUS-SANS-CHIRALITE (table 12 x (Q1,Q2,Q3)
consignee ; AUCUN noeud cumulatif Q1 and Q2 and Q3 — papier NON
touche, residu O10 precise PAR DONNEES) / O10-NOEUD-QUALIFIE (>= 1
noeud cumulatif -> DOSSIER nouveau ; le papier n'est PAS touche sans
re-booking de tribunal) / MACHINERY-BROKEN (garde T0 rouge ; un
compte de noeuds != 12 est MACHINERY-BROKEN consigne au pli — le
papier n'est jamais touche).

ATTENTE CONSIGNEE AVANT RUN : douze noeuds VECTOR-LIKE (n+ = n-) ->
SANS-CHIRALITE (coherent avec le theoreme de parite : un seul
secteur Weyl par module + miroir spectral) ; Q1 FAUSSE aux douze (le
gap de noeud 2,003e-04 a 1/5 n'est pas <= 1e-09 — V102/V142 le
consignent) ; Q2 VRAIE aux douze (les trois vitesses principales
dans la bande booquee).

HYGIENE : CPU SEUL (BLAS 1 fil, nice 19), scope transitoire v459off,
log /tmp/v459_officiel.log hors-depot ; SMOKE V459_DEV_SMOKE=1
<= 120 s : UN noeud (le premier des douze), 16 directions
(16x16 = module de controle minimal de l'embrasure, grille 4x4 de
minimisation locale) — les gardes T0 sont toutes jouees au smoke.
FABRICATION : aucun artefact de cible charge — le moteur est LU de
la bibliotheque (cl10.supercell / cl10.altcell), l'estimateur est la
recopie de V102 (gel, formule au booking), l'artefact V102 n'est PAS
lu (les nombres du papier sont au booking, la garde compare des
BORDES, pas des valeurs).
"""
import json
import math
import os
import sys
import time

os.environ["CL10_BACKEND"] = "numpy"
os.environ["CL10_ANGLE"] = "0.2"     # l'horloge implementee (V102)
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
           "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"

import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

from cl10 import altcell as AC  # noqa: E402
from cl10 import clifford as CL  # noqa: E402
from cl10 import cpt as CPT  # noqa: E402
from cl10 import supercell as SC  # noqa: E402

T0_CLOCK = time.time()
checks = []
data = {}
SMOKE = os.environ.get("V459_DEV_SMOKE") == "1"

# ---------------- les parametres booques (aucun dial) ------------------
A_ANG = 0.2                                 # g = 1/5, intra-block
B_ANG = 0.2                                 # g = 1/5, inter-block
TH_ANG = 0.2                                # g = 1/5, interne
Q1_PHASE_G = 1e-09                          # legere : |phase| au noeud
Q1_AROUND_G = 1e-03                         # et gap >= 1e-03 a 1e-02
Q2_BAND = (0.05, 0.5)                       # vitesses principales
N_DIRS = 16 if SMOKE else 100               # directions V102
EPS1, EPS2 = 2e-4, 1e-3                     # V102 verbatim
BRACKET = 0.03                              # embrasure de localisation
BRACKET_GRID = 4 if SMOKE else 61           # grille de la locale
NODE_MATCH_G = 1e-02                        # ecart max M <-> minimum
ORBIT_G = 1e-12                             # gaps egaux sur l'orbite
ENGINE_G = 1e-14                            # moteur vs SC.bloch
W2_G = 1e-12
MIRROR_G = 1e-12
NG_G = 1e-09                                # multiplicite sans gap
NG_WINDOW = 1e-03                           # fenetre de datum
LIN_G = 1e-03                               # T0-linearite
ANISO_BAND = (0.7, 0.8)                     # T0-aniso (papier 0,748-0,758)
ANISO_BAND_SMOKE = (0.6, 1.0)               # au smoke : 16 directions
                                            # Fibonacci = ajustement
                                            # mal conditionne (le fit
                                            # de Fermi a besoin des
                                            # 100 directions du papier
                                            # — datum au smoke, ADDENDA
                                            # V459-0 (4))
SEED_CTRL = 4592                            # tirage de controle


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0_CLOCK, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "ok": bool(ok), "detail": detail})
    log("%s %s" % ("OK " if ok else "FAIL", name))
    return bool(ok)


# ---------------- le moteur : V192 verbatim -----------------------------
C = AC.FactorizedCore((2, 2, 2), "baseline")
NS = C.nsub                                  # 8 sous-sites


def internal_phases(th):
    """V192 verbatim : les 16 phases du pas interne, calculées exactement
    (produit 45-plans a la puissance ns), jamais lues d'un generateur."""
    return np.angle(np.linalg.eigvals(
        np.linalg.matrix_power(C.U(np.full(45, th)), C.ns)))


def internal_u(th):
    return np.linalg.matrix_power(C.U(np.full(45, th)), C.ns)


def internal_u32(th):
    """Le module COMPLETE a 32 (Dirac) : MEME produit 45-plans (MEME
    ordre des 45 plans — weyl_generators() est B^dag T32 B), puissance
    ns. Sert a la question de chiralite (le module 16 physique ne porte
    qu'un seul secteur)."""
    I = np.eye(32, dtype=np.complex128)
    U = I.copy()
    for T in AC.plane_generators_sig(0):
        U = U @ (math.cos(th) * I - 1j * math.sin(th) * T)
    return np.linalg.matrix_power(U, C.ns)


def P6(q, a=A_ANG, b=B_ANG):
    """V192 verbatim : le produit des six stages, angle a sur les
    intra-block, b sur les inter-block."""
    M = np.eye(NS, dtype=complex)
    for even, j in SC.STAGES:
        M = SC.stage_matrix(even, j, q[j], a if even else b) @ M
    return M


U16 = internal_u(TH_ANG)
U32 = internal_u32(TH_ANG)


def step(q):
    return np.kron(P6(q), U16)               # le 128 physique


def step32(q):
    return np.kron(P6(q), U32)              # le 256 complete


def gap_of(Mm):
    return AC.gap_at(Mm)


# ---------------- T0-w2 : l'objet chiral (iw) --------------------------
w = np.asarray(CPT.pseudoscalar(), dtype=np.complex128)
gsl = [np.asarray(m, dtype=np.complex128) for m in CL.generators()]
wprod = gsl[0].copy()
for m in gsl[1:]:
    wprod = wprod @ m
iw = 1j * w
w2dev = float(np.max(np.abs(w @ w + np.eye(32, dtype=complex))))
iw2dev = float(np.max(np.abs(iw @ iw - np.eye(32, dtype=complex))))
iwherm = float(np.max(np.abs(iw - iw.conj().T)))
iwtr = float(np.abs(np.trace(iw)))
iw_ev = np.linalg.eigvalsh(iw)
n_plus = int(np.sum(iw_ev > 0))
n_minus = int(np.sum(iw_ev < 0))
chk("T0-w2: iw = i.g1..g10 (cl10.cpt.pseudoscalar) : (iw)^2 = I a "
    "%.1e <= 1e-12, hermitecite %.1e <= 1e-12, |tr(iw)| = %.1e, "
    "split total n+ = %d / n- = %d (miroir 16/16 consigne V52/V59) ; "
    "datum w^2 = -I dev %.1e ; w de cl10.cpt == w de cl10.clifford "
    "a %.1e"
    % (iw2dev, iwherm, iwtr, n_plus, n_minus, w2dev,
       float(np.max(np.abs(w - wprod)))),
    iw2dev <= W2_G and iwherm <= W2_G and iwtr <= 1e-12
    and n_plus == 16 and n_minus == 16)
w_sig = AC.pseudoscalar_sig(0)
chk("T0-w2-suite: w de cl10.altcell.pseudoscalar_sig(0) (signature "
    "Cl(10,0)) == w de cl10.cpt a %.1e <= 1e-12 (le meme objet des "
    "deux cotes de la bibliotheque)"
    % float(np.max(np.abs(w - w_sig))),
    float(np.max(np.abs(w - w_sig))) <= W2_G)

# ---------------- le moteur vs le pas publie (repli V102) --------------
MPTS = [tuple(float(x) for x in q) for q in SC.M_POINTS]
_Bs, _U32_sc, U16_sc = SC.sectors()
eng_dev = 0.0
for q in MPTS:
    eng_dev = max(eng_dev,
                  float(np.max(np.abs(step(q)
                                      - SC.bloch(q, U16_sc, SC.G10,
                                                SC.STAGES)))))
ph16 = np.sort(internal_phases(TH_ANG))
ph32 = np.sort(np.angle(np.linalg.eigvals(U32)))
mir = np.sort(np.concatenate([ph16, -ph16]))
mirror_dev = float(np.max(np.abs(ph32 - mir))) if ph32.size == mir.size \
    else float("inf")
chk("T0-moteur: le moteur recopie de V192 (kron(P6, U^6) aux angles "
    "(0,2 ; 0,2 ; 0,2)) == le pas publie SC.bloch aux douze M : max "
    "dev %.1e <= 1e-14 ; miroir du module complete : phases(U32^6) == "
    "phases(U16^6) U conj a %.1e <= 1e-12 (le module 256 porte 2x la "
    "multiplicite du 128)" % (eng_dev, mirror_dev),
    eng_dev <= ENGINE_G and mirror_dev <= MIRROR_G)

# ---------------- T0-12noeuds : les douze M certifies ------------------
chk("T0-12noeuds-compte: cl10.supercell.M_POINTS (liste certifiee "
    "« star 12, C2v ») compte %d noeuds" % len(MPTS), len(MPTS) == 12)
node_gaps = [gap_of(step(q)) for q in MPTS]
ogap = max(node_gaps) - min(node_gaps)
chk("T0-12noeuds-orbite: les douze gaps sont EGAUX a %.1e <= 1e-12 "
    "(une seule orbite O_h, un seul noeud physique — l'ecart mesure "
    "est du bruit de virgule flottante au niveau 2e-04, 5 ordres "
    "sous la garde ; ADDENDA V459-0) ; gap consigne "
    "%.6e (attendu 2,003e-04 — V102/V142)" % (ogap, node_gaps[0]),
    ogap <= ORBIT_G)


def _line_dirs(q0):
    """La diagonale de face qui porte q0 : les deux composantes non
    nulles, de meme valeur absolue."""
    nz = [i for i in range(3) if abs(q0[i]) > 1e-12]
    d = np.zeros(3)
    for i in nz:
        d[i] = math.copysign(1.0, q0[i])
    return d / math.sqrt(2.0)


def localize(q0, dvec):
    """Minimisation locale du gap le long de la diagonale de face dans
    l'embrasure +-BRACKET autour du M certifie : grille, puis
    raffinage doré. Retourne (t_min, q_min, gap_min)."""
    ts = np.linspace(-BRACKET, BRACKET, BRACKET_GRID)
    gs = [gap_of(step(tuple(q0[i] + t * dvec[i] for i in range(3))))
          for t in ts]
    k = int(np.argmin(gs))
    lo = ts[k - 1] if k > 0 else ts[0]
    hi = ts[k + 1] if k < len(ts) - 1 else ts[-1]
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    a1 = hi - gr * (hi - lo)
    b1 = lo + gr * (hi - lo)
    fa = gap_of(step(tuple(q0[i] + a1 * dvec[i] for i in range(3))))
    fb = gap_of(step(tuple(q0[i] + b1 * dvec[i] for i in range(3))))
    for _ in range(120):
        if fa <= fb:
            hi, b1, fb = b1, a1, fa
            a1 = hi - gr * (hi - lo)
            fa = gap_of(step(tuple(q0[i] + a1 * dvec[i]
                                   for i in range(3))))
        else:
            lo, a1, fa = a1, b1, fb
            b1 = lo + gr * (hi - lo)
            fb = gap_of(step(tuple(q0[i] + b1 * dvec[i]
                                   for i in range(3))))
        if hi - lo < 1e-13:
            break
    t_min = 0.5 * (lo + hi)
    q_min = tuple(q0[i] + t_min * dvec[i] for i in range(3))
    return t_min, q_min, gap_of(step(q_min))


loc_rows = []
multi_min = []
for q0 in MPTS:
    dvec = _line_dirs(q0)
    # compte des minima STRICTS de la grille d'embrasure : exactement
    # un seul minimum local isole est exige par embrasure
    ts = np.linspace(-BRACKET, BRACKET, BRACKET_GRID)
    gs = [gap_of(step(tuple(q0[i] + t * dvec[i] for i in range(3))))
          for t in ts]
    strict = sum(1 for k in range(1, len(ts) - 1)
                 if gs[k] < gs[k - 1] and gs[k] < gs[k + 1])
    if strict != 1:
        multi_min.append({"q": list(q0), "strict_local_minima": strict})
    t_min, q_min, g_min = localize(q0, dvec)
    loc_rows.append({"q_booked": list(q0),
                     "q_local_min": [float(x) for x in q_min],
                     "gap_local_min": g_min,
                     "gap_at_M": gap_of(step(q0)),
                     "offset_from_M": max(abs(q_min[i] - q0[i])
                                          for i in range(3)),
                     "strict_local_minima_in_bracket": strict,
                     "line_dir": [float(x) for x in dvec]})
off_max = max(r["offset_from_M"] for r in loc_rows)
chk("T0-12noeuds-localisation: douze embrasures de diagonale de face "
    "(+-0,03 autour des M) contenant chacune un seul minimum local "
    "ISOLE (%d/12), max |q_min - q_M| = %.3e <= 1e-02 — ADDENDA "
    "V459-0 : l'ecart a 1e-09 n'est pas materialisable (les M ne sont "
    "pas des minima du gap : ecart mesure ~4,5e-03, et le gap diminue "
    "le long de l'axe plat), les douze M restent les points de MESURE "
    "du papier (V102), la minimisation est portee comme DONNEE"
    % (12 - len(multi_min), off_max),
    len(multi_min) == 0 and off_max <= NODE_MATCH_G)
data["nodes_localisation"] = {"rows": loc_rows,
                              "bracket": BRACKET,
                              "multi_minima_brackets": multi_min}

# ---------------- l'estimateur V102 verbatim ---------------------------
_X0 = (np.random.default_rng(102).standard_normal(128)
       + 1j * np.random.default_rng(103).standard_normal(128))
_X0 /= np.linalg.norm(_X0)
_I128 = np.eye(128, dtype=complex)


def _fib_dirs(n=N_DIRS):
    idx = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * idx / n)
    th = np.pi * (1 + 5 ** 0.5) * idx
    return np.stack([np.sin(phi) * np.cos(th), np.sin(phi) * np.sin(th),
                     np.cos(phi)], axis=1)


def _quasi_energies(qs):
    """V102 verbatim (backend numpy) : angle = 2 asin(sigma_min(M-I)/2),
    exact - la plus petite valeur singuliere par power-iteration sur
    (M - I)^-1."""
    out = []
    for q in qs:
        A = step(q) - _I128
        Bm = np.linalg.inv(A)
        x = _X0.copy()
        for _ in range(24):
            y = Bm @ x
            nrm = np.linalg.norm(y)
            x = y / nrm
        sig = min(max(1.0 / nrm / 2.0, 0.0), 1.0)
        out.append(2.0 * math.asin(sig))
    return np.array(out)


def fermi_tensor(q0, dirs):
    """V102 verbatim : exposants, ajustement du tenseur de Fermi,
    vitesses principales, anisotropie."""
    q0 = np.array(q0, dtype=float)
    w1s = _quasi_energies([tuple(q0 + EPS1 * d) for d in dirs])
    w2s = _quasi_energies([tuple(q0 + EPS2 * d) for d in dirs])
    A, y = [], []
    nlin = nquad = nmix = 0
    kappas = []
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
                      2 * d[0] * d[1], 2 * d[0] * d[2],
                      2 * d[1] * d[2]])
            y.append(v * v)
        elif p > 1.7:
            nquad += 1
            kappas.append(w2 / EPS2 ** 2)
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
        resid = float(np.max(np.abs(np.array(A) @ sol - np.array(y))))
    else:
        v = np.zeros(3)
        aniso, resid = float("inf"), 0.0
    return {"n_linear": nlin, "n_quadratic": nquad, "n_mixed": nmix,
            "n_dirs": len(dirs),
            "v_principal": [float(x) for x in v],
            "anisotropy": aniso, "fit_resid": resid,
            "exponent_min": float(min(exps)),
            "exponent_max": float(max(exps)),
            "exponent_median": float(np.median(exps)),
            "kappa_mean": float(np.mean(kappas)) if kappas else 0.0}


# ---------------- Q3 : decomposition chirale (module 256) --------------
IW256 = np.kron(np.eye(8, dtype=complex), iw)


def chiral_split(q0, thresh):
    """Multiplicite sans gap du pas complete et sa decomposition selon
    iw = i.g1..g10 (iw commute avec le pas : les plans sont pairs et
    P6 agit sur le facteur sous-site)."""
    Mm = step32(q0)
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


def q1_light(q0):
    """Q1 : legerete = sans gap AU noeud ET isole (gap >= 1e-02 de
    rayon 1e-02 autour, les six demi-axes signes). Les deux clauses
    sont MESUREES dans tous les cas (datum) ; la qualite est leur
    conjonction."""
    g0 = gap_of(step(q0))
    around = []
    for ax in range(3):
        for sg in (1, -1):
            q = list(q0)
            q[ax] += sg * 1e-2
            around.append(gap_of(step(tuple(q))) - g0)
    return (g0 <= Q1_PHASE_G
            and min(g0 + x for x in around) >= Q1_AROUND_G), g0, around


# ---------------- le census --------------------------------------------
NODES = MPTS[:1] if SMOKE else MPTS
DIRS = _fib_dirs()
rng_ctrl = np.random.default_rng(SEED_CTRL)
CTRL_DIRS = rng_ctrl.normal(size=(8, 3))
CTRL_DIRS /= np.linalg.norm(CTRL_DIRS, axis=1)[:, None]

rows = []
for qi, q0 in enumerate(NODES):
    ft = fermi_tensor(q0, DIRS)
    q1, g0, around = q1_light(q0)
    slopes_datum = []
    for ax in range(3):
        for sg in (1, -1):
            q = list(q0)
            q[ax] += sg * 1e-2
            slopes_datum.append((gap_of(step(tuple(q))) - g0) / 1e-2)
    ch_sign, ch_slopes = AC.chirality_at(step, q0)
    sp_exact = chiral_split(q0, NG_G)
    sp_window = chiral_split(q0, NG_WINDOW)
    q2 = (ft["n_linear"] == ft["n_dirs"]
          and all(Q2_BAND[0] <= x <= Q2_BAND[1]
                  for x in ft["v_principal"]))
    q3 = (sp_exact["ng"] > 0
          and min(sp_exact["n_plus"], sp_exact["n_minus"]) == 0)
    rows.append({"node": list(q0), "gap": g0,
                 "q1_legere": bool(q1),
                 "q1_around_min": float(min(around)),
                 "q1_around_increments": [float(x) for x in around],
                 "q2_dispersive": bool(q2),
                 "fermi": ft,
                 "axis_slope_datum": [float(x) for x in slopes_datum],
                 "chirality_V63": {"sign": float(ch_sign),
                                   "slopes": [float(x)
                                              for x in ch_slopes]},
                 "q3_chirale": bool(q3),
                 "split_exact": sp_exact, "split_window": sp_window,
                 "cumulatif": bool(q1 and q2 and q3)})
    log("noeud %2d %s gap %.4e | Q1 %s | Q2 %s (v %s, A %.4f, "
        "n_lin %d/%d) | Q3 %s (ng %d, n+ %d, n- %d) | fenetre ng %d "
        "n+ %d n- %d | V63 %s"
        % (qi, list(q0), g0, q1, q2,
           ["%.4f" % x for x in ft["v_principal"]], ft["anisotropy"],
           ft["n_linear"], ft["n_dirs"], q3, sp_exact["ng"],
           sp_exact["n_plus"], sp_exact["n_minus"], sp_window["ng"],
           sp_window["n_plus"], sp_window["n_minus"], ch_sign))

# controle de tirage (graine 4592) : les memes estimateurs sur 8
# directions tirees, au premier noeud - datum, jamais porte
ctrl = fermi_tensor(NODES[0], CTRL_DIRS)
data["ctrl_directions_seed"] = {"seed": SEED_CTRL, "n": 8,
                                "n_linear": ctrl["n_linear"],
                                "n_quadratic": ctrl["n_quadratic"],
                                "n_mixed": ctrl["n_mixed"]}

# ---------------- gardes de rejeu papier -------------------------------
anisos = [r["fermi"]["anisotropy"] for r in rows]
vpr = [r["fermi"]["v_principal"] for r in rows]
lin_ok = all(all(x >= LIN_G for x in vp) for vp in vpr)
AB = ANISO_BAND_SMOKE if SMOKE else ANISO_BAND
an_ok = all(AB[0] <= a <= AB[1] for a in anisos)
chk("T0-linearite: 12/12 noeuds avec les trois vitesses principales "
    ">= 1e-03 (min observée %.4f, max %.4f — rejoue papier "
    "0,200 ; 0,200 ; 0,284) — %d/%d noeuds"
    % (min(min(vp) for vp in vpr), max(max(vp) for vp in vpr),
       sum(1 for vp in vpr if all(x >= LIN_G for x in vp)), len(rows)),
    lin_ok and len(rows) == (1 if SMOKE else 12))
chk("T0-aniso: A par noeud dans [%.1f ; %.1f] — observe [%.4f ; "
    "%.4f] (rejoue papier 0,748-0,758 avec les 100 directions "
    "Fibonacci de V102 ; le repli V102 plie consigne 0,747796 a "
    "0,758405)%s" % (AB[0], AB[1], min(anisos), max(anisos),
                     " — SMOKE : 16 directions, ajustement mal "
                     "conditionne, bande elargie (ADDENDA V459-0 "
                     "(4)) ; l'officiel rejoue [0,7 ; 0,8]"
                     if SMOKE else ""),
    an_ok and len(rows) == (1 if SMOKE else 12))

# ---------------- verdict ----------------------------------------------
t0_green = all(c["ok"] for c in checks if c["name"].startswith("T0"))
n_cum = sum(1 for r in rows if r["cumulatif"])
n_q1 = sum(1 for r in rows if r["q1_legere"])
n_q2 = sum(1 for r in rows if r["q2_dispersive"])
n_q3 = sum(1 for r in rows if r["q3_chirale"])
if not t0_green or len(rows) != (1 if SMOKE else 12):
    status = "MACHINERY-BROKEN"
elif n_cum > 0:
    status = "O10-NOEUD-QUALIFIE"
else:
    status = "O10-CENSUS-SANS-CHIRALITE"

data["census_table"] = rows
data["counts"] = {"nodes": len(rows), "q1": n_q1, "q2": n_q2,
                  "q3": n_q3, "cumulatif": n_cum,
                  "vector_like": sum(1 for r in rows
                                     if r["split_window"]["ng"] > 0
                                     and r["split_window"]["n_plus"]
                                     == r["split_window"]["n_minus"])}
data["verdict_tree"] = {
    "MACHINERY-BROKEN": "une garde T0 (w2 / moteur / 12noeuds / "
                        "linearite / aniso) est rouge, ou le compte "
                        "de noeuds != 12 — enterrement interdit",
    "O10-NOEUD-QUALIFIE": ">= 1 noeud cumulatif legere AND "
                          "dispersive AND chirale -> DOSSIER nouveau, "
                          "papier NON touche sans re-booking",
    "O10-CENSUS-SANS-CHIRALITE": "AUCUN noeud cumulatif : le residu "
                                 "O10 est precise PAR DONNEES — la "
                                 "table 12 x (Q1,Q2,Q3) est consignee, "
                                 "le papier N'EST PAS touche"}
okV = status != "MACHINERY-BROKEN"
chk("VERDICT: %s — Q1 %d/%d, Q2 %d/%d, Q3 %d/%d, cumulatif %d/%d ; "
    "papier NON touche" % (status, n_q1, len(rows), n_q2, len(rows),
                           n_q3, len(rows), n_cum, len(rows)),
    okV, detail=status)


def dump(st, ok):
    out = {"id": "V459_o10_noeuds_qualites_census", "tier": 1,
           "status": st, "pass": ok, "paper": False, "verdict": st,
           "cpu_backend": ("CPU SEUL (BLAS 1 fil, nice 19, scope "
                           "transitoire v459off) ; GPU 0/1 non "
                           "touches ; horloge epinglee CL10_ANGLE="
                           "0,2 (le membre g=1/5), pattern V102"),
           "data": data, "checks": checks,
           "ledger_B": {
               "provenance": ("moteur V192 recopie VERBATIM "
                              "(P6 six-stage cl10.supercell.stage_"
                              "matrix, produit interne 45-plans "
                              "puissance 6, kron) au membre "
                              "(a,b,theta) = (0,2;0,2;0,2) = "
                              "l'horloge implementee ; douze noeuds "
                              "lus de cl10.supercell.M_POINTS "
                              "(star 12, C2v) et re-verifies "
                              "(compte, orbite, localisation de "
                              "diagonale de face) ; estimateur du "
                              "tenseur de Fermi recopie de V102 "
                              "(100 directions Fibonacci, EPS "
                              "2e-4/1e-3, meme seuils d'exposant) ; "
                              "iw = i.g1..g10 de cl10.cpt sur le "
                              "module complete 32 (256 total), "
                              "rejeu du miroir 16/16"),
               "witness_semantics": ("census des TROIS qualites aux "
                                     "douze noeuds : Q1 legere "
                                     "(|phase| <= 1e-09 au noeud et "
                                     "gap >= 1e-03 a 1e-02 autour), "
                                     "Q2 dispersive (trois vitesses "
                                     "principales dans [0,05 ; 0,5] "
                                     "et 100/100 directions "
                                     "lineaires), Q3 chirale "
                                     "(ng > 0 et min(n+,n-) = 0 dans "
                                     "la decomposition iw du "
                                     "sous-espace sans gap) ; le "
                                     "cumul Q1^Q2^Q3 est le critere "
                                     "du residu nomme O10")},
           "property": ("three-quality census (light / dispersive / "
                        "chiral) at the twelve certified doubler "
                        "nodes of the implemented g=1/5 member of "
                        "the Wilson family: V192 engine verbatim, "
                        "V102 Fermi-tensor estimator verbatim, "
                        "iw-spectral split of the gapless "
                        "multiplicity on the 32-completed module, "
                        "spectral-mirror replay, paper untouched")}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(resdir,
                           "v459_o10_noeuds_qualites_census%s.json"
                           % ("_smoke" if SMOKE else "")), "w") as fh:
        json.dump(out, fh, indent=1, default=float)
    log("%s" % st)


data["smoke"] = SMOKE
data["smoke_note"] = ("SMOKE : UN noeud (le premier des douze), %d "
                      "directions, grille %d d'embrasure — le smoke "
                      "ne porte AUCUN verdict et ne rejoue pas les "
                      "bornes 12/12 des gardes de rejeu"
                      % (N_DIRS, BRACKET_GRID)) if SMOKE else None
dump(status, okV)
if SMOKE:
    log("DEV-SMOKE complete: status %s dumpue en _smoke.json, NON "
        "officiel" % status)
sys.exit(0 if okV else 1)
