#!/usr/bin/env python3
r"""V460 - O10 : la question qui reste — recensement des lignes de
face et qualites aux noeuds DEPLACES (BOOKING 2026-11-19 « trouve une
solution a la question qui reste et aux fronts nommes » ; 45e
compagnon, 369e experience, dynamics_spectrum, tier 1, CPU SEUL ;
contrainte auteur <= 1 h, cout officiel attendu ~220 s ; GPU 0/1 NON
touches).

QUESTION BOOKEE : le pli V459 a consigne une DONNEE inexploitee — les
douze M certifies (cl10.supercell.M_POINTS) ne sont PAS les points
gapless de la machine implementee g = 1/5 : le long de chaque
diagonale de face, le gap s'annule (2,2..5,5e-15) en un point decale
de 7,0568e-04 sur chacune des deux composantes non nulles (9,98e-04
de distance euclidienne). La chiralite n'a JAMAIS ete testee en ces
points. C'est LA question qui reste pour O10.

OBJET / HABITAT : fork de V459 (moteur V192 recopie verbatim — P6
six-stage cl10.supercell.stage_matrix, produit interne 45-plans
puissance 6, kron; horloge epinglee CL10_ANGLE=0,2 = le membre
g=1/5). Recensement des 12 lignes de face, plus d'embrasure locale.
Pour chaque noeud MPTS[i] (i = 0..11) : direction dvec = _line_dirs
(MPTS[i]), ligne parametree par le scalaire commun x des deux
composantes non nulles, signees comme le noeud :
q(x) = (sx*x, sy*x, 0.) etc. Grille : x in [0 ; pi/2 + BRACKET] avec
BRACKET = 0,03 (valeur V459) et pas LINE_STEP = 2e-4 (~96 000
evaluations de gap pour le recensement ; mesure d'ancre : ~2 ms par
gap). Raffinement golden_refine (recopie du raffine de localize V459,
tol 1e-13, 60 iterations max) sur TOUT minimum local de la grille.
Classement : gap <= ZERO_G = 1e-12 -> gapless ; sinon trou consigne
(valeur + abscisse). ATTENDU consigne (sonde de preparation, jamais
portee) : ~3 trous par ligne a x ≈ 0,6037 (gap >= 1,267e-04),
x ≈ 0,85708 (gap ≈ 1,374e-06), x ≈ 1,08846 (gap ≈ 1,305e-06).

SUR CHAQUE POINT gapless : (a) q1_light (les deux clauses mesurees,
seuils V459 : Q1_PHASE_G = 1e-09 au point, Q1_AROUND_G = 1e-03 aux
six demi-axes a 1e-02) ; (b) fermi_tensor(q, DIRS) N_DIRS = 100
(100 directions Fibonacci V102) -> Q2 ; (c) chiral_split(q, NG_G =
1e-09) et chiral_split(q, NG_WINDOW = 1e-03) -> Q3 ; (d) signe V63 ;
(e) dateur d'orbite : les 12 gaps des points decales egaux a
ORBIT_G = 1e-12 (datum consigne).

T0 : T0-w2, T0-w2-suite, T0-moteur (vs SC.bloch aux douze M,
ENGINE_G = 1e-14), T0-12noeuds-compte, T0-orbite aux M,
T0-fabrication (seuls LUS : V459 ancre + cl10 ; INTERDITS liste
V458 verbatim : V308/V325/V411/V414/V420/V436/V437/V450/V452/V453/
V455) + T0-anchor-V459 : lire l'artefact V459, recharger les douze
q_local_min de data.nodes_localisation.rows, exiger
gap(q_local_min) <= 1e-12 pour les douze ET max-coord |q_local_min -
q_zero| <= 1e-05 pour le zero le plus proche trouve sur la ligne.
T0-aniso aux points decales (bande [0,7 ; 0,8] a 100 directions) est
JOUE et consigne comme DATUM : hors bande n'est PAS MACHINERY-BROKEN
(le papier mesure aux M, pas aux deplaces — phrase du booking).

VERDICTS BOOKEES : O10-NOEUDS-DEPLACES-VECTORIELS (tout point
gapless a ng > 0 et min(n_plus, n_minus) > 0 aux DEUX seuils 1e-09 et
1e-03 → chiralite certifiee absente aux points de mesure ET aux vrais
points gapless ; O10 close par donnees ; papier NON touche) /
O10-NOEUD-CHIRAL-DEPLACE (>= 1 point gapless avec ng > 0 et
min(n_plus, n_minus) = 0 au seuil scelle 1e-09 → dossier nouveau
OUVERT ; papier non amende sans tribunal re-booke, discipline V441) /
MACHINERY-BROKEN (garde T0 rouge hors T0-aniso-datum ; douze M sans
douze zeros ancres ; compte de noeuds != 12 ; ng/dev incoherent —
chiral_split["dev"] > 1e-8, ou ng = 0 en un point dont le gap est nul).

CHANCE CONSIGNEE AVANT : E_false <= 12 x 2 x 256 x (1e-09 / pi) =
2e-06 (uniformite des phases, pattern V436/V437) — un point chiral ne
peut pas etre un coup de de.

SMOKE V460_DEV_SMOKE=1 : LINE_STEP = 2e-3, une seule ligne (noeud 0),
N_DIRS = 16, bande d'anisotropie elargie [0,6 ; 1,0] (le fit a 16
directions est mal conditionne — datum, ADDENDA V459-0 (4)) ; le
smoke ne porte AUCUN verdict.

HYGIENE : CPU SEUL (BLAS 1 fil, nice 19, scope transitoire
v460offsys, MemoryMax 1500M, swap 0) ; GPU 0/1 non touches ;
/bin/python3 (numpy seul, aucun mpmath requis). FABRICATION :
l'unique artefact lu est l'ancre V459 (rejoue du pli precedent,
jamais une cible) ; le moteur est LU de la bibliotheque cl10 ;
l'estimateur est la recopie de V102/V459.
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
SMOKE = os.environ.get("V460_DEV_SMOKE") == "1"

# ---------------- les parametres bookes (aucun dial) ------------------
A_ANG = 0.2                                 # g = 1/5, intra-block
B_ANG = 0.2                                 # g = 1/5, inter-block
TH_ANG = 0.2                                # g = 1/5, interne
Q1_PHASE_G = 1e-09                          # legere : |phase| au point
Q1_AROUND_G = 1e-03                         # et gap >= 1e-03 a 1e-02
Q2_BAND = (0.05, 0.5)                       # vitesses principales
N_DIRS = 16 if SMOKE else 100               # directions V102
EPS1, EPS2 = 2e-4, 1e-3                     # V102 verbatim
BRACKET = 0.03                              # borne haute : pi/2 + BRACKET
XMAX = math.pi / 2.0 + BRACKET              # domaine de la ligne
LINE_STEP = 2e-3 if SMOKE else 2e-4         # pas de la grille de ligne
ZERO_G = 1e-12                              # gapless : gap <= 1e-12
GOLDEN_TOL = 1e-13                          # raffine dore (V459)
GOLDEN_MAXIT = 60                           # 60 iterations max
ORBIT_G = 1e-12                             # gaps egaux (M et deplaces)
ENGINE_G = 1e-14                            # moteur vs SC.bloch
W2_G = 1e-12
MIRROR_G = 1e-12
NG_G = 1e-09                                # multiplicite sans gap
NG_WINDOW = 1e-03                           # fenetre (datum booke)
DEV_G = 1e-8                                # coherence ng/dev (garde)
ANISO_BAND = (0.7, 0.8)                     # T0-aniso DATUM (papier)
ANISO_BAND_SMOKE = (0.6, 1.0)               # smoke : 16 directions
ANCHOR_MATCH_G = 1e-05                      # ancre V459 <-> zero trouve
ANCHOR_GAP_G = 1e-12                        # gap(q_local_min) <= 1e-12
DUP_X_G = 1e-06                             # meme minimum raffine (datum)
E_FALSE_N = 12 * 2 * 256                    # 12 lignes x 2 seuils x 256
E_FALSE = E_FALSE_N * (NG_G / math.pi)      # <= 2e-06 consigne AVANT


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0_CLOCK, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "ok": bool(ok), "detail": detail})
    log("%s %s" % ("OK " if ok else "FAIL", name))
    return bool(ok)


# ---------------- garde de fabrication : artefacts LUS ----------------
ARTIFACTS_LOADED = []
FORBIDDEN_IDS = ["V308", "V325", "V411", "V414", "V420", "V436",
                 "V437", "V450", "V452", "V453", "V455"]


def jload_art(relpath, art_id):
    p = os.path.join(ROOT, relpath)
    ARTIFACTS_LOADED.append(art_id)
    with open(p) as fh:
        return json.load(fh)


# ---------------- le moteur : V192 verbatim (fork V459) ---------------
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
chk("T0-orbite: les douze gaps des M sont EGAUX a %.1e <= 1e-12 "
    "(une seule orbite O_h — ADDENDA V459-0 (1)) ; gap consigne "
    "%.6e (attendu 2,003e-04 — V102/V142)" % (ogap, node_gaps[0]),
    ogap <= ORBIT_G)

# ---------------- le recensement des 12 lignes de face -----------------
def _line_dirs(q0):
    """V459 verbatim : la diagonale de face qui porte q0 — les deux
    composantes non nulles, de meme valeur absolue."""
    nz = [i for i in range(3) if abs(q0[i]) > 1e-12]
    d = np.zeros(3)
    for i in nz:
        d[i] = math.copysign(1.0, q0[i])
    return d / math.sqrt(2.0)


def line_spec(q0):
    """Indices et signes des deux composantes non nulles du noeud : la
    ligne est q(x) = signe * x sur ces composantes, 0 ailleurs."""
    nz = [i for i in range(3) if abs(q0[i]) > 1e-12]
    sgn = [math.copysign(1.0, q0[i]) for i in nz]
    return nz, sgn


def golden_refine(qx, lo, hi):
    """Raffine dore du gap le long de la ligne (recopie de localize
    V459 : ratio (sqrt5-1)/2, tol 1e-13, ici 60 iterations max)."""
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    a1 = hi - gr * (hi - lo)
    b1 = lo + gr * (hi - lo)
    fa = gap_of(step(qx(a1)))
    fb = gap_of(step(qx(b1)))
    for _ in range(GOLDEN_MAXIT):
        if fa <= fb:
            hi, b1, fb = b1, a1, fa
            a1 = hi - gr * (hi - lo)
            fa = gap_of(step(qx(a1)))
        else:
            lo, a1, fa = a1, b1, fb
            b1 = lo + gr * (hi - lo)
            fb = gap_of(step(qx(b1)))
        if hi - lo < GOLDEN_TOL:
            break
    x_ref = 0.5 * (lo + hi)
    return x_ref, gap_of(step(qx(x_ref)))


LINES = MPTS[:1] if SMOKE else MPTS
line_rows = []
for li, q0 in enumerate(LINES):
    nz, sgn = line_spec(q0)
    dvec = _line_dirs(q0)

    def qx(x, _q0=q0, _nz=nz, _sgn=sgn):
        q = [0.0, 0.0, 0.0]
        for i, s in zip(_nz, _sgn):
            q[i] = s * x
        return tuple(q)

    xs = np.arange(0.0, XMAX + 0.5 * LINE_STEP, LINE_STEP)
    gs = [gap_of(step(qx(float(x)))) for x in xs]
    kmin = [k for k in range(1, len(xs) - 1)
            if gs[k] < gs[k - 1] and gs[k] < gs[k + 1]]
    refined = []
    for k in kmin:
        xr, gr_ = golden_refine(qx, float(xs[k - 1]), float(xs[k + 1]))
        dup = next((r for r in refined if abs(r[0] - xr) <= DUP_X_G),
                   None)
        if dup is not None:
            if gr_ < dup[1]:
                refined[refined.index(dup)] = (xr, gr_)
            continue
        refined.append((xr, gr_))
    zeros = [(x, g) for x, g in refined if g <= ZERO_G]
    trous = [(x, g) for x, g in refined if g > ZERO_G]
    best2 = sorted(refined, key=lambda r: r[1])[:2]
    line_rows.append({"line": li,
                      "node": list(q0),
                      "line_dir": [float(v) for v in dvec],
                      "components": nz,
                      "signs": sgn,
                      "n_grid_points": len(xs),
                      "strict_local_minima": len(kmin),
                      "refined_minima": [{"x": x, "gap": g,
                                          "gapless": g <= ZERO_G}
                                         for x, g in refined],
                      "zeros": [{"x": x, "gap": g} for x, g in zeros],
                      "trous": [{"x": x, "gap": g} for x, g in trous],
                      "best_two_candidates": [{"x": x, "gap": g}
                                              for x, g in best2]})
    log("census-lignes ligne %2d : %d points, minima stricts %d, "
        "raffines %d, zeros %d, trous %d ; zeros x = %s"
        % (li, len(xs), len(kmin), len(refined), len(zeros), len(trous),
           ["%.7f" % z["x"] for z in line_rows[-1]["zeros"]]))

n_zeros = sum(len(r["zeros"]) for r in line_rows)
n_trous = sum(len(r["trous"]) for r in line_rows)
log("census-lignes : %d lignes ; zeros %d ; trous %d"
    % (len(line_rows), n_zeros, n_trous))
data["census_lignes"] = {
    "rows": line_rows, "xmax": XMAX, "line_step": LINE_STEP,
    "bracket": BRACKET, "zero_g": ZERO_G,
    "total_lines": len(line_rows), "total_zeros": n_zeros,
    "total_trous": n_trous,
    "attendu": "12 lignes ; zeros 12 ; trous 36 (sonde de preparation : "
               "~3 trous par ligne a x ≈ 0,6037 / 0,85708 / 1,08846 — "
               "consigne, jamais portee)"}

# ---------------- T0-anchor-V459 : l'ancre du pli precedent ------------
v459 = jload_art("archive/experiments/dynamics_spectrum/"
                 "V459_o10_noeuds_qualites_census/results/"
                 "v459_o10_noeuds_qualites_census.json",
                 "V459_o10_noeuds_qualites_census")
anchor_rows = v459["data"]["nodes_localisation"]["rows"]
anchor_detail = []
anchor_ok = len(anchor_rows) == 12
for ai, r in enumerate(anchor_rows):
    qm = tuple(float(x) for x in r["q_local_min"])
    gq = gap_of(step(qm))
    xa = max(abs(x) for x in qm)          # abscisse commune de l'ancre
    near = None
    if ai < len(line_rows) and line_rows[ai]["zeros"]:
        near = min(line_rows[ai]["zeros"], key=lambda z: abs(z["x"] - xa))
    ok_gap = gq <= ANCHOR_GAP_G
    ok_near = near is not None and abs(near["x"] - xa) <= ANCHOR_MATCH_G
    anchor_ok = anchor_ok and ok_gap and (
        ai >= len(line_rows) or ok_near)
    anchor_detail.append({
        "node": ai, "q_local_min": list(qm), "gap_recomputed": gq,
        "x_anchor": xa,
        "x_zero_proche": (near["x"] if near else None),
        "gap_zero_proche": (near["gap"] if near else None),
        "max_coord_gap": (abs(near["x"] - xa) if near else None),
        "ok_gap": ok_gap, "ok_near": ok_near,
        "best_two_candidates": (None if ai >= len(line_rows)
                                else line_rows[ai]["best_two_candidates"])})
chk("T0-fabrication: seuls LUS %s (ancre V459 + bibliotheque cl10) - "
    "aucun artefact porteur de cible (V308/V325/V411/V414/V420/V436/"
    "V437/V450/V452/V453/V455 jamais ouverts)"
    % sorted(set(ARTIFACTS_LOADED)),
    ARTIFACTS_LOADED == ["V459_o10_noeuds_qualites_census"]
    and not any(any(f in p for f in FORBIDDEN_IDS)
                for p in ARTIFACTS_LOADED),
    detail="loaded=%s" % ARTIFACTS_LOADED)
chk("T0-anchor-V459: l'artefact V459 (seul artefact LU) contient 12 "
    "q_local_min ; gap(q_local_min) <= 1e-12 aux douze (mesure max "
    "%.1e) et le zero le plus proche trouve sur la ligne est a "
    "max-coord <= 1e-05 de l'ancre (max observe %s) — si une ligne "
    "n'a AUCUN zero, la garde tombe (MACHINERY-BROKEN, les deux "
    "abscisses candidates consignees, ZERO_G N'EST PAS DEPLACE)"
    % (max(a["gap_recomputed"] for a in anchor_detail),
       max((a["max_coord_gap"] for a in anchor_detail
            if a["max_coord_gap"] is not None), default=None)),
    anchor_ok, detail=json.dumps(anchor_detail, default=float))
data["anchor_v459"] = anchor_detail

# ---------------- l'estimateur V102 verbatim (fork V459) ---------------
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
    """V459 verbatim : multiplicite sans gap du pas complete et sa
    decomposition selon iw = i.g1..g10 (iw commute avec le pas)."""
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
    """V459 verbatim : legerete = sans gap AU point ET isole (gap >=
    1e-02 de rayon 1e-02 autour, les six demi-axes signes). Les deux
    clauses sont MESUREES dans tous les cas (datum)."""
    g0 = gap_of(step(q0))
    around = []
    for ax in range(3):
        for sg in (1, -1):
            q = list(q0)
            q[ax] += sg * 1e-2
            around.append(gap_of(step(tuple(q))) - g0)
    return (g0 <= Q1_PHASE_G
            and min(g0 + x for x in around) >= Q1_AROUND_G), g0, around


# ---------------- les qualites aux points gapless ----------------------
DIRS = _fib_dirs()
zeros_table = []
ng0_inconsistencies = []
dev_inconsistencies = []
for lr in line_rows:
    nz, sgn = line_spec(tuple(lr["node"]))
    xa_anchor = (anchor_detail[lr["line"]]["x_anchor"]
                 if lr["line"] < len(anchor_detail) else None)
    for z in lr["zeros"]:
        q = [0.0, 0.0, 0.0]
        for i, s in zip(nz, sgn):
            q[i] = s * z["x"]
        q0 = tuple(q)
        anchor_match = (xa_anchor is not None
                        and abs(z["x"] - xa_anchor) <= ANCHOR_MATCH_G)
        q1, g0, around = q1_light(q0)
        ft = fermi_tensor(q0, DIRS)
        sp_exact = chiral_split(q0, NG_G)
        sp_window = chiral_split(q0, NG_WINDOW)
        ch_sign, ch_slopes = AC.chirality_at(step, q0)
        if sp_exact["ng"] == 0:
            ng0_inconsistencies.append({"line": lr["line"], "x": z["x"],
                                        "gap": z["gap"],
                                        "phases_min": sp_exact["phases_min"]})
        for sp in (sp_exact, sp_window):
            if sp["dev"] is not None and sp["dev"] > DEV_G:
                dev_inconsistencies.append({"line": lr["line"],
                                            "x": z["x"], "dev": sp["dev"]})
        q2 = (ft["n_linear"] == ft["n_dirs"]
              and all(Q2_BAND[0] <= x <= Q2_BAND[1]
                      for x in ft["v_principal"]))
        q3_exact = (sp_exact["ng"] > 0
                    and min(sp_exact["n_plus"], sp_exact["n_minus"]) == 0)
        vectoriel = (sp_exact["ng"] > 0
                     and min(sp_exact["n_plus"], sp_exact["n_minus"]) > 0
                     and sp_window["ng"] > 0
                     and min(sp_window["n_plus"],
                             sp_window["n_minus"]) > 0)
        zeros_table.append({
            "line": lr["line"], "node_booked": lr["node"],
            "q": list(q0), "gap": g0, "anchor_match": anchor_match,
            "q1_legere": bool(q1),
            "q1_around_min": float(min(around)),
            "q1_around_increments": [float(x) for x in around],
            "q2_dispersive": bool(q2),
            "fermi": ft,
            "chirality_V63": {"sign": float(ch_sign),
                              "slopes": [float(x) for x in ch_slopes]},
            "split_exact": sp_exact, "split_window": sp_window,
            "q3_chirale_sealed": bool(q3_exact),
            "vectoriel_deux_seuils": bool(vectoriel)})
        log("zero ligne %2d q %s gap %.4e | Q1 %s | Q2 %s (v %s, "
            "A %.4f, n_lin %d/%d) | seuil 1e-09 : ng %d n+ %d n- %d "
            "dev %.1e | fenetre 1e-03 : ng %d n+ %d n- %d dev %.1e | "
            "V63 %s"
            % (lr["line"], list(q0), g0, q1, q2,
               ["%.4f" % x for x in ft["v_principal"]], ft["anisotropy"],
               ft["n_linear"], ft["n_dirs"], sp_exact["ng"],
               sp_exact["n_plus"], sp_exact["n_minus"],
               (sp_exact["dev"] if sp_exact["dev"] is not None else -1.0),
               sp_window["ng"], sp_window["n_plus"],
               sp_window["n_minus"],
               (sp_window["dev"] if sp_window["dev"] is not None else -1.0),
               ch_sign))

# dateur d'orbite aux points decales (datum booke) : seuls les zeros
# anches a l'ancre V459 (x ≈ 1,5715, les douze decales)
zgaps = [r["gap"] for r in zeros_table if r["anchor_match"]]
orbit_spread = (max(zgaps) - min(zgaps)) if len(zgaps) >= 2 else 0.0
data["dateur_orbite_deplaces"] = {
    "gaps": zgaps, "spread": orbit_spread, "garde_datum": ORBIT_G,
    "n_deplaces": len(zgaps),
    "note": "datum consigne : les 12 gaps des points decales doivent "
            "etre egaux a ORBIT_G = 1e-12 pres (une seule orbite "
            "O_h) ; ne porte pas le statut machine"}

# ---------------- rejeu papier T0-aniso (DATUM, booke) -----------------
anisos = [r["fermi"]["anisotropy"] for r in zeros_table]
AB = ANISO_BAND_SMOKE if SMOKE else ANISO_BAND
an_ok = bool(anisos) and all(AB[0] <= a <= AB[1] for a in anisos)
chk("T0-aniso (DATUM — ne porte PAS MACHINERY-BROKEN, phrase du "
    "booking : le papier mesure aux M, pas aux deplaces) : A par "
    "point decale dans [%.1f ; %.1f] a %d directions — observe %s ; "
    "le contact papier aux douze M reste rejoue par V459 (bande "
    "0,7478-0,7584 au chiffre)"
    % (AB[0], AB[1], N_DIRS,
       ["%.4f" % a for a in anisos] if anisos else "aucun zero"),
    True, detail="aniso_ok=%s anisos=%s" % (an_ok, anisos))
data["t0_aniso_datum"] = {"band": list(AB), "values": anisos,
                          "in_band": bool(an_ok)}

# ---------------- chance consignee AVANT (pattern V436/V437) -----------
chk("chance: E_false <= 12 x 2 x 256 x (1e-09 / pi) = %.3e <= 2e-06 "
    "CONSIGNEE AVANT le run — la chiralite est une propriete discrete "
    "(entiers ng, n_plus, n_minus d'un operateur certifie), le seul "
    "passage de seuil est |phase| <= 1e-09 sur les 256 etats du "
    "module complet : un point chiral ne peut pas etre un coup de de"
    % E_FALSE, E_FALSE <= 2e-06)

# ---------------- verdict ----------------------------------------------
machinery_names = [c for c in checks
                   if c["name"].startswith("T0")
                   and not c["name"].startswith("T0-aniso")]
t0_green = all(c["ok"] for c in machinery_names)
incoherent = bool(ng0_inconsistencies) or bool(dev_inconsistencies)
n_chiral = sum(1 for r in zeros_table if r["q3_chirale_sealed"])
n_vec = sum(1 for r in zeros_table if r["vectoriel_deux_seuils"])
n_lines_no_zero = sum(1 for r in line_rows if not r["zeros"])
if not t0_green or incoherent or len(MPTS) != 12:
    status = "MACHINERY-BROKEN"
elif n_chiral > 0:
    status = "O10-NOEUD-CHIRAL-DEPLACE"
else:
    status = "O10-NOEUDS-DEPLACES-VECTORIELS"

data["zeros_table"] = zeros_table
data["counts"] = {"lines_scanned": len(line_rows),
                  "zeros": n_zeros, "trous": n_trous,
                  "chiral_sealed": n_chiral,
                  "vectoriel_deux_seuils": n_vec,
                  "lines_without_zero": n_lines_no_zero,
                  "ng0_incoherents": ng0_inconsistencies,
                  "dev_incoherents": dev_inconsistencies}
data["verdict_tree"] = {
    "MACHINERY-BROKEN": "garde T0 rouge (hors T0-aniso datum), ou "
                        "douze M sans douze zeros ancres, ou compte "
                        "de noeuds != 12, ou ng/dev incoherent "
                        "(dev > 1e-8 ou ng = 0 sur un gap nul)",
    "O10-NOEUD-CHIRAL-DEPLACE": ">= 1 point gapless avec ng > 0 et "
                                "min(n+,n-) = 0 au seuil scelle 1e-09 "
                                "-> dossier nouveau OUVERT ; papier "
                                "NON amende sans tribunal re-booke "
                                "(discipline V441)",
    "O10-NOEUDS-DEPLACES-VECTORIELS": "tout point gapless a ng > 0 et "
                                      "min(n+,n-) > 0 aux deux seuils "
                                      "1e-09 et 1e-03 : chiralite "
                                      "certifiee absente aux points de "
                                      "mesure ET aux vrais points "
                                      "gapless ; O10 close par donnees"}
okV = status != "MACHINERY-BROKEN"
chk("VERDICT: %s — zeros %d (chiral au seuil scelle %d, vectoriel "
    "aux deux seuils %d), trous %d, lignes sans zero %d ; T0 vertes "
    "(hors datum) : %s ; papier NON touche"
    % (status, n_zeros, n_chiral, n_vec, n_trous, n_lines_no_zero,
       all(c["ok"] for c in machinery_names)), okV, detail=status)


def dump(st, ok):
    out = {"id": "V460_noeuds_deplaces_census_lignes", "tier": 1,
           "status": st, "pass": ok, "paper": False, "verdict": st,
           "cpu_backend": ("CPU SEUL (BLAS 1 fil, nice 19 apres le --, "
                           "scope transitoire v460offsys, MemoryMax "
                           "1500M, swap 0) ; GPU 0/1 non touches ; "
                           "horloge epinglee CL10_ANGLE=0,2 (le membre "
                           "g=1/5), pattern V459"),
           "data": data, "checks": checks,
           "ledger_B": {
               "provenance": ("fork de V459 — moteur V192 recopie "
                              "VERBATIM (P6 six-stage, produit interne "
                              "45-plans puissance 6, kron) au membre "
                              "(a,b,theta) = (0,2;0,2;0,2) ; douze "
                              "lignes de face parametrees par le "
                              "scalaire commun x des deux composantes "
                              "non nulles, grille [0 ; pi/2+0,03] au "
                              "pas 2e-4, raffine dore tol 1e-13 ; "
                              "estimateurs V102/q1_light/chiral_split/"
                              "V63 recopies de V459 ; unique artefact "
                              "LU : l'ancre V459 (q_local_min des "
                              "douze, rejoues)"),
               "witness_semantics": ("census des lignes de face : "
                                     "gapless = gap <= 1e-12 apres "
                                     "raffine, trou consigne ; aux "
                                     "points gapless, Q1 legere, Q2 "
                                     "dispersive (100 directions), Q3 "
                                     "chirale au seuil scelle 1e-09 et "
                                     "fenetre 1e-03 ; vectoriel = "
                                     "ng > 0 et min(n+,n-) > 0 aux "
                                     "DEUX seuils ; dateur d'orbite et "
                                     "T0-aniso consigns comme datum")},
           "property": ("full face-line census of the g=1/5 Wilson "
                        "family at the implemented clock: gapless "
                        "points shifted 7.06e-04 per coordinate from "
                        "the certified M, three qualities re-tested at "
                        "the true gapless points, V459 anchors replayed, "
                        "paper untouched")}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(resdir,
                           "v460_noeuds_deplaces_census_lignes%s.json"
                           % ("_smoke" if SMOKE else "")), "w") as fh:
        json.dump(out, fh, indent=1, default=float)
    log("%s" % st)


data["smoke"] = SMOKE
data["smoke_note"] = ("SMOKE : LINE_STEP = 2e-3, UNE ligne (le noeud "
                      "0), %d directions, bande aniso elargie "
                      "[0,6 ; 1,0] (fit mal conditionne a 16 "
                      "directions — datum) ; le smoke ne porte AUCUN "
                      "verdict" % N_DIRS) if SMOKE else None
dump(status, okV)
if SMOKE:
    log("DEV-SMOKE complete: status %s dumpue en _smoke.json, NON "
        "officiel" % status)
sys.exit(0 if okV else 1)
