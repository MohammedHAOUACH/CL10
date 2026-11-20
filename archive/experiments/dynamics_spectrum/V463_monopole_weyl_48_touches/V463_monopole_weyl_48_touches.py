#!/usr/bin/env python3
r"""V463 - charge de monopole de Berry des 48 touches de V460
(BOOKING 2026-11-20, ordre auteur « corrige, trouve des solutions
comme un grand physicien pour resoudre le resultat negatif » ;
48e compagnon, 372e experience, dynamics_spectrum, tier 1 ; CPU
SEUL ; contrainte auteur <= 1 h ; GPU 0/1 NON touches).

QUESTION BOOKEE (residu NOMME O10, reprise structurelle du pli
V460) : le split au point (V460) n'est pas l'observable qui
survit au contact QUADRATIQUE (gap en kappa(x-x0)^2 le long de la
ligne, vitesse nulle consignee V460). La charge d'un point de
contact est le FLUX DE BERRY du fibre des deux bandes qui se
touchent a travers une sphere isolante — entier topologique (Weyl
simple +-1, double Weyl +-2, touchement trivial 0). Nielsen–
Ninomiya : somme des charges sur la BZ = 0. La charge PAR POINT
decide : (a) O10-TOUCHE-WEYL-DOUBLEES — contenu de Weyl reel
(double, certifie) : la porte est la levee du doublage, pas son
camouflage ; (b) O10-TOUCHE-TRIVIALES — les 48 touches ne sont pas
des points de Weyl : O10 ferme STRUCTURELLEMENT, aucun
reinterpretage ne sauve la claim chirale ; (c) MACHINERY-BROKEN.

OBJET : moteur V192/V460 recopie VERBATIM (fork du fichier plie :
T0-w2, T0-w2-suite, T0-moteur vs SC.bloch, T0-12noeuds, T0-orbite,
meme engine P6/U16/kron 128 pour les ancres gap_at) ; les 48 points
q_zero reCHARGES du json officiel V460 (data.zeros_table) et
re-certifies gap <= 1e-12 (T0-anchor-V460, pattern T0-anchor-V459
du pli V460). LE FIBRE EST AU MODULE 256 (ADDENDA V463-0 (8) :
gap_at = min |phase| — cl10/altcell.py:618 ; le couple sans-gap =
bande+miroir traversant 0, module step32 = kron(P6, U32) — le
module ou V460 compte ng = 2 ; le 128 ne porte qu'UNE bande a
|phase| ~ 0, il n'est pas le support de la touche).

METHODE (bookee + ADDENDA V463-0) : Fukui–Hosotani sur sphere
polaire Ntheta x Nphi = 32 x 64 (officiel), variables de lien
det du polar-factor du recouvrement 2x2 du fibre, Chern = somme
des arg de plaquettes / 2pi — ENTIER par construction (garde
|Chern - arrondi| <= 1e-06). Rayons : {3e-04, 1e-03, 3e-03} pour
les 48 points + 1e-02 pour 4 representants (un par classe
d'abscisse) ; rayon retenu = plus petit passant l'ISOLATION
(ADDENDA (5)+(8) : gap absolu fibre/non-fibre >= 1e-09 ET
coherence s2/s3 <= 0,5 en chaque point du filet) ; stabilite exige
sur >= 2 rayons passants ; zero passant = MACHINERY-BROKEN. Route
FACTORISEE (ADDENDA (1)+(8)) : bands(q) par eig(P6 8x8) x eig(U32
32x32 constant) (le module 256 = kron), equivalence PRUVIE par
T0-kron (12 M + 8 points de filet : phases triées et projecteur du
fibre egaux a 1e-10 vs eig complet du step32) ; DATUM-GARDE : un
representant (ligne 0, x = 1,5715020) calcule AUSSI par la route
eig complet, charge identique exigee.

GARDE ORBITALE (ADDENDA (3) — correction de la garde bookee,
pattern V456-2/V462-0) : O_h contient des impropres qui retournent
le SIGNE de la charge ; la garde est |charge| egale sur les 12
points de chaque orbite (4 orbites x 12 = 48) ; signes et sommes
par orbite CONSIGNES (datum) ; somme globale des 48 charges = 0 =
garde N–N (un calcul qui la viole est casse, pas un theoreme
faux).

CHANCE (consignee AVANT au booking) : le Chern est un ENTIER
topologique — aucun franchissement de seuil, E_false inapplicable ;
la discretion remplace la chance (pattern V436/V437, objets
discrets certifies).

SMOKE V463_DEV_SMOKE=1 : 1 point (ligne 0, x = 1,5715020), rayon
1e-03 seul, filet 16 x 32 ; T0-kron et T0-anchor joues en entier ;
verdicts NON rendus.

FABRICATION : artefacts LUS : V460 (json officiel, les 48 points)
— RIEN D'AUTRE (liste interdite verbatim V458/V460 :
V308/V325/V411/V414/V420/V436/V437/V450/V452/V453/V455) ; garde
T0-fabrication. Hygiene : CPU seul (numpy, BLAS 1 fil, cupy/torch
jamais importes — T0-backend pattern V445), scope v463offsys.
"""
import json
import math
import os
import re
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
SMOKE = os.environ.get("V463_DEV_SMOKE") == "1"

# ---------------- les parametres bookees (aucun dial) -----------------
A_ANG = 0.2                                 # g = 1/5, intra-block
B_ANG = 0.2                                 # g = 1/5, inter-block
TH_ANG = 0.2                                # g = 1/5, interne
R_SET = [3e-4, 1e-3, 3e-3]                  # rayons pour les 48
R_REPR = 1e-2                               # rayon des 4 representants
NTH, NPH = (16, 32) if SMOKE else (32, 64)  # filet de sphere
ISO_ABS_G = 1e-09                               # gap absolu ADDENDA (5)
SEL_MARGIN = 0.5                                # coherence selection
INT_G = 1e-06                               # Chern entier
KRON_G = 1e-10                              # equivalence T0-kron
ANCH_G = 1e-12                              # ancres V460 re-certifiees
ORBIT_X_G = 1e-06                           # regroupement par abscisse


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0_CLOCK, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "ok": bool(ok), "detail": detail})
    log("%s %s" % ("OK " if ok else "FAIL", name))
    return bool(ok)


def rss(tag=""):
    txt = open("/proc/self/status").read()
    rss_mb = int(re.search(r"VmRSS:\s+(\d+)", txt).group(1)) // 1024
    hwm_mb = int(re.search(r"VmHWM:\s+(\d+)", txt).group(1)) // 1024
    log("rss %s: %d MB (hwm %d MB)" % (tag, rss_mb, hwm_mb))


def dump(status, ok):
    out = {"id": "V463_monopole_weyl_48_touches", "tier": 1,
           "status": status, "pass": ok, "paper": False,
           "verdict": status,
           "cpu_backend": ("CPU SEUL (BLAS 1 fil, nice 19 apres le "
                           "--, scope v463offsys MemoryMax 2000M "
                           "swap 0) ; GPU 0/1 non touches ; cupy/"
                           "torch jamais importes"),
           "artefacts_lus": ARTIFACTS_LOADED,
           "data": data, "checks": checks,
           "property": ("Berry-monopole charge (Fukui-Hosotani, "
                        "integer invariant) of each of the 48 "
                        "gapless touches certified by V460, at "
                        "three book radii with an isolation guard ;"
                        " N-N total-sum guard ; orbit |charge| "
                        "guard ; paper untouched")}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(
            resdir, "v463_monopole_weyl_48_touches%s"
            ".json" % ("_smoke" if SMOKE else "")), "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    log("%s" % status)


# ---------------- garde de fabrication : artefacts LUS ----------------
ARTIFACTS_LOADED = []
FORBIDDEN_IDS = ["V308", "V325", "V411", "V414", "V420", "V436",
                 "V437", "V450", "V452", "V453", "V455"]


def jload_art(relpath, art_id):
    p = os.path.join(ROOT, relpath)
    ARTIFACTS_LOADED.append(art_id)
    with open(p) as fh:
        return json.load(fh)


# ---------------- le moteur : V192 verbatim (fork V460) ---------------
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


# ---------------- T0-backend : CPU seul (pattern V445) ----------------
chk("T0-backend: numpy seul (CL10_BACKEND=numpy), aucun cupy/torch "
    "importe - GPU immotive",
    os.environ.get("CL10_BACKEND") == "numpy"
    and "cupy" not in sys.modules and "torch" not in sys.modules)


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
    iw2dev <= 1e-12 and iwherm <= 1e-12 and iwtr <= 1e-12
    and n_plus == 16 and n_minus == 16)
w_sig = AC.pseudoscalar_sig(0)
chk("T0-w2-suite: w de cl10.altcell.pseudoscalar_sig(0) (signature "
    "Cl(10,0)) == w de cl10.cpt a %.1e <= 1e-12 (le meme objet des "
    "deux cotes de la bibliotheque)"
    % float(np.max(np.abs(w - w_sig))),
    float(np.max(np.abs(w - w_sig))) <= 1e-12)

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
    eng_dev <= 1e-14 and mirror_dev <= 1e-12)

# ---------------- T0-12noeuds : les douze M certifies ------------------
chk("T0-12noeuds-compte: cl10.supercell.M_POINTS (liste certifiee "
    "« star 12, C2v ») compte %d noeuds" % len(MPTS), len(MPTS) == 12)
node_gaps = [gap_of(step(q)) for q in MPTS]
ogap = max(node_gaps) - min(node_gaps)
chk("T0-orbite: les douze gaps des M sont EGAUX a %.1e <= 1e-12 "
    "(une seule orbite O_h — ADDENDA V459-0 (1)) ; gap consigne "
    "%.6e (attendu 2,003e-04 — V102/V142)" % (ogap, node_gaps[0]),
    ogap <= 1e-12)


# ---------------- T0-anchor-V460 : les 48 touches rechargees ----------
v460 = jload_art("archive/experiments/dynamics_spectrum/"
                 "V460_noeuds_deplaces_census_lignes/results/"
                 "v460_noeuds_deplaces_census_lignes.json", "V460")
ZROWS = v460["data"]["zeros_table"]
chk("T0-fabrication: artefacts LUS = %s — sous-ensemble des licites "
    "{V460} ; RIEN D'AUTRE (liste interdite verbatim V458/V460 : "
    "%s) ; batterie et scanning homes jamais touches"
    % (sorted(set(ARTIFACTS_LOADED)), FORBIDDEN_IDS),
    set(ARTIFACTS_LOADED) <= {"V460"})
chk("T0-anchor-V460: les %d touches de V460 (data.zeros_table) sont "
    "re-certifiees gap_of(step(q_zero)) <= 1e-12 avec le MEME moteur "
    "recopie ; max observe %.1e ; toute perte = recopie moteur CASSEE "
    "(pattern T0-anchor-V459 du pli V460)"
    % (len(ZROWS), max(gap_of(step(tuple(r["q"]))) for r in ZROWS)),
    len(ZROWS) == 48
    and all(gap_of(step(tuple(r["q"]))) <= ANCH_G for r in ZROWS))


# ---------------- bands(q) factorisees (ADDENDA V463-0 (1)) -----------
def eig_normal(M, tol=1e-9):
    """eig d'une matrice NORMALE (unitaire ici) avec base ORTHONORMALE
    par amas de phases identiques (QR dans chaque amas — le span et les
    phases sont preservés, la base devient orthonormee)."""
    ev, V = np.linalg.eig(M)
    ph = np.angle(ev)
    order = np.argsort(ph)
    ev, V = ev[order], V[:, order]
    k = 0
    while k < len(ev):
        j = k
        while j + 1 < len(ev) \
                and abs(ph_from(ev[j + 1]) - ph_from(ev[k])) < tol:
            j += 1
        if j > k:
            Q, _R = np.linalg.qr(V[:, k:j + 1])
            V[:, k:j + 1] = Q
        k = j + 1
    return ev, V


def ph_from(ev):
    return np.angle(ev)


uW32_c, uV32 = eig_normal(U32)         # 32 phases + base fixe (constante)
UW32 = np.angle(uW32_c)


def bands(q):
    """ADDENDA V463-0 (8) : module 256 = step32 = kron(P6, U32) —
    phases des 256 paires (m, n) = angle(P6_m) + angle(U32_n) mod
    2pi, et base propre de P6 (orthonormale par amas)."""
    wP, VM = eig_normal(P6(q))
    ph = np.angle(np.exp(1j * (np.angle(wP)[:, None] + UW32[None, :])))
    return ph.ravel(), VM


def fiber_cols(sel, VM):
    V = np.empty((256, 2), dtype=np.complex128)
    for k, pi in enumerate(sel):
        m, n = divmod(int(pi), 32)
        V[:, k] = np.kron(VM[:, m], uV32[:, n])
    return V


def sel_iso(ph):
    """ADDENDA V463-0 (8)+(5) : le fibre est le COUPLE BANDE+MIROIR
    qui traverse la phase 0 a q_zero (module 256 — le module ou
    V460 compte ng = 2), soit les DEUX plus petites |phase| ; iso =
    ecart de phase minimal fibre/non-fibre ; marge = s2/s3."""
    ap = np.abs(ph)
    srt = np.sort(ap)
    sel = np.argsort(ap)[:2]
    rest = np.delete(np.arange(256), sel)
    d = np.angle(np.exp(1j * (ph[sel][:, None] - ph[rest][None, :])))
    iso = float(np.min(np.abs(d)))
    s2 = float(srt[1])
    s3 = float(srt[2])
    selmarg = s2 / s3 if s3 > 0 else float("inf")
    return sel, iso, selmarg


# ---------------- T0-kron : equivalence facteurs vs eig complet -------
def full_bands(q):
    ev, V = eig_normal(step32(q))
    ph = np.angle(ev)
    ap = np.abs(ph)
    srt = np.sort(ap)
    sel = np.argsort(ap)[:2]
    rest = np.delete(np.arange(256), sel)
    d = np.angle(np.exp(1j * (ph[sel][:, None] - ph[rest][None, :])))
    P = V[:, sel]
    s2, s3 = float(srt[1]), float(srt[2])
    return ph, sel, P, float(np.min(np.abs(d))), (
        s2 / s3 if s3 > 0 else float("inf"))


REP_ROW = None
for r in ZROWS:
    if r["line"] == 0 and abs(r["q"][0] - 1.5715020) < 1e-5:
        REP_ROW = r
        break
chk("T0-rep: le representant booke (ligne 0, x = 1,5715020) est "
    "present dans zeros_table", REP_ROW is not None)

kdev = 0.0
kpts = list(MPTS)
_repq = tuple(REP_ROW["q"]) if REP_ROW else (1.5, 1.5, 0.0)
for _th, _ph2 in ((0.4, 1.1), (1.2, 3.3), (2.1, 5.5), (2.9, 0.7)):
    for _rr in (3e-4, 3e-3):
        _d = (math.sin(_th) * math.cos(_ph2),
              math.sin(_th) * math.sin(_ph2), math.cos(_th))
        kpts.append(tuple(_repq[i] + 3 * _rr * _d[i] for i
                          in range(3)))
for q in kpts:
    phf, self_, Pf, isof, tchf = full_bands(q)
    phk, VMk = bands(q)
    selk, isok, tchk_ = sel_iso(phk)
    if float(np.max(np.abs(np.sort(phf) - np.sort(phk)))) > KRON_G:
        kdev = float("inf")
        break
    Vk = fiber_cols(selk, VMk)
    devP = float(np.max(np.abs(Pf @ Pf.conj().T
                               - Vk @ Vk.conj().T)))
    kdev = max(kdev, devP)
chk("T0-kron (ADDENDA V463-0 (1)+(8)) : reconstruction par facteurs "
    "(eig P6 8x8 x eig U32 constant) vs eig COMPLET du step32 256 : "
    "phases triées égales a 1e-10 et projecteur du fibre retenu égal "
    "a %.1e <= 1e-10 sur 12 M + 8 points de filet autour du "
    "representant — la route factorisee est la MEME machinerie"
    % kdev, kdev <= KRON_G)
rss("T0")


# ---------------- Fukui-Hosotani sur sphere ---------------------------
def wrap(a):
    return np.angle(np.exp(1j * a))


def sphere_charge(q0, r, full=False):
    """Chern du fibre du COUPLE BANDE+MIROIR (ADDENDA V463-0 (8) :
    les deux plus petites |phase| au module 256) sur la sphere
    de rayon r autour de q0 (orientation sortante : maillage (theta_i,
    phi_j), i = 0..NTH polaire, j = 0..NPH-1 azimutal). Isolation
    ADDENDA V463-0 (5) : gap absolu >= 1e-09 ET coherence de
    selection (2eme |phase| <= 0,5 x 3eme) en chaque point. Retourne
    (chern_float, chern_int, iso_min, selmarg_max, isole)."""
    nth, nph = NTH, NPH
    Vs = np.empty((nth + 1, nph, 256, 2), dtype=np.complex128)
    iso_min, selmarg_max = float("inf"), 0.0
    for i in range(nth + 1):
        th = i * math.pi / nth
        st, ct = math.sin(th), math.cos(th)
        for j in range(nph):
            if i in (0, nth) and j > 0:
                Vs[i, j] = Vs[i, 0]        # pole : meme point
                continue
            ph2 = j * 2.0 * math.pi / nph
            d = (st * math.cos(ph2), st * math.sin(ph2), ct)
            q = tuple(q0[k] + r * d[k] for k in range(3))
            if full:
                phf, self_, Pf, iso, selm = full_bands(q)
                Vs[i, j] = Pf
            else:
                ph, VM = bands(q)
                sel, iso, selm = sel_iso(ph)
                Vs[i, j] = fiber_cols(sel, VM)
            iso_min = min(iso_min, iso)
            selmarg_max = max(selmarg_max, selm)
    isole = iso_min >= ISO_ABS_G and selmarg_max <= SEL_MARGIN

    def link(A, B):
        Mx = A.conj().T @ B
        Ux, Sx, Vhx = np.linalg.svd(Mx)
        L = np.linalg.det(Ux @ Vhx)
        return L / abs(L)

    Lx = np.ones((nth, nph), dtype=complex)
    Ly = np.ones((nth + 1, nph), dtype=complex)
    for i in range(nth):
        for j in range(nph):
            Lx[i, j] = link(Vs[i, j], Vs[i + 1, j])
    for i in range(nth + 1):
        for j in range(nph):
            Ly[i, j] = link(Vs[i, j], Vs[i, (j + 1) % nph])
    tot = 0.0
    for i in range(nth):
        for j in range(nph):
            pl = (Lx[i, j] * Ly[i + 1, j] * Lx[i, (j + 1) % nph].conj()
                  * Ly[i, j].conj())
            tot += wrap(np.angle(pl))
    ch = tot / (2.0 * math.pi)
    return ch, int(round(ch)), iso_min, selmarg_max, isole


# ---------------- balayage des 48 touches -----------------------------
if SMOKE:
    targets = [REP_ROW] if REP_ROW else []
    radii = [1e-3]
else:
    targets = ZROWS
    radii = list(R_SET)

rows = []
for r_ in targets:
    q0 = tuple(r_["q"])
    rec = {"line": r_["line"], "x0": max(abs(x) for x in q0),
           "q": list(q0), "charges": {}}
    passes = []
    for rr in radii:
        ch, ci, iso, selm, isole = sphere_charge(q0, rr)
        rec["charges"][repr(rr)] = {"chern": ch, "int": ci,
                                    "iso_min": iso, "selmarg": selm,
                                    "isole": isole}
        if isole:
            passes.append((rr, ci, ch))
    rec["rayons_passants"] = [p[0] for p in passes]
    rows.append(rec)
    log("  touche ligne %2d x=%.6f : charges %s ; passants %s"
        % (r_["line"], rec["x0"],
           {k: v["int"] for k, v in rec["charges"].items()},
           rec["rayons_passants"]))

# representants par orbite (classe d'abscisse) — rayon R_REPR
groups = {}
for rec in rows:
    key = round(rec["x0"], 6)
    groups.setdefault(key, []).append(rec)
reps = sorted(groups)[:4] if not SMOKE else []
for key in reps:
    q0 = tuple(groups[key][0]["q"])
    ch, ci, iso, selm, isole = sphere_charge(q0, R_REPR)
    data.setdefault("repr_r1e-2", []).append(
        {"x0": key, "chern": ch, "int": ci, "iso_min": iso,
         "selmarg": selm, "isole": isole})
    log("  representer x0=%.6f r=1e-02 : Chern %.6f (iso %.1e)"
        % (key, ch, iso))

# ---------------- gardes de cohérence ---------------------------------
int_bad = [rec for rec in rows for k, v in rec["charges"].items()
           if abs(v["chern"] - v["int"]) > INT_G]
chk("SCAN-entiers: tout Chern rendu satisfait |Chern - arrondi| <= "
    "1e-06 (Fukui-Hosotani : la somme des arg de plaquettes est "
    "2pi x entier PAR construction ; un echec = filet mord l'isolement)"
    " — %d contre-exemples" % len(int_bad), not int_bad)

no_pass = [rec for rec in rows if not rec["rayons_passants"]]
chk("SCAN-isolation (ADDENDA V463-0 (5)+(8) : gap absolu fibre/"
    "non-fibre >= 1e-09 ET coherence — ecart de la paire consecutive "
    "minimale <= 0,5 x le deuxieme plus petit ecart circulaire, en "
    "chaque point du filet) : chaque touche a AU MOINS UN rayon "
    "booke passant — %d touches sans passant ; zero passant = "
    "MACHINERY-BROKEN comme booke" % len(no_pass),
    not no_pass)

stab_bad = []
for rec in rows:
    ints = sorted({v["int"] for k, v in rec["charges"].items()
                   if rec["charges"][k]["isole"]})
    if len(ints) > 1:
        stab_bad.append((rec["line"], rec["x0"], ints))
chk("SCAN-stabilite-rayon: le Chern est le MEME entier sur tous les "
    "rayons passants (1e-02 representants en datum) — %d divergences"
    % len(stab_bad), not stab_bad)

orb_bad = []
for key, recs in groups.items():
    cis = []
    for rec in recs:
        rp = rec["rayons_passants"]
        if rp:
            cis.append(rec["charges"][repr(rp[0])]["int"])
    if cis and len({abs(c) for c in cis}) != 1:
        orb_bad.append((key, sorted(cis)))
    data.setdefault("orbites", []).append(
        {"x0": key, "n": len(recs), "charges": cis,
         "somme": int(sum(cis))})
chk("SCAN-orbite-O_h (ADDENDA V463-0 (3) — garde CORrigee : les "
    "impropres retournent le SIGNE ; la garde est |charge| egale sur "
    "les 12 points de chaque orbite) — %d orbites incoherentes ; "
    "signes et sommes par orbite CONSIGNES (datum)" % len(orb_bad),
    not orb_bad)

tot = 0
for key, recs in groups.items():
    for rec in recs:
        rp = rec["rayons_passants"]
        if rp:
            tot += rec["charges"][repr(rp[0])]["int"]
chk("SCAN-somme-NN: somme des charges des 48 touches = %d — le "
    "theoreme Nielsen–Ninomiya impose 0 sur la BZ entiere ; un calcul "
    "qui la viole EST casse (garde, pas theoreme en accusation)"
    % tot, tot == 0)

if not SMOKE and REP_ROW is not None:
    rp = next(r_ for r_ in rows if r_["q"] == list(REP_ROW["q"]))
    rr0 = rp["rayons_passants"]
    if rr0:
        chf, cif, isof, tchf, isolef = sphere_charge(
            tuple(REP_ROW["q"]), rr0[0], full=True)
        data["full_route_rep"] = {"chern": chf, "int": cif,
                                  "iso_min": isof, "isole": isolef}
        chk("SCAN-route-eig-complet (ADDENDA V463-0 (1)) : le "
            "representant booke (ligne 0, x = 1,5715020) recalcule par "
            "eig COMPLET du step (2112 evals) donne le MEME Chern "
            "(%.1f vs %d) — la route factorisee ne deplace rien"
            % (chf, rp["charges"][repr(rr0[0])]["int"]),
            abs(chf - rp["charges"][repr(rr0[0])]["int"]) < 0.5)

rss("balayage")
data["rows"] = rows
data["counts"] = {"touches": len(rows),
                  "non_zero": sum(
                      1 for rec in rows
                      if rec["rayons_passants"] and rec["charges"][
                          repr(rec["rayons_passants"][0])]["int"] != 0),
                  "total_charge": tot}

# ---------------- verdicts -------------------------------------------
red = [c["name"].split(":")[0] for c in checks if not c["ok"]]
if any(n.startswith(("T0-", "SCAN-")) for n in red):
    verdict = "MACHINERY-BROKEN"
elif SMOKE:
    verdict = "SMOKE-COMPLETE (verdicts non rendus)"
elif data["counts"]["non_zero"] > 0:
    verdict = "O10-TOUCHE-WEYL-DOUBLEES"
else:
    verdict = "O10-TOUCHE-TRIVIALES"
log("chance : Chern = entier topologique — E_false inapplicable "
    "(discretion consignee AVANT au booking, pattern V436/V437)")
data["duree_s"] = time.time() - T0_CLOCK
if SMOKE:
    dump(verdict + " : %d checks, %d rouges : %s"
         % (len(checks), len(red), red or "aucune"), not red)
else:
    dump(verdict, not red)
    log("cible=O10 : %s ; touches=%d non-zero=%d somme=%d ; "
        "duree %.0f s" % (verdict, len(rows),
                          data["counts"]["non_zero"], tot,
                          time.time() - T0_CLOCK))
sys.exit(0 if not any(n.startswith(("T0-", "SCAN-")) for n in red)
         else 1)
