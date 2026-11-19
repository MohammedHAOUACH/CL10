#!/usr/bin/env python3
r"""V462 - porte G2 et horloges admises : balayage de la lecture
rung-10 sur le domaine de grammaire de la batterie (BOOKING
2026-11-19 « trouve une solution a la question qui reste et aux
fronts nommes » ; 47e compagnon, 371e experience, root_rebuild,
tier 1 ; budget balayage <= 30 min (garde WALL_G = 30 x 60 dans le
script) + raffinement <= 24 min, total <= 47 min < 1 h auteur ;
CPU/mpmath seul, GPU 0/1 NON touches, cupy/torch jamais importes).

ETAT REEL DU FRONT (base du booking, consignee au pre-registration) :
la batterie gelee V440 a DEJA une soumission (presentation.json +
submission_provenance.md ; artefact
results/v440_author_presentation_battery.json) : presentation
« transposition-planaire de la structure certifiee six-etages »,
72 lettres de rotation dim 8, horloge pi*1/36 ; G1 PASSE avec
certificat exact dans Z[zeta_72] (k = 1, signe -1, dev 2,5e-57) ;
G2 MANQUE : def10_bare(pi*1/36) = 49,894170411716914 contre
REQ_DEF = (COEF/3)^0.1 = 0,9638787569864106, et deficit_full
(premier franchissement rung-208) = 3,7745e-04. L'autre ancre :
def10(0,2) = 0,9644132015482024 (= V411 deficit_rung10_bare_mp,
rejouee a 0,0 dans la batterie), read10 = 3*def10^10 =
2,088106865906787, rate COEF = 2,076564111173832 a 5,559e-03 —
« lecture heritee du cinquieme », NON portee par la regle V394 (ii).
V458 a montre 45/45 restrictions nulles sur le noyau de chaine
(lambda_max(HT_a^2) <= 3,12e-16, 0 passeur dans les 91 125 triplets)
: aucun candidat chaine-jauge. LA QUESTION : existe-t-il une horloge
ADMISE par la grammaire de la batterie (g = pi*p/q exact, q <= 256,
non deja scannee) dont la lecture rung-10 tombe dans la porte G2b,
et est-elle structurelle ou inversement reglee ?

MACHINERIE : recopie VERBATIM avec reference de lignes :
mp_ladder_shift (V440:849-912) et ses dictionnaires cache ;
chargement V209 par importlib.util.spec_from_file_location
(V440:127-132) ; skeleton() -> (N, BLOCKS, DENS, D, CART, PLANES209,
TL) (V440:200) ; formule des verdicts G2a/G2b (V440:944-975) ;
cle exacte _rational_pi_ratio (V440:619) ; pool d'exclusion construit
EN LECTURE SEULE sur les artefacts, construction verbatim
V445:129-168 (census V439 + unnamed distincts V439 + importees V438
via V439 + horloge G1 de V440 + census/unnamed V442 + ancre 0,2 +
ancre pi*1/4) PLUS les cles g_key deja consignees (round(g, 11))
dans les rows scannees des artefacts V443 (rows : champ g_key) et
V445 (rows : champ g_key). Constantes lues des artefacts, jamais
recopiees en decimales : COEF = V411["coef"] ;
REQ_DEF = (COEF/3.0)**0.1 ; DEF_CERT = V392["data"]
["deficit_certified_leaf"] (constante lue, consignee en datum).
AUCUN evaluateur rapide float64 : G contracte a |G|max ~ 1,5e-29 a
g = 0,2 et X ~ G^2 ; F_n = cX_n/cG_n echelle en alpha^n —
l'evaluation passe par mpmath dps = 56 (l'appel batterie dps 50 + 6
dans workdps). Cout MESURE ~6,9 s par horloge rung-10 ; rung-208
~ 20x (mesure consignee au booking avec le budget).

PORTES (formules batterie verbatim) : G2b :
|read10 - COEF|/COEF <= 1e-4 (equivalente a |def10 - REQ_DEF| <=
REQ_DEF x 1e-5 = 9,639e-06, equivalence bookee) ; G2a :
|deficit_full - REQ_DEF| <= 1e-9 sur le premier franchissement
rung-208 (190..215, test 1e-9 < |F| <= LOOP, V440:905-911).
Variantes bookees : bare SEULEMENT (AUCUNE declaration ladder_shift
ici — la batterie n'est pas touchee, ni presentation.json, ni
freeze.json ; une soumission eventuelle est un ordre auteur separe).

BALAYAGE : grille g dans [0,05 ; 3,05] (domaine des horloges de
cloture scannees : fenetres bookees V439 [0,05 ; 1,55] + V442
[1,55 ; 3,05], certifie par V443, relaye par V445), pas
SWEEP_STEP = 0,015 -> 201 points ≈ 23 min (le pas 0,005 = 69 min
serait TROP — consigne), consignes par paires (g, def10) au log.
Chaque changement de signe de def10 - REQ_DEF entre points
consecutifs ouvre un bracket ; raffinement bisection jusqu'a
|hi - lo| <= 1e-12 (<= 37 evaluations), plafonne a MAX_ROOTS = 6
brackets raffines (les autres brackets consignes NON raffines,
compteur n_bracket_skips ; depassement sans consignation =
MACHINERY-BROKEN). Pente |df/dg| estimee aux bornes finales de la
bisection (couts deja payes, aucune evaluation supplementaire) ;
largeur du bracket de porte en abscisse :
w = REQ_DEF x 1e-5 / |pente| x (1 + 1e-3). Garde WALL_G = 30 x 60 :
si le balayage depasse 30 min reels, statut INTERROMPUE-SUR-BUDGET
avec les points deja joues (relance = nouveau booking).

DOMAINE ADMIS : g = pi * Fraction(p, q), 0 < p <= q <= 256
(256 = cap exact du certificat cyclotomique G1, Q_EXACT_CAP batterie),
g ∈ [0,05 ; 3,05], exclusions par cle round(g, 11) dans l'union
scannee ; compte consigne N_DOMAINE = n_new + n_exclues + n_dup.
Test d'appartenance SANS evaluation ladder : comparaison dps 50 de
pi*p/q aux bornes mp des brackets RaffINES (39 chiffres de marge
entre 50 chiffres de calcul et 11 chiffres de cle). Pour chaque
admise dans un bracket raffine : re-evaluation ladder COMPLETE
rung-10 + rung-208 (bare) et verdicts G2a_ok / G2b_ok rendus avec
les formules exactes de la batterie (V440:944-975 : def10,
deficit_full, G2a_ok, read10, read10_vs_COEF_rel, G2b_ok).

OBSTRUCTION G1 consignee : _rational_pi_ratio("0.2") -> None ; la
garde ecrit la clause Hermite-Lindemann consignee par V440 (pas de
certificat de fermeture a une horloge non-rationnelle-en-pi force
e^{ig} algebrique) + etiquette PORTEE-G1-SANS-CLOTURE-ADMISE pour
l'habitat « machine implanteee ». G3/G4 restent NOT-EVALUEES (une
ligne, pas une experience).

VERDICTS RESERVES (chaines exactes) : PORTE-G2-ADMISSIBLE (>= 1
horloge admise — pi-rationnelle, q <= 256, non scannee — dans un
bracket, avec G2a_ok ou G2b_ok rendu a l'evaluation ladder : la
porte est atteignable par une horloge NOMMEE ; AUCUNE soumission
ici) ; PORTE-G2-FERMEE-PAR-DONNEE (aucune horloge admise dans aucun
bracket ; les brackets sont consignes avec leurs abscisses a 1e-12 :
la valeur d'horloge qui ouvrirait la porte existe mais n'est pas
admise — donc reglee par inversion, non structurelle ; « la porte
1e-9 est triviale a atteindre pour n'importe quelle cible, ce qui
EST la preuve de non-valeur probante », phrase reprise du pli
V444) ; MACHINERY-BROKEN (ancre de rejouee perdue :
|def10(0,2) - V411_feuille| <= 1e-12 et
|def10(pi*1/36) - row def10 du G2 de l'artefact V440| <= 1e-9 ; ou
compte du pool d'exclusion incoherent ; ou MAX_ROOTS depasse sans
consignation). CAS PARTIEL booke : MAX_ROOTS atteint -> brackets
restants consignes non raffines et verdict portant la mention
« brackets plafonnes ». STATUT booke hors verdict :
INTERROMPUE-SUR-BUDGET (WALL_G depasse pendant le balayage).

SMOKE V462_DEV_SMOKE=1 : SWEEP_STEP = 0,15 (21 points), MAX_ROOTS
= 2, domaine pi-rationnel restreint a q <= 32 ; gardes d'ancre
jouees ENTIEREMENT ; attendu : les deux ancres (def10(0,2) a 1e-12
de la feuille V411 0,9644132015482024 ; def10(pi*1/36) a 1e-9 du
row def10 de l'artefact V440, 49,894170411716914) — sans elles la
recopie de mp_ladder_shift est fautile ; le premier bracket attendu
est pres de g ≈ 0,1995 (la sonde de preparation a mesure
def10(0,19) < REQ_DEF < def10(0,2)) ; si aucun changement de signe
n'apparait entre 0,19 et 0,21, la recopie est FAUTE.

HYGIENE : CPU SEUL — interprete .venv/bin/python (mpmath + scipy
pour V209) ; scope transitoire v462offsys MemoryMax 1200M
MemorySwapMax 0, script lance en -q -e -c pour un log lu en direct
(lecon du pli V459 : le log d'un scope redirige ne se relit pas
pendant le run), nice -n 19 apres le -- ; tr -d '\r' sur le log
avant le pliage ; sudo chown yo:yo du json du scope. Artefacts
LUS (lecture seule) : V440 (rows G2 + cle G1), V443 (rows scannees
: g_key), V445 (rows scannees : g_key), V439/V442 (census +
unnamed), V411 (COEF + feuille ancre), V392 (DEF_CERT), V209
(machinerie + LOOP via importlib) ; RIEN D'AUTRE (garde
T0-fabrication, liste consignee).
"""
import importlib.util
import json
import os
import re
import sys
import time
from fractions import Fraction

os.environ["CL10_BACKEND"] = "numpy"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
           "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import mpmath as mp  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)
os.environ.setdefault("CL10_ANGLE", "0.2")

from cl10.paths import exp  # noqa: E402

_spec9 = importlib.util.spec_from_file_location(
    "v209", os.path.join(ROOT, "archive", "experiments",
                         "scales_loopfactor",
                         "V209_root_clock_degeneracy",
                         "V209_root_clock_degeneracy.py"))
V209 = importlib.util.module_from_spec(_spec9)
_spec9.loader.exec_module(V209)

mp.mp.dps = 45
T0_CLOCK = time.time()
checks = []
data = {}
LOADED = []
SMOKE = os.environ.get("V462_DEV_SMOKE") == "1"

# ---------------- parametres bookes -----------------------------------
if SMOKE:
    SWEEP_STEP = 0.15
    MAX_ROOTS = 2
    Q_CAP = 32
else:
    SWEEP_STEP = 0.015
    MAX_ROOTS = 6
    Q_CAP = 256
G_LO, G_HI = 0.05, 3.05
ROOT_TOL = 1e-12
MAX_BISECT = 37
WALL_G = 30 * 60
DOOR_REL = 1e-4                      # porte G2b (batterie)
LADDER_DPS = 50                     # appel batterie ; dps+6=56


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0_CLOCK, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "ok": bool(ok), "detail": detail})
    log("%s %s" % ("OK " if ok else "FAIL", name))
    return bool(ok)


def dump(status, ok):
    out = {"id": "V462_ladder_g2_admissible_scan", "tier": 1,
           "status": status, "pass": ok, "paper": False,
           "verdict": status,
           "cpu_backend": ("CPU SEUL (mpmath dps 56, BLAS 1 fil, "
                           "nice 19 apres le --, scope v462offsys "
                           "MemoryMax 1200M swap 0) ; GPU 0/1 non "
                           "touches ; cupy/torch jamais importes"),
           "data": data, "checks": checks,
           "property": ("rung-10 read10 ladder over the grid "
                        "[0.05, 3.05] step 0.015; pi-rational "
                        "admissible domain q <= 256 with read-only "
                        "exclusion pool; G2a/G2b battery formulas "
                        "verbatim; battery frozen, untouched; paper "
                        "untouched")}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(
            resdir, "v462_ladder_g2_admissible_scan%s.json"
            % ("_smoke" if SMOKE else "")), "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    log("%s" % status)


def jload(name):
    LOADED.append(name)
    with open(exp(name, "results", "%s.json" % name.lower())) as fh:
        return json.load(fh)


# ---------------- T0-backend : CPU seul (pattern V445) -----------------
chk("T0-backend: numpy+mpmath+scipy (V209) seuls (CL10_BACKEND="
    "numpy), aucun cupy/torch importe - GPU immotive",
    os.environ.get("CL10_BACKEND") == "numpy"
    and "cupy" not in sys.modules and "torch" not in sys.modules,
    detail="CL10_BACKEND=%s cupy=%s torch=%s"
           % (os.environ.get("CL10_BACKEND"),
              "cupy" in sys.modules, "torch" in sys.modules))

# ---------------- constantes pincees, lues des artefacts --------------
V411_J = jload("V411_planes_full_two_contact_tribunal")["data"]
V392_J = jload("V392_two_contact_exact_ladder")
V439_J = jload("V439_ordered_stage_class_root_scan")["data"]
V440_J = jload("V440_author_presentation_battery")["data"]
V443_J = jload("V443_tension_ratio_clock_scan")["data"]
V445_J = jload("V445_treillis_coxeter_clock_scan")["data"]
DEF_CERT = float(V392_J["data"]["deficit_certified_leaf"])
COEF = float(V411_J["coef"])                        # 2.076564111173832
REQ_DEF = (COEF / 3.0) ** 0.1                       # 0.9638787569864106
LOOP = float(V209.LOOP)                             # 1/(16 pi)
DOOR_DEF = mp.mpf(repr(REQ_DEF)) * mp.mpf(DOOR_REL)
chk("T0-constantes: V209.D_S=32 V209.D_L=45 V209.EIGS=(-32,-12,4) "
    "V209.LOOP=%r ; COEF=%.15f (V411) ; REQ_DEF=(COEF/3)^0.1="
    "%.16f ; DEF_CERT=%.15f (V392, constante lue consignee)"
    % (LOOP, COEF, REQ_DEF, DEF_CERT),
    V209.D_S == 32 and V209.D_L == 45
    and V209.EIGS == (-32, -12, 4)
    and abs(LOOP - 0.019894367886486918) <= 1e-16,
    detail="D_S=%d D_L=%d EIGS=%s LOOP=%.17g"
           % (V209.D_S, V209.D_L, V209.EIGS, LOOP))
data["constantes"] = {"COEF": COEF, "REQ_DEF": REQ_DEF,
                      "LOOP": LOOP, "DEF_CERT": DEF_CERT,
                      "DOOR_DEF": mp.nstr(DOOR_DEF, 12)}
_N, BLOCKS, DENS, _D, CART, PLANES209, _TL = V209.skeleton()

# ---------------- machinerie ladder (V440:849-912 VERBATIM) -----------
_GC = {}


def mp_ladder_shift(angle_expr, nmax, dps, planes, blocks, dens, cart,
                    shift_term=None, shift_eig=None):
    with mp.workdps(dps + 6):
        txt = str(angle_expr)
        g = (mp.mpf(txt) if txt.replace('.', '', 1).replace('-', '', 1)
             .isdigit()
             else eval(txt, {"mp": mp, "mpf": mp.mpf, "pi": mp.pi,
                             "sqrt": mp.sqrt}))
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
            Mterms[e] = Ma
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
        Xp, Gp = V209.ceye(V209.D_S, mp.mpf(1), mp.mpf(0)), \
            V209.ceye(V209.D_S, mp.mpf(1), mp.mpf(0))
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


# ---------------- ancres de rejouee (garde MACHINERY-BROKEN) ----------
t0a = time.time()
r10_02, _, _ = mp_ladder_shift("0.2", 10, LADDER_DPS, PLANES209,
                               BLOCKS, DENS, CART)
def10_02 = float(abs(r10_02[10]["F"]) / LOOP)
leaf_bare = float(V411_J["deficit_rung10_bare_mp"])
anchor_dev_02 = abs(def10_02 - leaf_bare)
G2_440 = V440_J["G2"]
row440 = [r for r in G2_440.get("rows", []) if r["variant"] == "bare"]
row440 = row440[0] if row440 else None
r10_pi36, _, _ = mp_ladder_shift("pi*1/36", 10, LADDER_DPS,
                                 PLANES209, BLOCKS, DENS, CART)
def10_pi36 = float(abs(r10_pi36[10]["F"]) / LOOP)
anchor_dev_36 = (abs(def10_pi36 - float(row440["def10"]))
                 if row440 else float("inf"))
log("ancres en %.1f s : def10(0.2)=%.15f (feuille V411 %.15f, dev "
    "%.1e) ; def10(pi*1/36)=%.15f (row V440 %.15f, dev %.1e)"
    % (time.time() - t0a, def10_02, leaf_bare, anchor_dev_02,
       def10_pi36, float(row440["def10"]) if row440 else -1,
       anchor_dev_36))
chk("T0-ancres-rejouees: |def10(0,2) - feuille V411| <= 1e-12 ET "
    "|def10(pi*1/36) - row def10 G2 de l'artefact V440| <= 1e-9 "
    "(recopie verbatim de mp_ladder_shift prouvee ; sinon "
    "MACHINERY-BROKEN)",
    anchor_dev_02 <= 1e-12 and anchor_dev_36 <= 1e-9,
    detail="dev02=%.3e dev36=%.3e" % (anchor_dev_02, anchor_dev_36))
if not (anchor_dev_02 <= 1e-12 and anchor_dev_36 <= 1e-9):
    dump("MACHINERY-BROKEN", False)
    sys.exit(1)
data["ancres"] = {"def10_0_2": def10_02, "V411_leaf": leaf_bare,
                  "dev02": anchor_dev_02,
                  "def10_pi_1_36": def10_pi36,
                  "V440_row_def10": (float(row440["def10"])
                                     if row440 else None),
                  "V440_row_deficit_full": (
                      row440.get("deficit_full") if row440 else None),
                  "dev36": anchor_dev_36}

# ---------------- cle exacte G1 (V440:619 VERBATIM) + clause ----------
def _rational_pi_ratio(gtxt):
    """if clock == pi * (rational) exactly by the frozen string grammar
    ('pi', 'pi*p/q', 'pi*p', 'p/q*pi', 'p*pi'), return the Fraction,
    else None."""
    txt = str(gtxt).replace(" ", "")
    if txt == "pi":
        return Fraction(1)
    if txt.startswith("pi*"):
        try:
            return Fraction(txt[3:])
        except (ValueError, ZeroDivisionError):
            return None
    if txt.endswith("*pi"):
        try:
            return Fraction(txt[:-3])
        except (ValueError, ZeroDivisionError):
            return None
    return None


g1_obstruction = _rational_pi_ratio("0.2")
chk("T0-obstruction-G1-consignee: _rational_pi_ratio('0.2') -> "
    "%r ; clause Hermite-Lindemann consignee par V440 : aucune "
    "certification de fermeture W(g)^k = +-I n'est possible a une "
    "horloge non rationnelle-en-pi sans force e^{ig} algebrique ; "
    "etiquette PORTEE-G1-SANS-CLOTURE-ADMISE pour l'habitat "
    "« machine implanteee » (0,2 a porte la lecture G2 sans "
    "cloture admise)" % (g1_obstruction,),
    g1_obstruction is None)
data["G1_obstruction_implantee"] = {
    "ratio": None, "etiquette": "PORTEE-G1-SANS-CLOTURE-ADMISE",
    "clause": ("Hermite-Lindemann (V440) : e^{i*0.2} transcendant "
               "force - pas de certificat exact dans Z[zeta_m] ; "
               "la batterie G1 n'a passe que pour pi*1/36")}

# ---------------- pool d'exclusion (V445:129-168 VERBATIM) ------------
POOL443 = []


def add_clock(expr_txt, src):
    POOL443.append({"expr": expr_txt, "src": src})


for k in sorted(V439_J["scan"]["census_closures_per_clock"]):
    add_clock(k, "V439 census key")
for g in V439_J["scan"]["witness_clocks_unnamed_distinct"]:
    add_clock(repr(float(g)), "V439 unnamed distinct clock")
for r in V439_J["G2_witnesses"]["imported_V438_clocks"]:
    add_clock(r["clock"].split(":")[0], "V438 imported clock (via V439)")
add_clock(V440_J["G1"]["clock"], "V440 EXACT certificate clock")
try:
    V442_FOLD = exp("V442_upper_window_root_scan", "results",
                    "v442_upper_window_root_scan.json")
except FileNotFoundError:
    V442_FOLD = None
V442_J = None
if V442_FOLD is not None and os.path.exists(V442_FOLD):
    LOADED.append("V442_upper_window_root_scan")
    with open(V442_FOLD) as fh:
        V442_J = json.load(fh)["data"]
    for k in sorted(V442_J["scan"]["census_closures_per_clock"]):
        add_clock(k, "V442 census key")
    for g in V442_J["scan"]["witness_clocks_unnamed_distinct"]:
        add_clock(repr(float(g)), "V442 unnamed distinct clock")
add_clock("0.2", "fifth anchor clock")
add_clock("pi*1/4", "V436 pi/4 anchor clock")


def mp_eval(expr_txt):
    if re.fullmatch(r"-?[0-9.]+", expr_txt):
        return mp.mpf(expr_txt)
    return eval(expr_txt, {"mp": mp, "mpf": mp.mpf, "pi": mp.pi,
                           "sqrt": mp.sqrt})


with mp.workdps(50):
    SCANNED_KEYS = {round(float(mp_eval(c["expr"])), 11)
                    for c in POOL443}
    SCANNED_KEYS.add(round(float(mp.mpf("0.2")), 11))
    SCANNED_KEYS.add(round(float(mp.pi / 4), 11))
    # cles g_key deja consignees des rows scannees V443 et V445
    n_key443 = n_key445 = 0
    for r in V443_J["scan"]["rows"]:
        SCANNED_KEYS.add(float(r["g_key"]))
        n_key443 += 1
    for r in V445_J["scan"]["rows"]:
        SCANNED_KEYS.add(float(r["g_key"]))
        n_key445 += 1
N_SCANNED_KEYS = len(SCANNED_KEYS)
log("pool d'exclusion : %d expressions construites (V439/V440/"
    "V442/ancres) + %d g_key V443 + %d g_key V445 -> %d cles "
    "round(g,11) distinctes" % (len(POOL443), n_key443, n_key445,
                                N_SCANNED_KEYS))
# ---------------- domaine admis : pi-rationnel q <= Q_CAP -------------
DOMAINE = {}          # Fraction -> cle round(g,11)
n_pairs = n_dup = n_out = 0
with mp.workdps(50):
    for q in range(1, Q_CAP + 1):
        for p in range(1, q + 1):
            n_pairs += 1
            fr = Fraction(p, q)
            if fr in DOMAINE:
                n_dup += 1
                continue
            gmp = mp.pi * mp.mpf(p) / mp.mpf(q)
            if not (G_LO <= gmp <= G_HI):
                DOMAINE[fr] = None
                n_out += 1
                continue
            DOMAINE[fr] = round(float(gmp), 11)
N_DOMAINE = sum(1 for v in DOMAINE.values() if v is not None)
N_EXCL = sum(1 for v in DOMAINE.values()
             if v is not None and v in SCANNED_KEYS)
N_NEW = N_DOMAINE - N_EXCL
chk("T0-pool-exclusion: arithmetique du domaine admis consignee - "
    "%d paires (p,q), q <= %d, g dans [%.2f ; %.2f] -> %d fractions "
    "distinctes dans l'intervalle = %d nouvelles + %d exclues par "
    "cle round(g,11) dans l'union scannee (%d cles) ; compte "
    "complet : %d = %d dans-intervalle + %d hors-intervalle + %d "
    "dup internes (reduction de Fractions)"
    % (n_pairs, Q_CAP, G_LO, G_HI, N_DOMAINE, N_NEW, N_EXCL,
       N_SCANNED_KEYS, n_pairs, N_DOMAINE, n_out, n_dup),
    N_DOMAINE == N_NEW + N_EXCL and n_pairs == N_DOMAINE + n_out
    + n_dup,
    detail="n_new=%d n_excl=%s n_dup=%d hors-intervalle=%d"
           % (N_NEW, N_EXCL, n_dup, n_out))
data["domaine"] = {"q_cap": Q_CAP, "n_pairs": n_pairs,
                   "n_distinct": N_DOMAINE, "n_new": N_NEW,
                   "n_exclues": N_EXCL, "n_dup": n_dup,
                   "n_scanned_keys": N_SCANNED_KEYS}


def def10_of(txt):
    """lecture rung-10 (formule batterie verbatim), en mp."""
    out, _, _ = mp_ladder_shift(txt, 10, LADDER_DPS, PLANES209,
                                BLOCKS, DENS, CART)
    return abs(out[10]["F"]) / mp.mpf(repr(LOOP))


# ---------------- balayage de la lecture rung-10 ----------------------
SWEEP = []
BRACKETS = []            # (lo, hi) en abscisses mp (bracket sign)
n_bracket_skips = 0
tsw = time.time()
interrupted = False
nsteps = int(round((G_HI - G_LO) / SWEEP_STEP))
prev = None              # (g_mp, f_mp, txt)
log("balayage %d points, pas %.3f, ~%.1f s/point mesure"
    % (nsteps + 1, SWEEP_STEP, 6.9))
for i in range(nsteps + 1):
    mi = int(round((G_LO + i * SWEEP_STEP) * 1000))
    txt = "%d.%03d" % (mi // 1000, mi % 1000)
    d10 = def10_of(txt)
    f = d10 - mp.mpf(repr(REQ_DEF))
    g_mp = mp.mpf(txt)
    SWEEP.append((txt, float(d10)))
    log("  SWEEP %s def10=%.12f f=%+.3e" % (txt, float(d10), f))
    if prev is not None and (prev[1] > 0) != (f > 0):
        BRACKETS.append((prev[0], g_mp))
        log("  >> CHANGEMENT DE SIGNE bracket [%.6f ; %.6f]"
            % (prev[0], g_mp))
    prev = (g_mp, f, txt)
    if time.time() - tsw > WALL_G:
        interrupted = True
        break
data["balayage"] = {"points": len(SWEEP), "brackets": len(BRACKETS),
                    "secondes": time.time() - tsw,
                    "interrupte": interrupted,
                    "min_abs_f": min(abs(mp.mpf(repr(d))
                                 - mp.mpf(repr(REQ_DEF)))
                             for _, d in SWEEP)
                    if SWEEP else None}
if interrupted:
    log("WALL_G = %d s DEPASSE pendant le balayage apres %d "
        "points - statut booke INTERROMPUE-SUR-BUDGET (relance = "
        "nouveau booking)" % (WALL_G, len(SWEEP)))
    chk("WALL_G: balayage interrompu sur budget, points consignes",
        True, detail="%d points, %d brackets, min|f|=%s"
        % (len(SWEEP), len(BRACKETS), data["balayage"]["min_abs_f"]))
    data["sweep_points"] = SWEEP
    dump("INTERROMPUE-SUR-BUDGET (balayage > %d s ; points et "
         "brackets consignes ; relance = nouveau booking)" % WALL_G,
         False)
    sys.exit(0)

# ---------------- plateau d'ancre (ADDENDA V462-0 : attente amendee) --
best = min(((abs(mp.mpf(repr(d)) - mp.mpf(repr(REQ_DEF))), gtxt)
            for gtxt, d in SWEEP), key=lambda t: t[0])
chk("SCAN-plateau-ancre: le minimum de |def10 - REQ_DEF| sur la "
    "grille vaut %.3e a g = %s - dans [0.185 ; 0.215] et <= 1e-3 : "
    "la region de porte de l'ancre 0,2 est detectee par la grille. "
    "ADDENDA V462-0 (correction de la GARDE, pattern V456-2, "
    "science inchangee) : l'attente bookee 'premier bracket dans "
    "[0.19 ; 0.21]' provenait d'une sonde au pas 0,01 - la grille "
    "0.015 ne resout pas les doubles franchissements d'une "
    "oscillation de def10 a echelle tres inferieure au pas "
    "(f(0.185) = +3.8e-01, f(0.2) = +5.3e-04, tous deux > 0 ; la "
    "sonde donnait f(0.19) < 0 : deux franchissements entre 0.185 "
    "et 0.2, invisibles au pas). La verification vraie de la "
    "recopie mp_ladder_shift sont les DEUX ancres rejouees "
    "(dev 0.0 et 7.1e-15), garde MACHINERY-BROKEN deja jouee ; "
    "%d brackets de grille consignes au total sur [0.05 ; 3.05]"
    % (best[0], best[1], len(BRACKETS)),
    best[0] <= mp.mpf("1e-3")
    and mp.mpf("0.185") <= mp.mpf(best[1]) <= mp.mpf("0.215"),
    detail="min|f|=%s a g=%s ; brackets=%d" % (best[0], best[1],
                                               len(BRACKETS)))
data["plateau_ancre"] = {"g": best[1], "abs_f": mp.nstr(best[0], 6)}

# ---------------- raffinement bisection (<= 37 ev, 1e-12) ------------
REFINED = []           # (lo, hi, pente, largeur_porte_en_g)
n_refine_skips = 0
tref = time.time()
WALL_R = 24 * 60
for (lo, hi) in BRACKETS:
    if len(REFINED) >= MAX_ROOTS:
        n_refine_skips += 1
        continue
    if time.time() - tref > WALL_R:
        n_refine_skips += 1
        continue
    a, b = lo, hi
    fa = def10_of(mp.nstr(a, 30)) - mp.mpf(repr(REQ_DEF))
    for _ in range(MAX_BISECT):
        if b - a <= ROOT_TOL:
            break
        m = (a + b) / 2
        fm = def10_of(mp.nstr(m, 30)) - mp.mpf(repr(REQ_DEF))
        if (fm > 0) == (fa > 0):
            a, fa = m, fm
        else:
            b = m
    fb = def10_of(mp.nstr(b, 30)) - mp.mpf(repr(REQ_DEF))
    pente = abs((fb - fa) / (b - a))
    w = DOOR_DEF / pente * (1 + mp.mpf("1e-3"))
    REFINED.append((a, b, pente, w))
    log("  racine raffinee [%.12f ; %.12f] pente=%.4f "
        "largeur-porte=%.3e (%.0f s)"
        % (a, b, pente, w, time.time() - tref))
chk("SCAN-raffinement: MAX_ROOTS = %d consigne ; %d brackets "
    "raffines a 1e-12, %d consignés NON raffines (cas partiel "
    "booke 'brackets plafonnes' le cas echeant) ; depassement "
    "sans consignation = MACHINERY-BROKEN"
    % (MAX_ROOTS, len(REFINED), n_refine_skips),
    len(REFINED) <= MAX_ROOTS
    and len(REFINED) + n_refine_skips == len(BRACKETS),
    detail="refined=%d skips=%d brackets=%d"
           % (len(REFINED), n_refine_skips, len(BRACKETS)))
if len(REFINED) + n_refine_skips != len(BRACKETS):
    dump("MACHINERY-BROKEN", False)
    sys.exit(1)
data["brackets_raffines"] = [
    {"lo": mp.nstr(a, 20), "hi": mp.nstr(b, 20),
     "pente": mp.nstr(pe, 8), "largeur_g": mp.nstr(w, 8)}
    for a, b, pe, w in REFINED]
data["brackets_non_raffines"] = [(mp.nstr(a, 10), mp.nstr(b, 10))
                                 for a, b in BRACKETS[len(REFINED):]]

# ---------------- candidats admis dans les brackets -------------------
ADMIS_ROWS = []
n_admis_testes = 0
with mp.workdps(50):
    for fr, key in DOMAINE.items():
        if key is None or key in SCANNED_KEYS:
            continue
        gmp = mp.pi * mp.mpf(fr.numerator) / mp.mpf(fr.denominator)
        for (a, b, pe, w) in REFINED:
            c = (a + b) / 2
            if abs(gmp - c) <= w:
                n_admis_testes += 1
                txt = "pi*%d/%d" % (fr.numerator, fr.denominator)
                log("  admise dans bracket : g = %s = %.12f "
                    "(q=%d, cle %.11f non scannee) -> ladder "
                    "complete rung-10 + rung-208"
                    % (txt, gmp, fr.denominator, key))
                r10, _, _ = mp_ladder_shift(txt, 10, LADDER_DPS,
                                            PLANES209, BLOCKS,
                                            DENS, CART)
                d10 = float(abs(r10[10]["F"]) / LOOP)
                out208, cross, _ = mp_ladder_shift(txt, 208,
                                                   LADDER_DPS,
                                                   PLANES209, BLOCKS,
                                                   DENS, CART)
                dfull = (float(abs(out208[cross]["F"]) / LOOP)
                         if cross is not None else None)
                read10 = 3.0 * d10 ** 10
                row = {"variant": "bare", "clock": txt,
                       "q": fr.denominator, "g_key": key,
                       "def10": d10, "deficit_full": dfull,
                       "G2a_ok": dfull is not None
                                 and abs(dfull - REQ_DEF) <= 1e-9,
                       "read10": read10,
                       "read10_vs_COEF_rel":
                           abs(read10 - COEF) / COEF,
                       "G2b_ok": abs(read10 - COEF) / COEF
                                 <= DOOR_REL}
                ADMIS_ROWS.append(row)
                log("  row : def10=%.12f read10=%.9f rel=%.3e "
                    "G2b_ok=%s dfull=%s G2a_ok=%s"
                    % (d10, read10, row["read10_vs_COEF_rel"],
                       row["G2b_ok"], dfull, row["G2a_ok"]))
data["admises_testees"] = n_admis_testes
data["admises_rows"] = ADMIS_ROWS

# ---------------- fabrication -----------------------------------------
ALLOWED = {"V411_planes_full_two_contact_tribunal",
           "V392_two_contact_exact_ladder",
           "V439_ordered_stage_class_root_scan",
           "V440_author_presentation_battery",
           "V443_tension_ratio_clock_scan",
           "V445_treillis_coxeter_clock_scan",
           "V442_upper_window_root_scan"}
chk("T0-fabrication: artefacts LUS = %s - sous-ensemble des "
    "licites du booking {V411, V392, V439, V440, V443, V445, V442} "
    "(+ machinerie V209 par importlib, code pas artefact) ; RIEN "
    "D'AUTRE ; batterie NON touchee (ni .py, ni freeze.json, ni "
    "presentation.json - aucune soumission ici)"
    % sorted(set(LOADED)),
    set(LOADED) <= ALLOWED)

# ---------------- verdicts reserves (chaines exactes) -----------------
porte = any(r["G2a_ok"] or r["G2b_ok"] for r in ADMIS_ROWS)
plaf = " brackets plafonnes (cas partiel booke)" if n_refine_skips \
    else ""
guard_red = [c["name"] for c in checks if not c["ok"]]
if guard_red:
    final = "MACHINERY-BROKEN"
elif porte:
    final = ("PORTE-G2-ADMISSIBLE"
             " - >= 1 horloge admise (pi-rationnelle, q <= %d, "
             "non scannee) dans un bracket avec G2a_ok ou G2b_ok "
             "rendu a l'evaluation ladder : la porte est "
             "atteignable par une horloge NOMMEE ; aucune "
             "soumission faite ici (ordre auteur separe)" % Q_CAP)
else:
    final = ("PORTE-G2-FERMEE-PAR-DONNEE - aucune horloge admise "
             "dans aucun bracket ; porte G2 fermee par donnee sur "
             "TOUT le domaine de grammaire admis (q <= %d) de "
             "l'intervalle consigne ; abscisses des brackets a "
             "1e-12 consignees : la valeur d'horloge qui ouvrirait "
             "la porte existe mais n'est pas admise - donc reglee "
             "par inversion, non structurelle ; « la porte 1e-9 "
             "est triviale a atteindre pour n'importe quelle "
             "cible, ce qui EST la preuve de non-valeur probante »"
             " (phrase du pli V444 reprise)%s" % (Q_CAP, plaf))
data["G3_G4"] = "NOT-EVALUEES (aucun bloc band soumis) - une " \
                "ligne, pas une experience"
data["duree_s"] = time.time() - T0_CLOCK
if SMOKE:
    log("SMOKE : verdict %s NON porte ; gardes consignees"
        % final[:40])
    dump("SMOKE-COMPLETE (verdicts non rendus) : %d checks, %d "
         "rouges : %s" % (len(checks), len(guard_red),
                          guard_red or "aucune"),
         not guard_red)
else:
    dump(final, final.startswith("PORTE-G2-FERMEE-PAR-DONNEE")
         or final.startswith("PORTE-G2-ADMISSIBLE"))
    log("cible=FRONT-G2 : %s ; %d admise(s) testee(s) ; %d "
        "bracket(s) raffine(s) ; duree %.0f s"
        % (final[:60], n_admis_testes, len(REFINED),
           time.time() - T0_CLOCK))
    sys.exit(0 if not guard_red else 1)
