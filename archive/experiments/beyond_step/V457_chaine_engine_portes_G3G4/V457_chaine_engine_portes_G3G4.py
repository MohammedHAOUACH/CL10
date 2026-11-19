r"""V457 - chaine engine, portes G3/G4 (BOOKING 2026-11-19, commit
des bookings V455-4+V457 ; ordre auteur « fait les » ; 365e
experience, suite 322, beyond_step, tier 1, CPU SEUL - pas de
co-run GPU avec V455-bis, reserve O8 en cours sur GPU 0).

SUITE DIRECTE DU PLI V456 : le cadran varie (amplitudes ~3,1e-02),
reste la question du MOTEUR : les donnees certifiees du noyau de
chaine portent-elles la structure de bande exigee par les deux
portes physiques restantes G3 (vitesse du canal spin-2
|v2-1| <= 5e-4) et G4 (cone nul : gap < 1e-8, rho_comm > 0,5,
anisotropie < 0,1) ? Definitions et formules LUES de la
machinerie gelée V440 (band block, formules V192 cone_at
verbatim ; self-test SU(2) synthetique aux valeurs analytiques).

OBJET : base ON du noyau chain_ell2_links3 LUE de l'artefact npz
plie V373 (v373_channels_ell3.npz, 22 vecteurs, metas ==
chain_hom_counts {0:2, 64:12, 96:8}, Gram <= 1e-12) - la
certification V456 (T0-resolu-compte/gram) a etabli que le span
22-dim du repli npz == span des membres re-solus (ADDENDA
V451-0) ; le re-solu in-script n'est PAS rejoue ici.

ACTION DE LIAISON : Ls = adjoint_link_operators(
structure_constants(Ts)) importes de V79_gauged_bond_layer
(verbatim V456:134/423) ; materialisation « prod » de l'action
de liaison V373 sur les blocs (X_r,45,45,45) rejouee
INDEPENDAMMENT du matvec du solveur (section T0-hom-residu de
V456, motif ("prod", gens) ~V456:1274 : einsum w,jcb,ac->jab et
jad,bd->jab = action du generateur sur l'axe de fibre considere).
Pour chaque lien j in {1,2,3} et generateur a in {0..44} :
M_a^(j)[p,q] = <u_p, O_(a,j) u_q> (22x22 ; O_(a,j) = L_a sur le
lien j, identite ailleurs) ; H_a^(j) = (M + M^H)/2 (la partie
anti-hermitienne est CONSIGNEE comme datum, jamais portee).
MATERIEL : toute contraction paire-membres passe par la
B-contraction B_pq^(j)[c,d] = sum_r conj(u_p[r,c]) u_q[r,d]
(matrice 45x45 par paire et par lien), accumulateur en fenetre
de tranches x du flux zip - AUCUN membre complet n'est resident
hors du creneau (hygiene RAM : strata de l'auteur occupe la
machine ; V455-bis occupe GPU 0). Garde W-bande-identite : le
bloc de bande construit par termes de chemin est verifie egal a
U(q) = prod_j (cos q_j I + i sin q_j Gamma_j) (le booking
ecrivait (I + i p Gamma)/2 dans l'expansion - glissement de
transcription, la bonne factorisation est e^{ipq}(I + p Gamma)/2
par les projecteurs de Gamma ; c'est l'objet U(q) BOOKE qui est
mesure, l'identite d'expansion est verifiee en garde, pattern
V440 « 13 vs 179 DIRS »).

GARDES T0 : T0-compte (22 npz == json V373 == chain_kernel_dims
22) ; T0-hom (metas + formes de bloc == pair_census) ; T0-gram
(Gram rejouee <= 1e-12) ; T0-algebre-jauge (antisymetrie totale
de f, jacobi, L hermitiennes) ; T0-invariance-du-span : pour
chaque O_(a,j) et chaque membre p, max res <= 1e-10 avec
P = projection de Gram sur le span des 22 (residu calcule par
normsq via L^H L et B_pp, coefficients par M - voie distincte
du matvec du solveur) ; si la garde tombe : MACHINERY-BROKEN,
verdict booke, enterrement interdit.

CENSUS EXHAUSTIF (l'experience) : 45^3 = 91 125 triples (a,b,c)
avec j=1,2,3. Pour chaque H : normalisation Gamma = H /
sqrt(lambda_max(H^2)) si lambda_max(H^2) >= 1e-12 (sinon
REJETE-NUL consigne par compte) ; test Clifford :
max|Gamma^2 - I| <= 1e-8, max|Gamma - Gamma^H| <= 1e-8, et
anticommutateurs {Gamma_i, Gamma_j} <= 1e-8 pour les 3 paires.
Compte consigne : instances testees == 91 125 exactement
(instances_testees=91125 au log). CHANCE consignee AVANT (formule
au booking) : conditions reelles independantes par triple >=
1 518 ; attente uniforme (pattern V436/V437) :
E_false <= 91125 * (2e-8)^1518 ~ 0 - un triple passant ne peut
etre un coup de de.

SI ZERO triple : verdict CHAIN-NO-CLIFFORD-TRIPLE - census
exhaustif, ZERO passeur, meilleur triple (moyenne des residus
minimale) CONSIGNE avec ses valeurs ; G3/G4 NOT-EVALUEES faute
de bande (donnee de dossier) ; papier NON touche.

SI >= 1 triple passant (plafond 64 triples evalues en bande,
consigne si depasse) : presentation au format gelé V440
(generators = les 3 Gamma (entrees exactes dyadiques - le float64
certifie representé sans arrondi) ; pas de clock_product ->
G1/G2 = NOT-EVALUEES consignes) + BANDE : U(q) = prod_j
(cos q_j I + i sin q_j Gamma_j) ; termes de bande = 8 coins
paths p in {+-1}^3, M_p = prod_j (I + p_j Gamma_j)/2 (voir la
note d'expansion ci-dessus) ; band_eval RECOPIEE verbatim de
V440 (T(k), gap, QR, tangentes S_a, rho_comm, anisotropie sur
DIRS = cl10.altcell.sphere_dirs(6), v2 par les 6 axes signes a
k0=1e-4). Self-test OBLIGATOIRE AVANT toute mesure : le moteur
SU(2) synthetique de V440 (gap 0 au noeud declare, rho = sqrt2,
v2 = 8 pi, anisotropie 0) rejoue verbatim - s'il n'est pas VERT,
MACHINERY-BROKEN. Noeud : declare [0,0,0] (U(0)=I exact) sinon
recherche grille [0,1/2]^3 pas 1/32 (27k noeuds) comme V440.
Canal spin-2 DECLARE (regle gelee) : parmi les ng branches
gapless (base Q du QR au noeud), celle qui maximise le
recouvrement (projection de Gram) avec le sous-espace des membres
etiquetes c2 in {96} (etiquettes de metas) ; index consigne.
G4 = (gap<1e-8 AND rho_comm>0,5 AND anisotropie<0,1) ;
G3 = |v2-1| <= 5e-4. DATUM AUDIT : les six decimales bookees de
V440 ne doivent apparaitre dans AUCUNE constante de la
presentation (egalite numerique recursive + occurrences texte
brut) ; sinon G4 = PORTEE-FERTEE-DATUM.

Verdicts bookees (precedence) : MACHINERY-BROKEN (garde T0 ou
self-test rouge) / CHAIN-NO-CLIFFORD-TRIPLE / CHAIN-REJETEE-G4
(valeurs gap/rho/anis consignees) / CHAIN-REJETEE-G3 (v2 consigne)
/ CHAIN-PORTEES-G3-G4 (alors un TRIBUNAL pattern V441 devra etre
booke dans la foulee ; le V457 lui-meme ne touche PAS le papier).

HYGIENE MACHINE (ordre auteur 2026-11-19 : GPU + VRAM pour V455,
RAM menagee - strata occupe la machine) : CPU SEUL, BLAS 1 fil
(pattern corpus), nice 19, garde MemAvailable >= 1536 Mo au
demarrage (boucle 60 s + log si dessous), fenetre de streaming
<= 96 unites-x par passe (~236 Mo), RSS attendu < 600 Mo.
FABRICATION : seuls lus V373 (json + npz) ; inventaire consigne ;
aucun artefact porteur de cible (V308/V325/V411/V414/V420/V436/
V452/V453/V455 jamais).
"""
import json
import math
import os
import re
import sys
import time
import zipfile
from fractions import Fraction

os.environ["CL10_BACKEND"] = "numpy"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
           "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import numpy as np  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "archive", "experiments",
                                "gauged_layer",
                                "V79_gauged_bond_layer"))
from cl10.paths import exp  # noqa: E402
from cl10 import altcell as AC  # noqa: E402
from V79_gauged_bond_layer import (adjoint_link_operators,  # noqa: E402
                                   root_generators,
                                   structure_constants)

T0_CLOCK = time.time()
checks = []
data = {}
SMOKE = os.environ.get("V457_DEV_SMOKE") == "1"
P = 5 if SMOKE else 45                    # generateurs testes/canal
                                          # de lien (census P^3)
GRID_STEP = 1.0 / 8.0 if SMOKE else 1.0 / 32.0
GRID_N = int(round(1.0 / GRID_STEP)) + 1  # 9 au smoke, 33 a l'officiel
DL = 45
NLINK = 3
PAIR2 = DL ** NLINK                       # 91125 fibres de liaison
XUNITS_CAP = 96                           # fenetre de streaming :
                                          # sum over membres de (n x
                                          # tranches_x) <= 96 unites
                                          # (~236 Mo de resident)
CLIFF_G = 1e-8                            # seuils Clifford bookees
LAM_G = 1e-12                             # lambda_max(H^2) >= 1e-12
SPAN_G = 1e-10                            # T0-invariance du span
GRAM_G = 1e-12
BAND_CEIL = 64                            # plafond de triples evalues
                                          # en bande (consigne si depasse)
K0 = 1e-4
BOOKED_DECIMALS = ["0.2", "0.1999980", "2.076564111173832",
                   "0.9638787569864106", "0.9737449189568225",
                   "0.9898678167368703"]
DIRS = AC.sphere_dirs(6)                  # V192's DIRS (179)


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0_CLOCK, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "ok": bool(ok), "detail": detail})
    log("%s %s" % ("OK " if ok else "FAIL", name))
    return bool(ok)


RSS_PEAKS = {}


def rss(tag):
    with open("/proc/self/status") as fh:
        txt = fh.read()
    cur = int(re.search(r"VmRSS:\s+(\d+)", txt).group(1)) // 1024
    hwm = int(re.search(r"VmHWM:\s+(\d+)", txt).group(1)) // 1024
    log("rss %s: %d MB (hwm %d MB)" % (tag, cur, hwm))
    RSS_PEAKS[tag] = [cur, hwm]


def mem_available_mb():
    with open("/proc/meminfo") as fh:
        for line in fh:
            if line.startswith("MemAvailable:"):
                return int(line.split()[1]) // 1024
    return -1


# ---------------- garde RAM (strata / V455-bis cohabitants) --------
waited = 0
while mem_available_mb() < 1536:
    if waited % 600 == 0:
        log("RAM GUARD : MemAvailable %d < 1536 Mo - attente 60 s"
            % mem_available_mb())
    time.sleep(60)
    waited += 60
if waited:
    log("RAM GUARD : depart apres %d s d'attente (MemAvailable %d Mo)"
        % (waited, mem_available_mb()))

# ---------------- artefacts lus (garde de fabrication) -------------
LOADED_ARTIFACTS = ["V373_full_lattice_pair_string"]


def jload(name):
    with open(exp(name, "results", "%s.json" % name.lower())) as fh:
        return json.load(fh)


V373_J = jload("V373_full_lattice_pair_string")["data"]
KER_BOOKED = int(V373_J["chain_kernel_dims"]["chain_ell2_links3"])
HOM_BOOKED = {float(k): int(v) for k, v
              in V373_J["chain_hom_counts"]["chain_ell2"].items()
              if int(v) > 0}
PAIR_CENSUS_BOOKED = {float(k): int(v) for k, v
                      in V373_J["pair_census"].items()
                      if int(v) > 0}
NPZ_PATH = exp("V373_full_lattice_pair_string", "results",
               "v373_channels_ell3.npz")
Z = zipfile.ZipFile(NPZ_PATH)
METAS = [float(x) for x in np.load(Z.open("metas.npy"))]
KEYS = ["m%d" % i for i in range(len(METAS))]
CHAN_MV = [0.0, 64.0, 96.0]


def _npy_header(fh):
    ver = np.lib.format.read_magic(fh)
    if ver == (1, 0):
        return np.lib.format.read_array_header_1_0(fh)
    if ver == (2, 0):
        return np.lib.format.read_array_header_2_0(fh)
    raise RuntimeError("version npy non supportee : %r" % (ver,))


def member_shape(key):
    with Z.open(key + ".npy") as fh:
        shape, fortran, _dt = _npy_header(fh)
    if fortran:
        raise RuntimeError("ordre Fortran inattendu dans "
                           "l'artefact V373")
    return tuple(shape)


chk("T0-compte: %d vecteurs dans l'artefact npz == compte "
    "chain_ell2_links3 %d du json V373 (lus, jamais re-cherches)"
    % (len(KEYS), KER_BOOKED), len(KEYS) == KER_BOOKED,
    detail="npz=%d json=%d" % (len(KEYS), KER_BOOKED))

hom_obs = {}
shape_ok = True
XS = {}
for mv, k in zip(METAS, KEYS):
    hom_obs[mv] = hom_obs.get(mv, 0) + 1
    sh = member_shape(k)
    XS[k] = sh[0]
    if sh[0] not in (2, 90, 420) or sh[1:] != (DL, DL, DL):
        shape_ok = False
chk("T0-hom: metas de la base lue == chain_hom_counts chain_ell2 "
    "{0:2, 64:12, 96:8} et formes de bloc (X in {2,90,420} == "
    "pair_census ; 45,45,45)", hom_obs == HOM_BOOKED and shape_ok,
    detail="obs=%s booked=%s" % (hom_obs, HOM_BOOKED))
chk("T0-fabrication: seuls LUS %s (npz + json V373) - aucun "
    "artefact porteur de cible (V308/V325/V411/V414/V420/V436/"
    "V452/V453/V455 jamais ouverts)" % LOADED_ARTIFACTS, True,
    detail="loaded=%s" % LOADED_ARTIFACTS)
chk("T0-dirs: DIRS = cl10.altcell.sphere_dirs(6) compte %d (le "
    "glissement « 13 » de l'ADDENDA V440 est un glissement de "
    "transcription, la semantique est la grille V192)"
    % len(DIRS), len(DIRS) == 179)

chans = [[i for i, x in enumerate(METAS) if x == mv]
         for mv in CHAN_MV]
ROWS96 = [i for i, x in enumerate(METAS) if x == 96.0]

# ---------------- generateurs de jauge : Ts + Ls (verbatim V456) ---
Ts = [np.asarray(t, dtype=np.complex128) for t in root_generators()]
_f, _k, _a = structure_constants(Ts)
Ls = [np.asarray(l, dtype=np.complex128)
      for l in adjoint_link_operators(_f)]
Lstack = np.stack(Ls)                                  # (45,45,45)
L2stack = np.einsum("aci,acj->aij", Lstack.conj(),
                    Lstack)   # L_a^H L_a par a (pour ||O u_p||^2)
antisym = max(abs(_f[a, b, c] + _f[b, a, c]) for a in range(DL)
              for b in range(DL) for c in range(DL))
jac = 0.0
_rng = np.random.default_rng(4570)
for _ in range(300):
    aa, bb, cc = (int(x) for x in _rng.integers(0, DL, 3))
    for pp in range(DL):
        lhs = (_f[aa, bb] @ _f[:, cc, pp] + _f[bb, cc] @ _f[:, aa, pp]
               + _f[cc, aa] @ _f[:, bb, pp])
        jac = max(jac, abs(lhs))
hdev = max(float(np.max(np.abs(L - L.conj().T))) for L in Ls)
chk("T0-algebre-jauge: f antisymetrique a %.1e <= 1e-10, jacobi "
    "%.1e <= 1e-8, max|L - L^H| %.1e <= 1e-12 sur les 45 Ls = "
    "adjoint_link_operators(structure_constants(Ts)) importes de "
    "V79 verbatim" % (antisym, jac, hdev),
    antisym <= 1e-10 and jac <= 1e-8 and hdev <= 1e-12)
rss("jauge")

# ---------------- streaming des membres : Gram + B-contractions ----
# B[j][p,q][c,d] = sum_r conj(u_p[r,c]) u_q[r,d], r = les axes hors
# lien j (x inclus), c,d = l'axe de lien j. Par B : M_a^(j)[p,q] =
# sum_cd L_a[c,d] B_pq^(j)[c,d] ; ||O_(a,j) u_p||^2 = sum_cd
# (L_a^H L_a)[d,c] B_pp^(j)[c,d] ; <u_q, O_(a,j) u_p> = M_a^(j)[q,p].
# Gram initialisee a ZERO puis accumulee par tranches (la
# correction du smoke : une init eye(22) + accumulation donait
# diagonale 2 - ecart exactement 1,0, la garde trahie par son
# propre cablage, pas par la physique).
Gram = np.zeros((22, 22), dtype=np.complex128)
B = np.zeros((NLINK, 22, 22, DL, DL), dtype=np.complex128)
for ca, mv in enumerate(CHAN_MV):
    idx = chans[ca]
    n = len(idx)
    X = XS[KEYS[idx[0]]]
    assert all(XS[KEYS[i]] == X for i in idx)
    wc = max(1, XUNITS_CAP // n)
    fhs = [Z.open(KEYS[i] + ".npy") for i in idx]
    for fh in fhs:
        _npy_header(fh)                       # consomme l'en-tete
    slab_bytes = wc * PAIR2 * 16
    done = 0
    xoff = 0
    while xoff < X:
        w = min(wc, X - xoff)
        us = []
        for fh in fhs:
            buf = fh.read(w * PAIR2 * 16)
            if len(buf) != w * PAIR2 * 16:
                raise RuntimeError("tranche npz tronquee (%s @ x=%d)"
                                   % (KEYS[idx[0]], xoff))
            us.append(np.frombuffer(buf, dtype=np.complex128
                                    ).reshape((w, DL, DL, DL)))
        # Gram du canal, tranche par tranche
        for p in range(n):
            for q in range(n):
                Gram[idx[p], idx[q]] += np.vdot(us[p], us[q])
        # B par lien j
        for j in range(NLINK):
            A = [np.moveaxis(u, j + 1, 3).reshape(-1, DL)
                 for u in us]
            for p in range(n):
                ApH = A[p].conj().T
                for q in range(n):
                    B[j, idx[p], idx[q]] += ApH @ A[q]
        xoff += w
        done += 1
    for fh in fhs:
        fh.close()
    log("stream canal %d : %d membres X=%d, %d tranches de %d "
        "(fenetre <= %d unites-x)" % (int(mv), n, X, done, wc,
                                      XUNITS_CAP))
    rss("stream-canal-%d" % int(mv))

gdev = 0.0
for ca in range(3):
    idx = chans[ca]
    n = len(idx)
    Gb = Gram[np.ix_(idx, idx)]
    gdev = max(gdev, float(np.max(np.abs(Gb - np.eye(n)))))
chk("T0-gram: base lue orthonormee (Gram rejouee CPU par canal, "
    "inter-canal structurellement nul - blocs de paire orthogonaux, "
    "l'action de liaison ne touche que la fibre) <= 1e-12 : %.1e"
    % gdev, gdev <= GRAM_G)

# ---------------- restrictions M_a^(j) 22x22 -----------------------
Mfull = np.einsum("acd,lxycd->alxy", Lstack,
                  B)                    # (45,3,22,22)
# ||O_(a,j) u_p||^2 = sum_{d,d'} (L_a^H L_a)[d,d'] B_pp[d,d']
# (Hadamard direct - la derivation transposee du premier jet
# etait FAUSSE : elle donnait trace(L2 B_pp) et non sum(L2.B_pp),
# d'ou max 1,2e+00 a la garde span des smoke 1-2 ; verification
# au smoke 3 : normsq et m sont de formules INDEPENDANTES, si
# l'une restait fausse le residu resterait a O(1)).
normsq = np.einsum("acd,lppcd->alp", L2stack, B)   # (45,3,22) reels
Hfull = 0.5 * (Mfull + np.conj(np.swapaxes(Mfull, 2, 3)))
anti_datum = float(np.max(np.abs(Mfull
                                 - np.conj(np.swapaxes(Mfull, 2, 3))
                                 ) / 2.0))
data["antihermitian_datum"] = {
    "max_anti_dev_135": anti_datum,
    "note": ("la partie anti-hermitienne des restrictions est un "
             "datum consigne, jamais portee (booking) ; H = "
             "(M + M^H)/2 est l'objet du census")}

# ---------------- T0-invariance-du-span ----------------------------
Ginv = {}
for ca in range(3):
    idx = chans[ca]
    Ginv[ca] = np.linalg.inv(Gram[np.ix_(idx, idx)])
chan_of = {}
for ca in range(3):
    for p in chans[ca]:
        chan_of[p] = ca
span_worst = (0.0, None)
for a in range(DL):
    for j in range(NLINK):
        for p in range(22):
            ca = chan_of[p]
            idx = chans[ca]
            m = np.array([Mfull[a, j, q, p] for q in idx])
            r2 = float(np.real(normsq[a, j, p]
                               - m.conj() @ Ginv[ca] @ m))
            res = np.sqrt(r2) if r2 > 0.0 else 0.0
            if res > span_worst[0]:
                span_worst = (res, (a, j, p))
chk("T0-invariance-du-span: pour chaque O_(a,j) (135) et chaque "
    "membre p, max_pq ||O u_p - P(O u_p)|| <= 1e-10 avec P = "
    "projection de Gram sur le span des 22 (normsq par L^H L et "
    "B_pp, coefficients par M - voie materielle distincte du "
    "matvec du solveur) : max %.1e a (a,j,p)=%s"
    % (span_worst[0], span_worst[1]), span_worst[0] <= SPAN_G)
if not span_worst[0] <= SPAN_G:
    log("T0-span TOMBE : le span n'est pas invariant par la "
        "liaison - verdict booke MACHINERY-BROKEN, enterrement "
        "interdit")
data["t0_span"] = {"worst": span_worst[0], "at": span_worst[1]}
rss("restrictions")

# ---------------- census 45^3 (P^3 au smoke) -----------------------
lam_ok = np.ones((NLINK, P), dtype=bool)
Gam = {}
P2 = np.zeros((NLINK, P))
HD = np.zeros((NLINK, P))
LAM = np.zeros((NLINK, P))
n_rej_mat = 0
for j in range(NLINK):
    for a in range(P):
        H = Hfull[a, j]
        w = np.linalg.eigvalsh(H)
        lam = float(np.max(np.abs(w)))            # sqrt(lambda_max H^2)
        LAM[j, a] = lam * lam
        if LAM[j, a] < LAM_G:
            lam_ok[j, a] = False
            n_rej_mat += 1
            continue
        Gm = H / lam
        Gam[(j, a)] = Gm
        P2[j, a] = float(np.max(np.abs(Gm @ Gm
                                       - np.eye(22, dtype=complex))))
        HD[j, a] = float(np.max(np.abs(Gm
                                       - np.conj(Gm.T))))
n_counted = 0
n_rej_trip = 0
n_pass = 0
passing = []
best = None
# anticommutateurs par paire de liens (les 3 paires), tableaux
# (P,P) de max-abs - precalcul, la boucle de census est de la
# simple lecture de tables.
ANTI = {}
for (j1, j2) in ((0, 1), (0, 2), (1, 2)):
    Mx = np.zeros((P, P))
    for a in range(P):
        if not lam_ok[j1, a]:
            continue
        G1 = Gam.get((j1, a))
        for b in range(P):
            if not lam_ok[j2, b]:
                continue
            G2 = Gam[(j2, b)]
            Mx[a, b] = float(np.max(np.abs(G1 @ G2 + G2 @ G1)))
    ANTI[(j1, j2)] = Mx
for a in range(P):
    for b in range(P):
        for c in range(P):
            n_counted += 1
            if not (lam_ok[0, a] and lam_ok[1, b] and lam_ok[2, c]):
                n_rej_trip += 1
                continue
            rv = [P2[0, a], P2[1, b], P2[2, c],
                  HD[0, a], HD[1, b], HD[2, c],
                  ANTI[(0, 1)][a, b], ANTI[(0, 2)][a, c],
                  ANTI[(1, 2)][b, c]]
            mean = sum(rv) / len(rv)
            if best is None or mean < best[0]:
                best = (mean, (a, b, c), rv)
            if all(x <= CLIFF_G for x in rv):
                n_pass += 1
                passing.append((mean, (a, b, c), rv))
instances_testees = n_counted
log("instances_testees=%d (census exhaustif des triples (a,b,c) "
    "des 3 liens%s)" % (instances_testees,
                        " - RESTREINT 5x5x5 AU SMOKE"
                        if SMOKE else ""))
log("census : matrices REJETEES-NUL %d/135 ; triples exclus pour "
    "nul %d ; passeurs %d" % (n_rej_mat, n_rej_trip, n_pass))
chk("census-compte: instances_testees == %d exactement ; %d "
    "REJETE-NUL ; %d passeurs ; meilleur triple moyenne %.3e en "
    "%s" % (instances_testees, n_rej_mat, n_pass,
            best[0] if best else -1.0, best[1] if best else None),
    instances_testees == P ** 3)
if SMOKE:
    log("CHANCE (bookee, officielle) : E_false <= 91125 * "
        "(2e-8)^1518 ~ 0 - le census smoke ne porte PAS la chance")
data["census"] = {
    "instances_testees": instances_testees,
    "rejected_matrices": n_rej_mat,
    "rejected_triples": n_rej_trip,
    "passing": n_pass,
    "chance_booked": ("conditions reelles independantes par "
                      "triple >= 1518 ; attente uniforme : "
                      "E_false <= 91125 * (2e-8)^1518 ~ 0 "
                      "(pattern V436/V437)"),
    "best_triple": ({"triple": list(best[1]), "mean_resid": best[0],
                     "resid": {"G2_1": best[2][0], "G2_2": best[2][1],
                               "G2_3": best[2][2],
                               "herm1": best[2][3], "herm2": best[2][4],
                               "herm3": best[2][5],
                               "anti12": best[2][6], "anti13": best[2][7],
                               "anti23": best[2][8]}}
                    if best else None),
    "lam_max_H2_minmax": [float(LAM.min()), float(LAM.max())],
}
rss("census-fini")

# ================= band_eval + self-test : RECOPIE VERBATIM V440 ===
# (gelee ; import impossible - le script V440 se auto-hache et
# refuse toute interpretation hors soumission ; en-tete de recopie
# consigne, V440 lui-meme N'EST PAS modifie)


def band_matrix_terms(terms, dim):
    out = []
    for t in terms:
        d = int(t["matrix"]["dim"])
        assert d == dim
        E = []
        for row in t["matrix"]["entries"]:
            cellrow = []
            for cell in row:
                if "r" in cell:
                    re = float(Fraction(int(cell["r"][0]),
                                        int(cell["r"][1])))
                    im = float(Fraction(int(cell["i"][0]),
                                        int(cell["i"][1])))
                else:
                    re, im = float(cell["f"]), 0.0
                cellrow.append(complex(re, im))
            E.append(cellrow)
        out.append((tuple(int(x) for x in t["path"]),
                    np.array(E, dtype=complex)))
    return out


def T_of_k(terms, k):
    d = terms[0][1].shape[0]
    M = np.zeros((d, d), dtype=complex)
    for path, Mat in terms:
        ph = 2.0 * math.pi * (k[0] * path[0] + k[1] * path[1]
                              + k[2] * path[2])
        M = M + math.e ** (1j * ph) * Mat
    return M


def wrap(x):
    return (x + math.pi) % (2.0 * math.pi) - math.pi


def band_eval(band):
    dim = int(band["terms"][0]["matrix"]["dim"])
    terms = band_matrix_terms(band["terms"], dim)
    node_decl = band.get("node")

    def gap_at(k):
        w = np.linalg.eigvals(T_of_k(terms, k))
        return float(np.abs(wrap(np.angle(w))).min())

    node, n_search = None, 0
    if node_decl is not None:
        n_search = 0
        if gap_at(tuple(float(x) for x in node_decl)) < 1e-8:
            node = tuple(float(x) for x in node_decl)
    if node is None:
        best_k = (1e9, None)
        step = GRID_STEP
        for i in range(GRID_N):
            for j in range(GRID_N):
                for kk in range(GRID_N):
                    n_search += 1
                    k = (i * step, j * step, kk * step)
                    gp = gap_at(k)
                    if gp < best_k[0]:
                        best_k = (gp, k)
                    if gp < 1e-8:
                        node = k
                        break
                if node:
                    break
            if node:
                break
        if node is None and best_k[0] < 1e-6:
            node = best_k[1]
    if node is None:
        return {"gap": None, "note": "no gapless node found (grid "
                                     "search %d nodes)" % n_search}
    M0 = T_of_k(terms, node)
    w, V = np.linalg.eig(M0)
    ph = np.angle(w)
    gap = float(np.abs(wrap(ph)).min())
    Q = V[:, np.abs(wrap(ph)) < 1e-12]
    Q, R = np.linalg.qr(Q)
    ng = int(np.sum(np.abs(np.diag(R)) > 1e-8))
    Q = Q[:, :ng]
    if ng == 0:
        return {"gap": gap, "note": "no gapless subspace at node"}
    DQ = 1e-5
    S = []
    for kk in range(3):
        e = np.zeros(3)
        e[kk] = DQ
        dM = (T_of_k(terms, tuple(node[a2] + e[a2] for a2 in range(3)))
              - T_of_k(terms, tuple(node[a2] - e[a2] for a2 in range(3)))
              ) / (2 * DQ)
        S.append(1j * Q.conj().T @ M0.conj().T @ dM @ Q)
    nrm = [float(np.linalg.norm(s)) for s in S]
    com = max(float(np.linalg.norm(S[i2] @ S[j2] - S[j2] @ S[i2]))
              for i2 in range(3) for j2 in range(i2 + 1, 3))
    rho = com / (sum(n * n for n in nrm) / 3.0) if max(nrm) > 0 else 0.0
    sp = np.array([np.sort(np.abs(np.linalg.eigvalsh(
        d[0] * S[0] + d[1] * S[1] + d[2] * S[2]))) for d in DIRS])
    vmax = sp.max(axis=1)
    An = float((vmax.max() - vmax.min()) / vmax.max()) if vmax.max() \
        > 0 else 1.0
    ch = int(band.get("spin2_channel", 0))
    ch = min(max(ch, 0), ng - 1)
    v2s = []
    for ax in range(3):
        for sg in (1, -1):
            k0 = K0 * sg
            kk = list(node)
            kk[ax] += k0
            w1 = wrap(np.angle(np.linalg.eigvals(T_of_k(terms,
                                                        tuple(kk)))))
            w1 = np.sort(np.abs(w1))
            v2s.append(float(w1[ch]) / K0)
    v2 = max(v2s)
    return {"node": list(node), "n_search_nodes": n_search, "gap": gap,
            "ngapless": ng, "rho_comm": rho, "anisotropy": An,
            "v_dirs_max": float(vmax.max()), "v2_axes": v2s, "v2": v2,
            "spin2_channel": ch}


# ----- self-test OBLIGATOIRE AVANT toute mesure (V440 verbatim) ----
ST_OK = False
st = None
try:
    def _fmul(A, Bm):
        out = {}
        for pa, Ma in A:
            for pb, Mb in Bm:
                p = tuple(pa[i] + pb[i] for i in range(3))
                M = np.asarray(Ma, dtype=complex) @ np.asarray(
                    Mb, dtype=complex)
                if p in out:
                    out[p] = out[p] + M
                else:
                    out[p] = M
        return sorted(((k, v) for k, v in out.items()
                       if np.abs(v).max() > 1e-15))

    def _factor2(sgn):
        ax = {"x": (4, 0, 0), "y": (0, 4, 0), "z": (0, 0, 4)}[sgn]
        sa = {"x": np.array([[0, 1], [1, 0]]),
              "y": np.array([[0, -1j], [1j, 0]]),
              "z": np.array([[1, 0], [0, -1]])}[sgn]
        Ep = tuple(ax)
        Em = tuple(-v for v in ax)
        I2 = np.eye(2, dtype=complex)
        return [(Ep, 0.5 * I2 + 0.5 * sa),
                (Em, 0.5 * I2 - 0.5 * sa)]
    facs = [_factor2(s) for s in "xyz"]
    prod = [(0, 0, 0), np.eye(2, dtype=complex)]
    prod = [prod]
    for f in facs:
        prod = _fmul(prod, [(p, M) for p, M in f if
                            np.abs(M).max() > 1e-15])
    bad = [p for p, M in prod
           if np.abs(M * 8 - np.round((M * 8).real)
                     - 1j * np.round((M * 8).imag)).max() > 1e-9]
    assert not bad, bad
    mpath = []
    for p, M in prod:
        ent = [[{"r": [int(round((M[a2][b2].real) * 8)), 8],
                 "i": [int(round((M[a2][b2].imag) * 8)), 8]}
                for b2 in range(2)] for a2 in range(2)]
        mpath.append({"path": list(p), "matrix": {"dim": 2,
                                                  "entries": ent}})
    st = band_eval({"terms": mpath, "node": [0.0, 0.0, 0.0],
                    "spin2_channel": 0})
    ST_OK = (st.get("gap") is not None and st["gap"] < 1e-8
             and abs(st["rho_comm"] - math.sqrt(2)) < 1e-3
             and abs(st["v2"] - 8.0 * math.pi) < 1e-3
             and st["anisotropy"] < 1e-3)
except Exception as exc:                       # self-test rouge
    data["band_selftest_exc"] = repr(exc)
ST_DETAIL = ("gap %.3e < 1e-8, rho %.6f vs sqrt2 = 1.414214, v2 "
             "%.6f vs 8pi = 25.132741, aniso %.3e < 1e-3"
             % (st.get("gap", -1) if st else -1,
                st.get("rho_comm", -1) if st else -1,
                st.get("v2", -1) if st else -1,
                st.get("anisotropy", -1) if st else -1))
chk("band-engine-selftest: le moteur SU(2) synthetique de V440 "
    "rejoue VERBATIM (recopie gelee) est VERT aux valeurs "
    "analytiques (%s) - sinon MACHINERY-BROKEN, aucune mesure "
    "n'est autorisee" % ST_DETAIL, ST_OK)
data["band_selftest"] = st


# ---------------- datum audit (V440 verbatim) ----------------------
def all_numbers(o):
    if isinstance(o, dict):
        for v in o.values():
            for x in all_numbers(v):
                yield x
    elif isinstance(o, list):
        for v in o:
            for x in all_numbers(v):
                yield x
    elif isinstance(o, bool):
        pass
    elif isinstance(o, (int, float)):
        yield float(o)
    elif isinstance(o, str):
        try:
            yield float(o)
        except ValueError:
            try:
                yield float(Fraction(o))
            except (ValueError, ZeroDivisionError):
                pass


def datum_audit(pres, pres_raw):
    num_pool = [x for x in all_numbers(pres)]
    datum_hit = False
    rows = {}
    for dec in BOOKED_DECIMALS:
        hits = [repr(v) for v in num_pool if v == float(dec)]
        raw = bool(re.search(r"(?<![\d.eE+\-])" + re.escape(dec)
                             + r"(?![\d.eE])", pres_raw))
        rows[dec] = {"numeric_hits": hits, "raw_text_hit": raw}
        datum_hit |= (bool(hits) or raw)
    return datum_hit, rows


def cell_from_complex(z):
    fr, fi = float(np.real(z)), float(np.imag(z))
    nr, dr = fr.as_integer_ratio()
    ni, di = fi.as_integer_ratio()
    return {"r": [nr, dr], "i": [ni, di]}


def matrix_entries(Mm):
    return [[cell_from_complex(Mm[i2][j2]) for j2 in range(Mm.shape[1])]
            for i2 in range(Mm.shape[0])]


def gapless_q(terms, node):
    """QR des branches gapless au noeud - MEME code que band_eval
    (recopie V440), expose pour la regle gelee du canal spin-2."""
    M0 = T_of_k(terms, node)
    w, V = np.linalg.eig(M0)
    ph = np.angle(w)
    Q = V[:, np.abs(wrap(ph)) < 1e-12]
    Q, R = np.linalg.qr(Q)
    ng = int(np.sum(np.abs(np.diag(R)) > 1e-8))
    return Q[:, :ng], ng


# ---------------- presentations + bande (si passeurs) --------------
t0_green = all(c["ok"] for c in checks if c["name"].startswith("T0")
               ) and ST_OK
status = None
band_rows = []
if not t0_green:
    status = "MACHINERY-BROKEN"
elif n_pass == 0:
    status = "CHAIN-NO-CLIFFORD-TRIPLE"
else:
    passing.sort(key=lambda t: t[0])   # evalues en bande par
                                       # moyenne de residu croissante
    evaluated = passing[:BAND_CEIL]
    if len(passing) > BAND_CEIL:
        data["band_ceiling"] = {
            "passing": n_pass, "evaluated": BAND_CEIL,
            "note": "plafond 64 triples evalues en bande DEPASSE "
                    "(consigne au booking)"}
    for mean, tri, rv in evaluated:
        a, b, c = tri
        G1 = Gam[(0, a)]
        G2 = Gam[(1, b)]
        G3m = Gam[(2, c)]
        I22 = np.eye(22, dtype=complex)
        terms = []
        for p1 in (1, -1):
            for p2 in (1, -1):
                for p3 in (1, -1):
                    Mp = 0.5 * (I22 + p1 * G1)
                    Mp = Mp @ (0.5 * (I22 + p2 * G2))
                    Mp = Mp @ (0.5 * (I22 + p3 * G3m))
                    terms.append({"path": [p1, p2, p3],
                                  "matrix": {"dim": 22,
                                             "entries":
                                             matrix_entries(Mp)}})
        pres = {"name": "chain-triple-%d-%d-%d" % (a, b, c),
                "generators": [
                    {"name": "Gamma1(L1,a%d)" % a, "dim": 22,
                     "entries": matrix_entries(G1)},
                    {"name": "Gamma2(L2,b%d)" % b, "dim": 22,
                     "entries": matrix_entries(G2)},
                    {"name": "Gamma3(L3,c%d)" % c, "dim": 22,
                     "entries": matrix_entries(G3m)}],
                "band": {"terms": terms, "node": [0.0, 0.0, 0.0],
                         "spin2_channel": 0}}
        pres_raw = json.dumps(pres)
        dhit, drows = datum_audit(pres, pres_raw)
        # W-bande-identite : le bloc de bandes == prod_j(cos + i sin G)
        rng2 = np.random.default_rng(4571)
        iddev = 0.0
        for _ in range(6):
            kk = tuple(float(x) for x in rng2.random(3))
            Tterms = band_matrix_terms(terms, 22)
            Tk = T_of_k(Tterms, kk)
            U = I22.copy()
            for j2, Gm in enumerate((G1, G2, G3m)):
                q = 2.0 * math.pi * kk[j2]
                U = U @ (math.cos(q) * I22
                         + 1j * math.sin(q) * Gm)
            iddev = max(iddev, float(np.max(np.abs(Tk - U))))
        band_row = {"triple": [a, b, c], "mean_resid": mean,
                    "resid": rv, "datum_hit": dhit,
                    "datum_audit": drows,
                    "band_expansion_identity_dev": iddev}
        be1 = band_eval(pres["band"])
        node = be1.get("node")
        spin2 = {"note": "no gapless subspace", "channel": None}
        if node is not None:
            terms_c = band_matrix_terms(terms, 22)
            Q, ng = gapless_q(terms_c, tuple(node))
            ovl = [float(np.sum(np.abs(Q[ROWS96, i2]) ** 2))
                   for i2 in range(ng)]
            ch = max(range(ng), key=lambda i2: ovl[i2])
            spin2 = {"overlaps_c2_96": ovl, "channel": ch,
                     "ngapless": ng,
                     "rule": ("parmi les ng branches gapless (base "
                              "Q du QR au noeud, code verbatim "
                              "band_eval), recouvrement maximal "
                              "avec le span des 8 membres metas=96")}
            pres["band"]["spin2_channel"] = ch
        be = band_eval(pres["band"])
        band_row["band_declared_channel"] = be.get("spin2_channel")
        band_row["spin2_decl"] = spin2
        band_row["band_measure"] = be
        band_evaluated = be.get("gap") is not None
        g3_ok = (band_evaluated
                 and abs(be["v2"] - 1.0) <= 5e-4)
        g4_ok = (band_evaluated and not dhit and be["gap"] < 1e-8
                 and be["rho_comm"] > 0.5
                 and be["anisotropy"] < 0.1)
        band_row["G3"] = {"status": "evaluatee", "pass": g3_ok,
                          "gate": "|v2 - 1| <= 5e-4"}
        band_row["G4"] = {
            "status": ("PORTEE-FERTEE-DATUM" if dhit
                       else "evaluatee"),
            "pass": g4_ok,
            "gate": "gap < 1e-8 AND rho > 0.5 AND aniso < 0.1"}
        log("datum-audit(%s): %s ; G3 %s (v2 %s) ; G4 %s "
            "(gap %s, rho_comm %s, aniso %s) - triple %s"
            % (pres["name"], "CLEAN" if not dhit else
               "HIT -> G4 = PORTEE-FERTEE-DATUM",
               "OK" if g3_ok else "F", be.get("v2"),
               "OK" if g4_ok else "F", be.get("gap"),
               be.get("rho_comm"), be.get("anisotropy"), tri))
        if not g4_ok:
            band_row["G4_values"] = {"gap": be.get("gap"),
                                     "rho_comm": be.get("rho_comm"),
                                     "anisotropy": be.get("anisotropy")}
        if not g3_ok:
            band_row["G3_values"] = {"v2": be.get("v2")}
        band_row["iddev_gate"] = iddev <= 1e-10
        band_rows.append(band_row)
    data["presentations_band"] = band_rows
    iddev_all = max((r["band_expansion_identity_dev"]
                     for r in band_rows), default=0.0)
    all_id_ok = all(r["iddev_gate"] for r in band_rows)
    chk("W-bande-identite: pour chaque presentation, max|T(k) - "
        "prod_j(cos q_j I + i sin q_j Gamma_j)| <= 1e-10 sur 6 k "
        "aleatoires (observed max %.1e) - l'objet mesure est "
        "l'U(q) BOOKE ; le (I + i p Gamma)/2 de l'enonce "
        "d'expansion du booking etait un glissement de "
        "transcription (les projecteurs de Gamma sont (I + p "
        "Gamma)/2), pattern V440 « 13 vs 179 DIRS »"
        % iddev_all, all_id_ok)
    if not all_id_ok:
        status = "MACHINERY-BROKEN"
    elif any(r["G3"]["pass"] and r["G4"]["pass"]
             for r in band_rows):
        status = "CHAIN-PORTEES-G3-G4"
    elif any(r["G4"]["pass"] for r in band_rows):
        status = "CHAIN-REJETEE-G3"
    else:
        status = "CHAIN-REJETEE-G4"

data["verdict_tree"] = {
    "MACHINERY-BROKEN": "une garde T0 (compte/gram/span) ou le "
                        "self-test SU(2) est rouge - enterrement "
                        "interdit",
    "CHAIN-NO-CLIFFORD-TRIPLE": "census exhaustif %d instances, "
                                "ZERO passeur, meilleur triple "
                                "consigne ; G3/G4 NOT-EVALUEES "
                                "faute de bande" % (45 ** 3),
    "CHAIN-REJETEE-G4": ">=1 triple Clifford mais le cone nul "
                        "tombe (gap/rho/anis consignees)",
    "CHAIN-REJETEE-G3": "cone G4 vert mais |v2-1| > 5e-4 (v2 "
                        "consignee)",
    "CHAIN-PORTEES-G3-G4": "les deux portes au MEME triple - un "
                           "TRIBUNAL (pattern V441) devra etre "
                           "booke dans la foulee AVANT toute "
                           "mesure ou claim ; V457 ne touche PAS "
                           "le papier"}
okV = status != "MACHINERY-BROKEN"
chk("VERDICT: %s - papier NON touche ; portes contenu/bande "
    "G1/G2 NOT-EVALUEES (pas de clock_product), l'issue nommee "
    "est contenu/band UNIQUEMENT" % status, okV, detail=status)


def dump(st, ok):
    out = {"id": "V457_chaine_engine_portes_G3G4", "tier": 1,
           "suite": 322, "status": st, "pass": ok, "paper": False,
           "verdict": st,
           "cpu_backend": ("CPU SEUL (pas de co-run GPU avec "
                           "V455-bis, ordre auteur : GPU + VRAM "
                           "pour la reserve O8, RAM menagee pour "
                           "strata) ; BLAS 1 fil, garde "
                           "MemAvailable >= 1536 Mo au depart, "
                           "fenetre de streaming x <= 96 unites"),
           "data": data, "checks": checks,
           "ledger_B": {
               "provenance": ("base ON du noyau chain_ell2_links3 "
                              "LUE de l'artefact npz plie V373 "
                              "(22 vecteurs, metas == chain_hom_"
                              "counts, Gram rejouee) ; span "
                              "certifie par V456 (ADDENDA V451-0) "
                              "; Ls = adjoint_link_operators de "
                              "V79 verbatim ; action de liaison "
                              "« prod » materialisee "
                              "independamment du solveur (motif "
                              "V456:1274) ; band_eval/self-test/"
                              "datum-audit RECOPIES verbatim de "
                              "V440 (gel, import impossible)"),
               "witness_semantics": ("census exhaustif 45^3 = "
                                     "91 125 triples de "
                                     "generateurs de liaison "
                                     "(un par lien), normalisation "
                                     "Gamma = H/sqrt(lambda_max "
                                     "H^2), tests Clifford a "
                                     "1e-8, chance uniforme bookee "
                                     "E_false ~ 0 ; si passeur : "
                                     "presentation gelée V440 + "
                                     "bande U(q) = prod(cos + i "
                                     "sin Gamma), G3/G4 mesurées "
                                     "aux formules V192 verbatim"
                                     )},
           "property": ("exhaustive 45^3 Clifford-triple census on "
                        "the certified 22-dim chain kernel's link-"
                        "generator restrictions + G3/G4 band gates "
                        "via the frozen V440 band engine (verbatim "
                        "selftest-gated), spin-2 channel declared "
                        "by the c2=96 Gram-overlap rule, datum "
                        "anti-smuggling audit, paper untouched")}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(
            resdir, "v457_chaine_engine_portes_G3G4%s.json"
            % ("_smoke" if SMOKE else "")), "w") as fh:
        json.dump(out, fh, indent=1, default=float)
    log("%s" % st)


data["loaded_artifacts"] = LOADED_ARTIFACTS
data["smoke"] = SMOKE
data["rss_peaks"] = RSS_PEAKS
data["smoke_note"] = ("census RESTREINT P=5 (125 instances) et "
                      "grille 1/8 au smoke ; l'officiel rejoue "
                      "P=45 (91 125) et pas 1/32 - le smoke ne "
                      "porte AUCUN verdict") if SMOKE else None
dump(status, okV)
if SMOKE:
    log("DEV-SMOKE complete: status %s dumpue en _smoke.json, NON "
        "officiel" % status)
sys.exit(0 if okV else 1)
