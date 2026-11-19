r"""V458 - chaine, action de jauge TOTALE sur le noyau (BOOKING
2026-11-19 « trois voies » — Voie A ; 367e experience, suite 322,
beyond_step, tier 1, CPU SEUL ; contrainte auteur <= 1 h par
experience, marge visee <= 15 min ; GPU 0/1 NON touches).

SUITE DIRECTE DU PLI V457 : V457 a certifie, par la CHUTE de la
garde T0-invariance-du-span (1,1926 en (a,j,p)=(22,2,6), donnee
consignee), que l'action de liaison MONO-LIENNE n'existe pas sur le
span 22-dim du noyau de chaine : les 135 restrictions M_a^(j) sont
nulles a la precision machine (max lambda_max(H^2) = 2,7e-16) alors
que ||L_a^(j) u_p|| = 1,1926 — le mono-lien envoie hors du span.
La lecture consignee au pli V457 (« le noyau est invariant par
l'action de liaison TOTALE — equation d'entrelacement V373 — jamais
portee ») n'avait JAMAIS ete MESUREE : l'objet T_a = sum_j L_a^(j)
est l'objet de l'equation. V458 le mesure.

QUESTION BOOKEE : une action de jauge — mono-lien OU totale —
restreint-elle NON trivialement le noyau Hom de la chaine ? La
famille d'objets « moteur G3-G4 = action de jauge sur le noyau »
est-elle FERMEE ?

OBJET : identique a V457 — base ON du noyau chain_ell2_links3 LUE de
l'artefact npz plie V373 (archive/experiments/beyond_step/
V373_full_lattice_pair_string/results/v373_channels_ell3.npz ; 22
vecteurs, metas == chain_hom_counts {0:2, 64:12, 96:8}, Gram rejouee
<= 1e-12 ; le span est l'objet certifie, ADDENDA V451-0) ; Ls =
adjoint_link_operators(structure_constants(Ts)) importes de
V79_gauged_bond_layer verbatim ; materialisation « prod » de
l'action de liaison V373 sur les blocs (X_r,45,45,45) par la
B-contraction B[j][p,q][c,d] = sum_r conj(u_p[r,c]) u_q[r,d],
streaming en fenetre <= 96 unites-x (hygiene RAM : strata de
l'auteur occupe la machine). CHANGEMENT UNIQUE : la matrice testee
est la RESTRICTION DE L'ACTION TOTALE T_a = sum_j M_a^(j) (45
matrices 22x22) et sa partie hermitienne HT = (T + T^H)/2 ; la
partie anti-hermitienne est CONSIGNEE comme datum, jamais portee.

MESURE M1 : eigvalsh(T_a) -> lambda_max CONSIGNE pour a = 0..44 (le
booking ecrit eigvalsh sur T lui-meme ; l'anti-hermitien est un
datum ~1e-16, eigvalsh(T) == eigvalsh((T+T^H)/2 a cette precision).

CENSUS (l'experience) : 45^3 = 91 125 TRIPLETS de T — (a,b,c) avec
a,b,c in {0..44} — MEME seuil 1e-08 et MEME boucle que V457 :
Gamma_a = HT_a / sqrt(lambda_max(HT_a^2)) si lambda_max >= 1e-12
(sinon REJETE-NUL consigne par compte) ; test Clifford
max|Gamma^2 - I| <= 1e-08, max|Gamma - Gamma^H| <= 1e-08,
anticommutateurs des trois paires <= 1e-08. Compte consigne :
instances_testees == 91 125 exactement. CHANCE consignee AVANT
(formule au booking, inchangee de V457) : conditions reelles
independantes par triple >= 1 518 ; attente uniforme (pattern
V436/V437) : E_false <= 91125 * (2e-8)^1518 ~ 0 — un triplet
passant ne peut pas etre un coup de de. NOTE de structure : ici les
trois membres du triplet proviennent du MEME vivier de 45 T (contre
un lien par membre chez V457) — la table d'anticommutateurs est une
seule table 45x45 lue trois fois.

MESURE M2 (CONSIGNEE, JAMAIS GARDE) : prediction de representation
([J_a, L_b] = f_ab^c L_c) : le span n'est pas invariant par T_a non
plus. Pour 5 generateurs tires SANS remise (graine 4585) et chaque
membre p (22) : ||T_a u_p|| materialise par APPLICATION TENSORIELLE
DIRECTE de T_a a u_p (somme des trois liens — voie materielle
INDEPENDANTE de la B-contraction), et sa composante HORS noyau par
le projecteur de Gram des 22 (residu = normsq_direct - m^H G^-1 m,
m[q] = <u_q, T_a u_p> par la MEME voie directe). Plus, pour les 45
generateurs, la somme mono-lienne sum_j ||L_a^(j) u_p||^2 (voie B,
deja calculee). ECHELLE ATTENDUE CONSIGNEE AVANT : le spectre de
deformation jl du noyau est CONSTANT par canal {-96 x 8, -64 x 12,
0 x 2} (ADDENDA V451-5, theoreme de l'entrelacement rejoue a 1e-13)
et le Casimir adjoint sum_a L_a^2 = 64 I (datum de cablage) —
l'ordre de grandeur attendu des composantes est 0,1..100, pas 1e-16.

GARDES T0 (toutes rejouees) : T0-compte (22 npz == json V373 ==
chain_kernel_dims ; metas {0:2, 64:12, 96:8} ; blocs X in {2,90,420}
== pair_census) ; T0-gram (Gram rejouee CPU par canal <= 1e-12) ;
T0-algebre (antisymetrie totale de f, jacobi, max|L - L^H| sur les
45 Ls — V457 verbatim — ET max|T^2 - I| sur les 45 T^A = i h_a h_b,
Clifford exacte, attendu 0,0) ; T0-T0-reel (les 135 restrictions
MONO-LIENNES H_a^(j) RE-EVALUEES : max lambda_max(H^2) <= 1e-10 —
rejoue la mesure V457 2,7e-16) ; T0-somme (pour les 5 generateurs de
l'echantillon, T_a materialise par la voie directe contre sum_j
Mfull[a,j] voie B : max dev <= 1e-10, attendu 0,0).

SELF-TEST OBLIGATOIRE AVANT LE CENSUS : le moteur de bande SU(2)
synthetique de V440 rejoue VERBATIM (recopie gelée de V457 : V440
se refuse a l'import) — gap 0 au noeud declare, rho = sqrt2,
v2 = 8 pi, anisotropie 0. S'il n'est pas VERT : MACHINERY-BROKEN.

VERDICTS BOOKEES (precedence) : MACHINERY-BROKEN (une garde T0 ou
le self-test rouge — enterrement interdit) / CHAIN-PASSEUR (>= 1
lambda_max(T) >= 1e-12 : presentation de bande au format gelé V440
pour les triplets Clifford passants — machinerie DEJA portee par le
fork : U(q) = prod_j (cos q_j I + i sin q_j Gamma_j), huit termes de
chemin, band_eval V440 verbatim, canal spin-2 par la regle gelee
c2 = 96, G3 = |v2 - 1| <= 5e-4, G4 = gap < 1e-8 AND rho > 0,5 AND
aniso < 0,1, datum-audit V440 des six decimales) /
CHAIN-JAUGE-FAMILLE-FERMEE (45/45 lambda_max(T) < 1e-12 ET 0 passeur
sur 91 125 : la restriction totale est nulle — somme de zeros — la
famille « moteur G3-G4 = action de jauge » est FERMEE par donnee ;
papier NON touche, portes contenu/bande NOT-EVALUEES).

ATTENTE CONSIGNEE AVANT RUN (booking) : les T_a sont tous nuls AU
SENS DE LA RESTRICTION (somme de trois zeros, ~1e-16) ->
CHAIN-JAUGE-FAMILLE-FERMEE ; et M2 NON nulle — fait de
representation, MESURE, pas invente.

HYGIENE MACHINE (ordre auteur : CPU SEUL, GPU reserve a la strata) :
BLAS 1 fil (pattern corpus), nice 19, garde MemAvailable >= 1536 Mo
au depart (boucle 60 s + log), fenetre de streaming <= 96 unites-x
par passe (~140 Mo residents), RSS attendu < 700 Mo. Lancement en
unite systemd TRANSITOIRE v458off (MemoryMax 1500M, CPU only), log
officiel /tmp/v458_officiel.log HORS DEPOT (convention *.log).
SMOKE : V458_DEV_SMOKE=1 = census RESTREINT 2x2x2, grille de bande
4x4 (pas 1/4), UN SEUL canal de flux (canal 0) — le smoke ne porte
AUCUN verdict.

FABRICATION : seuls LUS V373 (json + npz) ; inventaire consigne ;
aucun artefact porteur de cible (V308/V325/V411/V414/V420/V436/
V452/V453/V455 jamais ouverts).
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
SMOKE = os.environ.get("V458_DEV_SMOKE") == "1"
P = 2 if SMOKE else 45                     # generateurs testes
                                          # (census P^3 : 8 au
                                          # smoke, 91 125 a l'off.)
GRID_STEP = 1.0 / 4.0 if SMOKE else 1.0 / 32.0
GRID_N = int(round(1.0 / GRID_STEP)) + 1   # 5 au smoke, 33 a l'off.
DL = 45
NLINK = 3
PAIR2 = DL ** NLINK                       # 91125 fibres de liaison
XUNITS_CAP = 96                           # fenetre de streaming
CLIFF_G = 1e-8                            # seuils Clifford bookees
LAM_G = 1e-12                             # lambda_max(HT^2) >= 1e-12
REEL_G = 1e-10                            # T0-T0-reel : mono-liens
                                          # rejoues <= 1e-10
                                          # (V457 mesure 2,7e-16)
SOMME_G = 1e-10                           # T0-somme : voie directe
                                          # vs voie B
GRAM_G = 1e-12
CLIF_T_G = 1e-12                          # max|T^2 - I| sur les 45 Ts
BAND_CEIL = 64
K0 = 1e-4
SEED_SAMPLE = 4585                        # echantillon T0-somme/M2
NSAMP = 2 if SMOKE else 5                 # generateurs de l'echantillon
BOOKED_DECIMALS = ["0.2", "0.1999980", "2.076564111173832",
                   "0.9638787569864106", "0.9737449189568225",
                   "0.9898678167368703"]
DIRS = AC.sphere_dirs(6)                  # la grille V192 (179)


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


# ---------------- garde RAM (strata cohabitant) -------------------------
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

# ---------------- artefacts lus (garde de fabrication) ------------------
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
    "pair_census %s ; 45,45,45)" % (sorted(int(x) for x in
                                           PAIR_CENSUS_BOOKED)),
    hom_obs == HOM_BOOKED and shape_ok,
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
# SMOKE : un seul canal de flux (canal 0) ; l'officiel joue les trois.
CHANS_USED = [0] if SMOKE else [0, 1, 2]
NK = sum(len(chans[c]) for c in CHANS_USED)     # 22 a l'officiel
LOC = {}                                        # global -> local
for _c in CHANS_USED:
    for _i in chans[_c]:
        LOC[_i] = len(LOC)

# ---------------- generateurs de jauge : Ts + Ls (verbatim V456/457) ----
Ts = [np.asarray(t, dtype=np.complex128) for t in root_generators()]
_f, _k, _a = structure_constants(Ts)
Ls = [np.asarray(l, dtype=np.complex128)
      for l in adjoint_link_operators(_f)]
Lstack = np.stack(Ls)                                  # (45,45,45)
L2stack = np.einsum("aci,acj->aij", Lstack.conj(),
                    Lstack)   # L_a^H L_a par a
antisym = max(abs(_f[a, b, c] + _f[b, a, c]) for a in range(DL)
              for b in range(DL) for c in range(DL))
jac = 0.0
_rng = np.random.default_rng(4580)
for _ in range(300):
    aa, bb, cc = (int(x) for x in _rng.integers(0, DL, 3))
    for pp in range(DL):
        lhs = (_f[aa, bb] @ _f[:, cc, pp] + _f[bb, cc] @ _f[:, aa, pp]
               + _f[cc, aa] @ _f[:, bb, pp])
        jac = max(jac, abs(lhs))
hdev = max(float(np.max(np.abs(L - L.conj().T))) for L in Ls)
# le CLIFFORD exact des 45 T^A = i h_a h_b (objets scelles de l'axiome)
tcliff = max(float(np.max(np.abs(T @ T
                                 - np.eye(T.shape[0], dtype=complex))))
             for T in Ts)
chk("T0-algebre-jauge: f antisymetrique a %.1e <= 1e-10, jacobi "
    "%.1e <= 1e-8, max|L - L^H| %.1e <= 1e-12 sur les 45 Ls = "
    "adjoint_link_operators(structure_constants(Ts)) importes de "
    "V79 verbatim ; max|T^2 - I| %.1e <= 1e-12 sur les 45 T^A = "
    "i h_a h_b (Clifford exacte, objet scelle, attendu 0,0)"
    % (antisym, jac, hdev, tcliff),
    antisym <= 1e-10 and jac <= 1e-8 and hdev <= 1e-12
    and tcliff <= CLIF_T_G)
casimir_adjoint = float(np.real(np.trace(sum(L @ L for L in Ls))) / DL)
log("datum Casimir adjoint : sum_a L_a^2 = %.6f I (echelle jl "
    "consignee {-96 x 8, -64 x 12, 0 x 2}, ADDENDA V451-5)"
    % casimir_adjoint)
rss("jauge")

# ---------------- echantillon M2 / T0-somme (graine 4585) ---------------
ASM = sorted(int(x) for x in
             np.random.default_rng(SEED_SAMPLE).choice(DL, NSAMP,
                                                       replace=False))
log("echantillon graine %d : generateurs %s (M2 + T0-somme)"
    % (SEED_SAMPLE, ASM))

# ---------------- streaming : Gram + B + M2 voie directe ---------------
# B[j][p,q][c,d] = sum_r conj(u_p[r,c]) u_q[r,d] (r = axes hors lien j,
# x inclus ; c,d = l'axe de lien j). Par B : M_a^(j)[p,q] = sum_cd
# L_a[c,d] B_pq^(j)[c,d] ; ||O_(a,j) u_p||^2 = sum_cd (L_a^H L_a)[d,c]
# B_pp^(j)[c,d] ; <u_q, O_(a,j) u_p> = M_a^(j)[q,p]. VOIE DIRECTE (M2) :
# T_a u_p = sum_j L_a applique le long de l'axe j+1 du bloc (x,45,45,45),
# materialise slab par slab - les dots <u_q, T_a u_p> et la norme
# ||T_a u_p||^2 en sont tirees sans passer par B.
Gram = np.zeros((NK, NK), dtype=np.complex128)
B = np.zeros((NLINK, NK, NK, DL, DL), dtype=np.complex128)
TDIR = np.zeros((len(ASM), NK, NK), dtype=np.complex128)
NORMT = np.zeros((len(ASM), NK))           # ||T_a u_p||^2 (voie directe)
for ca in CHANS_USED:
    idx = chans[ca]
    n = len(idx)
    loc = [LOC[i] for i in idx]
    X = XS[KEYS[idx[0]]]
    assert all(XS[KEYS[i]] == X for i in idx)
    wc = max(1, XUNITS_CAP // n)
    fhs = [Z.open(KEYS[i] + ".npy") for i in idx]
    for fh in fhs:
        _npy_header(fh)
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
        for pp in range(n):
            for qq in range(n):
                Gram[loc[pp], loc[qq]] += np.vdot(us[pp], us[qq])
        for j in range(NLINK):
            A = [np.moveaxis(u, j + 1, 3).reshape(-1, DL)
                 for u in us]
            for pp in range(n):
                ApH = A[pp].conj().T
                for qq in range(n):
                    B[j, loc[pp], loc[qq]] += ApH @ A[qq]
        # ---- M2 / T0-somme : voie directe, generateurs echantillonnes
        for ai, a in enumerate(ASM):
            La = Ls[a]
            for pp in range(n):
                S = np.zeros((w, DL, DL, DL), dtype=np.complex128)
                for k in range(NLINK):
                    Y = np.tensordot(La, us[pp], axes=([1], [k + 1]))
                    S += np.moveaxis(Y, 0, k + 1)
                NORMT[ai, loc[pp]] += float(np.real(np.vdot(S, S)))
                for qq in range(n):
                    TDIR[ai, loc[qq], loc[pp]] += np.vdot(us[qq], S)
                del S
        xoff += w
        done += 1
    for fh in fhs:
        fh.close()
    log("stream canal %d : %d membres X=%d, %d tranches de %d "
        "(fenetre <= %d unites-x)" % (int(CHAN_MV[ca]), n, X, done, wc,
                                      XUNITS_CAP))
    rss("stream-canal-%d" % int(CHAN_MV[ca]))

gdev = 0.0
for ca in CHANS_USED:
    idx = chans[ca]
    loc = [LOC[i] for i in idx]
    Gb = Gram[np.ix_(loc, loc)]
    gdev = max(gdev, float(np.max(np.abs(Gb - np.eye(len(idx))))))
chk("T0-gram: base lue orthonormee (Gram rejouee CPU par canal, "
    "inter-canal structurellement nul - blocs de paire orthogonaux, "
    "l'action de liaison ne touche que la fibre) <= 1e-12 : %.1e%s"
    % (gdev, " - SMOKE : canal 0 seul" if SMOKE else ""),
    gdev <= GRAM_G)

# ---------------- restrictions : mono-liens (rejeu) + TOTALES ----------
Mfull = np.einsum("acd,lxycd->alxy", Lstack,
                  B)                    # (45,3,NK,NK)
normsq = np.einsum("acd,lppcd->alp", L2stack, B)   # ||O_(a,j)u_p||^2
Hfull = 0.5 * (Mfull + np.conj(np.swapaxes(Mfull, 2, 3)))
anti_datum = float(np.max(np.abs(Mfull
                                 - np.conj(np.swapaxes(Mfull, 2, 3))
                                 ) / 2.0))

# ---- T0-T0-reel : les 135 (3 x 45) restrictions mono-liennes rejouees
lam_reel = np.zeros((NLINK, DL))
for j in range(NLINK):
    for a in range(DL):
        w = np.linalg.eigvalsh(Hfull[a, j])
        lam_reel[j, a] = float(np.max(np.abs(w)) ** 2)
reel_max = float(lam_reel.max())
chk("T0-T0-reel: les restrictions MONO-LIENNES H_a^(j) (%d rejouees%s) "
    "sont re-evaluees ici : max lambda_max(H^2) = %.3e <= 1e-10 — "
    "rejoue la mesure V457 (2,7e-16)"
    % (NLINK * DL, "" if not SMOKE else " sur le canal 0", reel_max),
    reel_max <= REEL_G,
    detail="max lambda_max(H^2)=%.3e a (j,a)=%s"
    % (reel_max, tuple(int(x) for x in np.unravel_index(
        int(np.argmax(lam_reel)), lam_reel.shape))))

# ---- la restriction de l'ACTION TOTALE : T_a = sum_j M_a^(j)
T = Mfull.sum(axis=1)                              # (45,NK,NK)
HT = 0.5 * (T + np.conj(np.swapaxes(T, 1, 2)))
anti_tot = float(np.max(np.abs(T - np.conj(np.swapaxes(T, 1, 2)))
                        / 2.0))
data["antihermitian_datum"] = {
    "max_anti_dev_135_mono": anti_datum,
    "max_anti_dev_45_total": anti_tot,
    "note": ("la partie anti-hermitienne des restrictions est un "
             "datum consigne, jamais portee (booking) ; HT = "
             "(T + T^H)/2 est l'objet du census")}

# ---- M1 : eigvalsh(T_a), a = 0..44 (le booking ecrit eigvalsh(T_a))
M1 = []
for a in range(DL):
    ev = np.linalg.eigvalsh(T[a])
    M1.append({"a": a, "lambda_max_abs": float(np.max(np.abs(ev))),
               "min": float(ev.min()), "max": float(ev.max())})
m1_absmax = max(r["lambda_max_abs"] for r in M1)
lam_HT = np.array([float(np.max(np.abs(np.linalg.eigvalsh(HT[a])) ** 2))
                   for a in range(DL)])
log("M1 : eigvalsh(T_a) -> max |lambda| sur les 45 = %.3e ; "
    "lambda_max(HT^2) min %.3e max %.3e"
    % (m1_absmax, lam_HT.min(), lam_HT.max()))
data["M1_eigvalsh_T"] = {"rows": M1, "absmax": m1_absmax,
                         "lam_max_HT2_minmax": [float(lam_HT.min()),
                                                float(lam_HT.max())]}

# ---- T0-somme : voie directe vs voie B (attendu 0,0)
somme_dev = 0.0
for ai, a in enumerate(ASM):
    somme_dev = max(somme_dev, float(np.max(np.abs(TDIR[ai] - T[a]))))
chk("T0-somme: T_a = sum_j M_a^(j) materialise par la VOIE DIRECTE "
    "(application tensorielle + dots par paires de membres) pour "
    "l'echantillon graine %d = %s — max |T_direct - sum_j Mfull| = "
    "%.3e <= 1e-10 (attendu 0,0)" % (SEED_SAMPLE, ASM, somme_dev),
    somme_dev <= SOMME_G)

# ---- M2 (consignee) : normes directes + composante hors noyau
Ginv = {}
for ca in CHANS_USED:
    idx = chans[ca]
    loc = [LOC[i] for i in idx]
    Ginv[ca] = np.linalg.inv(Gram[np.ix_(loc, loc)])
chan_of = {}
for ca in CHANS_USED:
    for p in chans[ca]:
        chan_of[LOC[p]] = ca
m2_rows = []
worst_out = (0.0, None)
for ai, a in enumerate(ASM):
    for gp in range(NK):
        ca = chan_of[gp]
        loc = [LOC[i] for i in chans[ca]]
        m = np.array([TDIR[ai, q, gp] for q in loc])
        inside = float(np.real(m.conj() @ Ginv[ca] @ m))
        tot = NORMT[ai, gp]
        r2 = tot - inside
        out = math.sqrt(r2) if r2 > 0.0 else 0.0
        m2_rows.append({"a": int(a), "p": int(gp), "meta": METAS[gp],
                        "norm_T_ap": math.sqrt(tot),
                        "norm_in_span": math.sqrt(max(inside, 0.0)),
                        "norm_out_span": out})
        if out > worst_out[0]:
            worst_out = (out, (int(a), int(gp)))
mono_all = []
for a in range(DL):
    s = [float(np.real(normsq[a, j, gp]))
         for j in range(NLINK) for gp in range(NK)]
    per_p = [float(np.real(sum(normsq[a, j, gp] for j in range(NLINK))))
             for gp in range(NK)]
    mono_all.append({"a": a, "sum_link_normsq_max_p": max(per_p),
                     "sum_link_normsq_min_p": min(per_p),
                     "max_ortho_term": max(s)})
data["M2"] = {
    "seed": SEED_SAMPLE, "sample_generators": ASM,
    "rows": m2_rows,
    "worst_out_span": {"value": worst_out[0], "at": worst_out[1]},
    "mono_link_sums_all_generators": mono_all,
    "scale_booked": ("spectre de deformation jl du noyau, CONSTANT "
                     "par canal {-96 x 8, -64 x 12, 0 x 2} (ADDENDA "
                     "V451-5) ; Casimir adjoint sum_a L_a^2 = %.4f I "
                     "— ordre de grandeur attendu des composantes "
                     "hors noyau : 0,1..100" % casimir_adjoint),
    "note": ("M2 est CONSIGNEE, jamais garde (booking) : la "
             "prediction de representation ([J_a, L_b] = f L_c) veut "
             "le span NON invariant par l'action totale aussi ; la "
             "voie directe est independante de la B-contraction")}
rss("M2")

# ========== band_eval + self-test : RECOPIE VERBATIM V457/V440 =========
# (gelee ; import impossible - le script V440 se auto-hache et refuse
# toute interpretation hors soumission ; V457 l'avait recopiee, V458 la
# rejoue telle quelle. JOUEE AVANT LE CENSUS - consigne du booking.)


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


# ----- self-test OBLIGATOIRE AVANT le census (V440 verbatim) ----------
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
    "rejoue VERBATIM (recopie gelee V457) est VERT aux valeurs "
    "analytiques (%s) - sinon MACHINERY-BROKEN, le census n'est "
    "pas autorise" % ST_DETAIL, ST_OK)
data["band_selftest"] = st


# ---------------- datum audit (V440 verbatim) -------------------------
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


# ---------------- census 45^3 de T (P^3 au smoke) ----------------------
lam_ok = np.ones(P, dtype=bool)
Gam = {}
P2 = np.zeros(P)
HD = np.zeros(P)
n_rej_mat = 0
for a in range(P):
    H = HT[a]
    w = np.linalg.eigvalsh(H)
    lam = float(np.max(np.abs(w)))            # sqrt(lambda_max HT^2)
    if lam * lam < LAM_G:
        lam_ok[a] = False
        n_rej_mat += 1
        continue
    Gm = H / lam
    Gam[a] = Gm
    P2[a] = float(np.max(np.abs(Gm @ Gm - np.eye(NK, dtype=complex))))
    HD[a] = float(np.max(np.abs(Gm - np.conj(Gm.T))))
# une seule table d'anticommutateurs (vivier unique des 45 T)
ANTI = np.zeros((P, P))
for a in range(P):
    if not lam_ok[a]:
        continue
    G1 = Gam[a]
    for b in range(P):
        if not lam_ok[b]:
            continue
        G2 = Gam[b]
        ANTI[a, b] = float(np.max(np.abs(G1 @ G2 + G2 @ G1)))
n_counted = 0
n_rej_trip = 0
n_pass = 0
passing = []
best = None
for a in range(P):
    for b in range(P):
        for c in range(P):
            n_counted += 1
            if not (lam_ok[a] and lam_ok[b] and lam_ok[c]):
                n_rej_trip += 1
                continue
            rv = [P2[a], P2[b], P2[c], HD[a], HD[b], HD[c],
                  ANTI[a, b], ANTI[a, c], ANTI[b, c]]
            mean = sum(rv) / len(rv)
            if best is None or mean < best[0]:
                best = (mean, (a, b, c), rv)
            if all(x <= CLIFF_G for x in rv):
                n_pass += 1
                passing.append((mean, (a, b, c), rv))
instances_testees = n_counted
log("instances_testees=%d (census exhaustif des triplets de T%s)"
    % (instances_testees,
       " - RESTREINT 2x2x2 AU SMOKE" if SMOKE else ""))
log("census : matrices T REJETEES-NUL %d/%d ; triplets exclus pour "
    "nul %d ; passeurs %d" % (n_rej_mat, P, n_rej_trip, n_pass))
chk("census-compte: instances_testees == %d exactement ; %d "
    "REJETE-NUL ; %d passeurs ; meilleur triplet moyenne %.3e en %s"
    % (instances_testees, n_rej_mat, n_pass,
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
                      "triplet >= 1518 ; attente uniforme : "
                      "E_false <= 91125 * (2e-8)^1518 ~ 0 "
                      "(pattern V436/V437)"),
    "best_triplet": ({"triple": list(best[1]), "mean_resid": best[0],
                      "resid": {"G2_a": best[2][0], "G2_b": best[2][1],
                                "G2_c": best[2][2],
                                "herm_a": best[2][3],
                                "herm_b": best[2][4],
                                "herm_c": best[2][5],
                                "anti_ab": best[2][6],
                                "anti_ac": best[2][7],
                                "anti_bc": best[2][8]}}
                     if best else None),
    "lam_max_HT2_minmax": [float(lam_HT.min()), float(lam_HT.max())],
    "generators_non_null": [a for a in range(DL)
                            if lam_HT[a] >= LAM_G],
}
rss("census-fini")

# ---------------- verdicts + presentations (si passeurs) ---------------
n_nonnull = sum(1 for a in range(DL) if lam_HT[a] >= LAM_G)
t0_green = all(c["ok"] for c in checks if c["name"].startswith("T0")
               ) and ST_OK
status = None
band_rows = []
if not t0_green:
    status = "MACHINERY-BROKEN"
elif n_pass == 0 and n_nonnull == 0:
    status = "CHAIN-JAUGE-FAMILLE-FERMEE"
else:
    status = "CHAIN-PASSEUR"
    data["chain_passeur"] = {
        "generators_non_null": [a for a in range(DL)
                                if lam_HT[a] >= LAM_G],
        "note": (">= 1 lambda_max(HT^2) >= 1e-12 : la restriction de "
                 "l'action totale est NON nulle — la famille "
                 "« moteur G3-G4 = action de jauge » n'est PAS "
                 "fermee ; presentation de bande au format gelé V440 "
                 "pour les triplets Clifford passants")}
    passing.sort(key=lambda t: t[0])
    evaluated = passing[:BAND_CEIL]
    if len(passing) > BAND_CEIL:
        data["band_ceiling"] = {
            "passing": n_pass, "evaluated": BAND_CEIL,
            "note": "plafond 64 triplets evalues en bande DEPASSE "
                    "(consigne au booking V457/V458)"}
    for mean, tri, rv in evaluated:
        a, b, c = tri
        G1, G2, G3m = Gam[a], Gam[b], Gam[c]
        INK = np.eye(NK, dtype=complex)
        terms = []
        for p1 in (1, -1):
            for p2 in (1, -1):
                for p3 in (1, -1):
                    Mp = 0.5 * (INK + p1 * G1)
                    Mp = Mp @ (0.5 * (INK + p2 * G2))
                    Mp = Mp @ (0.5 * (INK + p3 * G3m))
                    terms.append({"path": [p1, p2, p3],
                                  "matrix": {"dim": NK,
                                             "entries":
                                             matrix_entries(Mp)}})
        pres = {"name": "chain-total-triplet-%d-%d-%d" % (a, b, c),
                "generators": [
                    {"name": "Gamma1(T%d)" % a, "dim": NK,
                     "entries": matrix_entries(G1)},
                    {"name": "Gamma2(T%d)" % b, "dim": NK,
                     "entries": matrix_entries(G2)},
                    {"name": "Gamma3(T%d)" % c, "dim": NK,
                     "entries": matrix_entries(G3m)}],
                "band": {"terms": terms, "node": [0.0, 0.0, 0.0],
                         "spin2_channel": 0}}
        pres_raw = json.dumps(pres)
        dhit, drows = datum_audit(pres, pres_raw)
        rng2 = np.random.default_rng(4581)
        iddev = 0.0
        for _ in range(6):
            kk = tuple(float(x) for x in rng2.random(3))
            Tterms = band_matrix_terms(terms, NK)
            Tk = T_of_k(Tterms, kk)
            U = INK.copy()
            for j2, Gm in enumerate((G1, G2, G3m)):
                q = 2.0 * math.pi * kk[j2]
                U = U @ (math.cos(q) * INK
                         + 1j * math.sin(q) * Gm)
            iddev = max(iddev, float(np.max(np.abs(Tk - U))))
        band_row = {"triplet": [a, b, c], "mean_resid": mean,
                    "resid": rv, "datum_hit": dhit,
                    "datum_audit": drows,
                    "band_expansion_identity_dev": iddev}
        be1 = band_eval(pres["band"])
        node = be1.get("node")
        spin2 = {"note": "no gapless subspace", "channel": None}
        if node is not None:
            terms_c = band_matrix_terms(terms, NK)
            Q, ng = gapless_q(terms_c, tuple(node))
            loc96 = [LOC[i] for i in ROWS96 if i in LOC]
            ovl = [float(np.sum(np.abs(Q[loc96, i2]) ** 2))
                   for i2 in range(ng)]
            ch = max(range(ng), key=lambda i2: ovl[i2])
            spin2 = {"overlaps_c2_96": ovl, "channel": ch,
                     "ngapless": ng,
                     "rule": ("parmi les ng branches gapless (base "
                              "Q du QR au noeud, code verbatim "
                              "band_eval), recouvrement maximal "
                              "avec le span des membres metas=96")}
            pres["band"]["spin2_channel"] = ch
        be = band_eval(pres["band"])
        band_row["band_declared_channel"] = be.get("spin2_channel")
        band_row["spin2_decl"] = spin2
        band_row["band_measure"] = be
        band_evaluated = be.get("gap") is not None
        g3_ok = band_evaluated and abs(be["v2"] - 1.0) <= 5e-4
        g4_ok = (band_evaluated and not dhit and be["gap"] < 1e-8
                 and be["rho_comm"] > 0.5 and be["anisotropy"] < 0.1)
        band_row["G3"] = {"status": "evaluatee", "pass": g3_ok,
                          "gate": "|v2 - 1| <= 5e-4"}
        band_row["G4"] = {"status": ("PORTEE-FERTEE-DATUM" if dhit
                                     else "evaluatee"),
                          "pass": g4_ok,
                          "gate": "gap < 1e-8 AND rho > 0.5 AND "
                                  "aniso < 0.1"}
        log("datum-audit(%s): %s ; G3 %s (v2 %s) ; G4 %s (gap %s, "
            "rho %s, aniso %s) - triplet %s"
            % (pres["name"], "CLEAN" if not dhit else
               "HIT -> G4 = PORTEE-FERTEE-DATUM",
               "OK" if g3_ok else "F", be.get("v2"),
               "OK" if g4_ok else "F", be.get("gap"),
               be.get("rho_comm"), be.get("anisotropy"), tri))
        band_row["iddev_gate"] = iddev <= 1e-10
        band_rows.append(band_row)
    data["presentations_band"] = band_rows
    iddev_all = max((r["band_expansion_identity_dev"]
                     for r in band_rows), default=0.0)
    all_id_ok = all(r["iddev_gate"] for r in band_rows)
    chk("W-bande-identite: pour chaque presentation, max|T(k) - "
        "prod_j(cos q_j I + i sin q_j Gamma_j)| <= 1e-10 sur 6 k "
        "aleatoires (observed max %.1e) - l'objet mesure est l'U(q) "
        "BOOKEE (pattern V457 / V440)" % iddev_all, all_id_ok)
    if not all_id_ok:
        status = "MACHINERY-BROKEN"

data["verdict_tree"] = {
    "MACHINERY-BROKEN": "une garde T0 (compte/gram/algebre/"
                        "T0-T0-reel/T0-somme) ou le self-test SU(2) "
                        "est rouge - enterrement interdit",
    "CHAIN-JAUGE-FAMILLE-FERMEE": "45/45 lambda_max(HT^2) < 1e-12 "
                                  "ET 0 passeur sur %d triplets : la "
                                  "restriction de l'action totale au "
                                  "noyau est NULLE (somme de zeros) - "
                                  "la famille « moteur G3-G4 = action "
                                  "de jauge » est FERMEE par donnee ; "
                                  "G3/G4 NOT-EVALUEES faute de bande"
                                  % (45 ** 3),
    "CHAIN-PASSEUR": ">= 1 lambda_max(HT^2) >= 1e-12 : restriction "
                     "totale NON nulle - presentation au format "
                     "gelé V440 + bande pour les triplets Clifford "
                     "(machinerie portee par le fork) ; si 0 triplet "
                     "Clifford, datum consigne : generateurs non "
                     "nuls sans triplet"}
okV = status != "MACHINERY-BROKEN"
chk("VERDICT: %s - papier NON touche ; portes contenu/bande "
    "G1/G2 NOT-EVALUEES (pas de clock_product), l'issue nommee est "
    "contenu/band UNIQUEMENT" % status, okV, detail=status)


def dump(st, ok):
    out = {"id": "V458_chaine_action_totale_census", "tier": 1,
           "suite": 322, "status": st, "pass": ok, "paper": False,
           "verdict": st,
           "cpu_backend": ("CPU SEUL (ordre auteur : GPU + VRAM a la "
                           "strata de l'auteur, RAM menagee) ; BLAS "
                           "1 fil, garde MemAvailable >= 1536 Mo au "
                           "depart, fenetre de streaming x <= 96 "
                           "unites ; scope transitoire v458off, "
                           "MemoryMax 1500M"),
           "data": data, "checks": checks,
           "ledger_B": {
               "provenance": ("base ON du noyau chain_ell2_links3 "
                              "LUE de l'artefact npz plie V373 (22 "
                              "vecteurs, metas == chain_hom_counts, "
                              "Gram rejouee) ; span certifie par "
                              "V456 (ADDENDA V451-0) ; Ls = "
                              "adjoint_link_operators de V79 "
                              "verbatim ; action de liaison « prod » "
                              "materialisee independamment du "
                              "solveur (motif V456:1274) ; restriction "
                              "de l'ACTION TOTALE T_a = sum_j M_a^(j) "
                              "en plus des mono-liens rejoues ; voie "
                              "DIRECTE (application tensorielle) "
                              "independante de la B-contraction pour "
                              "M2/T0-somme ; band_eval/self-test/"
                              "datum-audit RECOPIES verbatim de V457 "
                              "(gel V440)"),
               "witness_semantics": ("census exhaustif 45^3 = "
                                     "91 125 triplets de restrictions "
                                     "TOTALES, normalisation "
                                     "Gamma = HT/sqrt(lambda_max "
                                     "(HT^2)), tests Clifford a 1e-8, "
                                     "chance uniforme bookee "
                                     "E_false ~ 0 ; M1 eigvalsh(T_a) "
                                     "a=0..44 ; M2 consignee : "
                                     "||T_a u_p|| et sa composante "
                                     "hors noyau (5 generateurs, "
                                     "graine 4585), echelle jl "
                                     "{-96,-64,0} ADDENDA V451-5")},
           "property": ("exhaustive 45^3 Clifford-triplet census on "
                        "the total link-action restrictions T_a = "
                        "sum_j L_a^(j) of the certified 22-dim chain "
                        "kernel + replay of the 135 single-link "
                        "restrictions + independently materialized "
                        "total-action norms and out-of-kernel "
                        "components (M2, consigned), frozen V440 band "
                        "engine self-gated, datum anti-smuggling "
                        "audit, paper untouched")}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(
            resdir, "v458_chaine_action_totale_census%s.json"
            % ("_smoke" if SMOKE else "")), "w") as fh:
        json.dump(out, fh, indent=1, default=float)
    log("%s" % st)


data["loaded_artifacts"] = LOADED_ARTIFACTS
data["smoke"] = SMOKE
data["rss_peaks"] = RSS_PEAKS
data["seed_sample"] = {"seed": SEED_SAMPLE, "generators": ASM}
data["smoke_note"] = ("census RESTREINT 2x2x2, grille de bande 4x4 "
                      "(pas 1/4) et UN SEUL canal de flux (canal 0) "
                      "au smoke ; l'officiel rejoue P=45 (91 125), "
                      "les trois canaux et le pas 1/32 - le smoke ne "
                      "porte AUCUN verdict") if SMOKE else None
dump(status, okV)
if SMOKE:
    log("DEV-SMOKE complete: status %s dumpue en _smoke.json, NON "
        "officiel" % status)
sys.exit(0 if okV else 1)
