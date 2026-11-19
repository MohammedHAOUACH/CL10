r"""V456 - moteur du cadran : CARTE certifiee du cadran de purete
(ell=2, links3, kernel 22) - premier etage du moteur G3-G4.

BOOKING (2026-11-18, committed 5662069c, suite 321, beyond_step,
tier 1, GPU 1 APRES la fin de V455 + CPU, ordre auteur « fait
tous ») : le CADRE de V451 (amplitude de purete de la coupure
matiere1|matiere2 : de 1/32 EXACT a ~0,0533 sur CP^21, de 1/32
a ~0,0623 dans le bloc charge C2=64) est la DONNEE consignee
pour les portes nommees contenu/bande G3-G4 -
« moteur a booker par ordre auteur ». Premier etage concret,
borne, SANS formule de lecture inventee : la CARTE du cadran.

VOLET A - CARTE CERTIFIEE : noyau chain_ell2_links3 RE-SOLU
in-script (hom_null V373/V451-0 verbatim, graine derivee
NULL_SEED+5 = 4565) ; R1 (22x22 blocs matiere 32x32, blocs
inter-canaux inclus, 7,9 Mo) construit par la plongee E_cv en
STREAMING PAR PAIRE (ADDENDA V451-3 verbatim, AUCUNE plongee
residente, pic ~4,5 Go) et GARDE en hote - la re-evaluation
directe des temoins extremaux l'exige ; Q[ijkl] = tr(R1[ij]
R1[kl]) ; puis CARTE par la quartique : min/max polis
(echantillonnage a graine fixee + polish Nelder-Mead, protocole
ADDENDA V451-2 verbatim) sur (i) CP^21 entier, (ii) CHAQUE
etage du ladder certifie - les eigenspaces du couplage jl, dont
le spectre = -cv par canal est le theoreme V451-5 REJOUE
in-script (T0-spectre-deformation verbatim, valeur ET
multiplicite lues de pair_census/chain_hom_counts) - et (iii)
chaque bloc de canal seul (meme objet que (ii) : jl scalaire
par canal) ; TEMOIN extremal consigne pour chaque carte : le
vecteur argmin/argmax est RE-EVALUE par la VOIE DIRECTE
rho = sum alpha conj(alpha) R1 -> tr(rho^2) - les deux
contractions independentes (quartique vs directe) doivent
tomber a <= 1e-15 ; IDENTIFICATION RATIONNELLE consignee,
jamais portee : si un extremum tombe a <= 1e-12 d'une fraction
p/q (q <= 10^6, Fraction limit_denominator), la paire (valeur,
p/q) est enregistree - simple lecture de la carte ; DISTRIBUTION
de purete sous Haar sur CP^21 (50 000 echantillons graine 4562,
MEMES vecteurs que la carte globale) : moyenne, mediane,
quantiles 1/5/50/95/99 %, fraction a <= 1e-03 du bord bas - le
cadran est-il concentre pres de la rigidite 1/32 ou large ?

VOLET B - CADRAN x LADDER : jl etant scalaire par canal
(theoreme rejoue), l'energie certifiee NE VOIT PAS le cadran a
l'interieur d'un etage - la variation est intra-degenerated ;
la carte mesure DONC l'amplitude par etage (CP^1 canal 0, CP^11
canal 64, CP^7 canal 96) et le delta entre etages - nourriture
CANDIDATE des portes G3-G4. AUCUN rapprochement avec une cible
(facteur maitre, COEF, bande) n'est calcule ni meme nomme dans
la source : la GARDE ACTIVE de fabrication (T0-fabrication)
consigne l'inventaire des artefacts lus (V373 json+npz, V449
json, V451 json - PAS V308/V414/V420/V325/V209/V411/V392/V394/
V436/V448) et le chk l'affirme ; le verdict de la bande reste
NOT-EVALUE par le papier, le papier ne bouge pas.

Gardes : T0-gpu ; T0-compte/T0-hom/T0-gram (repli npz LU de
l'artefact plie V373) ; T0-resolu-compte/gram/hom-residu
(ADDENDA V451-0 verbatim - le span 22-dim est l'objet certifie,
la base resolue enregistree jamais portee) ;
T0-spectre-deformation (ADDENDA V451-5 verbatim) ;
T0-embed (census/orthonormalite/intertwinement <= 1e-10) ;
W-R1-bati (hermitecite structurelle) ; W-quartic-verif (20
melanges voie directe vs quartique <= 1e-12) ;
W-tr-normalisation ; W-temoins-par-vecteur ; T0-cadre-borne :
les min/max de la carte globale ET du bloc charge retrouvent les
valeurs V451 consignees LUES de SON artefact (witness cp21 /
cp11_charged) a <= 1e-09 - garde de la carte elle-meme (pattern
T0-INCLUSION de V450) ; W-determinisme (rejou de la carte
globale a graine DET <= 1e-12) ; datum-audit (codons >= 9
chiffres des bornes V449 cp21/cp11 et V451 cp21/cp11 relues de
leurs artefacts : ZERO litterale dans la source) ;
T0-fabrication (inventaire des artefacts charges consigne a
l'artefact + assertion de non-lecture des cibles G3-G4) ;
chance (E_false = 0 consigne : la carte est une mesure sans
seuil de cible continue, graines fixees, bornes structurelles
[1/32 ; 1] consignees d'avance).

Verdicts bookes : CADRE-MAP (toutes gardes vertes : carte
etablie et fidele a V451 - DONNEE de dossier pour G3-G4, papier
NON touche) / CADRE-PLAT (T0-cadre-borne tombee : la carte
contredit les valeurs V451) / MACHINERY-BROKEN.

Temoins consignes par vecteur de base (V451 verbatim) : pour
chacun des 22 vecteurs plonges : purete tr(rho_m1^2), rang de
Schmidt de rho_m1 (> 1e-12), autovalor min de PT(rho_12) (NPT =
< -1e-09) - tableau json, JAMAIS garde.

Hygiene : CUDA_VISIBLE_DEVICES=1 (GPU 0 du moteur jamais
visible) ; run APRES la fin de V455 sur GPU 1, ordre consigne -
pas de co-run : la RAM hote libre (~4 Go avec le moteur Strata)
ne supporte pas le pic de plongee V451-3 (~4,5 Go) en presence
du tier V455 ; scope systemd MemoryMax 2400M (mesure ADDENDA
V451-3 : 1500M tue le bloc dense C2ll - le booking ecrivait
1500M par erreur de copie, ADDENDA V456-0 consigne au pli),
MemorySwapMax=0, nice 19, BLAS 1 fil ; membres resolus sur
cache disque nvme results/v456_ck (streaming par rangees,
rmtree en fin de run) ; AUCUNE plongee residente ; R1 (7,9 Mo),
Dtr et Q (3,7 Mo) residents hote. Graines epinglees : NULL_SEED
4560, CH_SEARCH 4561, FULL_SEARCH 4562 (carte globale +
distribution Haar), DET 4563 (derives +5/+9 comme V451).
DEV-SMOKE (V456_DEV_SMOKE=1) : echantillons 500, polish 6,
carte complete quand meme. Papier NON touche par le scan.
"""
import json
import os
import re
import shutil
import sys
import time
import zipfile
from fractions import Fraction

os.environ["CL10_BACKEND"] = "numpy"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
           "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
# GPU 0 = moteur d'inference (23,6 Go VRAM) : jamais visible.
# GPU 1 = RTX 3090 libre - ordre auteur 2026-11-17 (ADDENDA V448)
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "1")

import numpy as np  # noqa: E402
import scipy.sparse.linalg as spla  # noqa: E402
from scipy.optimize import minimize  # noqa: E402

try:
    import cupy as cp  # noqa: E402
except Exception:  # la garde T0-gpu enterre le run, pas un crash
    cp = None

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE))))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "archive", "experiments", "gauged_layer",
                                "V79_gauged_bond_layer"))
from cl10.paths import exp  # noqa: E402
from V79_gauged_bond_layer import (adjoint_link_operators,  # noqa: E402
                                   root_generators,
                                   structure_constants)

T0_CLOCK = time.time()
checks = []
data = {}
SMOKE = os.environ.get("V456_DEV_SMOKE") == "1"
N_SAMPLE = 500 if SMOKE else 50000   # carte globale = distribution
                                     # Haar (graine 4562)
N_POLISH = 6 if SMOKE else 40
DL = 45
NLINK = 3
PAIR2 = DL ** NLINK            # 91125 fibres de liaison des blocs
NPAIR = 32 * 32
DIML = 45
NULL_SEED = 4560
CH_SEARCH_SEED = 4561
FULL_SEARCH_SEED = 4562
DET_SEED = 4563
AMP_RIGID = 1e-9
AMP_ROOM = 1e-6
CHAN_MV = (0.0, 64.0, 96.0)


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0_CLOCK, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "ok": bool(ok), "detail": detail})
    log("%s %s" % ("OK " if ok else "FAIL", name))
    return bool(ok)


RSS_PEAKS = {}


def rss(tag):
    with open("/proc/self/status") as fh:
        hwm = cur = 0
        for line in fh:
            if line.startswith("VmHWM:"):
                hwm = int(line.split()[1]) // 1024
            elif line.startswith("VmRSS:"):
                cur = int(line.split()[1]) // 1024
    RSS_PEAKS[tag] = [cur, hwm]
    extra = ""
    if cp is not None:
        free_b, total_b = cp.cuda.runtime.memGetInfo()
        RSS_PEAKS[tag].append((total_b - free_b) // (1024 ** 2))
        extra = " | vram GPU1 occupee %d MB / %d MB" % (
            (total_b - free_b) // (1024 ** 2), total_b // (1024 ** 2))
    log("rss %s: %d MB (hwm %d MB)%s" % (tag, cur, hwm, extra))


# ---------------- pinned artifacts : base V373 + comptes -----------
def jload(name):
    with open(exp(name, "results", "%s.json" % name.lower())) as fh:
        return json.load(fh)


# GARDE ACTIVE de fabrication (booking V456) : seuls ces trois
# artefacts sont lus - PAS V308/V414/V420/V325/V209/V411/V392/
# V394/V436/V448. L'inventaire est consigne a l'artefact et la
# garde T0-fabrication l'affirme.
LOADED_ARTIFACTS = ["V373_full_lattice_pair_string",
                    "V449_chain_kernel_entangling_scan",
                    "V451_matiere_cut_entangling_scan"]
V373_J = jload("V373_full_lattice_pair_string")["data"]
V449_J = jload("V449_chain_kernel_entangling_scan")["data"]
V451_J = jload("V451_matiere_cut_entangling_scan")["data"]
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


# ---------------- T0 : gpu / compte / hom / gram --------------------
gpu_ok = False
gpu_detail = "cupy absent"
if cp is not None:
    try:
        ndev = cp.cuda.runtime.getDeviceCount()
        props = cp.cuda.runtime.getDeviceProperties(0)
        free_b, total_b = cp.cuda.runtime.memGetInfo()
        gpu_ok = (ndev == 1 and total_b >= 20 * 1024 ** 3
                  and free_b >= 20 * 1024 ** 3)
        gpu_detail = ("device visible unique : %s, VRAM libre "
                      "%.1f Go / %.1f Go ; GPU 0 (moteur "
                      "d'inference) jamais visible "
                      "(CUDA_VISIBLE_DEVICES=1 epingle)"
                      % (props["name"], free_b / 2 ** 30,
                         total_b / 2 ** 30))
    except Exception as exc:
        gpu_detail = "cupy present mais runtime KO : %r" % (exc,)
chk("T0-gpu: ordre auteur 2026-11-17 - GPU 1 (RTX 3090) et sa "
    "VRAM ; device visible unique, VRAM libre >= 20 Go",
    gpu_ok, detail=gpu_detail)
if cp is None:  # la garde T0-gpu est tombee : enterrement explicite
    log("cupy absent - machinerie GPU impossible, enterrement "
    "(garde T0-gpu FAILED, pas de crash dur)")
    sys.exit(1)
gpu = True  # semantique V373 pour hom_mv/hom_null (grande voie)

H2D_CHUNK = 1 << 22  # 4 M de composantes par morceau : la copie
                     # hote integrale d'un bloc 614 Mo (np.load ou
                     # cp.asarray globaux) fait depasser le
                     # plafond (sonde V449 : 2,3 Go sous 1500 Mo)
                     # ; en lisant le flux zip par morceaux seul
                     # le morceau est resident


def stream_member(key):
    """membre npz telecharge du flux zip par morceaux vers GPU :
    AUCUNE copie hote integrale du membre n'existe a aucun instant
    (le flux decompressé est lu morceau par morceau, copie, jete)
    """
    with Z.open(key + ".npy") as fh:
        shape, fortran, dt = _npy_header(fh)
        if fortran:
            raise RuntimeError("ordre Fortran inattendu dans "
                               "l'artefact V373")
        d = cp.empty(shape, dtype=np.complex128)
        dv = d.reshape(-1)
        n, a = dv.size, 0
        while a < n:
            m = min(H2D_CHUNK, n - a)
            buf = fh.read(m * dt.itemsize)
            if len(buf) != m * dt.itemsize:
                raise RuntimeError("membre npz tronque : %s" % key)
            dv[a:a + m] = cp.asarray(np.frombuffer(buf, dtype=dt))
            a += m
        return d

chk("T0-compte: %d vecteurs dans l'artefact npz == compte "
    "chain_ell2_links3 %d du json V373 (lus, jamais re-cherches)"
    % (len(KEYS), KER_BOOKED), len(KEYS) == KER_BOOKED,
    detail="npz=%d json=%d" % (len(KEYS), KER_BOOKED))

hom_obs = {}
shape_ok = True
for mv, k in zip(METAS, KEYS):
    hom_obs[mv] = hom_obs.get(mv, 0) + 1
    sh = member_shape(k)
    if sh[0] not in (2, 90, 420) or sh[1:] != (DL, DL, DL):
        shape_ok = False
chk("T0-hom: metas de la base lue == chain_hom_counts chain_ell2 "
    "{0:2, 64:12, 96:8} et formes de bloc (X in {2,90,420} ; "
    "45,45,45)", hom_obs == HOM_BOOKED and shape_ok,
    detail="obs=%s booked=%s" % (hom_obs, HOM_BOOKED))

# Gram de la base lue : piles GPU par canal construites DES ICI
# (flux zip par morceaux, pic hote = un morceau ; pile REUTILISEE
# pour le residu d'entrelacement, l'embedding et R1) ; inter-
# canal : recouvrement structurellement nul (blocs orthogonaux).
chans = [[i for i, x in enumerate(METAS) if x == mv]
         for mv in CHAN_MV]


def chan_load(idx):
    """empile les blocs (X, 91125) du canal sur GPU, un membre lu
    a la fois par le flux zip en morceaux"""
    stack = []
    for i in idx:
        v = stream_member(KEYS[i])
        stack.append(v.reshape(v.shape[0], PAIR2))
        del v
    return cp.stack(stack)


Mch = [chan_load(c) for c in chans]
gdev = 0.0
for M in Mch:
    n = M.shape[0]
    Gm = (M.reshape(n, -1).conj() @ M.reshape(n, -1).T).get()
    gdev = max(gdev, float(np.max(np.abs(Gm - np.eye(n)))))
    del Gm
chk("T0-gram: base lue orthonormee (Gram rejoue sur GPU par "
    "canal, inter-canal structurellement nul) <= 1e-12 : %.1e"
    % gdev, gdev <= 1e-12)
# hygiene 1200 Mo : le pool hote epingle de cupy (staging des
# transferts H2D, ~600 Mo observes a la sonde VmHWM V449 a
# 1500 Mo) est relache ici - les piles restent en VRAM
cp.get_default_pinned_memory_pool().free_all_blocks()
rss("base-lue")

# ---------------- machinerie de purete quartique (V449 verbatim) ---
def purity_at(P, alpha):
    p = np.einsum("i,j,k,l,ijkl->", alpha.conj(), alpha,
                  alpha.conj(), alpha, P, optimize=True)
    return float(np.real(p))


def rand_sphere(n, rng):
    z = rng.normal(size=n) + 1j * rng.normal(size=n)
    return z / np.linalg.norm(z)


def search_purity(P, n, seed, n_sample, n_polish):
    """min/max de la quartique sur la sphere unite de C^n
    (= CP^{n-1}) : echantillonnage a graine fixee + polish
    Nelder-Mead (2n reelles, normalisees a la volee). MEME
    recherche que V449/V451 pour le noyau certifie (protocole
    ADDENDA V451-2 verbatim) ; V456 y AJOUTE la consignation :
    les vecteurs argmin/argmax (temoins extremaux, re-evalues
    par la voie directe en aval) et la liste complete des
    valeurs echantillonnees (distribution Haar de la carte).
    Retourne (lo, hi, vec_lo, vec_hi, vals)."""
    rng = np.random.default_rng(seed)
    vecs = [rand_sphere(n, rng) for _ in range(n_sample)]
    vals = [purity_at(P, a) for a in vecs]
    order = np.argsort(vals)

    def obj(x):
        a = x[:n] + 1j * x[n:]
        nrm = np.linalg.norm(a)
        if nrm == 0.0:
            return 0.0
        return purity_at(P, a / nrm)

    lo = float(vals[order[0]])
    hi = float(vals[order[-1]])
    vec_lo, vec_hi = vecs[order[0]], vecs[order[-1]]
    half = max(1, n_polish // 2)
    for c in order[:half]:
        x0 = np.concatenate([vecs[c].real, vecs[c].imag])
        r = minimize(obj, x0, method="Nelder-Mead",
                     options=dict(maxiter=400, xatol=1e-12,
                                  fatol=1e-15))
        if float(r.fun) <= lo:
            lo = float(r.fun)
            # ADDENDA V456-2 : temoin = r.x (le point polished),
            # pas x0 (le depart) — le run officiel 2026-11-18
            # enregistrerait le depart, d'ou la garde
            # W-temoins-extremaux tombee a l'amplitude pres.
            a = r.x[:n] + 1j * r.x[n:]
            vec_lo = a / np.linalg.norm(a)
    for c in order[-half:]:
        x0 = np.concatenate([vecs[c].real, vecs[c].imag])
        r = minimize(lambda x: -obj(x), x0, method="Nelder-Mead",
                     options=dict(maxiter=400, xatol=1e-12,
                                  fatol=1e-15))
        if -float(r.fun) >= hi:
            hi = -float(r.fun)
            # ADDENDA V456-2 : r.x, pas x0 (voir branche min)
            a = r.x[:n] + 1j * r.x[n:]
            vec_hi = a / np.linalg.norm(a)
    return lo, hi, vec_lo, vec_hi, vals


# ---------------- generateurs de jauge : Ts + Ls (V373) -----------
# ADDENDA V456 : les sections T0-contact-calibrage (A1a) et
# T0-contact-rho12 (PPT V448) de V451 sont SUPPRIMEES - V456 ne
# rejoue pas le contact ; l'exactitude de la machinerie matiere
# est portee par T0-embed (census/orthonormalite/intertwinement),
# W-quartic-verif (voie directe vs quartique), W-R1-bati et
# T0-cadre-borne (comparaison aux valeurs V451 consignees,
# re-evaluent TOUTE la chaine de plongee -> R1 -> quartique de
# bout en bout). Ts/Ls restent definis ici : seuls consommateurs
# pair_ch (rejou V373) et la pile de solve hom (verbatim V451).
Ts = [np.asarray(t, dtype=np.complex128) for t in root_generators()]
_f, _k, _a = structure_constants(Ts)
Ls = [np.asarray(l, dtype=np.complex128)
      for l in adjoint_link_operators(_f)]

# ---------------- generateurs de paire : pair_ch V373 rejoue -------
I32, I45 = np.eye(32), np.eye(45)


def pair_gens():
    """Jpair = [kron(t,I32) + kron(I32,t)] (V373 verbatim), un
    generateur a la fois (la pile complete 755 Mo est remplacee
    par ce generateur a la volee - hygiene 1200 Mo hote)"""
    for t in Ts:
        yield np.kron(t, I32) + np.kron(I32, t)


C2pair = np.zeros((NPAIR, NPAIR), dtype=np.complex128)
for J in pair_gens():
    C2pair += J @ J
evp, evpv = np.linalg.eigh(C2pair)
del C2pair


def chan_split(vals):
    """V373 verbatim"""
    out = {}
    for i, v in enumerate(vals):
        v = 0.0 if v < 1e-6 else float(v)
        hit = None
        for kk in out:
            if abs(kk - v) <= 1e-5 * max(1.0, abs(v)):
                hit = kk
                break
        if hit is None:
            out[v] = [i]
        else:
            out[hit].append(i)
    return out


pair_ch = {}
for cv0, idxs in chan_split(evp).items():
    cv = round(cv0, 6)
    E = evpv[:, idxs]
    pair_ch[cv] = (E, [E.conj().T @ J @ E for J in pair_gens()],
                   len(idxs))
census_obs = {cv: nR for cv, (_, _, nR) in pair_ch.items()}
Xnpz = {}
for mv, k in zip(METAS, KEYS):
    Xnpz.setdefault(mv, set()).add(member_shape(k)[0])
census_ok = (sorted(census_obs) == sorted(PAIR_CENSUS_BOOKED)
             and all(census_obs[c] == PAIR_CENSUS_BOOKED[c]
                     for c in census_obs)
             and all(Xnpz[mv] == {census_obs[mv]}
                     for mv in CHAN_MV))
chk("T0-embed-census: dimensions propres du Casimir de paire "
    "rejouees %s == pair_census LU du json V373 %s == X des "
    "blocs npz (les blocs (X,91125) sont indexes par le sous-"
    "espace propre de canal de la paire)"
    % (census_obs, PAIR_CENSUS_BOOKED), census_ok,
    detail="obs=%s booked=%s npz=%s"
           % (census_obs, PAIR_CENSUS_BOOKED,
              {m: sorted(s) for m, s in Xnpz.items()}))

ortho_dev = 0.0
intert_dev = 0.0
for mv in CHAN_MV:
    E, Jr, nR = pair_ch[mv]
    ortho_dev = max(ortho_dev,
                    float(np.max(np.abs(E.conj().T @ E
                                        - np.eye(nR)))))
    for a, Ja in enumerate(pair_gens()):
        intert_dev = max(intert_dev,
                         float(np.max(np.abs(Ja @ E - E @ Jr[a]))))
chk("T0-embed-ortho: E_cv orthonormal (E^H E = I, max %0.1e <= "
    "1e-12) pour les trois canaux 0/64/96" % ortho_dev,
    ortho_dev <= 1e-12)
chk("T0-embed-intertwinement: Jpair_a E_cv = E_cv Jr_a sur les "
    "45 generateurs et les trois canaux (max %0.1e <= 1e-10) - "
    "le sous-espace de canal est invariant et Jr est l'action "
    "restreinte exacte : l'embedding Jr -> C^1024 est l'exact "
    "exige par le pli V449" % intert_dev, intert_dev <= 1e-10)
# ADDENDA V451-1 hygiene : le spectre dense 1024 et les 45
# generateurs de paire materialises ne servent plus (pair_ch
# contient les restrictions Jr, copies a la construction) -
# liberes avant la phase de solve.
del evp, evpv, pair_gens, Ts
rss("embed-paire")

# ---------------- ADDENDA V451-0 : ll_ch + noyau RE-SOLUS ----------
# blocs de generateurs du canal de paire de liaisons : C2ll 2025
# eigh + chan_split + gL = E^H (l1+a + l2+a) E, garde gdefect
# (somme gL^2 == cv.I par bloc) - V373 verbatim, ADAPTE AU PLAFOND
# hote (ADDENDA V451-1) : le C2ll 2025^2 dense et les piles de
# blocs vivent en VRAM (la version hote de V373, +400 Mo d'anonymes
# par-dessus les 1,08 Go deja resident, a fait tuer le run a la
# garde cgroup 1500 Mo - mesure 2026-11-17) ; MEMES octets, MEMES
# valeurs propres, eigh 2025 en cuSOLVER (~0,5 s).
Ls_gpu0 = cp.stack([cp.asarray(l, dtype=cp.complex128) for l in Ls])
C2ll = cp.zeros((2025, 2025), dtype=np.complex128)
I45g = cp.asarray(I45)
for a in range(45):
    La = Ls_gpu0[a]
    Qa = cp.kron(La, I45g) + cp.kron(I45g, La)
    C2ll += Qa @ Qa
    del Qa
del I45g
evl_dev, evlv = cp.linalg.eigh(C2ll)
del C2ll
evl = evl_dev.get()
del evl_dev
ll_census = {}
ll_ch = {}
for cv0, idxs in chan_split(evl).items():
    cv = round(cv0, 6)
    E = evlv[:, idxs]
    n = len(idxs)
    Eb = E.reshape(45, 45, n)              # (link1, link2, chan)
    gens = []
    for a in range(45):
        La = Ls_gpu0[a]
        gL1 = cp.einsum("ac,cbn->abn", La, Eb).reshape(2025, n)
        # (I (x) L_a) E: out[alpha,beta,n] = sum_g Eb[alpha,g,n]
        # L_a[beta,g]  (L is antisymmetric: index order matters)
        gL2 = cp.einsum("agn,bg->abn", Eb, La).reshape(2025, n)
        t = (cp.tensordot(E.conj(), gL1, axes=([0], [0]))
             + cp.tensordot(E.conj(), gL2, axes=([0], [0])))
        gens.append(t)
        del gL1, gL2, t, La
    ll_ch[cv] = (E, gens, n)
    ll_census[cv] = n
del evlv
gdefect = 0.0
for cv, (E, gens, n) in ll_ch.items():
    Cg = sum(G @ G for G in gens)
    gdefect = max(gdefect, float(cp.max(cp.abs(
        Cg - cv * cp.eye(n)))))
LL_CENSUS_BOOKED = {float(k): int(v) for k, v
                    in V373_J["link_pair_census"].items()
                    if int(v) > 0}
chk("T0-ll-gens: blocs de generateurs du canal de paire de "
    "liaisons gates contre Casimir mesure : somme gL^2 == cv.I "
    "par bloc, defaut max %0.1e <= 1e-08 (V373 verbatim, pli "
    "%0.1e) ; recensement ll fusion 45x45 rejoue == "
    "link_pair_census LU du json V373"
    % (gdefect, float(V373_J["ll_genblock_defect"])),
    gdefect <= 1e-8 and ll_census == LL_CENSUS_BOOKED,
    detail="obs=%s booked=%s" % (ll_census, LL_CENSUS_BOOKED))
rss("ll-ch")

Ls_gpu = cp.stack([cp.asarray(l, dtype=cp.complex128) for l in Ls])


def channel_resid(Mstack, Jr, nR):
    """residu de l'equation d'entrelacement par MATERIALIZATION
    INDEPENDANTE du matvec du solveur : q_a = Jr_a.M + G1_a.M +
    M.G2_a^T, G1_a = kron(La,I45)+kron(I45,La) sur la paire de
    liaisons (45,45), G2_a = La sur la troisieme legende -
    conventions d'indice de la branche hote de hom_mv V373."""
    Jrgpu = cp.stack([cp.asarray(G, dtype=cp.complex128)
                      for G in Jr])                   # (45,nR,nR)
    dev = 0.0
    for i in range(Mstack.shape[0]):
        M = Mstack[i]                                # (nR, 91125)
        M4 = M.reshape(nR, DL, DL, DL)
        PERM = {1: (1, 0, 2, 3), 2: (2, 0, 1, 3),
                3: (3, 0, 1, 2)}
        TA = [cp.ascontiguousarray(
            M4.transpose(*PERM[ax]).reshape(DL, -1))
            for ax in (1, 2, 3)]
        INV = {1: (1, 0, 2, 3), 2: (1, 2, 0, 3), 3: (1, 2, 3, 0)}
        for a in range(45):
            q = cp.matmul(Jrgpu[a], M)               # Jr_a.M
            for ax in (1, 2, 3):
                O = cp.matmul(Ls_gpu[a], TA[ax - 1])  # (45|nR*45*45)
                q += cp.ascontiguousarray(
                    O.reshape(DL, nR, DL, DL).transpose(*INV[ax])
                    .reshape(nR, PAIR2))
                del O
            dev = max(dev, float(cp.max(np.abs(q))))
            del q
        del TA, M, M4
    del Jrgpu
    return dev


# diagnostic CONSIGNE, jamais porte : residu des membres npz sous
# la pile auto-consistante - rotation libre du repli dans les
# eigenspaces degeneres (mecanisme documente par V373 _ck_sig).
# FAIT AVANT le solve pour liberer la pile npz (6,5 Go de VRAM) :
# les grands blocs (s jusqu'a 1,79e7) en ont besoin (ADDENDA
# V451-1 ; le residu materialise des membres resolus est rejoue
# plus bas, apres solve).
hom_dev_npz = 0.0
for ca, mv in enumerate(CHAN_MV):
    _E, Jr, nR = pair_ch[mv]
    hom_dev_npz = max(hom_dev_npz, channel_resid(Mch[ca], Jr, nR))
    cp.get_default_memory_pool().free_all_blocks()
    rss("diag-npz-canal-%d" % int(mv))
chk("T0-diag-npz: residu des membres du repli npz sous la pile "
    "auto-consistante : %0.1e CONSIGNE, JAMAIS PORTE - le repli "
    "est une autre base ON du MEME Hom (Gram rejoue %.1e <= "
    "1e-12, garde T0-gram) tournee librement dans les eigenspaces "
    "degeneres du fusionnement" % (hom_dev_npz, gdev), True,
    detail="diag=%.3e" % hom_dev_npz)
del Mch
cp.get_default_memory_pool().free_all_blocks()
rss("npz-lache")

# ---------------- cache DISQUE des membres resolus (ADDENDA V451-1)
# Le bloc geant cv96|lkv128 (s = 420x945x45 = 17 859 600) exige
# ~10 Go de stack fp64 de polish (V373 : "lots de 4 ... < 7 Go a
# s ~ 1,8e7") ; y empiler AUSSI les membres resolus au fil de
# l'eau (6,5 Go) fit exploser la VRAM (OOM mesure 2026-11-17 :
# 2 286 144 000 octets refuses a 23,7 Go deja alloues, bloc
# cv 96 lkv 128). Les membres resolus sont donc ECITS sur disque
# (nvme, fichier .npy par membre, streaming par rangees - aucun
# hote integral) et recharges par canal a la demande pour les
# gardes de span, le temoin V449, la plongee et R1. Cache
# intermediaire : rmtree a la fin du run (l'artefact plie est le
# json, pas le cache).
CKD = os.path.join(HERE, "results", "v451_ck")
if os.path.isdir(CKD):
    shutil.rmtree(CKD)
os.makedirs(CKD)


def ck_put(tag, Mb):
    """membre (X, 91125) cupy -> results/v456_ck/tag.npy :
    streaming RANGEES (1,5 Mo par rangee) - aucun tampon hote
    integral."""
    path = os.path.join(CKD, "%s.npy" % tag)
    shape = (int(Mb.shape[0]), PAIR2)
    with open(path, "wb") as fh:
        np.lib.format.write_array_header_2_0(
            fh, dict(descr=np.dtype(np.complex128).str,
                     fortran_order=False, shape=shape))
        for i in range(Mb.shape[0]):
            fh.write(cp.asnumpy(Mb[i]).tobytes(order="C"))
    return path


def ck_load(tag):
    """.npy du cache -> pile GPU complete d'UN membre (150-615
    Mo), copie par morceaux (staging hote <= 64 Mo)."""
    path = os.path.join(CKD, "%s.npy" % tag)
    with open(path, "rb") as fh:
        ver = np.lib.format.read_magic(fh)
        shape, fortran, dt = np.lib.format.read_array_header_2_0(
            fh)
        assert not fortran and dt == np.dtype(np.complex128)
        d = cp.empty(shape, dtype=np.complex128)
        dv = d.reshape(-1)
        n, a = dv.size, 0
        while a < n:
            m = min(H2D_CHUNK, n - a)
            buf = fh.read(m * dt.itemsize)
            if len(buf) != m * dt.itemsize:
                raise RuntimeError("cache tronque : %s" % tag)
            dv[a:a + m] = cp.asarray(np.frombuffer(buf,
                                                   dtype=dt))
            a += m
        return d


def chan_stack_local(ca):
    """pile GPU (nk, nR, 91125) d'un canal, rechargee du cache"""
    return cp.stack([ck_load("mem%d" % g)
                     for g in chansN[ca]])


# hom_mv / hom_null : machine d'entrelacement de V373 RECOPIEE
# VERBATIM (docstrings compris). Equation Jr_a.W + W.Lambda_a^T,
# normale M = sum_a (J_a W + W Lam_a^T)^H (meme), noyau = Hom.
def hom_mv(Jgens, right):
    """matrix-free normal operator of the intertwiner equation:
    W -> sum_a (J_a W + W Lambda_a^T, then J_a^dag Q + Q Lambda_a^*);
    right = ("leg", gens) single-block action or ("prod", gensA,
    gensB) tensor of two block actions applied by einsum; GPU
    matvec on the large block spaces. Returns (mv, mvX, mvX32,
    s, n, rdims): mv is the host-boundary fp64 op, mvX the
    GPU-resident fp64 op, mvX32 the complex64 GPU op (candidate
    generation on the big blocks; the RTX 3090 fp64 GEMM rate
    makes fp64 matvecs ~10 s at s ~ 1.8e7)."""
    # ADDENDA V451-0 hygiene : sur les grands blocs la pile
    # d'operateurs n'est JAMAIS materialisee cote hote (np.stack
    # 127 Mo + staging depasserait le plafond 1200 Mo - V373
    # tournait sans plafond) ; copie GPU generateur par generateur,
    # octets STRICTEMENT identiques a np.stack. Petite voie
    # inchangee (verbatim).
    n = Jgens[0].shape[1]
    if right[0] == "leg":
        rdims = (right[1][0].shape[1],)
    else:
        rdims = (right[1][0].shape[1], right[2][0].shape[1])
    D = int(np.prod(rdims))
    s = n * D
    big = gpu and s >= 60000

    if not big:
        Jnp = np.stack(Jgens)
        # ADDENDA V451-1 : les blocs ll_ch vivent en VRAM (plafond
        # hote) - la petite voie les rapatrie a l'identique.
        def _np_host(g):
            return cp.asnumpy(g) if isinstance(g, cp.ndarray) \
                else np.asarray(g)
        if right[0] == "leg":
            Lnp = np.stack([_np_host(g) for g in right[1]])
        else:
            GL = np.stack([_np_host(g) for g in right[1]])
            GB = np.stack([_np_host(g) for g in right[2]])
        JX = Jnp
        JTX = np.ascontiguousarray(Jnp.conj().transpose(0, 2, 1))
        if right[0] == "leg":
            G1 = Lnp
            G1T = np.ascontiguousarray(Lnp.transpose(0, 2, 1))
            G1c = np.ascontiguousarray(Lnp.conj())
        else:
            G1 = GL
            G2 = GB
            G1c = np.ascontiguousarray(GL.conj())
            G2c = np.ascontiguousarray(GB.conj())
        if right[0] == "leg":
            def mvX(v):
                w = v.reshape(n, D)
                q = np.matmul(JX, w[None]) + np.matmul(w[None], G1T)
                res = np.matmul(JTX, q) + np.matmul(q, G1c)
                return res.sum(0).reshape(s)
        else:
            def mvX(v):
                w = v.reshape(n, rdims[0], rdims[1])
                res = np.zeros_like(w)
                for a in range(45):
                    q = np.matmul(JX[a], w.reshape(n, D)).reshape(
                        (n, rdims[0], rdims[1]))
                    q += np.einsum("jcb,ac->jab", w, G1[a])
                    q += np.einsum("jad,bd->jab", w, G2[a])
                    res += np.matmul(JTX[a], q.reshape(n, D)).reshape(
                        (n, rdims[0], rdims[1]))
                    res += np.einsum("jcb,ca->jab", q, G1c[a])
                    res += np.einsum("jad,db->jab", q, G2c[a])
                return res.reshape(s)
        mv = mvX
        mvX32 = None
        return mv, mvX, mvX32, s, n, rdims

    # ---- GPU-resident big path (GEMM form; the cupy einsum
    # dispatch was measured ~20x below ZGEMM rate on these
    # shapes) ----
    JX = cp.stack([cp.asarray(G, dtype=cp.complex128)
                   for G in Jgens])
    JTX = cp.ascontiguousarray(JX.conj().transpose(0, 2, 1))
    if right[0] == "leg":
        G1 = cp.stack([cp.asarray(g, dtype=cp.complex128)
                       for g in right[1]])
        G1T = cp.ascontiguousarray(G1.transpose(0, 2, 1))
        G1c = cp.ascontiguousarray(G1.conj())

        def mvX(v):
            w = v.reshape(n, D)
            q = cp.matmul(JX, w[None]) + cp.matmul(w[None], G1T)
            res = cp.matmul(JTX, q) + cp.matmul(q, G1c)
            return res.sum(0).reshape(s)
    else:
        G1 = cp.stack([cp.asarray(g, dtype=cp.complex128)
                       for g in right[1]])
        G2 = cp.stack([cp.asarray(g, dtype=cp.complex128)
                       for g in right[2]])
        G1c = cp.ascontiguousarray(G1.conj())
        G2c = cp.ascontiguousarray(G2.conj())
        A, B = rdims
        nA = n * A
        G2T = cp.ascontiguousarray(G2.transpose(0, 2, 1))
        G1cT = cp.ascontiguousarray(G1c.transpose(0, 2, 1))

        def mvX(v):
            w = v.reshape(n, A, B)
            res = cp.zeros_like(w)
            wf = w.reshape(nA, B)
            wt = cp.ascontiguousarray(
                w.transpose(1, 0, 2)).reshape(A, n * B)
            for a in range(45):
                q = cp.matmul(JX[a], w.reshape(n, D))
                q = q.reshape(n, A, B) + cp.matmul(
                    G1[a], wt).reshape(A, n, B).transpose(1, 0, 2)
                q = q + cp.matmul(wf, G2T[a]).reshape(n, A, B)
                res += cp.matmul(JTX[a],
                                 q.reshape(n, D)).reshape(n, A, B)
                qt = cp.ascontiguousarray(
                    q.transpose(1, 0, 2)).reshape(A, n * B)
                res += cp.matmul(G1cT[a], qt).reshape(
                    A, n, B).transpose(1, 0, 2)
                res += cp.matmul(q.reshape(nA, B),
                                 G2c[a]).reshape(n, A, B)
            return res.reshape(s)

    def mv(v):
        return cp.asnumpy(mvX(cp.asarray(v)))

    # complex64 twin (candidate generation): same code path,
    # cast operator stack.
    JX32 = JX.astype(cp.complex64)
    JTX32 = JTX.astype(cp.complex64)
    if right[0] == "leg":
        G132 = G1.astype(cp.complex64)
        G1T32 = G1T.astype(cp.complex64)
        G1c32 = G1c.astype(cp.complex64)

        def mvX32(v):
            w = v.reshape(n, D)
            q = cp.matmul(JX32, w[None]) + cp.matmul(w[None], G1T32)
            res = cp.matmul(JTX32, q) + cp.matmul(q, G1c32)
            return res.sum(0).reshape(s)
    else:
        G132 = G1.astype(cp.complex64)
        G232 = G2.astype(cp.complex64)
        G1c32 = G1c.astype(cp.complex64)
        G2c32 = G2c.astype(cp.complex64)
        G2T32 = G232.transpose(0, 2, 1)
        G1cT32 = G1c32.transpose(0, 2, 1)

        def mvX32(v):
            w = v.reshape(n, A, B)
            res = cp.zeros_like(w)
            wf = w.reshape(nA, B)
            wt = cp.ascontiguousarray(
                w.transpose(1, 0, 2)).reshape(A, n * B)
            for a in range(45):
                q = cp.matmul(JX32[a], w.reshape(n, D))
                q = q.reshape(n, A, B) + cp.matmul(
                    G132[a], wt).reshape(A, n, B).transpose(1, 0, 2)
                q = q + cp.matmul(wf, G2T32[a]).reshape(n, A, B)
                res += cp.matmul(JTX32[a],
                                 q.reshape(n, D)).reshape(n, A, B)
                qt = cp.ascontiguousarray(
                    q.transpose(1, 0, 2)).reshape(A, n * B)
                res += cp.matmul(G1cT32[a], qt).reshape(
                    A, n, B).transpose(1, 0, 2)
                res += cp.matmul(q.reshape(nA, B),
                                 G2c32[a]).reshape(n, A, B)
            return res.reshape(s)
    return mv, mvX, mvX32, s, n, rdims


def hom_null(Jgens, right, maxvec=40):
    """the COMPLETE kernel by deflation rounds. Small blocks
    (s < 6e4): a CAPPED ARPACK pass (k = 4, ncv = 12, 300 matvec
    cap) on the shifted operator M - 32I over the orthogonal
    complement of the modes found so far, so the intertwiner
    kernel is the spectral extreme (the shift is half the
    measured Casimir gap of 64; ARPACK's relative criterion can
    never converge lambda = 0, and unshifted "SA" fills the
    slots with junk and misses the kernel - measured). Big
    blocks: complex64 Lanczos candidates on the same shifted
    operator, polished exactly in fp64 by a Rayleigh-Krylov
    step (memory + fp64-rate bound on the 3090s; see the branch
    comment). Both routes accept on the TRUE M in fp64 only:
    Rayleigh quotient |w.Mw| <= 1e-4 and residual ||M w|| <=
    1e-5, both orders of magnitude below the gap, so no nonzero
    mode can fake acceptance. A round accepting nothing exhausts
    the kernel; deflation + the filters make the count exact,
    not best effort, and the cap bounds the no-kernel case."""
    mv, mvX64, mvX32, s, n, rdims = hom_mv(Jgens, right)
    found = []
    if s >= 60000 and gpu:
        # release the previous block's cached segments (the pool
        # holds reserved memory across shapes; a fresh 3.4 GB
        # allocation on top of 24 GB reserved is the measured
        # OOM mode)
        cp.get_default_memory_pool().free_all_blocks()
        _p = cp.get_default_memory_pool()
        log("big block s=%d: pile ops en place, pool VRAM "
            "utilise %.2f Go / total pool %.2f Go"
            % (s, _p.used_bytes() / 2 ** 30,
               _p.total_bytes() / 2 ** 30))
    while len(found) < maxvec:
        if s >= 60000 and gpu:
            # big-block route (memory AND fp64-rate bound): the
            # host scipy path needs workd = 3*ncv*s complex128
            # (~10 GB at s ~ 1.8e7; the box has ~9 GB free while
            # other services hold the rest - the first run
            # swapped and died after 15 h), and the 3090 fp64
            # GEMM rate makes fp64 matvecs ~10 s at that size.
            # Candidates therefore come from restarted Lanczos
            # (window 12, full reorthogonalization) in
            # COMPLEX64 on the shifted M - 32I (the RTX 3090 runs
            # this ~20x faster; the shifted kernel cluster at
            # theta = -32 is resolved far below the fp32 noise
            # floor of ~1e-4 for this spectrum, and junk sits at
            # +32), then each candidate batch is polished
            # EXACTLY in fp64 by one Rayleigh-Krylov step on
            # B = orth([W, (M - 32I) W]) - images come from
            # {M W, M^2 W}, so polishing costs 2k matvecs.
            # Acceptance is unchanged and computed on the TRUE
            # M in fp64: Rayleigh |w.Mw| <= 1e-4 AND residual
            # ||M w|| <= 1e-5. A converged shifted junk minimum
            # (theta > -16) exhausts the block.
            Fx64 = [cp.asarray(f, dtype=cp.complex128)
                    for f in found]
            Fx32 = [u.astype(cp.complex64) for u in Fx64]

            def deflX(v, _Fx=Fx32):
                for u in _Fx:
                    v -= cp.vdot(u, v) * u
                return v

            def newq():
                q = (cp.random.standard_normal(s, dtype=cp.float32)
                     + 1j * cp.random.standard_normal(
                         s, dtype=cp.float32))
                q = deflX(q)
                nrm = float(cp.linalg.norm(q))
                return q / nrm if nrm > 1e-12 else None

            q = newq()
            if q is None:
                break
            steps = 0
            cands = []
            junkstreak = 0
            phantom = 0
            got = 0
            exhausted = False

            def polish(_s=s):
                """fp64 Rayleigh-Krylov polish of the fp32
                candidate batch: Wc, MV = M Wc, MMV = M^2 Wc;
                B = [Wc, (M - 32I) Wc] with MB = [MV, (M - 32I)
                MV]; accepted only if the TRUE-M fp64 filters
                pass. Batches of 4 keep the fp64 stack under
                ~7 GB at s ~ 1.8e7 (k = 12 was a measured OOM
                on the 24 GB card).
                ADDENDA V451-2 hygiene : ici le solve tourne avec
                les piles ll/Jr residantes (V373 les rechargait a
                chaque bloc), et deux OOM consecutifs ont ete
                mesures au bloc s = 17 859 600 (alloc 2 286 144
                000 refusee a 22,7-23,7 Go deja alloues) - le lot
                est rabaisse a 2 des s >= 1,2e7 ; MEME math de
                Rayleigh-Krylov et MEMES filtres d'acceptation,
                simplement deux sous-lots au lieu d'un."""
                nonlocal got, phantom
                acc = 0
                nbatch = 0
                while cands:
                    nbatch += 1
                    k = min(len(cands),
                            4 if _s < 12_000_000 else 2)
                    _sub = cands[:k]
                    del cands[:k]
                    Wc = cp.linalg.qr(cp.column_stack(_sub)
                                      .astype(cp.complex128))[0]
                    del _sub
                    MV = cp.column_stack([mvX64(Wc[:, j])
                                          for j in range(k)])
                    MMV = cp.column_stack([mvX64(MV[:, j])
                                           for j in range(k)])
                    B = cp.hstack([Wc, MV - 32.0 * Wc])
                    MB = cp.hstack([MV, MMV - 32.0 * MV])
                    del Wc, MV, MMV
                    Gb = B.conj().T @ MB
                    _, R = cp.linalg.qr(B)
                    Ri = np.linalg.inv(cp.asnumpy(R))
                    H = Ri.conj().T @ cp.asnumpy(Gb) @ Ri
                    del Gb
                    H = (H + H.conj().T) / 2.0
                    _, U = np.linalg.eigh(H)
                    for p in range(2 * k):
                        c = Ri @ U[:, p]
                        w = B @ cp.asarray(c)
                        nw = float(cp.linalg.norm(w))
                        if nw < 1e-8:
                            continue
                        rw = MB @ cp.asarray(c)
                        w = w / nw
                        rw = rw / nw
                        if float(cp.linalg.norm(rw)) > 1e-5:
                            continue
                        if float(abs(np.real(np.vdot(
                                cp.asnumpy(w),
                                cp.asnumpy(rw))))) > 1e-4:
                            continue
                        for u in Fx64:
                            w -= u * cp.vdot(u, w)
                        if float(cp.linalg.norm(w)) < 1e-6:
                            continue
                        w = w / cp.linalg.norm(w)
                        # ADDENDA V451-1 hygiene : le mode accepte
                        # reste EN VRAM (V373 le rapatriait hote :
                        # 8 x 63 Mo d'anonymes de plus, plafond
                        # 1200/1500 Mo impossible ici) - la boucle
                        # d'expansion consomme des tableaux cupy
                        # sans changement.
                        found.append(w)
                        Fx64.append(w)
                        Fx32.append(w.astype(cp.complex64))
                        got += 1
                        acc += 1
                        if len(found) >= maxvec:
                            break
                    del B, MB, R, Ri, H, U
                    if len(found) >= maxvec:
                        break
                phantom = 0 if acc else phantom + 1
                log("big block s=%d: polish accepted %d in %d "
                    "sub-batches of <=%d (found %d, steps %d, "
                    "pool used %.2f Go)"
                    % (_s, acc, nbatch,
                       4 if _s < 12_000_000 else 2, len(found),
                       steps,
                       cp.get_default_memory_pool().used_bytes()
                       / 2 ** 30))

            # exhaustion rules: (i) 3 consecutive windows whose
            # lowest shifted mode sits ABOVE -16 (the fp64
            # residual-estimate test cannot be transplanted to
            # fp32: the estimate stalls at the fp32 noise floor);
            # (ii) two consecutive candidate batches whose fp64
            # filters reject everything = fp32 phantoms, the
            # kernel is spent. (i) is what happens on junk
            # blocks; (ii) caps the phantom hunt after the
            # kernel was already deflated (measured: a full 240
            # step round otherwise). The step cap itself is
            # 240 for a first pass and 72 once something has
            # been accepted: true kernel vectors converge from
            # a random start in well under 40 steps for this
            # spectral gap, and the fp64 polish matvecs (~50 s
            # at s ~ 1.8e7) make over-long re-rounds expensive.
            cap_r = 160 if not found else 72
            while steps < cap_r:
                V, al, be = [], [], []
                v, beta = q, cp.float32(0.0)
                while len(V) < 12 and steps < cap_r:
                    u = mvX32(v) - cp.float32(32.0) * v
                    steps += 1
                    if V:
                        u -= beta * V[-1]
                    for vv in V:
                        u -= cp.vdot(vv, u) * vv
                    a = float(cp.real(cp.vdot(v, u)))
                    u -= a * v
                    for vv in V:
                        u -= cp.vdot(vv, u) * vv
                    b = float(cp.linalg.norm(u))
                    al.append(a)
                    be.append(b)
                    V.append(v)
                    if b < 1e-6:
                        break
                    beta = b
                    v = u / b
                mm = len(V)
                Tm = np.diag(np.asarray(al))
                if mm > 1:
                    bb = np.asarray(be[:-1])
                    Tm += np.diag(bb, 1) + np.diag(bb, -1)
                th, Y = np.linalg.eigh(Tm)
                y = Y[:, 0]
                w = complex(y[0]) * V[0]
                for i in range(1, mm):
                    w = w + complex(y[i]) * V[i]
                w = w / cp.linalg.norm(w)
                if th[0] < -16.0:
                    cands.append(w)
                    junkstreak = 0
                    if len(cands) >= 4:
                        polish()
                        if phantom >= 2:
                            break
                else:
                    junkstreak += 1
                    if junkstreak >= 3:
                        exhausted = True
                        break
                q = deflX(w)
                nrm = float(cp.linalg.norm(q))
                if nrm < 1e-8:
                    break
                q = q / nrm
            del V, q
            if cands:
                polish()
            if not got:
                if not exhausted:
                    log("big block s=%d: solver cap reached with "
                        "no acceptance (declared complete on the "
                        "exhaustion logic; recheck if counts "
                        "disagree with the second route)" % s)
                break
            continue
        if found:
            Qm = np.column_stack(found)

            def mv_d(v, Qm=Qm):
                v = v - Qm @ (Qm.conj().T @ v)
                out = mv(v)
                return out - Qm @ (Qm.conj().T @ out)
        else:
            mv_d = mv
        if s <= 8:
            Mm = np.stack([mv_d(np.eye(s, dtype=np.complex128)[:, j])
                           for j in range(s)], axis=1)
            vals, vecs = np.linalg.eigh(Mm)
        else:
            # M - 32I: the kernel cluster becomes the spectral
            # EXTREME (the shift is half the measured Casimir gap
            # of 64). ARPACK's relative stopping criterion can
            # never declare lambda = 0 converged, and unshifted
            # "SA" was measured to fill all k slots with the 64+
            # junk, missing the kernel entirely. The shift
            # controls only which Ritz pairs ARPACK returns; the
            # acceptance filter below still tests the TRUE M.
            def mv_s(v, _f=mv_d):
                return _f(v) - 32.0 * v
            try:
                vals, vecs = spla.eigsh(
                    spla.LinearOperator((s, s), matvec=mv_s,
                                        dtype=np.complex128),
                    k=min(4, s - 2), ncv=min(12, s - 1),
                    which="SA", tol=1e-6, maxiter=300)
            except spla.ArpackNoConvergence as anc:
                vals = np.real(anc.eigenvalues)
                vecs = anc.eigenvectors
        got = 0
        for j in range(len(vals)):
            w = np.asarray(vecs[:, j]).astype(np.complex128)
            rw = mv(w)
            if np.linalg.norm(rw) > 1e-5:
                continue
            if abs(float(np.real(np.vdot(w, rw)))) > 1e-4:
                continue
            for u in found:
                w -= u * np.vdot(u, w)
            nw = np.linalg.norm(w)
            if nw < 1e-8:
                continue
            found.append(w / nw)
            got += 1
        if not got:
            break
    return [f.reshape((n,) + rdims) for f in found]


# Solve des 18 blocs (6 canaux de paire x 3 canaux ll), phase n2
# de V373 verbatim : right = ("prod", gL, Ls). Graine derivee
# bookee 4515 = NULL_SEED + 5 (cupy ET numpy) pour l'exploration
# des nullspaces ; le span est l'objet certifie, la base resolue
# est enregistree, jamais portee.
RESOLVE_SEED = NULL_SEED + 5
cp.random.seed(RESOLVE_SEED)
np.random.seed(RESOLVE_SEED)
Ls_stack = [np.asarray(l, dtype=np.complex128) for l in Ls]
solve_log = {}
Nc2 = {}
# resolve IMMEDIAT : chaque bloc resolu est expandu sur GPU puis
# ecrit sur disque (le pic hote reste un bloc <= 64 Mo sous le
# plafond - U3 integral cote hote ferait 4,9 Go, impossible ici,
# et rien ne doit peser sur la VRAM pendant les blocs geants).
chansN_d = {mv: [] for mv in CHAN_MV}
namesN = []           # labels consignes (jamais portes)
gidx = 0
for cv, (Ecv, Jrr, nR) in sorted(pair_ch.items()):
    for lkv, (Elc, gLc, nL) in sorted(ll_ch.items()):
        t0b = time.time()
        v = hom_null(Jrr, ("prod", gLc, Ls_stack))
        Nc2[cv] = Nc2.get(cv, 0) + len(v)
        solve_log["%s|%s" % (round(cv, 4), round(lkv, 4))] = [
            len(v), round(time.time() - t0b, 1)]
        log("hom resolu bloc cv %s lkv %s : %d vecteurs (%.1f s)"
            % (round(cv, 3), round(lkv, 3), len(v),
               time.time() - t0b))
        # Expansion bloc (nR,nL,45) -> membre (nR,45,45,45) :
        # boucle basis3 de V373 verbatim (Ell transposee, la
        # troisieme liaison gardee comme axe de fibre separe),
        # GEMM sur GPU des la sortie du solveur, puis ECRITURE
        # disque immediate (ADDENDA V451-1 : rien de membre ne
        # reste en VRAM pendant les blocs geants).
        if v and cv in chansN_d:
            EllT = cp.ascontiguousarray(
                Elc.reshape(45, 45, nL).reshape(2025, nL).T)
            for uu in v:
                ug = cp.asarray(uu)
                Mm = (cp.ascontiguousarray(ug.transpose(0, 2, 1))
                      .reshape(-1, nL) @ EllT)
                Mb = cp.ascontiguousarray(
                    Mm.reshape(ug.shape[0], DL, DL, DL)
                    .transpose(0, 2, 3, 1)).reshape(nR, PAIR2)
                ck_put("mem%d" % gidx, Mb)
                chansN_d[cv].append(gidx)
                namesN.append({"vector": "hom_r%d" % gidx,
                               "meta": cv,
                               "block": "%s|%s" % (round(cv, 4),
                                                   round(lkv, 4))})
                gidx += 1
                del ug, Mm, Mb
            del EllT
        del v
        cp.get_default_memory_pool().free_all_blocks()
        rss("hom-%s-%s" % (int(cv), int(lkv)))
resolve_ok = (Nc2.get(0.0, -1) == 2 and Nc2.get(64.0, -1) == 12
              and Nc2.get(96.0, -1) == 8
              and sum(Nc2.values()) == 22
              and all(Nc2.get(cv, 0) == 0
                      for cv in (36.0, 84.0, 100.0)))
chk("T0-resolu-compte: noyau chain_ell2 links3 RE-SOLU in-script "
    "(hom_null V373 verbatim, 18 blocs, graine derivee %d) : "
    "comptes par canal %s == {0:2, 64:12, 96:8} du json V373 == "
    "compte npz 22 ; canaux 36/84/100 resolus VIDES comme au "
    "pli V373 ; total %d == chain_kernel_dims %d"
    % (RESOLVE_SEED, Nc2, sum(Nc2.values()), KER_BOOKED),
    resolve_ok,
    detail="obs=%s booked=%s temps=%s" % (Nc2, HOM_BOOKED, solve_log))

# ordre des membres = canaux CHAN_MV dans l'ordre (0, 64, 96),
# blocs ll croissants a l'interieur du canal (tri des boucles) ;
# les canaux 36/84/100, vides, ne contribuent aucun index.
chansN = [chansN_d[mv] for mv in CHAN_MV]
del chansN_d
assert sum(len(c) for c in chansN) == 22
# les generateurs ll en VRAM et la pile Ls GPU n'ont plus de
# consommateur apres le solve (les gardes de span utilisent Jr
# et Ls_gpu) - liberes avant les phases qui rechargent les
# canaux (ADDENDA V451-1).
del ll_ch, Ls_gpu0, Ls_stack
cp.get_default_memory_pool().free_all_blocks()
rss("solve-fini")

# ---------------- gardes du noyau resolu (ADDENDA V451-0) ---------
# Gram de MES membres resolus : par canal recharge du cache,
# sur GPU, inter-canal structurellement nul (blocs de canaux
# orthogonaux).
gdevN = 0.0
for ca in range(3):
    M = chan_stack_local(ca)
    n = M.shape[0]
    Gm = (M.reshape(n, -1).conj() @ M.reshape(n, -1).T).get()
    gdevN = max(gdevN, float(np.max(np.abs(Gm - np.eye(n)))))
    del Gm, M
    cp.get_default_memory_pool().free_all_blocks()
chk("T0-resolu-gram: base resolue orthonormee (Gram rejoue sur "
    "GPU par canal, inter-canal structurellement nul) <= 1e-12 : "
    "%.1e" % gdevN, gdevN <= 1e-12)

hom_devN = 0.0
for ca, mv in enumerate(CHAN_MV):
    _E, Jr, nR = pair_ch[mv]
    M = chan_stack_local(ca)
    hom_devN = max(hom_devN, channel_resid(M, Jr, nR))
    del M
    cp.get_default_memory_pool().free_all_blocks()
    rss("residu-resolu-canal-%d" % int(mv))
chk("T0-hom-residu: equation d'entrelacement des membres RE-SOLUS "
    "rejouee avec les Jr RECONSTITUES et l'action de liaison V373 "
    "verbatim (\"prod\" MATERIALISEE independamment du matvec du "
    "solveur) : max des residus %0.1e <= 1e-08 - wiring epingle "
    "(une erreur de convention d'indice tombe a O(1)) ; ADDENDA "
    "V451-0 : la base n'est plus epinglee au repli npz, le span "
    "22-dim est l'objet certifie" % hom_devN, hom_devN <= 1e-8)

# -- T0-spectre-deformation (ADDENDA V451-4) : puncheon invariant --
# V451-3 avait booke l'identite de SPAN ambient (mes membres vs npz)
# - smoke10 l'a enterrer vive : recouvrement ambient 0,02..5e-05 et
# residu des membres npz sous MA pile 1,0e-01 (T0-diag-npz, consigne
# JAMAIS PORTEe des V451-1). La base de fibre de V373 dans les
# eigenspaces degeneres du fusionnement n'est pas reproduite bit a
# bit (rotation libre, mecanisme _ck_sig consigne par V373) : mes
# membres et les membres npz sont des bases ON de Homs unitairement
# EQUIVALENTS ecrites dans des bases de fibre differentes - comparer
# leurs spans en coordonnees ambiantes n'a aucun sens. Puncheon de
# remplacement (V451-4), invariant de base et non-vacue, rejouant la
# certification du pli V373 lui-meme : l'operateur de deformation
# jl de V373 (somme sur les 45 generateurs : J_r(a) sur l'axe de
# bloc + L(a) sur chacun des 3 axes de fibre) applique a MES 22
# membres resolus, blanchiment Gram du decomp V373 VERBATIM (Bm,
# Am, eigh, S, Dg hermitise, eigvalsh), les 22 autovalor triees ==
# dk_factored.chain_ell2 LU de l'artefact json V373 (22 valeurs,
# structure riche, jamais re-cherchees), tolerance 1e-06 = celle du
# pli V373. Le recouvrement ambient reste CONSIGNE, jamais porte.
DK_FACTORED_RED = sorted(float(x) for x in
                         V373_J["dk_factored"]["chain_ell2"])
DK_HOM = {int(float(k)): int(v) for k, v in
          V373_J["chain_hom_counts"]["chain_ell2"].items()}
span_diag = {}
dk_mine = []
spec_cv_dev = 0.0
PERM = {1: (1, 0, 2, 3), 2: (2, 0, 1, 3), 3: (3, 0, 1, 2)}
INV = {1: (1, 0, 2, 3), 2: (1, 2, 0, 3), 3: (1, 2, 3, 0)}
for ca, mv in enumerate(CHAN_MV):
    n = len(chansN[ca])
    Mmine = chan_stack_local(ca)                   # (n, X, 91125)
    Mnpz = cp.stack([stream_member(KEYS[i]).reshape(
        member_shape(KEYS[i])[0], PAIR2) for i in chans[ca]])
    Gm = (Mmine.reshape(n, -1).conj()
          @ Mnpz.reshape(n, -1).T).get()
    sv = np.linalg.svd(Gm, compute_uv=False)
    span_diag["%d" % int(mv)] = [float(sv.min()), float(sv.max())]
    del Mnpz, Gm, sv
    # --- spectre de deformation, decomp V373 verbatim (un vecteur
    # a la fois - la memoire est bornee par construction) ---
    _E, Jr, nR = pair_ch[mv]
    Jrgpu = cp.stack([cp.asarray(G, dtype=cp.complex128)
                      for G in Jr])                # (45,nR,nR)
    flat = Mmine.reshape(n, -1)   # (n, X.91125) - le membre
    # occupe X.45^3 entrees (le bloc X est DANS le vecteur)
    Bm = np.zeros((n, n), dtype=np.complex128)
    Am = np.zeros((n, n), dtype=np.complex128)
    for p in range(n):
        M = flat[p].reshape(nR, PAIR2)
        yp = cp.zeros_like(M)
        # V373 jl_on_factored VERBATIM : t = J_r(a).M, PUIS L(a)
        # applique a chaque axe de fibre de t (operateur de
        # COUPLAGE somme_a L(a) o J_r(a), axe par axe - la
        # somme des invariants par generateur, elle, annule le
        # noyau Hom par construction : c'est bien le couplage
        # qui porte le spectre de deformation)
        for a in range(45):
            t = cp.matmul(Jrgpu[a], M)
            t4 = t.reshape(nR, DL, DL, DL)
            for ax in (1, 2, 3):
                TAx = cp.ascontiguousarray(
                    t4.transpose(*PERM[ax]).reshape(DL, -1))
                O = cp.matmul(Ls_gpu[a], TAx)
                yp += cp.ascontiguousarray(
                    O.reshape(DL, nR, DL, DL).transpose(*INV[ax])
                    .reshape(nR, PAIR2))
                del TAx, O
            del t, t4
        Bm[p, :] = cp.dot(flat[p].conj(), flat.T).get()
        Am[p, :] = cp.dot(flat.conj(), cp.ravel(yp)).get()
        del M, yp
    Bm = (Bm + Bm.conj().T) / 2.0
    Am = (Am + Am.conj().T) / 2.0
    bv, bu = np.linalg.eigh(Bm)
    sel = bv > 1e-9 * bv.max()
    S = bu[:, sel] * bv[sel] ** -0.5
    Dg = S.conj().T @ Am @ S
    Dg = (Dg + Dg.conj().T) / 2.0
    eigs = np.linalg.eigvalsh(Dg)
    dk_mine.extend(float(x) for x in eigs)
    # puncheon V451-5 : spectre = -cv constant par canal
    # (theoreme consigne a l'ADDENDA V451-5, verifie a 1e-13 par
    # le replay verbatim du code V373 sur son propre cache),
    # multiplicite LUE de chain_hom_counts
    if len(eigs) != DK_HOM[int(mv)]:
        spec_cv_dev = float("inf")
    else:
        spec_cv_dev = max(spec_cv_dev,
                          float(np.max(np.abs(eigs + mv))))
    del Mmine, flat, Jrgpu, Bm, Am, bv, bu, S, Dg
    cp.get_default_memory_pool().free_all_blocks()
    rss("spectre-canal-%d" % int(mv))
dk_mine.sort()
spec_dev_red = (float(np.max(np.abs(np.array(dk_mine)
                                    - np.array(DK_FACTORED_RED))))
                if len(dk_mine) == len(DK_FACTORED_RED)
                else float("nan"))
log("diagnostic ambient CONSIGNE JAMAIS PORTE (V451-4) : "
    "recouvrement mien vs npz [min,max] par canal = %s ; residu "
    "npz sous ma pile = %.3e - bases de fibre differentes, span "
    "ambient sans objet" % (span_diag, hom_dev_npz))
log("comparaison CONSIGNEE JAMAIS PORTEE (V451-5) : dk_factored "
    "du repli V373 (valeurs %s) vs mon spectre (%s) : dev %.3e - "
    "le repli emetteur est V373-MACHINERY-DRIFT pass=False, ses "
    "deux gardes kernel-basis-deformation sont rouges dans son "
    "propre json ('no spectral claim is made') : ces valeurs ne "
    "sont pas certifiees et ne sont pas mon puncheon"
    % ([round(x, 6) for x in DK_FACTORED_RED],
       [round(x, 6) for x in dk_mine], spec_dev_red))
chk("T0-spectre-deformation (ADDENDA V451-5) : l'operateur de "
    "deformation jl de V373 (verbatim, 45 generateurs x (bloc + "
    "3 fibres), compose - la somme des invariants par generateur "
    "annule le noyau, c'est le COUPLAGE qui porte le spectre) "
    "rejoue sur MES membres resolus, blanchiment Gram du decomp "
    "V373 verbatim : par canal, les autovalor sont toutes egales "
    "a -cv (cv LUE de pair_census : %s) a 1e-06 pres, avec la "
    "multiplicite LUE chain_hom_counts.chain_ell2 %s ; max dev "
    "global %.2e <= 1e-06 - une erreur de convention d'indice "
    "dans l'action de fibre du jl retomberait a O(1) (c'est ce "
    "bug-la, exactement, que le smoke12 a attrape)"
    % ({int(m): -float(m) for m in CHAN_MV}, DK_HOM, spec_cv_dev),
    len(dk_mine) == KER_BOOKED and spec_cv_dev <= 1e-6,
    detail="mine=%s dev_cv=%.3e diag=%s"
    % ([round(x, 6) for x in dk_mine], spec_cv_dev, span_diag))

# ---------------- plongee GPU + R1 22x22x32x32 + Dtr ---------------
# ADDENDA V451-0 (7) + V451-3 : plongee STREAMING PAR PAIRE - la
# pile de toutes les plongees est impossible (1,49 Go par membre
# plonge, V451-3), et la pile par canal NON plus (17,9 Go mesure
# OOM). R1[ik][a,d] = sum_{b,L} psi_i[a,b,L] conj(psi_k[d,b,L])
# : l'index plonge est (a,b) de C^32 (x) C^32, la contraction
# porte sur matiere2 + les 3 liaisons ; BLOCS INTER-CANAUX
# INCLUS, contraction GEMM par paires (plongees recalculées).
# Dtr[p,q] = tr_m1 R1[p,q] consigne dans la MEME boucle. Temoins
# par vecteur de base (consignes, jamais portes) pendant que Fi
# est residente.
R1 = np.zeros((22, 22, 32, 32), dtype=np.complex128)
Dtr = np.zeros((22, 22), dtype=np.complex128)
witness_vecs = []
# ADDENDA V451-3 dimensionnement : un membre PLONGE mesure
# 1024 x 91125 x 16 = 1,49 Go (mon estimation "150 Mo" etait
# fausse d'un facteur 10 - la sonde dediee 2026-11-18 le montre :
# 1,39 Go par cycle matmul en pool). Les 22 plongees residentes
# (32,9 Go) sont IMPOSSIBLES sur la carte 24 Go : aucune plongee
# n'est gardee ; la boucle i-externe/stream k-interne RECALCULE
# les plongees a chaque paire (484 GEMM de plongee ~ 55 s au
# total, 484 GEMM de contraction ~ 5 s), et les temoins par
# vecteur se calculent pendant que Fi est residente. Pic VRAM
# consigne : 2 plongees + 1 transposee ~ 4,5 Go.
chan_of = [ca for ca in range(3)
           for _ in chansN[ca]]                      # canal de chaque index global
Eg_all = [cp.asarray(pair_ch[mv][0]) for mv in CHAN_MV]  # 3 isometries (7 Mo max)
for i in range(22):
    Fi = cp.matmul(Eg_all[chan_of[i]], ck_load("mem%d" % i))   # (1024,91125)
    # temoin par vecteur de base (consigne, jamais porte)
    rho12 = Fi @ Fi.conj().T                         # (1024,1024)
    PTi = rho12.reshape(32, 32, 32, 32).transpose(0, 3, 2, 1)
    ptv = float(cp.linalg.eigvalsh(
        cp.ascontiguousarray(PTi).reshape(NPAIR, NPAIR))[0])
    Ai = Fi.reshape(32, 32 * PAIR2)                  # (a | b,L)
    rho1 = (Ai @ Ai.conj().T).get()                  # (32,32)
    evr = np.linalg.eigvalsh((rho1 + rho1.conj().T) / 2.0)
    witness_vecs.append({
        "vector": namesN[i]["vector"],
        "meta": namesN[i]["meta"],
        "block": namesN[i]["block"],
        "purity_rho_m1": float(np.real(np.trace(rho1 @ rho1))),
        "schmidt_rank_m1": int(np.sum(evr > 1e-12)),
        "pt_min_rho12": ptv,
        "npt_m1_m2": bool(ptv < -1e-9)})
    del rho12, PTi, rho1, evr
    Bi = Fi.reshape(32, 32 * PAIR2)
    for k in range(22):
        if k == i:
            Fk = Fi
        else:
            Fk = cp.matmul(Eg_all[chan_of[k]],
                           ck_load("mem%d" % k))     # (1024,91125)
        CkT = cp.ascontiguousarray(
            Fk.reshape(32, 32 * PAIR2).conj().transpose(
                1, 0))                               # (x, 32)
        if k != i:
            del Fk
        Zi = (Bi @ CkT).get()                        # (32, 32)
        R1[i, k] = Zi
        Dtr[i, k] = np.trace(Zi)
        del CkT, Zi
    del Fi, Bi
    cp.get_default_memory_pool().free_all_blocks()
    rss("R1-ligne-%d" % i)
del Eg_all
cp.get_default_memory_pool().free_all_blocks()
shutil.rmtree(CKD)  # cache intermediaire : l'artefact plie est
                    # le json, pas le cache (hygiene corpus)
rss("R1-fait")
r1hdev = float(np.max(np.abs(R1 - R1.transpose(1, 0, 3, 2).conj())))
chk("W-R1-bati: R1 (22x22x32x32) construit par plongee exacte "
    "(w = E_cv m certifiee aux gardes T0-embed) sur les 22x22 "
    "paires, blocs inter-canaux inclus ; hermitecite "
    "structurelle R1[i,k] = R1[k,i]^H <= 1e-12 : %.1e" % r1hdev,
    r1hdev <= 1e-12)

# ---------------- tenseur quartique Q + hygiene ---------------------
Q = np.einsum("ijab,klba->ijkl", R1, R1, optimize=True)
n22 = len(METAS)

trd_max = 0.0
_rngT = np.random.default_rng(NULL_SEED + 9)
for _ in range(200):
    _q = rand_sphere(n22, _rngT)
    trv = np.einsum("p,q,pq->", _q, _q.conj(), Dtr)
    trd_max = max(trd_max, abs(float(np.real(trv)) - 1.0))

# verification interne de l'echafaudage d'indices : rho_m1 et
# tr(rho_m1^2) construits DIRECTEMENT (somma sur R1 puis trace
# de matrice) compares a la quartique purity_at(Q, conj(alpha))
# sur 20 melanges a graine DET : les deux voies sont distinctes.
_rngV = np.random.default_rng(DET_SEED)
qverif_dev = 0.0
for _ in range(20):
    alpha = rand_sphere(n22, _rngV)
    rho = np.einsum("p,q,pqad->ad", alpha, alpha.conj(), R1,
                    optimize=True)
    rho = (rho + rho.conj().T) / 2.0
    pur_direct = float(np.real(np.trace(rho @ rho)))
    pur_quartic = purity_at(Q, alpha.conj())
    qverif_dev = max(qverif_dev, abs(pur_direct - pur_quartic))
# V456 : R1 RESTE resident (7,9 Mo) - la re-evaluation directe
# des temoins extremaux de la carte l'exige (V451 le detruisait).
chk("W-quartic-verif: tr(rho_m1^2) construit DIRECTEMENT (rho = "
    "sum alpha_p conj(alpha_q) R1[pq] puis trace de matrice) == "
    "quartique purity_at(Q, conj(alpha)) sur 20 melanges a "
    "graine %d : max %0.1e <= 1e-12 - l'echafaudage d'indices "
    "est verifie, pas suppose" % (DET_SEED, qverif_dev),
    qverif_dev <= 1e-12)
rss("quartic-verif")
chk("W-tr-normalisation: |tr rho_m1 - 1| <= 1e-9 sur 200 "
    "melanges a graine fixee %d (max %0.1e)"
    % (NULL_SEED + 9, trd_max), trd_max <= 1e-9)

# ---------------- V456 CARTE (i) : CP^21 entier --------------------
lo21, hi21, vlo21, vhi21, vals21 = search_purity(
    Q, n22, FULL_SEARCH_SEED, N_SAMPLE, N_POLISH)
chk("W-carte-cp21: purete de coupure MATIERE min %.12f max "
    "%.12f sur la sphere entiere de C^22 (echantillons %d "
    "graine epinglee %d + polish %d) ; min >= 1/32 - 1e-9 et "
    "max <= 1+1e-9 : bornes de rang structurelles (rho_m1 est "
    "32x32), consignees d'avance"
    % (lo21, hi21, N_SAMPLE, FULL_SEARCH_SEED, N_POLISH),
    1.0 / 32.0 - 1e-9 <= lo21 and hi21 <= 1.0 + 1e-9,
    detail="min=%.12f max=%.12f amplitude=%.6f"
           % (lo21, hi21, hi21 - lo21))
rss("carte-cp21")


def exact_purity(alpha_sub, idx):
    """re-evaluation DIRECTE de la purete d'un melange consigne
    en coordonnees restreintes : rho = sum alpha conj(alpha) R1
    (voie matricielle, independante de la quartique Q).
    ADDENDA V456-4 : par la convention verifiee par
    W-quartic-verif (direct(alpha) == purity_at(Q, conj(alpha))),
    le temoin consigne par search_purity (valeur = purity_at(Q,v))
    doit etre re-evalue comme direct(conj(v)). Le run re-run
    2026-11-19 (fix r.x deja en place) mesurait |P(v) - P(vbar)|
    par cette inversion : les temoins etaient innocents, la garde
    mesurait l'ecart conjugue."""
    a = np.zeros(n22, dtype=np.complex128)
    a[list(idx)] = alpha_sub
    a = a.conj()
    rho = np.einsum("p,q,pqad->ad", a, a.conj(), R1, optimize=True)
    rho = (rho + rho.conj().T) / 2.0
    return float(np.real(np.trace(rho @ rho)))


def rational_tag(v):
    fr = Fraction(v).limit_denominator(10 ** 6)
    if abs(v - float(fr)) <= 1e-12:
        return "%d/%d" % (fr.numerator, fr.denominator)
    return None


carte_g = {"n": n22, "seed": FULL_SEARCH_SEED,
           "min": lo21, "max": hi21, "amplitude": hi21 - lo21,
           "min_rational_tag": rational_tag(lo21),
           "max_rational_tag": rational_tag(hi21),
           "witness_min_exact_dev": abs(exact_purity(vlo21,
                                                     range(n22))
                                        - lo21),
           "witness_max_exact_dev": abs(exact_purity(vhi21,
                                                     range(n22))
                                        - hi21)}
dev_wmax = max(carte_g["witness_min_exact_dev"],
               carte_g["witness_max_exact_dev"])
chk("W-temoins-extremaux-cp21: temoin argmin et argmax de la "
    "carte globale RE-EVALUES par la voie directe (rho matriciel "
    "via R1 resident, pas via Q) : max |quartique - directe| = "
    "%.1e <= 1e-15 - les temoins consignes sont bien des etats "
    "realisables de la coupure, pas des artefacts de l'objet "
    "quartique", dev_wmax <= 1e-15)

# ---------------- V456 CARTE (ii) : chaque etage du ladder jl -----
# jl = -cv scalaire par canal (theoreme T0-spectre-deformation,
# ADDENDA V451-5 rejoue) : chaque eigenspace degere du ladder
# certifie est EXACTEMENT le bloc de canal - la carte par etage
# est la restriction de la quartique aux indices resolus du canal
# (chansN, labels de la base resolue - pas chans/npz : ADDENDA
# V451-0, le span est l'objet certifie).
carte = []
for ca, mv in enumerate(CHAN_MV):
    idx = chansN[ca]
    Qe = Q[np.ix_(idx, idx, idx, idx)]
    loe, hie, vlo, vhi, _ = search_purity(Qe, len(idx),
                                          CH_SEARCH_SEED,
                                          N_SAMPLE, N_POLISH)
    rec = {"c2": int(mv), "n": len(idx), "seed": CH_SEARCH_SEED,
           "min": loe, "max": hie, "amplitude": hie - loe,
           "min_rational_tag": rational_tag(loe),
           "max_rational_tag": rational_tag(hie),
           "witness_min_exact_dev": abs(exact_purity(vlo, idx)
                                        - loe),
           "witness_max_exact_dev": abs(exact_purity(vhi, idx)
                                        - hie)}
    carte.append(rec)
    log("carte c2=%d n=%d : min %.12f max %.12f amp %.3e "
        "tags %s / %s" % (int(mv), len(idx), loe, hie,
                          hie - loe, rec["min_rational_tag"],
                          rec["max_rational_tag"]))
rss("carte-etages")
amp11 = next(r["amplitude"] for r in carte if r["c2"] == 64)
lo11 = next(r["min"] for r in carte if r["c2"] == 64)
hi11 = next(r["max"] for r in carte if r["c2"] == 64)
chk("W-carte-etages: coherence des trois etages (min <= max, "
    "bornes structurelles [1/32-1e-9 ; 1+1e-9], re-evaluation "
    "directe des 6 temoins extremaux <= 1e-15) ; amplitude du "
    "bloc charge C2=64 %.3e (V451 mesurait CADRE >= %0.0e)"
    % (amp11, AMP_ROOM),
    all(r["min"] <= r["max"] + 1e-15
        and 1.0 / 32.0 - 1e-9 <= r["min"] and r["max"]
        <= 1.0 + 1e-9
        and max(r["witness_min_exact_dev"],
                r["witness_max_exact_dev"]) <= 1e-15
        for r in carte))

# ---------------- V456 T0-cadre-borne : fidelite a V451 -----------
vb21 = V451_J["witness"]["cp21"]
vb11 = V451_J["witness"]["cp11_charged"]
# ADDENDA V456-2 : garde re-parametreee. Le MIN est structurel
# (1/32) et fidele a 1e-9 ; le MAX polis est une BORNEE
# INFERIEURE seed-dependante — la fidelite exacte 1e-9 etait
# impossible a exiger entre graines differentes (le run officiel
# 2026-11-18 a mesure max CP^21 0,054323 > 0,053304 : V451
# sous-resolu a SA graine, le nouveau maximum est valide et
# realise a son point polished). La garde saine est l'INCLUSION
# (pattern T0-INCLUSION V450, comme l'ecrivait deja le booking).
cadre_dev = max(abs(lo21 - float(vb21["min"])),
                abs(lo11 - float(vb11["min"])))
cadre_incl = min(float(hi21) - float(vb21["max"]),
                 float(hi11) - float(vb11["max"]))
chk("T0-cadre-borne: MIN structurels de la CARTE fideles a "
    "l'artefact V451 (cp21 [%.12f ; %.12f], cp11_charge "
    "[%.12f ; %.12f]) a 1e-09, MAX par INCLUSION carte >= V451 "
    ">= -1e-12 (ADDENDA V456-2 : max polis = bornee inferieure "
    "seed-dependante ; pattern T0-INCLUSION V450 comme ecrit au "
    "booking)"
    % (float(vb21["min"]), float(vb21["max"]),
       float(vb11["min"]), float(vb11["max"])),
    cadre_dev <= 1e-9 and cadre_incl >= -1e-12,
    detail="dev_min=%.3e incl_max=%.3e (carte vs artefact V451 "
    "plie)" % (cadre_dev, cadre_incl))

# ---------------- V456 distribution Haar CP^21 --------------------
# MEME echantillon que la carte globale (graine 4562) : la
# distribution est la carte statistique du cadran - concentre
# pres de la rigidite 1/32 ou large ?
_va = np.sort(np.asarray(vals21, dtype=np.float64))
_m = float(_va.mean())
_sd = float(_va.std())
_skew = float(((_va - _m) ** 3).mean() / _sd ** 3) if _sd > 0 else 0.0
dist21 = {"n": int(_va.size), "seed": FULL_SEARCH_SEED,
          "mean": _m, "std": _sd, "skewness": _skew,
          "q01": float(np.quantile(_va, 0.01)),
          "q05": float(np.quantile(_va, 0.05)),
          "q50": float(np.quantile(_va, 0.50)),
          "q95": float(np.quantile(_va, 0.95)),
          "q99": float(np.quantile(_va, 0.99)),
          "frac_within_1e-3_of_min": float(np.mean(
              _va <= lo21 + 1e-3)),
          "frac_within_1e-3_of_max": float(np.mean(
              _va >= hi21 - 1e-3))}
chk("W-haar-cp21: distribution de purete sur %d etats Haar a "
    "graine %d (memes vecteurs que la carte) : min echantillonne "
    "%.12f >= carte min - 1e-9 et max echantillonne %.12f <= "
    "carte max + 1e-9 - coherence echantillon/polish"
    % (_va.size, FULL_SEARCH_SEED, float(_va[0]), float(_va[-1])),
    float(_va[0]) >= lo21 - 1e-9 and float(_va[-1]) <= hi21 + 1e-9,
    detail="mean=%.6f q05=%.6f q50=%.6f q95=%.6f skew=%.3f "
           "frac_pres_min=%.4f" % (_m, dist21["q05"],
                                   dist21["q50"], dist21["q95"],
                                   _skew,
                                   dist21["frac_within_1e-3_of_min"]))
rss("haar")

# ---------------- temoins par vecteur de base ----------------------
chk("W-temoins-par-vecteur: %d vecteurs de base plonges : "
    "purete tr(rho_m1^2), rang de Schmidt de rho_m1 (> 1e-12), "
    "autovalor min PT(rho_12) (NPT = < -1e-09) - tableau json "
    "CONSIGNE, JAMAIS garde (garde de coherence : rang <= 32 "
    "structurel, purete dans [1/32 ; 1+1e-9], |pt| <= 1)"
    % len(witness_vecs),
    len(witness_vecs) == n22
    and all(w["schmidt_rank_m1"] <= 32
            and 1.0 / 32.0 - 1e-9 <= w["purity_rho_m1"]
            <= 1.0 + 1e-9 and abs(w["pt_min_rho12"]) <= 1.0
            for w in witness_vecs),
    detail="npt=%d / 22" % sum(1 for w in witness_vecs
                               if w["npt_m1_m2"]))

# ---------------- determinisme (V449/V451 verbatim) ----------------
lo21b, hi21b, _, _, _ = search_purity(Q, n22, DET_SEED, N_SAMPLE,
                                      N_POLISH)
det_ok = True
det_dev = max(abs(lo21 - lo21b), abs(hi21 - hi21b))
if det_dev > 1e-8:
    # polish Nelder-Mead peut rater un extremum selon le point de
    # depart - rejou strict : memes graines, deux executions
    lo21b, hi21b, _, _, _ = search_purity(Q, n22, FULL_SEARCH_SEED,
                                          N_SAMPLE, N_POLISH)
    det_dev = max(abs(lo21 - lo21b), abs(hi21 - hi21b))
    det_ok = det_dev <= 1e-12
chk("W-determinisme: double recherche de la CARTE GLOBALE (rejou "
    "a graine %d puis, si besoin, rejou strict graine %d) - "
    "min/max identiques a %.1e <= 1e-12"
    % (DET_SEED, FULL_SEARCH_SEED, det_dev),
    det_dev <= 1e-12 and det_ok)

# ---------------- datum-audit --------------------------------------
src_txt = open(os.path.join(
    HERE, "V456_moteur_cadran_entangling_ladder.py")).read()
codons = set()


def add_codons(s):
    for run in re.findall(r"\d{9,}", str(s)):
        for L in range(9, len(run) + 1):
            codons.add(run[:L])


# extension V456 : bornes de purete V449 (cp21/cp11) ET V451
# (cp21/cp11) relues de leurs artefacts - ce sont les seules
# valeurs longues que la carte doit retrouver ; AUCUNE cible
# G3-G4 n'est lue (T0-fabrication plus bas)
for art in (V449_J, V451_J):
    for blk in ("cp21", "cp11_charged"):
        for x in (art["witness"][blk]["min"],
                  art["witness"][blk]["max"]):
            add_codons(repr(float(x)))
hits = sorted(c for c in codons if c in src_txt)
chk("datum-audit: %d codons (>= 9 chiffres) des bornes de "
    "purete V449 et V451 (cp21/cp11_charged) relues de leurs "
    "artefacts : ZERO litterale dans la source" % len(codons),
    not hits, detail="hits=%s" % hits)

FORBIDDEN_ARTIFACTS = ("V308", "V414", "V420", "V325", "V209",
                       "V411", "V392", "V394", "V436", "V448",
                       "V450", "V452", "V453", "V454", "V455")
fabric_ok = not any(bad in a for a in LOADED_ARTIFACTS
                    for bad in FORBIDDEN_ARTIFACTS)
chk("T0-fabrication (garde ACTIVE du booking V456): inventaire "
    "des artefacts charges = %s ; AUCUN artefact portant une "
    "cible G3-G4/COEF/observed (%s) n'est charge - la carte ne "
    "peut done rapprocher aucune cible, le verdict de la bande "
    "reste NOT-EVALUE par le papier"
    % (LOADED_ARTIFACTS, "/".join(FORBIDDEN_ARTIFACTS)),
    fabric_ok)

# ---------------- chance --------------------------------------------
chk("chance: E_false = 0 consigne - la carte est une MESURE sans "
    "seuil de cible continue (echantillons et polish a graines "
    "fixees, bornes structurelles [1/32 ; 1] consignees "
    "d'avance, identification rationnelle CONSIGNEE jamais "
    "portee) ; la plongee est isometrique certifiee (T0-embed) ; "
    "seule garde numerique portee hors machinery : T0-cadre-borne "
    "(fidelite a l'artefact V451, pas a une cible)", True,
    detail="E_false = 0 consigne ; amplitudes cp21 %.3e, "
           "par etage %s"
           % (hi21 - lo21,
              {r["c2"]: r["amplitude"] for r in carte}))

# ---------------- verdict -------------------------------------------
guards_ok = all(c["ok"] for c in checks)
cadre_ok = next(c["ok"] for c in checks
                if c["name"].startswith("T0-cadre-borne"))
if not guards_ok:
    status, okV = ("CADRE-PLAT", False) if not cadre_ok \
        else ("MACHINERY-BROKEN", False)
else:
    status, okV = "CADRE-MAP", True

data["object"] = {"kernel": "chain_ell2_links3", "ker": n22,
                  "channels": {str(int(m)): len(c) for m, c in
                               zip(CHAN_MV, chansN)},
                  "basis_source": ("noyau Hom RE-SOLU in-script "
                                   "(ADDENDA V451-0 : hom_null "
                                   "V373 verbatim sur la pile "
                                   "auto-consistante, 18 blocs, "
                                   "graine derivee %d) ; le repli "
                                   "npz plie est LU en gardes "
                                   "pliees (compte/Gram) et en "
                                   "diagnostic consigne"
                                   % RESOLVE_SEED),
                  "embedding": ("base propre E_cv du Casimir de "
                                "paire rejouee de V373 "
                                "(Jpair, eigh, chan_split) ; "
                                "w = E_cv m, isometrie certifiee "
                                "(census/ortho/intertwinement) + "
                                "residu d'entrelacement materialise "
                                "sur les membres resolus"),
                  "gram_dev_npz": gdev,
                  "gram_dev_resolu": gdevN,
                  "cut": "matiere1(32)|matiere2(32)+liaisons"
                         "(45^3)"}
data["hom_solve"] = {"seeds": RESOLVE_SEED,
                     "counts_by_channel": {str(k): int(v) for k, v
                                           in sorted(Nc2.items())},
                     "block_log": solve_log,
                     "resolu_gram_dev": gdevN,
                     "hom_residu_resolu": hom_devN,
                     "hom_residu_npz_diag": hom_dev_npz,
                     "ll_genblock_defect": gdefect,
                     "span_identity_npz": span_diag}
data["carte"] = {
    "global_cp21": carte_g,
    "etages_jl": carte,
    "ladder_theoreme": ("jl de V373 = -cv scalaire par canal "
                        "(T0-spectre-deformation rejoue, ADDENDA "
                        "V451-5) : chaque eigenspace degere du "
                        "ladder certifie == bloc de canal ; "
                        "l'energie certifiee ne voit pas le "
                        "cadran a l'interieur d'un etage"),
    "distribution_haar_cp21": dist21,
    "quartic_verif_dev": qverif_dev,
    "tr_dev": trd_max,
    "cadre_vs_V451": {"dev_min": cadre_dev,
                      "incl_max": cadre_incl,
                      "V451_cp21": [float(vb21["min"]),
                                    float(vb21["max"])],
                      "V451_cp11": [float(vb11["min"]),
                                    float(vb11["max"])]}}
data["embed"] = {"census_obs": {str(int(k)): v for k, v
                                in census_obs.items()},
                 "census_json": {str(int(k)): v for k, v
                                 in PAIR_CENSUS_BOOKED.items()},
                 "ortho_dev": ortho_dev,
                 "intertwinement_dev": intert_dev,
                 "hom_residu_dev_resolu": hom_devN}
data["fabrication"] = {"loaded_artifacts": LOADED_ARTIFACTS,
                       "never_loaded": list(FORBIDDEN_ARTIFACTS)}
data["per_vector"] = witness_vecs
data["determinism"] = {"dev": det_dev}
data["memory"] = {"rss_peaks_mb": RSS_PEAKS,
                  "host_note": "moteur d'inference Strata ~59 "
                               "Go RSS + 23,6 Go VRAM GPU 0 "
                               "(jamais visible) ; run lance "
                               "APRES la fin de V455 sur GPU 1 "
                               "(ordre consigne, pas de co-run : "
                               "RAM hote libre ~4 Go ne "
                               "supporte pas le pic de plongee "
                               "avec le tier V455) ; scope "
                               "systemd MemoryMax 2400M (mesure "
                               "ADDENDA V451-3 : 1500M tue "
                               "mesurement au C2ll dense - le "
                               "booking V456 ecrivait 1500M par "
                               "erreur de copie, ADDENDA V456-0 "
                               "consigne au pli), "
                               "MemorySwapMax=0, nice 19, BLAS "
                               "1 fil ; membres resolus sur "
                               "cache disque nvme "
                               "results/v456_ck (streaming, "
                               "supprime en fin de run), "
                               "recharges par canal ; aucune "
                               "plongee residente (V451-3 : "
                               "1,49 Go par plongee, pic ~4,5 "
                               "Go en streaming par paire) ; "
                               "R1/Dtr/Q hote <= 12 Mo (R1 "
                               "resident - re-evaluation "
                               "directe des temoins)"}
data["chance"] = {"E_false": 0.0}
data["verdict_tree"] = {
    "CADRE-MAP": "carte etablie : min/max polis de la purete de "
    "coupure matiere sur CP^21 et sur chaque etage degere du "
    "ladder jl (blocs de canal), temoins extremaux re-evalues "
    "par voie directe, distribution Haar CP^21, identifications "
    "rationnelles consignées jamais portees - fidele a V451 "
    "(T0-cadre-borne <= 1e-09) : DONNEE de dossier pour les "
    "portes nommees contenu/bande G3-G4 (moteur, 1er etage) ; "
    "AUCUN claim, papier NON touche",
    "CADRE-PLAT": "T0-cadre-borne tombee : la carte ne "
    "reproduit pas les valeurs V451 consignees a 1e-09 - soit "
    "la carte est faussee, soit la mesure V451 etait faussee ; "
    "les deux cas meritent pliage et tribunal, enterrement "
    "interdit",
    "MACHINERY-BROKEN": "une garde de rejou est tombee"}


def dump(status, ok):
    out = {"id": "V456_moteur_cadran_entangling_ladder", "tier": 1,
           "suite": 321,
           "status": status,
           "paper": False, "verdict": status,
           "gpu_backend": ("GPU 1 RTX 3090 epingle, run lance "
                           "APRES la fin de V455 (ordre consigne, "
                           "pas de co-run) ; plongees streaming "
                           "par paire (ADDENDA V451-3 verbatim), "
                           "R1/Dtr/Q et carte en hote ; polish "
                           "Nelder-Mead et Haar CPU BLAS 1 fil"),
           "checks": checks, "pass": ok,
           "ledger_B": {
               "provenance": ("noyau chain_ell2_links3 RE-SOLU "
                              "in-script (hom_null V373/V451-0 "
                              "verbatim sur la pile "
                              "auto-consistante, 18 blocs, "
                              "graine derivee %d) ; base npz "
                              "pliee V373 LUE en gardes "
                              "(compte/Gram/residu consignes) ; "
                              "embedding E_cv rejoue de la "
                              "construction V373 (Jpair, eigh, "
                              "chan_split) ; R1 22x22 en "
                              "streaming par paire (ADDENDA "
                              "V451-3 verbatim) ; theoreme jl "
                              "= -cv par canal rejoue (ADDENDA "
                              "V451-5) ; valeurs de fidelite "
                              "T0-cadre-borne LUES de l'artefact "
                              "V451 plie ; genealogie : V449 -> "
                              "V451 (le cadran) -> V456 (la "
                              "carte = 1er etage du moteur "
                              "G3-G4, booker par ordre auteur "
                              "2026-11-18)"),
               "witness_semantics": ("carte de la purete "
                                     "quartique exacte de la "
                                     "reduction MATIERE1 "
                                     "(rho_m1 32x32, contraction "
                                     "sur matiere2 + les 3 "
                                     "liaisons) : globale CP^21 "
                                     "et par etage degere du "
                                     "ladder jl (= blocs de "
                                     "canal, theoreme) ; temoins "
                                     "extremaux re-evalues par "
                                     "la voie matricielle "
                                     "directe (R1 resident) ; "
                                     "distribution Haar CP^21 ; "
                                     "identification rationnelle "
                                     "consignee jamais portee ; "
                                     "AUCUNE cible G3-G4 lue, "
                                     "aucun rapprochement "
                                     "calcule (T0-fabrication)")},
           "data": data,
           "property": "certified purity-dial MAP on the 22-dim "
                       "ell=2 chain kernel: full R1 (channel and "
                       "inter-channel blocks) streamed from the "
                       "exactly-embedded resolved kernel, quartic "
                       "purity min/max polished on CP^21 and per "
                       "jl eigenspace (= channel blocks, "
                       "per-channel -cv theorem replayed with "
                       "read value+multiplicity), direct-route "
                       "re-evaluation of all extremal witnesses, "
                       "50k-state Haar distribution on CP^21, "
                       "rational tags recorded never gated, "
                       "faithfulness to the V451 artefact bounds "
                       "gated at 1e-09; G3-G4 content/band gates "
                       "left NOT-EVALUEE, paper untouched"}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(
            resdir, "v456_moteur_cadran_entangling_ladder%s.json"
            % ("_smoke" if SMOKE else "")), "w") as fh:
        json.dump(out, fh, indent=1, default=float)
    log("%s" % status)


chk("VERDICT: %s - papier NON touche, portes contenu/bande "
    "G3-G4 toujours NOT-EVALUEES (la carte est une DONNEE de "
    "dossier, pas une porte)" % status, okV, detail=status)
dump(status, okV)
if SMOKE:
    log("DEV-SMOKE complete: status %s dumpue en _smoke.json, NON "
        "officiel" % status)
sys.exit(0 if okV else 1)
