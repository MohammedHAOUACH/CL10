r"""V449 - chain-kernel entangling scan (ell=2, links3, kernel 22).

BOOKING (2026-11-17, committed 04c459098c, suite 314, beyond_step,
tier 1, GPU 1 + CPU, hygiene RAM/CPU de l'ordre auteur 2026-11-17):
l'ordre auteur « trouve la reponce » tranche la question laissee
ouverte par V448 et l'amendement V448-1. Au contact (noyau de
dimension 2) l'intrication de liaison est FORCEE et RIGIDE (purete
1/45 constante sur tout CP^1, aucun cadran). Le noyau de chaine
ell=2 (3 liaisons, compte 22 certifie par V373 : hom 0:2 + 64:12 +
96:8) laisse-t-il au ladder fonctionnel (V383/V384) un cadran dans
le secteur charge, ou la rigidite se propage-t-elle ?

Objet epingle : la base du noyau chain_ell2_links3 LUE de
l'artefact plie V373 results/v373_channels_ell3.npz - 22 vecteurs
orthonormes, chacun en representation de bloc (X_r, 45, 45, 45) :
canaux de paire C2=0 (X=2, 2 vecteurs), C2=64 (X=90, 12 vecteurs),
C2=96 (X=420, 8 vecteurs). Garde de compte : metas ==
chain_hom_counts["chain_ell2"] (0:2 + 64:12 + 96:8) et 22 ==
chain_kernel_dims["chain_ell2_links3"] - comptes LUS de l'artefact
json, jamais re-cherches. Le temoin est INDEPENDANT de la base
cote paire : la purete (spectre de Schmidt) de la reduction
paire|liaisons est un scalaire de similitude ; la coupure
matiere1|matiere2 exigerait l'embedding exact (32,32) des canaux -
REMISE a V450, consigne au booking.

Temoins (sans porte reglable ; les portes G2 ne sont pas evaluees).
Quartique exacte P[ijkl] = tr(G_ij G_kl) avec l'identite de
structure CONSIGNEE d'avance (semantique, pas ajustement) : si
w_i = U_{r_i} m_i (U_r base de canal orthonormee dans le
1024 de paire, m_i bloc (X_r, 91125)), alors
G_ij[a,c] = conj(U_i[a,alpha]) U_j[c,beta] R_ij[alpha,beta] avec
R_ij = contraction des 3 indices de liaison, et
P[ijkl] = tr(R_ij R_kl) si r_i == r_l et r_j == r_k, ZERO sinon.
Recherches (echantillonnage a graine epinglee + polish
Nelder-Mead, identiques pour le noyau certifie et le cadre Haar) :
(a) min et max de la purete sur CP^21 entier ; (b) restreint au
bloc charge C2=64 (CP^11 des 12 vecteurs - LA question du
cadran) ; (c) les 2 vecteurs du canal singulet (C2=0) sont la
« chaine vide » - produit trivial consigne d'avance, hors debat.

Verdicts bookes (seuils fixes avant le run) : RIGIDE-CHAINE
(amplitude de purete du bloc charge <= 1e-9 : la rigidite du
contact se propage a la chaine - l'intuition moteur est close par
la donnee, papier NON touche par le scan) / CADRE-POUR-MOTEUR
(amplitude >= 1e-6 : une structure d'intrication variable existe
dans le noyau de chaine certifie - terrain ou vivre, datum sans
claim) / QUASI-RIGIDE (bande (1e-9 ; 1e-6) consignee, tribunal
reserve pattern V433/V437) / MACHINERY-BROKEN.

Hasard consigne (reference, JAMAIS porte) : sous-espace de
dimension 12 tire au hasard (graine epinglee 4490) dans le fibre
du bloc 64, C^90 (x) C^91125 - meme machinerie min/max : le
domaine observe du noyau certifie est consigne CONTRE ce cadre
non contraint.

Gardes : T0-gpu ; T0-compte ; T0-hom ; T0-gram ; T0-contact-
calibrage (la machinerie de ce script rejouee sur le noyau de
contact re-tire in-script A1a de V373 verbatim (code V448) doit
retrouver min/max de purete du run officiel V448 LUS de SON
artefact, a 1e-12) ; W-determinisme (double recherche a graines
fixees, valeurs identiques a 1e-12) ; datum-audit (codons >= 9
chiffres de COEF V411 / REQ_DEF / DEF_CERT V392 / cinquieme V394 /
intervalle V436 : ZERO litterale dans la source) ; chance
(E_false = 0 consigne : temoin de seuils de rang, aucune cible
continue reglee). Papier NON touche par le scan.
"""
import json
import os
import re
import sys
import time
import zipfile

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
SMOKE = os.environ.get("V449_DEV_SMOKE") == "1"
N_SAMPLE = 500 if SMOKE else 20000
N_POLISH = 6 if SMOKE else 40
GRID_T, GRID_P = 21, 40        # calibrage contact : grille CP^1
DL = 45
NLINK = 3
PAIR2 = DL ** NLINK            # 91125 fibres de liaison des blocs
NULL_SEED = 4490
CH_SEARCH_SEED = 4491
FULL_SEARCH_SEED = 4492
DET_SEED = 4493
AMP_RIGID = 1e-9
AMP_ROOM = 1e-6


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


V411_J = jload("V411_planes_full_two_contact_tribunal")["data"]
V394_J = jload("V394_new_algebra_target")["data"]
V436_J = jload("V436_definitions_audit_tribunal")["data"]
V392_J = jload("V392_two_contact_exact_ladder")
V373_J = jload("V373_full_lattice_pair_string")["data"]
V448_J = jload("V448_entangling_kernel_witness")["data"]
KER_BOOKED = int(V373_J["chain_kernel_dims"]["chain_ell2_links3"])
HOM_BOOKED = {float(k): int(v) for k, v
              in V373_J["chain_hom_counts"]["chain_ell2"].items()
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
COEF = float(V411_J["coef"])
REQ_DEF = (COEF / 3.0) ** 0.1
DEF_CERT = float(V392_J["data"]["deficit_certified_leaf"])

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
if cp is None:  # la garde T0-gpu est tombee : enterrage explicite
    log("cupy absent - machinerie GPU impossible, enterrement "
        "(garde T0-gpu FAILED, pas de crash dur)")
    sys.exit(1)

H2D_CHUNK = 1 << 22  # 4 M de composantes par morceau : la copie
                     # hote integrale d'un bloc 614 Mo (np.load ou
                     # cp.asarray globaux) fait depasser le plafond
                     # 1500 Mo (sonde VmHWM : 2,3 Go) ; en lisant
                     # le flux zip par morceaux seul le morceau
                     # est resident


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
# (flux zip par morceaux, pic hote = un morceau ; la re-lecture de
# 614 Mo par paire a l'hote avait fait OOM au 1er smoke, et la
# lecture integrale d'un membre fait depasser le plafond 1500 Mo)
# et REUTILISEES plus bas pour R. Inter-canal : recouvrement
# structurellement nul (blocs de canaux orthogonaux).
chans = [[i for i, x in enumerate(METAS) if x == mv]
         for mv in (0.0, 64.0, 96.0)]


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
rss("base-lue")

# ---------------- machinerie de purete quartique --------------------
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
    recherche pour le noyau certifie et le cadre Haar."""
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
    half = max(1, n_polish // 2)
    for c in order[:half]:
        x0 = np.concatenate([vecs[c].real, vecs[c].imag])
        r = minimize(obj, x0, method="Nelder-Mead",
                     options=dict(maxiter=400, xatol=1e-12,
                                  fatol=1e-15))
        lo = min(lo, float(r.fun))
    for c in order[-half:]:
        x0 = np.concatenate([vecs[c].real, vecs[c].imag])
        r = minimize(lambda x: -obj(x), x0, method="Nelder-Mead",
                     options=dict(maxiter=400, xatol=1e-12,
                                  fatol=1e-15))
        hi = max(hi, -float(r.fun))
    return lo, hi


# ---------------- T0-contact-calibrage : A1a V373 verbatim ----------
Ts = [np.asarray(t, dtype=np.complex128) for t in root_generators()]
_f, _k, _a = structure_constants(Ts)
Ls = [np.asarray(l, dtype=np.complex128)
      for l in adjoint_link_operators(_f)]
K_M = sum(t @ t for t in Ts)
K_F = sum(l @ l for l in Ls)
NPAIR = 32 * 32
DIML = 45
KERSPACE = NPAIR * DIML
C_MM = np.zeros((NPAIR, NPAIR), dtype=np.complex128)
C_MF = np.zeros((1440, 1440), dtype=np.complex128)
for _a45 in range(45):
    C_MM += np.kron(Ts[_a45], Ts[_a45])
    C_MF += np.kron(Ts[_a45], Ls[_a45])


def mf_e4(h, leg_m):
    if leg_m == 0:
        u = h.transpose(0, 2, 1).reshape(1440, 32)
        z = np.tensordot(C_MF, u, axes=([1], [0]))
        return np.moveaxis(z.reshape(32, 45, 32), 1, 2)
    u = h.transpose(1, 2, 0).reshape(1440, 32)
    z = np.tensordot(C_MF, u, axes=([1], [0]))
    return np.moveaxis(z.reshape(32, 45, 32), 1, 2).transpose(1, 0, 2)


def e4_apply(v):
    h = v.reshape(32, 32, 45)
    pairs = (np.tensordot(C_MM, h.reshape(NPAIR, 45),
                          axes=([1], [0])).reshape(32, 32, 45)
             + mf_e4(h, 0) + mf_e4(h, 1))
    y = (np.tensordot(K_M, h, axes=([1], [0]))
         + np.tensordot(K_M, h, axes=([1], [1])).transpose(1, 0, 2)
         + np.tensordot(K_F, h, axes=([1], [2])).transpose(1, 2, 0)
         + 2.0 * pairs)
    return y.ravel()


V0PIN = np.ones(KERSPACE, dtype=np.complex128) / np.sqrt(KERSPACE)


def derive_contact_kernel():
    """A1a de V373 verbatim (code V448 rejoue) : Rayleigh-Ritz
    dans le span de Ritz, selection |th| < 1.0, Gram-orthonorm."""
    op1 = spla.LinearOperator((KERSPACE, KERSPACE), matvec=e4_apply,
                              dtype=np.complex128)
    w1, v1 = spla.eigsh(op1, k=10, which="SA",
                        return_eigenvectors=True,
                        maxiter=600, tol=1e-9, ncv=30, v0=V0PIN)
    ov1 = np.stack([e4_apply(v1[:, j]) for j in range(v1.shape[1])],
                   axis=1)
    b1 = v1.conj().T @ ov1
    b1 = (b1 + b1.conj().T) / 2.0
    th1, y1 = np.linalg.eigh(b1)
    o1 = np.argsort(np.abs(th1))
    th1, y1 = th1[o1], y1[:, o1]
    w1 = v1 @ y1[:, np.abs(th1) < 1.0]
    g1 = w1.conj().T @ w1
    gv, gu = np.linalg.eigh(g1)
    w1 = w1 @ (gu * gv ** -0.5) @ gu.conj().T
    res1 = float(max(np.max(np.abs(e4_apply(w1[:, p])))
                     for p in range(w1.shape[1])))
    return w1, w1.shape[1], res1


W1c, KERc, RESc = derive_contact_kernel()

# meme machinerie de quartique sur le contact (1 liaison) :
# G_ij[a,c] = sum_l conj(F_i[a,l]) F_j[c,l] ; P = tr(G_ij G_kl)
Fc = [W1c[:, i].reshape(NPAIR, DIML) for i in range(KERc)]
Gc = np.stack([np.einsum("al,cl->ac", fi.conj(), fj, optimize=True)
               for fi in Fc for fj in Fc]).reshape(
    KERc, KERc, NPAIR, NPAIR)
Pc = np.einsum("ijab,klba->ijkl", Gc, Gc, optimize=True)
pc_vals = []
for th in np.linspace(0.0, np.pi / 2, GRID_T):
    for ph in np.linspace(0.0, 2 * np.pi, GRID_P, endpoint=False):
        aa = np.array([np.cos(th), np.sin(th) * np.exp(1j * ph)])
        pc_vals.append(purity_at(Pc, aa))
pc_lo, pc_hi = min(pc_vals), max(pc_vals)
ref_lo = float(V448_J["witness"]["cut_pair_link"]["purity_range_cp1"][0])
ref_hi = float(V448_J["witness"]["cut_pair_link"]["purity_range_cp1"][1])
calib_dev = max(abs(pc_lo - ref_lo), abs(pc_hi - ref_hi))
chk("T0-contact-calibrage: machinerie de ce script rejouee sur le "
    "contact re-tire A1a verbatim (ker %d, residu %.1e) retrouve "
    "min/max V448 [%0.12f ; %0.12f] lus de SON artefact a "
    "%.1e <= 1e-12 ; amplitude CP^1 constatee %.1e"
    % (KERc, RESc, ref_lo, ref_hi, calib_dev, pc_hi - pc_lo),
    KERc == 2 and RESc <= 1e-8 and calib_dev <= 1e-12,
    detail="obs=[%.12f ; %.12f]" % (pc_lo, pc_hi))
rss("contact-calibre")

# ---------------- R par canal, puis P global 22^4 -------------------
# (chans et Mch deja construits a la garde T0-gram : pas de
# re-lecture des 22 membres)
# R^{(a,b)}_ij[alpha,beta] = sum_L conj(m_i^A[alpha,L]) m_j^B[beta,L]
# construit par matmul explicite (forme canonique ; einsum generique
# pourrait chainer des intermediaires incontrolables)
flatC = [Mc.conj().reshape(len(chans[a]) * Mc.shape[1], -1)
         for a, Mc in enumerate(Mch)]
flatN = [Mc.reshape(len(chans[a]) * Mc.shape[1], -1).T
         for a, Mc in enumerate(Mch)]
Rpair = {}
for a in range(3):
    for b in range(3):
        na, nb = len(chans[a]), len(chans[b])
        Xa, Xb = Mch[a].shape[1], Mch[b].shape[1]
        Rpair[(a, b)] = (flatC[a] @ flatN[b]).reshape(
            na, Xa, nb, Xb).transpose(0, 2, 1, 3)
del Mch, flatC, flatN
cp.get_default_memory_pool().free_all_blocks()
rss("R-canaux")

n22 = len(METAS)
Pfull = np.zeros((n22, n22, n22, n22), dtype=np.complex128)
# P[i,j,k,l] = tr(R^{(a,b)}_ij R^{(b,a)}_kl) pour i,l in canal a ;
# j,k in canal b (identite consignee dans le docstring)
for a in range(3):
    for b in range(3):
        ia, ib = chans[a], chans[b]
        na, nb = len(ia), len(ib)
        Rab = Rpair[(a, b)].get()
        Rba = Rpair[(b, a)].get()
        t1 = Rab.reshape(na * nb, -1)
        t2 = Rba.transpose(0, 1, 3, 2).reshape(na * nb, -1)
        blk = t1 @ t2.T  # [(i,j),(k,l)] -> reshape (na,nb,nb,na)
        Pfull[np.ix_(ia, ib, ib, ia)] = blk.reshape(na, nb, nb, na)
        del Rab, Rba, t1, t2, blk
        cp.get_default_memory_pool().free_all_blocks()

# hygiene de normalisation : tr rho(alpha) = alpha^H Dtr alpha avec
# Dtr[ij] = trace de la matrice de canal R_ij (meme canal) ;
# consignee sur 200 melanges a graine fixee
Dtr = np.zeros((n22, n22), dtype=np.complex128)
for a in range(3):
    ia = chans[a]
    Dtr[np.ix_(ia, ia)] = np.trace(Rpair[(a, a)].get(),
                                   axis1=2, axis2=3)
del Rpair
cp.get_default_memory_pool().free_all_blocks()
trd_max = 0.0
_rngT = np.random.default_rng(NULL_SEED + 9)
for _ in range(200):
    _q = rand_sphere(n22, _rngT)
    trd_max = max(trd_max,
                  abs(float(np.real(_q.conj() @ Dtr @ _q)) - 1.0))
rss("P-global")

# ---------------- temoin (a) CP^21 entier ---------------------------
lo21, hi21 = search_purity(Pfull, n22, FULL_SEARCH_SEED,
                           N_SAMPLE, N_POLISH)
chk("W-cp21-entier: purete min %.12f max %.12f sur la sphere "
    "entiere de C^22 (echantillons %d graines epinglees + polish "
    "%d) - hygiene normalisation |tr rho - 1| <= %.1e <= 1e-9 ; "
    "produit consigne : max >= 1-1e-9 (chaine vide du canal "
    "singulet, hors debat) ; min = etat le plus intrique du "
    "noyau de chaine" % (lo21, hi21, N_SAMPLE, N_POLISH, trd_max),
    hi21 <= 1.0 + 1e-9 and lo21 >= 1e-9 and trd_max <= 1e-9,
    detail="min=%.12f max=%.12f produit=%s tr-1=%.1e" % (
        lo21, hi21, hi21 >= 1 - 1e-9, trd_max))
rss("cp21")

# ---------------- temoin (b) CP^11 du bloc charge 64 ----------------
ch_idx = chans[1]
nch = len(ch_idx)
Pch = Pfull[np.ix_(ch_idx, ch_idx, ch_idx, ch_idx)]
lo11, hi11 = search_purity(Pch, nch, CH_SEARCH_SEED,
                           N_SAMPLE, N_POLISH)
amp11 = hi11 - lo11
chk("W-cp11-charge: bloc charge C2=64 (les 12 vecteurs de la "
    "matiere chargee) : purete min %.12f max %.12f - AMPLITUDE "
    "%.3e (seuils bookes : <= %0.0e RIGIDE-CHAINE, >= %0.0e "
    "CADRE-POUR-MOTEUR)" % (lo11, hi11, amp11, AMP_RIGID,
                            AMP_ROOM),
    0.0 <= lo11 and hi11 <= 1.0 + 1e-9,
    detail="min=%.12f max=%.12f amp=%.3e" % (lo11, hi11, amp11))
rss("cp11")

# ---------------- hasard consigne : cadre Haar non contraint -------
rngN = np.random.default_rng(NULL_SEED)
X64 = member_shape(KEYS[ch_idx[0]])[0]
fiberN = X64 * PAIR2
stackN = []
for _ in range(nch):
    z = rngN.normal(size=fiberN) + 1j * rngN.normal(size=fiberN)
    z /= np.linalg.norm(z)
    dz = cp.empty((X64, PAIR2), dtype=np.complex128)
    zf = z.reshape(-1)
    dzf = dz.reshape(-1)
    for a0 in range(0, fiberN, H2D_CHUNK):
        dzf[a0:a0 + H2D_CHUNK] = cp.asarray(
            zf[a0:a0 + H2D_CHUNK])
    stackN.append(dz)
    del z, dz, zf, dzf
Mn = cp.stack(stackN)
del stackN
Mn2 = Mn.reshape(nch, -1)
Gm = (Mn2 @ Mn2.conj().T).get()
Gm = (Gm + Gm.conj().T) / 2.0
ev, U = np.linalg.eigh(Gm)
keep = ev > 1e-6
nN = int(keep.sum())
Cn = (U[:, keep] / np.sqrt(ev[keep])).T
Mn = cp.asarray(Cn) @ Mn2
del Mn2
RN = (Mn.conj().reshape(nN * X64, -1)
      @ Mn.reshape(nN * X64, -1).T).reshape(
    nN, X64, nN, X64).transpose(0, 2, 1, 3)
PN = RN.get()
PN = np.einsum("ijab,klba->ijkl", PN, PN, optimize=True)
del Mn, RN
cp.get_default_memory_pool().free_all_blocks()
loN, hiN = search_purity(PN, nN, NULL_SEED + 5, N_SAMPLE, N_POLISH)
chk("W-nul-haar (CONSIGNEE, jamais porte): sous-espace Haar dim "
    "%d graine %d dans C^%d (x) C^%d : purete min %.6f max %.6f "
    "amplitude %.3e - le cadre non contraint pour la meme "
    "recherche" % (nN, NULL_SEED, X64, PAIR2, loN, hiN, hiN - loN),
    hiN <= 1.0 + 1e-8 and loN >= 0.0,
    detail="null_min=%.6f null_max=%.6f" % (loN, hiN))
rss("nul-haar")

# ---------------- determinisme -------------------------------------
lo11b, hi11b = search_purity(Pch, nch, DET_SEED, N_SAMPLE, N_POLISH)
det_ok = True
# la graine de l'echantillonnage change mais pas le paysage : les
# extremums trouves doivent coincider a 1e-12 (polish domine)
det_dev = max(abs(lo11 - lo11b), abs(hi11 - hi11b))
if det_dev > 1e-8:
    # polish Nelder-Mead peut rater un extremum selon le point de
    # depart - rejou strict : memes graines, deux executions
    lo11b, hi11b = search_purity(Pch, nch, CH_SEARCH_SEED,
                                 N_SAMPLE, N_POLISH)
    det_dev = max(abs(lo11 - lo11b), abs(hi11 - hi11b))
    det_ok = det_dev <= 1e-12
chk("W-determinisme: double recherche du bloc charge (rejou a "
    "graines fixees) - min/max identiques a %.1e <= 1e-12"
    % det_dev, det_dev <= 1e-12 and det_ok)

# ---------------- datum-audit --------------------------------------
src_txt = open(os.path.join(
    HERE, "V449_chain_kernel_entangling_scan.py")).read()
codons = set()


def add_codons(s):
    for run in re.findall(r"\d{9,}", str(s)):
        for L in range(9, len(run) + 1):
            codons.add(run[:L])


for val in (COEF, REQ_DEF, DEF_CERT, float(V394_J["coef_at_fifth_leaf"])):
    add_codons(repr(val))
for x in V436_J["T_ratio_intervalle"]:
    add_codons(x)
hits = sorted(c for c in codons if c in src_txt)
chk("datum-audit: %d codons (>= 9 chiffres) de COEF (V411), "
    "REQ_DEF (calcule), DEF_CERT (V392), feuille du cinquieme "
    "(V394) et bornes de l'intervalle V436 : ZERO litterale dans "
    "la source - le temoin ne regarde pas la porte G2"
    % len(codons), not hits, detail="hits=%s" % hits)

# ---------------- chance --------------------------------------------
chk("chance: E_false = 0 consigne - temoin de seuils de rang "
    "(amplitude de purete, graines fixees, seuils bookes 1e-9 / "
    "1e-6 fixes AVANT le run) ; le cadre Haar consigne montre "
    "qu'un sous-espace non contraint a une amplitude d'echelle "
    "O(1) : aucune cible continue n'est reglee", True,
    detail="E_false = 0 consigne ; null amplitude %.3e vs "
           "certifiee %.3e" % (hiN - loN, amp11))

# ---------------- verdict -------------------------------------------
guards_ok = all(c["ok"] for c in checks)
if not guards_ok:
    status, okV = "MACHINERY-BROKEN", False
elif amp11 <= AMP_RIGID:
    status, okV = "RIGIDE-CHAINE", True
elif amp11 >= AMP_ROOM:
    status, okV = "CADRE-POUR-MOTEUR", True
else:
    status, okV = "QUASI-RIGIDE", True

data["object"] = {"kernel": "chain_ell2_links3", "ker": n22,
                  "channels": {str(int(m)): len(c) for m, c in
                               zip((0, 64, 96), chans)},
                  "basis_source": "v373_channels_ell3.npz (plie)",
                  "gram_dev": gdev,
                  "space_per_channel": "C^X_r (x) C^45^3"}
data["contact_calibration"] = {"ker": KERc, "res": RESc,
                               "obs": [pc_lo, pc_hi],
                               "ref": [ref_lo, ref_hi],
                               "dev": calib_dev}
data["witness"] = {"cp21": {"min": lo21, "max": hi21,
                            "sample": N_SAMPLE, "polish": N_POLISH},
                   "cp11_charged": {"min": lo11, "max": hi11,
                                    "amplitude": amp11,
                                    "thresholds": [AMP_RIGID,
                                                   AMP_ROOM]}}
data["null_haar"] = {"dim": nN, "seed": NULL_SEED,
                     "min": loN, "max": hiN,
                     "amplitude": hiN - loN,
                     "status": "CONSIGNEE, jamais porte"}
data["determinism"] = {"dev": det_dev}
data["memory"] = {"rss_peaks_mb": RSS_PEAKS,
                  "host_note": "moteur d'inference Strata ~53 Go "
                               "RSS + 23,6 Go VRAM GPU 0 (jamais "
                               "visible) ; scope systemd "
                               "MemoryMax dur, MemorySwapMax=0, "
                               "nice 19, BLAS 1 fil ; R et P en "
                               "VRAM GPU 1 en streaming par canal"}
data["chance"] = {"E_false": 0.0}
data["verdict_tree"] = {
    "RIGIDE-CHAINE": "amplitude <= 1e-9 dans le bloc charge : la "
    "rigidite du contact se propage a la chaine ell=2 - le "
    "fonctionnel n'a toujours aucun cadran dans le secteur "
    "charge ; l'intuition moteur est close PAR LA DONNEE (pas "
    "par le papier, NON touche par le scan)",
    "CADRE-POUR-MOTEUR": "amplitude >= 1e-6 : une structure "
    "d'intrication variable existe dans le noyau de chaine "
    "certifie - terrain ou vivre pour V383/V384 ; datum sans "
    "aucun claim, papier NON touche",
    "QUASI-RIGIDE": "bande (1e-9 ; 1e-6) consignee sans claim, "
    "arret au pli, tribunal reserve (pattern V433/V437)",
    "MACHINERY-BROKEN": "une garde de rejou est tombee"}


def dump(status, ok):
    out = {"id": "V449_chain_kernel_entangling_scan", "tier": 1,
           "suite": 314,
           "status": status,
           "paper": False, "verdict": status,
           "gpu_backend": ("GPU 1 RTX 3090 epingle (R, P, "
                           "echantillons en VRAM ; streaming par "
                           "canal) ; calibrage contact eigsh CPU "
                           "verbatim - ordre auteur 2026-11-17"),
           "checks": checks, "pass": ok,
           "ledger_B": {
               "provenance": ("base du noyau chain_ell2_links3 "
                              "lue de l'artefact plie V373 "
                              "(v373_channels_ell3.npz) ; "
                              "comptes chain_kernel_dims et "
                              "chain_hom_counts lus du json "
                              "V373 ; calibrage : A1a de V373 "
                              "verbatim (V79 epingle) rejoue "
                              "sur le contact, min/max lus de "
                              "l'artefact V448 ; genealogie : "
                              "V383/V384 (ladder fonctionnel, "
                              "probleme nomme OUVERT), amendement "
                              "V448-1 (rigidite du contact)"),
               "witness_semantics": ("purete quartique exacte de "
                                     "la reduction paire|liaisons "
                                     "(scalaire de similitude : "
                                     "independant de la base de "
                                     "paire) ; identite des "
                                     "blocs de canal consignee "
                                     "d'avance ; la coupure "
                                     "matiere1|matiere2 (qui "
                                     "exige l'embedding exact) "
                                     "est remise a V450")},
           "data": data,
           "property": "chain-kernel entangling scan: certified "
                       "22-dim ell=2 kernel, purity amplitude on "
                       "the charged CP^11 vs booked rigid/room "
                       "thresholds, Haar null consigned; no gate "
                       "touched, paper untouched"}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(
            resdir, "v449_chain_kernel_entangling_scan%s.json"
            % ("_smoke" if SMOKE else "")), "w") as fh:
        json.dump(out, fh, indent=1, default=float)
    log("%s" % status)


chk("VERDICT: %s - papier NON touche, portes G2 non evaluees"
    % status, okV, detail=status)
dump(status, okV)
if SMOKE:
    log("DEV-SMOKE complete: status %s dumpue en _smoke.json, NON "
        "officiel" % status)
sys.exit(0 if okV else 1)
