r"""V448 - entanglement witness on the certified contact kernel (ell=1).

BOOKING (2026-11-17, committed a7bbdfd2, suite 313, beyond_step,
tier 1, CPU numpy/scipy pour le replay eigsh A1a verbatim de V373;
PPT sur GPU 1 - ADDENDA ci-dessous): the author approves the
ENTANGLEMENT line - V97 consigned "the entanglement is the bond
layer, not the shared cell"; V383/V384 left OPEN and NAMED the
"ladder functional for an entangling engine". V448 evaluates
neither the G2 gates nor the paper: it is a STRUCTURAL WITNESS on
the certified contact kernel - does the certified algebra FORCE
the bond entanglement, or does it admit separable product states?
The witness is an INTEGER RANK, never a dial reading.

Object: the ell=1 contact kernel of the pair + flux-line machinery,
re-derived in-script by the A1a machinery of V373 VERBATIM (pinned
V79 module: 45 root generators T 32x32, adjoint links L 45x45,
K_M/K_F/C_MM/C_MF; eigsh 46080 CPU, v0 pinned, tol 1e-9; the
pre-run timing 10 s CPU is consigned in the booking). Kernel count
read from the V373 artifact (data.chain_kernel_dims.links1_contact
= 2); J.L spectrum guarded at -string_casimir read from the V373
npz; residual <= 1e-8; span leak <= 1e-12. Kernel vectors live in
C^32 (x) C^32 (x) C^45 (matter1 | matter2 | link).

Witness over the ENTIRE unit sphere of the (2-dim) kernel - CP^1 =
(theta, phi); the purity quartic form is evaluated EXACTLY through
the precomputed 2x2x2x2 tensor tr(G_ij G_kl) with G_ij = F_i^H F_j
(cut flattening); booked grid 401 x 1440 + Nelder-Mead polish from
the best 3 grid points (deterministic):
 (a) cut pair|link (1024|45): a FACTORIZABLE state = purity 1 =
     rank-1 product across the cut;
 (b) cut matter1|matter2-link (32|1440);
 (c) matter1|matter2 via the reduced 32x32 rho_12 (Schmidt rank of
     w across (m1 m2)|link, up to 45 - consigned by the purity
     range): PPT CONSIGNEE AS DATA, never a gate - partial
     transpose 1024x1024 on a fixed 45 x 20 grid + polish on the
     best 3.
Consigned guards: sigma2/sigma1 <= 1e-9 factorisable; the band
(1e-12 ; 1e-9] QUASI-PRODUCT consigned without claim, stop at the
fold, tribunal reserved (V433/V437 pattern).

Verdicts (booked): KERNEL-ENTANGLANT-AUCUN-PRODUIT (no factorized
state in the certified contact kernel on either cut: the certified
algebra forces bond entanglement - a structural datum in the
V97/V384 line, NO claim, the V384 named open problem stays OPEN) /
KERNEL-SEPARABLE (a product state exists, (theta*, phi*) consigned:
the algebra does NOT force entanglement) / QUASI-PRODUIT-NEAR /
MACHINERY-BROKEN (a replay guard fell). Datum-audit: every >= 9-
digit codon of COEF (V411), REQ_DEF, DEF_CERT (V392), the V394
fifth leaf and the V436 interval bounds is READ at run time, zero
literal - the witness never looks at the gate. The paper is NOT
touched.

ADDENDA (2026-11-17, ordre de l'auteur en cours de run) : la RAM
hote est saturee par le moteur d'inference (53 Go RSS, 23,6 Go
VRAM sur GPU 0 - jamais visible ici). Ordre consigne : « utilise
GPU 1 et sa VRAM pour eviter les problemes de RAM ». Le script
epingle CUDA_VISIBLE_DEVICES=1 (GPU 1 = RTX 3090 libre : 23 MiB
utilises / 24 576 MiB au moment du booking) ; l'assemblage des 4
blocs PT 1024x1024 et l'autovalor minimal de la PPT passent en
cuSOLVER sur device. Le replay A1a (eigsh 46080) reste CPU numpy/
scipy verbatim de V373. Garde T0-gpu : device visible unique,
VRAM >= 20 Go. Hygiene RAM consignee au smoke : OOM a 1 200 Mo
(cause : les formateurs de projecteurs 46080^2 = 34 Go, remplaces
par l'identite exacte ||P-Q|| = ||W1 - W1b W1b^H W1||), puis
plafond cgroup dur sans swap (MemoryMax=1200M MemorySwapMax=0,
nice 19) - RSS pic CPU consigne 359 Mo.
"""
import json
import os
import re
import sys
import time

os.environ["CL10_BACKEND"] = "numpy"
# le host heberge le moteur d'inference Strata (53 Go RSS) : BLAS
# mono-fil - pas de fork de threads ni de workspace multi-threads
# qui competeraient avec le serveur
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
           "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
# GPU 0 = moteur d'inference (23,6 Go VRAM) : jamais visible.
# GPU 1 = RTX 3090 libre - ordre auteur 2026-11-17 (ADDENDA)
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
SMOKE = os.environ.get("V448_DEV_SMOKE") == "1"
KGRID_T = 51 if SMOKE else 401
KGRID_P = 180 if SMOKE else 1440
PPT_T = 15 if SMOKE else 45
PPT_P = 10 if SMOKE else 20
DIM1, DIM2, DIML = 32, 32, 45
KERSPACE = DIM1 * DIM2 * DIML  # 46080
NPAIR = DIM1 * DIM2  # 1024


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0_CLOCK, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "ok": bool(ok), "detail": detail})
    log("%s %s" % ("OK " if ok else "FAIL", name))
    return bool(ok)


# hygiene memoire : le host heberge le moteur d'inference (53 Go
# RSS) - l'experience se tient sous plafond dur sans swap ; VmHWM
# (pic RSS du noyau) consigne a chaque etape lourde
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


# ---------------- pinned artifacts: V373 counts + string casimir ----
def jload(name):
    with open(exp(name, "results", "%s.json" % name.lower())) as fh:
        return json.load(fh)


V411_J = jload("V411_planes_full_two_contact_tribunal")["data"]
V394_J = jload("V394_new_algebra_target")["data"]
V436_J = jload("V436_definitions_audit_tribunal")["data"]
V392_J = jload("V392_two_contact_exact_ladder")
ART373 = jload("V373_full_lattice_pair_string")["data"]
NPZ373 = np.load(exp("V373_full_lattice_pair_string", "results",
                     "v373_channels.npz"))
KER_BOOKED = int(ART373["chain_kernel_dims"]["links1_contact"])
STRING_CASIMIR = float(NPZ373["string_casimir"][0])
COEF = float(V411_J["coef"])
REQ_DEF = (COEF / 3.0) ** 0.1
DEF_CERT = float(V392_J["data"]["deficit_certified_leaf"])

# ---------------- couplings, V373 verbatim --------------------------
Ts = [np.asarray(t, dtype=np.complex128) for t in root_generators()]
f, _k, _a = structure_constants(Ts)
Ls = [np.asarray(l, dtype=np.complex128)
      for l in adjoint_link_operators(f)]
K_M = sum(t @ t for t in Ts)                        # 32x32
K_F = sum(l @ l for l in Ls)                        # 45x45
C_MM = np.zeros((NPAIR, NPAIR), dtype=np.complex128)
C_MF = np.zeros((1440, 1440), dtype=np.complex128)
for a45 in range(45):
    C_MM += np.kron(Ts[a45], Ts[a45])
    C_MF += np.kron(Ts[a45], Ls[a45])
log("couplings precomputed (45 generators, adjoint links)")


def mf_e4(h, leg_m, leg_f):
    if leg_m == 0:
        u = h.transpose(0, 2, 1).reshape(1440, 32)
        z = np.tensordot(C_MF, u, axes=([1], [0]))
        return np.moveaxis(z.reshape(32, 45, 32), 1, 2)
    u = h.transpose(1, 2, 0).reshape(1440, 32)
    z = np.tensordot(C_MF, u, axes=([1], [0]))
    return np.moveaxis(z.reshape(32, 45, 32), 1, 2).transpose(1, 0, 2)


def e4_apply(v, opJL=False):
    h = v.reshape(32, 32, 45)
    if opJL:
        return (mf_e4(h, 0, 2) + mf_e4(h, 1, 2)).ravel()
    pairs = (np.tensordot(C_MM, h.reshape(NPAIR, 45), axes=([1], [0]))
             .reshape(32, 32, 45) + mf_e4(h, 0, 2) + mf_e4(h, 1, 2))
    y = (np.tensordot(K_M, h, axes=([1], [0]))
         + np.tensordot(K_M, h, axes=([1], [1])).transpose(1, 0, 2)
         + np.tensordot(K_F, h, axes=([1], [2])).transpose(1, 2, 0)
         + 2.0 * pairs)
    return y.ravel()


V0PIN = np.ones(KERSPACE, dtype=np.complex128) / np.sqrt(KERSPACE)


def derive_kernel():
    """A1a of V373 verbatim: Rayleigh-Ritz inside the Ritz span,
    Casimir-gap selection |th| < 1.0, Gram-orthonormalized basis."""
    op1 = spla.LinearOperator((KERSPACE, KERSPACE), matvec=e4_apply,
                              dtype=np.complex128)
    w1, v1 = spla.eigsh(op1, k=10, which="SA", return_eigenvectors=True,
                        maxiter=600, tol=1e-9, ncv=30, v0=V0PIN)
    OV1 = np.stack([e4_apply(v1[:, j]) for j in range(v1.shape[1])],
                   axis=1)
    B1 = v1.conj().T @ OV1
    B1 = (B1 + B1.conj().T) / 2.0
    th1, Y1 = np.linalg.eigh(B1)
    o1 = np.argsort(np.abs(th1))
    th1, Y1 = th1[o1], Y1[:, o1]
    W1 = v1 @ Y1[:, np.abs(th1) < 1.0]
    G1 = W1.conj().T @ W1
    g1v, g1u = np.linalg.eigh(G1)
    W1 = W1 @ (g1u * g1v ** -0.5) @ g1u.conj().T
    ker = W1.shape[1]
    res = float(np.max(np.abs(np.stack(
        [e4_apply(W1[:, p]) for p in range(ker)], axis=1))))
    JW1 = np.stack([e4_apply(W1[:, p], opJL=True) for p in range(ker)],
                   axis=1)
    D1 = W1.conj().T @ JW1
    D1 = (D1 + D1.conj().T) / 2.0
    leak = float(np.linalg.norm(JW1 - W1 @ D1))
    d1e = np.linalg.eigvalsh(D1)
    return W1, ker, res, d1e, leak


# ---------------- T0 checks ----------------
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
                      "d'inference, 23,6 Go VRAM) jamais visible "
                      "(CUDA_VISIBLE_DEVICES=1 epingle)"
                      % (props["name"], free_b / 2 ** 30,
                         total_b / 2 ** 30))
    except Exception as exc:
        gpu_detail = "cupy present mais runtime KO : %r" % (exc,)
chk("T0-gpu: ordre auteur 2026-11-17 - GPU 1 (RTX 3090) et sa "
    "VRAM pour preserver la RAM hote ; device visible unique avec "
    "VRAM libre >= 20 Go - replay eigsh A1a reste CPU verbatim",
    gpu_ok, detail=gpu_detail)

dev_u = max(float(np.max(np.abs(t @ t.conj().T - np.eye(DIM1))))
            for t in Ts)
hermM = float(np.max(np.abs(K_M - K_M.conj().T)))
hermF = float(np.max(np.abs(K_F - K_F.conj().T)))
chk("T0-coupleurs: V79 epingle - 45 racines T 32x32 unitaires a "
    "<= 1e-12 (max %0.1e), K_M/K_F hermitiens (<= 1e-12: %0.1e / "
    "%0.1e), L adjointes 45x45" % (dev_u, hermM, hermF),
    dev_u <= 1e-12 and hermM <= 1e-12 and hermF <= 1e-12)

W1, KER, RES1, D1E, LEAK1 = derive_kernel()
dev_jl = float(np.max(np.abs(D1E + STRING_CASIMIR)))
ok_replay = (KER == KER_BOOKED and RES1 <= 1e-8 and dev_jl <= 1e-12
             and LEAK1 <= 1e-12)
chk("T0-replay-ker1: noyau ell=1 re-tire in-script (A1a verbatim, "
    "v0 epingle): ker %d == artefact V373 %d, residu %.1e <= 1e-8, "
    "J.L %s == -string_casimir %.0f (npz) a %.1e <= 1e-12, leak "
    "%.1e <= 1e-12" % (KER, KER_BOOKED, RES1, np.round(D1E, 9),
                       STRING_CASIMIR, dev_jl, LEAK1), ok_replay)
rss("noyau1")


# ---------------- witness machinery (purity quartic on CP^1) -------
def alpha_grid(nt, nphi):
    th = np.linspace(0.0, np.pi / 2, nt)
    ph = np.linspace(0.0, 2 * np.pi, nphi, endpoint=False)
    TH, PH = np.meshgrid(th, ph)
    return TH.ravel(), PH.ravel()


def alpha_vec(th, ph):
    return np.stack([np.cos(th), np.sin(th) * np.exp(1j * ph)],
                    axis=-1)


def purity_tensor(F):
    """P[i,j,k,l] such that the cut-reduced purity at alpha is
    conj(a_i) a_j conj(a_k) a_l P[ijkl] - a quartic form evaluated
    EXACTLY. Uses the SMALL side of the flattening: with
    G_ij = F_i^H F_j, tr(G_ij G_kl) = tr(B_jk B_li) for
    B_ij = F_i F_j^H (cyclic trace) - whichever side is smaller."""
    n = len(F)
    mA, mB = F[0].shape
    if mB <= mA:
        S = [[F[i].conj().T @ F[j] for j in range(n)] for i in range(n)]
        side = "F^H F (%d)" % mB
    else:
        S = [[F[i] @ F[j].conj().T for j in range(n)] for i in range(n)]
        side = "F F^H (%d)" % mA
    P = np.zeros((n, n, n, n), dtype=np.complex128)
    for i in range(n):
        for j in range(n):
            for k in range(n):
                for l in range(n):
                    P[i, j, k, l] = (np.trace(S[i][j] @ S[k][l])
                                     if mB <= mA
                                     else np.trace(S[j][k] @ S[l][i]))
    return P, S, side


def purity_at(P, th, ph):
    A = alpha_vec(np.atleast_1d(th), np.atleast_1d(ph))
    p = np.einsum("...i,...j,...k,...l,ijkl->...", A.conj(), A,
                  A.conj(), A, P, optimize=True)
    return np.real(p)


def polish(P, th0, ph0):
    def obj(x):
        th = min(max(x[0], 0.0), np.pi / 2)
        ph = x[1] % (2 * np.pi)
        return float(purity_at(P, th, ph)[0])
    r = minimize(obj, [th0, ph0], method="Nelder-Mead",
                 options={"xatol": 1e-14, "fatol": 1e-16,
                          "maxiter": 800})
    return min(obj([th0, ph0]), float(r.fun)), \
        (min(max(r.x[0], 0.0), np.pi / 2), r.x[1] % (2 * np.pi))


def witness_cut(F, label):
    P, S, side = purity_tensor(F)
    TH, PH = alpha_grid(KGRID_T, KGRID_P)
    pur = purity_at(P, TH, PH)
    bad = int(np.sum(pur > 1.0 + 1e-9))
    order = np.argsort(pur)
    cands = order[:3]
    results = []
    for c in cands:
        pmin, (ths, phs) = polish(P, float(TH[c]), float(PH[c]))
        results.append((pmin, ths, phs))
    p_s, th_s, ph_s = min(results, key=lambda x: x[0])
    if p_s > float(pur[order[0]]) + 1e-15:  # polish must not lose
        p_s, th_s, ph_s = float(pur[order[0]]), float(TH[order[0]]), \
            float(PH[order[0]])
    a = alpha_vec(np.array([th_s]), np.array([ph_s]))[0]
    M = sum(a[i] * F[i] for i in range(len(F)))
    sv = np.linalg.svd(M, compute_uv=False)
    s21 = float(sv[1] / sv[0]) if sv[0] > 0 else float("inf")
    rng = np.random.default_rng(448)
    worst_psd = 0.0
    for _ in range(200):
        x = rng.normal(size=len(F)) + 1j * rng.normal(size=len(F))
        x /= np.linalg.norm(x)
        rho = sum(np.conj(x[i]) * x[j] * S[i][j]
                  for i in range(len(F)) for j in range(len(F)))
        worst_psd = max(worst_psd, float(-np.linalg.eigvalsh(rho).min()))
    cls = ("factorisable" if s21 <= 1e-12
           else "QUASI" if s21 <= 1e-9 else "aucun-produit")
    row = {"cut": label, "flatten_side": side,
           "min_purity": p_s, "theta_star": th_s,
           "phi_star": ph_s, "sigma2_over_sigma1": s21,
           "class": cls, "worst_psd_dev": worst_psd,
           "purity_range_cp1": [float(pur.min()), float(pur.max())],
           "n_bad_purity_pts": bad}
    log("witness %s: min purity %.12f (theta=%.5f phi=%.5f) "
        "sigma2/sigma1=%.3e range_CP1=[%.6f ; %.6f] -> %s"
        % (label, p_s, th_s, ph_s, s21, pur.min(), pur.max(), cls))
    return row


rowA = witness_cut([W1[:, i].reshape(NPAIR, DIML)
                    for i in range(KER)], "paire|liaison (1024|45)")
rowB = witness_cut([W1[:, i].reshape(DIM1, DIM2 * DIML)
                    for i in range(KER)],
                   "matiere1|(matiere2,liaison) (32|1440)")

chk("W-coupure-paire-liaison: temoin de purete sur la sphere unite "
    "entiere du noyau (CP^1, quartique exacte tr(G_ij G_kl), grille "
    "%d x %d + polish 3 points): min purity %.12f, sigma2/sigma1 "
    "%.3e -> %s; calcul propre: PSD >= -1e-10 sur 200 echantillons "
    "epingles (worst %0.1e), purete > 1+1e-9 en %d pts"
    % (KGRID_T, KGRID_P, rowA["min_purity"], rowA["sigma2_over_sigma1"],
       rowA["class"], rowA["worst_psd_dev"], rowA["n_bad_purity_pts"]),
    rowA["worst_psd_dev"] <= 1e-10 and rowA["n_bad_purity_pts"] == 0)

chk("W-coupure-m1-paire: idem coupure matiere1|(matiere2,liaison): "
    "min purity %.12f, sigma2/sigma1 %.3e -> %s (PSD %0.1e, pts "
    "hors garde %d)" % (rowB["min_purity"], rowB["sigma2_over_sigma1"],
                        rowB["class"], rowB["worst_psd_dev"],
                        rowB["n_bad_purity_pts"]),
    rowB["worst_psd_dev"] <= 1e-10 and rowB["n_bad_purity_pts"] == 0)

# ---------------- PPT consignee (DONNEE, jamais porte) -------------
rss("temoins")
# rho_12(alpha) = conj(a_i) a_j H_ij, H_ij[(a,b),(d,e)] =
#   sum_l w_i[a,b,l] conj(w_j[d,e,l]); le rang de rho_12 est le
#   rang de Schmidt de w(1024|45) (jusqu'a 45, pas 2 - la
#   flattening d'un seul vecteur de noyau est deja rang 45, consigne
#   par le datum purity_range du W-coupure); la transposition
#   partielle échange les indices de matiere2 : PT(H)[(a,b),(d,e)]
#   = H[(a,e),(d,b)].
H4 = [np.einsum("abl,del->abde", W1[:, i].reshape(32, 32, 45),
                W1[:, j].reshape(32, 32, 45).conj())
      for i in range(2) for j in range(2)]
HM = [h.reshape(NPAIR, NPAIR) for h in H4]
# ADDENDA auteur : les 4 blocs PT (4 x 16 Mo) vivent en VRAM du
# GPU 1 - plus de RSS hote pour la PPT (GPU 0 du moteur jamais
# visible, CUDA_VISIBLE_DEVICES=1 epingle en tete)
if cp is not None:
    MP4 = [cp.asarray(h.transpose(0, 3, 2, 1).reshape(NPAIR,
                                                      NPAIR))
           for h in H4]
else:
    MP4 = [h.transpose(0, 3, 2, 1).reshape(NPAIR, NPAIR)
           for h in H4]


def pt_min_at(th, ph):
    a = alpha_vec(np.array([th]), np.array([ph]))[0]
    c00 = float(abs(a[0]) ** 2)
    c11 = float(abs(a[1]) ** 2)
    c01 = complex(np.conj(a[0]) * a[1])
    S = MP4[0] * c00
    S += MP4[1] * c01
    S += MP4[2] * np.conj(c01)
    S += MP4[3] * c11
    S = (S + S.conj().T) * 0.5
    if cp is not None:
        # cuSOLVER syevd sur device : spectre hermitien complet
        # (deterministe, memoire VRAM reusee par le mempool cupy)
        return float(cp.linalg.eigvalsh(S)[0])
    return float(np.linalg.eigvalsh(S)[0])


THp, PHp = alpha_grid(PPT_T, PPT_P)
pt_vals = np.array([pt_min_at(t, p) for t, p in zip(THp, PHp)])
orderp = np.argsort(pt_vals)
best3 = orderp[:3]
pols = []
for c in best3:
    def objp(x):
        return pt_min_at(min(max(x[0], 0.0), np.pi / 2),
                         x[1] % (2 * np.pi))
    r = minimize(objp, [THp[c], PHp[c]], method="Nelder-Mead",
                 options={"xatol": 1e-10, "fatol": 1e-12,
                          "maxiter": 60})
    pols.append(min(float(pt_vals[c]), float(r.fun)))
pt_min = float(min(pols))
a_m = alpha_vec(np.array([THp[best3[0]]]),
                np.array([PHp[best3[0]]]))[0]
rho12 = sum(np.conj(a_m[i]) * a_m[j] * HM[2 * i + j]
            for i in range(2) for j in range(2))
hyd = float(np.max(np.abs(rho12 - rho12.conj().T)))
trd = abs(float(np.real(np.trace(rho12))) - 1.0)
ppt_sign = ("NPT (intrification certifiee des deux bouts de "
            "matiere)" if pt_min < -1e-9
            else "PPT (separabilite indécidable par ce seul temoin)")
chk("W-ppt-consignee: etat reduit rho_12 (32x32, rang de Schmidt "
    "jusqu'a 45 - consigne par la purete), "
    "coupure matiere1|matiere2 - transposition partielle 1024x1024 "
    "grille %d x %d + polish 3 points : autovalor min %.3e => %s "
    "(DONNEE CONSIGNEE, jamais porte) ; hygiene: hermitecite "
    "%0.1e <= 1e-10, |trace-1| %0.1e <= 1e-10"
    % (PPT_T, PPT_P, pt_min, ppt_sign, hyd, trd),
    hyd <= 1e-10 and trd <= 1e-10)
del MP4
if cp is not None:
    cp.get_default_memory_pool().free_all_blocks()
rss("ppt")

# ---------------- determinisme ----------------
rss("avant-determinisme")
W1b, KERb, RES1b, D1Eb, LEAK1b = derive_kernel()
rss("noyau2")
# norm(spectral) de la difference de projecteurs de rang 2 :
# identite exacte ||P - Q||_2 = ||W1 - W1b (W1b^H W1)||_2 (residu
# de W1 hors du span de W1b) - former P et Q couterait 46080^2
# complexes = 34 Go (OOM consigne au smoke), et la voie
# sqrt(1 - sigma_min^2) sur le Gram 2x2 perd la moitie de la
# mantisse par cancellation (3,3e-08 = sqrt(eps) consigne au
# smoke alors que le noyau rejoue est identique a 4e-15 de
# residu)
ovl = W1b.conj().T @ W1
Mres = W1 - W1b @ ovl
devproj = float(np.sqrt(max(0.0, np.linalg.eigvalsh(
    Mres.conj().T @ Mres)[-1])))
rowAb = witness_cut([W1b[:, i].reshape(NPAIR, DIML)
                     for i in range(KERb)], "DET-PAIR")
rowBb = witness_cut([W1b[:, i].reshape(DIM1, DIM2 * DIML)
                     for i in range(KERb)], "DET-M1")
det_ok = (devproj <= 1e-12 and KERb == KER
          and abs(rowAb["min_purity"] - rowA["min_purity"]) <= 1e-12
          and abs(rowBb["min_purity"] - rowB["min_purity"]) <= 1e-12)
chk("W-determinisme: double derivation eigsh (v0 epingle) - projets "
    "de noyau identiques a %0.1e <= 1e-12, puretes minimales "
    "rejouees identiques a %0.1e / %0.1e <= 1e-12"
    % (devproj, abs(rowAb["min_purity"] - rowA["min_purity"]),
       abs(rowBb["min_purity"] - rowB["min_purity"])), det_ok)

# ---------------- datum-audit ----------------
src_txt = open(os.path.join(
    HERE, "V448_entangling_kernel_witness.py")).read()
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
chk("datum-audit: %d codons (>= 9 chiffres) de COEF (V411), REQ_DEF "
    "(calcule), DEF_CERT (V392), feuille du cinquieme (V394) et "
    "bornes de l'intervalle V436 : ZERO litterale dans la source - "
    "le temoin ne regarde pas la porte G2" % len(codons), not hits,
    detail="hits=%s" % hits)

# ---------------- chance ----------------
s21_min_obs = min(rowA["sigma2_over_sigma1"], rowB["sigma2_over_sigma1"])
chk("chance: E_false = 0 consigne - temoin de RANG ENTIER, aucune "
    "cible continue ; le seul continu (sigma2/sigma1, observe min "
    "%.3e sur les deux coupures) n'est la cible d'aucun reglage "
    "- la porte 1e-9 n'est le cadran de rien" % s21_min_obs, True,
    detail="E_false = 0 consigne (pattern V444)")

# ---------------- verdict ----------------
guards_ok = all(c["ok"] for c in checks)
classes = [rowA["class"], rowB["class"]]
if not guards_ok:
    status, okV = "MACHINERY-BROKEN", False
elif "factorisable" in classes:
    status, okV = "KERNEL-SEPARABLE", True
elif "QUASI" in classes:
    status, okV = "QUASI-PRODUIT-NEAR", True
else:
    status, okV = "KERNEL-ENTANGLANT-AUCUN-PRODUIT", True

data["kernel"] = {"ker": KER, "res": RES1,
                  "jl": [float(x) for x in D1E], "leak": LEAK1,
                  "ker_booked_artifact": KER_BOOKED,
                  "string_casimir_npz": STRING_CASIMIR,
                  "space": "C^32 (x) C^32 (x) C^45 (46080)"}
data["witness"] = {"grid": [KGRID_T, KGRID_P],
                   "ppt_grid": [PPT_T, PPT_P],
                   "cut_pair_link": rowA, "cut_m1": rowB,
                   "ppt_min_eig": pt_min, "ppt_sign": ppt_sign}
data["determinism"] = {"proj_dev": devproj}
data["memory"] = {"rss_peaks_mb": RSS_PEAKS,
                  "host_note": "moteur d'inference Strata ~53 Go "
                               "RSS + 23,6 Go VRAM GPU 0 (jamais "
                               "visible) ; scope systemd "
                               "MemoryMax dur, MemorySwapMax=0, "
                               "nice 19, BLAS 1 fil ; PPT en VRAM "
                               "GPU 1 (ordre auteur 2026-11-17)"}
data["chance"] = {"E_false": 0.0,
                  "sigma2_over_sigma1_min_obs": s21_min_obs}
data["verdict_tree"] = {
    "KERNEL-ENTANGLANT-AUCUN-PRODUIT": "aucun etat factorise dans "
    "le noyau de contact certifie sur les deux coupures : "
    "l'algebre certifiee FORCE l'intrication de la liaison (datum "
    "structurel ligne V97/V384 ; le probleme ouvert de V384 reste "
    "OUVERT ; AUCUN claim, papier NON touche)",
    "KERNEL-SEPARABLE": "un etat produit existe dans le noyau "
    "(theta*, phi* consignees) : l'algebre ne force pas "
    "l'intrication ; papier NON touche",
    "QUASI-PRODUIT-NEAR": "quasi-produit consigne sans claim, "
    "arret au pli, tribunal reserve (pattern V433/V437)",
    "MACHINERY-BROKEN": "une garde de rejou est tombee"}


def dump(status, ok):
    out = {"id": "V448_entangling_kernel_witness", "tier": 1,
           "suite": 313,
           "status": ["done", "done", "done",
                      "broken" if status == "MACHINERY-BROKEN"
                      else "okV"],
           "paper": False, "verdict": status,
           "gpu_backend": ("GPU 1 RTX 3090 epingle (cuSOLVER pour "
                           "l'assemblage PT + autovalor PPT) ; "
                           "replay eigsh A1a CPU numpy/scipy "
                           "verbatim - ordre auteur ADDENDA "
                           "2026-11-17"),
           "checks": checks, "pass": ok,
           "ledger_B": {
               "provenance": ("machinerie epinglee : module V79 "
                              "gauged_bond_layer (45 racines 32x32, "
                              "liaisons adjointes 45x45) + A1a de "
                              "V373 (re-derivation ell=1 verbatim) "
                              "; compte de noyau et string_casimir "
                              "LUS des artefacts V373 (json + "
                              "v373_channels.npz) ; genealogie : "
                              "V97 (l'intrication est la couche de "
                              "liaison, pas la cellule partagee), "
                              "V383/V384 (ladder fonctionnel pour "
                              "moteur intrique : probleme nomme "
                              "OUVERT)"),
               "witness_semantics": ("purete quartique exacte sur "
                                     "CP^1 ; produit = rang 1 = "
                                     "purete 1 ; gardes consignees "
                                     "1e-12 (factorisable) et 1e-9 "
                                     "(quasi) ; PPT = DONNEE "
                                     "consignee, jamais porte")},
           "data": data,
           "property": "structural entanglement witness on the "
                       "certified ell=1 contact kernel: "
                       "product-state search over the whole unit "
                       "sphere of the 2-dim kernel, two cuts, PPT "
                       "consigned; no gate touched, paper "
                       "untouched"}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    np.savez_compressed(os.path.join(
        resdir, "v448_W1_%s" % ("smoke" if SMOKE else "official")),
        W1=W1)
    name = ("v448_entangling_kernel_witness%s.json"
            % ("_smoke" if SMOKE else ""))
    with open(os.path.join(resdir, name), "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    log("%s" % status)


chk("VERDICT: %s - papier NON touche, portes G2 non evaluees"
    % status, okV, detail=status)
dump(status, okV)
if SMOKE:
    log("DEV-SMOKE complete: status %s dumpue en _smoke.json, NON "
        "officiel" % status)
sys.exit(0 if okV else 1)
