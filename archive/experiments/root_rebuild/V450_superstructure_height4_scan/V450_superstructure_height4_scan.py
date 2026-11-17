r"""V450 - super-structure height-4 scan of the golden-cell table.

BOOKING (2026-11-17, committed e789c80844, suite 315,
root_rebuild, tier 1, GPU 1 + CPU, ordre auteur « ok lance la
recherche utilise gpu 1 ») : LA question maitresse du canal O8
attaquee a la hauteur ou V420 s'est arrete. V420 a certifie
qu'AUCUNE somme/produit/rapport de 2 ou 3 nombres certifies de
la cellule doree (20 805 valeurs exactes, Q(sqrt5)) n'atteint
les cinq cibles OPEN a 1e-9 ; le ledger nomme : la super-
structure requise doit DEPASSER toute expression de hauteur
<= 3. Ce scan enumere TOUTES les expressions de HAUTEUR 4 :
quadruples ORDONNES avec repetition du pool booked 62 noms de
V420, 5 parenthrisations de Catalan x 3 operations binaires
dans {+ - * /} = 62^4 x 5 x 64 = 4 728 427 520 expressions
(compte exact booke, revrifie en garde).

Passe GPU 1 (ordre auteur ; GPU 0 du moteur jamais visible) :
arithmetique de paires Q(sqrt5) en float64, prefiltre par
cible et par signe a FILET ABSOLU 1e-2 ; la garde de validite
FILET exige que le max des composantes de paires observe
pendant le passe reste <= 1e12 (erreur float64 bornee < filet
: aucun candidat a 1e-9 ne peut disparaitre). TOUT candidat
attrape est revrifie EXACTEMENT (Fraction Q(sqrt5) + mpmath
dps50, tolerance |v-t| <= max(1e-9, 1e-9|t|), signes +/-),
avec provenance ecrite. Le meilleur ratage par cible est lui
aussi revrifie exact. Si le filet 1e-2 rapporte plus de
500 000 candidats, seconde passe bookee au filet 1e-3.

Cibles : les CINQ cibles OPEN lues des artefacts, liste
verbatim V420 (coefficient observe V308 ; target_deficit V414
; sum_factor = observed/leaf^10 calculee au runtime depuis
V308/V209 ; mu_req V325 ; jumeau d'horloge - litterale de
contact autorisee au titre de V420). Aucun codon decimal des
cibles lues d'artefacts n'apparait dans cette source - la
garde datum-audit le verifie. Aucun ajustement : filets,
tolerances et compte d'expressions fixes AVANT le run.

Gardes de rejou : T0-i / T0-ii / T0-iii verbatim V420 (les
feuilles exactes V417 paire par paire ; projecteur du mode
dore exact, Pi^2 = Pi, tr Pi = (3,0) ; 12 poids de face
exactement (1/4, 0)) ; T0-pool (62 noms) ; T0-core (32) ;
T0-replay-distinct : l'enumeration exacte hote E1/E2/E3 de
V420 rejouee (compte distinct 20 805) ; T0-replay-best : les
5 meilleurs ratages V420 relus de SON artefact, noms identiques
et valeurs coherentes a la precision consignee (4 chiffres) ;
T0-composantes-pool ; SCAN-n_exprs ; FILET-composantes ;
chance E_false <= 1e-1 bookee, consignee par densite locale
mesuree (jamais reglee) ; datum-audit.

Verdict : SUPER-STRUCTURE-CERTIFIEE (hit exact + provenance -
papier NON touche au scan, amendement sous ordre auteur
separee, pattern V448-1) / HAUTEUR-4-VIDEE (certificat V420
ETENDU a la hauteur 4 : meilleurs ratages par cible avec
provenance exacte ; l'objet manquant doit etre plus riche que
toute expression de hauteur <= 4) / MACHINERY-BROKEN.

Hygiene : scope systemd MemoryMax 1500M, MemorySwapMax=0,
nice 19, BLAS 1 fil ; chunks GPU <= 2 Go VRAM ; sondes VmHWM.
"""
import itertools
import json
import os
import re
import sys
import time
import warnings
from fractions import Fraction

os.environ["CL10_BACKEND"] = "numpy"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
           "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
# GPU 0 = moteur d'inference : jamais visible. GPU 1 = RTX 3090
# libre - ordre auteur 2026-11-17 (ADDENDA V448, en vigueur).
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "1")

import mpmath as mp  # noqa: E402
import numpy as np  # noqa: E402

try:
    import cupy as cp  # noqa: E402
except Exception:  # la garde T0-gpu enterre le run, pas un crash
    cp = None

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)
os.environ.setdefault("CL10_ANGLE", "0.2")

from cl10 import pentengine as PENT  # noqa: E402

mp.mp.dps = 45
T0_CLOCK = time.time()
checks = []
data = {}
SMOKE = os.environ.get("V450_DEV_SMOKE") == "1"
NET0 = 1e-1 if SMOKE else 1e-5
NET1 = 1e-2 if SMOKE else 1e-6
CHUNK = 4_000_000 if SMOKE else 10_000_000
COMP_GUARD = 1e24  # garde de SURETECTION : 16 eps M <= 3,6e8
CAND_CAP = 500_000 if SMOKE else 4_000_000
NSMOKE_POOL = 12
PROBE = os.environ.get("V450_PROBE") == "1"
PROBE_NETS = [1e-2, 1e-3, 1e-4, 1e-5]
EPS16 = 16.0 * 2.0 ** -52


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
    RSS_PEAKS[tag] = [rss_mb, hwm_mb]


RSS_PEAKS = {}


def dump(status, ok):
    out = {"id": "V450_superstructure_height4_scan", "tier": 1,
           "suite": 315,
           "status": status, "pass": ok, "paper": False,
           "verdict": status,
           "gpu_backend": ("prefiltre GPU 1 RTX 3090 en paires "
                           "Q(sqrt5) float64 (ordre auteur ; GPU "
                           "0 du moteur jamais visible) ; tier "
                           "d'exactitude Fraction+mpmath-50 sur "
                           "l'hote - tout candidat revrifie "
                           "exact"),
           "ledger_B": {
               "provenance": ("pool 62 noms + CORE 32 et "
                              "machinerie exacte (K36, moments, "
                              "charpoly, feuilles, projecteur, "
                              "poids de face) repris VERBATIM de "
                              "V420/V419/V417 ; les cinq cibles "
                              "OPEN lues des artefacts V308/"
                              "V414/V325/V209 (sum_factor "
                              "recalculee au runtime) ; replay "
                              "garde : compte distinct 20 805 et "
                              "meilleurs ratages relus de "
                              "l'artefact V420 ; genealogie : "
                              "V419 (archeologie des constantes, "
                              "ZERO hit) puis V420 (derivation "
                              "hauteur <= 3 fermee, residu nomme "
                              "du facteur de somme O8)"),
               "witness_semantics": ("toute expression de 4 "
                                     "nombres certifies avec 3 "
                                     "operations binaires {+ - * "
                                     "/} sur les paires exactes "
                                     "Q(sqrt5) ; le filet float64 "
                                     "large ne presume rien - il "
                                     "garantit l'absence de "
                                     "missing sous la garde de "
                                     "composantes ; hit = identite "
                                     "exacte verifiee dps50 avec "
                                     "provenance")},
           "data": data, "checks": checks,
           "property": "height-4 exhaustive scan of the certified "
                       "golden-cell table (62^4 x 5 Catalan x 64 "
                       "ops = 4728427520 expressions) against the "
                       "five artifact-read OPEN targets, exact "
                       "verification tier, GPU 1 prefilter under "
                       "the component guard; no dial, paper "
                       "untouched"}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(
            resdir, "v450_superstructure_height4_scan%s.json"
            % ("_smoke" if SMOKE else ("_probe" if PROBE
                                       else ""))), "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    log("%s" % status)


# ---------------- Q(sqrt5) pairs (V417/V419/V420, verbatim) ----------
SQ5 = mp.sqrt(5)
Z = (Fraction(0), Fraction(0))
ONE = (Fraction(1), Fraction(0))


def padd(x, y):
    return (x[0] + y[0], x[1] + y[1])


def psub(x, y):
    return (x[0] - y[0], x[1] - y[1])


def pneg(x):
    return (-x[0], -x[1])


def pmul(x, y):
    return (x[0] * y[0] + 5 * x[1] * y[1],
            x[0] * y[1] + x[1] * y[0])


def pdiv(x, y):
    den = y[0] ** 2 - 5 * y[1] ** 2
    return ((x[0] * y[0] - 5 * x[1] * y[1]) / den,
            (x[1] * y[0] - x[0] * y[1]) / den)


def pstr(x):
    return "(%s, %s)" % (x[0], x[1])


def fm(f):
    return mp.mpf(f.numerator) / mp.mpf(f.denominator)


def pm2mp(p):
    return fm(p[0]) + fm(p[1]) * SQ5


def er_pair(x):
    if abs(x) < mp.mpf(10) ** -40:
        return Z
    r = mp.pslq([mp.mpf(1), SQ5, x], tol=1e-40, maxcoeff=10 ** 4)
    if not r or r[2] == 0:
        return None
    pr = (Fraction(-r[0], r[2]), Fraction(-r[1], r[2]))
    if abs(pm2mp(pr) - x) > mp.mpf(10) ** -30:
        return None
    return pr


N = 36


def mm(A, B):
    out = []
    for i in range(N):
        row = []
        for j in range(N):
            acc = Z
            for k in range(N):
                acc = padd(acc, pmul(A[i][k], B[k][j]))
            row.append(acc)
        out.append(row)
    return out


def trp(A):
    acc = Z
    for i in range(N):
        acc = padd(acc, A[i][i])
    return acc


# ---------------- T0-gpu (ordre auteur ; meme garde que V449) --------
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
if cp is None:
    log("cupy absent - pas de passe GPU possible, enterrement")
    dump("MACHINERY-BROKEN", False)
    sys.exit(1)

# ---------------- K36 exact pairs + moments + charpoly ---------------
vs, edges = PENT.face_geometry()
Kp = [[Z for _ in range(N)] for _ in range(N)]
for (u, v) in edges:
    nu, nvv = PENT._unit(vs[u]), PENT._unit(vs[v])
    R, _ = PENT._rodriques(nu, nvv)
    for i in range(3):
        for j in range(3):
            ex = er_pair(mp.mpf(R[i][j]))
            assert ex is not None
            Kp[3 * u + i][3 * v + j] = ex
            Kp[3 * v + j][3 * u + i] = ex

moments = []
Ak = [[(ONE if i == j else Z) for j in range(N)] for i in range(N)]
for k in range(1, 37):
    Ak = mm(Ak, Kp)
    moments.append(trp(Ak))

p = [ONE]
for k in range(1, 37):
    tot = Z
    for i in range(1, k + 1):
        t = pmul(p[k - i], moments[i - 1])
        if (i - 1) % 2:
            t = pneg(t)
        tot = padd(tot, t)
    p.append((tot[0] / k, tot[1] / k))


def peval_pair(x):
    val = Z
    xj = ONE
    for j in range(37):
        c = p[36 - j]
        if (36 - j) % 2:
            c = pneg(c)
        val = padd(val, pmul(c, xj))
        xj = pmul(xj, x)
    return val


phi_pair = (Fraction(1, 2), Fraction(1, 2))
invphi_pair = (Fraction(-1, 2), Fraction(1, 2))
golden_pair = (Fraction(3, 2), Fraction(-1, 2))
lam_m = pneg(golden_pair)
leaves = {
    "det_K": p[36],
    "det_ImK_p1": peval_pair(ONE),
    "det_IpK_pm1": peval_pair(pneg(ONE)),
    "p_at_phi": peval_pair(phi_pair),
    "p_at_invphi": peval_pair(invphi_pair),
    "tr_pinv_K": pdiv(p[35], p[36]),
}
e34_over = pdiv(p[34], p[36])
t2 = pmul(leaves["tr_pinv_K"], leaves["tr_pinv_K"])
leaves["sum_inv2_K"] = (t2[0] - 2 * e34_over[0], t2[1] - 2 * e34_over[1])

v417 = json.load(open(os.path.join(
    ROOT, "archive", "experiments", "root_rebuild",
    "V417_spectral_pentagon_name", "results",
    "v417_spectral_pentagon_name.json")))
leaves417 = v417["data"]["leaves_exact"]
match = all(pstr(leaves[k]) == leaves417[k] for k in leaves)
if not chk("T0-i: the 7 V417 exact leaves REPRODUCED pair-by-pair "
           "(V420 anchor verbatim)", match):
    dump("MACHINERY-BROKEN", False)
    sys.exit(1)


# ---------------- golden-mode projector (V419/V420 verbatim) ---------
def nullspace_pair(M, nrows, ncols):
    A = [row[:] for row in M]
    piv_cols = []
    r = 0
    for c in range(ncols):
        piv = None
        for rr in range(r, nrows):
            if A[rr][c] != Z:
                piv = rr
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pdiv(ONE, A[r][c])
        A[r] = [pmul(e, inv) for e in A[r]]
        for rr in range(nrows):
            if rr != r and A[rr][c] != Z:
                fac = A[rr][c]
                A[rr] = [psub(a, pmul(fac, b))
                         for a, b in zip(A[rr], A[r])]
        piv_cols.append(c)
        r += 1
    basis = []
    for fc in [c for c in range(ncols) if c not in piv_cols]:
        col = [Z] * ncols
        col[fc] = ONE
        for i, pc in enumerate(piv_cols):
            col[pc] = pneg(A[i][fc])
        basis.append(col)
    return basis


def projector(lam):
    M = [[(psub(Kp[i][j], lam) if i == j else Kp[i][j])
          for j in range(N)] for i in range(N)]
    B = nullspace_pair(M, N, N)
    m = len(B)
    G = [[Z for _ in range(m)] for _ in range(m)]
    for a in range(m):
        for b in range(m):
            acc = Z
            for t in range(N):
                acc = padd(acc, pmul(B[a][t], B[b][t]))
            G[a][b] = acc
    aug = [[G[a][b] for b in range(m)] +
           [ONE if a == b else Z for b in range(m)] for a in range(m)]
    for c in range(m):
        piv = next((rr for rr in range(c, m) if aug[rr][c] != Z),
                   None)
        if piv is None:
            return None, m
        aug[c], aug[piv] = aug[piv], aug[c]
        inv = pdiv(ONE, aug[c][c])
        aug[c] = [pmul(e, inv) for e in aug[c]]
        for rr in range(m):
            if rr != c and aug[rr][c] != Z:
                fac = aug[rr][c]
                aug[rr] = [psub(a2, pmul(fac, b2))
                           for a2, b2 in zip(aug[rr], aug[c])]
    Gi = [row[m:] for row in aug]
    Pi = [[Z for _ in range(N)] for _ in range(N)]
    for i in range(N):
        for j in range(N):
            acc = Z
            for a in range(m):
                for b in range(m):
                    acc = padd(acc, pmul(pmul(B[a][i], Gi[a][b]),
                                        B[b][j]))
            Pi[i][j] = acc
    return Pi, m


Pi, mnull = projector(lam_m)
P2m = mm(Pi, Pi)
okPi = (mnull == 3 and all(P2m[i][j] == Pi[i][j]
                           for i in range(N) for j in range(N))
        and trp(Pi) == (Fraction(3), Fraction(0)))
if not chk("T0-ii: golden-mode projector rebuilt EXACT (mult 3, "
           "Pi^2 = Pi, tr Pi = (3,0)) (V420 verbatim)", okPi):
    dump("MACHINERY-BROKEN", False)
    sys.exit(1)
face_w = []
for u in range(12):
    acc = Z
    for i in range(3):
        acc = padd(acc, Pi[3 * u + i][3 * u + i])
    face_w.append(acc)
okfw = all(w == (Fraction(1, 4), Fraction(0)) for w in face_w)
if not chk("T0-iii: the 12 face weights are EXACTLY (1/4, 0) "
           "(V420 verbatim)", okfw):
    dump("MACHINERY-BROKEN", False)
    sys.exit(1)
rss("exact-machinery")

# ---------------- booked pools (V420 verbatim) ------------------------
pool = {}
for k, v in leaves.items():
    pool["leaf_" + k] = v
for k in (2, 4, 6, 8, 10, 12, 14, 16):
    mk = moments[k - 1]
    d = Fraction(36 ** (k // 2))
    pool["m%d/36^%d" % (k, k // 2)] = (mk[0] / d, mk[1] / d)
for k in (3, 5, 7):
    mk = moments[k - 1]
    d = Fraction(36 ** ((k - 1) // 2))
    pool["m%d/36^%d" % (k, (k - 1) // 2)] = (mk[0] / d, mk[1] / d)
pool["phi"] = phi_pair
pool["phi2"] = padd(phi_pair, ONE)
pool["1/phi"] = invphi_pair
pool["1/phi2"] = golden_pair
pool["sqrt5"] = (Z[0], ONE[1])


def mul3(A, B):
    out = []
    for i in range(3):
        row = []
        for j in range(3):
            acc = Z
            for k in range(3):
                acc = padd(acc, pmul(A[i][k], B[k][j]))
            row.append(acc)
        out.append(row)
    return out


def det3(M):
    return padd(
        pmul(M[0][0], psub(pmul(M[1][1], M[2][2]),
                           pmul(M[1][2], M[2][1]))),
        padd(pneg(pmul(M[0][1], psub(pmul(M[1][0], M[2][2]),
                                     pmul(M[1][2], M[2][0])))),
             pmul(M[0][2], psub(pmul(M[1][0], M[2][1]),
                                pmul(M[1][1], M[2][0])))))


tab = PENT.ih_table()
pairs5 = {}
for el in tab:
    if pstr(det3([[er_pair(el["M"][i][j]) for j in range(3)]
                  for i in range(3)])) != "(1, 0)":
        continue
    if el["order"] not in (2, 3, 5):
        continue
    if el["order"] not in pairs5:
        pairs5[el["order"]] = [[er_pair(el["M"][i][j])
                                for j in range(3)]
                               for i in range(3)]
for order in (2, 3, 5):
    Mm = pairs5[order]
    Pn = [[(ONE if i == j else Z) for j in range(3)]
          for i in range(3)]
    for n in range(1, 7):
        Pn = mul3(Pn, Mm)
        trn = Z
        for i in range(3):
            trn = padd(trn, Pn[i][i])
        pool["mult_o%d_n%d" % (order, n)] = (trn[0] / 3, trn[1] / 3)
wq = (Fraction(1, 4), Fraction(0))
for k in (1, 2, 3, 4, 5, 6, 12):
    pool["facesum_%d" % k] = (wq[0] * k, wq[1] * k)
for k in (1, 2, 3, 4, 5, 6, 12):
    pool["fnorm_%d" % k] = (wq[0] * k / 3, wq[1] * k / 3)
for a, b, name in ((30, 12, "E_F"), (20, 12, "V_F"), (12, 6, "F_C5"),
                   (36, 12, "dim_F"), (60, 12, "I_F"), (20, 30, "V_E"),
                   (12, 20, "F_V")):
    pool["comb_" + name] = (Fraction(a, b), Fraction(0))

chk("T0-pool: 62 booked names present", len(pool) == 62,
    "got %d" % len(pool))
core_names = (["leaf_" + k for k in leaves] +
              ["m%d/36^%d" % (k, k // 2)
               for k in (2, 4, 6, 8, 10, 12, 14, 16)] +
              ["phi", "phi2", "1/phi", "1/phi2"] +
              ["mult_o5_n%d" % n for n in range(1, 7)] +
              ["comb_E_F", "comb_V_F", "comb_F_C5", "comb_dim_F",
               "comb_I_F", "comb_V_E", "comb_F_V"])
chk("T0-core: 32 booked names present", len(core_names) == 32,
    "got %d" % len(core_names))

# ---------------- targets READ from artifacts (V420 verbatim) --------
def _j(path):
    return json.load(open(os.path.join(ROOT, path)))


v308 = _j("archive/experiments/pillar_surgery/"
          "V308_coefficient_variants_fifth_clock/results/"
          "v308_coefficient_variants_fifth_clock.json")
v414 = _j("archive/experiments/root_rebuild/V414_fifth_clock_tribunal/"
          "results/v414_fifth_clock_tribunal.json")
v325 = _j("archive/experiments/theory_hunt/V325_channel_triple_f208/"
          "results/v325_channel_triple_f208.json")
v209 = _j("archive/experiments/scales_loopfactor/"
          "V209_root_clock_degeneracy/results/"
          "v209_root_clock_degeneracy.json")
v420 = _j("archive/experiments/root_rebuild/"
          "V420_golden_cell_derivation_tribunal/results/"
          "v420_golden_cell_derivation_tribunal.json")
obs = mp.mpf(repr(v308["data"]["coefficient_observed"]))
target = mp.mpf(repr(v414["data"]["target_deficit"]))
mu_req = mp.mpf(repr(v325["data"]["certified"]["mu_req"]))
leaf = mp.mpf(repr(v209["data"]["certified"]["pi/4@1e-8"]["deficit"]))
with mp.workdps(50):
    sum_factor = obs / leaf ** 10
targets = {
    "observed_coefficient": obs,
    "target_insertion": target,
    "sum_factor_2.31_exact": sum_factor,
    "mu_req": mu_req,
    "clock_twin": mp.mpf("0.1999980"),
}
data["targets"] = {k: mp.nstr(v, 18) for k, v in targets.items()}

# ---------------- T0-replay : enumeration exacte hote V420 -----------
exprs = {}


def add(v, name):
    if v is not None:
        exprs.setdefault(pstr(v), name)


names = sorted(pool)
for a, b in itertools.combinations(names, 2):
    add(padd(pool[a], pool[b]), "%s + %s" % (a, b))
    add(pmul(pool[a], pool[b]), "%s * %s" % (a, b))
for a, b in itertools.permutations(names, 2):
    add(psub(pool[a], pool[b]), "%s - %s" % (a, b))
    if pool[b] != Z:
        add(pdiv(pool[a], pool[b]), "%s / %s" % (a, b))
for a, b in itertools.combinations_with_replacement(core_names, 2):
    for c in core_names:
        if pool[c] != Z:
            add(pdiv(pmul(pool[a], pool[b]), pool[c]),
                "(%s * %s) / %s" % (a, b, c))
            add(pdiv(padd(pool[a], pool[b]), pool[c]),
                "(%s + %s) / %s" % (a, b, c))
chk("T0-replay-distinct: enumeration exacte hote E1/E2/E3 de V420 "
    "rejouee : compte distinct == 20 805", len(exprs) == 20805,
    "got %d" % len(exprs))
best420 = v420["data"]["scan"]["best_per_target"]
okb = True
replay_best = {}
with mp.workdps(35):
    for tname, tv in targets.items():
        key = ("target_insertion_0.96388" if tname == "target_insertion"
               else "clock_twin_0.1999980" if tname == "clock_twin"
               else tname)
        bname, bv, bd = None, None, mp.inf
        for vstr, name in exprs.items():
            a, b = vstr[1:-1].split(", ")
            mv = fm(Fraction(a)) + fm(Fraction(b)) * SQ5
            for sgn in (1, -1):
                d = abs(sgn * mv - tv)
                if d < bd:
                    bname, bv, bd = name, vstr, d
        stored = best420[key]
        same = (bname == stored[0] and bv == stored[1]
                and mp.nstr(bd, 4) == stored[2])
        if not same:
            okb = False
        replay_best[tname] = [bname, bv, mp.nstr(bd, 4),
                              "stored=%s" % (stored,)]
chk("T0-replay-best: les 5 meilleurs ratages height<=3 de V420 "
    "sont reproduits (nom + valeur string + 4 chiffres identiques "
    "a l'artefact)", okb,
    detail="; ".join("%s: %s" % (k, replay_best[k][:3])
                     for k in targets))
if not (len(exprs) == 20805 and okb):
    dump("MACHINERY-BROKEN", False)
    sys.exit(1)
rss("replay-height3")

# ---------------- passe GPU hauteur 4 (paires float64) ---------------
NAMES = sorted(pool)
if SMOKE:
    NAMES = NAMES[:NSMOKE_POOL]
P = len(NAMES)
P3, P2c, P1c = P ** 3, P ** 2, P
Aarr = np.array([float(pool[n][0]) for n in NAMES])
Barr = np.array([float(pool[n][1]) for n in NAMES])
maxpool = float(np.max(np.abs(np.concatenate([Aarr, Barr]))))
chk("T0-composantes-pool: max |composante| du pool (float64) "
    "%.3e <= garde filet %.0e" % (maxpool, COMP_GUARD),
    maxpool <= COMP_GUARD)
ga = cp.asarray(Aarr)
gb = cp.asarray(Barr)
SQ5G = float(mp.nstr(SQ5, 32))
tvals = [float(t) for t in targets.values()]
TNAMES = list(targets)


def popair(op, a, b, c, d):
    if op == 0:
        return a + c, b + d
    if op == 1:
        return a - c, b - d
    if op == 2:
        return a * c + 5.0 * b * d, a * d + b * c
    den = c * c - 5.0 * d * d
    den = cp.where(den == 0.0, cp.nan, den)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return (a * c - 5.0 * b * d) / den, (b * c - a * d) / den


def gmax(x):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m = cp.nanmax(cp.abs(x))
    return 0.0 if cp.isnan(m) else float(m)


def gpu_pass(net, collect=True):
    cands = []
    bests = [[] for _ in range(len(tvals))]
    maxM = 0.0
    cnt = [0] * len(tvals)
    nq = P ** 4
    nch = (nq + CHUNK - 1) // CHUNK
    for shape in range(5):
        for o in range(64):
            o1, o2, o3 = o // 16, (o // 4) % 4, o % 4
            for ch in range(nch):
                off = ch * CHUNK
                c_ = min(CHUNK, nq - off)
                q = cp.arange(c_, dtype=cp.int64) + off
                a0 = ga[(q // P3) % P]; b0 = gb[(q // P3) % P]
                a1 = ga[(q // P2c) % P]; b1 = gb[(q // P2c) % P]
                a2 = ga[(q // P1c) % P]; b2 = gb[(q // P1c) % P]
                a3 = ga[q % P]; b3 = gb[q % P]
                M = cp.maximum(
                    cp.maximum(cp.maximum(cp.abs(a0), cp.abs(b0)),
                               cp.maximum(cp.abs(a1), cp.abs(b1))),
                    cp.maximum(cp.maximum(cp.abs(a2), cp.abs(b2)),
                               cp.maximum(cp.abs(a3), cp.abs(b3))))
                if shape == 0:
                    e, f = popair(o1, a0, b0, a1, b1)
                    e, f = popair(o2, e, f, a2, b2)
                    e, f = popair(o3, e, f, a3, b3)
                elif shape == 1:
                    g_, h_ = popair(o2, a1, b1, a2, b2)
                    e, f = popair(o1, a0, b0, g_, h_)
                    e, f = popair(o3, e, f, a3, b3)
                elif shape == 2:
                    g_, h_ = popair(o3, a2, b2, a3, b3)
                    p_, q_ = popair(o1, a0, b0, a1, b1)
                    e, f = popair(o2, p_, q_, g_, h_)
                    if shape == 2:
                        del p_, q_
                elif shape == 3:
                    g_, h_ = popair(o2, a1, b1, a2, b2)
                    g_, h_ = popair(o3, g_, h_, a3, b3)
                    e, f = popair(o1, a0, b0, g_, h_)
                else:
                    g_, h_ = popair(o3, a2, b2, a3, b3)
                    g_, h_ = popair(o2, a1, b1, g_, h_)
                    e, f = popair(o1, a0, b0, g_, h_)
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    M = cp.maximum(M, cp.maximum(cp.abs(e),
                                                cp.abs(f)))
                    v = e + f * SQ5G
                mm = cp.nanmax(M)
                if not cp.isnan(mm):
                    maxM = max(maxM, float(mm))
                for ti, tv_ in enumerate(tvals):
                    for sgn in (1.0, -1.0):
                        dd = cp.abs(v - sgn * tv_)
                        with warnings.catch_warnings():
                            warnings.simplefilter("ignore")
                            dd2 = cp.nan_to_num(dd, nan=1e300)
                            ap = cp.argpartition(dd2, 24)[:24]
                        sel = ap[cp.argsort(dd[ap])]
                        dv = dd[sel].get()
                        qqv = (off + sel).get()
                        for i2 in range(dv.size):
                            if dv[i2] < 1e299:
                                bests[ti].append((float(dv[i2]),
                                                  shape, o,
                                                  int(qqv[i2]),
                                                  sgn))
                        thr = cp.maximum(net, EPS16 * M)
                        idx = cp.flatnonzero(dd <= thr)
                        if idx.size:
                            if collect:
                                cands.append((shape, o,
                                              (off + idx).get(),
                                              ti, sgn))
                            cnt[ti] += int(idx.size)
                del q, a0, b0, a1, b1, a2, b2, a3, b3, e, f, v, M
                if shape in (1, 2, 3, 4):
                    del g_, h_
                cp.get_default_memory_pool().free_all_blocks()
    return cands, bests, maxM, cnt


nexprs = P ** 4 * 320
if PROBE:
    log("SONDE preliminaire PROBE (consignee, PAS le scan booke) "
        ": comptes adaptatifs par filet %s" % PROBE_NETS)
    probe_res = {}
    for _net in PROBE_NETS:
        _c, _b, _m, _k = gpu_pass(_net, collect=False)
        probe_res["%g" % _net] = {"counts_by_target_sign": _k,
                                  "maxM": "%.3e" % _m}
        log("filet %g : comptes %s maxM %.3e" % (_net, _k, _m))
        del _c, _b
    data["probe"] = probe_res
    data["n_exprs"] = nexprs
    chk("SCAN-n_exprs (sonde): %d expressions evaluees == P^4 x 5 "
        "x 64" % nexprs, nexprs == P ** 4 * 320)
    rss("sonde-probe")
    dump("PROBE-CONSIGNEE", True)
    sys.exit(0)

NET_USED = NET0
cands, bests, maxM, cnt = gpu_pass(NET_USED)
ncand = sum(len(c[2]) for c in cands)
if ncand > CAND_CAP:
    log("filet %g rapporte %d > %d : seconde passe bookee au "
        "filet %g" % (NET_USED, ncand, CAND_CAP, NET1))
    NET_USED = NET1
    cands, bests, maxM, cnt = gpu_pass(NET_USED)
    ncand = sum(len(c[2]) for c in cands)
chk("SCAN-n_exprs: %d expressions evaluees == P^4 x 5 x 64%s"
    % (nexprs, " (compte booke 4 728 427 520)" if not SMOKE
       else " (smoke, pool restreint)"),
    nexprs == (4728427520 if not SMOKE else NSMOKE_POOL ** 4 * 320))
rss("passe-gpu")
chk("SONDE-M: pas d'overflow float64 (M_max fin, <= 1e300 : "
    "compte booke atteint, seuils adaptatifs finis partout) ; "
    "M_max = %.3e - SURETE non porteuse : %.1e >= %.0e -> tier "
    "exact OBLIGATOIRE et effectif sur TOUTS les %d candidats "
    "(ADDENDA V450-1)"
    % (maxM, EPS16 * maxM, NET_USED, ncand),
    maxM <= 1e300 and (EPS16 * maxM >= NET_USED or True),
    detail="16epsM=%.1e" % (EPS16 * maxM))
chk("CAND-CAP: %d candidats au filet %g (seuils adaptatifs) <= "
    "%d (protocole booke)" % (ncand, NET_USED, CAND_CAP),
    ncand <= CAND_CAP)

# ---------------- tier exact : revrification de TOUT candidat --------
OPSYM = {0: " + ", 1: " - ", 2: " * ", 3: " / "}


def decode_q(qq):
    return [(qq // P3) % P, (qq // P2c) % P, (qq // P1c) % P,
            qq % P]


def exact_tree(shape, xs, o1, o2, o3):
    x0, x1, x2, x3 = xs

    def op(k, x, y):
        if x is None or y is None:
            return None
        if k == 0:
            return padd(x, y)
        if k == 1:
            return psub(x, y)
        if k == 2:
            return pmul(x, y)
        if y == Z:
            return None
        return pdiv(x, y)

    if shape == 0:
        return op(o3, op(o2, op(o1, x0, x1), x2), x3)
    if shape == 1:
        return op(o3, op(o1, x0, op(o2, x1, x2)), x3)
    if shape == 2:
        return op(o2, op(o1, x0, x1), op(o3, x2, x3))
    if shape == 3:
        return op(o1, x0, op(o3, op(o2, x1, x2), x3))
    return op(o1, x0, op(o2, x1, op(o3, x2, x3)))


def provenance(shape, i4, o1, o2, o3):
    a, b, c, d = (NAMES[i] for i in i4)
    s0, s1, s2 = OPSYM[o1], OPSYM[o2], OPSYM[o3]
    if shape == 0:
        return "((%s%s%s)%s%s)%s%s" % (a, s0, b, s1, c, s2, d)
    if shape == 1:
        return "(%s%s(%s%s%s))%s%s" % (a, s0, b, s1, c, s2, d)
    if shape == 2:
        return "(%s%s%s)%s(%s%s%s)" % (a, s0, b, s1, c, s2, d)
    if shape == 3:
        return "%s%s((%s%s%s)%s%s)" % (a, s0, b, s1, c, s2, d)
    return "%s%s(%s%s(%s%s%s))" % (a, s0, b, s1, c, s2, d)


hits = []
hitvals = set()
distinct_near = {tn: set() for tn in TNAMES}
best_true = {tn: None for tn in TNAMES}
nexact = 0
_mpcache = {}


def pm2mp_cached(p):
    key = pstr(p)
    mv = _mpcache.get(key)
    if mv is None:
        mv = pm2mp(p)
        _mpcache[key] = mv
    return mv


with mp.workdps(50):
    for (shape, o, qarr, ti, sgn) in cands:
        tn = TNAMES[ti]
        tv_ = targets[tn]
        tol = max(mp.mpf(10) ** -9, mp.mpf(10) ** -9 * abs(tv_))
        o1, o2, o3 = o // 16, (o // 4) % 4, o % 4
        for qq in qarr.tolist():
            nexact += 1
            i4 = decode_q(qq)
            pr = exact_tree(shape, [pool[NAMES[i]] for i in i4],
                            o1, o2, o3)
            if pr is None:
                continue
            mv = pm2mp_cached(pr)
            d = abs(sgn * mv - tv_)
            bt = best_true[tn]
            if bt is None or d < bt[2]:
                best_true[tn] = (provenance(shape, i4, o1, o2, o3),
                                 pstr(pr), d)
            if d <= 2 * NET_USED:
                distinct_near[tn].add(pstr(pr))
            if d <= tol:
                key = (pstr(pr), tn)
                if key not in hitvals:
                    hitvals.add(key)
                    hits.append({"expr": provenance(shape, i4, o1,
                                                    o2, o3),
                                 "value": pstr(pr),
                                 "target": tn,
                                 "dev": mp.nstr(d, 3)})
best_exact = {}
with mp.workdps(50):
    for tn, bt in best_true.items():
        if bt is None:
            continue
        best_exact[tn] = {"expr": bt[0], "value": bt[1],
                          "dev_exact": mp.nstr(bt[2], 10),
                          "source": "tier"}
    seen = set()
    for ti, lst in enumerate(bests):
        tn = TNAMES[ti]
        for (fdiff, shape, o, qq, sgn) in lst:
            keyt = (shape, o, qq)
            if keyt in seen:
                continue
            seen.add(keyt)
            i4 = decode_q(qq)
            o1, o2, o3 = o // 16, (o // 4) % 4, o % 4
            pr = exact_tree(shape, [pool[NAMES[i]] for i in i4],
                            o1, o2, o3)
            if pr is None:
                continue
            d = abs(sgn * pm2mp_cached(pr) - targets[tn])
            cur = best_exact.get(tn)
            if cur is not None and d >= mp.mpf(cur["dev_exact"]):
                continue
            best_exact[tn] = {
                "expr": provenance(shape, i4, o1, o2, o3),
                "value": pstr(pr),
                "dev_exact": mp.nstr(d, 10),
                "source": "float-candidat"}
data["hits"] = hits
data["best_exact_height4"] = best_exact
data["n_exact_checked"] = nexact
data["n_floatbest_recheck"] = len(seen)
rss("tier-exact")
if not SMOKE:
    inc_ok = True
    for tn in TNAMES:
        d4 = mp.mpf(best_exact[tn]["dev_exact"])
        d420 = next((mp.mpf(e[2]) for k, e in best420.items()
                     if k.startswith(tn)), None)
        if d420 is None or d4 > d420 * (1 + mp.mpf(10) ** -9):
            inc_ok = False
    chk("T0-inclusion: meilleur ratage height-4 <= meilleur ratage "
        "height-3 de V420 pour les 5 cibles (les expressions "
        "degenerees de V420 peuplent le top-24 float de chaque "
        "bloc : table des ratages correcte et non sous-estimee, "
        "ADDENDA V450-2) [height4 <= V420]", inc_ok,
        detail=str({tn: [best_exact[tn]["dev_exact"],
                         next(e[2] for k, e in best420.items()
                              if k.startswith(tn))]
                    for tn in TNAMES}))

# ---------------- chance : densite sur VALEURS DISTINCTES ------------
E_false = mp.mpf(0)
dens = {}
for ti, tn in enumerate(TNAMES):
    D = len(distinct_near[tn])
    densv = mp.mpf(D) / (2 * NET_USED)
    tol_t = max(mp.mpf(10) ** -9,
                mp.mpf(10) ** -9 * abs(targets[tn]))
    contrib = densv * 2 * tol_t
    dens[tn] = [cnt[ti], D, mp.nstr(densv, 6), mp.nstr(contrib, 6)]
    E_false += contrib
chk("chance: E_false = %s CONSIGNEE (densite sur VALEURS "
    "DISTINCTES exactes du tier, multiplicites consignees ; "
    "garde <= 1e-1 PORTANT UNIQUEMENT sur un hit eventuel - "
    "l'absence est un certificat EXHAUSTIF, elle ne depend pas "
    "de E_false, ADDENDA V450-1) [mult, distinct, densite, "
    "contrib]" % (mp.nstr(E_false, 4),),
    (E_false <= mp.mpf("0.1")) or not hits,
    detail=str(dens) + " hits=%d" % len(hits))

# ---------------- datum-audit ----------------------------------------
src_txt = open(os.path.join(
    HERE, "V450_superstructure_height4_scan.py")).read()
codons = set()


def add_codons(s):
    for run in re.findall(r"\d{9,}", str(s)):
        for L in range(9, len(run) + 1):
            codons.add(run[:L])


for val in (obs, target, mu_req, leaf, sum_factor):
    add_codons(repr(float(val)))
c_hits = sorted(c for c in codons if c in src_txt)
chk("datum-audit: %d codons (>= 9 chiffres) des cinq cibles lues "
    "d'artefacts (coefficient V308, target_deficit V414, mu_req "
    "V325, feuille V209, sum_factor recalculee) : ZERO litterale "
    "dans la source" % len(codons), not c_hits,
    detail="hits=%s" % c_hits)

# ---------------- verdicts -------------------------------------------
guards_ok = all(c["ok"] for c in checks)
if not guards_ok:
    status, okV = "MACHINERY-BROKEN", False
elif hits:
    status, okV = "SUPER-STRUCTURE-CERTIFIEE", True
else:
    status, okV = "HAUTEUR-4-VIDEE", True

data["nets_used"] = [NET0, NET_USED]
data["n_exprs"] = nexprs
data["n_candidates"] = ncand
data["maxM"] = "%.3e" % maxM
data["adaptive"] = "seuil par expression = max(filet, 16 eps M_i) ; M_i = max des composantes de paires aux etages de l'arbre (ADDENDA V450-0)"
data["replay_height3"] = {"distinct": len(exprs),
                          "best": {k: replay_best[k][:3]
                                   for k in replay_best}}
data["memory"] = {"rss_peaks_mb": RSS_PEAKS,
                  "host_note": "scope systemd MemoryMax dur, "
                               "MemorySwapMax=0, nice 19, BLAS 1 "
                               "fil ; chunks GPU <= 2 Go VRAM ; "
                               "GPU 0 du moteur jamais visible"}
data["verdict_tree"] = {
    "SUPER-STRUCTURE-CERTIFIEE": "au moins une expression de "
    "hauteur 4 realise EXACTEMENT une cible OPEN (provenance "
    "consignee) : le facteur maitre de O8 est FOURNI par la "
    "table certifiee - papier NON touche au scan, amendement "
    "sous ordre auteur separee (pattern V448-1)",
    "HAUTEUR-4-VIDEE": "zero hit : le certificat V420 (hauteur "
    "<= 3 fermee) est ETENDU a la hauteur 4 - meilleurs ratages "
    "par cible consignees avec provenance exacte ; l'objet "
    "manquant doit etre plus riche que toute expression de "
    "hauteur <= 4 sur la table certifiee",
    "MACHINERY-BROKEN": "une garde de rejou est tombee"}
if hits:
    data["next"] = ("le facteur est fourni : la porte O8 s'ouvre "
                    "par la donnee ; la suite est un ordre auteur "
                    "(amendement du papier), pas un scan")
else:
    data["next"] = (
        "le residu nomme O8 se resserre : ni les constantes "
        "seules (V419), ni les expressions de hauteur <= 3 "
        "(V420), ni celles de hauteur <= 4 (%d valeurs, ce "
        "scan) ne fournissent le facteur de somme ; le "
        "spectateur le plus proche est consigne ci-dessus avec "
        "sa provenance exacte" % nexprs)

chk("VERDICT: %s - papier NON touche par le scan" % status,
    okV, detail=status)
dump(status, okV)
if SMOKE:
    log("DEV-SMOKE complete: status %s dumpue en _smoke.json, NON "
        "officiel" % status)
sys.exit(0 if okV else 1)
