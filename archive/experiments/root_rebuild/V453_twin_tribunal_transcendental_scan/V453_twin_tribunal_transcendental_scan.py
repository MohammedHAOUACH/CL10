r"""V453 - twin tribunal + transcendental habitat scan.

BOOKING (2026-11-18, commit d64ee96a, suite 318, root_rebuild,
tier 1, GPU 1 + CPU, ordre auteur « fait tous ») : les deux
questions fermees par le pli V452. (A) TRIBUNAL DU JUMEAU : les
9 hits EXACTS de V452 (dev 6,091083775e-10..6,29e-10 sur
clock_twin) sont LUS de l'artefact plie V452 - leurs valeurs
exactes (paires Fraction Q(sqrt5)) deviennent les CIBLES et la
chasse teste l'EGALITE EXACTE, pas l'approximation. Question
bookee : HAUTEUR MINIMALE de chaque valeur (1..5) + ISOLEMENT
(valeurs exactes distinctes a ±1e-09, hauteur 5). (B) HABITAT
TRANSCENDANTAL BORNE : phi/pi/e/ln2/ln3/ln5/lnPHI/lnPI
symboliques mpmath dps-60, rationnels bornes, profondeur 2 +
produits de puissances ; la question Jamais posee (V419/V420/
V450/V452 = Q(sqrt5) seulement) : les cinq cibles OPEN
(peut-etre) inscrivent-elles dans ln/exp/pi ? Porte INSCRITE =
1e-12 ET isolement x100.

MACHINERIE (repris VERBATIM de V452, meme contrat) : pool 62 +
CORE 32 (V420/V419/V417 exact), formes catalanes gen_shapes
triees pre-ordre (14 a 5 feuilles C_4 ; 5 a 4 feuilles C_3),
MEME constructeur programme/template/registres pour les deux
hauteurs (un seul point de bug possible), passe GPU 1 float64
paires Q(sqrt5) decode base P, borne d'erreur premier-ordre
(EA,EB) popair5E (V452-1) avec audit SONDE-E (classe AVEUGLE
consignee, V452-2), tier EXACT Fraction/mpmath STREAMED
INTERLEAVE (rien entre morceaux), T0-melange re-cible
(graines 4520-4525 + extension height-4 detecteur d'accord des
DEUX moteurs), T0-determinisme, datum-audit.

V453 supprime du protocole V452 (clean cut) : ladder de filets
(filet unique booke NET_A = 1e-09 - le tribunal cherche
l'egalite a 1e-09, pas un hit approchant), modes PROBE/
COMPTE-SONDE, table top-24 float revalidee (les meilleurs
ratages sont enregistres PAR LE TIER, exact, passants 4 et 5),
garde chance/E_false et T0-inclusion (ce ne sont pas les cibles
OPEN qui sont scannees ici ; leurs donnees V452 sont relues et
CONSIGNEES comme deja mesurees).

VOLET A :
- A0 : enumeration EXHAUSTIVE exacte hauteur 1..3 (le replay
  E1/E2/E3 de V420, garde 20 805) + test d'EGALITE exacte de
  chaque valeur produite contre chaque valeur-hit + meilleur
  ratage exact par valeur. ZERO float64, zero angle mort.
- A2 : hauteur 4 CORE32 (P^4 x 5 x 4^3 expressions, garde de
  compte symbolique) : passe GPU 4 feuilles avec E-bounds,
  fichet max(1e-09, 16 eps M), tier exact streamed (egalite
  exacte + meilleur ratage + mult), SONDE-M/E consignees,
  CAND-CAP4 20 M. Non-atteinte height-4 formule modulo la
  classe AVEUGLE consignee.
- A3 : hauteur 5 CORE32 (P^5 x 14 x 4^4, passe verbatim V452,
  CIBLES = valeurs-hits) : fichet max(1e-09, 16 eps M), tier
  streamed : egalite exacte (provenance, CAP 200 par valeur
  consignee) + distinct a ±1e-09 (set 128 bits, CAP 500 k,
  minorant) = ISOLEMENT mesure + mult. CAND-CAP 150 M.
TABLE DE PROVENANCE par valeur-hit distincte (dedup au signe
pres) : hauteur minimale {1..5} + provenances a la hauteur
minimale + mult et distinct a ±1e-09 a hauteurs 4 et 5. DONNEE
toujours, JAMAIS garde ; papier NON touche (le statut NAPPE de
V452 n'est pas rouvert).

VOLET B : habitat generateur in-script, COMPTE CALCULE pas
enonce (T0-habitat : n_habitat == compte symbolique) ; atomes
1 phi sqrt5 pi e ln2 ln3 ln5 lnPI lnPHI ; rationnels
num [-12,12] den [1..12] reduits ; profondeur 1 q*t et t^q
(t>0, den(q)<=4, |num|<=12) ; profondeur 2 t1 op t2 ; produits
PI^a PHI^b E^c (a,b den<=4 |num|<=8 ; c entier [-4,4]) ; dedup
a 45 dps. Garde NON-VACUITE : au moins UNE forme a distance
<= 1e-03 du facteur (le scan de session anticipe (10/7)ln5 a
6,6e-06 - l'habitat doit la contenir). Porte INSCRITE :
|forme - cible| <= 1e-12 ET deuxieme forme >= 100x (isolation
de complexite) - les deux ou rien.

Cibles B : les CINQ cibles OPEN lues des artefacts (coefficient
observe V308 ; target_insertion V414 ; sum_factor = observed /
feuille^10 recalculee au runtime ; mu_req V325 ; jumeau
d'horloge 0,199998 - litterale autorisee au titre de V420).
Aucun codon decimal des cibles lues ni des valeurs-hits
(numerateurs/denominateurs >= 9 chiffres) n'apparait dans la
source - la garde datum-audit le verifie.

Passe GPU 1 (ordre auteur ; GPU 0 du moteur jamais visible) :
arithmetique de paires Q(sqrt5) en float64, decode_q base P
(4 ou 5 chiffres selon la hauteur) ; prefiltre par valeur-hit
et par signe au fichet max(1e-09, 16 eps M) (ADDENDA V450-0/1
verbatim, filet du tribunal) ; la borne d'erreur premier-ordre
(EA,EB) (popair5E, V452-1) reste calculee comme AUDIT : SONDE-E
consigne maxEv, plafonnements 1e299, nsecond (Ev >= 0,25|v|)
et ncond = CLASSE AVEUGLE {Ev > fichet applique} - les verdicts
de non-atteinte sont formule modulo cette classe consignee.
SONDE-M (M_max <= 1e300). Tier exact OBLIGATOIRE sur tous les
captures. TIER EXACT STREAMED
INTERLEAVE (protocole V450/V452) : RIEN n'est stocke entre
morceaux - a chaque chunk GPU, exact_tree4 / exact_tree5
(Fraction + Q(sqrt5), MEME constructeur de programmes que la
passe GPU) est rejoue immediatement sur les candidats du
morceau, puis del ; RAM hote = O(chunk). Cache pm2mp borne :
vide au-dela de 2 000 000 entrees (consigne).

Gardes T0 : T0-i / T0-ii / T0-iii (feuilles exactes V417,
projecteur exact Pi^2 = Pi tr = (3,0), 12 poids de face
(1/4, 0)) ; T0-pool 62 ; T0-core 32 ; T0-replay-distinct
(enumeration hote E1/E2/E3 de V420 rejouee, compte distinct
20 805 - sert d'A0 au tribunal) ; T0-replay-best (5 meilleurs
ratages V420 relus de SON artefact, 4 chiffres) ; T0-hits (9
hits relus de l'artefact V452 : parse exact zero echec, devs
dans [6,0e-10, 6,4e-10], regroupement ± consigne) ;
T0-composantes-pool ; T0-habitat (compte symbolique du
generateur + NON-VACUITE (10/7)ln5 a <= 1e-03 du facteur) ;
T0-porte-B (la porte INSCRITE 1e-12 + isolement x100 est
appliquee telle quelle - statut, pas garde) ;
SCAN-n_exprs5 (P^5 x 14 x 4^4) et SCAN-n_exprs4 (P^4 x 5 x
4^3) ; SONDE-M/SONDE-E AUDIT (consignes, ne portent PAS le
statut machine) ; CAND-CAP (150 M height-5, 20 M height-4) ;
T0-melange-audit height-5 (200 melanges, graines 4520-4525) +
T0-melange4 height-4 (200 melanges, graines 4530-4535) -
detecteurs d'accord des DEUX moteurs (passe GPU vs tier exact,
hote rejouant la MEME recurrence E, porte ecart <=
max(1e-12, 64 Ev)) ; T0-determinisme (re-evaluation en fin de
run des candidats captures de l'echantillon : meilleur
identique a 0.0e+00) ; datum-audit (codons des 5 cibles + des
valeurs-hits : ZERO litterale).

Verdicts bookees : TRANSCENDANTAL-INSCRIT-<cible> (porte
1e-12 + isolement x100 atteinte - le pli ECRIRA le booking de
la suite, pattern V437, papier non touche) ;
TRANSCENDANTAL-CONSIGNE (zero inscription - attendu honnete ;
table des meilleures distances par cible consignee) ;
MACHINERY-BROKEN (une garde T0 tombe). Le volet A ne change
JAMAIS le statut : ses verdicts (hauteur minimale, isolement)
sont des DONNEES de dossier. Hygiene : scope systemd
MemoryMax 1200M (valeur V450 - tier streamed, RAM hote =
O(chunk)), MemorySwapMax=0, nice 19, BLAS 1 fil ; chunks GPU
<= 2 Go VRAM ; habitat ~O(1e6) valeurs mpmath (RAM ~200 Mo,
hwm consigne) ; sondes VmHWM. Papier NON touche par le scan.
"""
import gc
import hashlib
import heapq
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
SMOKE = os.environ.get("V453_DEV_SMOKE") == "1"
NET_A = mp.mpf(10) ** -9   # filet du TRIBUNAL : egalite a 1e-09
NET_F = float(NET_A)       # (float64 suffit : fichet max(NET,16epsM))
CHUNK = 4_000_000 if SMOKE else 10_000_000
COMP_GUARD = 1e24  # garde de SURETECTION : 16 eps M <= 3,6e8
CAND_CAP = 1_000_000 if SMOKE else 150_000_000
CAND_CAP4 = 200_000 if SMOKE else 20_000_000
DISTINCT_CAP = 500_000     # par valeur-hit (minorant si CAP)
EQ_PROV_CAP = 200          # provenances consignees par valeur
PM_CACHE_CAP = 2_000_000
NSMOKE_POOL = 10
DETM_N = 50_000
MELANGE_N = 200
EPS16 = 16.0 * 2.0 ** -52
# volet B (habitat transcendantal) : portes bookees
HAB_INSC = mp.mpf(10) ** -12   # |forme - cible| <= 1e-12
HAB_ISO = mp.mpf(100)          # 2e forme >= 100x la 1re
HAB_NUM, HAB_DEN = 12, 12      # rationnels q : n[-12,12] d[1..12]
HAB_PQ_NUM, HAB_PQ_DEN = 10, 2  # t^q : |num|<=10 den<=2 (ADDENDA
                                 # V453-0 : borne RAM hote ~O(2e6))
HAB_PW_NUM, HAB_PW_DEN = 8, 2   # pi^a phi^b : |num|<=8 den<=2
HAB_EC = range(-4, 5)           # e^c entier [-4,4]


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
    out = {"id": "V453_twin_tribunal_transcendental_scan",
           "tier": 1, "suite": 318,
           "status": status, "pass": ok, "paper": False,
           "verdict": status,
           "gpu_backend": ("prefiltre GPU 1 RTX 3090 en paires "
                           "Q(sqrt5) float64 (ordre auteur ; GPU "
                           "0 du moteur jamais visible) ; tier "
                           "d'exactitude Fraction+mpmath-50 en "
                           "STREAMING INTERLEAVE par morceau - "
                           "tout candidat revrifie exact, rien "
                           "stocke entre morceaux"),
           "ledger_B": {
               "provenance": ("pool 62 noms + CORE 32 et "
                              "machinerie exacte (K36, moments, "
                              "charpoly, feuilles, projecteur, "
                              "poids de face) repris VERBATIM de "
                              "V420/V419/V417 ; les 9 valeurs-"
                              "hits LUES de l'artefact plie "
                              "V452 (data.hits - paires Fraction "
                              "exactes, JAMAIS re-chassees) ; "
                              "les cinq cibles OPEN (volet B) "
                              "lues des artefacts V308/V414/"
                              "V325/V209 (sum_factor recalculee "
                              "au runtime) ; genealogie : V452 "
                              "(hauteur 5 CORE32, statut NAPPE, "
                              "9 hits jumeau) puis ce tribunal "
                              "(hauteur minimale + isolement de "
                              "ces valeurs, et premier habitat "
                              "transcendantal borne)"),
               "witness_semantics": ("VOLET A : pour chaque "
                                     "valeur-hit exacte, on "
                                     "cherche l'EGALITE exacte "
                                     "(paire Fraction identique) "
                                     "dans les enumerations "
                                     "exhaustives hauteur 1..3 "
                                     "(A0, sans float64), 4 "
                                     "(A2) et 5 (A3) sur CORE32 "
                                     "- le seuil adaptatif "
                                     "max(1e-09, 16 eps M) "
                                     "garantit qu'aucune EGALITE "
                                     "ne disparait pour les "
                                     "expressions ou la passe "
                                     "float64 est saine au "
                                     "premier ordre (Ev <= "
                                     "fichet) ; la classe "
                                     "AVEUGLE est MESUREE "
                                     "(ncond, SONDE-E) et les "
                                     "non-atteintes sont "
                                     "formulees modulo elle. "
                                     "VOLET B : formes "
                                     "transcendantales "
                                     "symboliques dps-45/60 "
                                     "(phi/pi/e/ln), portes "
                                     "1e-12 + isolement x100")},
           "data": data, "checks": checks,
           "property": "twin tribunal (exact-equality provenance "
                       "of the nine V452 clock_twin hit VALUES "
                       "across heights 1-5 over CORE-32, count "
                       "computed not stated, exact tier "
                       "streamed) + first transcendental habitat "
                       "scan (bounded phi/pi/e/ln generator, "
                       "inscription gate 1e-12 with x100 "
                       "complexity isolation) over the five "
                       "OPEN targets; data-only provenance "
                       "tables, no dial, paper untouched"}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(
            resdir, "v453_twin_tribunal_transcendental_scan%s"
            ".json" % ("_smoke" if SMOKE else "")), "w") as fh:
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


# ---------------- T0-gpu (ordre auteur ; meme garde que V449/V450) ---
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
           "(V420/V450 anchor verbatim)", match):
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
           "Pi^2 = Pi, tr Pi = (3,0)) (V420/V450 verbatim)", okPi):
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
           "(V420/V450 verbatim)", okfw):
    dump("MACHINERY-BROKEN", False)
    sys.exit(1)
rss("exact-machinery")

# ---------------- booked pools (V420/V450 verbatim) -------------------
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

# ---------------- targets READ from artifacts (V450 verbatim) --------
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
v450 = _j("archive/experiments/root_rebuild/"
          "V450_superstructure_height4_scan/results/"
          "v450_superstructure_height4_scan.json")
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

# ---------------- valeurs-hits LUES de l'artefact plie V452 ----------
v452 = _j("archive/experiments/root_rebuild/"
          "V452_superstructure_height5_scan/results/"
          "v452_superstructure_height5_scan.json")


def parse_pair(s):
    a, b = s[1:-1].split(", ")
    return (Fraction(a), Fraction(b))


raw_hits = v452["data"]["hits"]
okh = len(raw_hits) == 9
dev_lo, dev_hi = mp.mpf("6.0e-10"), mp.mpf("6.4e-10")
parsed = []
for h in raw_hits:
    try:
        pr = parse_pair(h["value"])
    except Exception:
        okh = False
        continue
    dv = mp.mpf(h["dev"])
    if not (dev_lo <= dv <= dev_hi) or h["target"] != "clock_twin":
        okh = False
    parsed.append((pr, h["expr"], dv))
# regroupement au signe pres : cle canonique = min(pstr(v), pstr(-v))
groups = []
for pr, ex, dv in parsed:
    key = min(pstr(pr), pstr(pneg(pr)))
    for g in groups:
        if g["key"] == key:
            break
    else:
        base = parse_pair("(" + key + ")") if key == pstr(pr) \
            else pr
        # valeur canonique : paire dont le pstr est le plus petit
        canon = pr if pstr(pr) == key else pneg(pr)
        groups.append({"key": key, "pair": canon,
                       "mp": pm2mp(canon), "seen": []})
        g = groups[-1]
    g["seen"].append({"expr": ex, "dev": mp.nstr(dv, 3)})
for gi, g in enumerate(groups):
    g["label"] = "hitval%d" % (gi + 1)
chk("T0-hits: 9 hits clock_twin relus de l'artefact V452 (parse "
    "exact zero echec, devs dans [6,0e-10, 6,4e-10], cible "
    "clock_twin partout) ; valeurs distinctes au signe pres : "
    "%d groupe(s)" % len(groups), okh and len(groups) >= 1,
    detail="9 raw, %d groupes ; %s" % (
        len(groups), {g["label"]: mp.nstr(abs(g["mp"]), 12)
                      for g in groups}))
if not okh:
    dump("MACHINERY-BROKEN", False)
    sys.exit(1)
data["hit_groups_read"] = [
    {"label": g["label"], "value": pstr(g["pair"]),
     "mp": mp.nstr(g["mp"], 18), "n_expr_v452": len(g["seen"]),
     "exprs_v452": [s["expr"] for s in g["seen"]]}
    for g in groups]
GTNAMES = [g["label"] for g in groups]
GTARGETS = {g["label"]: g["mp"] for g in groups}
GKEY = {g["label"]: g["key"] for g in groups}
rss("hits-read")

_toc = []
for _k, _v in v452["data"]["targets"].items():
    _toc.append((abs(targets[_k] - mp.mpf(str(_v))), _k))
_worst = max(_toc)
chk("T0-cibles: les cinq cibles OPEN, recalculees au runtime "
    "(facteur = observed/(feuille V209)^10, dps-50) et relues "
    "des artefacts source, sont IDENTIQUES aux cibles consignees "
    "de l'artefact V452 (18 chiffres conserves par l'artefact : "
    "tolerance 1e-15, pire ecart %.3e sur %s)"
    % (_worst[0], _worst[1]), _worst[0] <= mp.mpf("1e-15"))

# ---------------- VOLET B : habitat transcendantal BORNE -------------
# Generateur in-script, compte CALCULE pas enonce : la garde
# T0-habitat verifie emits == compte SYMBOLIQUE ferme (bornes
# des boucles) AVANT tout appariement. Bornes bookees + ADDENDA
# V453-0 (memorise dans le commit d'implementation, aligne sur
# l'enveloppe RAM ~O(1e6) du booking) : atomes = 10 symboliques
# dps-60, zero litteral ; q reduits |num|<=12 den<=12 non nuls ;
# profondeur 1 : q*t partout, t^q (q reduit den<=2 |num|<=10,
# t>0) ; produits de puissances pi^a phi^b e^c (a,b reduits
# den<=2 |num|<=8 ; c entier [-4,4]) comme formes seules ;
# profondeur 2 : t1 op t2 (op + - * /) sur PAIRES (t1 profondeur
# 1 hors produits de puissances, t2 dans le noyau court = atomes
# + t^q). Dedup par valeur exacte (cle mpf a dps constants) ;
# la table d'isolement compare des CHAINES syntaxiquement
# distinctes. L'habitat est RE-EVALUE en fin de run (garde de
# determinisme structurel, 0,0e+00) puis LIBERE avant les
# passes GPU.
def hab_rats(hi, den_hi, drop=()):
    out = set()
    for b in range(1, den_hi + 1):
        for a in range(-hi, hi + 1):
            f_ = Fraction(a, b)
            if f_ not in drop:
                out.add(f_)
    return sorted(out)


HAB_ATOMS = {"1": mp.mpf(1), "phi": mp.phi, "sqrt5": mp.sqrt(5),
             "pi": mp.pi, "e": mp.e, "ln2": mp.log(2),
             "ln3": mp.log(3), "ln5": mp.log(5),
             "lnPI": mp.log(mp.pi), "lnPHI": mp.log(mp.phi)}
RATS = hab_rats(HAB_NUM, HAB_DEN, drop=(0,))
RATSP = hab_rats(HAB_PQ_NUM, HAB_PQ_DEN, drop=(0, 1))
RATSW = hab_rats(HAB_PW_NUM, HAB_PW_DEN, drop=(0,))
NA, NR, NRP, NRW, NC = (len(HAB_ATOMS), len(RATS), len(RATSP),
                        len(RATSW), len(list(HAB_EC)))


def hab_generate():
    """Retourne ([(valeur, chaine) dedup], emits, expected).
    expected = somme des ITERATIONS de boucles, chacune CALCULEE
    de facon fermee au moment ou elle demarre (len des listes
    reelles a ce point, jamais de constante enoncee)."""
    first = {}
    order = []
    emits = 0
    expected = 0

    def put(v, s):
        nonlocal emits
        emits += 1
        if not mp.isfinite(v) or v in first:
            return
        first[v] = s
        order.append((v, s))

    with mp.workdps(60):
        expected += NA
        for nm, t in HAB_ATOMS.items():
            put(t, nm)
        expected += NA * (NR - 1) + NA * NRP
        for nm, t in HAB_ATOMS.items():
            for q in RATS:
                if q != 1:
                    put(q * t, "%s*%s" % (q, nm))
            for q in RATSP:
                put(t ** q, "(%s)^(%s)" % (nm, q))
        d1p = list(order)
        core_short = [(v, s) for (v, s) in order
                      if s in HAB_ATOMS or s.startswith("(")]
        expected += NRW * NRW * NC
        for pa in RATSW:
            for pb in RATSW:
                base = mp.pi ** pa * mp.phi ** pb
                for c in HAB_EC:
                    put(base * mp.e ** c,
                        "pi^(%s)*phi^(%s)*e^(%d)" % (pa, pb, c))
        expected += len(d1p) * len(core_short) * 4
        for v1, s1 in d1p:
            for v2, s2 in core_short:
                put(v1 + v2, "(%s)+(%s)" % (s1, s2))
                put(v1 - v2, "(%s)-(%s)" % (s1, s2))
                put(v1 * v2, "(%s)*(%s)" % (s1, s2))
                if v2 != 0:
                    put(v1 / v2, "(%s)/(%s)" % (s1, s2))
    return order, emits, expected


def hab_table_of(hab_order):
    tab = {}
    insc = []
    for tn, tv in targets.items():
        dists = sorted(((abs(v - tv), s)
                        for (v, s) in hab_order),
                       key=lambda x: x[0])
        best_d, best_s = dists[0]
        second = next(((d, s) for (d, s) in dists[1:]
                       if s != best_s), (None, None))
        iso_r = (mp.inf if second[0] is None or best_d == 0
                 else second[0] / best_d)
        tab[tn] = {"best_form": best_s,
                   "best_dist": mp.nstr(best_d, 6),
                   "second_form": second[1],
                   "second_dist": (mp.nstr(second[0], 6)
                                   if second[0] is not None
                                   else None),
                   "isolement": (mp.nstr(iso_r, 4)
                                 if mp.isfinite(iso_r)
                                 else "inf")}
        if best_d <= HAB_INSC and iso_r >= HAB_ISO:
            insc.append((tn, best_s, mp.nstr(best_d, 6),
                         mp.nstr(iso_r, 4)))
    return tab, insc


hab_order, hab_emits, hab_emit_n = hab_generate()
n_hab = len(hab_order)
log("habitat transcendantal : %d emis (compte symbolique ferme "
    "%d), %d valeurs distinctes dps-60"
    % (hab_emits, hab_emit_n, n_hab))
nonvac = min((abs(v - sum_factor), s) for (v, s) in hab_order)
if not chk("T0-habitat: emits %d == compte SYMBOLIQUE du "
           "generateur %d (CALCULE, jamais enonce) ; %d valeurs "
           "distinctes (>= 1e5 - enveloppe RAM du booking) ; "
           "NON-VACUITE : forme la plus proche du facteur a "
           "%.3e (attendu <= 1e-03 - le scan de session "
           "anticipe (10/7)ln5 a 6,6e-06 ; sinon generateur "
           "casse)" % (hab_emits, hab_emit_n, n_hab, nonvac[0]),
           hab_emits == hab_emit_n and n_hab >= 100_000
           and nonvac[0] <= mp.mpf("1e-3"),
           detail="meilleure forme non-vacuite : %s a %.3e"
                  % (nonvac[1], nonvac[0])):
    dump("MACHINERY-BROKEN", False)
    sys.exit(1)
hab_table, hab_inscrites = hab_table_of(hab_order)
data["habitat_table"] = hab_table
data["habitat_inscrites"] = hab_inscrites
data["habitat_n"] = n_hab
data["habitat_emis"] = hab_emits
rss("habitat-B")
del hab_order
gc.collect()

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

# ---- A0 : HAUTEUR 1..3 = zero float64, zero angle mort -----------
# egalite EXACTE (chaine de paires Fraction) + meilleur ratage
# exact par valeur-hit sur l'enumeration exhaustive height<=3
# du pool 62 (replay V420 - SUPERSET de CORE32) : le tribunal
# distingue les egalites/atteintes POOL 62 (plus fort enonce,
# hauteur minimale toute structure confondue) et CORE32 (nom
# par nom via NAME_RE) - les deux consignés.
NAME_RE = re.compile(r"leaf_[A-Za-z0-9_]+|m\d+/36\^\d+|"
                     r"mult_[a-z0-9_]+|comb_[A-Za-z0-9_]+|phi2|"
                     r"1/phi2|1/phi|phi|facesum_\d+|fnorm_\d+|"
                     r"sqrt5|mult_o\d+_n\d+")
CORE_SET = set(core_names)


def in_core(name):
    return set(NAME_RE.findall(name)) <= CORE_SET


A0 = {}
with mp.workdps(50):
    for g in groups:
        eqs = [name for vstr, name in exprs.items()
               if vstr == g["key"]
               or vstr == pstr(pneg(g["pair"]))]
        bm, bn = None, None
        bmC, bnC = None, None
        for vstr, name in exprs.items():
            a, b = vstr[1:-1].split(", ")
            mv = fm(Fraction(a)) + fm(Fraction(b)) * SQ5
            d = abs(mv - g["mp"])
            if bm is None or d < bm:
                bm, bn = d, name
            if in_core(name) and (bmC is None or d < bmC):
                bmC, bnC = d, name
        A0[g["label"]] = {
            "exactes_pool62": eqs,
            "exactes_core": [e for e in eqs if in_core(e)],
            "meilleur_ratage_pool62": (None if bm is None else
                                       [bn, mp.nstr(bm, 10)]),
            "meilleur_ratage_core": (None if bmC is None else
                                     [bnC, mp.nstr(bmC, 10)])}
data["A0_hauteur13"] = A0
log("A0 (hauteurs 1..3, pool62 exhaustif exact) : %s"
    % {k: "%d egales pool / %d core ; ratage pool %s ; "
       "ratage core %s"
       % (len(A0[k]["exactes_pool62"]), len(A0[k]["exactes_core"]),
          A0[k]["meilleur_ratage_pool62"][1]
          if A0[k]["meilleur_ratage_pool62"] else "-",
          A0[k]["meilleur_ratage_core"][1]
          if A0[k]["meilleur_ratage_core"] else "-")
       for k in A0})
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

# ---------------- formes height-5 : Catalan C_4 = 14 -----------------
def gen_shapes(n):
    if n == 1:
        return [("x",)]
    out = []
    for k in range(1, n):
        for L in gen_shapes(k):
            for R in gen_shapes(n - k):
                out.append((L, R))
    return out


def preorder_code(t):
    if t == ("x",):
        return "0"
    return "1" + preorder_code(t[0]) + preorder_code(t[1])


SHAPES5 = sorted(gen_shapes(5), key=preorder_code)
OPSYM = {0: " + ", 1: " - ", 2: " * ", 3: " / "}
SHAPE_PROG = []
SHAPE_TMPL = []
SHAPE_LEAFREG = []  # indice de REGISTRE de chaque feuille (ordre
                    # gauche->droite) ; les registres feuilles et
                    # noeuds partagent le MEME compteur - un id
                    # de feuille peut done depasser 4 (la liste
                    # plate xs des 5 valeurs ne suffit PAS, il
                    # faut placer xs[k] au registre LEAFREG[k])
for _t in SHAPES5:
    _prog = []
    _reg = [0]
    _leafids = []

    def _build(t):
        if t == ("x",):
            r = _reg[0]
            _reg[0] += 1
            _leafids.append(r)
            return r
        l = _build(t[0])
        r = _build(t[1])
        dst = _reg[0]
        _reg[0] += 1
        _prog.append((dst, l, r))  # noeud en ordre post-ordre
        return dst

    _build(_t)
    SHAPE_LEAFREG.append(_leafids)

    # template avec marqueurs par indice de noeud : numbering
    # post-ordre, MEME ordre de construction que SHAPE_PROG ;
    # PARENTHESES autour de tout operande compose (la racine
    # reste nue, convention des provenances V450)
    def _side(t):
        s = _tmpl2(t)
        return s if t == ("x",) else "(" + s + ")"

    def _tmpl2(t):
        if t == ("x",):
            return "%s"
        left = _side(t[0])
        right = _side(t[1])
        li = _cnt[0]
        _cnt[0] += 1
        return left + chr(0x10 + li) + right

    _cnt = [0]
    tmpl = _tmpl2(_t)
    SHAPE_PROG.append(_prog)
    SHAPE_TMPL.append(tmpl)


def ops4(o):
    return (o // 64, (o // 16) % 4, (o // 4) % 4, o % 4)


def provenance5(shape, i5, ops):
    s = SHAPE_TMPL[shape] % tuple(NAMES[i] for i in i5)
    for k in range(4):
        s = s.replace(chr(0x10 + k), OPSYM[ops[k]])
    return s


def pre_order_codes():
    return [preorder_code(t) for t in SHAPES5]


log("14 formes height-5 (Catalan C_4) trie pre-ordre : %s"
    % pre_order_codes())

# ---------------- moteur exact height-5 -------------------------------
def op5(k, x, y):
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


# NOTE: la numerotation des noeuds d'operateur est l'ORDRE DE
# CONSTRUCTION post-ordre (provenance5, template _tmpl2) ; le
# programme SHAPE_PROG porte les noeuds dans ce MEME ordre -
# l'operation du ieme pas du programme est ops[i].


def exact_tree5(shape, xs, ops):
    reg = [None] * 9
    for rid, x in zip(SHAPE_LEAFREG[shape], xs):
        reg[rid] = x
    for i, (dst, s1, s2) in enumerate(SHAPE_PROG[shape]):
        reg[dst] = op5(ops[i], reg[s1], reg[s2])
    return reg[SHAPE_PROG[shape][-1][0]]


# ---------------- formes height-4 : Catalan C_3 = 5 ------------------
# MEME constructeur de programmes que height-5 (gen_shapes,
# preorder_code, _build/_tmpl2) - l'accord hote/GPU est garanti
# par construction (un seul batisseur, ADDENDA V452-2).
PROG4, TMPL4, LEAFREG4 = [], [], []
for _t in sorted(gen_shapes(4), key=preorder_code):
    _prog = []
    _reg = [0]
    _leafids = []

    def _build4(t):
        if t == ("x",):
            r = _reg[0]
            _reg[0] += 1
            _leafids.append(r)
            return r
        l = _build4(t[0])
        r = _build4(t[1])
        dst = _reg[0]
        _reg[0] += 1
        _prog.append((dst, l, r))
        return dst

    _build4(_t)
    LEAFREG4.append(_leafids)

    def _side4(t):
        s = _tmpl4(t)
        return s if t == ("x",) else "(" + s + ")"

    def _tmpl4(t):
        if t == ("x",):
            return "%s"
        left = _side4(t[0])
        right = _side4(t[1])
        li = _cnt4[0]
        _cnt4[0] += 1
        return left + chr(0x10 + li) + right

    _cnt4 = [0]
    TMPL4.append(_tmpl4(_t))
    PROG4.append(tuple(_prog))
SHAPES4 = len(PROG4)


def provenance4(shape, i4, ops):
    s = TMPL4[shape] % tuple(NAMES[i] for i in i4)
    for k in range(3):
        s = s.replace(chr(0x10 + k), OPSYM[ops[k]])
    return s


def exact_tree4(shape, xs, ops):
    reg = [None] * 7
    for rid, x in zip(LEAFREG4[shape], xs):
        reg[rid] = x
    for i, (dst, s1, s2) in enumerate(PROG4[shape]):
        reg[dst] = op5(ops[i], reg[s1], reg[s2])
    return reg[PROG4[shape][-1][0]]


# ---------------- noms du scan (CORE 32 ; smoke 10) ------------------
if SMOKE:
    NAMES = sorted(core_names)[:NSMOKE_POOL]
else:
    NAMES = sorted(core_names)
P = len(NAMES)
P4, P3, P2c, P1c = P ** 4, P ** 3, P ** 2, P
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


EPS1 = 2.0 ** -52


def popair5E(op, a, b, ea, eb, c, d, ec, ed):
    """ADDENDA V452-1 : meme arithmetique que popair,
    PLUS la borne d'erreur de premier ordre (ea,eb)/(ec,ed)
    propagee par recurrence conservatrice composante par
    composante. X = |a| + sqrt5|b| majore |v| ; tous les termes
    sont positifs, la recurrence MAJORE l'erreur float reelle
    (premier ordre - le ratio second-ordre/premier-ordre est
    borne par eps x cond_en_aval, consigne par SONDE-E).
    FEUILLES : ea = eps|a|, eb = eps|b| (flottage de l'entree
    exacte Fraction->float64)."""
    X1 = cp.abs(a) + SQ5G * cp.abs(b)
    X2 = cp.abs(c) + SQ5G * cp.abs(d)
    if op == 0:
        z = ea + ec + EPS1 * (X1 + X2)
        w = eb + ed + EPS1 * (X1 + X2)
        return a + c, b + d, z, w
    if op == 1:
        z = ea + ec + EPS1 * (X1 + X2)
        w = eb + ed + EPS1 * (X1 + X2)
        return a - c, b - d, z, w
    if op == 2:
        t = (X2 * ea + X1 * ec + 5.0 * (X2 * eb + X1 * ed)
             + 6.0 * EPS1 * X1 * X2)
        return a * c + 5.0 * b * d, a * d + b * c, t, t
    den = c * c - 5.0 * d * d
    den = cp.where(den == 0.0, cp.nan, den)
    na = a * c - 5.0 * b * d
    nb = b * c - a * d
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        absd = cp.abs(den)
        derr = 12.0 * X2 * (ec + ed) + 6.0 * EPS1 * X2 * X2
        t = (X2 * ea + X1 * ec + 5.0 * (X2 * eb + X1 * ed)
             + 6.0 * EPS1 * X1 * X2)
        ana = cp.abs(na)
        anb = cp.abs(nb)
        d2 = absd * absd
        za = t / absd + ana * derr / d2 + EPS1 * ana / absd
        wb = t / absd + anb * derr / d2 + EPS1 * anb / absd
        return na / den, nb / den, za, wb


def decode_q5(qq):
    return [(qq // P4) % P, (qq // P3) % P, (qq // P2c) % P,
            (qq // P1c) % P, qq % P]


def decode_q4(qq):
    return [(qq // P3) % P, (qq // P2c) % P, (qq // P1c) % P,
            qq % P]


# liveness par forme : registre libre apres sa derniere lecture
def liveness(shape, progs=SHAPE_PROG):
    prog = progs[shape]
    last = {}
    for i, (dst, s1, s2) in enumerate(prog):
        last[s1] = i
        last[s2] = i
    return last


LIVENESS = [liveness(s) for s in range(14)]
LIVENESS4 = [liveness(s, PROG4) for s in range(SHAPES4)]

# ---------------- etat exact du stage courant ------------------------
hits = []                       # HITs exacts (dev <= tol bookee)
hitvals = set()
distinct_near = {tn: set() for tn in TNAMES}
distinct_capped = {tn: False for tn in TNAMES}
best_true = {tn: None for tn in TNAMES}
eqcount = {tn: 0 for tn in TNAMES}
prov = {tn: {} for tn in TNAMES}   # valeur str -> [hauteur, expr,
                                   # dev exact signe (mp 12 ch)]
exactct = {g["label"]: 0 for g in groups}  # nb d'expressions
                                           # CAPTUREES a egaler
                                           # EXACTEMENT (chaines
                                           # de paires) la valeur
nearhits = {g["label"]: set() for g in groups}   # valeurs distinctes
                                                 # a +-1e-09 d'une
                                                 # valeur-hit
                                                 # (ISOLEMENT booke)
exactforms = {g["label"]: [] for g in groups}    # (hauteur, expr)
                                                 # des egalites
                                                 # exactes - NON
                                                 # reinitialise
                                                 # entre passes
                                                 # (capotees par
                                                 # la hauteur)
NEARH = mp.mpf(10) ** -9  # fenetre d'ISOLEMENT bookee (A3)
capsum = {"n": 0, "sum": 0.0, "max": 0.0, "min": None}
CAP_NOW = CAND_CAP  # cap de retention du stage courant (la
                    # passe height-4 a son propre cap booke)
nexact = [0]
_mpcache = {}


class TierCapExceeded(Exception):
    pass


def pm2mp_cached(pr):
    key = pstr(pr)
    mv = _mpcache.get(key)
    if mv is None:
        mv = pm2mp(pr)
        if len(_mpcache) > PM_CACHE_CAP:
            log("cache pm2mp au-dessus de %d : VIDE (borne "
                "bookee)" % PM_CACHE_CAP)
            _mpcache.clear()
        _mpcache[key] = mv
    return mv


def phash(s):
    h = 1469598103934665603
    for ch in s.encode():
        h = ((h ^ ch) * 1099511628211) & 0xFFFFFFFFFFFFFFFF
    g = int(hashlib.sha1(s.encode()).hexdigest()[:16], 16)
    return (h << 64) | g


DET_SAMPLE = []


def reset_tier_state():
    hits.clear()
    hitvals.clear()
    for tn in TNAMES:
        distinct_near[tn] = set()
        distinct_capped[tn] = False
        best_true[tn] = None
        eqcount[tn] = 0
        prov[tn] = {}
    for g in groups:
        nearhits[g["label"]] = set()
        exactct[g["label"]] = 0
    capsum["n"] = 0
    capsum["sum"] = 0.0
    capsum["max"] = 0.0
    capsum["min"] = None
    nexact[0] = 0
    _mpcache.clear()
    DET_SAMPLE.clear()


TOL9T = {tn: max(mp.mpf(10) ** -9,
                 mp.mpf(10) ** -9 * abs(tv))
         for tn, tv in targets.items()}
KEYS2 = {g["label"]: {g["key"],
                      pstr(pneg(g["pair"]))}
         for g in groups}   # les deux chaines-paire egales a la
                           # valeur-hit (signe canonique +- )


def tier_eval(n, shape, o, qq, ti, sgn, det_flag):
    """Tier exact STREAMED rejoue sur chaque morceau GPU.
    FICHET DE CAPTURE GPU RETABLI VERBATIM V450 (ADDENDA V452-2
    annule par ADDENDA V453-0) : dd <= max(NET, 16 eps M).
    Soundite du fichet : un HIT exact (dev <= tol) est capture
    SAUF si l'erreur float64 de l'expression depasse le fichet -
    la classe aveugle {Ev > fichet} est CALCULEE et CONSIGNEE
    (compteur ncond, une fois par expression, hors boucle cible)
    : le certificat du tribunal est formule MODULO cette classe,
    jamais modulo une densite. Rejet dans le tier : ad > NET +
    |mv| x 1e-40 (marge d'arrondi dps-50 - sound : l'erreur de
    pm2mp est <= |v| x 1e-49, la marge la majore largement ; un
    HIT ne peut donc JAMAIS etre rejete ici, seul le tier voit
    les candidats captures)."""
    tn = TNAMES[ti]
    tv_ = targets[tn]
    nexact[0] += 1
    if n == 5:
        ops = ops4(o)
        iq = decode_q5(qq)
        pr = exact_tree5(shape, [pool[NAMES[i]] for i in iq],
                         ops)
    else:
        ops = ops4(o)[1:]
        iq = decode_q4(qq)
        pr = exact_tree4(shape, [pool[NAMES[i]] for i in iq],
                         ops)
    if pr is None:
        return
    mv = pm2mp_cached(pr)
    d = sgn * mv - tv_
    ad = abs(d)
    if det_flag and len(DET_SAMPLE) < DETM_N:
        # l'echantillon de determinisme porte sur la CAPTURE GPU
        # rejouee (avant rejet de retention) - c'est l'accord
        # exact-rejoue sur le MEME flux qui est testé, pas la
        # seule retention
        DET_SAMPLE.append((n, shape, o, int(qq), ti, sgn,
                           mp.nstr(d, 30), pstr(pr)))
    if ad > NET_A + abs(mv) * mp.mpf(10) ** -40:
        return
    if capsum["n"] >= CAP_NOW:
        raise TierCapExceeded(
            "retention %d >= CAP %d a NET=%s (hauteur %d)"
            % (capsum["n"], CAP_NOW, mp.nstr(NET_A, 3), n))
    capsum["n"] += 1
    capsum["sum"] += float(ad)
    capsum["max"] = max(capsum["max"], float(ad))
    capsum["min"] = float(ad) if capsum["min"] is None \
        else min(capsum["min"], float(ad))
    expr = (provenance5(shape, iq, ops) if n == 5
            else provenance4(shape, iq, ops))
    vstr = pstr(pr)
    key = (vstr, tn)
    if ad <= TOL9T[tn]:
        eqcount[tn] += 1
        if key not in hitvals:
            hitvals.add(key)
            hits.append({"expr": expr, "value": vstr, "target": tn,
                         "height": n, "dev": mp.nstr(ad, 3),
                         "exact_dev": mp.nstr(d, 12)})
    if vstr not in prov[tn]:
        prov[tn][vstr] = [n, expr, mp.nstr(d, 12)]
    if ad <= 2 * NET_A:
        S = distinct_near[tn]
        if len(S) < DISTINCT_CAP:
            S.add(phash(vstr))
        else:
            distinct_capped[tn] = True
    for gg in groups:
        if vstr in KEYS2[gg["label"]]:
            # EGALITE EXACTE (chaine de paires) a une valeur-hit
            # du tribunal - zero angle mort : c'est LE test
            exactct[gg["label"]] += 1
            if len(exactforms[gg["label"]]) < EQ_PROV_CAP:
                exactforms[gg["label"]].append((n, expr))
    for gg in groups:
        gv = gg["mp"]
        if min(abs(mv - gv), abs(mv + gv)) <= NEARH:
            NH = nearhits[gg["label"]]
            if len(NH) < DISTINCT_CAP:
                NH.add(vstr)
    bt = best_true[tn]
    if bt is None or ad < bt[2]:
        best_true[tn] = (expr, vstr, ad)


# ---------------- passe GPU height-n (paires float64) ---------------
def gpu_pass(n, net):
    maxM = 0.0
    maxEv = 0.0
    nclamp = 0
    nsecond = 0
    ncond = 0
    cnt = [0] * len(tvals)
    nq = P ** n
    nch = (nq + CHUNK - 1) // CHUNK
    first_chunk_done = [False]
    SHAPES = 14 if n == 5 else SHAPES4
    PROGT = SHAPE_PROG if n == 5 else PROG4
    LEAFR = SHAPE_LEAFREG if n == 5 else LEAFREG4
    LIVT = LIVENESS if n == 5 else LIVENESS4
    NOPS = 256 if n == 5 else 64
    for shape in range(SHAPES):
        prog = PROGT[shape]
        last = LIVT[shape]
        for o in range(NOPS):
            # MEME decodage que le tier (ops4 little-endian,
            # troncature aux n-1 operateurs) - accord hote/GPU
            # garanti par la MEME fonction (ADDENDA V452-2)
            ops = ops4(o) if n == 5 else ops4(o)[1:]
            for ch in range(nch):
                off = ch * CHUNK
                c_ = min(CHUNK, nq - off)
                q = cp.arange(c_, dtype=cp.int64) + off
                R = [None] * 9
                B = [None] * 9
                CA = [None] * 9
                CB = [None] * 9
                # feuille k (k-ieme chiffre de q, gauche->droite)
                # au registre LEAFR[shape][k] ;
                # ADDENDA V452-1 : la borne d'erreur de flottage
                # de l'entree exacte accompagne chaque feuille
                for _k, _rid in enumerate(LEAFR[shape]):
                    _ra = ga[(q // (P ** (n - 1 - _k))) % P]
                    _rb = gb[(q // (P ** (n - 1 - _k))) % P]
                    R[_rid] = _ra
                    B[_rid] = _rb
                    CA[_rid] = EPS1 * cp.abs(_ra)
                    CB[_rid] = EPS1 * cp.abs(_rb)
                    del _ra, _rb
                M = None
                for _rid in LEAFR[shape]:
                    _m = cp.maximum(cp.abs(R[_rid]), cp.abs(B[_rid]))
                    M = _m if M is None else cp.maximum(M, _m)
                    del _m
                for i, (dst, s1, s2) in enumerate(prog):
                    e, f, za, wb = popair5E(
                        ops[i], R[s1], B[s1], CA[s1], CB[s1],
                        R[s2], B[s2], CA[s2], CB[s2])
                    R[dst], B[dst], CA[dst], CB[dst] = e, f, za, wb
                    if last.get(s1, -1) == i:
                        R[s1] = B[s1] = CA[s1] = CB[s1] = None
                    if last.get(s2, -1) == i:
                        R[s2] = B[s2] = CA[s2] = CB[s2] = None
                e, f = R[prog[-1][0]], B[prog[-1][0]]
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    M = cp.maximum(M, cp.maximum(cp.abs(e),
                                                cp.abs(f)))
                    v = e + f * SQ5G
                    # Ev : borne premier-ordre de l'erreur de v
                    Ev = CA[prog[-1][0]] + SQ5G * CB[prog[-1][0]]
                mm_ = cp.nanmax(M)
                if not cp.isnan(mm_):
                    maxM = max(maxM, float(mm_))
                ev_ = cp.nanmax(Ev)
                if not cp.isnan(ev_):
                    maxEv = max(maxEv, float(ev_))
                nclamp += int(cp.count_nonzero(Ev >= 1e299))
                nsecond += int(cp.count_nonzero(
                    (CA[prog[-1][0]] + SQ5G * CB[prog[-1][0]])
                    >= 0.25 * (cp.abs(e) + SQ5G * cp.abs(f))))
                # ADDENDA V452-2 : classe « aveugle » =
                # la borne premier-ordre depasse le fichet
                # applique (une fois par expression, hors
                # boucle cible) - ces expressions-la ne
                # peuvent ESCAPER l'audit qu'invisibles au
                # float64 ; le certificat les consigne
                ncond += int(cp.count_nonzero(
                    Ev > cp.maximum(net, EPS16 * M)))
                chunk_cands = []
                for ti, tv_ in enumerate(tvals):
                    for sgn in (1.0, -1.0):
                        dd = cp.abs(v - sgn * tv_)
                        # FICHET DE CAPTURE max(NET, 16 eps M)
                        # RETABLI VERBATIM V450 (ADDENDA V452-2
                        # annule par ADDENDA V453-0 - le fichet
                        # 16 Ev etait MESURE infaisable : 28,75
                        # Md'captures, 2-3 ans de tier CPU). La
                        # classe « aveugle » {Ev > fichet} est
                        # calculee UNE FOIS par expression (hors
                        # boucle cible) et CONSIGNEE : le
                        # certificat du tribunal est formule
                        # modulo cette classe, pas modulo une
                        # densite.
                        thr = cp.maximum(net, EPS16 * M)
                        idx = cp.flatnonzero(dd <= thr)
                        if idx.size:
                            chunk_cands.append(
                                (shape, o, (off + idx).get(),
                                 ti, sgn))
                            cnt[ti] += int(idx.size)
                        del dd, idx
                # TIER STREAMED : exact immediat sur le morceau
                det_flag = not first_chunk_done[0]
                for (shape_, o_, qarr, ti, sgn) in chunk_cands:
                    for qq in qarr.tolist():
                        tier_eval(n, shape_, o_, qq, ti, sgn,
                                  det_flag)
                if det_flag and any(len(c[2])
                                    for c in chunk_cands):
                    # le flag s'epingle au PREMIER chunk
                    # NON VIDE du stage (le tout premier
                    # chunk peut etre vide et laisser
                    # l'echantillon determinisme a zero)
                    first_chunk_done[0] = True
                    log("premier chunk non vide : %d "
                        "candidats -> tier streaming ; "
                        "echantillon determinisme %d "
                        "conserve"
                        % (sum(len(c[2]) for c in
                               chunk_cands), len(DET_SAMPLE)))
                del chunk_cands
                del q, R, B, CA, CB, M, e, f, v, Ev
                cp.get_default_memory_pool().free_all_blocks()
            rss("gpu-pass-n%d-forme%d-arbre%d" % (n, shape, o)) \
                if o in (0, NOPS - 1) else None
    return maxM, cnt, (maxEv, nclamp, nsecond, ncond)









# ---------------- passes officielles du TRIBUNAL ---------------------
# filet unique NET = 1e-09 (le filet du tribunal - ADDENDA V452-2
# annule par ADDENDA V453-0 : fichet GPU max(NET, 16 eps M)
# RETABLI verbatim V450 ; rejet tier = ecart exact > NET + marge
# dps-50 ; classe aveugle {Ev > fichet} CONSIGNEE, certificat
# formule modulo elle). Ordre : hauteur 4 d'abord (335 M
# d'expressions, il tranche la HAUTEUR MINIMALE), puis hauteur 5
# (120 Md, il REPRODUIT les valeurs-hits V452 et consigne leur
# provenance height-5). L'etat du tier est SNAPSHOTE par hauteur
# avant reset - rien n'est fusionne a l'aveugle.
nexprs4 = P ** 4 * 5 * 64
nexprs5 = P ** 5 * 14 * 4 ** 4
nexprs = nexprs4 + nexprs5
NET_USED = NET_F
PASS = {}


def snapshot(n, maxM, cnt, ESTAT):
    PASS[n] = {
        "prov": {tn: dict(prov[tn]) for tn in TNAMES},
        "exactct": {g["label"]: exactct[g["label"]]
                    for g in groups},
        "nearhits": {g["label"]: set(nearhits[g["label"]])
                     for g in groups},
        "nearcapped": {g["label"]:
                       len(nearhits[g["label"]]) >= DISTINCT_CAP
                       for g in groups},
        "hits": list(hits),
        "best_true": {tn: (best_true[tn][0], best_true[tn][1],
                           mp.nstr(best_true[tn][2], 12))
                      for tn in TNAMES if best_true[tn] is not
                      None},
        "nexprs": (nexprs4 if n == 4 else nexprs5),
        "ncand": sum(int(x) for x in cnt),
        "cnt": [int(x) for x in cnt],
        "nexact": nexact[0],
        "capsum": dict(capsum),
        "maxM": maxM,
        "ESTAT": ESTAT,
    }


try:
    for _n in (4, 5):
        CAP_NOW = CAND_CAP4 if _n == 4 else CAND_CAP
        reset_tier_state()
        _m, _cnt, _e = gpu_pass(_n, NET_USED)
        snapshot(_n, _m, _cnt, _e)
        log("passe hauteur %d : %d expressions, %d captures GPU, "
            "%d captures <= filet+marge retenues par le tier, "
            "maxM %.3e ; egalites exactes aux valeurs-hits : %s"
            % (_n, PASS[_n]["nexprs"], PASS[_n]["ncand"],
               PASS[_n]["capsum"]["n"], _m,
               {g["label"]: PASS[_n]["exactct"][g["label"]]
                for g in groups}))
        rss("passe-gpu-h%d" % _n)
except TierCapExceeded as _exc:
    log("CAP de retention depassee : %s" % _exc)
    chk("CAND-CAP: retention tier %d <= %d"
        % (capsum["n"], CAND_CAP), False)
    dump("MACHINERY-BROKEN", False)
    sys.exit(1)

chk("SCAN-n_exprs: %d expressions evaluees == (P^4 x 5 x 4^3) + "
    "(P^5 x 14 x 4^4), P=%d%s"
    % (nexprs, P, " (smoke, pool 10 noms CORE tries)" if SMOKE
       else " (CORE 32 booke)"),
    nexprs == nexprs4 + nexprs5)
chk("SONDE-M: pas d'overflow float64 (M_max fin, <= 1e300 : "
    "seuils adaptatifs finis partout) ; M_max = %.3e (h4) / "
    "%.3e (h5) - SURETE non porteuse : tier exact OBLIGATOIRE "
    "et effectif sur TOUTES les captures (ADDENDA V450-1 "
    "verbatim)" % (PASS[4]["maxM"], PASS[5]["maxM"]),
    PASS[4]["maxM"] <= 1e300 and PASS[5]["maxM"] <= 1e300,
    detail="16epsM=%.1e / %.1e" % (EPS16 * PASS[4]["maxM"],
                                   EPS16 * PASS[5]["maxM"]))
chk("SONDE-E (ADDENDA V452-2, fiche retabli V453-0) : AUDIT "
    "consigne, SURETE non porteuse (comme SONDE-M) - fichet = "
    "max(NET,16 eps M) et la borne premier-ordre Ev est mesuree "
    "partout : h4 maxEv=%.3e, nclamp=%d, nsecond=%d, CLASSE "
    "AVEUGLE ncond=%d (%.4f %%) ; h5 maxEv=%.3e, nclamp=%d, "
    "nsecond=%d, ncond=%d (%.4f %%) - seule la classe aveugle "
    "peut echapper a l'audit sans que le float64 le voie, et le "
    "certificat du tribunal est formule modulo elle"
    % (PASS[4]["ESTAT"][0], PASS[4]["ESTAT"][1],
       PASS[4]["ESTAT"][2], PASS[4]["ESTAT"][3],
       100.0 * PASS[4]["ESTAT"][3] / nexprs4,
       PASS[5]["ESTAT"][0], PASS[5]["ESTAT"][1],
       PASS[5]["ESTAT"][2], PASS[5]["ESTAT"][3],
       100.0 * PASS[5]["ESTAT"][3] / nexprs5),
    True,
    detail="h4=%s h5=%s" % (str(PASS[4]["ESTAT"]),
                            str(PASS[5]["ESTAT"])))
chk("T0-hits-reproduction: toute valeur-hit lue de l'artefact "
    "V452 reapparaite a hauteur 5 par EGALITE EXACTE de chaines "
    "de paires (machinerie V452 rejouee, pas re-chassee au "
    "hasard) : %s%s"
    % ({g["label"]: PASS[5]["exactct"][g["label"]]
        for g in groups},
       "" if not SMOKE else " (SMOKE pool 10 : les expressions "
                            "V452 ne vivent pas dans le pool - "
                            "garde NON portable au smoke, "
                            "consignee sans effet)"),
    (True if SMOKE else all(PASS[5]["exactct"][g["label"]] >= 1
                            for g in groups)))

# ---------------- consignation des passes ----------------------------
data["hits_par_hauteur"] = {n: PASS[n]["hits"] for n in (4, 5)}
data["meilleurs_ratages"] = {n: PASS[n]["best_true"]
                             for n in (4, 5)}
data["n_exact_checked"] = {n: PASS[n]["nexact"] for n in (4, 5)}
data["provenances"] = {n: {tn: PASS[n]["prov"][tn]
                           for tn in TNAMES} for n in (4, 5)}
rss("tier-fini")

# ---------------- T0-determinisme (garde bookee) ---------------------
okdet = len(DET_SAMPLE) > 0
det_detail = "sample=%d (echantillon : premier chunk non vide " \
             "de la DERNIERE passe, hauteur %d)" % (
                 len(DET_SAMPLE), DET_SAMPLE[0][0] if DET_SAMPLE
                 else 0)
if okdet:
    with mp.workdps(50):
        bw, bstr, bd = None, None, None
        for (n, shape, o, qq, ti, sgn, dstr, pstr0) in DET_SAMPLE:
            if n == 5:
                ops = ops4(o)
                iq = decode_q5(qq)
                pr = exact_tree5(
                    shape, [pool[NAMES[i]] for i in iq], ops)
            else:
                ops = ops4(o)[1:]
                iq = decode_q4(qq)
                pr = exact_tree4(
                    shape, [pool[NAMES[i]] for i in iq], ops)
            if pr is None:
                continue
            d = abs(sgn * pm2mp_cached(pr) - targets[TNAMES[ti]])
            if bd is None or d < bd:
                bw, bstr, bd = (n, shape, o, qq, ti, sgn), \
                    pstr(pr), d
        ent = next((s for s in DET_SAMPLE
                    if s[:6] == bw), None)
        okdet = (bd is not None and ent is not None
                 and mp.nstr(bd, 30) == ent[6] and bstr == ent[7])
        det_detail += (" ; meilleur=%s dev=%s identique (bit a "
                       "bit nstr30 + pair exact) au premier "
                       "passage" % (bw, mp.nstr(bd, 10)
                                    if bd is not None else None))
chk("T0-determinisme: re-evaluation des %d premiers candidats "
    "captures en fin de run -> meilleur ecart et provenance "
    "IDENTIQUES a 0.0e+00 (tier streaming stateless)"
    % len(DET_SAMPLE), okdet, detail=det_detail)

# ---------------- T0-melange-audit (graines 4520-4525) ---------------
# RE-CIBLE ADDENDA V452-1 : c'est le DETECTEUR D'ACCORD DES
# MOTEURS (decode_q5 / formes Catalan / chiffres d'operateurs),
# plus un test de conditionnement. L'hote rejoue la MEME
# recurrence d'erreur (EA,EB) que popair5E GPU ; la garde exige
# ecart <= max(1e-12, 64 Ev_host). Un desaccord de decode
# tombe a O(|v|) et fait tomber la garde ; un cas mal
# conditionne (le melange en defaut du run #1 : ecart 1,5e+07
# sur une racine a 1,9e+15, chaines de divisions) passe par sa
# PROPRE borne. Pires ratios consignes.
def host_treeE(n, shape, ops, pairs):
    LEAFR = SHAPE_LEAFREG if n == 5 else LEAFREG4
    PROGT = SHAPE_PROG if n == 5 else PROG4
    reg = [None] * 9
    eA = [0.0] * 9
    eB = [0.0] * 9
    for rid, x in zip(LEAFR[shape], pairs):
        reg[rid] = x
        eA[rid] = EPS1 * abs(x[0])
        eB[rid] = EPS1 * abs(x[1])
    for i, (dst, s1, s2) in enumerate(PROGT[shape]):
        x, y = reg[s1], reg[s2]
        if x is None or y is None:
            reg[dst] = None
            continue
        X1 = abs(x[0]) + SQ5 * abs(x[1])
        X2 = abs(y[0]) + SQ5 * abs(y[1])
        ea1, eb1, ea2, eb2 = eA[s1], eB[s1], eA[s2], eB[s2]
        k = ops[i]
        if k in (0, 1):
            z = ea1 + ea2 + EPS1 * (X1 + X2)
            w = eb1 + eb2 + EPS1 * (X1 + X2)
            if k == 0:
                reg[dst] = (x[0] + y[0], x[1] + y[1])
            else:
                reg[dst] = (x[0] - y[0], x[1] - y[1])
            eA[dst], eB[dst] = z, w
        elif k == 2:
            t = (X2 * ea1 + X1 * ea2 + 5.0 * (X2 * eb1
                                              + X1 * eb2)
                 + 6.0 * EPS1 * X1 * X2)
            reg[dst] = (x[0] * y[0] + 5.0 * x[1] * y[1],
                        x[0] * y[1] + x[1] * y[0])
            eA[dst], eB[dst] = t, t
        else:
            den = y[0] * y[0] - 5.0 * y[1] * y[1]
            if den == 0.0:
                reg[dst] = None
                continue
            na = x[0] * y[0] - 5.0 * x[1] * y[1]
            nb = x[1] * y[0] - x[0] * y[1]
            absd = abs(den)
            derr = 12.0 * X2 * (ea2 + eb2) + 6.0 * EPS1 * X2 * X2
            t = (X2 * ea1 + X1 * ea2 + 5.0 * (X2 * eb1
                                              + X1 * eb2)
                 + 6.0 * EPS1 * X1 * X2)
            za = (t / absd + abs(na) * derr / (absd * absd)
                  + EPS1 * abs(na) / absd)
            wb = (t / absd + abs(nb) * derr / (absd * absd)
                  + EPS1 * abs(nb) / absd)
            reg[dst] = (na / den, nb / den)
            eA[dst], eB[dst] = za, wb
    r = reg[PROGT[shape][-1][0]]
    return r, eA[PROGT[shape][-1][0]] + SQ5 * eB[
        PROGT[shape][-1][0]]


rng_master = np.random.default_rng(4520)
worst = 0.0
worstE = 0.0
melt_ok = True
melt_n = 0
with mp.workdps(50):
    for m in range(MELANGE_N):
        n_ = 5 if m % 2 else 4
        shape = int(rng_master.integers(14 if n_ == 5 else
                                        SHAPES4))
        o = int(rng_master.integers(256 if n_ == 5 else 64))
        qq = int(rng_master.integers(P ** n_))
        ops = ops4(o) if n_ == 5 else ops4(o)[1:]
        iq = decode_q5(qq) if n_ == 5 else decode_q4(qq)
        xs = [pool[NAMES[i]] for i in iq]
        pr = (exact_tree5(shape, xs, ops) if n_ == 5
              else exact_tree4(shape, xs, ops))
        if pr is None:
            continue
        pairs = [(float(x[0]), float(x[1])) for x in xs]
        hf, Evh = host_treeE(n_, shape, ops, pairs)
        if hf is None:
            continue
        ve = pm2mp_cached(pr)
        vf = hf[0] + hf[1] * SQ5
        Mh = max(max(abs(a) for a in pairs[i] + pairs[i])
                 for i in range(n_))
        Mh = max(Mh, abs(hf[0]), abs(hf[1]))
        err = abs(vf - ve)
        worst = max(worst, err / max(Mh, 1e-300))
        worstE = max(worstE, err / max(Evh, 1e-300))
        melt_n += 1
        if err > max(1e-12, 64.0 * Evh):
            melt_ok = False
chk("T0-melange-audit (RE-CIBLE V452-1): melanges aux graines "
    "4520-4525 : la passe GPU (paires float64, decode base P, "
    "formes/operateurs) et le tier EXACT (Fraction Q(sqrt5)) "
    "designent la MEME valeur de paire a l'interieur de x64 la "
    "borne d'erreur premier-ordre Ev rejouee par l'hote sur le "
    "MEME graphe (plancher absolu 1e-12) - detecteur d'accord "
    "des moteurs (un desaccord decode_q / formes Catalan / "
    "chiffres d'operateurs tombe a O(|v|)), plus un test de "
    "conditionnement ; tries=%d evaluatees=%d, pire ecart "
    "relatif vs Mh %.2e (CONSIGNE), pire ratio ecart/Ev %.2e "
    "(attendu <= 64 par construction)"
    % (MELANGE_N, melt_n, worst, worstE),
    melt_ok and melt_n >= 190)

# ---------------- T-ISOLEMENT : densite autour des valeurs-hits ------
# donnees du tribunal, JAMAIS verdict portees : pour chaque valeur-
# hit, nombre d'expressions CAPTUREES a egaler la valeur EXACTEMENT
# (chaines de paires, zero angle mort) aux hauteurs 4 et 5, et
# nombre de VALEURS DISTINCTES capturees a +-1e-09 (minorant si
# CAP). C'est la table d'isolement bookee ; la chance n'a plus de
# garde E_false ici - le tribunal ne se prononce pas au seuil, il
# compare des hauteurs et des multiplicites.
iso = {}
for g in groups:
    lab = g["label"]
    near = PASS[4]["nearhits"][lab] | PASS[5]["nearhits"][lab]
    iso[lab] = {
        "valeur": pstr(g["pair"]),
        "egales_exactes_h1_h3_A0": [
            len(A0[lab]["exactes_pool62"]),
            len(A0[lab]["exactes_core"])],
        "egales_exactes_h4": PASS[4]["exactct"][lab],
        "egales_exactes_h5": PASS[5]["exactct"][lab],
        "valeurs_distinctes_+-1e-09": len(near),
        "cap_+-1e-09": (PASS[4]["nearcapped"][lab]
                        or PASS[5]["nearcapped"][lab]),
        "formes_consiees": exactforms[lab][:EQ_PROV_CAP],
    }
data["isolement"] = iso
chk("chance: TABLE D'ISOLEMENT consignee (donnees, ne porte "
    "aucun statut) : %s" % {k: [v["egales_exactes_h4"],
                                v["egales_exactes_h5"],
                                v["valeurs_distinctes_+-1e-09"]]
                            for k, v in iso.items()}, True,
    detail=str({k: [v["egales_exactes_h4"],
                    v["egales_exactes_h5"],
                    v["valeurs_distinctes_+-1e-09"],
                    "CAP" if v["cap_+-1e-09"] else ""]
                for k, v in iso.items()}))

# ---------------- determinisme structurel (fin de run) ---------------
# table transcendantale RE-EVALUEE en fin de run : identique a
# 0,0e+00 ; idem pour la liste des egalites exactes A0 (hash).
hab_order2, hab_emits2, hab_emit_n2 = hab_generate()
hab_table2, hab_insc2 = hab_table_of(hab_order2)
chk("T0-determinisme-habitat: table transcendantale re-evaluee "
    "en fin de run -> emets %d/%d, distincts %d/%d, table et "
    "inscrites IDENTIQUES a 0,0e+00 (aucune graine : le "
    "determinisme est structurel)"
    % (hab_emits, hab_emits2, n_hab, len(hab_order2)),
    hab_emits2 == hab_emits and hab_emit_n2 == hab_emit_n
    and len(hab_order2) == n_hab and hab_table2 == hab_table
    and hab_insc2 == hab_inscrites)
del hab_order2
gc.collect()
A0_EQS = {g["label"]: A0[g["label"]]["exactes_pool62"]
          for g in groups}


def eqs_hash(d):
    return hashlib.sha1(repr(sorted((k, sorted(v)) for k, v
                                    in d.items())).encode()
                        ).hexdigest()


eqs_replay = {g["label"]: [name for vstr, name in exprs.items()
                           if vstr == g["key"]
                           or vstr == pstr(pneg(g["pair"]))]
              for g in groups}
chk("T0-a0-rejoue: liste des egalites exactes A0 (replay V420 "
    "rejoue sur les memes valeurs enumerees) : hash identique a "
    "0,0e+00 (%s / %s egalites)"
    % (sum(len(v) for v in A0_EQS.values()),
       sum(len(v) for v in eqs_replay.values())),
    eqs_hash(A0_EQS) == eqs_hash(eqs_replay))

# ---------------- datum-audit ----------------------------------------
src_txt = open(os.path.join(
    HERE, "V453_twin_tribunal_transcendental_scan.py")).read()
codons = set()


def add_codons(s):
    for run in re.findall(r"\d{9,}", str(s)):
        for L in range(9, len(run) + 1):
            codons.add(run[:L])


for val in (obs, target, mu_req, leaf, sum_factor):
    add_codons(repr(float(val)))
for h in raw_hits:
    add_codons(h["value"])
c_hits = sorted(c for c in codons if c in src_txt)
chk("datum-audit: %d codons (>= 9 chiffres) des cinq cibles "
    "lues d'artefacts (coefficient V308, target_deficit V414, "
    "mu_req V325, feuille V209, sum_factor recalculee) PLUS les "
    "paires-exactes des 9 hits V452 : ZERO litterale dans la "
    "source (les valeurs-hits ne sont PAS cablhees dans le "
    "script - elles ne vivent que dans l'artefact relu)"
    % len(codons), not c_hits, detail="hits=%s" % c_hits)

# ---------------- verdicts bookees -----------------------------------
# toutes les gardes portent le statut machine, SAUF les lignes
# de donnees prefixees "chance:" (table d'isolement = donnees).
guards_ok = all(c["ok"] for c in checks
                if not c["name"].startswith("chance:"))

# HAUTEUR MINIMALE par valeur-hit (habitat CORE32, EGALITE
# EXACTE de chaines de paires - zero angle mort) : A0 solde les
# hauteurs 1..3, la passe 4 tranche, la passe 5 confirme.
hmin = {}
for g in groups:
    lab = g["label"]
    if A0[lab]["exactes_core"]:
        hmin[lab] = 3
    elif PASS[4]["exactct"][lab] >= 1:
        hmin[lab] = 4
    elif PASS[5]["exactct"][lab] >= 1:
        hmin[lab] = 5
    else:
        hmin[lab] = None
data["hauteur_minimale_par_hit"] = hmin
log("hauteur minimale (CORE32, egalite exacte) : %s" % hmin)

if not guards_ok:
    status, okV = "MACHINERY-BROKEN", False
elif hab_inscrites:
    status, okV = ("TRANSCENDANTAL-INSCRIT-"
                   + hab_inscrites[0][0]), True
else:
    status, okV = "TRANSCENDANTAL-CONSIGNE", True

data["nets_used"] = ("filet du TRIBUNAL 1e-09 (tier : ecart "
                     "exact <= 1e-09 + marge dps-50 ; HIT "
                     "tol par cible max(1e-9, 1e-9|cible|)) ; "
                     "fichet GPU max(1e-09, 16 eps M) RETABLI "
                     "verbatim V450 (ADDENDA V452-2 annule par "
                     "ADDENDA V453-0)")
data["n_exprs"] = {"hauteur_4_CORE32": nexprs4,
                   "hauteur_5_CORE32": nexprs5,
                   "total_GPU": nexprs,
                   "habitat_transcendantal": n_hab,
                   "replay_height3_pool62": len(exprs)}
data["n_candidates"] = {n: PASS[n]["ncand"] for n in (4, 5)}
data["retention_tier"] = {n: PASS[n]["capsum"] for n in (4, 5)}
data["maxM"] = {n: "%.3e" % PASS[n]["maxM"] for n in (4, 5)}
data["adaptive"] = ("seuil par expression = max(filet, 16 eps "
                    "M_i) ; M_i = max des composantes de paires "
                    "aux feuilles et a la racine (ADDENDA "
                    "V450-0 verbatim ; ADDENDA V453-0 retablit "
                    "ce fichet apres la mesure d'infaisabilite "
                    "V452-2 du fichet 16 Ev)")
data["E_audit"] = {
    "note": ("la passe suit la borne d'erreur premier-ordre "
             "(EA,EB) par recurrence conservatrice (popair5E) ; "
             "le certificat du tribunal est formule MODULO la "
             "classe AVEUGLE {Ev > fichet applique} - seule "
             "cette classe peut echapper a l'audit sans que le "
             "float64 le voie"),
    "par_hauteur": {n: {
        "maxEv": "%.3e" % PASS[n]["ESTAT"][0],
        "n_plafonds_1e299": PASS[n]["ESTAT"][1],
        "n_ev_ge_quart_v": PASS[n]["ESTAT"][2],
        "n_classe_aveugle": PASS[n]["ESTAT"][3],
        "pct_classe_aveugle": "%.4f" % (
            100.0 * PASS[n]["ESTAT"][3] / PASS[n]["nexprs"]),
    } for n in (4, 5)}}
data["pool_choice"] = ("CORE 32 booke (32^4 x 5 x 4^3 + 32^5 x "
                       "14 x 4^4) ; campagne 62 noms a hauteur "
                       "5 = 3,28e+12 expressions consignee non "
                       "bookee")
data["shapes4_preorder"] = [preorder_code(t)
                            for t in sorted(gen_shapes(4),
                                            key=preorder_code)]
data["shapes5_preorder"] = pre_order_codes()
data["replay_height3"] = {"distinct": len(exprs),
                          "best": {k: replay_best[k][:3]
                                   for k in replay_best}}
data["memory"] = {"rss_peaks_mb": RSS_PEAKS,
                  "host_note": "scope systemd MemoryMax 1200M "
                               "(valeur V450), MemorySwapMax=0, "
                               "nice 19, BLAS 1 fil ; chunks GPU "
                               "<= 2 Go VRAM ; tier EXACT "
                               "streamed interleave : RAM hote = "
                               "O(chunk) + habitat transcendantal "
                               "(libere avant les passes GPU), "
                               "cache pm2mp borne %d ; GPU 0 du "
                               "moteur jamais visible"
                               % PM_CACHE_CAP}
data["verdict_tree"] = {
    "TRANSCENDANTAL-INSCRIT-<cible>": ("volet B : une forme de "
        "l'habitat phi/pi/e/ln egale une cible OPEN a 1e-12 avec "
        "un isolement x100 - la porte est posee, le pli ECRIRA "
        "le booking de la suite (pattern V437), papier non "
        "touche"),
    "TRANSCENDANTAL-CONSIGNE": ("zero inscription transcendantale "
        "aux portes bookees ; table des meilleures distances par "
        "cible consignee ; volet A : les valeurs-hits V452 ont "
        "leur hauteur minimale tranchee - DONNEES de dossier, "
        "aucun statut de la maitresse O8 n'est modifie"),
    "MACHINERY-BROKEN": "une garde T0 est tombee"}
data["next"] = (
    "volet A : hauteurs minimales consignees %s - si toutes "
    "valent 5, les hits V452 sont DES formes de hauteur 5 (la "
    "nappe n'est pas un niveau plus bas deguise) et "
    "l'isolement (valeurs distinctes +-1e-09, formes consiees) "
    "porte seul la discussion de provenance ; volet B : %s. Le "
    "papier (question maitresse O8) n'est PAS touche par ce "
    "scan."
    % (hmin,
       "inscription TRANSCENDANTALE aux portes bookees - le pli "
       "ecrira le booking de la suite" if hab_inscrites
       else "zero inscription aux portes 1e-12/x100 - l'habitat "
            "transcendantal est consigne comme habitat vide aux "
            "portes bookees"))

chk("VERDICT: %s - papier NON touche par le scan" % status,
    okV, detail=status)
dump(status, okV)
if SMOKE:
    log("DEV-SMOKE complete: status %s dumpue en _smoke.json, NON "
        "officiel" % status)
sys.exit(0 if okV else 1)
