r"""V455 - super-structure height-5 scan, POOL 62 ENTIER.

BOOKING (2026-11-18, commit 7d358fd3, suite 320,
root_rebuild, tier 1, GPU 1 + CPU, ordre auteur « fait tous ») :
dernier habitat algebrique NON FERME pour la maitresse O8 - la
campagne 62 noms a hauteur 5, consignee NON BOOKEE dans V452
(data.pool_choice) et V453. V420 a ferme la hauteur <= 3
(20 805 valeurs exactes, pool 62), V450 a ferme la hauteur 4
(4 728 427 520 expressions, pool 62, zero hit 1e-09), V452 a
ferme la hauteur 5 sur CORE 32 (1,20e+11, NAPPE sur le jumeau).
CE SCAN : POOL = 62 noms entiers, hauteur 5 :
62^5 x 14 x 4^4 = 3 283 420 069 888 expressions (garde de
compte ecrite symboliquement P^5 x 14 x 4^4 avec P=62, jamais
le decimal ; le compte est calcule, pas enonce) - 27,3 x V452,
budget wall ~2 jours GPU 1, run lance en arriere-plan (service
nomme) pour que la session continue.
Machinerie : reprise VERBATIM de V452 (formes catalanes,
constructeur unique GPU/tier, popair5E + SONDE-E/M, tier exact
streamed interleave, T0-melange graines 4550-4555,
T0-determinisme, table des ratages ADDENDA V450-2). Clean cut
V452->V455 : MODE PROBE et MODE COMPTE-SONDE SUPPRIMES (le
PROBE V452 avait tranche le filet a 1e-05 ; ADDENDA V452-2 a
mesure l'infaisabilite du fichet 16 Ev) - filet booke UNIQUE
1e-05, pas de ladder (CAND-CAP 2e9 depasse = MACHINERY-BROKEN,
addenda avant tout redescote). T0-INVERSION de la garde
d'inclusion : ici les 62 noms contiennent TOUS les noms des
records V420/V450 - les CINQ cibles OPEN ont un attendu relu
de l'artefact V450 (best_exact_height4, pool 62) ; la garde
exige meilleur ratage height-5 <= attendu par cible (les
formes degenerees x*x/x et x+x-x de V450 peuplent exactement
le height-5 : la garde attrape un bug de tier/decode, pattern
V450-2). DONNEE de lignee consignee par V454 (ADDENDA V454-0) :
le nom sqrt5 du pool vaut (0,0) dans la lignee (alias inerte) -
le scan reste un SUPERSET de valeurs, certificats intacts.

FORMES : les 14 arbres binaires complets ordonnes a 5 feuilles
(Catalan C_4), generees par shapes5() dans ce script (aucun
equivalent dans le corpus), TRIEES par parcours pre-ordre (le
code binaire pre-ordre est consigne dans le json) ; arbres
d'operateurs 4^4 = 256 sur {+ - * /} (noeuds numerotes en
ordre de construction post-ordre, MEME semantique de chiffres
de base 4 que V450).

Passe GPU 1 (ordre auteur ; GPU 0 du moteur jamais visible) :
arithmetique de paires Q(sqrt5) en float64, decode_q base 62
sur 5 chiffres ; prefiltre par cible et par signe au fichet
max(filet, 16 eps M) (ADDENDA V450-0/1 verbatim) - ADDENDA
V452-2 : le fichet max(NET,16 Ev) booke par V452-1 est MESURE
infaisable (COMPTE-SONDE height-5 CORE32, results/
v452_count_E.json : 28 750 526 164 captures = 2,4 % de
l'espace par couple cible-signe, tier ~2,3 annees CPU, ladder
plate en NET) ; a profondeur 5 avec divisions le float64 ne
porte PAS le certificat exhaustif (l'erreur reelle des
expressions a chaines de divisions explosee vaut 1e+50 et
plus). La borne d'erreur premier-ordre (EA,EB), propagee par
recurrence conservatrice sur le graphe des operateurs
(popair5E), reste calculee comme AUDIT : SONDE-E consigne
maxEv, plafonnements 1e+299, nsecond (Ev >= 0,25|v|) et
ncond = CLASSE AVEUGLE {Ev > fichet applique} - le certificat
rendu est formule modulo cette classe consignee. SONDE-M
(M_max <= 1e300). Tier exact OBLIGATOIRE sur tous les
captures. TIER EXACT STREAMED
INTERLEAVE (durcissement du pli V450 qui gardait la liste
globale des candidats) : RIEN n'est stocke entre morceaux -
a chaque chunk GPU, exact_tree5 (Fraction + Q(sqrt5), copie de
exact_tree V450 etendue aux 14 formes / 5 feuilles) est rejoue
immediatement sur les candidats du morceau, puis del ; RAM
hote = O(chunk). Cache pm2mp borne : vide au-dela de 2 000 000
entrees (consigne).

Gardes T0 (recopie V450 verbatim) : T0-i / T0-ii / T0-iii
(feuilles exactes V417, projecteur exact Pi^2 = Pi tr = (3,0),
12 poids de face (1/4, 0)) ; T0-pool 62 ; T0-core 32 ;
T0-replay-distinct (enumeration hote E1/E2/E3 de V420 rejouee,
compte distinct 20 805) ; T0-replay-best (5 meilleurs ratages
V420 relus de SON artefact, 4 chiffres) ; T0-composantes-pool ;
SCAN-n_exprs (P^5 x 14 x 4^4) ; SONDE-M ; SONDE-E AUDIT
(V452-2 - consigne maxEv/plafonds/nsecond/ncond = classe
aveugle {Ev > fichet}, ne porte PAS le statut machine) ;
CAND-CAP 2 000 000 000 (attendu
~1,58e9 : densite de capture V452 4,8e-04/exp x 3,28e12) ;
filet booke UNIQUE 1e-05, PAS de ladder - depassement =
MACHINERY-BROKEN puis ADDENDA consomme avant redescote, jamais
une reduction silencieuse de la science ; le seuil adaptatif
conserve la soundite quel que soit le filet)
; T0-melange-audit RE-CIBLE V452-1 (200 melanges aux graines
4550-4555 : la passe GPU et le tier EXACT designent la MEME
valeur de paire a l'interieur de x64 la borne d'erreur Ev
rejouee par l'hote sur le MEME graphe (plancher 1e-12) -
detecteur d'accord decode/formes/operateurs entre les deux
moteurs, plus de faux-positifs de conditionnement) ; T0-determinisme (re-evaluation en fin
de run des 50 000 premiers candidats captures : meilleur
identique a 0.0e+00) ; T0-inclusion POOL 62 (meilleur ratage
height-5 <= attendu booke par cible, attendu = min des records
RELUS a runtime des artefacts V420 (height<=3) et V450
(best_exact_height4, pool 62) - les CINQ cibles ont un
attendu, la garde ne sert plus de la sanity ; les formes
degenerees de V450 (x*x/x, x+x-x) peuplent exactement
l'enumeration height-5 : un ratage strictement pire que le
record V450 signalerait le tier ou le decode en faute, pattern
V450-2) ; chance (E_false sur
valeurs DISTINCTES avec CAP consigne 500 000 par cible, garde
(E_false <= 0.1) or not hits - cette garde ne porte PAS le
verdict NAPPE, qui est un statut booke) ; datum-audit.

Table des ratages officiels : protocole ADDENDA V450-2 verbatim
- min-exact du tier + top-24 d'ecarts float par (cible, signe,
bloc=forme x arbre) revalides EXACTEMENT, dedupes par cle
(forme, arbre, q).

Cibles : les CINQ cibles OPEN lues des artefacts (coefficient
observe V308 ; target_insertion V414 ; sum_factor = observed /
feuille^10 recalculee au runtime ; mu_req V325 ; jumeau
d'horloge 0,199998 - litterale autorisee au titre de V420).
Aucun codon decimal des cibles lues n'apparait dans la source -
la garde datum-audit le verifie.

Le MODE PROBE de V452 n'est PAS rejoue (clean cut) : il avait
deja tranche le filet a 1e-05 (ADDENDA V452-0 consomme) et la
prediction height-5 CORE32 n'apporte rien au pool 62 - la
densite de capture pool 62 height-5 attendue (~1,58e9) est
consignee dans le booking par densite V452 x 27,3 et verifiee
par la garde CAND-CAP en fin de passe.

Verdicts bookees : HAUTEUR-5-POOL62-VIDEE (zero hit exact
1e-09 - certificat exhaustif modulo la classe AVEUGLE consignee
sur l'habitat POOL 62 a hauteur 5) ; HAUTEUR-5-POOL62-HIT-NAPPE
(>= 1 hit et E_false > 0.1 - hits = densite annoncee, JAMAIS un
claim ; le tribunal de la valeur, pattern V453, sera ecrit au
pli) ; HAUTEUR-5-POOL62-HIT-ISOLE (>= 1 hit et E_false <= 0.1 -
le chemin « solution » ; le pli ecrira le booking du tribunal
dans le MEME pli, pattern V437) ; MACHINERY-BROKEN (une garde
T0 tombe, CAND-CAP inclus). Hygiene : run en ARRIERE-PLAN
(service nomme, garde de pret sur le log) - la session continue
(moteur G3-G4 pendant le scan) ; ORDRE AUTEUR « utilise GPU 1
et sa VRAM pour eviter de saturer la RAM » : scope systemd
MemoryMax 2500M, MemorySwapMax=0, nice 19, BLAS 1 fil ; chunks
GPU 20 M (~5 Go VRAM, GPU 1 dedie 24 Go), cache pm2mp hote
750 k ; sondes VmHWM ; journal d'execution hors-depot. Papier
NON touche par le scan.
"""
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
SMOKE = os.environ.get("V455_DEV_SMOKE") == "1"
NET_USED = 1e-5          # filet booke UNIQUE (ADDENDA V452-0 :
                         # le PROBE V452 a tranche 1e-05 ; pas
                         # de ladder V455 - voir docstring)
# ORDRE AUTEUR 2026-11-18 : « utilise GPU 1 et sa VRAM pour
# eviter de saturer la RAM » - hygiene machine ajustee : chunks
# GPU 20 M (~5 Go VRAM sur les 24 Go de GPU 1 dedie, au lieu de
# 10 M/~2,4 Go chez V452), cache pm2mp hote borne a 750 k
# entrees (le tier Fraction est forcement hote - on menage sa
# place : recal ~100 ns par entree perdue, negligeable devant
# le passe GPU), scope systemd abaisse a 2500M (RAM hote libre
# ~4 Go sur cette machine, GPU 0 du moteur consomme le reste).
CHUNK = 4_000_000 if SMOKE else 20_000_000
COMP_GUARD = 1e24  # garde de SURETECTION : 16 eps M <= 3,6e8
CAND_CAP = 1_000_000 if SMOKE else 2_000_000_000
# (attendu officiel ~1,58e9 captures : densite V452 4,8e-04/exp
# x 3,28e12 ; depassement = MACHINERY-BROKEN + ADDENDA, jamais
# une descente silencieuse ; smoke : cap 1M au filet 1e-05 sur
# le pool 10, valeur mesuree au smoke V452)
DISTINCT_CAP = 500_000
PM_CACHE_CAP = 750_000   # borne RAM hote (ordre auteur : VRAM
                         # pousseee, RAM menagee - voir le bloc
                         # CHUNK)
NSMOKE_POOL = 10
DETM_N = 50_000
MELANGE_N = 200
MELANGE_SEEDS = [4550, 4551, 4552, 4553, 4554, 4555]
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
    out = {"id": "V455_superstructure_pool62_height5_scan",
           "tier": 1, "suite": 320,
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
                              "V420/V419/V417 ; les cinq cibles "
                              "OPEN lues des artefacts V308/"
                              "V414/V325/V209 (sum_factor "
                              "recalculee au runtime) ; replay "
                              "garde : compte distinct 20 805 et "
                              "meilleurs ratages relus de "
                              "l'artefact V420 ; decision bookee "
                              "POOL 62 ENTIER a hauteur 5 (la "
                              "campagne consignee NON BOOKEE par "
                              "V452/V453 = 3 283 420 069 888 "
                              "expressions, executee ici) ; "
                              "genealogie : V420 (hauteur <= 3 "
                              "fermee, pool 62) puis V450 "
                              "(hauteur 4 fermee, pool 62) puis "
                              "V452 (hauteur 5 CORE 32, NAPPE) "
                              "puis V453/V454 (tribunal + "
                              "nommees) puis CE scan (hauteur 5, "
                              "POOL 62 - dernier habitat "
                              "algebrique)"),
               "witness_semantics": ("toute expression de 5 "
                                     "nombres certifies du POOL "
                                     "62 avec 4 operations "
                                     "binaires {+ - * /} sur les "
                                     "paires exactes Q(sqrt5) ; "
                                     "le filet float64 large ne "
                                     "presume rien - le seuil "
                                     "adaptatif max(filet,16 eps "
                                     "M) garantit qu'aucun hit "
                                     "exact ne disparait pour "
                                     "les expressions ou la "
                                     "passe float64 est saine "
                                     "au premier ordre (Ev <= "
                                     "fichet applique) ; la "
                                     "classe AVEUGLE {Ev > "
                                     "fichet} est MESUREE "
                                     "(ncond, SONDE-E) et "
                                     "consignee - a profondeur "
                                     "5 avec divisions, le "
                                     "float64 ne peut pas "
                                     "porter davantage "
                                     "(ADDENDA V452-2) ; hit = "
                                     "identite exacte verifiee "
                                     "dps50 avec provenance")},
           "data": data, "checks": checks,
           "property": ("height-5 exhaustive scan over the "
                        "booked POOL-62 habitat (P^5 x 14 "
                        "Catalan x 4^4 ops, count computed not "
                        "stated) against the five artifact-read "
                        "OPEN targets, streamed exact tier, GPU "
                        "1 prefilter under the adaptive "
                        "threshold; no dial, paper untouched")}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(
            resdir, "v455_superstructure_pool62_height5_scan%s"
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

# ---------------- inclusion bookee : attendus POOL-62 relus --------
# (les formes degenerees de V420/V450 - feuilles dupliquees +
# arbres annulants x*x/x, x+x-x - peuplent exactement
# l'enumeration height-5 du pool 62 : les CINQ cibles ont un
# attendu relu des artefacts, la garde attrape un bug de tier
# ou de decode, pattern V450-2 ; plus de special-case CORE32 :
# le pool 62 contient tous les noms des records)
inclusion_expected = {}
for tn in targets:
    cands_exp = []
    key420 = ("target_insertion_0.96388" if tn == "target_insertion"
              else "clock_twin_0.1999980" if tn == "clock_twin"
              else tn)
    e420 = best420.get(key420)
    if e420:
        cands_exp.append(("V420", e420[0], mp.mpf(e420[2])))
    e450 = v450["data"]["best_exact_height4"].get(tn)
    if e450:
        cands_exp.append(("V450", e450["expr"],
                          mp.mpf(e450["dev_exact"])))
    if cands_exp:
        inclusion_expected[tn] = min(cands_exp, key=lambda c: c[2])
    else:
        inclusion_expected[tn] = None
data["inclusion_expected"] = {
    tn: (None if inclusion_expected[tn] is None else
         [inclusion_expected[tn][0], inclusion_expected[tn][1],
          mp.nstr(inclusion_expected[tn][2], 10)])
    for tn in targets}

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





# ---------------- noms du scan (POOL 62 entier ; smoke 10) ----------
if SMOKE:
    NAMES = sorted(core_names)[:NSMOKE_POOL]
else:
    NAMES = sorted(pool)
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


# liveness par forme : registre libre apres sa derniere lecture
def liveness(shape):
    prog = SHAPE_PROG[shape]
    last = {}
    for i, (dst, s1, s2) in enumerate(prog):
        last[s1] = i
        last[s2] = i
    return last


LIVENESS = [liveness(s) for s in range(14)]

# ---------------- tier exact STREAMED (etat global du run) -----------
hits = []
hitvals = set()
distinct_near = {tn: set() for tn in TNAMES}
distinct_capped = {tn: False for tn in TNAMES}
best_true = {tn: None for tn in TNAMES}
nexact = [0]
_mpcache = {}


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


def tier_eval(shape, o, qq, ti, sgn, net_used, det_flag):
    tn = TNAMES[ti]
    tv_ = targets[tn]
    tol = max(mp.mpf(10) ** -9, mp.mpf(10) ** -9 * abs(tv_))
    ops = ops4(o)
    nexact[0] += 1
    i5 = decode_q5(qq)
    pr = exact_tree5(shape, [pool[NAMES[i]] for i in i5], ops)
    if pr is None:
        return
    mv = pm2mp_cached(pr)
    d = abs(sgn * mv - tv_)
    bt = best_true[tn]
    if bt is None or d < bt[2]:
        best_true[tn] = (provenance5(shape, i5, ops), pstr(pr), d)
    if d <= 2 * net_used:
        S = distinct_near[tn]
        if len(S) < DISTINCT_CAP:
            S.add(phash(pstr(pr)))
        else:
            distinct_capped[tn] = True
    if d <= tol:
        key = (pstr(pr), tn)
        if key not in hitvals:
            hitvals.add(key)
            hits.append({"expr": provenance5(shape, i5, ops),
                         "value": pstr(pr),
                         "target": tn,
                         "dev": mp.nstr(d, 3)})
    if det_flag and len(DET_SAMPLE) < DETM_N:
        DET_SAMPLE.append((shape, o, int(qq), ti, sgn,
                           mp.nstr(d, 30), pstr(pr)))


# ---------------- passe GPU height-5 (paires float64) ----------------
def gpu_pass5(net, collect=True):
    best_blocks = {}
    maxM = 0.0
    maxEv = 0.0
    nclamp = 0
    nsecond = 0
    ncond = 0
    cnt = [0] * len(tvals)
    nq = P ** 5
    nch = (nq + CHUNK - 1) // CHUNK
    first_chunk_done = [False]
    for shape in range(14):
        prog = SHAPE_PROG[shape]
        last = LIVENESS[shape]
        for o in range(256):
            ops = ops4(o)
            for ch in range(nch):
                off = ch * CHUNK
                c_ = min(CHUNK, nq - off)
                q = cp.arange(c_, dtype=cp.int64) + off
                R = [None] * 9
                B = [None] * 9
                CA = [None] * 9
                CB = [None] * 9
                # feuille k (k-ieme chiffre de q, gauche->droite)
                # au registre SHAPE_LEAFREG[shape][k] ;
                # ADDENDA V452-1 : la borne d'erreur de flottage
                # de l'entree exacte accompagne chaque feuille
                for _k, _rid in enumerate(SHAPE_LEAFREG[shape]):
                    _ra = ga[(q // (P ** (4 - _k))) % P]
                    _rb = gb[(q // (P ** (4 - _k))) % P]
                    R[_rid] = _ra
                    B[_rid] = _rb
                    CA[_rid] = EPS1 * cp.abs(_ra)
                    CB[_rid] = EPS1 * cp.abs(_rb)
                    del _ra, _rb
                M = None
                for _rid in SHAPE_LEAFREG[shape]:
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
                        with warnings.catch_warnings():
                            warnings.simplefilter("ignore")
                            dd2 = cp.nan_to_num(dd, nan=1e300)
                            ap = cp.argpartition(dd2, 24)[:24]
                        sel = ap[cp.argsort(dd[ap])]
                        dv = dd[sel].get()
                        qqv = (off + sel).get()
                        blk = best_blocks.get((ti, sgn, shape, o))
                        if blk is None:
                            blk = []
                            best_blocks[(ti, sgn, shape, o)] = blk
                        for i2 in range(dv.size):
                            if dv[i2] < 1e299:
                                blk.append((float(dv[i2]),
                                            int(qqv[i2])))
                        if len(blk) > 32:
                            best_blocks[(ti, sgn, shape, o)] = \
                                heapq.nsmallest(24, blk)
                            blk = best_blocks[(ti, sgn, shape, o)]
                        # ADDENDA V452-2 : fichet de capture =
                        # max(NET, 16 eps M) VERBATIM V450/run
                        # #1 - le fichet 16 Ev de V452-1 est
                        # MESURE infaisable (COMPTE-SONDE : 28,75
                        # Md'captures, tier 2,3 annees CPU,
                        # ladder plate en NET). Ev reste calcule
                        # et CONSIGNE (compteur ncond, calcule
                        # UNE FOIS par expression hors boucle
                        # cible) : le certificat est formule
                        # modulo la classe {Ev > fichet}
                        thr = cp.maximum(net, EPS16 * M)
                        idx = cp.flatnonzero(dd <= thr)
                        if idx.size:
                            if collect:
                                chunk_cands.append(
                                    (shape, o, (off + idx).get(),
                                     ti, sgn))
                            cnt[ti] += int(idx.size)
                        del dd, dd2, ap, sel, dv, qqv, idx
                # TIER STREAMED : exact immediat sur le morceau
                if collect:
                    det_flag = not first_chunk_done[0]
                    for (shape_, o_, qarr, ti, sgn) in chunk_cands:
                        for qq in qarr.tolist():
                            tier_eval(shape_, o_, qq, ti, sgn,
                                      net, det_flag)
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
            rss("gpu-pass-forme%d-arbre%d" % (shape, o)) \
                if o in (0, 255) else None
    return best_blocks, maxM, cnt, (maxEv, nclamp, nsecond, ncond)


# ---------------- passe GPU height-5 officielle ----------------------
nexprs = P ** 5 * 14 * 4 ** 4
# filet booke UNIQUE 1e-05 (le PROBE V452/ADDENDA V452-0 a deja
# tranche ; pas de ladder V455 - un depassement de CAND-CAP
# enterre le run et un ADDENDA est consomme avant redescote,
# jamais une reduction silencieuse de la science)
log("passe height-5 POOL 62 : %d expressions (P^5 x 14 x 4^4, "
    "P=%d), %d chunks GPU de %d au filet unique 1e-05"
    % (nexprs, P, (P ** 5 + CHUNK - 1) // CHUNK, CHUNK))
best_blocks, maxM, cnt, ESTAT = gpu_pass5(NET_USED)
ncand = sum(int(x) for x in cnt)
chk("SCAN-n_exprs: %d expressions evaluees == P^5 x 14 x 4^4%s"
    % (nexprs, " (smoke, pool 10 noms CORE tries)" if SMOKE
       else " (POOL 62 booke)"),
    nexprs == (P ** 5 * 14 * 4 ** 4))
rss("passe-gpu")
chk("SONDE-M: pas d'overflow float64 (M_max fin, <= 1e300 : "
    "compte booke atteint, seuils adaptatifs finis partout) ; "
    "M_max = %.3e - SURETE non porteuse : tier exact "
    "OBLIGATOIRE et effectif sur TOUTS les %d candidats "
    "(ADDENDA V450-1 verbatim)" % (maxM, ncand),
    maxM <= 1e300, detail="16epsM=%.1e" % (EPS16 * maxM))
chk("SONDE-E (ADDENDA V452-2) : AUDIT consigne, SURETE non "
    "porteuse (comme SONDE-M) - fichet = max(NET,16 eps M) et "
    "la borne premier-ordre Ev est mesuree partout : maxEv = "
    "%.3e ; %d expressions au plafond 1e299 ; %d expressions "
    "(%.2f %% de l'espace) avec Ev >= 0,25|v_float| (valeur "
    "floatee grossiere) ; CLASSE AVEUGLE ncond = %d (%.2f %% "
    "de l'espace) : Ev depasse le fichet applique - seule "
    "cette classe peut echapper a l'audit sans que le float64 "
    "le voie, et le certificat rendu est formule modulo elle "
    "(ADDENDA V452-2, COMPTE-SONDE consigne)"
    % (ESTAT[0], ESTAT[1], ESTAT[2],
       100.0 * ESTAT[2] / nexprs, ESTAT[3],
       100.0 * ESTAT[3] / nexprs),
    True,
    detail="maxEv=%.3e nclamp=%d nsecond=%d ncond=%d nexprs=%d"
    % (ESTAT[0], ESTAT[1], ESTAT[2], ESTAT[3], nexprs))
chk("CAND-CAP: %d candidats au filet booke UNIQUE %g (seuils "
    "adaptatifs) <= %d (attendu ~1,58e9 : densite V452 "
    "4,8e-04/exp x 3,28e12 ; depassement = MACHINERY-BROKEN "
    "puis ADDENDA consomme, pas de ladder silencieuse)"
    % (ncand, NET_USED, CAND_CAP),
    ncand <= CAND_CAP)

# ---------------- table des ratages (ADDENDA V450-2 verbatim) --------
best_exact = {}
with mp.workdps(50):
    for tn, bt in best_true.items():
        if bt is None:
            continue
        best_exact[tn] = {"expr": bt[0], "value": bt[1],
                          "dev_exact": mp.nstr(bt[2], 10),
                          "source": "tier"}
    seen = set()
    nreb = 0
    for (ti, sgn, shape, o), lst in best_blocks.items():
        tn = TNAMES[ti]
        ops = ops4(o)
        for (fdiff, qq) in lst:
            keyt = (shape, o, qq)
            if keyt in seen:
                continue
            seen.add(keyt)
            nreb += 1
            i5 = decode_q5(qq)
            pr = exact_tree5(shape, [pool[NAMES[i]] for i in i5],
                             ops)
            if pr is None:
                continue
            d = abs(sgn * pm2mp_cached(pr) - targets[tn])
            cur = best_exact.get(tn)
            if cur is not None and d >= mp.mpf(cur["dev_exact"]):
                continue
            best_exact[tn] = {
                "expr": provenance5(shape, i5, ops),
                "value": pstr(pr),
                "dev_exact": mp.nstr(d, 10),
                "source": "float-candidat"}
data["hits"] = hits
data["best_exact_height5"] = best_exact
data["n_exact_checked"] = nexact[0]
data["n_floatbest_recheck"] = nreb
rss("tier-fini")

# ---------------- T0-determinisme (garde bookee) ---------------------
okdet = len(DET_SAMPLE) > 0
det_detail = "sample=%d" % len(DET_SAMPLE)
if okdet:
    with mp.workdps(50):
        bw, bstr, bd = None, None, None
        for (shape, o, qq, ti, sgn, dstr, pstr0) in DET_SAMPLE:
            ops = ops4(o)
            i5 = decode_q5(qq)
            pr = exact_tree5(shape, [pool[NAMES[i]] for i in i5],
                             ops)
            if pr is None:
                continue
            d = abs(sgn * pm2mp_cached(pr) - targets[TNAMES[ti]])
            if bd is None or d < bd:
                bw, bstr, bd = (shape, o, qq, ti, sgn), pstr(pr), \
                    d
        ent = next((s for s in DET_SAMPLE
                    if (s[0], s[1], s[2], s[3], s[4]) == bw),
                   None)
        okdet = (bd is not None and ent is not None
                 and mp.nstr(bd, 30) == ent[5] and bstr == ent[6])
        det_detail += (" ; meilleur=%s dev=%s identique (bit a "
                       "bit nstr30 + pair exact) au premier "
                       "passage" % (bw, mp.nstr(bd, 10)
                                    if bd is not None else None))
chk("T0-determinisme: re-evaluation des %d premiers candidats "
    "captures en fin de run -> meilleur ratage et provenance "
    "IDENTIQUES a 0.0e+00 (tier streaming stateless)"
    % len(DET_SAMPLE), okdet, detail=det_detail)

# ---------------- T0-melange-audit (graines 4550-4555) ---------------
# RE-CIBLE ADDENDA V452-1 : c'est le DETECTEUR D'ACCORD DES
# MOTEURS (decode_q5 / formes Catalan / chiffres d'operateurs),
# plus un test de conditionnement. L'hote rejoue la MEME
# recurrence d'erreur (EA,EB) que popair5E GPU ; la garde exige
# ecart <= max(1e-12, 64 Ev_host). Un desaccord de decode
# tombe a O(|v|) et fait tomber la garde ; un cas mal
# conditionne (le melange en defaut du run #1 : ecart 1,5e+07
# sur une racine a 1,9e+15, chaines de divisions) passe par sa
# PROPRE borne. Pires ratios consignes.
def host_tree5E(shape, ops, pairs):
    reg = [None] * 9
    eA = [0.0] * 9
    eB = [0.0] * 9
    for rid, x in zip(SHAPE_LEAFREG[shape], pairs):
        reg[rid] = x
        eA[rid] = EPS1 * abs(x[0])
        eB[rid] = EPS1 * abs(x[1])
    for i, (dst, s1, s2) in enumerate(SHAPE_PROG[shape]):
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
    r = reg[SHAPE_PROG[shape][-1][0]]
    return r, eA[SHAPE_PROG[shape][-1][0]] + SQ5 * eB[
        SHAPE_PROG[shape][-1][0]]


rng_master = np.random.default_rng(4550)
worst = 0.0
worstE = 0.0
melt_ok = True
melt_n = 0
with mp.workdps(50):
    for m in range(MELANGE_N):
        shape = int(rng_master.integers(14))
        o = int(rng_master.integers(256))
        qq = int(rng_master.integers(P ** 5))
        ops = ops4(o)
        i5 = decode_q5(qq)
        xs = [pool[NAMES[i]] for i in i5]
        pr = exact_tree5(shape, xs, ops)
        if pr is None:
            continue
        pairs = [(float(x[0]), float(x[1])) for x in xs]
        hf, Evh = host_tree5E(shape, ops, pairs)
        if hf is None:
            continue
        ve = pm2mp_cached(pr)
        vf = hf[0] + hf[1] * SQ5
        Mh = max(max(abs(a) for a in pairs[i] + pairs[i])
                 for i in range(5))
        Mh = max(Mh, abs(hf[0]), abs(hf[1]))
        err = abs(vf - ve)
        worst = max(worst, err / max(Mh, 1e-300))
        worstE = max(worstE, err / max(Evh, 1e-300))
        melt_n += 1
        if err > max(1e-12, 64.0 * Evh):
            melt_ok = False
chk("T0-melange-audit (RE-CIBLE V452-1): melanges aux graines "
    "4550-4555 : la passe GPU (paires float64, decode base P, "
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

# ---------------- T0-inclusion (attendus CORE-inclus) ----------------
if not SMOKE:
    inc_ok = True
    inc_detail = {}
    for tn in TNAMES:
        cur = best_exact.get(tn)
        exp = inclusion_expected[tn]
        if cur is None:
            inc_ok = False
            inc_detail[tn] = "AUCUN ratage consigne"
            continue
        d5 = mp.mpf(cur["dev_exact"])
        if exp is not None:
            dv = exp[2] * (1 + mp.mpf(10) ** -9)
            inc_detail[tn] = [cur["dev_exact"],
                              "%s:%s" % (exp[0],
                                         mp.nstr(exp[2], 10))]
            if d5 > dv:
                inc_ok = False
        else:
            # pool 62 : les CINQ cibles ont un attendu relu de
            # V420/V450 - l'absence d'attendu est en elle-meme
            # une anomalie de relecture, la garde enterre.
            inc_ok = False
            inc_detail[tn] = "AUCUN attendu relu (anomalie)"
    chk("T0-inclusion POOL 62: meilleur ratage height-5 <= "
        "attendu booke par cible (attendus RELUS a runtime des "
        "artefacts V420 ET V450, pool 62 - les formes degenerees "
        "x*x/x, x+x-x de V450 peuplent le height-5 ; la garde "
        "attrape tier/decode en faute, pattern V450-2) [height5 "
        "<= attendu]", inc_ok, detail=str(inc_detail))

# ---------------- chance : densite sur VALEURS DISTINCTES ------------
E_false = mp.mpf(0)
dens = {}
for ti, tn in enumerate(TNAMES):
    D = len(distinct_near[tn])
    densv = mp.mpf(D) / (2 * NET_USED)
    tol_t = max(mp.mpf(10) ** -9,
                mp.mpf(10) ** -9 * abs(targets[tn]))
    contrib = densv * 2 * tol_t
    dens[tn] = [cnt[ti], D, mp.nstr(densv, 6), mp.nstr(contrib, 6),
                "CAP-ATTEINT-minorant" if distinct_capped[tn]
                else ""]
    E_false += contrib
chk("chance: E_false = %s CONSIGNEE (densite sur VALEURS "
    "DISTINCTES exactes du tier via set 128-bits, multiplicites "
    "consignees, CAP %d par cible = densites MINORANTES ; garde "
    "(E_false <= 0.1) or not hits - ne porte PAS le verdict "
    "NAPPE qui est un statut booke, voit le tribunal V453 "
    "reserve) [mult, distinct, densite, contrib, cap]"
    % (mp.nstr(E_false, 4), DISTINCT_CAP),
    (E_false <= mp.mpf("0.1")) or not hits,
    detail=str(dens) + " hits=%d" % len(hits))

# ---------------- datum-audit ----------------------------------------
src_txt = open(os.path.join(
    HERE, "V455_superstructure_pool62_height5_scan.py")).read()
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

# ---------------- verdicts bookees -----------------------------------
# la garde "chance:" ne porte pas le statut machine (verdict NAPPE
# booke) ; toutes les autres le portent.
guards_ok = all(c["ok"] for c in checks
                if not c["name"].startswith("chance:"))
if not guards_ok:
    status, okV = "MACHINERY-BROKEN", False
elif hits:
    if E_false > mp.mpf("0.1"):
        status, okV = "HAUTEUR-5-POOL62-HIT-NAPPE", True
    else:
        status, okV = "HAUTEUR-5-POOL62-HIT-ISOLE", True
else:
    status, okV = "HAUTEUR-5-POOL62-VIDEE", True

data["nets_used"] = NET_USED
data["n_exprs"] = nexprs
data["n_candidates"] = ncand
data["maxM"] = "%.3e" % maxM
data["adaptive"] = ("seuil par expression = max(filet, 16 eps "
                    "M_i) ; M_i = max des composantes de paires "
                    "aux feuilles et a la racine (ADDENDA V450-0 "
                    "verbatim, hauteurs 4 et 5 meme convention ; "
                    "ADDENDA V452-2 : le fichet 16 Ev de "
                    "V452-1 est MESURE infaisable - 28,75 Md "
                    "de captures, tier 2,3 annees CPU)")
data["E_audit"] = {
    "note": ("ADDENDA V452-2 : la passe suit la borne d'erreur "
             "premier-ordre (EA,EB) par recurrence conservatrice "
             "(popair5E) ; le certificat rendu est formule "
             "modulo la classe AVEUGLE {Ev > fichet applique} "
             "- seule cette classe peut echapper a l'audit sans "
             "que le float64 le voie ; COMPTE-SONDE consigne "
             "dans results/v452_count_E.json (28,75 Md "
             "captures au fichet 16 Ev, maxEv 3,016e+74)"),
    "maxEv_stage": "%.3e" % ESTAT[0],
    "n_plafonds_1e299": ESTAT[1],
    "n_ev_ge_quart_v": ESTAT[2],
    "n_classe_aveugle": ESTAT[3],
    "pct_classe_aveugle": "%.3f" % (100.0 * ESTAT[3] / nexprs)}
data["pool_choice"] = ("POOL 62 ENTIER booke (62^5 x 14 x 4^4 "
                       "= 3 283 420 069 888 expressions) - la "
                       "campagne consignee NON BOOKEE par "
                       "V452/V453, executee par ordre auteur "
                       "« fait tous » ; dernier habitat "
                       "algebrique de O8")
data["shapes5_preorder"] = pre_order_codes()
data["replay_height3"] = {"distinct": len(exprs),
                          "best": {k: replay_best[k][:3]
                                   for k in replay_best}}
data["memory"] = {"rss_peaks_mb": RSS_PEAKS,
                  "host_note": "scope systemd MemoryMax 2500M "
                               "(ordre auteur : GPU 1 + VRAM "
                               "poussees, RAM hote menagee), "
                               "MemorySwapMax=0, "
                               "nice 19, BLAS 1 fil ; chunks GPU "
                               "20 M (~5 Go VRAM) ; run en "
                               "arriere-plan (service nomme) ; "
                               "tier EXACT streamed interleave : "
                               "RAM hote = O(chunk), cache "
                               "pm2mp borne %d ; GPU 0 du "
                               "moteur jamais visible"
                               % PM_CACHE_CAP}
data["verdict_tree"] = {
    "HAUTEUR-5-POOL62-VIDEE": "zero hit exact a 1e-09 sur "
    "l'habitat POOL 62 a hauteur 5 : certificat EXHAUSTIF "
    "modulo la classe AVEUGLE consignee - le facteur maitre "
    "n'est pas dans les quintuples des 62 noms a 1e-09 ; avec "
    "V450 (h4) et V452 (h5 CORE32), l'habitat algebrique Q("
    "sqrt5) est ENTIEREMENT ferme jusqu'a hauteur 5",
    "HAUTEUR-5-POOL62-HIT-NAPPE": ">= 1 hit et E_false > 0.1 : "
    "les hits relvent de la DENSITE annoncee, jamais d'un claim "
    "d'inscription ; le tribunal de la valeur (pattern V453 : "
    "hauteur minimale + isolement) sera ecrit au pli",
    "HAUTEUR-5-POOL62-HIT-ISOLE": ">= 1 hit et E_false <= 0.1 : "
    "le chemin « solution » ; le pli ecrira le booking du "
    "tribunal dans le MEME pli (pattern V437)",
    "MACHINERY-BROKEN": "une garde T0 est tombee (CAND-CAP "
    "inclus - ADDENDA consomme avant tout redescote)"}
if hits and E_false > mp.mpf("0.1"):
    data["next"] = ("statut NAPPE consigne : a cette echelle la "
                    "distance 1e-09 seule n'est PAS probante ; "
                    "la question de la provenance (hauteur "
                    "minimale, isolement) devient l'objet du "
                    "tribunal reserve par ce pli")
elif hits:
    data["next"] = ("statut ISOLE : le pli ecrira le booking du "
                    "tribunal (provenance : hauteur minimale + "
                    "isolement) avant toute mesure "
                    "supplementaire")
else:
    data["next"] = (
        "O8 est documentee jusqu'a la fermeture : ni hauteur "
        "<=3 (V420, 20 805 valeurs), ni hauteur 4 pool 62 "
        "(V450, 4 728 427 520), ni hauteur 5 CORE 32 (V452, "
        "1,20e+11), ni hauteur 5 POOL 62 (%d expressions, ce "
        "scan) ne fournissent le facteur a 1e-09 ; l'habitat "
        "transcendantal borne est ferme (V453), les valeurs du "
        "jumeau ne sont pas nommees (V454) - la decision de "
        "cloture O8 (enterrement ou habitat nomme par l'auteur) "
        "est documentee comme meritee" % nexprs)

chk("VERDICT: %s - papier NON touche par le scan" % status,
    okV, detail=status)
dump(status, okV)
if SMOKE:
    log("DEV-SMOKE complete: status %s dumpue en _smoke.json, NON "
        "officiel" % status)
sys.exit(0 if okV else 1)
