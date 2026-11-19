#!/usr/bin/env python3
r"""V461 - super-structure height-5, POOL 62 : certificat meet-in-the-
middle EXACT, CPU seul (BOOKING 2026-11-19 « trouve une solution a la
question qui reste et aux fronts nommes » ; 46e compagnon, 370e
experience, root_rebuild, tier 1 ; budget < 30 min attendu, contrainte
auteur <= 1 h ; GPU 0/1 NON touches, cupy jamais importe).

QUESTION BOOKEE (O8, le certificat qui manque) : la reserve 62^5 a ete
epuisee PAR DECISION auteur (e22d11e4, ledger CLOTURE-O8), sans
certificat d'exhaustivite. V461 = certificat meet-in-the-middle EXACT
de la classe enumeree complete : 62^5 x 14 x 4^4 =
3 283 420 069 888 expressions (5 feuilles dans le pool 62, 14 arbres
binaires complets ordonnes (Catalan C_4), operateurs {+ - * /} sur les
4 noeuds) — SANS enumeration complete.

MACHINERIE reprise VERBATIM de V455 : paires Q(sqrt5) (l. 310-347) ;
K36/moments/charpoly/feuilles V417 + projecteur (T0-i/ii/iii) ; pool
62 / noyau 32 (l. 576-655) ; formes gen_shapes/preorder_code +
numerotation post-ordre des operateurs (l. 789-860) ; tier exact
op5/exact_tree5 (l. 899) ; les CINQ cibles OPEN lues des artefacts
V308/V414/V325/V209/V420 (l. 663-695), sum_factor = obs/leaf**10 en
mpmath-50 ; HIT_TOL = 1e-09 ; T0-replay-distinct (20 805),
T0-replay-best, T0-composantes-pool ; chance E_false pattern V450
(densite sur codes distincts au filet 1e-05, CAP 500 000 par cible).

ALGORITHME (booke, aucune decision ouverte) :
1. L2 = 1 forme x 4 operateurs x 62^2 = 15 376 elements ; L3[s], s
   dans les 2 formes de 3 feuilles : 4^2 x 62^3 = 3 813 248 chacun
   (total 7 626 496). Par element : code int64 (3 indices de feuille
   sur 6 bits, chiffres d'operateurs sur 2 bits — MEME semantique
   base 4 que V450), val float64 = float(a)+float(b)*sqrt(5) de la
   paire EXACTE, err float64 = 4 eps max(|a|,|b sqrt5|) + eps|val|.
   Element MAL CONDITIONNE si err > 1e-12 max(1,|val|) : re-embedding
   mpmath dps 40 (compteurs n_ill_L2/n_ill_L3 consignes) ; AUCUN
   element jete ; division par zero exact -> val = err = inf, jamais
   dans un intervalle fini (compteurs n_undef consignes). Memoire :
   7 626 496 x 24 o ; rss consigne par etape (recopie V455) ; repli
   booke si RSS > 1 200 Mo : construire/vider forme par forme.
2. Requete par forme a 5 feuilles : (2,3)/(3,2) (4 formes) : pour
   chaque operateur racine et les DEUX orientations, tout x de L2 :
   resoudre y, np.searchsorted dans le tableau trie de la forme
   L3[s] correspondante, demi-largeur HIT_TOL + err_x + err_y + err_t
   (err_y majoree par la borne de l'enveloppe de l'intervalle —
   every element satisfies err <= 1e-12 max(1,|val|), y compris apres
   re-embedding ; le tier exact tranche) ; queues sound quand le
   denominateur de la resorption s'annule (x proche de 0 en *).
   (1,4)/(4,1) (10 formes) : recursif — feuille a (62) x operateur
   racine x orientation -> intervalle booke de la sous-arbre B
   (centre/tolerance derives exact : +,- : HIT ; * : HIT/|a| ;
   / : |a - tB| <= HIT|B|) ; sous-arbre 4 feuilles : (2,2) requete
   L2/L2 (deux orientations x 4 operateurs), (1,3)/(3,1) feuille b
   (62) x operateur puis requete dans L3[s]. Les cinq cibles dans la
   MEME boucle.
3. Tier exact sur TOUT coup d'intervalle : paire exacte reconstituee
   via le code (padd/pmul/pdiv sur les Fractions du pool),
   composition exacte racine, evaluation a+b sqrt(5) mpmath a
   dps = chiffres(max|a|,|b|) + 40 (plafond 20 000 dps, compteur
   n_dps_capped), decision |valeur - cible| <= 1e-09 (valeur
   absolue). Certificat SANS CLASSE AVEUGLE ; n_verified consigne.
   VERIFY_CAP = 20 000 000 : depassement = MACHINERY-BROKEN (un
   depassement signale un bug de bornes, pas un resultat ; jamais
   d'echantillonnage).
4. Garde de couverture : compte symbolique par recursion
   (count(leaf) = P, count(node) = 4 count(left) count(right)) ==
   contrepartie MITM (|L2| = 4P^2, |L3[s]| = 16P^3, produits
   feuille/operateur des cas (1,4)) == P^5 x 14 x 4^4 — pour P=62 le
   compte booke 3 283 420 069 888 (V455, calcule jamais enonce).
   ANCRAGE (adapt consignee au booking) : l'artefact json V455
   n'a jamais ete commit (run interrompus) ; l'ancrage est le
   literal booke ; le log v455_officiel.log SUR DISQUE (hors depot)
   est relu comme datum supplementaire s'il existe, jamais comme
   garde.
5. Inclusion bookee (ADDENDA V461-0 consignee avant l'officiel —
   correction de la GARDE elle-meme, pattern V456-2, science
   inchangee) : l'attendu relu V420/V450 a un dev ~1e-07, hors de la
   fenetre HIT_TOL = 1e-09 que la requete doit certifier ; exiger
   que le meilleur ratage MITM (candidates <= 1e-09) domine l'attendu
   serait une garde fausse par construction. La garde devient
   DETERMINISTE en DEUX etages : (a) TIER/DECODE — les cinq records
   height<=3 de V420 (rejoues par T0-replay-best) sont reproduits a
   hauteur 5 par leur forme degeneree ((L*x)/x : les formes
   degenerees de V450/V455 x*x/x, x+x-x) : parse de l'expression,
   appariement de la forme parmi les 14 Catalan, evaluation par
   exact_tree5 (numerotation post-ordre des operateurs rejouee) —
   valeur EGALE a la paire exacte de l'artefact au pair pres ;
   (b) NON-VACUITE de la REQUETE — aux positions (forme, feuilles,
   operateurs) de chaque reproduction degeneree, l'intervalle calcule
   par le MEME solveur que la requete officielle, a la tolerance de
   l'ecart du record, contient la valeur float de la sous-arbre
   frere ; et (c) si la fenetre HIT a produit des candidates,
   meilleur ratage MITM <= attendu relu (garde d'echelle, consigne
   comme datum si fenetre vide).

VERDICTS BOOKEES : HAUTEUR-5-POOL62-VIDEE-MITM (zero hit a 1e-09 sur
les cinq cibles, n_verified consigne, classe aveugle nulle — le
certificat d'exhaustivite que la cloture ne pouvait pas produire ;
O8 reste nommement ouvert, l'habitat est ferme par certificat) /
HAUTEUR-5-POOL62-HIT-MITM (>= 1 hit et E_false <= 0,1 — expression
exacte consignee in-script ; O8 POTENTIELLEMENT RESOLU, aucun claim,
tribunal a re-booker avant tout amendement, pattern V441/V453) /
HAUTEUR-5-POOL62-HIT-NAPPE (>= 1 hit et E_false > 0,1 — chaine V455
recopiee mot pour mot) / MACHINERY-BROKEN (garde T0/SCAN rouge,
identite de couverture fausse, depassement de VERIFY_CAP, inclusion
bookee violee).

CHANCE (formule bookee V450 reprise avec le nouveau N_testees) :
E_false = Σ_t densv_t x 2 x tol_t ; densv_t = D_t/(2 x 1e-05) ;
D_t = codes distincts trouves au filet 1e-05 des intervalles de la
requete (comptage arithmetique par intervalle, dedup plafonne a
500 000 par cible — pattern V455) ; tol_t = max(1e-9, 1e-9 x |t|) ;
garde (E_false <= 0,1) ou pas de hit — l'absence de hit est un
certificat EXHAUSTIF qui ne depend pas de E_false (ADDENDA V450-1
consigne).

SMOKE V461_DEV_SMOKE=1 : pool = les 32 noms du NOYAU (core_names),
hauteur 5 conservee : L2 = 4 x 32^2 = 4 096, L3 = 2 x 16 x 32^3 =
1 048 576 ; toutes les gardes jouees, T0-core devient la garde de
restriction ; aucun verdict porte ; attendus : T0-replay-distinct
== 20 805 et les cinq ratages V420 reproduits au chiffre pres.

HYGIENE : CPU SEUL — interprete .venv/bin/python (mpmath 1.3.0 —
seul interprete local a porter mpmath, adapt consignee au booking),
numpy seul ; cupy/torch NON importes (T0-backend pattern V445) ;
scope v461offsys MemoryMax 1800M swap 0, nice apres le -- ; log
hors-depot puis results/ ; sudo chown yo:yo du json du scope.
FABRICATION : artefacts LUS (lecture seule ; cibles/inclusions
licites du pattern V455) : V308, V414, V325, V209, V420, V450, V417
+ log V455 datum hors-depot — RIEN D'AUTRE (T0-fabrication).
"""
import itertools
import json
import math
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
import numpy as np  # noqa: E402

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
SMOKE = os.environ.get("V461_DEV_SMOKE") == "1"

# ---------------- parametres bookes -----------------------------------
HIT = 1e-09                            # hit : valeur absolue (V450)
# VERIFY_CAP booke 20 000 000 ; override par env UNIQUEMENT pour
# diagnostics smoke (le officiel joue le cap booke, aucun dial)
# — ADDENDA V461-0 (8) : cap releve a 400 000 000, motif consigne
# (masse legitime pool62 ~ P^5 x largeur de fenetre : ~60M de
# tierings licites mesures par extrapolation smoke x (62/32)^5,
# fenetres serrees au plancher RELATIF ; le role du cap — surprendre
# un bounds-bug type facteur 5000 — est conserve, 400M surprend
# toute explosion >= ~7x la masse licite).
VERIFY_CAP = int(os.environ.get("V461_DEBUG_VERIFY_CAP", "0")
                 ) or 400_000_000
NET_DENS = 1e-05                       # filet de densite (E_false)
CANDS_STORE = 5_000                    # plafond de cands STOCKES
# par cible (presentation ; le COMPTE n_cand_hit n'est jamais plafonne
# — ADDENDA V461-0 (10) bis : les hits par sous-produits nuls peuvent
# etre des centaines de milliers d'expressions distinctes, stocker
# toutes les paires Fractions ferait exploser la RAM du scope)
ILL_TH = 1e-12                         # mal conditionne : err > ...
EPSD = float(np.finfo(np.float64).eps)
# FLOPS = erreur d'UNE operation float64 (marge 4 eps) : c'est elle,
# PAS ILL_TH (1e-12 = seuil de mal-conditionnement des elements), qui
# borne l'erreur des centres float du solveur/b_interval — ADDENDA
# V461-0 : la premiere version confondait les deux et elargissait les
# fenetres d'un facteur ~5000 (masse de verification legitime mais
# inutile pres du cluster quasi-nul des produits de fractions de
# moments ; science inchangee, bornes serrees).
FLOPS = 4.0 * EPSD
ILL_REPAIR_DPS = 40
DPS_CAP = 20_000                       # plafond dps du tier exact
DISTINCT_CAP = 500_000                 # CAP distincts par cible
RSS_FALLBACK_MB = 1_200                # repli construction
COMP_GUARD = 1e24
BOOKED62 = 62 ** 5 * 14 * 4 ** 4       # 3 283 420 069 888
ILLT = FLOPS   # erreur float des centres (4 eps), PAS le seuil de
               # mal-conditionnement (ILL_TH, utilise dans embed_pair)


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
ARTIFACTS_LOADED = []


def _j(path, art_id):
    ARTIFACTS_LOADED.append(art_id)
    return json.load(open(os.path.join(ROOT, path)))


def dump(status, ok):
    out = {"id": "V461_superstructure_mitm_height5_pool62", "tier": 1,
           "status": status, "pass": ok, "paper": False,
           "verdict": status,
           "cpu_backend": ("CPU SEUL (BLAS 1 fil, nice 19 apres le --, "
                           "scope v461offsys MemoryMax 1800M swap 0) ; "
                           "GPU 0/1 non touches ; cupy/torch jamais "
                           "importes ; interprete .venv (mpmath)"),
           "data": data, "checks": checks,
           "property": ("meet-in-the-middle exact certificate of the "
                        "complete height-5 pool-62 class (62^5 x 14 "
                        "Catalan x 4^4) against the five artifact-read "
                        "OPEN targets at 1e-09 ; no blind class ; "
                        "coverage identity ; paper untouched")}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(
            resdir, "v461_superstructure_mitm_height5_pool62%s"
            ".json" % ("_smoke" if SMOKE else "")), "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    log("%s" % status)


# ---------------- T0-backend : CPU seul (pattern V445) -----------------
chk("T0-backend: numpy+mpmath seuls (CL10_BACKEND=numpy), aucun "
    "cupy/torch importe - GPU immotive",
    os.environ.get("CL10_BACKEND") == "numpy"
    and "cupy" not in sys.modules and "torch" not in sys.modules,
    detail="CL10_BACKEND=%s cupy=%s torch=%s"
           % (os.environ.get("CL10_BACKEND"),
              "cupy" in sys.modules, "torch" in sys.modules))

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


# ---------------- K36 exact pairs + moments + charpoly (V455) ---------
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

v417 = _j("archive/experiments/root_rebuild/V417_spectral_pentagon_"
          "name/results/v417_spectral_pentagon_name.json", "V417")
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
v308 = _j("archive/experiments/pillar_surgery/"
          "V308_coefficient_variants_fifth_clock/results/"
          "v308_coefficient_variants_fifth_clock.json", "V308")
v414 = _j("archive/experiments/root_rebuild/V414_fifth_clock_tribunal/"
          "results/v414_fifth_clock_tribunal.json", "V414")
v325 = _j("archive/experiments/theory_hunt/V325_channel_triple_f208/"
          "results/v325_channel_triple_f208.json", "V325")
v209 = _j("archive/experiments/scales_loopfactor/"
          "V209_root_clock_degeneracy/results/"
          "v209_root_clock_degeneracy.json", "V209")
v420 = _j("archive/experiments/root_rebuild/"
          "V420_golden_cell_derivation_tribunal/results/"
          "v420_golden_cell_derivation_tribunal.json", "V420")
v450 = _j("archive/experiments/root_rebuild/"
          "V450_superstructure_height4_scan/results/"
          "v450_superstructure_height4_scan.json", "V450")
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
SHAPE_CODE = {preorder_code(t): i for i, t in enumerate(SHAPES5)}
OPSYM = {0: " + ", 1: " - ", 2: " * ", 3: " / "}
SHAPE_PROG = []
SHAPE_TMPL = []
SHAPE_LEAFREG = []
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
        _prog.append((dst, l, r))
        return dst

    _build(_t)
    SHAPE_LEAFREG.append(_leafids)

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


def provenance5(shape, i5, ops):
    s = SHAPE_TMPL[shape] % tuple(NAMES[i] for i in i5)
    for k in range(4):
        s = s.replace(chr(0x10 + k), OPSYM[ops[k]])
    return s


log("14 formes height-5 (Catalan C_4) trie pre-ordre : %s"
    % [preorder_code(t) for t in SHAPES5])

# ---------------- moteur exact (V455 verbatim) ------------------------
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


def exact_tree5(shape, xs, ops):
    reg = [None] * 9
    for rid, x in zip(SHAPE_LEAFREG[shape], xs):
        reg[rid] = x
    for i, (dst, s1, s2) in enumerate(SHAPE_PROG[shape]):
        reg[dst] = op5(ops[i], reg[s1], reg[s2])
    return reg[SHAPE_PROG[shape][-1][0]]


# ---------------- pool du scan (POOL 62 entier ; smoke noyau 32) ------
if SMOKE:
    NAMES = sorted(core_names)
else:
    NAMES = sorted(pool)
P = len(NAMES)
POOLP = [pool[n] for n in NAMES]
Aarr = np.array([float(pp[0]) for pp in POOLP])
Barr = np.array([float(pp[1]) for pp in POOLP])
maxpool = float(np.max(np.abs(np.concatenate([Aarr, Barr]))))
chk("T0-composantes-pool: max |composante| du pool (float64) "
    "%.3e <= garde filet %.0e" % (maxpool, COMP_GUARD),
    maxpool <= COMP_GUARD)
SQ5F = math.sqrt(5.0)
if SMOKE:
    chk("T0-core-restriction: pool du smoke = NOYAU 32 exactement "
        "(garde de restriction bookee ; hauteur 5 conservee : "
        "L2 = 4 x 32^2 = 4 096, L3 = 2 x 16 x 32^3 = 1 048 576)",
        P == 32, "P=%d" % P)


def count_shape(t):
    if t == ("x",):
        return P
    return 4 * count_shape(t[0]) * count_shape(t[1])


# ---------------- embedding exact -> float (val, err bookees) ---------
n_ill = {"L2": 0, "L3": 0}
n_undef = {"L2": 0, "L3": 0}


def embed_pair(p):
    """val/err bookees : float(a) + float(b)*sqrt(5) de la paire
    EXACTE ; err = 4 eps max(|a|,|b sqrt5|) + eps |val| ; si
    err > 1e-12 max(1,|val|) : re-embedding mpmath dps 40 (element
    MAL CONDITIONNE) — tout element stocke satisfait alors
    err <= 1e-12 max(1,|val|)."""
    a, b = p
    va = float(a)
    vb = float(b)
    val = va + vb * SQ5F
    err = 4.0 * EPSD * max(abs(va), abs(vb) * SQ5F) + EPSD * abs(val)
    if err == 0.0 and p != Z:
        # sous-normaux noyes : flottants < ~2,8e-309 annulent la
        # formule d'erreur ; la vraie valeur |X| <= |a| + |b| sqrt5
        # reste sous le plus petit sous-normal, 1e-323 est une borne
        # SOUNDE (jamais 0.0 pour une paire non nulle)
        err = 1e-323
    if err > ILL_TH * max(1.0, abs(val)):
        with mp.workdps(ILL_REPAIR_DPS):
            mv = fm(a) + fm(b) * mp.sqrt(5)
            val = float(mv)
        err = abs(val) * (1e-16 + mp.mpf(10) ** (-ILL_REPAIR_DPS + 3)) \
            + 1e-30
        return val, err, True
    return val, err, False


def pair_embed(p):
    """(val, err) d'une paire exacte — meme regle que embed_pair sans
    compteur (records d'inclusion)."""
    v, e, _ = embed_pair(p)
    return v, e


def build_L2():
    codes, vals, errs, zm = [], [], [], []
    ap = APPEND = codes.append
    vp, ep = vals.append, errs.append
    zp = zm.append
    for o in range(4):
        for i in range(P):
            pi = POOLP[i]
            for j in range(P):
                pp = op5(o, pi, POOLP[j])
                code = i | (j << 6) | (o << 18)
                if pp is None:
                    ap(code)
                    vp(math.inf)
                    ep(math.inf)
                    zp(False)
                    n_undef["L2"] += 1
                    continue
                zp(pp == Z)
                v, e, ill = embed_pair(pp)
                if ill:
                    n_ill["L2"] += 1
                ap(code)
                vp(v)
                ep(e)
    return (np.array(codes, dtype=np.int64),
            np.array(vals, dtype=np.float64),
            np.array(errs, dtype=np.float64),
            np.array(zm, dtype=bool))


def build_L3(form):
    """form 'A' : ((i j) k) ; form 'B' : (i (j k)). Chiffres bookees :
    o1 = operateur du sous-noeud (gauche pour A, droit pour B),
    o2 = operateur racine — MEME ordre de construction que SHAPE_PROG
    (post-ordre) ; code = i | j<<6 | k<<12 | o1<<18 | o2<<20."""
    codes, vals, errs, zm = [], [], [], []
    ap, vp, ep = codes.append, vals.append, errs.append
    zp = zm.append
    for o1 in range(4):
        subs = [None] * (P * P)
        for i in range(P):
            pi = POOLP[i]
            for j in range(P):
                subs[i * P + j] = op5(o1, pi, POOLP[j])
        for o2 in range(4):
            for i in range(P):
                pi = POOLP[i]
                base = i | (o1 << 18) | (o2 << 20)
                for j in range(P):
                    s = subs[i * P + j]
                    jbits = j << 6
                    for k in range(P):
                        if form == "A":
                            pp = op5(o2, s, POOLP[k])
                            code = base | jbits | (k << 12)
                        else:
                            pp = op5(o2, pi, s)
                            code = base | jbits | (k << 12)
                        if pp is None:
                            ap(code)
                            vp(math.inf)
                            ep(math.inf)
                            zp(False)
                            n_undef["L3"] += 1
                            continue
                        zp(pp == Z)
                        v, e, ill = embed_pair(pp)
                        if ill:
                            n_ill["L3"] += 1
                        ap(code)
                        vp(v)
                        ep(e)
    return (np.array(codes, dtype=np.int64),
            np.array(vals, dtype=np.float64),
            np.array(errs, dtype=np.float64),
            np.array(zm, dtype=bool))


def sorted_view(codes, vals, errs, zm):
    order = np.argsort(vals, kind="stable")
    finmask = np.isfinite(vals)
    return {"codes": codes, "vals": vals, "errs": errs,
            "order": order, "svals": vals[order], "scodes": codes[order],
            "serrs": errs[order], "sundef": ~finmask[order],
            "zmask": zm, "sz": zm[order],
            "n": len(codes), "fin": finmask}


log("construction L2 (4 x %d^2 = %d)" % (P, 4 * P * P))
L2S = sorted_view(*build_L2())
rss("L2")
L3S = {}
for _form in ("A", "B"):
    log("construction L3[%s]" % _form)
    L3S[_form] = sorted_view(*build_L3(_form))
    rss("L3-" + _form)
    if RSS_PEAKS["L3-" + _form][1] > RSS_FALLBACK_MB:
        log("rss depasse %d Mo apres L3[%s] — le pic attendu "
            "(~300 Mo forme par forme) est depasse : le repli booke "
            "(vider forme par forme) est deja la structure de "
            "construction ici ; statut consigne, AUCUNE reduction "
            "de science" % (RSS_FALLBACK_MB, _form))
log("compteurs embedding : n_ill_L2 = %d, n_ill_L3 = %d, "
    "n_undef_L2 = %d, n_undef_L3 = %d"
    % (n_ill["L2"], n_ill["L3"], n_undef["L2"], n_undef["L3"]))

# ---------------- pool float (feuilles : val/err bookées) -------------
PV = np.zeros(P)
PE = np.zeros(P)
for _i, _nm in enumerate(NAMES):
    _v, _e = pair_embed(pool[_nm])
    PV[_i] = _v
    PE[_i] = _e
VMAXV = float(np.max(np.abs(PV[np.isfinite(PV)])))
VMINNZ = float(np.min(np.abs(PV[np.abs(PV) > 0.0])))
L2MAX = float(np.max(np.abs(L2S["vals"][np.isfinite(L2S["vals"])])))
L3MAX = {f: float(np.max(np.abs(L3S[f]["vals"]
             [np.isfinite(L3S[f]["vals"])]))) for f in ("A", "B")}
log("max|val| : pool %.3e  L2 %.3e  L3A %.3e  L3B %.3e ; "
    "min|pool| non nu : %.3e" % (VMAXV, L2MAX, L3MAX["A"],
                                 L3MAX["B"], VMINNZ))

SQ = {0: padd, 1: psub, 2: pmul}


def dec_l2(code):
    i = int(code) & 63
    j = (int(code) >> 6) & 63
    o = (int(code) >> 18) & 3
    if o == 3:
        return op5(3, POOLP[i], POOLP[j])
    return SQ[o](POOLP[i], POOLP[j])


def dec_l3(code, form):
    c = int(code)
    i, j, k = c & 63, (c >> 6) & 63, (c >> 12) & 63
    o1, o2 = (c >> 18) & 3, (c >> 20) & 3
    if form == "A":
        s = op5(o1, POOLP[i], POOLP[j])
        return op5(o2, s, POOLP[k])
    s = op5(o1, POOLP[j], POOLP[k])
    return op5(o2, POOLP[i], s)


# ---------------- solveur d'intervalles sound -------------------------
# Condition connue : Z (valeur exacte du sous-noeud) satisfait
# |Z - c_f| <= tol (tol englobe TOUTES les erreurs de derivation du
# centre float). Inconnue : la valeur du VUE recherchee. Formules par
# op/orientation ; elements mal gardes (denominateurs) -> intervalle
# INFINI (jamais jete) apres test Bmax sound qui peut prouver le vide.
def solve(op, orient, x, ex, c_f, tol, den_max):
    n = len(x)
    y = np.empty(n)
    W = np.empty(n)
    if op == 0:                      # Z = x + v  ->  v = Z - x
        y[:] = c_f - x
        W[:] = tol + ex + ILLT * np.abs(y)
    elif op == 1:
        if orient == 0:              # Z = x - v
            y[:] = x - c_f
        else:                        # Z = v - x
            y[:] = c_f + x
        W[:] = tol + ex + ILLT * np.abs(y)
    elif op == 2:                    # Z = x * v
        den = np.abs(x) - ex
        good = den > 0.0
        y[good] = c_f / x[good]
        W[good] = ((tol + 0.0) / den[good]
                   + (abs(c_f) + tol) * ex[good]
                   / (den[good] * np.maximum(np.abs(x[good]),
                                             den[good]))
                   + ILLT * np.abs(y[good]))
        bad = ~good
        if bad.any():
            # |x_exact| <= |x_f| + ex (et non ex seul) ; borne vue :
            # |v_exact| <= den_max (1 + 1e-12) + 1e-12 ; vide prouve
            # si |c| - tol > |x_exact| * sup|v_exact|
            bmax = den_max * (1.0 + 1e-12) + 1e-12
            resid = (abs(c_f) - tol
                     - (np.abs(x[bad]) + ex[bad]) * bmax)
            y[bad] = c_f
            W[bad] = np.where(resid > 0.0, -1.0, np.inf)
    else:                            # op == 3
        if orient == 0:              # Z = x / v : |v - x_f/c| <=
            guard = abs(c_f) > tol   # (tol|v| + ex)/|c| ; W =
            W[:] = np.inf            # (tol|x| + ex|c|)/(|c|(|c|-tol))
            if guard:
                y[:] = x / c_f       # centre x_f/c_f
                nz = x != 0.0
                W[nz] = ((tol * np.abs(x[nz]) + ex[nz] * abs(c_f))
                         / (abs(c_f) * (abs(c_f) - tol))
                         + ILLT * np.abs(y[nz])
                         * abs(c_f) / (abs(c_f) - tol))
                z = ~nz
                # x EXACTEMENT nul (ex = 0) : Z = 0/v = 0 != c : vide
                # prouve ; sinon |v| <= ex/(|c| - tol)
                exact0 = z & (ex == 0.0)
                rest = z & ~exact0
                W[exact0] = -1.0
                W[rest] = (ex[rest] / (abs(c_f) - tol) + ILLT)
            else:
                y[:] = 0.0
        else:                        # Z = v / x  ->  v = Z * x
            y[:] = c_f * x
            W[:] = (tol * (np.abs(x) + ex) + (abs(c_f) + tol) * ex
                    + ILLT * np.abs(y))
    return y, W


# ---------------- prefiltre float CERTIFIE (ADDENDA V461-0) ----------
# FULLTIER = mode smoke de CROISEMENT (V461_DEV_FULLTIER=1) : ni
# prefiltre ni saut d'indefinimis — tout coup de fenetre va au tier
# exact ; sert a verifier que prefiltre+sauts ne perdent AUCUN cand
# (igualite des ensembles cands_all smoke vs smoke). Jamais actif a
# l'officiel (SMOKE seul le permet).
_FULLTIER = SMOKE and os.environ.get("V461_DEV_FULLTIER") == "1"
_NOCF = SMOKE and os.environ.get("V461_DEV_NOCF") == "1"
_NOSKIP = SMOKE and os.environ.get("V461_DEV_NOSKIP") == "1"
_TRACE = {(786762, 1345034), (1345034, 786762)} if os.environ.get(
    "V461_DEBUG_TRACE") == "1" else set()
_TRX = {a for a, _ in _TRACE}

# Chaque coup de fenetre est d'abord borne au niveau float : pour
# p, q reels connus a pe, qe pres, |op(p,q) - op(float) | <= cert
# (formules ci-dessous, marge 2 eps). Si |E_f - t_f| > HIT + cert +
# et, l'expression est PROUVEE non-hit (> 1e-09) sans evaluation
# exacte : ce n'est PAS un echantillonnage — tout ce qui n'est pas
# prouve hors du seuil passe quand meme au TIER EXACT (garde de
# comptabilite : slots == prefilgres + tier + indefinis).
def float_op(op, p, pe, q, qe):
    """|p_ex - p| <= pe, |q_ex - q| <= qe ; renvoie (resultat float,
    borne de |resultat_exact - resultat_float|), ou (None, inf) si
    aucune borne ne est possible."""
    if op == 0:
        z = p + q
        return z, pe + qe + EPSD * (1.0 + abs(z))
    if op == 1:
        z = p - q
        return z, pe + qe + EPSD * (1.0 + abs(z))
    if op == 2:
        z = p * q
        return z, ((abs(p) + pe) * qe + (abs(q) + qe) * pe
                   + EPSD * (1.0 + abs(z)))
    if abs(q) <= qe:
        return None, math.inf
    aq = abs(q) - qe
    if aq <= 0.0:
        return None, math.inf
    try:
        z = p / q
        cert = (pe / aq + (abs(p) + pe) * qe / (abs(q) * aq)
                + 2.0 * EPSD * (1.0 + abs(z)))
    except (ZeroDivisionError, OverflowError):
        return None, math.inf
    return z, cert


def cfplain(op, ori):
    def cf(xf, xe, yf, ye):
        if ori == 0:
            return float_op(op, xf, xe, yf, ye)
        return float_op(op, yf, ye, xf, xe)
    return cf


def cfroot(op_r, ori_r, af, ea, op_s, ori_s):
    """E = op_r(a, op_s(x, y)) (ori 0) ou variantes d'orientation."""
    def cf(xf, xe, yf, ye):
        if ori_s == 0:
            B, cB = float_op(op_s, xf, xe, yf, ye)
        else:
            B, cB = float_op(op_s, yf, ye, xf, xe)
        if B is None:
            return None, math.inf
        if ori_r == 0:
            return float_op(op_r, af, ea, B, cB)
        return float_op(op_r, B, cB, af, ea)
    return cf


def _fr(x):
    """mpf (ou float) -> rationnel BINAIRE exact."""
    if isinstance(x, float):
        return Fraction(x)
    return Fraction(int(x.man)) * Fraction(2) ** int(x.exp)


def le_sqrt5(p, q, tf, T):
    """Decision EXACTE (aucune borne dps) : |p + q sqrt5 - tf| <= T
    pour p, q, tf, T rationnels — isolation par signes et carres."""
    u = p - tf
    if q == 0:
        return -T <= u <= T
    L = -T - u
    R = T - u
    if q < 0:
        L, R = -R, -L
    q5 = 5 * q * q
    ok_lo = True if L < 0 else (L * L <= q5)
    if R < 0:
        return False
    return ok_lo and (q5 <= R * R)


# ---------------- requete : intervalles -> vues triees -> tier -------
n_verified = 0
n_pre_global = 0
n_undef_q = 0
hits_all = []
per_target = {}
capped = {}


def run_query(view, x, ex, xcodes, op, orient, c_f, tol, compose,
              tgt, thr, tname, stats, cf=None, xundef=None,
              xzero=None):
    """fenetres [y-W, y+W] (et filet densite + NET_DENS) cherches
    dans la vue ; les LIGNES x dont le sous-noeud est INDEFINI sont
    sautees (l'expression complete est indefinie : jamais un hit,
    convention V450/V455) ; idem les ELEMENTS y indefinis de la vue.
    Chaque coup restant passe d'abord au PRE FILTRE CERTIFIE (cf),
    puis au TIER EXACT via compose(xcode, ycode)."""
    global n_verified, n_pre_global, n_undef_q
    TF = _fr(tgt)
    THRQ = _fr(thr)
    y, W = solve(op, orient, x, ex, c_f, tol, stats["vmax"])
    sv = view["svals"]
    sc = view["scodes"]
    nv = len(sv)
    okrow = np.ones(len(x), dtype=bool)
    if xundef is not None and not (_FULLTIER or _NOSKIP):
        okrow[xundef] = False
    if op == 3 and orient == 1 and not (_FULLTIER or _NOSKIP):
        # Z = v / x : x EXACTEMENT nul (masque exact au build, jamais
        # le test flottaire x == 0.0 — une paire minuscule noyee dans
        # le float vaut 0.0 au float et n'est pas nulle) =>
        # expression indefinie ; convention V450/V455
        okrow[xzero] = False
    stats["rowsk"] += int((~okrow).sum())
    if _TRACE:
        for rix in np.flatnonzero(np.isin(xcodes, list(_TRX))):
            rix = int(rix)
            log("TRACE-LIGNE t=%s op=%d ori=%d xidx=%d code=%d "
                "xval=%r xerr=%r undef=%s zero=%s okrow=%s W=%r y=%r"
                % (tname, op, orient, rix, int(xcodes[rix]), x[rix],
                   ex[rix],
                   (xundef is not None and bool(xundef[rix])),
                   (xzero is not None and bool(xzero[rix])),
                   bool(okrow[rix]), W[rix], y[rix]))
    live = (W >= 0.0) & okrow
    ridx = np.flatnonzero(live)
    lo = y[ridx] - W[ridx]
    hi = y[ridx] + W[ridx]
    starts = np.searchsorted(sv, lo, side="left")
    ends = np.searchsorted(sv, hi, side="right")
    cnt = ends - starts
    stats["slots"] += int(cnt.sum())
    big = np.argsort(cnt)[-3:]
    for bj in big:
        if cnt[bj] > 200:
            ri = int(ridx[bj])
            stats["tops"].append((int(cnt[bj]), float(y[ri]),
                                  float(W[ri]), op, orient,
                                  float(x[ri]), view["n"]))
            stats["tops"].sort(key=lambda t: -t[0])
            del stats["tops"][6:]
    # densite (filet NET_DENS) : arithmetique + dedup plafonne
    lo5 = lo - NET_DENS
    hi5 = hi + NET_DENS
    s5 = np.searchsorted(sv, lo5, side="left")
    e5 = np.searchsorted(sv, hi5, side="right")
    stats["dens"] += int((e5 - s5).sum())
    if not stats["capdens"]:
        tot = int((e5 - s5).sum())
        if stats["dens_add"] + tot <= DISTINCT_CAP:
            for a, b in zip(s5, e5):
                stats["dens_add"] += int(b - a)
                stats["densset"].update(sc[a:b].tolist())
            stats["dens_add"] = len(stats["densset"])
        else:
            stats["capdens"] = True
    serr = view["serrs"]
    su = view["sundef"]
    for pos, xidx in enumerate(ridx):
        a = int(starts[pos])
        b = int(ends[pos])
        if b == a:
            continue
        if b - a > 100000:
            log("  FENETRE GEOGANTE %s : %d elts x=%.6g op=%d ori=%d "
                "c=%.6g tol=%.3e view_n=%d y=%.6g W=%.3e"
                % (tname, b - a, x[xidx], op, orient, c_f, tol,
                   nv, y[xidx], W[xidx]))
        xv = int(xcodes[xidx])
        xf = x[xidx]
        xe = ex[xidx]
        for jj in range(a, b):
            trp = _TRACE and (xv, int(sc[jj])) in _TRACE
            if su[jj] and not (_FULLTIER or _NOSKIP):
                if trp:
                    log("TRACE-ELT skip-undef row=%d code=%d"
                        % (xidx, int(sc[jj])))
                stats["undy"] += 1
                continue
            if cf is not None and not (_FULLTIER or _NOCF):
                Ef, cert = cf(xf, xe, sv[jj], serr[jj])
                if (Ef is not None and np.isfinite(Ef)
                        and abs(Ef - float(tgt)) > thr + cert + et):
                    if trp:
                        log("TRACE-ELT skip-CF row=%d code=%d Ef=%r "
                            "cert=%r t=%r" % (xidx, int(sc[jj]), Ef,
                                              cert, float(tgt)))
                    n_pre_global += 1
                    stats["pre"] += 1
                    continue
            code = sc[jj]
            n_verified += 1
            if n_verified > VERIFY_CAP:
                log("VERIFY_CAP DEPASSE (n_verified > %d)"
                    % VERIFY_CAP)
                chk("SCAN-guard: VERIFY_CAP non depasse", False,
                    "n_verified > %d" % VERIFY_CAP)
                data["per_target"] = per_target
                dump("MACHINERY-BROKEN", False)
                sys.exit(1)
            E = compose(xv, int(code))
            if E is None:
                if trp:
                    log("TRACE-TIER indefini row=%d code=%d"
                        % (xidx, int(code)))
                n_undef_q += 1
                continue
            stats["tier"] += 1
            hitq = le_sqrt5(E[0], E[1], TF, THRQ)
            if SMOKE:
                with mp.workdps(_dps(E)):
                    d = abs(fm(E[0]) + fm(E[1]) * mp.sqrt(5) - tgt)
                if (d <= thr) != hitq:
                    stats["tdes"] += 1
                    if len(data.setdefault("tdes_exemples", [])) < 5:
                        data["tdes_exemples"].append(
                            [tname, str(E[0]), str(E[1]),
                             mp.nstr(d, 12), bool(hitq)])
                if hitq:
                    stats["ncand"] += 1
                    if len(stats["cands"]) < CANDS_STORE:
                        stats["cands"].append((mp.nstr(d, 6), xv,
                                               int(code),
                                               E[0], E[1], op,
                                               orient))
            elif hitq:
                stats["ncand"] += 1
                if len(stats["cands"]) < CANDS_STORE:
                    with mp.workdps(_dps(E)):
                        d = abs(fm(E[0]) + fm(E[1]) * mp.sqrt(5)
                                - tgt)
                    stats["cands"].append((mp.nstr(d, 6), xv,
                                           int(code),
                                           E[0], E[1], op, orient))
            if trp:
                log("TRACE-TIER hitq=%s row=%d code=%d"
                    % (hitq, xidx, int(code)))
    return stats


def _dps(pair):
    bits = max(pair[0].numerator.bit_length(),
               pair[0].denominator.bit_length(),
               pair[1].numerator.bit_length(),
               pair[1].denominator.bit_length())
    d = int(0.35 * bits) + 40
    if d > DPS_CAP:
        data["n_dps_capped"] = data.get("n_dps_capped", 0) + 1
        d = DPS_CAP
    return d


# ---------------- intervalle racine (1,4)/(4,1) -----------------------
# E = op_r(a, B) (orient 0, feuille a gauche) ou op_r(B, a) (orient 1)
# avec |E - t| <= HIT ; a float (af, erreur ea) ; retourne
# ("fin", cb, tolB) | ("vide", 0, 0) | ("inf", 0, inf).
def b_interval(op, orient, af, ea, t_f, et, HITv, Bmax):
    if op == 0:
        cb = t_f - af
        return ("fin", cb, HITv + et + ea + ILLT * abs(cb))
    if op == 1:
        cb = (af - t_f) if orient == 0 else (t_f + af)
        return ("fin", cb, HITv + et + ea + ILLT * abs(cb))
    if op == 2:
        den = abs(af) - ea
        if den > 0.0:
            cb = t_f / af
            return ("fin", cb, (et * abs(af) + abs(t_f) * ea)
                    / (den * max(abs(af), den)) + HITv / den
                    + ILLT * abs(cb))
        if abs(t_f) - et - (abs(af) + ea) * Bmax * (1 + 1e-12) \
                - 1e-12 > HITv:
            # |a_exact| <= |af| + ea ; |B_exact| <= Bmax (1 + 1e-12)
            # + 1e-12 (borne vue, err d'embedding incluse)
            return ("vide", 0.0, 0.0)
        return ("inf", 0.0, math.inf)
    if orient == 0:                    # E = a / B
        if af == 0.0 and ea == 0.0:    # a exact nul : E = 0 != t
            return ("vide", 0.0, 0.0)
        if abs(t_f) > HITv + et:
            cb = af / t_f
            return ("fin", cb, (ea + (HITv + et) * abs(cb)
                                + ILLT * abs(t_f) * abs(cb))
                    / (abs(t_f) - HITv - et))
        return ("inf", 0.0, math.inf)
    cb = af * t_f                      # E = B / a
    return ("fin", cb, (HITv + et) * abs(af) + ea * (HITv + abs(t_f))
            + ILLT * abs(cb))


def newstats():
    return {"slots": 0, "dens": 0, "densset": set(), "dens_add": 0,
            "capdens": False, "tier": 0, "pre": 0, "undy": 0,
            "rowsk": 0, "tdes": 0, "ncand": 0, "cands": [], "tops": [],
            "vmax": max(L2MAX, L3MAX["A"], L3MAX["B"])}


def cleanx(vals, errs):
    fin = np.isfinite(vals)
    return (np.where(fin, vals, 0.0), np.where(fin, errs, 0.0))


L2X, L2E = cleanx(L2S["vals"], L2S["errs"])
L2U = ~L2S["fin"]
L2Z = L2S["zmask"]
PVZ = np.array([pp == Z for pp in POOLP], dtype=bool)
zero_names = sorted(NAMES[i] for i in range(P) if PVZ[i])
_canon5 = {"mult_o3_n1", "mult_o3_n2", "mult_o3_n4", "mult_o3_n5",
           "sqrt5"}
chk("T0-nommes-zero (donnee V454 recopiee) : les noms de valeur "
    "EXACTE (0,0) du pool du scan sont exactement l'intersection "
    "du pool joue avec {mult_o3_n1/n2/n4/n5 (traces tr(Pn)/3, "
    "ordre 3), sqrt5 (alias inerte de zero de la lignee "
    "pool[sqrt5] = (Z[0], ONE[1]))} ; toute divergence = recopie "
    "pool CASSEE (MACHINERY-BROKEN)",
    set(zero_names) == _canon5 & set(NAMES),
    "got %s ; pool joue %d noms" % (zero_names, P))
IDX = np.arange(P)


def fmt_l2(code):
    c = int(code)
    i, j, o = c & 63, (c >> 6) & 63, (c >> 18) & 3
    return "%s%s%s" % (NAMES[i], OPSYM[o], NAMES[j])


def fmt_l3(code, form):
    c = int(code)
    i, j, k = c & 63, (c >> 6) & 63, (c >> 12) & 63
    o1, o2 = (c >> 18) & 3, (c >> 20) & 3
    if form == "A":
        return "(%s%s%s)%s%s" % (NAMES[i], OPSYM[o1], NAMES[j],
                                 OPSYM[o2], NAMES[k])
    return "%s%s(%s%s%s)" % (NAMES[i], OPSYM[o2], NAMES[j],
                             OPSYM[o1], NAMES[k])


# ---------------- SCAN (les cinq cibles dans la MEME boucle) ---------
for _ti, (tname, tgt) in enumerate(targets.items()):
    t_f = float(tgt)
    et = EPSD * abs(t_f) + 1e-30
    stats = newstats()
    log("scan %s (%s) : L2xL3 + recursif (1,4)/(4,1)"
        % (tname, mp.nstr(tgt, 14)))
    # (2,3)/(3,2) : x = L2 (array), vue = L3[form]
    for op_r in range(4):
        for orient in (0, 1):
            for form in ("A", "B"):
                def comp(or_=op_r, ori=orient, f=form):
                    def g(xc, yc):
                        X = dec_l2(xc)
                        Y = dec_l3(yc, f)
                        return op5(or_, X, Y) if ori == 0 \
                            else op5(or_, Y, X)
                    return g
                run_query(L3S[form], L2X, L2E, L2S["codes"], op_r,
                          orient, t_f, HIT + et, comp(), tgt, HIT,
                          tname, stats, cfplain(op_r, orient),
                          xundef=L2U, xzero=L2Z)
    # (1,4)/(4,1) : feuille a + sous-arbre 4 feuilles
    for ia in range(P):
        af, ea = PV[ia], PE[ia]
        ap = POOLP[ia]
        for op_r in range(4):
            for orient in (0, 1):
                if op_r == 3 and orient == 1 and PVZ[ia]:
                    # E = B / a avec a EXACTEMENT nul : expression
                    # indefinie pour TOUT B (convention V450/V455) ;
                    # sans ce garde, b_interval rend cb = 0 tolB = 0
                    # et les fenetres {0} + W=inf noient le scan
                    # (ADDENDA V461-0 (10))
                    continue
                kind, cb, tolB = b_interval(op_r, orient, af, ea,
                                            t_f, et, HIT, stats["vmax"])
                if kind == "vide":
                    continue
                # (2,2) : x = L2 (array), vue = L2 (x et y parmutables
                # — la redondance des echanges est comptee a l'identite)
                for op_s in range(4):
                    for ori_s in (0, 1):
                        def comp22(orr=op_r, ori=orient, ops=op_s,
                                   osi=ori_s, a=ap):
                            def g(xc, yc):
                                X = dec_l2(xc)
                                Y = dec_l2(yc)
                                Bp = op5(ops, X, Y) if osi == 0 \
                                    else op5(ops, Y, X)
                                return op5(orr, a, Bp) if ori == 0 \
                                    else op5(orr, Bp, a)
                            return g
                        run_query(L2S, L2X, L2E, L2S["codes"], op_s,
                                  ori_s, cb, tolB, comp22(), tgt, HIT,
                                  tname, stats,
                                  cfroot(op_r, orient, af, ea, op_s,
                                         ori_s),
                                  xundef=L2U, xzero=L2Z)
                # (1,3)/(3,1) : x = feuille b (array P), vue = L3[form]
                for op_s in range(4):
                    for ori_s in (0, 1):
                        for form in ("A", "B"):
                            def comp13(orr=op_r, ori=orient, ops=op_s,
                                       osi=ori_s, f=form, a=ap):
                                def g(bidx, yc):
                                    Y = dec_l3(yc, f)
                                    Bp = op5(ops, POOLP[bidx], Y) \
                                        if osi == 0 \
                                        else op5(ops, Y, POOLP[bidx])
                                    return op5(orr, a, Bp) \
                                        if ori == 0 \
                                        else op5(orr, Bp, a)
                                return g
                            run_query(L3S[form], PV, PE, IDX, op_s,
                                      ori_s, cb, tolB, comp13(), tgt,
                                      HIT, tname, stats,
                                      cfroot(op_r, orient, af, ea,
                                             op_s, ori_s),
                            xundef=None, xzero=PVZ)
    per_target[tname] = {
        "tier_evals": stats["tier"],
        "prefiltres_certifies": stats["pre"],
        "elements_vus_indefinis": stats["undy"],
        "lignes_x_indefinies_sautees": stats["rowsk"],
        "fenetres_elements": stats["slots"],
        "dens_arith": stats["dens"],
        "dens_distincts": (len(stats["densset"])
                           if not stats["capdens"] else stats["dens"]),
        "dens_cap": stats["capdens"],
        "n_cand_hit": stats["ncand"],
        "cands_stocks": len(stats["cands"]),
        "tdes_cross": stats["tdes"],
    }
    for d, xc, yc, Ea, Eb, opq, orq in stats["cands"][:20]:
        hits_all.append({"target": tname, "dev": d,
                         "expr": None, "pair": [str(Ea), str(Eb)],
                         "codes": [xc, yc, opq, orq]})
    if SMOKE:
        data.setdefault("cands_all", []).extend(
            [tname, d, xc, yc, opq, orq]
            for d, xc, yc, Ea, Eb, opq, orq in stats["cands"])
    log("  %s : tier=%d pre=%d fenetres=%d dens=%d cands=%d"
        % (tname, stats["tier"], stats["pre"], stats["slots"],
           per_target[tname]["dens_distincts"],
           stats["ncand"]))
    for tp in stats["tops"]:
        log("    TOP-FENETRE n=%d y=%.6g W=%.3e op=%d ori=%d "
            "x=%.6g view=%d" % tp)
    rss("scan-" + tname)
data["per_target"] = per_target
data["n_verified"] = n_verified
data["n_prefiltres"] = n_pre_global
data["n_undef_query"] = n_undef_q
_tot_slots = sum(v["fenetres_elements"] for v in per_target.values())
_tot_pre = sum(v["prefiltres_certifies"] for v in per_target.values())
_tot_undy = sum(v["elements_vus_indefinis"] for v in per_target.values())
_tot_tier = sum(v["tier_evals"] for v in per_target.values())
chk("SCAN-comptabilite-prefiltre: somme(fenetres) == "
    "somme(prefiltres_certifies) + somme(elements_vus_indefinis) + "
    "somme(tier_evals) + n_undef_query — chaque element de fenetre "
    "est compte UNE fois : tier exact, elimination CERTIFIEE par "
    "borne float, ou sous-noeud vu INDEFINI (ADDENDA V461-0 ; aucun "
    "echantillonnage)",
    _tot_slots == _tot_pre + _tot_undy + _tot_tier + n_undef_q,
    "slots=%d pre=%d undy=%d tier=%d undef=%d"
    % (_tot_slots, _tot_pre, _tot_undy, _tot_tier, n_undef_q))
_tot_tdes = sum(v["tdes_cross"] for v in per_target.values())
chk("SCAN-TIER-decision-exacte-rationnelle (ADDENDA (9)) : hit = "
    "isolation EXACTE de |p+q sqrt5 - tf| <= 1e-09 par signes et "
    "carres rationnels (aucune borne dps ; mpmath ne consigne plus "
    "que le dev des hits) ; "
    + ("CROSS smoke : decision mpmath (dps bookees) comparee sur "
       "TOUS les tierings : %d desaccord(s)" % _tot_tdes
       if SMOKE else "cross mpmath reserve au smoke"),
    _tot_tdes == 0, "tdes=%d" % _tot_tdes)

# ---------------- identite de couverture (14, 41) --------------------
sym = sum(count_shape(t) for t in SHAPES5)          # recursion bookee
mitm = 4096 * P ** 5 - 512 * P ** 5     # 4096 slots enumere (2,2)
                                       # echanges = 512 P^5 redondants
chk("SCAN-compte: |L2| == 4P^2 == %d et |L3[A]| = |L3[B]| == 16P^3 "
    "== %d (elements indefinis inclus, consignes n_undef)"
    % (4 * P * P, 16 * P ** 3),
    L2S["n"] == 4 * P * P and L3S["A"]["n"] == 16 * P ** 3
    and L3S["B"]["n"] == 16 * P ** 3,
    "got %d / %d / %d" % (L2S["n"], L3S["A"]["n"], L3S["B"]["n"]))
chk("SCAN-identite-couverture: compte symbolique par recursion "
    "(14 formes C_4, count(leaf)=P, count(node)=4 count(L) count(R)) "
    "== contrepartie MITM (4096P^5 enumerees - 512P^5 d'echanges "
    "(2,2) exactement) == P^5 x 14 x 4^4 = classe booquee : "
    "sym=%d mitm=%d book62=%d ; len(SHAPES5)=%d codes distincts=%d"
    % (sym, mitm, BOOKED62, len(SHAPES5), len(SHAPE_CODE)),
    sym == mitm == P ** 5 * 14 * 256
    and (P != 62 or sym == BOOKED62)
    and len(SHAPES5) == 14 == len(SHAPE_CODE))
v455_log_datum = "absent"
for _p in ("/tmp/v455_officiel.log", "/tmp/v455off.log",
           os.path.join(ROOT, "v455_officiel.log")):
    if os.path.exists(_p):
        txt = open(_p).read()
        m = [s for s in ("3283420069888", "3 283 420 069 888")
             if s in txt]
        v455_log_datum = ("%s present : mentions %s ; %d lignes"
                          % (_p, m, txt.count("\n")))
        break
data["v455_log_datum"] = v455_log_datum
log("datum log V455 (hors-depot, relecture supplementaire, jamais "
    "garde) : %s" % v455_log_datum)

# ---------------- garde d'inclusion bookee (ADDENDA V461-0) ----------
KEY420 = {"observed_coefficient": "observed_coefficient",
          "target_insertion": "target_insertion_0.96388",
          "sum_factor_2.31_exact": "sum_factor_2.31_exact",
          "mu_req": "mu_req", "clock_twin": "clock_twin_0.1999980"}
IDENT_U = next((nm for nm in pool if pool[nm] == (Fraction(1),
                                                  Fraction(0))),
               None)
chk("T0-pool-ident: element (1,0) du pool existe (mult_o5_n5 = "
    "tr(M^5)/3 = 1 exact) — expandeur degenere de la garde "
    "d'inclusion", IDENT_U is not None, "u=%s" % IDENT_U)
if IDENT_U is None:
    dump("MACHINERY-BROKEN", False)
    sys.exit(1)


def tokenize(e):
    return re.findall(r"\(|\)|[^()\s]+", e)


OPMAP = {"+": 0, "-": 1, "*": 2, "/": 3}


def p_expr(ts, i):
    node, i = p_term(ts, i)
    while i < len(ts) and ts[i] in ("+", "-"):
        op = ts[i]
        r, i = p_term(ts, i + 1)
        node = (op, node, r)
    return node, i


def p_term(ts, i):
    node, i = p_prim(ts, i)
    while i < len(ts) and ts[i] in ("*", "/"):
        op = ts[i]
        r, i = p_prim(ts, i + 1)
        node = (op, node, r)
    return node, i


def p_prim(ts, i):
    if ts[i] == "(":
        node, i = p_expr(ts, i + 1)
        assert ts[i] == ")", ts
        return node, i + 1
    return ("leaf", ts[i]), i + 1


def t_leaves(nd):
    if nd[0] == "leaf":
        return [nd[1]]
    return t_leaves(nd[1]) + t_leaves(nd[2])


def t_ops(nd):
    if nd[0] == "leaf":
        return []
    return t_ops(nd[1]) + t_ops(nd[2]) + [OPMAP[nd[0]]]


def t_shape(nd):
    if nd[0] == "leaf":
        return ("x",)
    return (t_shape(nd[1]), t_shape(nd[2]))


def t_pair(nd):
    if nd[0] == "leaf":
        return pool[nd[1]]
    return op5(OPMAP[nd[0]], t_pair(nd[1]), t_pair(nd[2]))


def t_mulfirst(nd, uname, k):
    """remplace la premiere feuille L par ((... (L*U) ...)*U) (k
   insertions) — valeur inchangee car U = (1,0) exact."""
    if k == 0:
        return nd
    if nd[0] == "leaf":
        node = ("*", nd, ("leaf", uname))
        return t_mulfirst(node, uname, k - 1)
    return (nd[0], t_mulfirst(nd[1], uname, k), nd[2])


def t_float(nd):
    return pair_embed(t_pair(nd))


def solve1(op, orient, x, ex, c_f, tol, dmax):
    y, W = solve(op, orient, np.array([x]), np.array([ex]), c_f,
                 tol, dmax)
    return float(y[0]), float(W[0])


def assert_intervals(nd, c_f, tol, fails):
    if nd[0] == "leaf":
        return
    op = OPMAP[nd[0]]
    l, r = nd[1], nd[2]
    if l[0] == "leaf":
        v, e = t_float(l)
        y, W = solve1(op, 0, v, e, c_f, tol, 1.0)
        if r[0] == "leaf":
            vr, _ = t_float(r)
            if abs(vr - y) > W:
                fails.append(("feuille-a-feuille", nd))
            return
        assert_intervals(r, y, W, fails)
    elif r[0] == "leaf":
        v, e = t_float(r)
        y, W = solve1(op, 1, v, e, c_f, tol, 1.0)
        vl, _ = t_float(l)
        if abs(vl - y) > W:
            fails.append(("gauche", nd))
            return
        assert_intervals(l, y, W, fails)
    else:
        v, e = t_float(l)
        y, W = solve1(op, 0, v, e, c_f, tol, 1.0)
        assert_intervals(r, y, W, fails)


guard_a = []
guard_b = []
guard_b_sgn = []
ok_inc = True
for tn in targets:
    rec = best420[KEY420[tn]]
    tree = p_expr(tokenize(rec[0]), 0)[0]
    n0 = len(t_leaves(tree))
    pars_ok = pstr(t_pair(tree)) == rec[1]
    t5 = t_mulfirst(tree, IDENT_U, 5 - n0) if n0 <= 5 else None
    ok_a = False
    ok_b = False
    sgn = 0
    fails = []
    if t5 is not None:
        assert len(t_leaves(t5)) == 5
        code = preorder_code(t_shape(t5))
        sh = SHAPE_CODE.get(code)
        if sh is not None:
            val5 = exact_tree5(sh, [pool[nm] for nm in
                                    t_leaves(t5)], t_ops(t5))
            ok_a = (val5 is not None and val5 == t_pair(tree)
                    and val5 == t_pair(t5))
            # signe du rejou V420 : le scan V420 prend min sur
            # sgn +-1 ; la garde (b) teste |E - sgn*t| <= dev
            with mp.workdps(40):
                _p = t_pair(t5)
                mv = fm(_p[0]) + fm(_p[1]) * mp.sqrt(5)
                sgn = -1 if abs(mv + targets[tn]) < \
                    abs(mv - targets[tn]) else 1
            # marge 1e-3 : le dev consigne est un string 4 chiffres
            # qui peut etre arondi a la baisse de ~2,4e-4 relatif
            dev_a = mp.mpf(rec[2]) * (1 + mp.mpf("1e-3")) + 1e-15
            fails = []
            assert_intervals(t5, sgn * float(targets[tn]),
                             float(dev_a) + EPSD * abs(
                                 float(targets[tn])) + 1e-30,
                             fails)
            ok_b = not fails
    guard_a.append((tn, n0, pars_ok, ok_a))
    guard_b.append((tn, n0, ok_b, fails[:3]))
    guard_b_sgn.append((tn, sgn))
    if not (pars_ok and ok_a and ok_b):
        ok_inc = False
data["inclusion_garde_a"] = guard_a
data["inclusion_garde_b"] = guard_b
data["inclusion_garde_b_sgn"] = guard_b_sgn
chk("SCAN-garde-inclusion-a (TIER/DECODE) : chaque ratage V420 "
    "rejoue est reproduit a 5 feuilles par son expandeur degenere "
    "(* U, U=(1,0)) — parse de l'expression, forme Catalan "
    "reconnue, exact_tree5 (numerotation post-ordre des operateurs "
    "rejouee), valeur EGALE a la paire exacte de l'artefact au "
    "pair pres ; ADDENDA V461-0 : la garde bookee d'echelle "
    "(meilleur ratage MITM <= attendu) est fausse par construction "
    "(attendu ~1e-07 hors fenetre 1e-09) — remplacee par cette "
    "garde deterministe, consignes : %s" % guard_a,
    all(a[2] and a[3] for a in guard_a),
    detail="; ".join("%s n=%d pars=%s a=%s" % g for g in guard_a))
chk("SCAN-garde-inclusion-b (NON-VACUITE REQUETE) : aux positions "
    "(forme, feuilles, operateurs) de chaque reproduction "
    "degeneree, l'intervalle calcule par le MEME solveur que la "
    "requete officielle (solve, tolerance = ecart consigne du "
    "record) contient la valeur float du sous-arbre frere a "
    "chaque niveau : %s" % guard_b,
    all(g[2] for g in guard_b),
    detail="; ".join("%s n=%d b=%s fails=%s" % g
                     for g in guard_b))
data["inclusion_garde_c"] = ("fenetre HIT vide partout -> garde "
                             "d'echelle non applicable ; attendus "
                             "relus consignes dans "
                             "inclusion_expected"
                             if not hits_all else
                             "%d candidate(s) <= HIT : meilleur dev "
                             "consigne ; attendu relu consigne "
                             "(attendus ~1e-07 hors HIT — "
                             "ADDENDA V461-0)" % len(hits_all))
chk("SCAN-guard: VERIFY_CAP non depasse (n_verified = %d <= %d)"
    % (n_verified, VERIFY_CAP), n_verified <= VERIFY_CAP)

# ---------------- chance (formule V450, nouveaux N) ------------------
E_false = mp.mpf(0)
dens = {}
for tn in targets:
    D = per_target[tn]["dens_distincts"]
    densv = mp.mpf(D) / (2 * NET_DENS)
    tol_t = max(mp.mpf(10) ** -9, mp.mpf(10) ** -9 * abs(targets[tn]))
    contrib = densv * 2 * tol_t
    dens[tn] = [per_target[tn]["fenetres_elements"], D,
                mp.nstr(densv, 6), mp.nstr(contrib, 6),
                per_target[tn]["dens_cap"]]
    E_false += contrib
chk("chance: E_false = %s CONSIGNEE (densite sur codes distincts "
    "au filet 1e-05 des intervalles de la requete, CAP 500 000 "
    "par cible ; garde <= 1e-1 PORTANT UNIQUEMENT sur un hit "
    "eventuel — l'absence de hit est un certificat EXHAUSTIF, "
    "elle ne depend pas de E_false, ADDENDA V450-1 consigne "
    "recopie) [fenetres, distincts, densite, contrib, cap]"
    % (mp.nstr(E_false, 4),),
    (E_false <= mp.mpf("0.1")) or not hits_all,
    detail=str(dens) + " hits=%d" % len(hits_all))

# ---------------- fabrication ----------------------------------------
ALLOWED = {"V308", "V414", "V325", "V209", "V420", "V450", "V417"}
chk("T0-fabrication: artefacts LUS = %s — sous-ensemble des "
    "licites {V308,V414,V325,V209,V420,V450,V417} (pattern V455 : "
    "cibles/inclusions licites) ; RIEN D'AUTRE ; log V455 "
    "hors-depot relu comme datum, jamais comme garde"
    % sorted(set(ARTIFACTS_LOADED)),
    set(ARTIFACTS_LOADED) <= ALLOWED,
    detail="loaded=%s datumlog=%s" % (sorted(set(ARTIFACTS_LOADED)),
                                      v455_log_datum))

# ---------------- verdict --------------------------------------------
data["E_false"] = mp.nstr(E_false, 6)
data["hits"] = hits_all
data["duree_s"] = time.time() - T0_CLOCK
data["rss_peaks"] = RSS_PEAKS
data["n_ill"] = n_ill
data["n_undef"] = n_undef
data["max_pool_absval"] = VMAXV
data["min_pool_absval_nz"] = VMINNZ
guard_red = [c["name"] for c in checks
             if not c["ok"] and not c["name"].startswith("chance")]
if guard_red:
    final = "MACHINERY-BROKEN"
elif hits_all:
    final = ("HAUTEUR-5-POOL62-HIT-MITM" if E_false <= mp.mpf("0.1")
             else "HAUTEUR-5-POOL62-HIT-NAPPE")
else:
    final = "HAUTEUR-5-POOL62-VIDEE-MITM"
if SMOKE:
    log("SMOKE : verdict %s NON porte (aucun verdict fume au "
        "smoke) ; gardes consignees" % final)
    dump("SMOKE-COMPLETE (verdicts non rendus) : %d checks, %d "
         "rouges hors chance : %s" % (len(checks), len(guard_red),
                                      guard_red or "aucune"),
         not guard_red)
else:
    dump(final, final == "HAUTEUR-5-POOL62-VIDEE-MITM"
         or final.endswith("-MITM"))
    log("cible=OPEN 12-36 : %s ; %d hits ; E_false=%s ; "
        "n_verified=%d ; identite couverture %d == %d ; "
        "duree %.0f s" % (final, len(hits_all), mp.nstr(E_false, 4),
                          n_verified, sym, mitm,
                          time.time() - T0_CLOCK))
    sys.exit(0 if not guard_red else 1)
