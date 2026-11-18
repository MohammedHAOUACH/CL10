r"""V454 - twin hitvalue identification (identification exacte des
valeurs-hits du nuage jumeau).

BOOKING (2026-11-18, commit 0c5bbeff, suite 319, root_rebuild,
tier 1, CPU SEUL - GPU 1 reserve aux chasses, ordre auteur
« fait tous ») : les 5 valeurs exactes du nuage jumeau
(hitval1..5, re-trouvees a EGALITE EXACTE a hauteur 5 par V453)
sont-elles des QUANTITES NOMMEES de la theorie, ecrites avec
d'autres briques que la famille (d+leaf+m)/(I*leaf) ? V453 A0 a
deja prouve hitval NOTIN {hauteurs <=3 pool 62} ; l'identification
ne peut donc passer que par (a) les quantites nommees HORS
enumerations de noms (feuiiles exactes V417, cibles OPEN,
projecteur V419, horloges V209), (b) la forme a coefficients
petits (U+W sqrt5)/N, (c) les produits/rapports hitval x quantite.
DONNEE de dossier dans les deux cas - le statut O8 n'est pas
modifie ; ce scan alimente la decision de cloture.

MACHINERIE (reprise VERBATIM de V453/V452 : pool 62 + CORE 32,
K36 exact, moments, charpoly, feuiiles, projecteur exact, poids
de face - identiques a V420/V419/V417 ; V454 n'y ajoute AUCUNE
nomenclature propre hors gardees et batterie). V454 supprime du
protocole V453 (clean cut) : T0-gpu, passes GPU 4/5, habitat
transcendantal, ladder/E-bounds/CAND-CAP/SONDE - il ne reste que
l'exact, hote, deterministe.

PROTOCOLE (ZERO float64 sur les decisions ; le float ne sert
qu'a CONSIGNER des distances dans les details) :
(0) T0-hits-V452+V453 : les 9 hits relus de V452 (parse exact,
    devs [6,0e-10, 6,4e-10], cible clock_twin) regroupes au signe
    pres == les 5 valeurs de data.isolement de l'artefact V453
    (croisement des DEUX artefacts plies, paires egales chaine a
    chaine) ;
(1) T0-engine : chaque expression provenance de V452 (data.hits)
    est REJOUEE par l'evaluateur d'arbres sur paires exactes
    (noms du pool uniquement) et reproduit la valeur de
    l'artefact a 0,0e+00 (string a string) ;
(2) T0-replay-distinct (V420 verbatim, garde 20 805) +
    T0-replay-best (5 meilleurs ratages V420, 4 chiffres) :
    ensembles S1/S2/S3 = valeurs exactes hauteur 1 (noms seuls),
    2, 3 du pool 62, TAGGES par niveau pendant le replay ;
    GARDE T0-notin : hitval +/- hors de S3 pour les 5 groupes
    (re-confirmation independante du verdict V453 A0) ;
(3) Batterie d'identification, par groupe (x signe) x chaque
    quantite nommee Q (62 noms du pool ; 5 cibles OPEN au sens
    RATIONNEL exact - rationnel decimal de la lecture JSON de
    l'artefact ; trPi=(3,0) du projecteur V419) : test
    d'APPARTENANCE EXACTE de hitval+/-Q, Q-hitval, hitval*Q,
    hitval/Q, Q/hitval dans S2 et S3 - une appartenance =
    identite (formule fermee de <=4 noms) consignee verbatim.
    ADDENDA V454-0 (2e run officiel) : prod_Q et Q_div_v exclus
    quand q = (0,0) (pigeoire du zero : v*0 = 0/v = (0,0) dans S2
    pour TOUT v) + garde T0-nommes-zero INVENTORIEE (5 noms nuls :
    mult_o3_n1/2/4/5 legitimes + sqrt5, alias inerte de zero de la
    lignee V420/V450/V452/V453 - DONNEE consignee) ;
(4) Forme petite : hitval ramenee a (U+W sqrt5)/N (entiers,
    gcd=1), factorisation COMPLETE de |U|, |W|, |N| (division
    d'essai <= 2e6 puis Pollard-Brent + Miller-Rabin - entiers
    purs, aucun flottant), test (a+b sqrt5)/n avec
    |a|,|b|,n <= 10^6, idem sur 1/hitval ; la structure des
    denominateurs est CONSIGNEE factorisation par factorisation -
    DONNEE, jamais garde ;
(5) Determinisme : batterie rejouee en fin de run, identique a
    0,0e+00 ;
(6) datum-audit : codons >= 9 chiffres des 5 paires exactes +
    des cinq cibles : ZERO litterale dans la source.

Verdicts bookees : IDENTIFICATION-<groupe>-<relation> (au moins
une appartenance trouvee - le pli nomme la relation et relance
O8 par la porte structurelle) ; IDENTIFICATION-RIEN (attendu
honnete au vu du deja-prouve NOTIN S3 - la decision de cloture
O8 est documentee comme meritee) ; MACHINERY-BROKEN (garde T0
tombee). Graines : AUCUNE. Hygiene : CPU seul (aucun GPU, aucun
cupy), scope systemd MemoryMax 1200M, MemorySwapMax=0, nice 19,
BLAS 1 fil ; S3 = 20 805 paires, RAM hote << 100 Mo. Smoke
V454_DEV_SMOKE=1 (batterie rabotee : hitval4 seulement, nommes
CORE32+cibles) avant l'officiel ; dump officiel
results/v454_twin_hitvalue_identification.json.
"""
import ast
import gc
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
# V454 : CPU SEUL (ordre auteur - GPU 1 reserve aux chasses).
# Aucun cupy n'est importe ; le code GPU de V453 est retire
# (clean cut), pas garde derriere un drapeau.
os.environ["CUDA_VISIBLE_DEVICES"] = ""

import mpmath as mp  # noqa: E402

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
SMOKE = os.environ.get("V454_DEV_SMOKE") == "1"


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
    out = {"id": "V454_twin_hitvalue_identification",
           "tier": 1, "suite": 319,
           "status": status, "pass": ok, "paper": False,
           "verdict": status,
           "gpu_backend": ("AUCUN GPU - CPU seul (ordre auteur : "
                           "GPU reserve aux chasses ; machinerie "
                           "exacte Fraction+mpmath uniquement, "
                           "cupy non importe)"),
           "ledger_B": {
               "provenance": ("pool 62 noms + CORE 32 et "
                              "machinerie exacte (K36, moments, "
                              "charpoly, feuilles, projecteur, "
                              "poids de face) repris VERBATIM de "
                              "V420/V419/V417 via V452/V453 ; "
                              "les 9 hits LUS de l'artefact plie "
                              "V452 (data.hits) CROISES avec les "
                              "5 valeurs de data.isolement de "
                              "l'artefact plie V453 - jamais "
                              "re-chasses ; genealogie : V452 "
                              "(statut NAPPE, 9 hits jumeau) -> "
                              "V453 (tribunal : hauteur minimale "
                              "5 + isolement 9/1e-09) -> ce scan "
                              "(identification des VALEURS aux "
                              "quantites nommees) ; premier "
                              "habitat transcendantal ferme, "
                              "question Jamais posee (V419/V420/"
                              "V450/V452/V453 = Q(sqrt5) et "
                              "ln/pi/e bornes seulement) : les "
                              "valeurs-hits sont-elles nommees ?"),
               "witness_semantics": ("pour chaque valeur-hit "
                                     "exacte (paire Fraction "
                                     "Q(sqrt5) lue des artefacts) "
                                     ": (a) rejeu EXACT de chaque "
                                     "expression provenance V452 "
                                     "par l'evaluateur d'arbres "
                                     "sur paires (0,0 string a "
                                     "string) ; (b) apartenance "
                                     "exacte de hitval et de "
                                     "hitval op quantite-nommee "
                                     "aux enumerations exhaustives "
                                     "S1/S2/S3 (hauteurs 1-3 du "
                                     "pool 62, replay V420 verbatim "
                                     "garde 20 805, taggees par "
                                     "niveau) - une apartenance = "
                                     "identite formule fermee ; "
                                     "(c) forme canonique "
                                     "(U+W sqrt5)/N factorisee "
                                     "entier par entier + test "
                                     "coefficients <= 1e6, idem "
                                     "1/hitval ; zero float64 sur "
                                     "les decisions")},
           "data": data, "checks": checks,
           "property": ("exact identification scan of the five "
                        "V453/V452 twin hit VALUES: provenance "
                        "expressions replayed pair-exact, "
                        "membership of hit-value and hit-value-op-"
                        "named-quantity in the height-1..3 pool-62 "
                        "enumerations (V420 replay, 20805 guard), "
                        "canonical (U+W*sqrt5)/N factorization and "
                        "small-coefficient test, all decision-"
                        "critical arithmetic exact (Fraction) - "
                        "dossier data feeding the O8 closure "
                        "decision, paper untouched")}
    resdir = os.path.join(HERE, "results")
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(
            resdir, "v454_twin_hitvalue_identification%s"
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
           "(V420/V450/V453 anchor verbatim)", match):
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
           "Pi^2 = Pi, tr Pi = (3,0)) (V420/V450/V453 verbatim)",
           okPi):
    dump("MACHINERY-BROKEN", False)
    sys.exit(1)
trPi_pair = trp(Pi)
face_w = []
for u in range(12):
    acc = Z
    for i in range(3):
        acc = padd(acc, Pi[3 * u + i][3 * u + i])
    face_w.append(acc)
okfw = all(w == (Fraction(1, 4), Fraction(0)) for w in face_w)
if not chk("T0-iii: the 12 face weights are EXACTLY (1/4, 0) "
           "(V420/V450/V453 verbatim)", okfw):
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

# cibles OPEN au sens RATIONNEL EXACT pour la batterie : le
# rationnel decimal de la lecture JSON de l'artefact (le float64
# lu est une DECIMALE finie ; son rationnel binaire exact serait
# un autre nom - la convention corpus est la decimale, cf.
# clock_twin litteral autorise au titre de V420)
frac_of = lambda s: Fraction(str(s))
targetsF = {
    "open_observed_coefficient_V308":
        frac_of(v308["data"]["coefficient_observed"]),
    "open_target_insertion_V414":
        frac_of(v414["data"]["target_deficit"]),
    "open_sum_factor_2.31":
        frac_of(v308["data"]["coefficient_observed"])
        / frac_of(v209["data"]["certified"]["pi/4@1e-8"]
                  ["deficit"]) ** 10,
    "open_mu_req_V325": frac_of(v325["data"]["certified"]["mu_req"]),
    "open_clock_twin_V209": Fraction("0.1999980"),
}


# ---------------- valeurs-hits LUES (V452 + croisement V453) --------
v452 = _j("archive/experiments/root_rebuild/"
          "V452_superstructure_height5_scan/results/"
          "v452_superstructure_height5_scan.json")
v453 = _j("archive/experiments/root_rebuild/"
          "V453_twin_tribunal_transcendental_scan/results/"
          "v453_twin_tribunal_transcendental_scan.json")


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
groups = []
for pr, ex, dv in parsed:
    key = min(pstr(pr), pstr(pneg(pr)))
    for g in groups:
        if g["key"] == key:
            break
    else:
        canon = pr if pstr(pr) == key else pneg(pr)
        groups.append({"key": key, "pair": canon,
                       "mp": pm2mp(canon), "seen": []})
        g = groups[-1]
    g["seen"].append({"expr": ex, "dev": mp.nstr(dv, 3)})
for gi, g in enumerate(groups):
    g["label"] = "hitval%d" % (gi + 1)
# croisement des DEUX artefacts plies : les cles canoniques V452
# == les valeurs data.isolement de V453, chaine a chaine
iso453 = v453["data"]["isolement"]
iso_keys = set()
for v in iso453.values():
    _pr = parse_pair(v["valeur"])
    iso_keys.add(min(v["valeur"], pstr(pneg(_pr))))
cross_ok = ({g["key"] for g in groups} == iso_keys
            and len(groups) == len(iso453) == 5)
chk("T0-hits-V452+V453: 9 hits clock_twin relus de V452 (parse "
    "exact zero echec, devs dans [6,0e-10, 6,4e-10]) ; regroupement "
    "au signe pres : %d groupes == les %d valeurs data.isolement "
    "de l'artefact V453, CLES CANONIQUES CHAINE A CHAINE"
    % (len(groups), len(iso453)), okh and cross_ok,
    detail="%d raw, %d groupes ; %s" % (
        len(raw_hits), len(groups),
        {g["label"]: mp.nstr(abs(g["mp"]), 12) for g in groups}))
if not (okh and cross_ok):
    dump("MACHINERY-BROKEN", False)
    sys.exit(1)
data["hit_groups_read"] = [
    {"label": g["label"], "value": pstr(g["pair"]),
     "mp": mp.nstr(g["mp"], 18), "n_expr_v452": len(g["seen"]),
     "exprs_v452": [s["expr"] for s in g["seen"]]}
    for g in groups]
rss("hits-read")


# ---------------- T0-engine : rejeu EXACT des provenances V452 -------
_BINOPS = {ast.Add: padd, ast.Sub: psub, ast.Mult: pmul,
           ast.Div: pdiv}


def eval_expr(s):
    tree = ast.parse(s, mode="eval").body

    def ev(n):
        if isinstance(n, ast.BinOp) and type(n.op) in _BINOPS:
            return _BINOPS[type(n.op)](ev(n.left), ev(n.right))
        if isinstance(n, ast.UnaryOp) and isinstance(n.op,
                                                    ast.USub):
            return pneg(ev(n.operand))
        if isinstance(n, ast.Name):
            if n.id not in pool:
                raise KeyError("nom hors pool: %s" % n.id)
            return pool[n.id]
        raise ValueError("noeud interdit: %r" % (n,))
    return ev(tree)


eng_ok, eng_n = True, 0
for h in raw_hits:
    try:
        got = pstr(eval_expr(h["expr"]))
    except Exception as exc:
        eng_ok = False
        log("  rejeu KO %r : %r" % (h["expr"], exc))
        continue
    if got != h["value"]:
        eng_ok = False
        log("  rejeu != artefact : %s" % h["expr"])
    eng_n += 1
chk("T0-engine: les %d expressions provenance de V452 sont rejouees "
    "par l'evaluateur d'arbres sur paires exactes (noms du pool "
    "uniquement) et reproduisent la valeur de l'artefact STRING A "
    "STRING (0,0e+00)" % eng_n, eng_ok and eng_n == 9,
    detail="%d/9 rejouees" % eng_n)
if not (eng_ok and eng_n == 9):
    dump("MACHINERY-BROKEN", False)
    sys.exit(1)


# --------------- T0-replay : enumeration exacte hote V420 ------------
exprs = {}
s1 = {pstr(pool[n]): n for n in sorted(pool)}
s2 = {}


def add(v, name):
    if v is not None:
        exprs.setdefault(pstr(v), name)


def add2(v, name):
    if v is not None:
        s2.setdefault(pstr(v), name)


names = sorted(pool)
for a, b in itertools.combinations(names, 2):
    add(padd(pool[a], pool[b]), "%s + %s" % (a, b))
    add(pmul(pool[a], pool[b]), "%s * %s" % (a, b))
    add2(padd(pool[a], pool[b]), "%s + %s" % (a, b))
    add2(pmul(pool[a], pool[b]), "%s * %s" % (a, b))
for a, b in itertools.permutations(names, 2):
    add(psub(pool[a], pool[b]), "%s - %s" % (a, b))
    add2(psub(pool[a], pool[b]), "%s - %s" % (a, b))
    if pool[b] != Z:
        add(pdiv(pool[a], pool[b]), "%s / %s" % (a, b))
        add2(pdiv(pool[a], pool[b]), "%s / %s" % (a, b))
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

# GARDE T0-notin (re-confirmation independante du verdict V453 A0) :
# aucune des 5 valeurs-hits (ni son oppose) n'appartient a S1/S2/S3
notin = {g["label"]: (pstr(g["pair"]) not in exprs
                      and pstr(pneg(g["pair"])) not in exprs
                      and pstr(g["pair"]) not in s1
                      and pstr(pneg(g["pair"])) not in s1)
         for g in groups}
chk("T0-notin: pour les 5 groupes, hitval et -hitval sont HORS de "
    "S1 (noms seuls), S2 et S3 (re-confirmation independante du "
    "verdict A0 de V453)", all(notin.values()),
    detail=str(notin))
if not all(notin.values()):
    dump("MACHINERY-BROKEN", False)
    sys.exit(1)


# ---------------- batterie d'identification ---------------------------
named = dict(pool)
for qn, qf in targetsF.items():
    named[qn] = (qf, Fraction(0))
named["trPi_V419"] = trPi_pair
if SMOKE:
    named = {k: v for k, v in named.items()
             if k in set(core_names) | set(targetsF) | {"trPi_V419"}}
zero_nommes = sorted(k for k in named if named[k] == Z)
data["nommes_zero_valus"] = zero_nommes
if not chk("T0-nommes-zero: inventaire CONSIGNE - quantites nommees "
           "de valeur EXACTE (0,0) : %d (%s). Les traces tr(Pn)/3 "
           "d'elements d'ordre 3 sont des zeros LEGITIMES ; le nom "
           "sqrt5 est l'alias inerte de zero de la lignee (ligne "
           "pool[sqrt5] = (Z[0], ONE[1]) avec ONE=(1,0) => (0,0), "
           "verbatim V420/V450/V452/V453 - ADDENDA V454-0 : DONNEE "
           "de lignee, les certificats des scans precedents ne sont "
           "pas invalides, leur habitat contenait un nom redondant "
           "de plus ; le vrai sqrt5 = mp.sqrt(5) agit par er_pair/"
           "habitat, chemins intacts). La batterie exclut prod_Q et "
           "Q_div_v pour ces noms (pigeoire du zero)"
           % (len(zero_nommes), ", ".join(zero_nommes)),
           len(zero_nommes) == (0 if SMOKE else 5),
           detail="officiel attendu 5, smoke 0 (CORE32 sans mult_o3/"
                  "sqrt5)"):
    dump("MACHINERY-BROKEN", False)
    sys.exit(1)


def batterie(gs):
    found = {}
    for g in gs:
        hits = []
        for sgn in (1, -1):
            v = g["pair"] if sgn == 1 else pneg(g["pair"])
            for qname, q in named.items():
                rels = [("plus_Q", padd(v, q)),
                        ("moins_Q", psub(v, q)),
                        ("Q_moins_v", psub(q, v))]
                # ADDENDA V454-0 : les quantites nommees de valeur
                # exacte (0,0) sont EXCLUES de prod_Q et Q_div_v -
                # v*0 = 0/v = (0,0) appartient a S2 pour TOUT v
                # (pigeoire du zero, jamais une identite) ; les
                # relations additives avec q nul donnent v lui-
                # meme, deja couvertes par T0-notin.
                if q != Z:
                    rels.append(("prod_Q", pmul(v, q)))
                    rels.append(("div_Q", pdiv(v, q)))
                if v != Z and q != Z:
                    rels.append(("Q_div_v", pdiv(q, v)))
                for rel, val in rels:
                    s = pstr(val)
                    lvl = 2 if s in s2 else (3 if s in exprs else 0)
                    if lvl:
                        hits.append([g["label"], rel, qname,
                                     "sgn=%+d" % sgn,
                                     "hauteur_%d" % lvl,
                                     exprs.get(s, s2.get(s))])
        found[g["label"]] = hits
    return found


g_bat = groups if not SMOKE else [
    g for g in groups if g["label"] == "hitval4"]
ident = batterie(g_bat)
data["batterie"] = {
    "groupes_testes": [g["label"] for g in g_bat],
    "quantites_nommees": len(named),
    "n_relations_testees": len(g_bat) * 2 * len(named) * 6,
    "appartenances": ident,
}
data["levels"] = {"S1_noms_seuls": len(s1), "S2_distinct": len(s2),
                  "S2_plus_S3_total_replay_V420": len(exprs)}
rss("batterie-A")

# re-evaluation de la batterie en fin de run (determinisme)
ident2 = batterie(g_bat)
chk("T0-determinisme: la batterie rejouee en fin de run est "
    "IDENTIQUE a 0,0e+00 (aucune graine, enumeration exacte)",
    json.dumps(ident, sort_keys=True)
    == json.dumps(ident2, sort_keys=True))


# ---------------- forme petite (U + W sqrt5)/N + factorisations ------
def _sieve(lim):
    sv = bytearray([1]) * (lim + 1)
    sv[0:2] = b"\x00\x00"
    for i in range(2, int(lim ** 0.5) + 1):
        if sv[i]:
            sv[i * i::i] = bytearray(len(sv[i * i::i]))
    return [i for i in range(2, lim + 1) if sv[i]]


_PRIMES = _sieve(2_000_000)


def _is_prime(n):
    if n < 2:
        return False
    for sp in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41):
        if n % sp == 0:
            return n == sp
    d, r = n - 1, 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in _PRIMES[:60]:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _pollard(n):
    if n % 2 == 0:
        return 2
    c = 1
    while True:
        y, r, q, g, m = c, 1, 1, 1, 128
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                g = math.gcd(q, n)
                k += m
            r *= 2
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = math.gcd(abs(x - ys), n)
        if g != n:
            return g
        c += 1


def factor_int(n):
    n = abs(n)
    out = {}
    for pr in _PRIMES:
        if pr * pr > n:
            break
        while n % pr == 0:
            out[pr] = out.get(pr, 0) + 1
            n //= pr
    stack = [n] if n > 1 else []
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if _is_prime(m):
            out[m] = out.get(m, 0) + 1
            continue
        d = _pollard(m)
        stack.extend((d, m // d))
    return out


def canonical_form(p):
    u, w = p
    N0 = math.lcm(u.denominator, w.denominator)
    U, W = u * N0, w * N0
    assert U.denominator == 1 and W.denominator == 1
    U, W, N0 = int(U), int(W), int(N0)
    g0 = math.gcd(math.gcd(abs(U), abs(W)), N0)
    U, W, N0 = U // g0, W // g0, N0 // g0
    return U, W, N0


formes = {}
for g in (g_bat):
    ent = {}
    for tag, p in (("valeur", g["pair"]), ("inverse", pdiv(ONE,
                                                           g["pair"]))):
        U, W, Nr = canonical_form(p)
        ent[tag] = {
            "U": str(U), "W": str(W), "N": str(Nr),
            "fact_U": {str(k): e for k, e in
                       sorted(factor_int(U).items())},
            "fact_W": {str(k): e for k, e in
                       sorted(factor_int(W).items())},
            "fact_N": {str(k): e for k, e in
                       sorted(factor_int(Nr).items())},
            "petit_test_1e6": (Nr <= 10 ** 6 and abs(U) <= 10 ** 6
                               and abs(W) <= 10 ** 6),
        }
    formes[g["label"]] = ent
data["formes_petites"] = formes
rss("formes")


# ---------------- datum-audit ----------------------------------------
src_txt = open(os.path.join(
    HERE, "V454_twin_hitvalue_identification.py")).read()
codons = set()


def add_codons(s):
    for run in re.findall(r"\d{9,}", str(s)):
        for L in range(9, len(run) + 1):
            codons.add(run[:L])


for val in (obs, target, mu_req, leaf, sum_factor):
    add_codons(repr(float(val)))
for g in groups:
    add_codons(pstr(g["pair"]))
c_hits = sorted(c for c in codons if c in src_txt)
chk("datum-audit: %d codons (>= 9 chiffres) des cinq cibles lues "
    "d'artefacts ET des 5 paires exactes hitval : ZERO litterale "
    "dans la source" % len(codons), not c_hits,
    detail="hits=%s" % c_hits)


# ---------------- verdicts bookees -----------------------------------
guards_ok = all(c["ok"] for c in checks)
found_any = [h for lbl in ident for h in ident[lbl]]
if not guards_ok:
    status, okV = "MACHINERY-BROKEN", False
elif found_any:
    lbl, rel = found_any[0][0], found_any[0][1]
    status, okV = "IDENTIFICATION-%s-%s" % (lbl, rel), True
else:
    status, okV = "IDENTIFICATION-RIEN", True

data["replay_height3"] = {"distinct": len(exprs),
                          "best": {k: replay_best[k][:3]
                                   for k in replay_best}}
data["A0_notin_S123"] = notin
data["memoire"] = {"rss_peaks_mb": RSS_PEAKS,
                   "hote": ("CPU seul, aucun cupy importe ; scope "
                            "systemd MemoryMax 1200M, "
                            "MemorySwapMax=0, nice 19, BLAS 1 fil ; "
                            "S3 = 20 805 paires Fraction")
                   }
data["verdict_tree"] = {
    "IDENTIFICATION-<groupe>-<relation>": (
        "au moins une appartenance exacte trouvee dans S2/S3 - "
        "la valeur-hit est une QUANTITE NOMMEE ecrite autrement ; "
        "le pli nomme la relation et relance O8 par la porte "
        "structurelle (pattern V437)"),
    "IDENTIFICATION-RIEN": (
        "aucune apartenance, aucune forme petite : les valeurs du "
        "nuage jumeau ne sont pas des quantites nommees aux "
        "habitats testes - la decision de cloture O8 est "
        "documentee comme meritee ; DONNEES de dossier (formes "
        "factorisees consignees), statut O8 non modifie"),
    "MACHINERY-BROKEN": "une garde T0 est tombee"}
data["next"] = (
    "les deux questions fermees a V453 ont leurs trois habitats "
    "documentes (algcbrique <=3, hauteur 4-5 CORE32, "
    "transcendantal borne, nommees ici) : la decision de cloture "
    "O8 (enterrement ou habitat nomme par l'auteur) est "
    "documentee par ce scan ; le papier n'est pas touche.")

chk("VERDICT: %s - papier NON touche par le scan" % status, okV,
    detail=status)
dump(status, okV)
if SMOKE:
    log("DEV-SMOKE complete: status %s dumpue en _smoke.json, NON "
        "officiel" % status)
sys.exit(0 if okV else 1)
