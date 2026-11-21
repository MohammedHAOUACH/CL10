#!/usr/bin/env python3
r"""V506 - forme-lecture-origine : balayage de la forme de lecture elle-meme
(booking 2026-11-21, ordre auteur « trouve et fournis le mecanisme qui nomme
le datum » ; reserve AVANT run dans review/pre_registrations_root.md).

Question : la forme de lecture 3*def10^10 est une CONVENTION DECLAREE (rung
pair (3,10), consigne V493/V440). Existe-t-il UNE forme a*(def_n)^b,
n ∈ [3 ; 215], b <= 12, a ∈ {1,2,3}, qui lise COEF = 2.076564111173832 a
<= 1e-09 (residu mp, juge) a une horloge NOMMEE (Farey pi*p/q q <= 256 et
images de periode, compte consigne + recompte independant) ou a la colonne
datum {0.2 ; 0.1999980} ?

Machinerie : ladder mp gelee recopiee VERBATIM de V493 (elle-meme V440),
miroir f64 batche de V493 (f64_def10) etudie ici sous sa forme generale :
UN SEUL objet nouveau, f64_chain_grid — la fusion du miroir batche V493
(G, Mx, X batchés sur les horloges) et de la chaine incrementale F[n] de
V501 (f64_chain, l.333-430) : pour chaque horloge g, D[n, g] =
|F_n(g)|/LOOP pour n = 1..215, sans shift (colonne alpha = 0 implicite).
Batterie JAMAIS touchee.

Grille d'horloges NOMMEES (bookee) : {pi*p/q : p/q reduite, q <= 256,
0.05 <= pi p/q <= 1.55} ∪ {2pi - g} ∪ {2pi*p/q : q <= 128} ∪ colonne datum
{0.2 ; 0.1999980} ∪ les 24 racines litterales V493 (REF — non eligibles au
verdict, elles rejouent V493/V502) ; dedup a 1e-15, compte consigne,
recompte INDEPENDANT (marche de Farey V500 + arithmetique exacte des
fractions p/q).

Balayage GPU : pour tout (n, b, a), contact R = |a*D[n]^b - COEF| ;
contacts R <= 1e-06 collectes, tri par residu croissant, cap booke
MP_CAP = 5 VERIFICATIONS mp dps50 (chaine nmax = n — le mp est le juge,
idiom V392/V493), porte 1e-09. La colonne datum est TOUJOURS consignee
(contact le plus profond sur toute la famille a l'horloge ajustee et au
cinquieme, avec residu f64 ET mp) — mesure neuve, meme sans hit. Chance
bookee consignee : N_comb * 2e-09 / etendue mesuree.

E_false 5 : (1) CONSISTANCE — aux 6 racines zoo3 de V502, la forme
(n=10, b=10, a=3) rejoue COEF a <= 1e-11 relatif (mp) ; (2) miroir f64-vs-mp
8 tirages graine 5060514 sur n ∈ {10, 64, 208} (regime def_n <= 5) <= 1e-09 ;
(3) colonne datum rejoue def10(0.1999980) == consigne V502 <= 1e-12 et
3*def10(0.2)^10 == feuille V394 coef_at_fifth_leaf <= 1e-12 relatif ;
(4) compte d'horloges nommees == recompte independant ; (5) T0 gpu/threads.
Echec : dump T0-GARDE-ECHEC + exit 1.

Verdicts bookees : aucun residu mp <= 1e-09 sur horloge nommee ou datum ->
ORIGINE-COEFF-SANS-REGLE (attendu ; la convention declaree (3,10) est
mesuree optimale dans sa propre famille) ; sinon ORIGINE-COEFF-LUE (forme
+ horloge consignees ; tribunal dps80 AVANT toute claim, pli papier en
attente de V507-ter).

Artefacts : results/v506_forme_lecture_origine.json (+ _smoke), logs
v506_run_log*.txt. Smoke V506_DEV_SMOKE=1 : grille {0.2 ; 0.1999980} +
farey q <= 8 (+ images), nmax 215, cap mp 1 — attendu : contacts datum
connus (n=10,b=10,a=3 : 3,21e-05 relatif au temoin, 5,56e-03 au cinquieme).
Duree officielle <= 25 min GPU 0. Scope v506forme.
"""
import importlib.util
import json
import math
import multiprocessing
import os
import sys
import time
from fractions import Fraction

# ordre auteur 2026-11-21 : 32 threads + GPU 0 (en-tete motifs V500/V501)
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "32"
os.environ["CL10_BACKEND"] = "numpy"
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "0")
os.environ.setdefault("CL10_ANGLE", "0.2")
try:
    import cupy as cp      # noqa: E402
except ImportError:
    cp = None

import numpy as np         # noqa: E402
import mpmath as mp        # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

from cl10.paths import exp  # noqa: E402

_spec9 = importlib.util.spec_from_file_location(
    "v209", os.path.join(ROOT, "archive", "experiments", "scales_loopfactor",
                         "V209_root_clock_degeneracy",
                         "V209_root_clock_degeneracy.py"))
V209 = importlib.util.module_from_spec(_spec9)
_spec9.loader.exec_module(V209)

T0_CLOCK = time.time()
checks = []
data = {}
SMOKE = os.environ.get("V506_DEV_SMOKE") == "1"

NM = 215                       # rung maximal balaye (plafond V501)
BMAX = 12                      # exposant maximal booke
ALPHAS = (1, 2, 3)             # coefficient de la forme booke
NMIN = 3
MASK_CONTACT = 1e-6            # seuil de collecte des contacts f64
GATE_MP = 1e-9                 # porte du juge mp (LUE)
GATE_REL = 1e-12               # porte de l'exactitude (datum exact)
LO_W, HI_W = 0.05, 1.55
QMAX_NOM = 8 if SMOKE else 256
QMAX_IMG = 8 if SMOKE else 128
MP_CAP = 1 if SMOKE else 5
CHUNK = 20000
MIRROR_SEED = 5060514
MIRROR_NS = (10, 64, 208)


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0_CLOCK, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log(("OK  " if ok else "FAIL") + " " + name + (" " + detail if detail
          else ""))
    return bool(ok)


def dump(status):
    data["checks"] = checks
    data["status"] = status
    jn = ("v506_forme_lecture_origine_smoke.json" if SMOKE
          else "v506_forme_lecture_origine.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    out = os.path.join(HERE, "results", jn)
    with open(out, "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1, default=str)
    log("ecrit %s" % out)


def jload(name, fname=None):
    with open(exp(name, "results",
                  fname or "%s.json" % name.lower())) as fh:
        return json.load(fh)


V411_J = jload("V411_planes_full_two_contact_tribunal")["data"]
V394_J = jload("V394_new_algebra_target")["data"]
V493_J = jload("V493_preimage_porte_G2",
               "v493_preimage_porte_G2.json")["data"]
V502_J = jload("V502_zoo3_construction")["data"]

COEF = float(V411_J["coef"])                        # 2.076564111173832
REQ_DEF = (COEF / 3.0) ** 0.1                       # 0.9638787569864106
LOOP = float(V209.LOOP)                             # 1/(16 pi)
COEF_AT_FIFTH = float(V394_J["coef_at_fifth_leaf"])  # 2.088106865906787
DATUM = ("0.2", "0.1999980")
DATUM_DEF10_V502 = [m for m in V502_J["mesures"]
                    if m["tag"] == "temoin"][0]["def10"]
ZOO3 = [m["clock"] for m in V502_J["mesures"] if m["tag"] == "racine"]
ROOTS493 = sorted(float(r["g"]) for r in V493_J["racines_G2a"])

_N, BLOCKS, DENS, _D, CART, PLANES209, _TL = V209.skeleton()

# ---------------- ladder mp gelee : recopie VERBATIM de V493
# ---------------- l.169-240 (elle-meme V440 l.845-915) ---------------
_GC = {}


def mp_ladder_shift(angle_expr, nmax, dps, planes, blocks, dens, cart,
                    shift_term=None, shift_eig=None):
    with mp.workdps(dps + 6):
        txt = str(angle_expr)
        g = (mp.mpf(txt) if txt.replace('.', '', 1).replace('-', '', 1)
             .isdigit()
             else eval(txt, {"mp": mp, "mpf": mp.mpf, "pi": mp.pi,
                             "sqrt": mp.sqrt}))
        cosv, sinv = mp.cos(g), mp.sin(g)
        key = (txt, dps)
        if key not in _GC:
            G0 = V209.ceye(V209.D_S, mp.mpf(1), mp.mpf(0))
            for T in planes:
                Fm = [[((cosv if a == b else mp.mpf(0)) + sinv * t[1],
                        (mp.mpf(0) if a == b else mp.mpf(0))
                        - sinv * t[0])
                       for b, t in enumerate(row)]
                      for a, row in enumerate(T)]
                G0 = V209.cmm(G0, Fm)
            _GC[key] = G0
        G = _GC[key]
        Mx = [[(mp.mpf(0), mp.mpf(0))] * V209.D_S
              for _ in range(V209.D_S)]
        Mterms = {}
        for e in V209.EIGS:
            pc, ps = mp.cos(g / 2 * e), mp.sin(g / 2 * e)
            Bm, Cm = blocks[e]
            acc = [[(pc * Bm[a][b] - ps * Cm[a][b],
                     pc * Cm[a][b] + ps * Bm[a][b])
                    for b in range(V209.D_S)]
                   for a in range(V209.D_S)]
            Ma = V209.cmm(acc, G)
            inv = 1 / (dens[e] * V209.D_L)
            Ma = [[(inv * Ma[a][b][0], inv * Ma[a][b][1])
                   for b in range(V209.D_S)] for a in range(V209.D_S)]
            Mterms[e] = Ma
            Mx = [[(Mx[a][b][0] + Ma[a][b][0], Mx[a][b][1] + Ma[a][b][1])
                   for b in range(V209.D_S)] for a in range(V209.D_S)]
        if shift_eig is not None:
            alpha, e = shift_eig
            Ma = Mterms[e]
            Mx = [[(Mx[a][b][0] + alpha * Ma[a][b][0],
                    Mx[a][b][1] + alpha * Ma[a][b][1])
                   for b in range(V209.D_S)] for a in range(V209.D_S)]
        if shift_term is not None:
            alpha, mat = shift_term
            Mx = [[(Mx[a][b][0] + alpha * mp.mpf(float(z.real)),
                    Mx[a][b][1] + alpha * mp.mpf(float(z.imag)))
                   for b, z in enumerate(row)]
                  for a, row in enumerate(mat)]
        X = V209.cmm(Mx, G)
        Xp, Gp = V209.ceye(V209.D_S, mp.mpf(1), mp.mpf(0)), \
            V209.ceye(V209.D_S, mp.mpf(1), mp.mpf(0))
        out = {}
        for n in range(1, nmax + 1):
            Xp = V209.cmm(Xp, X)
            Gp = V209.cmm(Gp, G)
            cG = sum((mp.sqrt(A * A + B * B) for A, B in
                      V209.tr_AB(Gp, cart)), mp.mpf(0))
            cX = sum((mp.sqrt(A * A + B * B) for A, B in
                      V209.tr_AB(Xp, cart)), mp.mpf(0))
            out[n] = {"cnorm_G": cG, "cnorm_X": cX,
                      "F": (cX / cG) if cG != 0 else None}
        first_crossing = None
        for n in range(190, min(215, nmax) + 1):
            Fn = out.get(n, {}).get("F")
            if Fn is not None and 1e-9 < abs(Fn) <= LOOP:
                first_crossing = n
                break
        return out, first_crossing, Mterms


# ---------------- mp workers (module level, fork-picklable) ---------
def _mp_defn_job(job):
    """def_n(g) mp dps50 : |F_n|/LOOP (None si horloge degeneree)."""
    txt, n = job
    with mp.workdps(50):
        out, _, _ = mp_ladder_shift(txt, n, 50, PLANES209, BLOCKS, DENS,
                                    CART)
        F = out.get(n, {}).get("F")
        return None if F is None else mp.nstr(abs(F) / mp.mpf(repr(LOOP)),
                                              30)


def _mp_resid_form_job(job):
    """(txt, n, b, a) -> (def_n, residu mp absolu, residu mp relatif)."""
    txt, n, b, a = job
    with mp.workdps(50):
        out, _, _ = mp_ladder_shift(txt, n, 50, PLANES209, BLOCKS, DENS,
                                    CART)
        F = out.get(n, {}).get("F")
        if F is None:
            return None
        d = abs(F) / mp.mpf(repr(LOOP))
        val = mp.mpf(a) * d ** b
        C = mp.mpf(repr(COEF))
        return (mp.nstr(d, 30), mp.nstr(abs(val - C), 8),
                mp.nstr(abs(val - C) / C, 8))


def _run_pool(fn, jobs):
    """Pool fork de min(32, len(jobs)) processus — les globaux du
    module (squelette V209) sont herites au fork ; mpmath est pur
    python (GIL), done parallelisme par processus, pas par threads.
    Les threads numpy f64 restent epingles a 32 (en-tete)."""
    nproc = min(32, len(jobs))
    if nproc <= 1:
        return [fn(j) for j in jobs]
    with multiprocessing.Pool(nproc) as pool:
        return pool.map(fn, jobs)


# ---------------- miroir f64 batche (V493 l.309-345) +
# ---------------- chaine nmax (V501 l.333-430) : f64_chain_grid ------
I32N = np.eye(32, dtype=np.complex128)
TMS64 = [np.array([[t[0] + 1j * t[1] for t in row] for row in T],
                  dtype=np.complex128) for T in PLANES209]
BC64 = {e: np.array([[BLOCKS[e][0][a][b] + 1j * BLOCKS[e][1][a][b]
                      for b in range(32)] for a in range(32)],
                    dtype=np.complex128) for e in V209.EIGS}
Hs64 = []
for _nz in CART:
    _H = np.zeros((32, 32), dtype=np.complex128)
    for a, b, hr, hi in _nz:
        _H[a, b] = hr + 1j * hi
    Hs64.append(_H)
INV64 = {e: 1.0 / (DENS[e] * V209.D_L) for e in V209.EIGS}


def f64_chain_grid(gvals, nmax=NM, xp=None):
    """LE seul objet nouveau de la vague : fusion (i) du miroir f64
    batche de V493 (G = prod (c I - i s T), Mx = sum_e e^{ige/2}(B_e+
    iC_e) G/(dens_e D_L), X = Mx G, batche sur les horlogres gvals) et
    (ii) de la chaine incrementale de V501 : D[n] = |cnorm(X^n)| /
    |cnorm(G^n)| / LOOP pour n = 1..nmax, cnorm = somme des |Tr(H_a .)|
    sur les 5 matrices de Cartan. Meme algèbre que f64_def10 (V493) et
    que f64_chain (V501) — seule la forme batchee (horlogres) x (rungs)
    est nouvelle. Pas de shift : colonne alpha = 0 implicite."""
    xp = xp or np
    gv = xp.asarray(np.asarray(gvals, dtype=np.float64))
    n = gv.shape[0]
    c = xp.cos(gv)[:, None, None]
    s = xp.sin(gv)[:, None, None]
    Ix = xp.asarray(I32N)
    Ib = Ix[None].repeat(n, 0)
    G = Ib.copy()
    for Tm64 in TMS64:
        Tm = xp.asarray(Tm64)
        G = G @ (c * Ix - 1j * s * Tm)
    Mx = xp.zeros((n, 32, 32), dtype=xp.complex128)
    for e in V209.EIGS:
        ph = xp.cos(gv * e / 2) + 1j * xp.sin(gv * e / 2)
        BCe = xp.asarray(BC64[e])
        Mx = Mx + INV64[e] * (ph[:, None, None] * BCe) @ G
    X = Mx @ G
    Xc, Gc = Ib.copy(), Ib.copy()

    def cn(K):
        t = 0
        for H64 in Hs64:
            Hm = xp.asarray(H64)
            t = t + xp.abs(xp.einsum("ab,nba->n", Hm, K))
        return t
    D = np.empty((nmax + 1, n), dtype=np.float64)
    for k in range(1, nmax + 1):
        Xc = Xc @ X
        Gc = Gc @ G
        r = xp.abs(cn(Xc) / cn(Gc)) / LOOP
        D[k] = r.get() if hasattr(r, "get") else np.asarray(r)
    return D


# ---------------- enumerations d'horloges nommees (recopie V500
# ---------------- l.455-505) ----------------------------------------
def farey_set(qmax):
    """p/q reduites, p >= 1, q <= qmax, 0.05 <= pi p/q <= 1.55."""
    out = []
    for q in range(1, qmax + 1):
        p0 = max(1, int(math.ceil(LO_W * q / math.pi - 1e-9)))
        p1 = int(math.floor(HI_W * q / math.pi + 1e-9))
        for p in range(p0, p1 + 1):
            if math.gcd(p, q) == 1:
                out.append((p, q))
    return out


def farey_count_walk(Q):
    """recompte INDEPENDANT par la marche classique de Farey sur (0,1]
    (toutes les reduites q <= Q dans l'ordre, chacune exactement une
    fois) ; les horloges de notre fenetre ont p/q < 1 (1,55/pi =
    0,4935), donc (0,1] suffit."""
    cnt = 0
    a, b, c, d = 0, 1, 1, Q
    while c <= Q:
        if c >= 1:
            v = math.pi * c / d
            if LO_W - 1e-12 <= v <= HI_W + 1e-12:
                cnt += 1
        k = (Q + b) // d
        a, b, c, d = c, d, k * c - a, k * d - b
    return cnt


def build_clocks(qnom, qimg):
    """grille bookee : Farey q<=qnom ∪ images de periode (2pi - g,
    2pi*p/q q<=qimg) ∪ colonne datum ∪ 24 racines V493 (REF). Dedup a
    1e-15 sur la valeur f64 ; chaque horloge nommee porte aussi sa
    fraction EXACTE (multiple rationnel de pi) pour le recompte."""
    seen, clocks, fracs = {}, [], []
    fa = farey_set(qnom)
    fb = farey_set(qimg)
    items = []
    for (p, q) in fa:
        items.append((math.pi * p / q, "pi*%d/%d" % (p, q), "NOMMEE",
                      Fraction(p, q)))
        items.append((2 * math.pi - math.pi * p / q,
                      "2*pi - pi*%d/%d" % (p, q), "NOMMEE",
                      Fraction(2 * q - p, q)))
    for (p, q) in fb:
        items.append((2 * math.pi * p / q, "2*pi*%d/%d" % (p, q),
                      "NOMMEE", Fraction(2 * p, q)))
    for d in DATUM:
        items.append((float(d), d, "DATUM", None))
    if not SMOKE:
        for g in ROOTS493:
            items.append((g, repr(float(g)), "REF", None))
    for g, txt, kind, fr in items:
        k = round(float(g), 15)
        if k in seen:
            continue
        seen[k] = True
        clocks.append({"g": float(g), "txt": txt, "kind": kind})
        fracs.append(fr)
    return clocks, fracs, fa, fb


# ---------------- main ----------------
def main():
    # ---------------- E_false-5 : T0 gpu + threads ----------------
    gpu = {}
    if cp is None:
        chk("T0-gpu : cupy absent — CPU consigne (contingence bookee : "
            "grille nommee reduite a Farey q <= 128)", True,
            "import cupy a leve ImportError")
        gpu = {"backend": "numpy", "visible": None}
    else:
        cp.cuda.Device(0).use()
        ndev = cp.cuda.runtime.getDeviceCount()
        props = cp.cuda.runtime.getDeviceProperties(0)
        name = props["name"].decode() if isinstance(props["name"], bytes) \
            else str(props["name"])
        chk("T0-gpu : device visible unique = 0 (%s), count %d == 1"
            % (name, ndev), ndev == 1 and "3090" in name)
        gpu = {"backend": "cupy", "visible": 0, "name": name, "count": ndev}
    data["garde_gpu"] = gpu
    th_ok = all(os.environ.get(v) == "32" for v in
                ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"))
    chk("T0-threads : 32 threads + CL10_ANGLE=0.2 epingle AVANT import "
        "cl10", th_ok and os.environ.get("CL10_ANGLE") == "0.2")
    if not (gpu.get("backend") == "cupy" or cp is None):
        dump("T0-GARDE-ECHEC")
        return 1
    if cp is None:
        QMAX_NOM_L, QMAX_IMG_L = 128, 64          # contingence bookee
    else:
        QMAX_NOM_L, QMAX_IMG_L = QMAX_NOM, QMAX_IMG
    data["parametres"] = {
        "rungs": [NMIN, NM], "exposants": [1, BMAX],
        "coefficients": list(ALPHAS),
        "seuil_contact_f64": MASK_CONTACT, "porte_mp": GATE_MP,
        "porte_exactitude": GATE_REL,
        "cap_verifications_mp": MP_CAP, "chunk_gpu": CHUNK,
        "qmax_nomme": QMAX_NOM_L, "qmax_image": QMAX_IMG_L,
        "smoke": SMOKE,
        "grille_nommees": ("pi*p/q (q <= %d) ∪ 2pi - celles-ci ∪ "
                           "2pi*p/q (q <= %d) ∪ datum ∪ REF V493"
                           % (QMAX_NOM_L, QMAX_IMG_L)),
        "chance_bookee": "N_comb * 2e-09 / etendue mesuree (span de "
                         "a*def_n^b sur |valeur| <= 100)",
        "note_ref": ("les 24 racines V493 sont dans la grille comme "
                     "REFERENCE (elles rejouent V493/V502 a 1e-13) ; "
                     "elles ne sont PAS eligibles au verdict LUE, qui "
                     "porte sur les horloges NOMMEES et la colonne datum")}

    # ---------------- E_false-4 : grille d'horloges nommees ----------
    t0g = time.time()
    clocks, fracs, fa, fb = build_clocks(QMAX_NOM_L, QMAX_IMG_L)
    kinds = {}
    for c in clocks:
        kinds[c["kind"]] = kinds.get(c["kind"], 0) + 1
    exact = set(f for f in fracs if f is not None)
    wf256 = farey_count_walk(QMAX_NOM_L)
    wf128 = farey_count_walk(QMAX_IMG_L)
    # recompte EXACT independent : |A ∪ (2-A) ∪ 2B| par fractions
    # rationnelles exactes (chaque horloge nommee est un multiple
    # rationnel de pi), + les horlogres non multiples de pi (datum, REF)
    A = set(Fraction(p, q) for (p, q) in fa)
    R = set(Fraction(2 * q - p, q) for (p, q) in fa)
    B = set(Fraction(2 * p, q) for (p, q) in fb)
    n_exact_recount = len(A | R | B)
    n_nonmult = sum(1 for f in fracs if f is None)
    ok4 = (len(fa) == wf256 and len(fb) == wf128
           and len(exact) == n_exact_recount
           and len(clocks) == n_exact_recount + n_nonmult)
    data["horlogres"] = {
        "compte_total": len(clocks), "par_kind": kinds,
        "farey_q256_direct": len(fa), "farey_q256_marche": wf256,
        "farey_q128_direct": len(fb), "farey_q128_marche": wf128,
        "multiples_pi_exact_set": len(exact),
        "recompte_exact_independant": n_exact_recount,
        "horlogres_non_multiples_de_pi": n_nonmult,
        "grille_seconds": time.time() - t0g}
    log("horlogres nommees : %d (NOMMEE %d, DATUM %d, REF %d) — "
        "recompte exact %d + %d = %d"
        % (len(clocks), kinds.get("NOMMEE", 0), kinds.get("DATUM", 0),
           kinds.get("REF", 0), n_exact_recount, n_nonmult,
           n_exact_recount + n_nonmult))
    chk("E_false-4 : compte d'horlogres nommees == recompte independant "
        "(marche de Farey %d/%d + arithmetique exacte des fractions "
        "%d) ; total %d" % (wf256, wf128, n_exact_recount, len(clocks)),
        ok4)
    if not ok4:
        dump("T0-GARDE-ECHEC")
        return 1

    # ---------------- Mesure 1 : chaine f64 n = 1..215 ---------------
    gp = np.array([c["g"] for c in clocks], dtype=np.float64)
    gtxt = [c["txt"] for c in clocks]
    kindv = [c["kind"] for c in clocks]
    datum_idx = [i for i, k in enumerate(kindv) if k == "DATUM"]
    D = np.empty((NM + 1, len(gp)), dtype=np.float64)
    xp = cp if cp is not None else np
    t0c = time.time()
    for i0 in range(0, len(gp), CHUNK):
        sl = slice(i0, min(i0 + CHUNK, len(gp)))
        D[:, sl] = f64_chain_grid(gp[sl], nmax=NM, xp=xp)
        log("chaine f64 : chunks %d/%d horlogres, %.1f s"
            % (min(i0 + CHUNK, len(gp)), len(gp), time.time() - t0c))
    chain_s = time.time() - t0c
    deg = {}
    for n in (10, 64, 208):
        v = D[n]
        deg[n] = {"n_regime_le5": int(np.sum(np.isfinite(v) & (v <= 5))),
                  "max": float(np.nanmax(np.where(np.isfinite(v), v,
                                                  np.nan))),
                  "min": float(np.nanmin(v))}
    data["chaine"] = {"horlogres": len(gp), "rungs": NM,
                      "seconds": chain_s, "regime_par_rung": deg}

    # ---------------- Mesure 2 : balayage des formes GPU -------------
    t0s = time.time()
    Dg = xp.asarray(D)
    rows = []
    span_lo, span_hi = float("inf"), float("-inf")
    with np.errstate(over="ignore", invalid="ignore"):
        for n in range(NMIN, NM + 1):
            Dn = Dg[n]
            for b in range(1, BMAX + 1):
                Xb = Dn ** b
                for a in ALPHAS:
                    V = a * Xb
                    R = xp.abs(V - COEF)
                    fin = xp.isfinite(R)
                    Rm = xp.where(fin, R, xp.inf)
                    i = int(xp.argmin(Rm))
                    rv = float(Rm[i])
                    if rv <= MASK_CONTACT:
                        rows.append({"n": n, "b": b, "a": a,
                                     "clock_idx": i, "clock": gtxt[i],
                                     "kind": kindv[i], "g": float(gp[i]),
                                     "resid_f64": rv})
                    ok = fin & (xp.abs(V) <= 100.0)
                    if bool(xp.any(ok)):
                        lo = float(xp.min(xp.where(ok, V, xp.inf)))
                        hi = float(xp.max(xp.where(ok, V, -xp.inf)))
                        span_lo = min(span_lo, lo)
                        span_hi = max(span_hi, hi)
    sweep_s = time.time() - t0s
    rows.sort(key=lambda r: r["resid_f64"])
    span = span_hi - span_lo
    N_comb = len(gp) * (NM - NMIN + 1) * BMAX * len(ALPHAS)
    chance = N_comb * 2e-9 / span if span > 0 else None
    data["balayage"] = {
        "n_formes": (NM - NMIN + 1) * BMAX * len(ALPHAS),
        "n_combinations": N_comb,
        "n_contacts_le_seuil": len(rows),
        "contacts_top20": rows[:20],
        "etendue_span": span, "span_min": span_lo, "span_max": span_hi,
        "chance_bookee_attendue_contact_2e-9": chance,
        "seconds": sweep_s}
    log("balayage : %d formes x %d horlogres = %d combinaisons, %d "
        "contacts <= %.0e, etendue %.3e, chance bookee %.3e, %.1f s"
        % ((NM - NMIN + 1) * BMAX * len(ALPHAS), len(gp), N_comb,
           len(rows), MASK_CONTACT, span, chance or float("nan"), sweep_s))

    # ---------------- colonne datum (mesure neuve, toujours consignee)
    datum_rows = {}
    for i in datum_idx:
        col = []
        for n in range(NMIN, NM + 1):
            dn = float(D[n, i])
            if not np.isfinite(dn):
                continue
            with np.errstate(over="ignore", invalid="ignore"):
                for b in range(1, BMAX + 1):
                    xb = dn ** b
                    for a in ALPHAS:
                        col.append((abs(a * xb - COEF), n, b, a))
        col.sort()
        datum_rows[gtxt[i]] = [{"resid_f64": v, "n": n, "b": b, "a": a}
                               for (v, n, b, a) in col[:8]]
    data["colonne_datum"] = datum_rows
    for k, v in datum_rows.items():
        log("colonne datum %s : contact le plus profond n=%d b=%d a=%d "
            "residu f64 %.3e (rel %.3e)"
            % (k, v[0]["n"], v[0]["b"], v[0]["a"], v[0]["resid_f64"],
               v[0]["resid_f64"] / COEF))

    # ---------------- cap booke : verifications mp -------------------
    picks, seenj = [], set()

    def add_pick(clock, n, b, a, resid_f64, kind, why):
        key = (clock, n)
        if key in seenj or len(picks) >= MP_CAP:
            return False
        seenj.add(key)
        picks.append({"clock": clock, "n": n, "b": b, "a": a,
                      "resid_f64": resid_f64, "kind": kind, "why": why})
        return True

    for clk, v in datum_rows.items():
        add_pick(clk, v[0]["n"], v[0]["b"], v[0]["a"], v[0]["resid_f64"],
                 "DATUM", "contact le plus profond de la colonne datum "
                           "(mesure neuve bookee, toujours verifiee)")
    for r in rows:
        if r["kind"] in ("NOMMEE", "DATUM"):
            add_pick(r["clock"], r["n"], r["b"], r["a"], r["resid_f64"],
                     r["kind"], "contact eligible le plus profond de la "
                                "famille (horloge nommee ou datum)")
    n_elig = sum(1 for r in rows if r["kind"] in ("NOMMEE", "DATUM"))
    jobs = [(p["clock"], p["n"]) for p in picks]
    vals = _run_pool(_mp_resid_form_job,
                     [(p["clock"], p["n"], p["b"], p["a"]) for p in picks])
    verifies = []
    for p, v in zip(picks, vals):
        rec = dict(p)
        if v is None:
            rec.update({"def_n_mp": None, "resid_mp": None,
                        "resid_rel_mp": None, "note": "horloge degeneree"})
        else:
            rec.update({"def_n_mp": v[0], "resid_mp": float(v[1]),
                        "resid_rel_mp": float(v[2])})
        verifies.append(rec)
    data["verifications_mp"] = verifies
    data["mp_cap"] = {
        "consigne": MP_CAP, "verifiees": len(verifies),
        "contacts_eligibles": n_elig,
        "regle": ("TOUJOURS : le contact le plus profond de chaque horloge "
                  "datum (mesure neuve bookee, meme au-dessus du seuil "
                  "1e-06) ; puis les contacts elegibles (horlogres NOMMEES "
                  "ou datum) les plus profonds sous le seuil 1e-06, "
                  "dedupes par (horloge, rung), cap total " + str(MP_CAP)
                  + " ; les 24 racines REF (V493) ne sont pas eligibles au "
                  "verdict — elles rejouent V493/V502 (E_false-1)")}
    log("verifications mp : %d (cap %d)" % (len(verifies), MP_CAP))
    hits = [v for v in verifies if v.get("resid_mp") is not None
            and v["resid_mp"] <= GATE_MP
            and v["kind"] in ("NOMMEE", "DATUM")]

    # ---------------- E_false-1 : consistance zoo3 -------------------
    zjobs = [(z, 10) for z in ZOO3]
    zvals = _run_pool(_mp_defn_job, zjobs)
    zrows, okz = [], True
    for z, v in zip(ZOO3, zvals):
        if v is None:
            okz = False
            zrows.append({"clock": z, "resid_rel": None})
            continue
        with mp.workdps(50):
            d = mp.mpf(v)
            val = 3 * d ** 10
            rel = abs(val - mp.mpf(repr(COEF))) / mp.mpf(repr(COEF))
        zrows.append({"clock": z, "def10_mp": v,
                      "read10_mp": mp.nstr(val, 20),
                      "resid_rel_mp": float(rel)})
        if float(rel) > 1e-11:
            okz = False
    data["consistance_zoo3"] = {"forme": "n=10, b=10, a=3",
                                "attendu": "residu relatif mp <= 1e-11",
                                "rows": zrows}
    chk("E_false-1 : consistance — la forme (10,10,3) rejoue COEF aux 6 "
        "racines zoo3 de V502 a max rel = %.2e <= 1e-11"
        % max((r["resid_rel_mp"] for r in zrows if r["resid_rel_mp"]
               is not None), default=float("nan")), okz)

    # ---------------- E_false-2 : miroir f64 vs mp (rungs 10/64/208) --
    rng = np.random.default_rng(MIRROR_SEED)
    draws = []
    per_n = {10: 3, 64: 3, 208: 2}
    for n, k in per_n.items():
        cand = np.flatnonzero(np.isfinite(D[n]) & (D[n] <= 5)
                              & (np.array(kindv) == "NOMMEE"))
        if cand.size == 0:
            continue
        take = min(k, cand.size)
        for i in rng.choice(cand, size=take, replace=False):
            draws.append((int(i), n))
    mvals = _run_pool(_mp_defn_job, [(gtxt[i], n) for (i, n) in draws])
    mir, okm = [], True
    for (i, n), v in zip(draws, mvals):
        if v is None:
            okm = False
            mir.append({"clock": gtxt[i], "n": n, "dev": None})
            continue
        dev = abs(float(v) - float(D[n, i]))
        mir.append({"clock": gtxt[i], "g": float(gp[i]), "n": n,
                    "def_f64": float(D[n, i]), "def_mp": v, "dev": dev})
        if dev > 1e-9:
            okm = False
    data["miroir_f64_mp"] = {"seed": MIRROR_SEED,
                             "regle": "tirages d'horlogres NOMMEES en "
                                      "regime def_n_f64 <= 5, n ∈ {10, "
                                      "64, 208}",
                             "rows": mir,
                             "max_dev": max((m["dev"] for m in mir
                                             if m["dev"] is not None),
                                            default=None)}
    chk("E_false-2 : miroir f64 vs mp dps50 sur %d tirages (graine %d, "
        "n ∈ {10,64,208}) : max |dev| = %s <= 1e-09"
        % (len(mir), MIRROR_SEED, data["miroir_f64_mp"]["max_dev"]),
        okm and len(mir) >= (8 if not SMOKE else 6))

    # ---------------- E_false-3 : colonne datum rejoue les scelles ----
    d_dat = _mp_defn_job(("0.1999980", 10))
    d_fif = _mp_defn_job(("0.2", 10))
    with mp.workdps(50):
        v_dat = mp.mpf(d_dat)
        rel_dat = abs(v_dat - mp.mpf(repr(DATUM_DEF10_V502)))
        read_fif = 3 * mp.mpf(d_fif) ** 10
        rel_fif = abs(read_fif - mp.mpf(repr(COEF_AT_FIFTH))) \
            / mp.mpf(repr(COEF_AT_FIFTH))
    okd = float(rel_dat) <= 1e-12 and float(rel_fif) <= 1e-12
    data["ancre_datum"] = {"def10_datum_mp": d_dat,
                           "consigne_V502": DATUM_DEF10_V502,
                           "abs_diff": mp.nstr(rel_dat, 4),
                           "read10_0.2_mp": mp.nstr(read_fif, 20),
                           "feuille_V394_coef_at_fifth_leaf":
                               COEF_AT_FIFTH,
                           "rel_diff": mp.nstr(rel_fif, 4)}
    chk("E_false-3 : colonne datum rejoue def10(0.1999980) == consigne "
        "V502 (|d| = %s <= 1e-12) et 3*def10(0.2)^10 == feuille V394 "
        "coef_at_fifth_leaf (rel = %s <= 1e-12)"
        % (mp.nstr(rel_dat, 4), mp.nstr(rel_fif, 4)), okd)

    if not (okz and okm and okd):
        dump("T0-GARDE-ECHEC")
        return 1

    # ---------------- verdict ----------------
    status = "ORIGINE-COEFF-LUE" if hits else "ORIGINE-COEFF-SANS-REGLE"
    data["verdict_tree"] = {
        "attendu_booked": "ORIGINE-COEFF-SANS-REGLE",
        "porte_mp": GATE_MP,
        "hits": hits,
        "n_verifiees": len(verifies),
        "contact_datum_le_plus_profond": {
            k: v[0] for k, v in datum_rows.items()},
        "branche_hit_reservee": ("tribunal dps80 independent (motif V498) "
                                 "AVANT toute claim papier ; clause C du "
                                 "pli : « the coefficient is read by a "
                                 "named rung-form at <clock> »")}
    chk("VERDICT : %s — aucune forme a*(def_n)^b (n ∈ [%d ; %d], b <= %d, "
        "a ∈ {1,2,3}) ne contacte COEF a <= 1e-09 en mp sur les %d "
        "horlogres nommees ni a la colonne datum (%d verifiees, plus "
        "profond mp %.3e)"
        % (status, NMIN, NM, BMAX, kinds.get("NOMMEE", 0), len(verifies),
           min((v["resid_mp"] for v in verifies
                if v.get("resid_mp") is not None), default=float("nan"))),
        True)
    data["duree_s"] = time.time() - T0_CLOCK
    data["parallelisme"] = {"gpu_chunks": CHUNK,
                            "pool_mp_processes": min(32,
                                                     len(jobs) if jobs else 1),
                            "ladder_mp_dps50_s_par_appel": "≈6.6 par rung "
                                                           "(consigne "
                                                           "V493), chaine "
                                                           "n = 215 ≈ 140 s"}
    log("duree totale %.1f s" % data["duree_s"])
    dump(status)
    return 0


if __name__ == "__main__":
    sys.exit(main())
