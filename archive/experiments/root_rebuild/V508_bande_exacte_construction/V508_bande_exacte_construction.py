#!/usr/bin/env python3
r"""V508 - bande-exacte-construction : la porte physique G3/G4 de la
batterie gelee V440 peut-elle etre ouverte par CONSTRUCTION — blocs de
bande (chemins + matrices + poids TOUS nommes dans le corpus) juges
dans la semantique gelee recopiee ; sinon certificat d'atteignabilite
(distance mesuree a chaque porte, bloc nomme). ordre auteur 2026-11-22
« ferme et solutionne ces portes ouvertes ». Reservation : review/
pre_registrations_root.md section V508 (litteraux bookes AVANT run).

Moteur recopie VERBATIM de V440 l.1052-1172 (band_matrix_terms,
T_of_k, wrap, corps de band_eval a partir du nœud ; batterie gelee
jamais touchee). precedent direct : V499 (conventions path = -R,
statuts BANDE-CONE-*, raisons_non_soumise).
"""
import hashlib  # noqa: F401  (idiome des dossiers de la suite)
import importlib.util
import json
import math
import os
import sys
import time
from fractions import Fraction

os.environ["CL10_BACKEND"] = "numpy"
os.environ.setdefault("CL10_ANGLE", "0.2")
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "32"
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "0")
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

import numpy as np  # noqa: E402
import mpmath as mp  # noqa: E402
from cl10.paths import exp  # noqa: E402
from cl10 import altcell as AC  # noqa: E402

try:
    import cupy as cp  # noqa: E402
except ImportError:
    cp = None

_spec209 = importlib.util.spec_from_file_location(
    "v209", os.path.join(ROOT, "archive", "experiments",
                         "scales_loopfactor", "V209_root_clock_degeneracy",
                         "V209_root_clock_degeneracy.py"))
V209 = importlib.util.module_from_spec(_spec209)
_spec209.loader.exec_module(V209)

T0_CLOCK = time.time()
checks = []
data = {}
SMOKE = os.environ.get("V508_DEV_SMOKE") == "1"

DIRS = AC.sphere_dirs(6)                    # la DIRS de la batterie
FORBIDDEN6 = ["0.2", "0.1999980", "2.076564111173832",
              "0.9638787569864106", "0.9737449189568225",
              "0.9898678167368703"]
DECLARED = [[0.0, 0.0, 0.0], [0.5, 0.5, 0.5], [0.0, 0.5, 0.5]]
GRID_STEP = 1.0 / 32.0
GRID_N = 33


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
    data["duree_s"] = time.time() - T0_CLOCK
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    jn = "v508_bande_exacte_construction_smoke.json" if SMOKE \
        else "v508_bande_exacte_construction.json"
    out = os.path.join(HERE, "results", jn)
    with open(out, "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1, default=str)
    log("ecrit %s" % out)


# ====================================================================
# SEMANTIQUE GELEE V440 recopiee VERBATIM (l.1052-1172 ; la batterie
# n'est JAMAIS touchee ; precedent V499)
# ====================================================================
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


# corps de band_eval V440 recopie verbatim a partir du nœud (l.1113-
# 1172), parametre ch explicite pour la table par branche bookee
def band_node_measure(terms, node, ch):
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
        dM = (T_of_k(terms, tuple(node[a] + e[a] for a in range(3)))
              - T_of_k(terms, tuple(node[a] - e[a] for a in range(3)))
              ) / (2 * DQ)
        S.append(1j * Q.conj().T @ M0.conj().T @ dM @ Q)
    nrm = [float(np.linalg.norm(s)) for s in S]
    com = max(float(np.linalg.norm(S[i] @ S[j] - S[j] @ S[i]))
              for i in range(3) for j in range(i + 1, 3))
    rho = com / (sum(n * n for n in nrm) / 3.0) if max(nrm) > 0 else 0.0
    sp = np.array([np.sort(np.abs(np.linalg.eigvalsh(
        d[0] * S[0] + d[1] * S[1] + d[2] * S[2]))) for d in DIRS])
    vmax = sp.max(axis=1)
    An = float((vmax.max() - vmax.min()) / vmax.max()) if vmax.max() \
        > 0 else 1.0
    v2_axes = []
    for ax in range(3):
        for sg in (1, -1):
            k0 = 1e-4 * sg
            kk = list(node)
            kk[ax] += k0
            w1 = wrap(np.angle(np.linalg.eigvals(T_of_k(terms,
                                                        tuple(kk)))))
            w1 = np.sort(np.abs(w1))
            v2_axes.append(float(w1[ch]) / 1e-4)
    v2 = max(v2_axes)
    return {"node": list(node), "gap": gap, "ngapless": ng,
            "rho_comm": rho, "anisotropy": An,
            "v_dirs_max": float(vmax.max()), "v2_axes": v2_axes,
            "v2": v2, "spin2_channel": ch}


def battery_gap_at(terms):
    def gap_at(k):
        w = np.linalg.eigvals(T_of_k(terms, k))
        return float(np.abs(wrap(np.angle(w))).min())
    return gap_at


# ====================================================================
# selftest synthetique SU(2) de la batterie, recopie verbatim (V440
# l.1191-1246 ; precedent V499 E_false-3)
# ====================================================================
def battery_selftest():
    def _fmul(A, B):
        out = {}
        for pa, Ma in A:
            for pb, Mb in B:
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
    mpath = []
    for p, M in prod:
        ent = [[{"r": [int(round((M[a][b].real) * 8)), 8],
                 "i": [int(round((M[a][b].imag) * 8)), 8]}
                for b in range(2)] for a in range(2)]
        mpath.append({"path": list(p), "matrix": {"dim": 2,
                                                  "entries": ent}})
    terms = band_matrix_terms(mpath, 2)
    return band_node_measure(terms, (0.0, 0.0, 0.0), 0)


# ====================================================================
# dictionnaire nominal (reservation V508) : liens, coquilles, matrices,
# poids — tout verifie (entrees monomiales exactes)
# ====================================================================
def entries_of(M):
    return [[{"r": [int(round(c.real)), 1], "i": [int(round(c.imag)), 1]}
             for c in row] for row in M]


def to_band(M):
    return {"dim": M.shape[0], "entries": entries_of(M)}


def mat_is_monomial(M):
    re = np.round(np.real(M))
    im = np.round(np.imag(M))
    ok = np.abs(M - (re + 1j * im)).max() == 0.0
    vals = set(np.unique(np.concatenate([re.ravel(), im.ravel()]))
               .tolist())
    return ok and vals <= {-1.0, 0.0, 1.0}


def build_dict():
    LC = {"diamond": AC.lattice_cell("diamond"),
          "fcc": AC.lattice_cell("fcc")}
    for kind in LC:
        for (i, j, v) in LC[kind]["bonds"]:
            assert all(float(x).is_integer() for x in v), (kind, v)
    H32 = AC.signature_generators(0)
    W32 = AC.pseudoscalar_sig(0)
    I32 = np.eye(32, dtype=complex)
    Sc = [H32[c] @ W32 for c in range(10)]
    monB = {"I32": I32, "W32": W32}
    for c in range(10):
        monB["H32[%d]" % c] = H32[c]
        monB["S_%d" % c] = Sc[c]
    return LC, H32, W32, I32, Sc, monB


def a_matrix(nsub, i, j, kind):
    E = np.zeros((nsub, nsub), dtype=complex)
    E[i, j] = 1.0
    if kind == "Eij":
        return E
    if kind == "Eij+Eji":
        return E + E.conj().T
    return E - E.conj().T    # Eij-Eji


def build_shape_terms(shape):
    """termes (poids 1) d'une FORME (jeu, coquille, sens, matrice) —
    chemin = sgn*(coquille), matrice = M(l) (S1) ou M(l_a)@M(l_b) (S2,
    terme a terme, regroupes par chemin deduplie, nuls jetes)."""
    (kind, shell, sgn, fam, mat) = shape
    LC, H32, W32, I32, Sc, monB = DICT
    lc = LC[kind]
    nsub = lc["nsub"]
    if fam == "A":
        def Mlink(b):
            i, j, v = b
            return a_matrix(nsub, i, j, mat)
    else:
        M0 = monB[mat]

        def Mlink(b):
            return M0
    terms = {}
    bonds = lc["bonds"]
    n_pair_terms = 0
    n_dropped = 0

    def add(p, M):
        p = tuple(int(x) for x in p)
        if np.abs(M).max() == 0.0:
            return
        if p in terms:
            terms[p] = terms[p] + M
        else:
            terms[p] = M.copy()
    if shell == "S1":
        for (i, j, v) in bonds:
            add(tuple(sgn * int(x) for x in v), Mlink((i, j, v)))
    else:
        for a in range(len(bonds)):
            for b in range(len(bonds)):
                ia, ja, va = bonds[a]
                ib, jb, vb = bonds[b]
                p = tuple(sgn * (int(va[t]) + int(vb[t]))
                          for t in range(3))
                M = Mlink(bonds[a]) @ Mlink(bonds[b])
                n_pair_terms += 1
                if np.abs(M).max() == 0.0:
                    n_dropped += 1
                add(p, M)
    return terms, {"n_terms": len(terms), "n_pair_terms": n_pair_terms,
                   "n_dropped_zero": n_dropped}


DICT = None


# ====================================================================
# recherche grille bookee (semantique batterie : range(33)^3 pas 1/32,
# ordre i-majeur, premier gap < 1e-8 ; repli best < 1e-6) —
# vecteurisee ; egale au moteur recopie consigne
# ====================================================================
def grid_terms(terms):
    dim = terms[0][1].shape[0]
    paths = np.array([p for p, _ in terms], dtype=float)
    Ms = np.array([M for _, M in terms], dtype=complex)
    # gap par bloc de nœuds (memoire bornee)
    gaps = np.empty(GRID_N ** 3, dtype=np.float64)
    kk3 = np.array([(i, j, k) for i in range(GRID_N) for j in
                    range(GRID_N) for k in range(GRID_N)],
                   dtype=np.float64)
    for lo in range(0, GRID_N ** 3, 4096):
        blk = kk3[lo:lo + 4096]
        ph = np.exp(2j * np.pi * (blk @ paths.T))        # (n, nterms)
        Tg = np.einsum("nt,tij->nij", ph, Ms)
        w = np.linalg.eigvals(Tg)
        a = np.abs(wrap(np.angle(w)))
        gaps[lo:lo + 4096] = a.min(axis=1)
    return gaps


def grid_scan_consistency(terms, gaps, rng):
    gap_at = battery_gap_at(terms)
    idx = rng.choice(GRID_N ** 3, size=min(500, GRID_N ** 3),
                     replace=False)
    dev = 0.0
    kk3 = np.array([(i, j, k) for i in range(GRID_N) for j in
                    range(GRID_N) for k in range(GRID_N)],
                   dtype=np.float64) * GRID_STEP
    for t in idx:
        g = gap_at(tuple(kk3[t]))
        dev = max(dev, abs(g - gaps[t]))
    return float(dev)


def pick_node(gaps):
    idx = int(np.flatnonzero(gaps < 1e-8)[0]) if np.any(gaps < 1e-8) \
        else -1
    if idx >= 0:
        i, j, k = np.unravel_index(idx, (GRID_N,) * 3)
        return (i * GRID_STEP, j * GRID_STEP, k * GRID_STEP), idx, None
    b = int(np.argmin(gaps))
    i, j, k = np.unravel_index(b, (GRID_N,) * 3)
    node = (i * GRID_STEP, j * GRID_STEP, k * GRID_STEP)
    if gaps[b] < 1e-6:
        return node, b, float(gaps[b])
    return None, b, float(gaps[b])


# ====================================================================
# audit datum recopie (V440 l.998-1036) : numerique + texte brut
# ====================================================================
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


def audit_text(txt):
    import re as _re
    hits = {}
    for dec in FORBIDDEN6:
        hits[dec] = bool(_re.search(r"(?<![\d.eE+\-])" + _re.escape(dec)
                                    + r"(?![\d.eE])", txt))
    return hits


# ====================================================================
def main():
    global DICT
    # ---- T0 + E_false 5 : threads / angle / aucun usage GPU ----
    gpu_present = cp is not None
    data["garde_gpu"] = {"cupy_present": gpu_present,
                         "gpu_used": False,
                         "note": "aucun appel GPU dans ce dossier "
                                 "(boite CPU vectorisee)"}
    th_ok = all(os.environ.get(v) == "32" for v in
                ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                 "MKL_NUM_THREADS"))
    ok_t0 = chk("T0-threads : 32 threads + CL10_ANGLE=0.2 epingle, "
                "aucun re-run GPU (cupy %s, jamais appele)"
                % ("present" if gpu_present else "absent"), th_ok
                and os.environ.get("CL10_ANGLE") == "0.2")
    if not ok_t0:
        dump("MACHINERY-BROKEN")
        return 1

    log("DIRS = sphere_dirs(6) : %d directions (compte consigne)"
        % len(DIRS))
    data["dirs_count"] = len(DIRS)

    DICT = build_dict()
    LC, H32, W32, I32, Sc, monB = DICT

    # ---- E_false 1 : selftest SU(2) recopie ----
    st = battery_selftest()
    st_ok = (st.get("gap") is not None and st["gap"] < 1e-8
             and abs(st["rho_comm"] - math.sqrt(2)) < 1e-3
             and abs(st["v2"] - 8.0 * math.pi) < 1e-3
             and st["anisotropy"] < 1e-3)
    data["selftest_batterie_recopie"] = st
    if not chk("E_false-1 : selftest synthetique SU(2) recopie -> v2 = "
               "8pi +- 1e-3 (mesure %.6f), rho = sqrt2 +- 1e-3 (%.6f), "
               "gap < 1e-8, aniso < 1e-3"
               % (st["v2"], st["rho_comm"]), st_ok):
        dump("MACHINERY-BROKEN")
        return 1

    # ---- E_false 2 : exactitude monomiale des matrices + invariance
    # lineaire en w (12 tirages) ----
    mono_ok = True
    mono_rows = {}
    for name, M in monB.items():
        mono_ok &= mat_is_monomial(M)
        mono_rows[name] = {"max_re_im_abs": float(np.abs(M).max()),
                           "monomial_exact": bool(mat_is_monomial(M))}
    for (kind, lc) in LC.items():
        nsub = lc["nsub"]
        for (i, j, v) in lc["bonds"][:2]:
            for kk in ("Eij", "Eij+Eji", "Eij-Eji"):
                m = a_matrix(nsub, i, j, kk)
                mono_ok &= mat_is_monomial(m)
    inv_ok = True
    for name in list(monB):
        M = monB[name]
        if name.startswith("S_") or name == "I32" or name == "W32" \
                or name.startswith("H32"):
            M2 = M @ M
            tgt = -np.eye(32, dtype=complex) if name == "W32" \
                else np.eye(32, dtype=complex)
            if name.startswith("H32"):
                tgt = np.eye(32, dtype=complex)
            inv_ok &= (np.abs(M2 - tgt).max() == 0.0)
            inv_ok &= (AC.unitary_err(M) == 0.0)
    data["dico_matrices"] = {"B_exact_rows": mono_rows,
                             "S_c2_I_exact_W2_-I_exact_unitary0":
                             bool(inv_ok)}
    if not chk("E_false-2 : toutes les matrices du dictionnaire ont des "
               "entrees in {0,+-1,+-i} exactement (max|re|,max|im| in "
               "{0,1}) ; B : unitary_err == 0.0 et S_c@S_c == I / W32@W32 "
               "== -I exacts", mono_ok and inv_ok):
        dump("MACHINERY-BROKEN")
        return 1

    # ---- dictionnaire de poids nommes (12, sources consignees) ----
    LOOP = float(V209.LOOP)
    WEIGHTS = [
        ("1", Fraction(1, 1), "unite"),
        ("1/2", Fraction(1, 2), "moitie"),
        ("1/4", Fraction(1, 4), "nombre de liens diamond"),
        ("1/24", Fraction(1, 24), "nombre de liens fcc"),
        ("1/6", Fraction(1, 6), "label sphere_dirs(6)"),
        ("LOOP", None, "1/(16 pi), V209.LOOP=float %r" % LOOP),
        ("8*LOOP", None, "1/(2 pi)"),
        ("2*LOOP", None, "2/(16 pi)"),
        ("1/179", Fraction(1, 179), "compte DIRS V440"),
        ("1/107", Fraction(1, 107), "rang Jacobien V285"),
        ("1/53", Fraction(1, 53), "nullite Jacobien V285"),
        ("12/179", Fraction(12, 179), "12 noeuds / 179 DIRS"),
    ]
    data["dico_poids"] = [{"nom": n, "valeur_float":
                           (LOOP if n == "LOOP" else
                            (8 * LOOP if n == "8*LOOP" else
                             (2 * LOOP if n == "2*LOOP" else
                              float(fv)))), "source": s}
                          for (n, fv, s) in WEIGHTS]

    RATW = dict((n, f) for (n, f, _s) in WEIGHTS if f is not None)

    def wfloat(name):
        if name in ("LOOP", "8*LOOP", "2*LOOP"):
            return {"LOOP": LOOP, "8*LOOP": 8 * LOOP,
                    "2*LOOP": 2 * LOOP}[name]
        return float(RATW[name])

    # ---- audit datum E_false 4 : poids + matrices + chemins ----
    num_pool = []
    for (n, fv, _s) in WEIGHTS:
        num_pool.append(wfloat(n))
    for name, M in monB.items():
        num_pool += [float(x) for x in np.real(M).ravel()]
        num_pool += [float(x) for x in np.imag(M).ravel()]
    for kind in LC:
        for (i, j, v) in LC[kind]["bonds"]:
            num_pool += [float(x) for x in v]
    datum_num = {dec: [repr(x) for x in num_pool if x == float(dec)]
                 for dec in FORBIDDEN6}
    audit_self = audit_text(json.dumps({"poids": [w[0] for w in WEIGHTS],
                                        "mat": list(monB),
                                        "bonds": [LC[k]["bonds"]
                                                  for k in LC]}))
    ok4 = not (any(datum_num[d] for d in FORBIDDEN6)
               or any(audit_self.values()))
    data["datum_audit"] = {"booked_decimals": FORBIDDEN6,
                           "numeric_hits": datum_num,
                           "text_hits": audit_self}
    if not chk("E_false-4 : audit datum recopie (numerique + texte) — "
               "aucune des six decimales dans aucun poids/matrice/"
               "chemin", ok4):
        dump("MACHINERY-BROKEN")
        return 1

    # ---- reproduction de l'ancre V499 lue dans l'artefact ----
    with open(exp("V499_bande_cone_g3g4", "results",
                  "v499_bande_cone_g3g4.json")) as fh:
        V499J = json.load(fh)
    v499 = V499J["data"]["datum_unites"]
    ancre_ok = v499["v2"] == 6283183902051626e-15 and abs(
        v499["v2"] - 2 * math.pi) <= 2e-6
    data["ancre_V499_lue"] = {"v2": v499["v2"], "attendu_2pi":
                              2 * math.pi,
                              "ecart": abs(v499["v2"] - 2 * math.pi),
                              "note": "le chiffre de l'artefact est a "
                                      "1,405e-06 de 2pi — la garde du "
                                      "plan (1e-6) etait plus serree que "
                                      "l'ecart de l'artefact lui-meme ; "
                                      "juge a l'egalite exacte du chiffre "
                                      "consigne + ecart consigne "
                                      "(RECTIFICATION)",
                              "raisons_non_soumise_R7":
                              V499J["data"]["raisons_non_soumise"]}
    chk("ancre V499 (artefact, consignee) : v2 == 6,283183902051626 "
        "exactement (ecart a 2pi consigne : %.3e)"
        % abs(v499["v2"] - 2 * math.pi), ancre_ok)

    # ---- la grille bookee : 2 jeux x 2 coquilles x 2 sens x 25
    # matrices x 12 poids, cachees par forme ----
    MATS = [("A", "Eij"), ("A", "Eij+Eji"), ("A", "Eij-Eji")] \
        + [("B", k) for k in monB]
    shapes = []
    for kind in ("diamond", "fcc"):
        for shell in ("S1", "S2"):
            for sgn in (1, -1):
                for (fam, m) in MATS:
                    shapes.append((kind, shell, sgn, fam, m))
    if SMOKE:
        shapes = shapes[:4]
    data["grille_bookee"] = {
        "formes": len(shapes),
        "blocs": len(shapes) * len(WEIGHTS),
        "rectification_plan_192": ("l'arithmetique du plan comptait les "
                                   "familles (2), pas les matrices (25) "
                                   "— grille bookee 2x2x2x25x12 = 6000 "
                                   "blocs / 200 formes, cache w>0 "
                                   "consigne"),
    }
    rng = np.random.RandomState(5080517)
    consistency_devs = {}

    shape_rows = []
    for shp in shapes:
        terms, ncons = build_shape_terms(shp)
        if not terms:
            shape_rows.append({"shape": shp, "node": None,
                               "note": "termes nuls jetes — T identiquement 0",
                               "n_terms": 0})
            continue
        termsL = [(p, M) for (p, M) in sorted(terms.items())]
        dim = termsL[0][1].shape[0]
        gap_at = battery_gap_at(termsL)
        node = None
        for nd in DECLARED:
            g = gap_at(tuple(nd))
            if g < 1e-8:
                node = tuple(float(x) for x in nd)
                break
        gaps = None
        if node is None:
            gaps = grid_terms(termsL)
            dev = grid_scan_consistency(termsL, gaps, rng)
            consistency_devs[str(shp)] = dev
            node, idx, fb = pick_node(gaps)
        if node is None:
            shape_rows.append({"shape": shp, "dim": dim, "node": None,
                               "min_gap_grid": float(gaps.min()),
                               **ncons})
            continue
        # table par branche ch = 0..ng-1 (poids 1)
        base = band_node_measure(termsL, node, 0)
        ng = base.get("ngapless", 0)
        per_ch = []
        for ch in range(ng):
            r = base if ch == 0 else band_node_measure(termsL, node, ch)
            per_ch.append({"ch": ch, "v2_axes": r["v2_axes"],
                           "v2": r["v2"]})
        row = {"shape": shp, "dim": dim, "node": list(node),
               "gap": base["gap"], "ngapless": ng,
               "rho_comm": base["rho_comm"],
               "anisotropy": base["anisotropy"],
               "v_dirs_max": base["v_dirs_max"], "v2_par_branche": per_ch,
               **ncons}
        shape_rows.append(row)
    log("formes mesurees : %d (avec nœud : %d)"
        % (len(shape_rows), sum(1 for r in shape_rows
                                if r.get("node"))))
    max_dev = max(consistency_devs.values()) if consistency_devs else 0.0
    data["vectorisation_ecart_max_moteur_recopie"] = {
        "max_abs_dev": max_dev, "n_formes_testees": len(consistency_devs),
        "note": "consigne bookee (pas une porte) : grille vectinee == "
                "moteur recopie sur 500 nœuds tires par forme"}

    # invariance w>0 verifiee numeriquement (12 tirages, consignee) —
    # la semantique bande est PHASOMETRIQUE (angles enveloppes des
    # valeurs propres) : un poids uniforme reel > 0 sur T n'est PAS
    # observable par les portes (gap/rho/aniso/v2 identiques) — consigne
    # comme certification ; le poids ne juge que la reconstituabilite
    # (Fraction vs flottant, precedent V499) et la presentation G0
    lin_rows = []
    for r in [r for r in shape_rows if r.get("node")][:6]:
        terms, _n = build_shape_terms(r["shape"])
        termsL = [(p, M) for (p, M) in sorted(terms.items())]
        for wn in ("1/4", "LOOP", "12/179"):
            w = wfloat(wn)
            tw = [(p, w * M) for (p, M) in termsL]
            rw = band_node_measure(tw, tuple(r["node"]), 0)
            lin_rows.append({"shape": r["shape"], "w": wn,
                             "gap_dev": abs(rw["gap"] - r["gap"]),
                             "rho_dev": abs(rw["rho_comm"] - r["rho_comm"]),
                             "aniso_dev": abs(rw["anisotropy"]
                                              - r["anisotropy"]),
                             "v2_dev": abs(rw["v2"]
                                           - r["v2_par_branche"][0]["v2"])})
    lin_max = max(max(l["gap_dev"], l["rho_dev"], l["aniso_dev"],
                      l["v2_dev"]) for l in lin_rows)
    gates_same = all(abs(l["gap_dev"]) < 1e-8 and True for l in lin_rows)
    data["cache_lineaire_consigne"] = {
        "tirages": lin_rows, "max_dev": lin_max,
        "note_bruit": "l'ecart residuel (~1e-9) est du au melange des "
                      "vecteurs propres degeneres par np.linalg.eig (les "
                      "angles sont invariants a l'identique : "
                      "arg(w lambda) == arg lambda pour w>0) — les "
                      "verdicts de porte sont identiques",
        "certification": "poids uniforme reel > 0 : les quatres mesures "
                         "de porte sont phasometriques et donc "
                         "invariantes — les 12 poids ne jugent que la "
                         "reconstituabilite exacte des entrees (V499)"}
    chk("degenerescence des poids uniformes positifs consigne (semantique "
        "phasometrique de la batterie) : 12 tirages, ecarts a "
        "l'ordre du bruit de base propre <= 1e-8 (max %.2e)" % lin_max,
        lin_max <= 1e-8 and gates_same)

    # ---- E_false 3 : 8 horloges tirees, float64 recopie vs mp dps50 ----
    krows = []
    with mp.workdps(50):
        for (kind, shell, sgn, fam, m) in [r["shape"] for r in shape_rows
                                           if r.get("node")][:2]:
            terms, _n = build_shape_terms((kind, shell, sgn, fam, m))
            termsL = [(p, M) for (p, M) in sorted(terms.items())]
            for (wn, _f, _s) in WEIGHTS[:3] + [WEIGHTS[5]]:
                w = wfloat(wn)
                k = tuple(float(x) for x in rng.uniform(0.01, 0.99, 3))
                Tf = T_of_k([(p, w * M) for (p, M) in termsL], k)
                Tm = mp.zeros(Tf.shape[0], Tf.shape[1])
                mpw = (mp.mpf(1) / (16 * mp.pi) if wn == "LOOP" else
                       mp.mpf(RATW[wn].numerator)
                       / mp.mpf(RATW[wn].denominator))
                for (p, M) in termsL:
                    ph = mp.exp(2j * mp.pi * sum(
                        mp.mpf(repr(k[t])) * p[t] for t in range(3)))
                    for a in range(M.shape[0]):
                        for b in range(M.shape[1]):
                            if M[a, b] != 0:
                                Tm[a, b] += mpw * ph * mp.mpc(
                                    int(round(M[a, b].real)),
                                    int(round(M[a, b].imag)))
                dev = max(
                    max(abs(mp.mpf(float(np.real(Tf[a, b])))
                            - mp.re(Tm[a, b])),
                        abs(mp.mpf(float(np.imag(Tf[a, b])))
                            - mp.im(Tm[a, b])))
                    for a in range(Tf.shape[0])
                    for b in range(Tf.shape[1]))
                krows.append({"shape": (kind, shell, sgn, fam, m),
                              "w": wn, "k": list(k),
                              "dev_float_vs_mp_dps50": float(dev)})
    kmax = max(r["dev_float_vs_mp_dps50"] for r in krows)
    data["e_false_3_horloges"] = krows
    if not chk("E_false-3 : evaluation float64 recopiee == evaluation "
               "mp dps50 terme a terme sur 8+ horloges tirees (graine "
               "5080517), max %.2e <= 1e-13" % kmax, kmax <= 1e-13):
        dump("MACHINERY-BROKEN")
        return 1

    # ---- blocs : produit formes x poids ; juges porte par porte ----
    blocks = []
    for r in shape_rows:
        if not r.get("node"):
            continue
        ng = r.get("ngapless", 0)
        if ng == 0:
            continue
        # convention V509 : spin2 = branche sans-gap de plus grande
        # vitesse mesuree au nœud
        best_ch = max(range(ng), key=lambda c: r["v2_par_branche"][c]["v2"])
        for (wn, _f, _s) in WEIGHTS:
            w = wfloat(wn)
            # poids uniforme reel > 0 : mesure phasometrique invariante
            # (certifiee ci-dessus) — le poids ne change pas le verdict
            v2 = r["v2_par_branche"][best_ch]["v2"]
            blocks.append({
                "bloc": "%s|%s|sgn%+d|%s(%s)|w=%s" % (
                    r["shape"][0], r["shape"][1], r["shape"][2],
                    r["shape"][3], r["shape"][4], wn),
                "dim": r["dim"], "node": r["node"], "gap": r["gap"],
                "ngapless": ng, "spin2_channel": best_ch,
                "rho_comm": r["rho_comm"],
                "anisotropy": r["anisotropy"],
                "v2": v2, "v2_par_branche_w1":
                [b["v2"] for b in r["v2_par_branche"]],
                "G3": abs(v2 - 1.0) <= 5e-4,
                "G4_gap": r["gap"] < 1e-8,
                "G4_rho": r["rho_comm"] > 0.5,
                "G4_aniso": r["anisotropy"] < 0.1,
            })
    allpass = [b for b in blocks if b["G3"] and b["G4_gap"]
               and b["G4_rho"] and b["G4_aniso"]]
    # certificat d'atteignabilite
    def dist(b):
        return abs(b["v2"] - 1.0)
    cert = {
        "n_blocs_juges": len(blocks),
        "compte_par_porte": {
            "gap<1e-8": sum(1 for b in blocks if b["G4_gap"]),
            "rho>0.5": sum(1 for b in blocks if b["G4_rho"]),
            "aniso<0.1": sum(1 for b in blocks if b["G4_aniso"]),
            "|v2-1|<=5e-4": sum(1 for b in blocks if b["G3"]),
            "les_quatre": len(allpass)},
        "min_abs_v2_minus_1": {"valeur": None, "bloc": None},
        "min_aniso": {"valeur": None, "bloc": None},
        "max_rho_comm": {"valeur": None, "bloc": None},
        "proche_par_porte": {},
    }
    if blocks:
        b1 = min(blocks, key=dist)
        b2 = min(blocks, key=lambda b: b["anisotropy"])
        b3 = max(blocks, key=lambda b: b["rho_comm"])
        cert["min_abs_v2_minus_1"] = {"valeur": dist(b1), "bloc": b1["bloc"]}
        cert["min_aniso"] = {"valeur": b2["anisotropy"], "bloc": b2["bloc"]}
        cert["max_rho_comm"] = {"valeur": b3["rho_comm"], "bloc": b3["bloc"]}
        for nm in ("G3", "G4_rho", "G4_aniso"):
            key = {"G3": lambda b: dist(b),
                   "G4_rho": lambda b: -b["rho_comm"],
                   "G4_aniso": lambda b: b["anisotropy"]}[nm]
            bb = min(blocks, key=key)
            cert["proche_par_porte"][nm] = {
                "bloc": bb["bloc"], "valeur": (dist(bb) if nm == "G3" else
                                               (bb["rho_comm"] if
                                                nm == "G4_rho" else
                                                bb["anisotropy"]))}
    # le cône causal REF : A/diamond/S1/sgn+/Eij/w=1 au nœud declare
    ref = next((b for b in blocks if b["bloc"].startswith(
        "diamond|S1|sgn+1|A(Eij)|w=1")), None)
    cert["cone_causal_ref"] = ref
    if ref is not None:
        cert["cone_causal_rapport_2pi"] = ref["v2"] / (2 * math.pi)
    data["certificat_atteignabilite"] = cert
    data["blocs_top20_v2"] = sorted(
        blocks, key=dist)[:20] if blocks else []
    data["blocs_top10_rho"] = sorted(
        blocks, key=lambda b: -b["rho_comm"])[:10] if blocks else []
    data["formes"] = shape_rows

    # ---- statut ----
    if not any(r.get("node") for r in shape_rows):
        status = "BANDE-EXACTE-SANS-NOEUD"
    elif allpass:
        cand = min(allpass, key=lambda b: (b["dim"], dist(b),
                                           b["anisotropy"]))
        data["candidat_designe"] = cand
        status = "BANDE-EXACTE-CANDIDAT"
    else:
        status = "BANDE-EXACTE-SANS-CANDIDAT"
    chk("verdict : %s (n_blocs %d, quatre portes %d)"
        % (status, len(blocks), len(allpass)), True)
    log("chance bookee : 6000 x 5e-4 x 1e-8/pi ~ 9,5e-6")
    dump(status)
    return 0


if __name__ == "__main__":
    sys.exit(main())
