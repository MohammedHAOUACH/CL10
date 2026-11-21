#!/usr/bin/env python3
r"""V499 - bande-cone-G3G4 : la bande physique du corpus peut-elle entrer
dans le schema band gele de la batterie ? (booking 2026-11-21, ordre
auteur « alors fais les » ; reserve AVANT run dans
review/pre_registrations_root.md). tier 1 ; suite 307 ; root_rebuild.

Question : le noyau M(q) = exp(i sum sin(q_j) H_j) du generateur
committe (V285/V208, x0 = np.zeros(53) en coordonnees tangentielles =
le triple H de V208 lui-meme) - la famille exacte des cones - est-il
PRESENTABLE dans le schema band gele de la batterie V440 (chemins
finis, entrees rationnelles exactes {"r","i"} ou flottants reels
{"f"}, im=0) et y passerait-il G3 |v2-1| <= 5e-4 et G4 (gap < 1e-8,
rho_comm > 0.5, aniso < 0.1) ? C'est la seule porte ouverte de la suite
(V497 : REJETEE-AU-G3 band absent).

REGLES FERMEES (consignees a la reservation) :
- T0 : ancre profil V285 (defaut vs artefact V208 data.cone.
  kernel_profile = 6,110064667990494e-14 a <= 1e-9) ; Jacobian rang 107
  / nullite 53 reproduits (region copiee de V285, seed 20261021).
- IDFT du noyau N=15 -> noyaux T_R sur la grille 15^3. CONVENTION
  consignee : cell (i,j,l) -> R = (i,j,l) decale en [-7,7]^3 (decodage
  FFT usuel) ; le terme presente a la batterie est path = -R, matrice
  T_R, car T_of_k utilise e^{+2i pi k.path} alors que
  M(q) = sum_R T_R e^{-i q.R} (convention ifftn de numpy) ; sur la
  grille q = 2 pi m / 15 la somme sur la cellule complete (R_max = 7)
  reproduit M(q) exactement.
- (i) sonde de rationalite : par entree (re et im separement), plus
  petit denominateur q <= 10^6 (convergentes, tol 1e-12) ; consigner
  le max sur la coquille centrale (cellule R = 0) + le compte
  d'entrees non recuperables par coquille + verdict binaire.
- (ii) troncatures cube |R|_inf <= R_max, R_max ∈ {1,2,4,7} (smoke
  {1,2}) : gap au noeud declare (0,0,0), rho_comm, aniso, v2 par rayon
  avec les formules cone_at/gelees RECOPIEES verbatim (batterie non
  touchee) ; SEMANTIQUE consignee : noeud declare -> pas de recherche
  grille (lecture du plan V440 ; cout grille 33^3 x 3375 termes
  consigne non execute). Defaut de queue : somme de Frobenius des
  coquilles au-dela du rayon, en noyau aliasse (cellule 15) ET en
  noyau reel (IDFT sur grille N=31, anneaux 1..15, borne basse
  consignee).
- (iii) datum d'unites : table des pentes par branche a k0=1e-4 ; le
  cone du corpus lit v2 = 2 pi ≈ 6,28318 en unites de bande de la
  batterie (periode 1 en k), contre le selftest SU(2) synthetique qui
  lit 8 pi (consigne batterie) et la porte G3 |v2-1| <= 5e-4.
- Submission CONDITIONNELLE : si une troncature est reconstituee
  exactement par rationnels (toutes entrees <= cap 1e6 a 1e-12) ET que
  les quatre nombres passent les portes en semantique recopiee ->
  presentation = copie de 01_candidat_41223 de V497 + champ band
  (terms rationnels, node [0,0,0], spin2_channel = index de la branche
  sans-gap de plus grande vitesse mesuree a Gamma), audit anti-datum
  des 6 decimaux bookes sur les nouveaux flottants, harnais V497
  (garde git diff + sha256 freeze, snapshot/restore). Sinon : branche
  NON-SOUMISE consigner les raisons mesurees.

Statuts bookees : BANDE-CONE-INPRESENTABLE (attendu — la mesure clot la
porte par le haut : la physique du corpus ne peut pas entrer dans le
schema) / BANDE-CONE-ENVOYEE (verdict de la batterie consigne sous
verdict_batterie).

E_false 5 : (1) ancre profil V285 6,110064667990494e-14 <= 1e-9 ;
(2) rang/nullite 107/53 reproduits ; (3) selftest recopie : module
SU(2) synthetique de la batterie -> v2 = 8pi +/- 1e-3, rho = sqrt2 +/-
1e-3, gap < 1e-8, aniso < 1e-3 ; (4) defaut de queue monotonement
decroissant consigne ; (5) T0 gpu/threads. Echec T0 : MACHINERY-DRIFT
/ T0-GARDE-ECHEC + exit 1.

Smoke (V499_DEV_SMOKE=1) : rayons {1,2}, pas de grille fine N=31,
soumission sautee. Artefacts : results/v499_bande_cone_g3g4.json
(+ _smoke) + logs. Duree <= 10 min. Scope v499bande.
"""
import hashlib  # noqa: F401  (idiome des dossiers de la suite)
import importlib.util
import json
import math
import os
import sys
import time
os.environ["CL10_BACKEND"] = "numpy"
os.environ.setdefault("CL10_ANGLE", "0.2")
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "32"
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "0")
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

import subprocess  # noqa: E402
import numpy as np  # noqa: E402
from fractions import Fraction  # noqa: E402
from cl10.paths import exp  # noqa: E402
from cl10 import altcell as AC  # noqa: E402

try:
    import cupy as cp  # noqa: E402
except ImportError:
    cp = None

_spec285 = importlib.util.spec_from_file_location(
    "v285", os.path.join(ROOT, "archive", "experiments", "gravity",
                         "V285_most_local_lightlike_generator",
                         "V285_most_local_lightlike_generator.py"))
V285 = importlib.util.module_from_spec(_spec285)
_spec285.loader.exec_module(V285)

T0_CLOCK = time.time()
checks = []
data = {}
SMOKE = os.environ.get("V499_DEV_SMOKE") == "1"

DIRS = AC.sphere_dirs(6)                    # la DIRS de la batterie
FORBIDDEN6 = ["0.2", "0.1999980", "2.076564111173832",
              "0.9638787569864106", "0.9737449189568225",
              "0.9898678167368703"]
QCAP, QTOL = 10 ** 6, 1e-12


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
    jn = ("v499_bande_cone_g3g4_smoke.json" if SMOKE
          else "v499_bande_cone_g3g4.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    out = os.path.join(HERE, "results", jn)
    with open(out, "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1, default=str)
    log("ecrit %s" % out)


def art(name, key):
    with open(exp(name, "results", "%s.json" % name.lower())) as fh:
        j = json.load(fh)
    for part in key.split("."):
        j = j[part]
    return j


# ====================================================================
# SÉMANTIQUE GELEE V440 recopiee VERBATIM (bloc band l.1049-1240 — la
# batterie n'est JAMAIS touchee ; precedent V496)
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


def band_eval_terms(terms, node_decl, ch):
    """Corps de band_eval V440 recopie verbatim, TERMS deja convertis
    (les entrees du corpus ne sont pas rationnelles : la conversion
    band_matrix_terms n'est exercee que sur le selftest et, le cas
    echeant, sur la branche soumise). SEMANTIQUE consignee : noeud
    declare -> pas de recherche grille."""
    node = None
    n_search = 0

    def gap_at(k):
        w = np.linalg.eigvals(T_of_k(terms, k))
        return float(np.abs(wrap(np.angle(w))).min())

    if node_decl is not None:
        if gap_at(tuple(float(x) for x in node_decl)) < 1e-8:
            node = tuple(float(x) for x in node_decl)
    if node is None:
        return {"gap": gap_at(tuple(float(x) for x in node_decl))
                if node_decl is not None else None,
                "note": "no gapless node at the declared node "
                        "(declared-only semantics, consigned: the "
                        "frozen battery would grid-search 33^3 nodes; "
                        "not executed here, cost booked)",
                "n_search_nodes": n_search}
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
    ch = min(max(ch, 0), ng - 1)
    v2s = []
    for ax in range(3):
        for sg in (1, -1):
            k0 = 1e-4 * sg
            kk = list(node)
            kk[ax] += k0
            w1 = wrap(np.angle(np.linalg.eigvals(T_of_k(terms,
                                                        tuple(kk)))))
            w1 = np.sort(np.abs(w1))
            v2s.append(float(w1[ch]) / 1e-4)
    v2 = max(v2s)
    return {"node": list(node), "n_search_nodes": n_search, "gap": gap,
            "ngapless": ng, "rho_comm": rho, "anisotropy": An,
            "v_dirs_max": float(vmax.max()), "v2_axes": v2s, "v2": v2,
            "spin2_channel": ch}


def battery_selftest():
    """Selftest SU(2) synthetique de la batterie, recopie verbatim
    (l.1185-1240) : reponses analytiques gap 0, rho = sqrt2,
    v2 = 8 pi, aniso 0."""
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
    bad = [p for p, M in prod
           if np.abs(M * 8 - np.round((M * 8).real)
                     - 1j * np.round((M * 8).imag)).max() > 1e-9]
    assert not bad, bad
    mpath = []
    for p, M in prod:
        ent = [[{"r": [int(round((M[a][b].real) * 8)), 8],
                 "i": [int(round((M[a][b].imag) * 8)), 8]}
                for b in range(2)] for a in range(2)]
        mpath.append({"path": list(p), "matrix": {"dim": 2,
                                                  "entries": ent}})
    terms = band_matrix_terms(mpath, 2)
    return band_eval_terms(terms, [0.0, 0.0, 0.0], 0)


# ====================================================================
# sonde de rationalite vectorisee (convergentes, cap 1e6, tol 1e-12)
# ====================================================================
def rational_probe(x):
    """x : float64 1-D. Retourne (num, den) int64 par entree (den = 0
    si aucune convergente q <= QCAP ne realise |x - p/q| <= QTOL).
    Convergentes de |x| (denominateur positif, signe porte par num)."""
    n = x.shape[0]
    num = np.zeros(n, dtype=np.int64)
    den = np.zeros(n, dtype=np.int64)
    done = np.zeros(n, dtype=bool)
    sgn = np.where(x < 0.0, -1, 1)
    a = np.abs(x)
    # convergente 0 : p = floor(a), q = 1
    h0 = np.floor(a)
    k0 = np.ones(n)
    hit = np.abs(a - h0) <= QTOL
    num[hit] = (sgn[hit] * h0[hit]).astype(np.int64)
    den[hit] = 1
    done |= hit
    hm1, km1 = np.zeros(n), np.ones(n)     # h_{-1}=0, k_{-1}=1
    h1, k1 = h0.copy(), k0.copy()
    frac = a - h0
    for _ in range(40):
        live = (~done) & (k1 <= QCAP) & (np.abs(frac) > 1e-15)
        if not live.any():
            break
        ai = np.floor(1.0 / np.where(live, frac, 1.0))
        h2 = ai * h1 + hm1
        k2 = ai * k1 + km1
        over = live & (k2 > QCAP)
        done |= over
        ok = live & ~over & (np.abs(a - h2 / k2) <= QTOL)
        num[ok] = (sgn[ok] * np.round(h2[ok])).astype(np.int64)
        den[ok] = k2[ok].astype(np.int64)
        done |= ok
        newfrac = 1.0 / np.where(live, frac, 1.0) - ai
        upd = (~done) & live
        hm1[upd], km1[upd] = h1[upd], k1[upd]
        h1[upd], k1[upd] = h2[upd], k2[upd]
        frac = np.where(upd, newfrac, 0.0)
    return num, den, done


def main():
    # ---------------- T0 + E_false 5 : gpu/threads ----------------
    gpu = {}
    if cp is None:
        chk("T0-gpu : cupy absent - CPU consigne (mesures numpy seules, "
            "statut inchange)", True, "import cupy ImportError")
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
                ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                 "MKL_NUM_THREADS"))
    chk("T0-threads : 32 threads + CL10_ANGLE=0.2 epingle",
        th_ok and os.environ.get("CL10_ANGLE") == "0.2")

    # ---------------- le generateur committe ----------------
    gen = json.load(open(os.path.join(
        exp("V208_metric_bilinear_cone"), "cone_generator.json")))
    H = [np.array(gen["A"][k]) + 1j * np.array(gen["S"][k])
         for k in range(3)]
    log("generateur committe charge (V208 cone_generator.json, x0 = "
        "zeros(53) => le triple H lui-meme)")

    # ---------------- E_false 1 : ancre profil V285 ----------------
    profH = V285.profile(H)
    a_prof = art("V208_metric_bilinear_cone", "data.cone.kernel_profile")
    pdef = max(abs(profH[r] - float(a_prof[str(r)])) / float(a_prof[str(r)])
               for r in range(5))
    ok1 = abs(pdef - 6.110064667990494e-14) <= 1e-9 and pdef < 1e-9
    data["t0"] = {"profile_defect": pdef,
                  "ancre_bookée": 6.110064667990494e-14,
                  "profile": {str(r): profH[r] for r in range(8)}}
    chk("E_false-1 : ancre profil V285 rejouee : defaut vs artefact "
        "V208 = %.3e (ancre bookee 6,110064667990494e-14 a <= 1e-9)"
        % pdef, ok1)
    if not ok1:
        dump("MACHINERY-DRIFT")
        return 1

    # ---------------- E_false 2 : Jacobian 107/53 (region V285) -----
    Rv, Dm = V285.module_reps()
    PROP = [i for i, R in enumerate(Rv) if np.linalg.det(R) > 0]

    def cov_project(Ts):
        outp = [np.zeros((36, 36), dtype=complex) for _ in range(3)]
        for i in PROP:
            D, R = Dm[i], Rv[i]
            DT = [D @ Tb @ D.conj().T for Tb in Ts]
            for a in range(3):
                for b in range(3):
                    outp[a] += R[a, b] * DT[b]
        return [o / 24. for o in outp]

    srng = np.random.default_rng(20261021)

    def rherm():
        A = (srng.standard_normal((36, 36))
             + 1j * srng.standard_normal((36, 36)))
        return (A + A.conj().T) / 2.0
    rows, rank = [], 0
    for _ in range(4 * 160 + 60):
        v = V285.vec3(cov_project([rherm(), rherm(), rherm()]))
        r = int(np.linalg.matrix_rank(np.array(rows + [v]), tol=1e-9))
        if r > rank:
            rows.append(v)
            rank = r
        if rank == 160:
            break
    _, sv, Vt = np.linalg.svd(np.array(rows), full_matrices=False)
    Bmat = Vt[sv > 1e-9]

    def linearised(dH):
        d1, d2, d3 = dH
        return [V285.sym(H[0], d2) + V285.sym(d1, H[1]),
                V285.sym(H[0], d3) + V285.sym(d1, H[2]),
                V285.sym(H[1], d3) + V285.sym(d2, H[2]),
                V285.sym(H[0], d1) - V285.sym(H[1], d2),
                V285.sym(H[0], d1) - V285.sym(H[2], d3)]
    cols = []
    for v in Bmat:
        ms = linearised(V285.unvec(v))
        cols.append(np.concatenate([m.real.reshape(-1) for m in ms]
                                   + [m.imag.reshape(-1) for m in ms]))
    Jm = np.array(cols).T
    jac_rank = int(np.linalg.matrix_rank(Jm, tol=1e-9))
    nullity = 160 - jac_rank
    ok2 = jac_rank == 107 and nullity == 53
    data["t0"]["jac_rank"] = jac_rank
    data["t0"]["nullity"] = nullity
    chk("E_false-2 : Jacobian de regularite Clifford rejoue : rang %d / "
        "nullite %d == 107/53 (famille des cones = 53 dim)"
        % (jac_rank, nullity), ok2)
    if not ok2:
        dump("MACHINERY-DRIFT")
        return 1

    # ---------------- E_false 3 : selftest batterie recopie ---------
    st = battery_selftest()
    ok3 = (st.get("gap") is not None and st["gap"] < 1e-8
           and abs(st["rho_comm"] - math.sqrt(2)) < 1e-3
           and abs(st["v2"] - 8.0 * math.pi) < 1e-3
           and st["anisotropy"] < 1e-3)
    data["selftest_batterie_recopie"] = st
    chk("E_false-3 : selftest recopie : module SU(2) synthetique de la "
        "batterie -> gap %.1e < 1e-8, rho %.6f vs sqrt2, v2 %.6f vs "
        "8pi = 25.132741, aniso %.1e" % (st.get("gap", -1),
        st.get("rho_comm", -1), st.get("v2", -1),
        st.get("anisotropy", -1)), ok3)
    if not ok3:
        dump("MACHINERY-BROKEN")
        return 1

    # ---------------- noyau N=15 du generateur committe -------------
    N = 15
    Qs = 2.0 * np.pi * np.arange(N) / N
    Kk = np.zeros((N, N, N, 36, 36), dtype=complex)
    for a in range(N):
        for b in range(N):
            for c in range(N):
                nrm = math.sin(Qs[a]) * H[0] + math.sin(Qs[b]) * H[1] \
                    + math.sin(Qs[c]) * H[2]
                w, U = np.linalg.eigh(nrm)
                Kk[a, b, c] = (U * np.exp(1j * w)) @ U.conj().T
    ker = np.fft.ifftn(Kk, axes=(0, 1, 2))
    del Kk

    def lat(i):
        return i if i <= N // 2 else i - N

    cells = {}          # (Rx,Ry,Rz) -> matrice T_R
    for i in range(N):
        for j in range(N):
            for l in range(N):
                cells[(lat(i), lat(j), lat(l))] = ker[i, j, l]
    maxeigH = float(max(np.abs(np.linalg.eigvalsh(h)).max() for h in H))
    data["noyau"] = {
        "N": N, "convention": "cell (i,j,l) -> R = FFT-decode (<= 7); "
                              "bandeme: path = -R, matrice T_R; somme "
                              "sur la cellule complete = M(q) exacte "
                              "sur la grille 2 pi m/15 (ifftn numpy)",
        "n_cells": len(cells),
        "coquille0_frobenius": float(np.linalg.norm(cells[(0, 0, 0)])),
        "max_abs_eig_H": maxeigH,
        "profils_V208": {str(r): profH[r] for r in range(8)}}
    log("noyau N=15 construit : %d cellules, ||T_0||_F = %.4f, max "
        "|eig H| = %.6f" % (len(cells), data["noyau"]
                            ["coquille0_frobenius"], maxeigH))

    # ---------------- (i) sonde de rationalite ----------------------
    keys = sorted(cells)
    vals = np.concatenate([cells[k].real.reshape(-1) for k in keys]
                          + [cells[k].imag.reshape(-1) for k in keys])
    num, den, done = rational_probe(vals)
    ncell = len(keys)
    NE = 36 * 36
    den3 = den.reshape(2, ncell, NE)          # bloc re puis bloc im
    cell_ok = np.all(den3 > 0, axis=(0, 2))
    ring_of = {k: max(abs(k[0]), abs(k[1]), abs(k[2])) for k in keys}
    sonde = {}
    for r in range(8):
        sel = [i for i, k in enumerate(keys) if ring_of[k] == r]
        nd = den3[:, sel, :]
        bad = int(np.sum(nd <= 0))
        mx = int(nd[nd > 0].max()) if np.any(nd > 0) else None
        sonde["coquille_%d" % r] = {
            "n_entrees": 2 * NE * len(sel),
            "non_recuperables": bad,
            "max_den_recupere": mx,
            "toutes_recuperables": bad == 0}
    sel0 = [i for i, k in enumerate(keys) if ring_of[k] == 0]
    max_den_centrale = int(den3[:, sel0, :][den3[:, sel0, :] > 0].max()) \
        if np.any(den3[:, sel0, :] > 0) else None
    n_bad_tot = int(np.sum(den <= 0))
    recoverable = n_bad_tot == 0
    data["rationalite"] = {
        "cap_den": QCAP, "tol": QTOL,
        "coquille_centrale_max_den": max_den_centrale,
        "entrees_non_recuperables_total": n_bad_tot,
        "entrees_total": int(vals.size),
        "verdict_binaire": "RECUPERABLE" if recoverable
                          else "NON-RECUPERABLE",
        "coquilles": sonde,
        "note": "convergentes vectorisees (q <= 1e6, |x-p/q| <= 1e-12) "
                "sur TOUTES les entrees re et im des 3375 cellules ; "
                "une entree non convergente sous le cap disqualifie la "
                "reconstitution exacte du schema {'r','i'}"}
    log("sonde de rationalite : %d/%d entrees non recuperables (cap "
        "1e6, tol 1e-12) -> %s ; max den coquille centrale = %s"
        % (n_bad_tot, vals.size, data["rationalite"]["verdict_binaire"],
           max_den_centrale))

    # ---------------- (ii) troncatures + defauts de queue -----------
    ring_sums = {}
    for r in range(8):
        ring_sums[r] = float(sum(np.linalg.norm(cells[k])
                                 for k in keys if ring_of[k] == r))
    RADII = [1, 2] if SMOKE else [1, 2, 4, 7]
    trunc = {}
    for Rmax in RADII:
        sel = [k for k in keys if ring_of[k] <= Rmax]
        terms = [((-k[0], -k[1], -k[2]), cells[k]) for k in sel]
        node_decl = [0.0, 0.0, 0.0]
        be = band_eval_terms(terms, node_decl, 0)
        rec = {"n_terms": len(sel), "gap_declare": be.get("gap"),
               "gapless_node": be.get("gap") is not None
               and be["gap"] < 1e-8,
               "defaut_queue_aliassee": float(sum(
                   ring_sums[r] for r in range(Rmax + 1, 8)))}
        if rec["gapless_node"]:
            rec.update({"rho_comm": be["rho_comm"],
                        "anisotropy": be["anisotropy"],
                        "v2_ch0": be["v2"], "ngapless": be["ngapless"]})
            # table des pentes par branche (datum d'unites)
            node = tuple(be["node"])
            per_ch = []
            for ch in range(be["ngapless"]):
                vs = []
                for ax in range(3):
                    for sg in (1, -1):
                        kk = list(node)
                        kk[ax] += 1e-4 * sg
                        w1 = np.sort(np.abs(wrap(np.angle(
                            np.linalg.eigvals(T_of_k(terms,
                                                    tuple(kk)))))))
                        vs.append(float(w1[ch]) / 1e-4)
                per_ch.append(max(vs))
            ch_rule = int(np.argmax(per_ch))
            rec["v2_par_branche_max"] = per_ch
            rec["spin2_channel_regle"] = ch_rule
            rec["v2_regule"] = per_ch[ch_rule]
            rec["gates_recopiees"] = {
                "G3": abs(per_ch[ch_rule] - 1.0) <= 5e-4,
                "G4_gap": be["gap"] < 1e-8,
                "G4_rho": be["rho_comm"] > 0.5,
                "G4_aniso": be["anisotropy"] < 0.1}
            rec["rationalite_exacte"] = bool(cell_ok[
                [i for i, k in enumerate(keys) if ring_of[k] <= Rmax]]
                .all())
        trunc["R%d" % Rmax] = rec
        log("troncature R_max=%d : %d termes, gap declare %.3e, "
            "defaut queue aliassee %.3e" % (Rmax, rec["n_terms"],
            rec["gap_declare"], rec["defaut_queue_aliassee"]))
    data["troncatures"] = trunc
    data["datum_unites"] = {
        "v2": trunc["R7"].get("v2_regule") if not SMOKE else None,
        "attendu": 2.0 * math.pi,
        "selftest_batterie": 8.0 * math.pi,
        "note": "datum pris a R_max = 7 (cellule complete : la somme "
                "aliassee vaut M(q) exactement sur la grille ; aux "
                "rayons tronques les pentes sont contaminees par le "
                "defaut de troncature — consigne aux troncatures). "
                "Le cone du corpus est RAPIDE dans les unites de bande "
                "de la batterie : phase de pente 1 en unites de reseau "
                "(rad/path) = 2 pi en unites de periode 1 ; la porte G3 "
                "exige la pente 1 dans les unites de la batterie"}
    if SMOKE:
        chk("datum-unites (smoke) : table des pentes partiellement "
            "evaluee (rayons %s, R=7 reserve a l'officiel)" % RADII,
            True)
    else:
        ok_v2 = data["datum_unites"]["v2"] is not None and abs(
            data["datum_unites"]["v2"] - 2.0 * math.pi) <= 1e-2
        chk("datum-unites : pente du cone mesuree v2 = %s vs 2 pi = "
            "%.6f (la porte G3 |v2-1|<=5e-4 est ratee de ~2 pi ; "
            "selftest batterie 8 pi consigne)"
            % (("%.6f" % data["datum_unites"]["v2"])
               if data["datum_unites"]["v2"] is not None else "AUCUN",
               2.0 * math.pi), ok_v2)

    # ---------------- queue reelle (IDFT fine N=31) -----------------
    if not SMOKE:
        Nf = 31
        Qf = 2.0 * np.pi * np.arange(Nf) / Nf
        rings_real = {}
        try:
            Kf = np.empty((Nf, Nf, Nf, 36, 36), dtype=complex)
            for a in range(Nf):
                for b in range(Nf):
                    for c in range(Nf):
                        nrm = math.sin(Qf[a]) * H[0] \
                            + math.sin(Qf[b]) * H[1] \
                            + math.sin(Qf[c]) * H[2]
                        w, U = np.linalg.eigh(nrm)
                        Kf[a, b, c] = (U * np.exp(1j * w)) @ U.conj().T
            kf = np.fft.ifftn(Kf, axes=(0, 1, 2))
            del Kf
            def latf(i):
                return i if i <= Nf // 2 else i - Nf
            for i in range(Nf):
                for j in range(Nf):
                    for l in range(Nf):
                        r = max(abs(latf(i)), abs(latf(j)), abs(latf(l)))
                        rings_real[r] = rings_real.get(r, 0.0) \
                            + float(np.linalg.norm(kf[i, j, l]))
            del kf
            for Rmax in RADII:
                trunc["R%d" % Rmax]["defaut_queue_reelle"] = float(
                    sum(v for r, v in rings_real.items()
                        if r > Rmax))
        except MemoryError:
            for Rmax in RADII:
                trunc["R%d" % Rmax]["defaut_queue_reelle"] = None
            log("N=31 : MemoryError — queue reelle non mesuree (consigne)")
        data["queue_reelle"] = {
            "N_grille": Nf,
            "anneaux_frobenius": {str(r): rings_real.get(r)
                                  for r in range(Nf // 2 + 1)} if rings_real
            else None,
            "note": "IDFT sur la grille 31^3 : le defaut de queue au "
                    "rayon R est SOMME des anneaux de Frobenius de "
                    "r = R+1 a 15 (les anneaux >= 16 aliasent, borne "
                    "basse consignee) ; c'est la portee INFINIE du "
                    "noyau (queues de Bessel de exp(i sum sin H))"}
        mono = all(trunc["R%d" % Rmax]["defaut_queue_reelle"]
                   <= trunc["R%d" % Rp]["defaut_queue_reelle"] + 1e-15
                   for Rp, Rmax in zip(RADII[:-1], RADII[1:])
                   if trunc["R%d" % Rmax]["defaut_queue_reelle"]
                   is not None)
        t7 = trunc["R7"]["defaut_queue_reelle"]
        ok4 = mono and t7 is not None and t7 >= 1e-8
        chk("E_false-4 : defaut de queue (noyau reel N=31) "
            "monotonement decroissant avec le rayon : %s ; a R=7 : "
            "%.3e (>= seuil 1e-8 des portes)"
            % ("OK" if mono else "NON", t7 or -1), ok4)
    else:
        mono = all(trunc["R%d" % Rmax]["defaut_queue_aliassee"]
                   <= trunc["R%d" % Rp]["defaut_queue_aliassee"] + 1e-15
                   for Rp, Rmax in zip(RADII[:-1], RADII[1:]))
        chk("E_false-4 (smoke) : defaut de queue aliassee mono "
            "decroissant ; queue fine N=31 sautee en smoke", mono)

    # ---------------- branche conditionnelle ------------------------
    submitted = False
    if not SMOKE:
        cand = []
        for Rmax in RADII:
            rec = trunc["R%d" % Rmax]
            if not rec.get("gapless_node"):
                continue
            if rec.get("rationalite_exacte") and all(
                    rec["gates_recopiees"].values()):
                cand.append(Rmax)
        if cand:
            submitted = submit_to_battery(cand[0], keys, cells, ring_of,
                                          num, den)
            data["verdict_batterie"] = submitted
            reasons = None
        else:
            reasons = {
                "aucune_troncature_reconstituable":
                    data["rationalite"]["verdict_binaire"],
                "entrees_non_recuperables": n_bad_tot,
                "gates_recopiees_R7": trunc["R7"].get("gates_recopiees"),
                "defaut_queue_reelle_R7":
                    trunc["R7"].get("defaut_queue_reelle"),
                "seuil_porte_gap": 1e-8}
    else:
        reasons = {"smoke": "soumission sautee en smoke"}
    data["branche_soumise"] = submitted
    if not submitted:
        data["raisons_non_soumise"] = reasons
        log("branche NON-SOUMISE : %s" % json.dumps(reasons,
                                                    default=str)[:400])

    status = "BANDE-CONE-ENVOYEE" if submitted \
        else "BANDE-CONE-INPRESENTABLE"
    chk("VERDICT : %s — la bande physique du corpus (noyau du "
        "generateur committe) %s dans le schema band gele (porte "
        "G3/G4 cloturee par la mesure : portee infinie %s, entrees "
        "non rationnelles sous cap 1e6, pente 2 pi vs porte 1)"
        % (status,
           "PEUT entrer (verdict batterie consigne)" if submitted
           else "NE PEUT PAS entrer",
           ("defaut de queue R=7 %.1e" % trunc["R7"].get(
               "defaut_queue_reelle", -1)) if not SMOKE else "(smoke)"),
        True)
    data["duree_s"] = time.time() - T0_CLOCK
    dump(status)
    return 0


# ====================================================================
# harnais de soumission V497 (copie : garde gel + snapshot/restore)
# ====================================================================
def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for blk in iter(lambda: fh.read(65536), b""):
            h.update(blk)
    return h.hexdigest()


def git(args):
    return subprocess.run(["git", "-C", ROOT] + args,
                          capture_output=True, text=True,
                          check=True).stdout


def submit_to_battery(Rmax, keys, cells, ring_of, num, den):
    """La branche soumise ne s'execute QUE si troncature rationnelle
    exacte + les quatre portes en semantique recopiee. Harnais V497 :
    garde git diff + sha256 freeze, snapshot/restore de presentation.
    json + results/. Retourne le dict de la decision de la batterie."""
    BATT_REL = ("archive/experiments/root_rebuild/"
                "V440_author_presentation_battery")
    batt_dir = os.path.join(ROOT, BATT_REL)
    batt_py = os.path.join(batt_dir, "V440_author_presentation_battery.py")
    batt_res = os.path.join(batt_dir, "results",
                            "v440_author_presentation_battery.json")
    batt_pres = os.path.join(batt_dir, "presentation.json")
    with open(batt_dir + "/freeze.json") as fh:
        frz = json.load(fh)
    diff = git(["diff", "--name-only", "HEAD", "--", os.path.join(
        BATT_REL, "V440_author_presentation_battery.py")])
    okgel = diff.strip() == "" \
        and sha256_file(batt_py) == frz["battery_sha256"]
    chk("soumission-conditionnelle : gel intact (git diff vide + "
        "sha256 == freeze)", okgel)
    if not okgel:
        return {"status": "MACHINERY-BROKEN (gel refuse)"}
    snap = {}
    for p in (batt_pres, batt_res):
        with open(p, "rb") as fh:
            snap[p] = fh.read()
    pres0 = json.load(open(os.path.join(
        ROOT, "archive", "experiments", "root_rebuild",
        "V497_soumissions_zoo2_shift", "soumissions",
        "01_candidat_41223", "presentation.json")))
    terms = []
    rec = data["troncatures"]["R%d" % Rmax]
    NE = 36 * 36
    for i, k in enumerate(keys):
        if ring_of[k] > Rmax:
            continue
        ent = [[{"r": [int(num[i * NE + a * 36 + b]),
                       int(den[i * NE + a * 36 + b])],
                 "i": [int(num[(len(keys) + i) * NE + a * 36 + b]),
                       int(den[(len(keys) + i) * NE + a * 36 + b])]}
                for b in range(36)] for a in range(36)]
        terms.append({"path": [-k[0], -k[1], -k[2]],
                      "matrix": {"dim": 36, "entries": ent}})
    pres0 = dict(pres0)
    pres0["band"] = {"terms": terms, "node": [0.0, 0.0, 0.0],
                     "spin2_channel": rec["spin2_channel_regle"]}
    pres0["name"] = (pres0["name"] + " + bande du generateur committe "
                     "V208/V285 (troncature |R|_inf <= %d, "
                     "reconstitution rationnelle exacte mesuree par "
                     "V499)" % Rmax)
    btxt = json.dumps(pres0["band"])
    datum_hit = any(f in btxt for f in FORBIDDEN6)
    chk("audit anti-datum bande : aucun des 6 decimaux bookes dans les "
        "nouveaux flottants", not datum_hit)
    if datum_hit:
        return {"status": "PORTEE-FERTEE-DATUM (pre-audit V499)"}
    d_sub = os.path.join(HERE, "soumission_bande_cone")
    os.makedirs(d_sub, exist_ok=True)
    with open(os.path.join(d_sub, "presentation.json"), "w") as fh:
        json.dump(pres0, fh, indent=1)
    with open(batt_pres, "w") as fh:
        json.dump(pres0, fh, indent=1)
    r = subprocess.run([sys.executable, batt_py], cwd=batt_dir,
                capture_output=True, text=True, timeout=1500)
    with open(batt_res) as fh:
        j = json.load(fh)
    with open(os.path.join(d_sub, "results.json"), "w") as fh:
        json.dump(j, fh, indent=1, default=str)
    for p, b in snap.items():
        with open(p, "wb") as fh:
            fh.write(b)
    log("batterie jugea la bande : %s (rc %d)" % (j["status"],
                                                  r.returncode))
    return {"status_batterie": j["status"],
            "G3": j["data"].get("G3"), "G4": j["data"].get("G4"),
            "band_measure": j["data"].get("band_measure"),
            "sha256_presentation": sha256_file(
                os.path.join(d_sub, "presentation.json"))}


if __name__ == "__main__":
    sys.exit(main())
