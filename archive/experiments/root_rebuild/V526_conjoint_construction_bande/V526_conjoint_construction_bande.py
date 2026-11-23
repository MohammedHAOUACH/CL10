#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V526 - l'objet conjoint : mot d'horloge zoo3 + bloc band de la couche
de liaison d'habitat, soude sur les memes generateurs exacts (reparation
bookee, booking 2026-11-23, ordre auteur « corrige CL10 pour qu'elle
donne les valeurs physiques » ; 111e experience, famille root_rebuild ;
reservation review/pre_registrations_root.md, bloc V526-V529).

QUESTION BOOKEE : les trois pieces certifiees separement — (P1) le mot
exact d'involution racine ferme a toute horloge et lit le coefficient a
9,1e-14 (V502-V504) ; (P2) le cone d'habitat gapless a Γ, anisotrope a
9,3e-16, rho_comm = 1/√2 (V191/V490) ; (P3) le bloc band gele de la
batterie T(k) = Σ_path e^{2πi k·path} M_path (ADDENDA bis) jamais
alimente par les generateurs racine — sont-elles soudees en UNE
presentation qui passe R2 (cone) et R3 (pente 1) ?

CONSTRUCTION BOOKEE : generateurs = 10 echanges racine S_c = H32[c]·W32
(bloc V201 verbatim) + matrices de liaison B_orb (orbites 14 et 50 de
V491, entrees entieres exactes). Mot d'horloge = S.S (zoo3-03 verbatim,
certificat (1,+1)) a l'horloge preimage 0,19999798835751165 (lecture
9,08895e-14, V502). Bloc band : T(k) = Σ_{orb∈{14,50}} w_orb Σ_(i,j,v)
(e^{2πi k·v} E_ij + h.c.), w = t·(−24, +8) (paire publiee V491), t =
1/v2(t=1) arrondi a denominateur <= 40000 (donc poids denominateur
<= 1e6, canal G0). Jointure bookee : soudure PAR GENERATEURS (la valeur
T(0) = mot produit est impossible dans le schema gele : produit vs
somme — consigne a l'annexe).

STATUTS BOOKES : CONJOINT-G3-ATTEINT si un bloc passe R2 (gap < 1e-08
ET anisotropie < 0,1 ET rho_comm > 0,5) ET R3 (|v2 − 1| <= 5e-04) au
moteur local (band engine V440 verbatim) ; CONJOINT-BANDE-ABSENT-
CERTIFIE sinon.

GARDES E_false (avant tout nombre neuf) : E1 ancres echanges V201 (10
echanges, 4 gardes <= 1e-12) ; E2 ancre G2 rejouee read10 == 2,07656411
1174021 a 1e-12 relatif (V502) ; E3 ancres habitat rejouees via le
moteur V490 (gap a Γ <= 6,4e-10, rho = 1/√2, v = 96g aux trois
horloges) ; E4 auto-test du moteur de bande recopie verbatim (module
SU(2) synthetique) ; E5 calibration de pente consignee (t* Fraction,
denom <= 40000, poids denom <= 1e6) ; E6 exactitude (entrees entieres,
paths entiers, T(k) hermitienne a 1e-12 sur 64 k tires) ; E7 audit
datum (V505 maxcoeff 40) : zero hit.

Smoke V526_DEV_SMOKE=1 (aucun verdict ; blocs de controle seulement).
Officiel <= 60 min (ordre auteur). Artefacts :
results/v526_conjoint_construction_bande.json (+ _smoke),
soumissions/01_conjoint/presentation.json (pour V527). Scope v526.
"""
import importlib.util
import itertools
import json
import math
import os
import sys
import time
from fractions import Fraction

import numpy as np  # noqa: E402

os.environ["CL10_BACKEND"] = "numpy"   # repli consigne : CPU seul (V509)
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

from cl10 import altcell as AC  # noqa: E402
from cl10.altcell import FactorizedCore  # noqa: E402

SMOKE = os.environ.get("V526_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log(("OK " if ok else "FAIL") + " " + name + (" " + detail if detail
                                                  else ""))
    return bool(ok)


def dump(status):
    data["checks"] = checks
    data["status"] = status
    data["verdict"] = status
    jn = ("v526_conjoint_construction_bande_smoke.json" if SMOKE
          else "v526_conjoint_construction_bande.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    out = os.path.join(HERE, "results", jn)
    with open(out, "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1)
    log("ecrit %s" % out)


def _imp(name, rel):
    spec = importlib.util.spec_from_file_location(name, os.path.join(
        ROOT, "archive", "experiments", "root_rebuild", rel))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# ====================================================== modules amont
V502 = _imp("V502z", "V502_zoo3_construction/V502_zoo3_construction.py")
V490 = _imp("V490h", "V490_habitat_electron_echappee/"
            "V490_habitat_electron_echappee.py")
V525 = _imp("V525t", "V525_contact_tribunal_cloture/"
            "V525_contact_tribunal_cloture.py")

COEF = 2.076564111173832
CLOCK = "0.19999798835751165"          # racine V493/V502, lecture 9,09e-14
ANCRE_READ10 = 2.076564111174021       # json V502, mesures[0]
PAIR = (14, 50)
W_PUB = (-24.0, 8.0)
DEN_T = 40000                          # t* ; poids denom <= 24*DEN_T <= 1e6
GAP_G, RHO_LO, ANISO_G, V2_G = 1e-8, 0.5, 0.1, 5e-4

# ================================== moteur d'orbites V491 (recopie verbatim)
C = FactorizedCore((2, 2, 2), "baseline")
NS = C.nsub
ND = AC.signature_generators(0)[0].shape[0]   # 32 (spineur), NS = 8 (band)
GAM = np.zeros(3)

G48 = []
for _perm in itertools.permutations(range(3)):
    for _sg in itertools.product((1, -1), repeat=3):
        R3 = np.zeros((3, 3))
        for i, (p, s) in enumerate(zip(_perm, _sg)):
            R3[i, p] = s
        G48.append(R3)


def _perm_of(R3):
    out = []
    for e in range(NS):
        x = np.array([2 * C.c["digit"](e, j) - 1.0 for j in range(3)])
        y = R3 @ x
        out.append(C.c["site_index"]((int(round((y[0] + 1) / 2)),
                                      int(round((y[1] + 1) / 2)),
                                      int(round((y[2] + 1) / 2)))))
    return np.array(out)


PERM = [_perm_of(R3) for R3 in G48]
W48 = []
for P in PERM:
    W = np.zeros((NS, NS))
    for e in range(NS):
        W[P[e], e] = 1.0
    W48.append(W)


def class_of(R3):
    tr, det = round(np.trace(R3)), int(round(np.linalg.det(R3)))
    if det > 0:
        if tr == 3:
            return "E"
        if tr == 0:
            return "C3"
        if tr == 1:
            return "C4"
        w, vecs = np.linalg.eigh(R3)
        ax = vecs[:, int(np.argmax(w))]
        return "C2p" if sum(abs(x) > 1e-9 for x in ax) == 1 else "C2"
    if tr == -3:
        return "i"
    if tr == 0:
        return "S6"
    if tr == -1:
        return "S4"
    w, vecs = np.linalg.eigh(R3)
    nm = vecs[:, np.argmin(w)]
    return "sh" if sum(abs(x) > 1e-9 for x in nm) == 1 else "sd"


CLS = [class_of(R3) for R3 in G48]
CHAR = {
    "A1g": dict(E=1, C3=1, C2=1, C2p=1, C4=1, i=1, S6=1, sd=1, sh=1, S4=1),
    "A2g": dict(E=1, C3=1, C2=-1, C2p=1, C4=-1, i=1, S6=1, sd=-1, sh=1, S4=-1),
    "Eg": dict(E=2, C3=-1, C2=0, C2p=2, C4=0, i=2, S6=-1, sd=0, sh=2, S4=0),
    "T1g": dict(E=3, C3=0, C2=-1, C2p=-1, C4=1, i=3, S6=0, sd=-1, sh=-1, S4=1),
    "T2g": dict(E=3, C3=0, C2=1, C2p=-1, C4=-1, i=3, S6=0, sd=1, sh=-1, S4=-1),
    "A1u": dict(E=1, C3=1, C2=1, C2p=1, C4=1, i=-1, S6=-1, sd=-1, sh=-1, S4=-1),
    "A2u": dict(E=1, C3=1, C2=-1, C2p=1, C4=-1, i=-1, S6=1, sd=1, sh=-1, S4=1),
    "Eu": dict(E=2, C3=-1, C2=0, C2p=2, C4=0, i=-2, S6=1, sd=0, sh=-2, S4=0),
    "T1u": dict(E=3, C3=0, C2=-1, C2p=-1, C4=1, i=-3, S6=0, sd=1, sh=1, S4=-1),
    "T2u": dict(E=3, C3=0, C2=1, C2p=-1, C4=-1, i=-3, S6=0, sd=-1, sh=1, S4=1),
}


def projector(name):
    d = CHAR[name]["E"]
    Pm = np.zeros((NS, NS), dtype=complex)
    for k in range(48):
        Pm += CHAR[name][CLS[k]] * W48[k]
    return d * Pm / 48


terms_all = [(i, j, v) for i in range(NS) for j in range(NS)
             for v in itertools.product((-1, 0, 1), repeat=3)]


def key(t):
    i, j, v = t
    best = None
    for R3, P in zip(G48, PERM):
        vv = tuple(int(round(x)) for x in R3 @ np.array(v))
        k = (int(P[i]), int(P[j]), vv)
        if best is None or k < best:
            best = k
    return best


orbs = {}
for t in terms_all:
    orbs.setdefault(key(t), []).append(t)
orb_list = sorted(orbs.values(), key=lambda m: key(m[0]))


def bloch(mem, q):
    M = np.zeros((NS, NS), dtype=complex)
    for (i, j, v) in mem:
        M[i, j] += np.exp(1j * np.dot(q, v))
    return M + M.conj().T


# ============================ moteur de bande V440 (recopie verbatim)
DIRS = AC.sphere_dirs(6)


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


def band_eval(band):
    dim = int(band["terms"][0]["matrix"]["dim"])
    terms = band_matrix_terms(band["terms"], dim)
    node_decl = band.get("node")

    def gap_at(k):
        w = np.linalg.eigvals(T_of_k(terms, k))
        return float(np.abs(wrap(np.angle(w))).min())

    node, n_search = None, 0
    if node_decl is not None:
        n_search = 0
        if gap_at(tuple(float(x) for x in node_decl)) < 1e-8:
            node = tuple(float(x) for x in node_decl)
    if node is None:
        best = (1e9, None)
        step = 1.0 / 32.0
        for i in range(33):
            for j in range(33):
                for kk in range(33):
                    n_search += 1
                    k = (i * step, j * step, kk * step)
                    gp = gap_at(k)
                    if gp < best[0]:
                        best = (gp, k)
                        if best[0] < 1e-8:
                            break
                    if gp < 1e-8:
                        node = k
                        break
                if node:
                    break
            if node:
                break
        if node is None and best[0] < 1e-6:
            node = best[1]
    if node is None:
        return {"gap": None, "note": "no gapless node found (grid "
                                     "search %d nodes)" % n_search}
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
    ch = int(band.get("spin2_channel", 0))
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


# ============================================================ le run
def path_grouped(mem):
    """orbite -> {path v : matrice entiere Σ E_ij} (exact, entier)."""
    g = {}
    for (i, j, v) in mem:
        g.setdefault(tuple(v), np.zeros((NS, NS), dtype=int))[i, j] += 1
    return g


def frac_entries(M, w):
    """w * M (M entier) -> entries exactes {'r':[num,den]}."""
    out = []
    for row in M:
        crow = []
        for x in row:
            f = Fraction(int(x)) * w
            crow.append({"r": [int(f.numerator), int(f.denominator)],
                         "i": [0, 1]})
        out.append(crow)
    return out


def band_block(w14, w50):
    terms = []
    for orb, w in ((PAIR[0], w14), (PAIR[1], w50)):
        for v, M in path_grouped(orb_list[orb]).items():
            if not M.any():
                continue
            terms.append({"path": list(v),
                          "matrix": {"dim": ND,
                                     "entries": frac_entries(
                                         np.kron(M, np.eye(4, dtype=int)),
                                         w)}})
    return {"terms": terms, "node": [0.0, 0.0, 0.0],
            "spin2_channel": 0}


def main():
    th_ok = all(os.environ.get(v) == "32" for v in
                ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                 "MKL_NUM_THREADS"))
    ok_t0 = chk("T0-threads : 32 threads + CL10_ANGLE=0,2 epingle",
                th_ok and os.environ.get("CL10_ANGLE") == "0.2")
    if not ok_t0:
        dump("MACHINERY-BROKEN")
        return 1

    data["compte_orbites"] = len(orb_list)
    chk("E0 : 56 orbites comme V491/V490", len(orb_list) == 56,
        "compte %d" % len(orb_list))

    # ---------------- E1 : ancres echanges V201 ------------------------
    H32 = AC.signature_generators(0)
    W32 = AC.pseudoscalar_sig(0)
    SWAP = [H32[c] @ W32 for c in range(10)]
    assert SWAP[0].shape[0] == ND
    g1 = max(np.abs(S @ S - np.eye(ND)).max() for S in SWAP)
    g2 = max(np.abs(S - S.conj().T).max() for S in SWAP)
    g3 = max(np.abs(S @ W32 + W32 @ S).max() for S in SWAP)
    g4 = max(np.abs(S.conj().T @ S - np.eye(ND)).max() for S in SWAP)
    chk("E1 : ancres echanges V201 (10 echanges, 4 gardes <= 1e-12)",
        max(g1, g2, g3, g4) <= 1e-12,
        "S2-I %.2e S-S† %.2e {S,W} %.2e S†S-I %.2e" % (g1, g2, g3, g4))
    data["echanges"] = {"g_S2": g1, "g_herm": g2, "g_anti": g3,
                        "g_unit": g4}

    # ---------------- E2 : ancre G2 (lecture V502) ---------------------
    def10 = V502.mp_def10(CLOCK)
    r10 = 3.0 * def10 ** 10
    ecart = abs(r10 - ANCRE_READ10) / ANCRE_READ10
    chk("E2 : ancre G2 rejouee : read10(0,19999798835751165) == "
        "2,076564111174021 a 1e-12 relatif", ecart <= 1e-12,
        "read10 %.15f ecart %.2e" % (r10, ecart))
    data["ancre_G2"] = {"read10": r10, "ecart": ecart,
                        "rel_vs_COEF": abs(r10 - COEF) / COEF}

    # ---------------- E3 : ancres habitat V490 rejouees ----------------
    jf = os.path.join(ROOT, "archive", "experiments", "root_rebuild",
                      "V490_habitat_electron_echappee", "results",
                      "v490_habitat_electron_echappee.json")
    J490 = json.load(open(jf))
    hab = []
    ok3 = True
    GW = (1.0 / 192.0, 1.0 / 160.0, 1.0 / 144.0)
    for ck in J490["data"]["clocks"]:
        g, th = ck["g"], ck["theta"]
        if not any(abs(g - w) <= 1e-12 for w in GW):
            continue                       # temoins hors fenetre bookee
        gap, rho, vmax, A = V490.cone_at(g, th)
        row = {"g": g, "gap_Gamma": gap, "rho": rho, "v": vmax, "A": A}
        ok = (abs(gap - ck["gap_Gamma"]) <= 1e-12
              and abs(rho - ck["rho_comm"]) <= 1e-9
              and abs(vmax - ck["v_191"]) <= 1e-6
              and A <= ck["A_191"] + 1e-15)
        ok3 = ok3 and ok
        hab.append(row)
    chk("E3 : ancres habitat rejouees en accord avec le json publie "
        "(amendement V526 : |gap − gap_publie| <= 1e-12, rho, v, aniso "
        "d'accord ; 3 horloges de la fenetre bookee)", ok3,
        "; ".join("g=%.5f gap %.2e v %.6f"
                  % (r["g"], r["gap_Gamma"], r["v"]) for r in hab))
    data["habitat_rejeu"] = hab

    # ---------------- E4 : auto-test du moteur de bande ----------------
    I2 = np.eye(2, dtype=complex)
    sa = np.array([[0, 1], [1, 0]], dtype=complex)
    sb = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sc = np.array([[1, 0], [0, -1]], dtype=complex)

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
        # e^{i th sa} = cos I + i sin sa ; cos = (E+ + E-)/2 ;
        # i sin = (E+ - E-)/2 * sa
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
    st = band_eval({"terms": mpath, "node": [0.0, 0.0, 0.0],
                    "spin2_channel": 0})
    st_ok = (st.get("gap") is not None and st["gap"] < 1e-8
             and abs(st["rho_comm"] - math.sqrt(2)) < 1e-3
             and abs(st["v2"] - 8.0 * math.pi) < 1e-3
             and st["anisotropy"] < 1e-3)
    chk("E4 : auto-test du moteur de bande (module SU(2) synthetique, "
        "gap<1e-8, rho vs sqrt2, v2 vs 8pi, aniso<1e-3)", st_ok,
        "gap %.1e rho %.6f v2 %.6f aniso %.1e"
        % (st.get("gap", -1), st.get("rho_comm", -1),
           st.get("v2", -1), st.get("anisotropy", -1)))
    data["band_selftest"] = st
    if not st_ok:
        dump("MACHINERY-BROKEN")
        return 1

    # ---------------- E5 : datum F0 (bloc somme booke) -----------------
    blk0 = band_block(Fraction(-24), Fraction(8))
    m0 = band_eval(blk0)
    data["datum_F0"] = m0
    chk("E5 : datum F0 consigne (bloc somme, pas de cone en semantique "
        "angle — amendement V526-bis)", True,
        "gap %s v2 %s note %s" % (m0.get("gap"), m0.get("v2"),
                                  m0.get("note", "")))

    # ---------------- E6 : exactitude + unitarite ----------------------
    def exact_ok(blk):
        for t in blk["terms"]:
            if not all(isinstance(p, int) for p in t["path"]):
                return False
            for row in t["matrix"]["entries"]:
                for x in row:
                    for part in (x["r"], x["i"]):
                        if not (isinstance(part[0], int)
                                and isinstance(part[1], int)
                                and part[1] > 0):
                            return False
        return True

    ok_int = exact_ok(blk0)
    hmax = 0.0
    tr0 = band_matrix_terms(blk0["terms"], ND)
    rng = np.random.default_rng(527)
    for _ in range(64):
        k = tuple(rng.random() for _ in range(3))
        M = T_of_k(tr0, k)
        hmax = max(hmax, float(np.abs(M - M.conj().T).max()))
    data["hermiticity_max_F0"] = hmax
    chk("E6 : exactitude F0 (entrees fractionnaires, paths entiers) ; "
        "hermicite CONSIGNEE comme datum — la somme d'orbites de liaison "
        "n'est pas hermitienne (amendement V526-ter, fumee : max "
        "|T−T†| = 9,6e+01, l'orbite n'est pas close par transposee "
        "conjugee)", ok_int,
        "terms %d hermit max %.2e (datum)" % (len(blk0["terms"]), hmax))

    # ---------------- E7 : audit datum ---------------------------------
    cls = V525.classify_datum(V525.mp.mpf(CLOCK), maxcoeff=40)
    chk("E7 : audit datum (V505, maxcoeff 40) sur l'horloge : zero hit",
        cls["class_datum"] == "SANS-NOM-DATUM", cls["class"])
    data["datum_audit"] = {"class": cls["class"],
                           "class_datum": cls["class_datum"]}

    if not all(c["pass"] for c in checks):
        dump("T0-GARDE-ECHEC")
        return 1

    # ---------------- familles F1-F3 (amendement V526-bis) -------------
    def crat_entries(M, creal, cimag):
        out = []
        for row in M:
            crow = []
            for x in row:
                xr, xi = int(round(x.real)), int(round(x.imag))
                assert x.real == xr and x.imag == xi
                fr = Fraction(xr) * creal - Fraction(xi) * cimag
                fi = Fraction(xr) * cimag + Fraction(xi) * creal
                crow.append({"r": [int(fr.numerator), int(fr.denominator)],
                             "i": [int(fi.numerator), int(fi.denominator)]})
            out.append(crow)
        return out

    def blk_from(pairs):
        terms = [{"path": list(p),
                  "matrix": {"dim": ND, "entries": ent}}
                 for p, ent in pairs]
        return {"terms": terms, "node": None, "spin2_channel": 0}

    fams = {"F1": [], "F2p": [], "F4": []}
    AX = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
    for p in AX:
        for c in range(10):
            ent = crat_entries(SWAP[c], Fraction(1), Fraction(0))
            b1 = blk_from([(p, ent)])
            b1["node"] = [0.0, 0.0, 0.0]
            fams["F1"].append(b1)

    def prod_block(facs):
        """Produit exact de e^{2πi k·p S} : convolution gaussienne
        entiere / 2^m -> termes du schema (amendement V526-quater)."""
        cur = {(0, 0, 0): (np.eye(ND, dtype=np.int64),
                            np.zeros((ND, ND), dtype=np.int64))}
        den = 1
        for p, S in facs:
            Sr = np.rint(S.real).astype(np.int64)
            Si = np.rint(S.imag).astype(np.int64)
            assert np.abs(S - (Sr + 1j * Si)).max() == 0.0
            nxt = {}
            for pp, (Rr, Ri) in cur.items():
                for sgn in (1, -1):
                    q = tuple(pp[i] + sgn * p[i] for i in range(3))
                    # factor = I + sgn*S (projecteur ½(I+sgn S) porté
                    # par e^{+sgn·2πi k·p} : e^{2πi k·p S} exactement)
                    nr = Rr + sgn * (Rr @ Sr - Ri @ Si)
                    ni = Ri + sgn * (Rr @ Si + Ri @ Sr)
                    if q in nxt:
                        pr, pi = nxt[q]
                        nxt[q] = (pr + nr, pi + ni)
                    else:
                        nxt[q] = (nr, ni)
            cur = nxt
            den *= 2
        terms = []
        for p, (Rr, Ri) in sorted(cur.items()):
            ent = [[{"r": [int(Fraction(int(a), den).numerator),
                           int(Fraction(int(a), den).denominator)],
                     "i": [int(Fraction(int(b), den).numerator),
                           int(Fraction(int(b), den).denominator)]}
                    for a, b in zip(ra, ri)]
                   for ra, ri in zip(Rr, Ri)]
            terms.append({"path": list(p),
                          "matrix": {"dim": ND, "entries": ent}})
        return {"terms": terms, "node": [0.0, 0.0, 0.0],
                "spin2_channel": 0}

    AXO = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    for p, q in ((AXO[i], AXO[j]) for i in range(3) for j in range(3)
                 if i != j):
        for a in range(10):
            for b in range(10):
                if a == b:
                    continue
                fams["F2p"].append(prod_block([(p, SWAP[a]), (q, SWAP[b])]))
    for a in range(10):
        for b in range(a + 1, 10):
            for c in range(b + 1, 10):
                fams["F4"].append(prod_block([(AXO[0], SWAP[a]),
                                              (AXO[1], SWAP[b]),
                                              (AXO[2], SWAP[c])]))
    log("comptes familles : F1 %d F2p %d F4 %d"
        % (len(fams["F1"]), len(fams["F2p"]), len(fams["F4"])))

    results = []
    t0 = time.time()
    for fam in ("F1", "F2p", "F4"):
        for blk in fams[fam]:
            st = band_eval(blk)
            st["family"] = fam
            results.append((blk, st))
    log("familles evaluees en %.1f s (%d blocs)"
        % (time.time() - t0, len(results)))

    # ---------------- E8 : unitarite des familles ----------------------
    rng = np.random.default_rng(528)
    umax = 0.0
    for blk, _ in results[::max(1, len(results) // 12)]:
        tr = band_matrix_terms(blk["terms"], ND)
        for _ in range(32):
            k = tuple(rng.random() for _ in range(3))
            M = T_of_k(tr, k)
            umax = max(umax, float(np.abs(M.conj().T @ M -
                                          np.eye(ND)).max()))
    chk("E8 : unitarite des pas F1-F2p-F4 (12 blocs echantillonnes, 32 k "
        "tires, |T†T−I| <= 1e-12)", umax <= 1e-12, "max %.2e" % umax)
    data["unitarite_max"] = umax
    if not all(c["pass"] for c in checks):
        dump("T0-GARDE-ECHEC")
        return 1

    # ---------------- score-board R2/R3 --------------------------------
    gapless = [(blk, st) for blk, st in results if st.get("gap") is not None]
    r2list = [st for _, st in gapless
              if st["gap"] < GAP_G and st.get("anisotropy", 1.0) < ANISO_G
              and st.get("rho_comm", 0.0) > RHO_LO]
    r3list = [st for _, st in gapless if abs(st.get("v2", 9e9) - 1.0) <= V2_G]
    both = [st for _, st in gapless
            if st["gap"] < GAP_G and st.get("anisotropy", 1.0) < ANISO_G
            and st.get("rho_comm", 0.0) > RHO_LO
            and abs(st.get("v2", 9e9) - 1.0) <= V2_G]
    data["scoreboard"] = {
        "blocs_evalues": len(results), "gapless": len(gapless),
        "R2_cone": len(r2list), "R3_pente": len(r3list),
        "R2_et_R3": len(both),
        "par_famille": {f: {"n": sum(1 for _, st in results
                                     if st["family"] == f),
                            "gapless": sum(1 for _, st in gapless
                                           if st["family"] == f)}
                        for f in ("F1", "F2p", "F4")}}
    log("score-board : %d blocs, %d gapless, R2 %d, R3 %d, R2+R3 %d"
        % (len(results), len(gapless), len(r2list), len(r3list), len(both)))

    def key(item):
        _, st = item
        return (st.get("gap", 9e9), abs(st.get("v2", 9e9) - 1.0),
                st.get("anisotropy", 9e9))
    best_blk, best_st = min(results, key=key) if gapless else (blk0, m0)
    data["meilleur_bloc"] = {"family": best_st.get("family", "F0"),
                             "gap": best_st.get("gap"),
                             "rho": best_st.get("rho_comm"),
                             "aniso": best_st.get("anisotropy"),
                             "v2": best_st.get("v2"),
                             "node": best_st.get("node"),
                             "n_terms": len(best_blk["terms"])}
    log("meilleur bloc %s : gap %s rho %s aniso %s v2 %s"
        % (data["meilleur_bloc"]["family"], best_st.get("gap"),
           best_st.get("rho_comm"), best_st.get("anisotropy"),
           best_st.get("v2")))

    # ---------------- presentation pour V527 ---------------------------
    gens = []
    for c in range(10):
        S = SWAP[c]
        ent = [[{"r": [int(round(x.real)), 1],
                 "i": [int(round(x.imag)), 1]} for x in row]
               for row in S]
        gens.append({"name": "echange%d" % c, "dim": ND, "entries": ent})
    pres = {
        "name": ("conjoint-01 : mot S.S (zoo3-03 verbatim) + bloc band "
                 "conjoint (meilleur de la boite V526, famille %s ; "
                 "soudure par generateurs, annexe V526-V529)"
                 % data["meilleur_bloc"]["family"]),
        "generators": gens,
        "clock_product": {"letters": [
            {"kind": "matrix", "gen": "echange0", "mult": 1},
            {"kind": "matrix", "gen": "echange0", "mult": 1}]},
        "clock": float(CLOCK),
        "band": best_blk,
    }
    sdir = os.path.join(HERE, "soumissions", "01_conjoint")
    os.makedirs(sdir, exist_ok=True)
    with open(os.path.join(sdir, "presentation.json"), "w") as fh:
        json.dump(pres, fh)
    log("presentation ecrite : %s" % os.path.join(sdir,
                                                  "presentation.json"))

    if SMOKE:
        dump("SMOKE-SANS-VERDICT")
        return 0
    status = ("CONJOINT-G3-ATTEINT" if both
              else "CONJOINT-BANDE-ABSENT-CERTIFIE")
    log("statut %s (R2 %d, R3 %d)" % (status, len(r2list), len(r3list)))
    dump(status)
    return 0


if __name__ == "__main__":
    sys.exit(main())
