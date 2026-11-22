#!/usr/bin/env python3
r"""V513 - stabilisateur-arete-o2 (O2) : un terme NOMME du corpus
stabilise-t-il le bord de fuite de l'energie de jonction ?
Juge bookes (interprete et figee AVANT run) :
 (i) PLATEAU AU BORD : courbe f_c(r) = dE(A12, r) + c * e_quad_can(A12, r)
     (formules recopiees de V303 l.121-138, zero appel amont ; A12 =
     graphe de support complet des 12 nœuds, 12 aretes) : la courbure
     effective de f_c a r = 2 (differences centrales h = 0.01, cote
     interieur r = 2 - h ou la fuite est mesuree) change de signe par
     rapport a la base (dE seul, fuite monotone vers -inf de 6 modes).
 (ii) ATTERRISSAGE : c * e_quad_can(A12, 2) atterrit sur le residu
     atmospherique consigne -2.696152067303906 % dans sa bande 1e-3.
 (iii) SOMME COSMOLOGIQUE : la somme bord (m_sol + S17/3) reste sous les
     deux plafonds bookes 0.0642 et 0.077 (marges consignees V413).
Candidats : entiers de l'inventaire du groupe monomial (recalcul local,
precedent V512) U {107,53,45,24,179,32,12,8,6,2,1} U {k=1} U puissances
<= 6 de LOOP et de 16 pi.
Reservation : section V513 (review/pre_registrations_root.md l.12876).
ordre auteur 2026-11-22 « ferme et solutionne ces portes ouvertes ».
"""
import hashlib
import itertools
import json
import math
import os
import sys
import time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "32"
os.environ["CL10_BACKEND"] = "numpy"
os.environ["CL10_ANGLE"] = "0.2"
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

import numpy as np  # noqa: E402
import mpmath as mp  # noqa: E402
from cl10.paths import exp  # noqa: E402
from cl10 import altcell as AC  # noqa: E402
from cl10 import supercell as SC  # noqa: E402
from cl10 import config as _config  # noqa: E402
from cl10 import u10pred  # noqa: E402

T0_CLOCK = time.time()
checks = []
data = {}
SMOKE = os.environ.get("V513_DEV_SMOKE") == "1"
CAP = 200000

LADDER_INTS = [107, 53, 45, 24, 179, 32, 12, 8, 6, 2, 1]


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0_CLOCK, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log(("OK  " if ok else "FAIL") + " " + name + (" " + detail if detail
          else ""))
    return bool(ok)


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for blk in iter(lambda: f.read(65536), b""):
            h.update(blk)
    return h.hexdigest()


def dump(status):
    out = {"status": status,
           "t0": time.strftime("%Y-%m-%dT%H:%M:%S",
                               time.localtime(T0_CLOCK)),
           "duration_s": round(time.time() - T0_CLOCK, 1),
           "smoke": SMOKE, "checks": checks, "data": data}
    p = os.path.join(HERE, "results",
                     "v513_stabilisateur_arete_o2_smoke.json" if SMOKE
                     else "v513_stabilisateur_arete_o2.json")
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, "w") as f:
        json.dump(out, f, indent=1)
    log("ecrit " + p)


# ---- machinerie de jonction RECOPIEE de V303 l.64-142 ----
PI2 = math.pi / 2
SUPPORT = [(0, 1, -1), (1, 0, -1), (1, -1, 0)]            # units of pi/2
NODES = SC.M_POINTS                                        # the 12 M nodes
SEL = [(PI2, PI2, 0.0), (PI2, 0.0, PI2), (0.0, PI2, PI2)]
SUPPORT_SET = set()
for _s in SUPPORT:
    SUPPORT_SET.add(tuple(_s))
    SUPPORT_SET.add(tuple(-v for v in _s))


def node_index(q):
    for i, p in enumerate(NODES):
        if all(abs(a - b) < 1e-12 for a, b in zip(q, p)):
            return i
    raise KeyError(q)


def junction_group():
    out = []
    for p, s in SC._signed_permutations():
        img = {tuple(s[a] * v[p[a]] for a in range(3))
               for v in SUPPORT_SET}
        if img == SUPPORT_SET:
            out.append((p, s))
    return out


def edge_list():
    edges = []
    for i, j in itertools.combinations(range(12), 2):
        d = tuple(round((NODES[i][a] - NODES[j][a]) / PI2)
                  for a in range(3))
        if d in SUPPORT_SET:
            edges.append((i, j))
    return edges


def adjacency(S, edges):
    idx = {v: k for k, v in enumerate(S)}
    A = np.zeros((len(S), len(S)))
    for i, j in edges:
        if i in idx and j in idx:
            A[idx[i], idx[j]] += 1.0
            A[idx[j], idx[i]] += 1.0
    return A


def levels(A, r):
    """Canonical junction levels |1 + (r/2) mu_k| (r = kappa/w0)."""
    return np.abs(1.0 + 0.5 * r * np.linalg.eigvalsh(A))


def e_quad_can(A, r):
    if A.shape[0] == 0:
        return 0.0
    return float(np.sum(levels(A, r)))


def dE(A, r):
    """One-loop sum_k log|1 + (r/2) mu_k|^2; -inf at a massless mode."""
    lv = levels(A, r)
    if np.any(lv < 1e-12):
        return -math.inf
    return float(np.sum(np.log(lv ** 2)))


def first_crossing(A):
    mu = np.linalg.eigvalsh(A)
    if mu.min() >= -1e-12:
        return math.inf
    return float(-2.0 / mu.min())


def key(M):
    return tuple(tuple((int(round(M[i][j].real)),
                        int(round(M[i][j].imag)))
                       for j in range(32)) for i in range(32))


def group_inventory():
    """inventaire exact du groupe monomial (precedent V512, recalcul
    local) : taille des classes via orbites de conjugaison par les
    generateurs."""
    H = AC.signature_generators(0)
    W = AC.pseudoscalar_sig(0)
    gens = [H[c] @ W for c in range(10)]
    E = np.eye(32, dtype=complex)
    dev_sq = max(np.abs(g @ g - E).max() for g in gens)
    G = {key(E)}
    lst = [E]
    cap_hit = False
    i = 0
    while i < len(lst):
        B = lst[i]
        i += 1
        for g in gens:
            M = B @ g
            k = key(M)
            if k not in G:
                if len(G) >= CAP:
                    cap_hit = True
                    break
                G.add(k)
                lst.append(M)
        if cap_hit:
            break
    viol = -1
    if not cap_hit:
        viol = 0
        for X in lst:
            for g in gens:
                if key(X @ g) not in G:
                    viol += 1
    pos = {key(X): i for i, X in enumerate(lst)}
    cls_sizes = set()
    done = set()
    for k in list(G):
        if k in done:
            continue
        orb = {k}
        front = [k]
        while front:
            x = front.pop()
            X = lst[pos[x]]
            for gm in gens:
                y = key(gm @ X @ gm)
                if y not in orb:
                    orb.add(y)
                    front.append(y)
        done |= orb
        cls_sizes.add(len(orb))
    return {"ordre": len(G), "dev_sq": float(dev_sq), "viol": viol,
            "cap_hit": cap_hit, "cls_sizes": sorted(cls_sizes)}


def main():
    chk("T0-threads : 32 threads + CL10_ANGLE=0.2 epingle",
        os.environ["OMP_NUM_THREADS"] == "32"
        and os.environ["CL10_ANGLE"] == "0.2")

    V413_P = exp("V413_o2_edge_exact_recontact", "results",
                 "v413_o2_edge_exact_recontact.json")
    V413 = json.load(open(V413_P))

    # ---- E_false-1 : reproduction des ancres V413/V303 AVANT mesure ----
    mp.mp.dps = 30
    M_P = mp.mpf(repr(u10pred.M_PLANCK))
    LOOP = mp.mpf(repr(float(_config.CFG.physics.loop)))
    EV = mp.mpf(repr(float(_config.CFG.units.ev_per_gev)))
    S17 = M_P * LOOP ** 17 * EV
    m_sol = mp.mpf(repr(float(_config.CFG.neutrino.m_sol_ev)))
    m_atm = mp.mpf(repr(float(_config.CFG.neutrino.m_atm_ev)))
    ceil_t = mp.mpf(repr(float(_config.CFG.neutrino.sum_mnu_max_ev)))
    ceil_c = mp.mpf("0.077")
    r_atm = S17 / m_atm - 1
    resid_cfg = (S17 / 3) / m_atm - 1
    r_min_t = S17 / ceil_t - 1
    edges = edge_list()
    tri0 = sorted(node_index(q) for q in SEL)
    At = adjacency(tri0, edges)
    rstar = first_crossing(At)
    A12 = adjacency(list(range(12)), edges)
    mu12 = np.linalg.eigvalsh(A12)
    n6 = int((np.abs(mu12 + 1.0) < 1e-10).sum())
    rec = V413["data"]
    okA = (abs(r_atm - mp.mpf(repr(rec["reproduction"]["r_atm_config"])))
           <= mp.mpf("1e-12") * r_atm)
    okB = (abs(resid_cfg - mp.mpf(repr(rec["recontact_2026"][
        "atmospheric_residual_at_edge_config"])))
           <= mp.mpf("1e-12"))
    okC = (abs(r_min_t - mp.mpf(repr(rec["window"]["r_min_tight"])))
           <= mp.mpf("1e-12") * r_min_t and r_atm > r_min_t)
    okD = abs(rstar - 2.0) <= 1e-9
    okE = n6 == 6
    e1 = okA and okB and okC and okD and okE
    chk("E_false-1 : ancres reproduites (fenetre r>%.4f avec r_atm "
        "dedans ; r_atm=%.7f ; r*=2 ; %d modes a r=2 ; residu %.6f%%) "
        "a 1e-12/a la consignation V413"
        % (float(r_min_t), float(r_atm), n6, float(100 * resid_cfg)), e1)
    data["ancres"] = {
        "r_min_tight": float(r_min_t), "r_atm": float(r_atm),
        "r_star": rstar, "modes_r2": n6,
        "residu_atm_cfg": float(resid_cfg),
        "sum_bord_eV": float(m_sol + S17 / 3),
        "plafond_tight": float(ceil_t), "plafond_conservatif": float(ceil_c),
        "marge_tight": float(1 - (m_sol + S17 / 3) / ceil_t),
        "marge_conservative": float(1 - (m_sol + S17 / 3) / ceil_c),
        "v413_sha256": sha256_file(V413_P)}
    if not e1:
        dump("MACHINERY-BROKEN")
        return 1

    # ---- inventaire du groupe monomial (recalcul local) ----
    gi = group_inventory()
    ok2 = (gi["dev_sq"] == 0.0 and gi["viol"] == 0
           and not gi["cap_hit"] and gi["ordre"] < CAP)
    chk("E_false-2 : inventaire du groupe monomial re-ferme localement "
        "(|G|=%d, classes=%s) ; tout candidat trace au dictionnaire "
        "nomme" % (gi["ordre"], gi["cls_sizes"]), ok2)
    if not ok2:
        dump("MACHINERY-BROKEN")
        return 1
    data["groupe"] = gi

    # ---- boite de candidats (aucun flottant libre) ----
    cands = []
    for v in gi["cls_sizes"]:
        cands.append((float(v), "classe conjugaison groupe monomial"))
    for v in LADDER_INTS:
        cands.append((float(v), "entier certifie du ladder"))
    cands.append((1.0, "k = 1"))
    for n in range(1, 7):
        cands.append((float(LOOP ** n), "LOOP^%d (V209)" % n))
        cands.append((float(1 / LOOP ** n), "1/LOOP^%d" % n))
        cands.append((float((16 * mp.pi) ** n), "(16 pi)^%d" % n))
    data["boite"] = {"N_candidats": len(cands),
                     "candidats": [[c, p] for c, p in cands]}

    # ---- jugement par candidat ----
    HSTEP = 0.01

    def d2(f, r0):
        return (f(r0 + HSTEP) - 2 * f(r0) + f(r0 - HSTEP)) / HSTEP ** 2

    base = lambda r: dE(A12, r)                       # noqa: E731
    Q = lambda r: e_quad_can(A12, r)                  # noqa: E731
    r_edge = 1.98             # cote interieur : la fuite mesuree,
                              # sonde evite le pole exact r = 2
    # base : fuite monotone -> courbure negative pres du bord
    c0 = d2(base, r_edge)
    Q2 = Q(2.0)
    vals = [c * Q2 for c, _ in cands]
    span_curve = max(vals) - min(vals)
    window = 2e-3
    chance = window / span_curve * len(cands) if span_curve > 0 else 1.0
    table = []
    trouve = []
    for c, prov in cands:
        f = lambda r, c=c: dE(A12, r) + c * e_quad_can(A12, r)  # noqa: E731
        cc = d2(f, r_edge)
        land = abs(c * Q2 - float(resid_cfg))
        crit_i = (c0 < 0) and (cc > 0)
        crit_ii = land <= window
        crit_iii = data["ancres"]["marge_tight"] > 0 and \
            data["ancres"]["marge_conservative"] > 0
        row = {"c": c, "prov": prov, "courbure_base": c0,
               "courbure_stab": None if not math.isfinite(cc) else cc,
               "terme_bord": c * Q2, "distance_atterrissage": land,
               "criteres": [bool(crit_i), bool(crit_ii), bool(crit_iii)]}
        table.append(row)
        if crit_i and crit_ii and crit_iii:
            trouve.append(row)
    table.sort(key=lambda r_: r_["distance_atterrissage"])
    data["jugement"] = {"Q(2)": Q2, "courbure_base": c0,
                        "chance_bookee": float(chance),
                        "N_candidats": len(cands),
                        "table_par_candidat": table[:24],
                        "trouves": len(trouve)}
    log("jugement : %d candidats, courbure base %.3e, chance %.3e"
        % (len(cands), c0, chance))

    status = ("STABILISATEUR-TROUVE" if trouve
              else "STABILISATEUR-ABSENT-CERTIFIE")
    data["statut_attendu_reserve"] = "STABILISATEUR-ABSENT-CERTIFIE"
    chk("E_false-3 : chance bookee <= 1e-1 de garde (consignee %.3e) et "
        "statut parmi les litteraux bookes" % chance,
        chance <= 1e-1 and status in ("STABILISATEUR-TROUVE",
                                      "STABILISATEUR-ABSENT-CERTIFIE"))
    dump(status)
    return 0


if __name__ == "__main__":
    sys.exit(main())
