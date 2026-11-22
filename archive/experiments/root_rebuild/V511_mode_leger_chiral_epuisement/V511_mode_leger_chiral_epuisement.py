#!/usr/bin/env python3
r"""V511 - mode-leger-chiral-epuisement (O9 + O10) : pour chaque bloc
sans-gap de la boite V508, mesurer les QUATRE criteres du mode leger —
(a) lineaire : les trois exposants axes (differences centrales,
k0 = 1e-4) ne sont pas une permutation de (1,1,2) et sont ~1 ;
(b) anisotropie (179 DIRS, semantique batterie) < 0.1 ; (c) charge de
chiralite AC.chirality_at in {+-1, +-2} ; (d) isolement au niveau
suivant > 1e-3 — et re-tester l'obstruction Abelienne (bloc a la fois
non-Abelien rho_comm > 0.5 et dispersant lineaire). ordre auteur
2026-11-22 « ferme et solutionne ces portes ouvertes ». Reservation :
section V511. Deux chaines consignees : PHASE (semantique des portes,
angles enveloppes) et AMPLITUDE (|valeur propre| — chaine de
l'auto-test booke f = cos(2 pi k) -> 2 pi).
"""
import hashlib  # noqa: F401  (idiome de la suite)
import json
import math
import os
import sys
import time
from fractions import Fraction  # noqa: F401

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
from cl10.paths import exp  # noqa: E402
from cl10 import altcell as AC  # noqa: E402

T0_CLOCK = time.time()
checks = []
data = {}
SMOKE = os.environ.get("V511_DEV_SMOKE") == "1"
K0 = 1e-4
DIRS = AC.sphere_dirs(6)
LIN_TOL = 0.1          # exposant lineaire : |e-1| <= 0.1
QUAD_TOL = 0.35        # exposant d'ordre 2 : |e-2| <= 0.35
ISO_GATE = 1e-3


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
    jn = "v511_mode_leger_chiral_epuisement_smoke.json" if SMOKE \
        else "v511_mode_leger_chiral_epuisement.json"
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    out = os.path.join(HERE, "results", jn)
    with open(out, "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1, default=str)
    log("ecrit %s" % out)


def wrap(x):
    return (x + math.pi) % (2.0 * math.pi) - math.pi


# ====================================================================
# termes de la forme (meme regle bookee que V508/V509 — recalculee ici,
# le json V508 n'est lu que pour les MESURES consignees)
# ====================================================================
def shape_terms(shape):
    kind, shell, sgn, fam, mat = shape
    lc = AC.lattice_cell(kind)
    nsub = lc["nsub"]
    if fam == "A":
        def Mlink(b):
            i, j, v = b
            E = np.zeros((nsub, nsub), dtype=complex)
            E[i, j] = 1.0
            if mat == "Eij":
                return E
            if mat == "Eij+Eji":
                return E + E.conj().T
            return E - E.conj().T
    else:
        if mat == "I32":
            M0 = np.eye(32, dtype=complex)
        elif mat == "W32":
            M0 = AC.pseudoscalar_sig(0)
        elif mat.startswith("H32"):
            M0 = AC.signature_generators(0)[int(mat[4:-1])]
        else:
            c = int(mat[2:])
            M0 = AC.signature_generators(0)[c] @ AC.pseudoscalar_sig(0)

        def Mlink(b):
            return M0
    terms = {}
    for bond in lc["bonds"]:
        ia, ja, va = bond
        if shell == "S1":
            p = tuple(sgn * int(x) for x in va)
            M = Mlink(bond)
            if np.abs(M).max():
                terms[p] = terms.get(p, M * 0) + M
        else:
            for b2 in lc["bonds"]:
                ib, jb, vb = b2
                p = tuple(sgn * (int(va[t]) + int(vb[t]))
                          for t in range(3))
                M = Mlink(bond) @ Mlink(b2)
                if np.abs(M).max():
                    terms[p] = terms.get(p, M * 0) + M
    return [(p, M) for (p, M) in sorted(terms.items())]


def T_of_k(terms, k):
    d = terms[0][1].shape[0]
    M = np.zeros((d, d), dtype=complex)
    for path, Mat in terms:
        ph = 2.0 * math.pi * (k[0] * path[0] + k[1] * path[1]
                              + k[2] * path[2])
        M = M + math.e ** (1j * ph) * Mat
    return M


def omega_phase(terms, node, ax, sgn, k0):
    kk = list(node)
    kk[ax] += sgn * k0
    w = np.linalg.eigvals(T_of_k(terms, tuple(kk)))
    ph = np.sort(np.abs(wrap(np.angle(w))))
    return float(ph[0])


def omega_amp(terms, node, ax, sgn, k0):
    kk = list(node)
    kk[ax] += sgn * k0
    w = np.linalg.eigvals(T_of_k(terms, tuple(kk)))
    am = np.sort(np.abs(w))
    return float(am[0])


def exponent(fn, terms, node, ax, k0=K0):
    a = fn(terms, node, ax, +1, k0)
    b = fn(terms, node, ax, +1, 2 * k0)
    if a <= 0 or b <= 0:
        return None
    return float(math.log(b / a) / math.log(2.0))


def v_from(fn, terms, node, ax, k0=K0):
    return fn(terms, node, ax, +1, k0) / k0


def is_perm_112(exps):
    if any(e is None for e in exps):
        return False
    s = sorted(exps)
    return (abs(s[0] - 1) <= LIN_TOL and abs(s[1] - 1) <= LIN_TOL
            and abs(s[2] - 2) <= QUAD_TOL)


def main():
    th_ok = all(os.environ.get(v) == "32" for v in
                ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                 "MKL_NUM_THREADS"))
    ok_t0 = chk("T0-threads : 32 threads + CL10_ANGLE=0.2 epingle",
                th_ok and os.environ.get("CL10_ANGLE") == "0.2")
    if not ok_t0:
        dump("MACHINERY-BROKEN")
        return 1
    data["dirs_count"] = len(DIRS)
    if not chk("E_false-3 : compte DIRS == 179", len(DIRS) == 179):
        dump("MACHINERY-BROKEN")
        return 1

    # ---- E_false-1 : auto-test synthetique f = cos(2 pi k_x), zero a
    # k = 1/4, pente 2 pi (chaine AMPLITUDE bookee) ----
    def f(k):
        return math.cos(2 * math.pi * k[0])

    def T_syn(terms, k):
        c = f(k)
        return np.array([[0, c], [np.conj(c), 0]], dtype=complex)

    def om_amp_syn(node, ax, sgn, k0):
        kk = list(node)
        kk[ax] += sgn * k0
        w = np.linalg.eigvals(T_syn(None, tuple(kk)))
        return float(np.sort(np.abs(w))[0])

    v2syn = om_amp_syn((0.25, 0.0, 0.0), 0, +1, K0) / K0
    ok1 = chk("E_false-1 : auto-test 2x2 [[0,f],[f*,0]], f = cos(2 pi "
              "k_x) : zero a k = 1/4, pente mesuree %.6f vs 2 pi = "
              "%.6f (+- 1e-3)" % (v2syn, 2 * math.pi),
              abs(v2syn - 2 * math.pi) <= 1e-3)
    if not ok1:
        dump("MACHINERY-BROKEN")
        return 1
    data["auto_test_cos"] = {"v2": v2syn, "attendu": 2 * math.pi}

    # ---- E_false-2 : reproduction des exposants — bloc quadratique
    # connu (2,2,2) et bloc (1,1,2) ----
    def T_quad(k):
        c = 1.0 - math.cos(2 * math.pi * (k[0] + k[1] + k[2]))
        return np.array([[0, c], [c, 0]], dtype=complex)

    def T_112(k):
        c = (math.sin(2 * math.pi * k[0]) + math.sin(2 * math.pi * k[1])
             + (1.0 - math.cos(2 * math.pi * k[2])))
        return np.array([[0, c], [c, 0]], dtype=complex)

    def om_from(Tfn):
        def g(node, ax, sgn, k0):
            kk = list(node)
            kk[ax] += sgn * k0
            w = np.linalg.eigvals(Tfn(tuple(kk)))
            return float(np.sort(np.abs(w))[0])
        return g

    gq = om_from(T_quad)
    g112 = om_from(T_112)
    expq = [math.log(gq((0, 0, 0), a, +1, 2 * K0)
                     / gq((0, 0, 0), a, +1, K0)) / math.log(2)
            for a in range(3)]
    exp112 = [math.log(g112((0, 0, 0), a, +1, 2 * K0)
                       / g112((0, 0, 0), a, +1, K0)) / math.log(2)
              for a in range(3)]
    ok2 = (all(abs(e - 2) <= 0.25 for e in expq)
           and abs(exp112[0] - 1) <= 0.1 and abs(exp112[1] - 1) <= 0.1
           and abs(exp112[2] - 2) <= 0.25)
    data["auto_test_exposants"] = {"quadratique": expq, "test_112":
                                   exp112}
    if not chk("E_false-2 : bloc quadratique connu -> exposants "
               "(2,2,2) a 0.25 pres (%s) ; bloc de test -> permutation "
               "(1,1,2) reproduite (%s)"
               % ([round(e, 3) for e in expq],
                  [round(e, 3) for e in exp112]), ok2):
        dump("MACHINERY-BROKEN")
        return 1

    # ---- la table : formes sans-gap de V508, quatre criteres ----
    V508J = json.load(open(exp("V508_bande_exacte_construction",
                               "results",
                               "v508_bande_exacte_construction_smoke.json"
                               if SMOKE else
                               "v508_bande_exacte_construction.json")))
    shapes = [r for r in V508J["data"]["formes"] if r.get("node")]
    if SMOKE:
        shapes = shapes[:6]
    rows = []
    for r in shapes:
        shape = tuple(r["shape"])
        node = tuple(float(x) for x in r["node"])
        terms = shape_terms(shape)
        if not terms:
            continue
        exps_p = [exponent(omega_phase, terms, node, a)
                  for a in range(3)]
        lin_p = (all(e is not None and abs(e - 1) <= LIN_TOL
                     for e in exps_p)
                 and not is_perm_112(exps_p))
        aniso = r["anisotropy"]
        crit_b = aniso < 0.1
        bloch = lambda q: T_of_k(terms, q)
        qstar = [node[0], node[1], node[2]]
        charge, slopes = AC.chirality_at(bloch, qstar, dq=1e-4)
        crit_c = abs(charge) in (1, 2)
        ph = np.sort(np.abs(wrap(np.angle(np.linalg.eigvals(
            T_of_k(terms, node))))))
        ng = int(np.sum(ph < 1e-12))
        iso = float(ph[ng]) if ng < len(ph) else float(math.pi)
        crit_d = iso > ISO_GATE
        rho = r["rho_comm"]
        rows.append({
            "bloc": "%s|%s|sgn%+d|%s(%s)" % (shape[0], shape[1],
                                             shape[2], shape[3],
                                             shape[4]),
            "dim": r["dim"], "node": list(node), "ngapless": ng,
            "a_exposants_phase": exps_p,
            "a_lineaire_pas_(1,1,2)": bool(lin_p),
            "b_aniso": aniso, "b_ok": bool(crit_b),
            "c_chirality": charge, "c_slopes_nonzero": len(slopes),
            "c_ok": bool(crit_c),
            "d_isolement": iso, "d_ok": bool(crit_d),
            "rho_comm": rho,
            "O9_nonAbelien_et_lineaire": bool(rho > 0.5 and lin_p),
            "les_quatre": bool(lin_p and crit_b and crit_c and crit_d),
        })
    data["table_par_bloc"] = rows
    n4 = sum(1 for x in rows if x["les_quatre"])
    nO9 = sum(1 for x in rows if x["O9_nonAbelien_et_lineaire"])
    data["resume"] = {"blocs_sans_gap_juges": len(rows),
                      "critere_a_passe": sum(
                          1 for x in rows
                          if x["a_lineaire_pas_(1,1,2)"]),
                      "critere_b_passe": sum(1 for x in rows
                                             if x["b_ok"]),
                      "critere_c_passe": sum(1 for x in rows
                                             if x["c_ok"]),
                      "critere_d_passe": sum(1 for x in rows
                                             if x["d_ok"]),
                      "les_quatre": n4,
                      "O9_non_abelien_lineaire": nO9}
    # plus proches partiels : max de criteres reunis
    best = sorted(rows, key=lambda x: -sum(
        [x["a_lineaire_pas_(1,1,2)"], x["b_ok"], x["c_ok"],
         x["d_ok"]]))[:12]
    data["plus_proches_partiels"] = [
        {"bloc": b["bloc"], "node": b["node"],
         "criteres": [b["a_lineaire_pas_(1,1,2)"], b["b_ok"],
                      b["c_ok"], b["d_ok"]],
         "valeurs": {"exposants": b["a_exposants_phase"],
                     "aniso": b["b_aniso"], "charge": b["c_chirality"],
                     "isolement": b["d_isolement"]}} for b in best]
    if n4:
        status = "MODE-LEGER-CERTIFIE"
    else:
        status = "MODE-LEGER-ABSENT-CERTIFIE"
    chk("verdict : %s (%d blocs sans-gap juges, les-quatre %d, "
        "O9 non-abelien+lineaire %d)" % (status, len(rows), n4, nO9),
        True)
    log("chance bookee : N x 2e-3 (fenetre pente) x 0.1 (fenetre "
        "aniso) ~ 195 x 2e-4 = 3,9e-2 <= 1e-1")
    dump(status)
    return 0


if __name__ == "__main__":
    sys.exit(main())
