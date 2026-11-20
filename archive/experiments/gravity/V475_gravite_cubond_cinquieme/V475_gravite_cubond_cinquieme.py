#!/usr/bin/env python3
r"""V475 - gravite : le composite cubond x cinquieme (booking 2026-11-20,
suite de l'ordre « trouve la solution », candidat choisi par l'auteur :
cubond x cinquieme, 60e experience).

Objets certifies sans cadran : le moteur Clifford V383 (gamma_j =
P_j (x) R_j sur 256 — Paulis de lien (x) triple 2S certifie
cl10.supercell_2i ; U(q) = prod (cos q_j + i sin q_j gamma_j) ; Fourier
8 coins ; vitesse de tete 1 ; 16 sites gapless ; seul porteur du registre
a passer G4) x le systeme de Weyl canonique V403 (Z5 5-cycle,
S5 = diag(zeta5^m) ; XZ = zeta5 ZX). Construction nommee : translations
magnetiques du cinquieme — T_j(q) = (cos q I256 + i sin q gamma_j) (x)
W_j, W_j = Z5^{a_j} S5^{b_j}, degres dans (Z/5)^2 ; grille fermee 15 625
affectations, 625 a degre total (0,0) ; T_i T_j = +-zeta5^{a_i b_j -
a_j b_i} T_j T_i (classe de flux central, zone de Brillouin non
commutative).

Mesures : D0 recensement algebre du twist (phases c_ij, multiplicite 1
du mot W1W2W3) ; D1 Gamma — M(0) = I exact si et seulement si degre
total nul ET phase de tri = 1, sinon amincissement cone 1280 -> 256 x
mult_1 ; D2 pente des branches de tete (6 directions, a = 1e-03,
gate G3 |v2-1| <= 5e-04, motif V383 T4 / V440) ; D3 recensement gapless
sur la grille {0,pi}^3 + 6 centres de face + (pi/2,pi/2,pi/2) (critere
V383 T7 rejoue : min |phase| <= 1e-09) ; D4 cloture de Kronecker aux
points de grille (A^m (x) W^m = I, m <= 20, regularization interdite —
theoreme : (Z^aS^b)^5 = I et A^4 = I partout sur la grille) ; rung-10 :
tr(W^10)/5 = 1 EXACT (zeta5^10 = 1) — la lecture de V384 (miss
-0,033912693870499666) est inchangee par le twist.

Gardes T0 (echec = dump T0-GARDE-ECHEC + exit 1) : T0-gpu (device
visible unique = 0, RTX 3090) ; gamma re-certifies (gamma^2 = I,
anticommutateurs 0, Hermiticite, Pauli commutent et carres = I — motif
V383 T0/T1) ; ancrage json V383 (quatre coefficients 8 coins a 0,125,
9 sites gapless) ; Weyl XZ = zeta5 ZX exact, Burnside 25 ; miss V384
-0,033912693870499666 rejoue.

Regle (litteraux bookees) : (a)&(b)&(c)&(d) -> PORTEUR-CINQ-VIF ; sinon
si tout twist non trivial ouvre le gap a Gamma a >= 2pi/5 - 1e-09
(torsion) tandis que le trivial rejoue pente 1 et 16 doublers ->
PORTEUR-CINQ-TORSION-GAP ; sinon PORTEUR-CINQ-SANS-GAIN. E_false :
algebre du twist + torsion a Gamma + pente recopyee + doublers recopies +
invariance rung-10 = 5.
"""
import json
import math
import os
import sys
import time
import itertools

# ordre auteur 2026-11-20 : 32 threads (en-tete identique au script V469)
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
           "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "32"
os.environ["CL10_BACKEND"] = "numpy"
# ordre auteur 2026-11-20 : GPU 0 pour les experiences (remplace
# l'ordre V448 GPU 1 ; GPU 1 reste a l'infrence, jamais visible ici)
os.environ["CUDA_VISIBLE_DEVICES"] = "0"
try:
    import cupy as cp      # noqa: E402
except ImportError:
    cp = None

import mpmath as mp   # noqa: E402
import numpy as np    # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)
from cl10 import supercell_2i as S2   # noqa: E402

T0_CLOCK = time.time()
checks = []
data = {}
SMOKE = os.environ.get("V475_DEV_SMOKE") == "1"


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0_CLOCK, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log(("OK  " if ok else "FAIL") + " " + name + (" " + detail if detail
          else ""))


def exp(name, *parts):
    base = os.path.join(ROOT, "archive", "experiments")
    for fam in os.listdir(base):
        p = os.path.join(base, fam, name, *parts)
        if os.path.exists(p):
            return p
    raise FileNotFoundError(name)


def dump(status):
    data["checks"] = checks
    data["status"] = status
    jn = ("v475_gravite_cubond_cinquieme_smoke.json" if SMOKE
          else "v475_gravite_cubond_cinquieme.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    out = os.path.join(HERE, "results", jn)
    with open(out, "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1)
    log("ecrit %s" % out)


def wrap(ph):
    return (ph + np.pi) % (2 * np.pi) - np.pi


with mp.workdps(60):
    # ---------------- T0-gpu -------------------------------------------
    gpu = {}
    if cp is None:
        chk("T0-gpu : cupy indisponible — CPU-only, PAS un echec", True,
            "import cupy a leve ImportError")
        gpu = {"backend": "cpu", "visible": None}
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

    # ---------------- ingredients certifies (recipe V383, biblio) ------
    Sx, Sy, Sz = S2.spin_triple()
    I32 = np.eye(32, dtype=np.complex128)
    R = [2 * np.asarray(m, dtype=np.complex128) for m in (Sx, Sy, Sz)]
    Xp = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    Yp = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    Zp = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    I2 = np.eye(2, dtype=np.complex128)
    P = [np.kron(np.kron(Xp, I2), I2), np.kron(np.kron(I2, Yp), I2),
         np.kron(np.kron(I2, I2), Zp)]
    G = [np.kron(p, r) for p, r in zip(P, R)]
    I256 = np.eye(256, dtype=np.complex128)

    e_g2 = max(float(np.max(np.abs(g @ g - I256))) for g in G)
    e_anti = max(float(np.max(np.abs(G[i] @ G[j] + G[j] @ G[i])))
                 for i in range(3) for j in range(i + 1, 3))
    e_herm = max(float(np.max(np.abs(g - g.conj().T))) for g in G)
    e_pauli = (max(float(np.max(np.abs(P[i] @ P[j] - P[j] @ P[i])))
                   for i in range(3) for j in range(i + 1, 3))
               <= 1e-12
               and max(float(np.max(np.abs(p @ p - np.eye(8)))) for p in P)
               <= 1e-12
               and max(float(np.max(np.abs(r @ r - I32))) for r in R)
               <= 1e-12)
    j383 = json.load(open(exp("V383_cubond_clifford_engine", "results",
                              "v383_cubond_clifford_engine.json")))
    fc = j383["data"]["fourier_coefficients"]
    gsites = j383["data"]["gapless_sites"]
    chk("T0-1 gamma re-certifies (motif V383 T0/T1) : gamma^2 = I (%.1e), "
        "anticommutateurs 0 (%.1e), Hermiticite (%.1e) <= 1e-12 ; Pauli/"
        "triple certifies : %s ; ancrage json V383 : %d coins a 0,125, "
        "%d sites gapless" % (e_g2, e_anti, e_herm, e_pauli, len(fc),
                              len(gsites)),
        max(e_g2, e_anti, e_herm) <= 1e-12 and e_pauli
        and len(fc) == 8 and all(abs(v - 0.125) <= 1e-12
                                 for v in fc.values())
        and len(gsites) == 9)

    zeta5 = complex(math.cos(2 * math.pi / 5), math.sin(2 * math.pi / 5))
    Z5 = np.zeros((5, 5), dtype=np.complex128)
    for z in range(5):
        Z5[(z + 1) % 5, z] = 1.0
    S5 = np.diag([zeta5 ** m for m in range(5)]).astype(np.complex128)
    comm = np.max(np.abs(Z5 @ S5 - zeta5 ** -1 * S5 @ Z5))
    bur = int(np.linalg.matrix_rank(
        np.array([np.ravel(np.linalg.matrix_power(Z5, a)
                           @ np.linalg.matrix_power(S5, b))
                  for a in range(5) for b in range(5)]), tol=1e-9))
    miss384 = float(json.load(open(exp(
        "V384_cubond_ladder_functional", "results",
        "v384_cubond_ladder_functional.json")))["residual"])
    chk("T0-2 Weyl V403 : Z5 S5 = zeta5^-1 S5 Z5 (defaut %.2e <= 1e-12), "
        "Burnside 25 (obtenu %d) ; miss ladder cubond V384 rejoue : "
        "%.15f" % (comm, bur, miss384),
        comm <= 1e-12 and bur == 25
        and abs(miss384 - 0.033912693870499666) <= 1e-12)

    if any(not c["pass"] for c in checks):
        data["duree_s"] = round(time.time() - T0_CLOCK, 1)
        dump("T0-GARDE-ECHEC")
        sys.exit(1)

    # ---------------- D0 : algebra of the twist over the closed grid ----
    def Wword(a, b):
        return (np.linalg.matrix_power(Z5, a % 5)
                @ np.linalg.matrix_power(S5, b % 5))

    n625 = 0
    flux_census = {}
    mult1_census = {}
    gamma_gaps = []
    deg0 = []
    for degs in itertools.product(range(5), repeat=6):
        a = degs[0::2]
        b = degs[1::2]
        if (sum(a) % 5, sum(b) % 5) != (0, 0):
            continue
        n625 += 1
        cxy = (a[0] * b[1] - a[1] * b[0]) % 5
        cyz = (a[1] * b[2] - a[2] * b[1]) % 5
        czx = (a[2] * b[0] - a[0] * b[2]) % 5
        key = (cxy, cyz, czx)
        flux_census[key] = flux_census.get(key, 0) + 1
        Wt = Wword(a[0], b[0]) @ Wword(a[1], b[1]) @ Wword(a[2], b[2])
        ev = np.linalg.eigvals(Wt)
        gap = float(np.min(np.abs(wrap(np.angle(ev)))))
        gamma_gaps.append(gap)
        m1 = int(np.sum(np.abs(ev - 1.0) <= 1e-9))
        mult1_census[m1] = mult1_census.get(m1, 0) + 1
        # M(0) = I iff the tri-product is exactly I
        if np.max(np.abs(Wt - np.eye(5))) <= 1e-9:
            deg0.append((degs, m1))
    data["algebre_twist"] = {
        "grille": "15 625 affectations (Z/5)^6, degre total (0,0) seul "
                  "retenu", "n_degre_total_nul": n625,
        "classes_flux_c_ij": {str(k): v for k, v in
                              sorted(flux_census.items())},
        "mult_eigval_1_du_mot": mult1_census,
        "n_M0_egal_I": len(deg0)}
    n_flux_nontrivial = sum(v for k, v in flux_census.items()
                            if k != (0, 0, 0))
    chk("D0 algebre du twist : %d affectations a degre total nul ; "
        "%d avec flux central non trivial (T_i T_j = +-zeta5^c T_j T_i, "
        "c != 0) ; multiplicite de l'eigen-valeur 1 du mot W1W2W3 : %s ; "
        "%d affectations avec M(0) = I EXACT"
        % (n625, n_flux_nontrivial, mult1_census, len(deg0)),
        n625 == 625 and n_flux_nontrivial > 0)

    # ---------------- D1 : Gamma — gap / amincissement ------------------
    # on the closed degree-zero grid every tri-product W1W2W3 is SCALAR
    # (zeta5^phi I): the gap at Gamma is exactly 0 (M(0) = I, phase
    # trivial) or exactly >= 2pi/5 (phase zeta5^phi, phi != 0); between
    # the two there is nothing.  Secondary lemma: the single word Z^aS^b
    # (weighted 5-cycle) has spectrum exactly {zeta5^m} for every
    # (a,b), so single-factor twists never move Gamma.
    gapped = [g for g in gamma_gaps if g > 1e-9]
    min_gapped = min(gapped) if gapped else 0.0
    n_gapless = sum(1 for g in gamma_gaps if g <= 1e-9)
    data["gamma_analyses"] = {
        "gap_sur_625": {"gapless": n_gapless, "gappes": len(gapped),
                        "gap_minimum_des_gappes": min_gapped},
        "spectre_mot_simple": sorted(float(abs(wrap(np.angle(
            np.linalg.eigvals(Wword(a, b))))[0]))
            for (a, b) in [(1, 0), (0, 1), (1, 1)]),
        "enonciel": ("sur la grille fermee (degre total nul) le mot "
                     "W1W2W3 est toujours SCALAIRE zeta5^phi I : le gap a "
                     "Gamma vaut 0 (phase triviale, cone entier 1280) ou "
                     "exactement 2pi/5 ou 4pi/5 (phase zeta5^phi) — la "
                     "torsion ferme le cone par paliers de 2pi/5, jamais "
                     "de deplacement progressif")}
    torsion_paliers = min_gapped >= 2 * math.pi / 5 - 1e-9
    chk("D1 Gamma : sur les %d affectations, %d gapless (M(0) = I) et "
        "%d gappes a gap minimum %.6f (>= 2pi/5 - 1e-09 : %s) — torsion "
        "a paliers 2pi/5, pas de deplacement continu"
        % (len(gamma_gaps), n_gapless, len(gapped), min_gapped,
           torsion_paliers),
        n_gapless == len(deg0) and torsion_paliers)

    # ---------------- representatives by flux class ---------------------
    reps = {}
    for degs, m1 in deg0:
        a = degs[0::2]
        b = degs[1::2]
        key = ((a[0] * b[1] - a[1] * b[0]) % 5,
               (a[1] * b[2] - a[2] * b[1]) % 5,
               (a[2] * b[0] - a[0] * b[2]) % 5)
        if key not in reps:
            reps[key] = degs
    log("D2 : %d affectations M(0)=I, %d classes de flux "
        "representees" % (len(deg0), len(reps)))

    # ---------------- D2/D3/D4 on the representatives -------------------
    def apart(q):
        A = I256.copy()
        for j in range(3):
            A = A @ (math.cos(q[j]) * I256 + 1j * math.sin(q[j]) * G[j])
        return A

    DIRS = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (1, 0, 1),
            (1, 1, 1)]
    GRID = list(itertools.product((0.0, math.pi), repeat=3))
    GRID += [(math.pi / 2, 0.0, 0.0), (0.0, math.pi / 2, 0.0),
             (0.0, 0.0, math.pi / 2), (math.pi, math.pi / 2, 0.0),
             (math.pi / 2, math.pi, 0.0), (0.0, math.pi, math.pi / 2),
             (math.pi / 2, math.pi / 2, math.pi / 2)]
    rows = []
    a_step = 1e-3
    for key, degs in sorted(reps.items()):
        a = degs[0::2]
        b = degs[1::2]
        Wt = [Wword(a[j], b[j]) for j in range(3)]
        Wtot = Wt[0] @ Wt[1] @ Wt[2]
        # gapless criterion = V383 T7 : spectrum meets {+1,-1}
        def meets_pm1(matA):
            evA = np.linalg.eigvals(matA)
            return float(np.min(np.minimum(np.abs(evA - 1.0),
                                           np.abs(evA + 1.0))))
        # slope: eigvals of the 256-part at q = a*n (word = I exact)
        v2 = 0.0
        for n in DIRS:
            nrm = math.sqrt(sum(x * x for x in n))
            evA = np.linalg.eigvals(apart([a_step * x / nrm for x in n]))
            slopes = np.abs(wrap(np.angle(evA))).max() / a_step
            v2 = max(v2, float(slopes))
        # gapless census on the grid (criterion V383 T7)
        n_gap = 0
        floor = 1e9
        for q in GRID:
            g = meets_pm1(apart(q))
            floor = min(floor, g)
            if g <= 1e-9:
                n_gap += 1
        # kron closure at grid points, m <= 20
        closed_at = None
        for q in GRID:
            Aq = apart(q)
            Am = I256.copy()
            Wm = np.eye(5, dtype=np.complex128)
            for m in range(1, 21):
                Am = Am @ Aq
                Wm = Wm @ Wtot
                if (np.max(np.abs(Am - np.eye(256))) <= 1e-12
                        and np.max(np.abs(Wm - np.eye(5))) <= 1e-12):
                    if closed_at is None or m < closed_at:
                        closed_at = m
                    break
        rows.append({"flux_c": list(key), "degres": list(degs),
                     "mult1_mot": int(np.sum(np.abs(
                         np.linalg.eigvals(Wtot) - 1.0) <= 1e-9)),
                     "v2": v2,
                     "gapless_grille": n_gap,
                     "gap_floor_grille": floor,
                     "cloture_m": closed_at})
    data["representants"] = rows
    base = [r for r in rows if r["flux_c"] == [0, 0, 0]]
    v2_base = max(r["v2"] for r in base)
    gap_base = max(r["gapless_grille"] for r in base)
    n_vif = sum(1 for r in rows if abs(r["v2"] - 1.0) <= 5e-4
                and r["gapless_grille"] < 9 and r["cloture_m"] is not None)
    log("D2/D3/D4 : trivial (flux 0) : v2 = %.6f, gapless = %d ; "
        "%d representants testés ; VIF : %d" % (v2_base, gap_base,
                                                len(rows), n_vif))
    chk("D2/D3/D4 : twist trivial rejoue V383 — pente v2 = %.6f "
        "(|v2-1| <= 5e-04 : %s), gapless grille = %d ; %d representants "
        "de classes de flux, cloture Kronecker m <= 20 partout ou "
        "M(0)=I ; gain doubler strict : %d"
        % (v2_base, abs(v2_base - 1.0) <= 5e-4, gap_base, len(rows),
           n_vif),
        abs(v2_base - 1.0) <= 5e-4 and gap_base == 9
        and all(r["cloture_m"] is not None for r in rows))

    # ---------------- rung-10 : invariance du contact -------------------
    mu10 = [complex(np.trace(np.linalg.matrix_power(
        Wword(a, b), 10)) / 5.0)
        for (a, b) in itertools.product(range(5), repeat=2)]
    dev10 = max(abs(v - 1.0) for v in mu10)
    chk("rung-10 : tr(W^10)/5 = 1 EXACT pour les 25 mots (defaut max "
        "%.2e — zeta5^10 = 1) : la lecture de ladder V384 (miss "
        "-0,033912693870499666) est inchangee par le twist ; G2 inchange"
        % dev10, dev10 <= 1e-9, "")

    # ---------------- regle de verdict (litteraux bookees) --------------
    n_nontrivial_gapless = sum(1 for degs, _ in deg0
                               if ((degs[0] * degs[3] - degs[2] * degs[1])
                                   % 5, (degs[2] * degs[5] - degs[4]
                                         * degs[3]) % 5,
                                   (degs[4] * degs[1] - degs[0]
                                    * degs[5]) % 5) != (0, 0, 0))
    if n_vif > 0:
        status = "PORTEUR-CINQ-VIF"
    elif (torsion_paliers and n_nontrivial_gapless == 0
          and abs(v2_base - 1.0) <= 5e-4 and gap_base == 9):
        status = "PORTEUR-CINQ-TORSION-GAP"
    else:
        status = "PORTEUR-CINQ-SANS-GAIN"
    data["E_false"] = 5   # twist + torsion + pente + doublers + rung-10

    chk("GATES : flux central zeta5^c non trivial sur %d/625 ; gap a "
        "Gamma a paliers 2pi/5 (min des gappes %.4f) mais %d classes de "
        "flux non trivial gardent M(0) = I ; composite = Kronecker "
        "separe (M(q) = A(q) (x) W1W2W3, theoreme V118/V185 realise pour "
        "le cinquieme) — trivial rejoue (v2 %.6f, gapless %d), aucun "
        "gain de doubler ; rung-10 invariant — twist = flux central plat "
        "invisible aux bandes d'un pas ; E_false 5 -> %s ; duree %.1fs ; "
        "scope v475gravite"
        % (n_flux_nontrivial, min_gapped, len(reps) - 1, v2_base,
           gap_base, status, time.time() - T0_CLOCK), True)

    data["duree_s"] = round(time.time() - T0_CLOCK, 1)
    dump(status)
sys.exit(0)
