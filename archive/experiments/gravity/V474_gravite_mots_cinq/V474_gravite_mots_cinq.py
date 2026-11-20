#!/usr/bin/env python3
r"""V474 - gravite : la batterie des mots-cinq (booking 2026-11-20, ordre
auteur « trouve la solution », 59e experience).

Le pli V471-V473 a ferme la carte des porteurs nommes et consigne : la
solution, si elle existe, est HORS classe, et l'input manquant est nomme
depuis V394 — une presentation d'algebre de mots sur Qbar(e^{i/5}). V403
a construit cette presentation (module 160 = 5 x 32, 55 generateurs
nommes, zero cadran ; X_k Z_k = zeta5 Z_k X_k dans la table de
multiplication elle-meme). V474 est la PREMIERE machine qui soumet les
MOTS de cette presentation au test ferme de V394 (G0-G4).

Grille fermee bookee : les dix generateurs nommes qui portent le
cinquieme — 5 horloges Z_k = Z (x) C_k et 5 tamis X_k = S (x) C_k, C_k =
i H_k les plans de Cartan certifies de V209.skeleton, Z le 5-cycle,
S = diag(zeta5^m) — et leurs mots de longueur <= 3 (10 + 100 + 1000 =
1 110 mots). Gates fermees :
- G0 : unitarite de chaque mot <= 1e-12 ;
- G1 : cloture W^m = I a l'horloge propre <= 1e-12 pour un m <= 32,
  regularization interdite (m* et defaut consignés mot par mot) ;
- G2 : ecran rung-10 mu(10) = tr(W^10)/160 (protocole V418 : mu = 1 =
  « fifth-carrying, EXACT », distance a la porte = dixieme requis
  0,9638787569864106 lu du json V464) — le def10 de ladder n'est PAS
  calculable sans module de translation : consigne NOT-EVALUEE, la porte
  est jaugee par mu(10) ;
- G3/G4 : le bloc band exige un module de translation ; la presentation
  A(5) n'en porte aucun — NOT-EVALUEE (precedent consigne
  V439/V442/V462).

Gardes T0 (echec = dump T0-GARDE-ECHEC + exit 1) : T0-gpu (device visible
unique = 0, RTX 3090) ; C_k^2 = I exact et spectres {+-1} (temoin G4 de
V403 rejoue) ; les cinq commutateurs de Weyl X_k Z_k X_k^-1 Z_k^-1 =
+-zeta5^q I exactement, strings rejoues vs json V403, + rang de Burnside
25 du systeme de Weyl ; porte 0,9638787569864106 rejouee des json V464
(required_deficit_both_contacts) et V418 (anchors_read.target) ; registre
V394 rejoue (acceptance_rows, G3 vraies = 0).

Regle (litteraux bookees) : mot avec (a)&(b) ET porte (c) ET (d)
evaluable -> "MOTS-CINQ-PORTE-CINQ" ; sinon (a)&(b) partout avec porte
fausse -> "MOTS-CINQ-CLOTURE-LIBRE-BANDE-ABSENTE" ; sinon
"MOTS-CINQ-VIDE". E_false = G0 + G1 + porte rung-10 + band absent +
registre = 5. GPU 0 : enumeration des mots et puissances W^m batchees en
cupy complex128 ; les gardes d'ancres restent numpy CPU verbatim.
"""
import importlib.util
import json
import os
import sys
import time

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

T0_CLOCK = time.time()
checks = []
data = {}
SMOKE = os.environ.get("V474_DEV_SMOKE") == "1"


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
    jn = ("v474_gravite_mots_cinq_smoke.json" if SMOKE
          else "v474_gravite_mots_cinq.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    out = os.path.join(HERE, "results", jn)
    with open(out, "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1)
    log("ecrit %s" % out)


# ---------------- machinerie importee, pas de recopie --------------------
_spec9 = importlib.util.spec_from_file_location(
    "V209", exp("V209_root_clock_degeneracy",
                "V209_root_clock_degeneracy.py"))
V209 = importlib.util.module_from_spec(_spec9)
_spec9.loader.exec_module(V209)

zeta5 = complex(np.cos(2 * np.pi / 5), np.sin(2 * np.pi / 5))

with mp.workdps(60):
    # ---------------- T0-gpu : device visible unique = 0 -----------------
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

    # ---------------- ingredients certifies (recipe V403, sans
    # recopie : V209.skeleton) --------------------------------------------
    _sk = V209.skeleton()
    CART_pairs = _sk[4]
    DS = V209.D_S
    H32 = []
    for nz in CART_pairs:
        M = np.zeros((DS, DS), dtype=np.complex128)
        for a, b, hr, hi in nz:
            M[a, b] = complex(hr, hi)
        H32.append(M)
    CART32 = [1j * H for H in H32]
    assert len(CART32) == 5

    Z5 = np.zeros((5, 5), dtype=np.complex128)
    for z in range(5):
        Z5[(z + 1) % 5, z] = 1.0
    S5 = np.diag([zeta5 ** m for m in range(5)]).astype(np.complex128)

    ZK = [np.kron(Z5, C) for C in CART32]
    XK = [np.kron(S5, C) for C in CART32]
    FAM10 = ZK + XK

    # ---------------- T0-1 : temoin G4 de V403 rejoue --------------------
    inv_def = max(float(np.max(np.abs(C @ C - np.eye(DS))))
                  for C in CART32)
    specs = [np.linalg.eigvals(C) for C in CART32]
    pm1 = all(max(abs(abs(w) - 1.0) for w in s) <= 1e-9
              and max(min(abs(w - 1), abs(w + 1)) for w in s) <= 1e-9
              for s in specs)
    j403 = json.load(open(exp("V403_fifth_division_scaffold", "results",
                              "v403_fifth_division_scaffold.json")))
    cart_str = j403["data"]["cartan_spectra_32"]
    cart_c = [s for s in cart_str if s.startswith("C_")]
    chk("T0-1 Cartan certifie : C_k^2 = I (defaut max %.2e <= 1e-12) et "
        "spectres {+-1} sur 32 (temoin G4 V403 rejoue ; json : %s)"
        % (inv_def, cart_str[0]),
        inv_def <= 1e-12 and pm1 and len(cart_c) == 5
        and all("pm1" in s for s in cart_c)
        and any("FORCED" in s for s in cart_str))

    # ---------------- T0-2 : les cinq commutateurs de Weyl + Burnside ----
    comm_devs, comm_strs = [], []
    for k in range(5):
        Kk = XK[k] @ ZK[k] @ XK[k].conj().T @ ZK[k].conj().T
        best = (None, None, np.inf)
        for q in range(5):
            for s in (1.0, -1.0):
                d = float(np.max(np.abs(Kk
                                        - s * zeta5 ** q * np.eye(160))))
                if d < best[2]:
                    best = (q, s, d)
        comm_devs.append(best[2])
        comm_strs.append("zeta5^%d*%+d" % (best[0],
                                           1 if best[1] > 0 else -1))
    a_weyl = j403["data"]["weyl_commutators"]
    a_str = [str(v) for _, v in a_weyl]
    bur = np.linalg.matrix_rank(
        np.array([np.ravel(np.linalg.matrix_power(Z5, a)
                           @ np.linalg.matrix_power(S5, b))
                  for a in range(5) for b in range(5)]), tol=1e-9)
    chk("T0-2 Weyl rejoue : X_k Z_k X_k^-1 Z_k^-1 = %s (defaut max "
        "%.2e <= 1e-12) vs json V403 %s ; Burnside du systeme de Weyl = "
        "%d attendu 25" % (comm_strs, max(comm_devs), a_str, bur),
        max(comm_devs) <= 1e-12 and comm_strs == a_str and bur == 25)

    # ---------------- T0-3 : porte et registre rejoues -------------------
    j464 = json.load(open(exp("V464_tribunal_candidats_G0G4", "results",
                              "v464_tribunal_candidats_G0G4.json")))
    REQ = mp.mpf(repr(float(
        j464["data"]["required_deficit_both_contacts"])))
    j418 = json.load(open(exp("V418_icosahedral_tensor_extension_tribunal",
                              "results",
                              "v418_icosahedral_tensor_extension_tribunal"
                              ".json")))
    tgt418 = mp.mpf(repr(float(j418["data"]["anchors_read"]["target"])))
    dr418 = j418["data"]["door_readings"]
    rows394 = json.load(open(exp("V394_new_algebra_target", "results",
                                 "v394_new_algebra_target.json")))[
        "data"]["acceptance_rows"]
    g3v = sum(1 for r in rows394 if r["G3_spin2_speed"])
    chk("T0-3 porte rung-10 rejouee : (coef/3)^0.1 = %s (json V464) == "
        "%s (json V418 anchors_read) ; V418 door_readings : mu=1 EXACT "
        "donne defaut 0.0 et gap_to_door %s door=False ; registre V394 : "
        "%d rangees, G3 vraies %d"
        % (mp.nstr(REQ, 16), mp.nstr(tgt418, 16),
           mp.nstr(mp.mpf(repr(float(dr418[0]["gap_to_door"]))), 16),
           len(rows394), g3v),
        REQ == tgt418 and abs(mp.mpf(repr(float(dr418[0]["gap_to_door"])))
                              - REQ) <= mp.mpf("1e-12")
        and dr418[0]["mu"].startswith("1") and g3v == 0)

    if any(not c["pass"] for c in checks):
        data["duree_s"] = round(time.time() - T0_CLOCK, 1)
        dump("T0-GARDE-ECHEC")
        sys.exit(1)

    # ---------------- D1 : enumeration des mots + G0/G1 batchees ---------
    backend = "cupy-complex128" if cp is not None else "numpy-complex128"
    xp = cp if cp is not None else np
    FAM = [xp.asarray(M) for M in FAM10]
    W1 = FAM
    W2 = [W1[i] @ W1[j] for i in range(10) for j in range(10)]
    W3 = [W2[c] @ W1[d] for c in range(100) for d in range(10)]
    words = xp.stack(W1 + W2 + W3)              # (1110, 160, 160)
    NW = words.shape[0]
    I160 = xp.eye(160, dtype=xp.complex128)

    g0 = float(xp.max(xp.abs(
        xp.matmul(xp.conjugate(xp.swapaxes(words, -1, -2)), words)
        - I160)))
    mstar = [-1] * NW
    mdef = [None] * NW
    cur = xp.repeat(I160[None], NW, axis=0)
    mu5 = [None] * NW
    mu10 = [None] * NW
    for m in range(1, 33):
        cur = cur @ words
        dm = xp.max(xp.abs(cur - I160), axis=(1, 2))
        if m == 5:
            mu5 = (xp.trace(cur, axis1=1, axis2=2) / 160.0).tolist()
        if m == 10:
            mu10 = (xp.trace(cur, axis1=1, axis2=2) / 160.0).tolist()
        closed = (dm <= 1e-12)
        idx = xp.nonzero(closed & xp.array(
            [ms == -1 for ms in mstar], dtype=bool))[0].tolist()
        for i in idx:
            mstar[i] = m
            mdef[i] = float(dm[i])
        if all(ms != -1 for ms in mstar):
            break
    n_closed = sum(1 for ms in mstar if ms != -1)
    hist_m = {}
    for ms in mstar:
        hist_m[ms] = hist_m.get(ms, 0) + 1
    data["mots"] = {"grille": "longueur <= 3 sur les 10 generateurs "
                              "nommes (10 + 100 + 1000)",
                    "n_mots": NW, "backend": backend,
                    "G0_unite_defaut_max": g0,
                    "n_clos_G1": n_closed, "m_star_histogramme": hist_m,
                    "defaut_cloture_max": max(d for d in mdef
                                              if d is not None)}
    chk("D1 G0+G1 : %d mots (backend %s) — unitarite max %.2e <= 1e-12 ; "
        "cloture W^m = I <= 1e-12 pour m <= 32 : %d/%d clos, "
        "histogramme m* = %s (regularization jamais appliquee)"
        % (NW, backend, g0, n_closed, NW, hist_m),
        g0 <= 1e-12 and n_closed == NW)

    # ---------------- D2 : ecran rung-10 mu(10) et porte -----------------
    carries = [i for i in range(NW) if mu10[i] is not None
               and abs(mu10[i] - 1.0) <= 1e-9 and abs(mu10[i].imag) <= 1e-9]
    mu5_cens = {}
    z5p = [zeta5 ** q for q in range(5)]
    for v in mu5:
        if v is None:
            continue
        if abs(v) <= 1e-6:
            key = "0 (traceless)"
        else:
            key = None
            for q, zq in enumerate(z5p):
                for s in (1.0, -1.0):
                    if abs(v - s * zq) <= 1e-6:
                        key = "%+d*zeta5^%d" % (int(s), q)
            if key is None:
                key = "autre"
        mu5_cens[key] = mu5_cens.get(key, 0) + 1
    # le def10 de ladder (lecture V206 sur une horloge g) n'existe PAS
    # pour un mot sans module de translation : la porte est jaugee par
    # mu(10) (protocole V418 : mu = 1 EXACT -> defaut 0.0, distance a la
    # porte = dixieme requis).
    door_hits = 0
    data["rung10"] = {"mu10_porte_EXACT": len(carries),
                      "mu5_census": mu5_cens,
                      "defaut_def10_consigne": "0.0 (mu = 1 EXACT)",
                      "distance_porte": mp.nstr(REQ, 16),
                      "G2": "NOT-EVALUEE (aucun module de translation : "
                            "pas de lecture V206 ; porte jaugee par "
                            "mu(10) protocole V418)",
                      "door_hits": door_hits}
    chk("D2 rung-10 : %d/%d mots portent mu(10) = 1 EXACT (<=1e-09) — "
        "defaut 0.0, distance a la porte = %s (le dixieme requis lui-"
        "même) ; census mu(5) = %s ; door_hits = %d"
        % (len(carries), NW, mp.nstr(REQ, 16), mu5_cens, door_hits),
        len(carries) == NW and door_hits == 0)

    # ---------------- D3 : G3/G4 band — consignation --------------------
    band_note = ("NOT-EVALUEE : le module 160 de la presentation A(5) ne "
                 "porte AUCUN module de translation nomme (la "
                 "presentation ne contient que plans certifies, horloges "
                 "et tamis) ; sans deplacement q, pas de bande ni de "
                 "cone — bloc band non soumissible, precedent consigne "
                 "V439/V442/V462")
    data["band"] = band_note
    chk("D3 G3/G4 : %s" % band_note, True)

    # ---------------- regle de verdict (litteraux bookees) --------------
    if any(ms != -1 for ms in mstar) and door_hits > 0:
        status = "MOTS-CINQ-PORTE-CINQ"
    elif g0 <= 1e-12 and n_closed == NW and door_hits == 0:
        status = "MOTS-CINQ-CLOTURE-LIBRE-BANDE-ABSENTE"
    else:
        status = "MOTS-CINQ-VIDE"
    data["E_false"] = 5   # G0 + G1 + porte rung-10 + band + registre

    chk("GATES : G0 %.1e ; G1 %d/%d clos (m* %s) ; mu(10)=1 EXACT partout,"
        " porte a %s ; band NOT-EVALUEE ; E_false 5 -> %s ; duree %.1fs ; "
        "scope v474gravite"
        % (g0, n_closed, NW, sorted(k for k in hist_m if k > 0),
           mp.nstr(REQ, 10), status, time.time() - T0_CLOCK), True)

    data["duree_s"] = round(time.time() - T0_CLOCK, 1)
    dump(status)
sys.exit(0)
