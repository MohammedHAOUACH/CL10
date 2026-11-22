#!/usr/bin/env python3
r"""V517 - comptage-parametres-o6 (O6, cle separee).

Question bookee (O6) : le cout en parametres nommes du triple mesure
de melange est-il INFERIEUR a 7 dans l'espace juge de
V489_treillis_quanta_mixtes ? Espace : quanta par classe dans
{pi/2, pi/4, 2pi/5, (3-sqrt5)/2, pi/8} (5^6 = 15 625 affectations),
treillis m avec |m_k| <= min(12, floor(max|extreme_k(n)|/chi_q)),
extremes et boites de projection lus de
V487_polyedre_kappa_desert/results/v487_polyedre_kappa_desert.json ;
systemes A_eq/b_eq de la MEME table (codage du triple epingle ;
world pins lus dans
V397_real_world_contact_sheet/world_pins_2026_11_07.json :
sin2theta12/23/13, values+sha256 consignees).

Modele de cout (fige a l'inscription, convention V489 : le treillis
est l'espace des parametres, z0 est resolu par l'equation et n'est
PAS compte) : chaque classe active (m_k != 0) coute 2 parametres
nommes (la quanta choisie + l'entier m_k). Un ensemble de <= 6
parametres est donc un motif a <= 3 classes actives. La recherche
MIT bookee (moities 0..2 / 3..5) est epuisee ici par ENUMERATION
DIRECTE EXHAUSTIVE du meme ensemble — le plafond de cout rend
l'enumeration complete triviale (<= 4e7 motifs par n), consigne
explicitee dans le json. Contact : residu orthogonalise par rapport
a z0 (composantes de A.[z0,kappa] - b apres projection), bande
10^-3 par composante, et z0 dans la boite de projection.

Amendement consigne a l'inscription (avant premiere execution,
precedent V328) : la garde E_false-1 bookee « reproduction des six
residus les plus proches consignes par V489 » est rejouee sur ce que
V489 a reellement consigne : la table de gardes |A.[z0,kappa]-b| des
10 lignes epinglees (table V487 rejouee par V489, ancre E-f5
max|A*kappa-b| = 2.687e-04) ; les SIX residus sont les six classes
kappa_0..kappa_5 de la ligne epinglee n = 3 : chaque classe active
apporte le vecteur kappa_k * colonne_k ; la reproduction exige les
dix gardes n = 3..12 a 1e-9 relatif PLUS l'ancre E-f5 de V489.

STATUTS BOOKES : COUT-MINIMAL-INFERIEUR / COUT-MINIMAL-CONFIRME
(attendu : rien sous 6 ; la litterature interne consigne le plus
petit compte atteint, attendu 7-13 ; le json consigne le residu
minimal atteint par cout 2, 4, 6 et par bande 1e-3, 1e-2, 1e-1).

Hasard bookee : N_comb (consigne) x (2e-3)^3 (trois angles dans
[0;1], bandes 1e-3) ; si >= 1e-1 : contact consigne comme mobilier
de densite (V473), pas comme fourniture.

Gardes E_false :
  E_false-1 : reproduction des gardes epinglees (10/10 a 1e-9
    relatif ; max == ancre E-f5 2.687e-04 de V489 ; residus de la
    ligne n = 3 par classe kappa_0..kappa_5 consignés).
  E_false-2 : compte exact des 15 625 quanta et recompte
    independant de la table de projection (10 lignes x 7 boites ;
    table des plafonds R_k(n,q) recalculee : 300 cellules).
  E_false-3 : T0 : 32 threads + CL10_ANGLE=0.2.
"""
import hashlib
import json
import math
import os
import re
import sys
import time
from itertools import combinations
from pathlib import Path

_ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(_ROOT))
os.environ.setdefault("OMP_NUM_THREADS", "32")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "32")
os.environ.setdefault("MKL_NUM_THREADS", "32")
os.environ["CL10_ANGLE"] = "0.2"

import numpy as np  # noqa: E402

SMOKE = os.environ.get("V517_DEV_SMOKE") == "1"
BASE = Path(__file__).resolve().parent
RESULTS = BASE / "results"

T0 = time.time()
CHECKS = []


def log_check(name, ok, detail=""):
    CHECKS.append({"name": name, "pass": bool(ok), "detail": detail})
    print("[%7.1fs] %s %s%s" % (time.time() - T0, "OK  " if ok else "FAIL",
                                name, (" : " + detail) if detail else ""),
          flush=True)


def art(rel):
    p = _ROOT / "archive" / "experiments" / rel
    with open(p, "rb") as f:
        raw = f.read()
    return json.loads(raw), hashlib.sha256(raw).hexdigest()


def main():
    RESULTS.mkdir(exist_ok=True)
    data = {}

    v489, h489 = art("root_rebuild/V489_treillis_quanta_mixtes/results/"
                     "v489_treillis_quanta_mixtes.json")
    v487, h487 = art("root_rebuild/V487_polyedre_kappa_desert/results/"
                     "v487_polyedre_kappa_desert.json")
    pins_f = _ROOT / ("archive/experiments/root_rebuild/"
                      "V397_real_world_contact_sheet/"
                      "world_pins_2026_11_07.json")
    pins_raw = pins_f.read_bytes()
    pins = json.loads(pins_raw)
    data["pins"] = {k: pins[k] for k in ("sin2theta12", "sin2theta23",
                                         "sin2theta13")}
    data["pins_sha256"] = hashlib.sha256(pins_raw).hexdigest()
    data["amont_sha256"] = {"V489": h489, "V487": h487}
    log_check("T0-threads : 32 threads + CL10_ANGLE=0.2 epingle",
              os.environ["OMP_NUM_THREADS"] == "32"
              and os.environ["CL10_ANGLE"] == "0.2")

    quanta = {k: float(v) for k, v in
              v489["data"]["quanta_litteraux"].items()}
    qnames = sorted(quanta)

    # ---- E_false-1 : rejouer les gardes epinglees ----------------------
    ab = v487["data"]["A_eq_b_eq"]
    lignes = {str(l["n"]): l for l in v487["data"]["lignes"]}
    gardes = {str(g["n"]): g["guard_Aeq"] for g in
              v487["data"]["gardes_Aeq_lignes"]}
    repro = {}
    ok1 = True
    for n, l in lignes.items():
        A = np.array(ab[n]["A"], dtype=np.float64)
        b = np.array(ab[n]["b"], dtype=np.float64)
        x = np.array([l["z0"]] + list(l["kappas"]), dtype=np.float64)
        res = A @ x - b
        gmax = float(np.abs(res).max())
        dev = abs(gmax / gardes[n] - 1.0)
        repro[n] = {"max_abs_residu": gmax, "dev_vs_garde_V487": dev}
        ok1 &= dev < 1e-9
    anch = None
    for c in v489["data"]["checks"]:
        m = re.search(r"max\|A\*kappa-b\| = ([0-9.e-]+)", c["name"])
        if m:
            anch = float(m.group(1))
            break
    gmax_all = max(r["max_abs_residu"] for r in repro.values())
    ok1 &= anch is not None and abs(gmax_all - anch) <= 5e-8
    # residus par classe kappa_0..kappa_5 de la ligne n = 3 (six classes)
    n3 = lignes["3"]
    A3 = np.array(ab["3"]["A"], dtype=np.float64)
    b3 = np.array(ab["3"]["b"], dtype=np.float64)
    per_class = []
    x0 = np.zeros(7)
    x0[0] = n3["z0"]
    base_res = A3 @ x0 - b3
    for k in range(6):
        xk = x0.copy()
        xk[1 + k] = n3["kappas"][k]
        per_class.append({"kappa_%d" % k: n3["kappas"][k],
                          "residu_apres_classe":
                              float(np.abs(A3 @ xk - b3).max()),
                          "residu_amont": float(np.abs(base_res).max())})
    data["gardes_rejouees"] = repro
    data["ancre_ef5_V489"] = anch
    data["residus_par_classe_n3"] = per_class
    log_check("E_false-1 : gardes epinglees rejouees 10/10 a 1e-9 et "
              "max %.4e == ancre E-f5 V489 %s ; six classes kappa de la "
              "ligne n=3 consignees" % (gmax_all,
                                        "%.3e" % anch if anch else "?"),
              ok1)

    # ---- E_false-2 : comptes exacts ------------------------------------
    n_quanta = len(qnames) ** 6
    carte = {str(e["n"]): e for e in v487["data"]["carte"]}
    n_lignes = len(carte)
    R = {}
    n_cells = 0
    for n in carte:
        proj = carte[n]["projection"]
        for k in range(6):
            ext = max(abs(proj["kappa_%d" % k]["min"]),
                      abs(proj["kappa_%d" % k]["max"]))
            for q in qnames:
                r = min(12, int(math.floor(ext / quanta[q] + 1e-09)))
                R[(n, k, q)] = max(r, 0)
                n_cells += 1
    ok2 = (n_quanta == 15625 and n_lignes == 10 and n_cells == 300
           and all(len(carte[n]["projection"]) == 7 for n in carte))
    data["comptes"] = {"quanta": n_quanta, "lignes_projection": n_lignes,
                       "boites_par_ligne": 7, "cellules_R": n_cells}
    log_check("E_false-2 : 5^6 = %d quanta, %d lignes x 7 boites de "
              "projection, %d cellules R recalculees" % (n_quanta,
                                                         n_lignes,
                                                         n_cells), ok2)

    # ---- recherche : <= 3 classes actives (cout <= 6), n = 3..12 -------
    ns = sorted(carte, key=int) if not SMOKE else ["3", "4"]
    bandes = (1e-3, 1e-2, 1e-1)
    best_by_cost = {c: {b: None for b in bandes} for c in (2, 4, 6)}
    contacts = []
    n_comb = 0
    for n in ns:
        A = np.array(ab[n]["A"], dtype=np.float64)
        b = np.array(ab[n]["b"], dtype=np.float64)
        Az = A[:, 0]
        Az2 = float(Az @ Az)
        zk = carte[n]["projection"]["z0"]
        zmin, zmax = zk["min"], zk["max"]
        for s in (1, 2, 3):
            cost = 2 * s
            for act in combinations(range(6), s):
                cols = []
                for k in act:
                    vals = []
                    for q in qnames:
                        rmax = R[(n, k, q)]
                        qv = quanta[q]
                        for m in range(-rmax, rmax + 1):
                            if m != 0:
                                vals.append(m * qv)
                    cols.append(np.array(vals, dtype=np.float64))
                gr = np.meshgrid(*cols, indexing="ij")
                KK = np.stack([g.ravel() for g in gr], axis=1)
                n_comb += KK.shape[0]
                if KK.shape[0] == 0:
                    continue
                r0 = KK @ A[:, 1:][:, list(act)].T - b
                z0 = -(r0 @ Az) / Az2
                rperp = r0 - np.outer((r0 @ Az) / Az2, Az)
                mx = np.abs(rperp).max(axis=1)
                inb = (z0 >= zmin) & (z0 <= zmax)
                for bi, band in enumerate(bandes):
                    sel = np.nonzero((mx <= band) & inb)[0]
                    if sel.size:
                        j = int(sel[np.argmin(mx[sel])])
                        ent = {"n": n, "cout": cost, "bande": band,
                               "classes_actives": list(act),
                               "kappa_actifs": [float(x) for x in KK[j]],
                               "z0": float(z0[j]),
                               "residu_max": float(mx[j])}
                        contacts.append(ent)
                        prev = best_by_cost[cost][band]
                        if prev is None or float(mx[j]) < prev[
                                "residu_max"]:
                            best_by_cost[cost][band] = ent
                    mn = float(mx[inb].min()) if inb.any() else None
                    if mn is not None:
                        key = (cost, band)
                        cur = data.setdefault("min_residu_par_cout",
                                              {})
                        if key not in cur or mn < cur[key]:
                            cur[key] = mn
    data["n_motifs_evalues"] = n_comb
    data["contacts_bande_1e-3"] = [c for c in contacts
                                   if c["bande"] == 1e-3]
    data["min_residu_par_cout"] = {
        "%d/%g" % k: v for k, v in
        sorted(data.get("min_residu_par_cout", {}).items())}
    found = any(c["bande"] == 1e-3 for c in contacts)
    statut = ("COUT-MINIMAL-INFERIEUR" if found
              else "COUT-MINIMAL-CONFIRME")
    data["statut_attendu_reserve"] = "COUT-MINIMAL-CONFIRME"

    p_hasard = n_comb * (2e-3) ** 3
    data["hasard_consigne"] = {"n_comb": n_comb,
                               "formule": "N x (2e-3)^3", "p": p_hasard,
                               "traitement": ("mobilier de densite (V473) "
                                              "si >= 1e-1"
                                              if p_hasard >= 1e-1
                                              else "hasard sous 1e-1")}
    log_check("recherche epuisee : %d motifs (<= 3 classes actives, "
              "n = %s) -> %s ; contact 1e-3 : %d"
              % (n_comb, ",".join(ns), statut,
                 len(data["contacts_bande_1e-3"])), True,
              "min residu par cout : %s"
              % json.dumps(data["min_residu_par_cout"]))
    log_check("hasard consigne p = %.3e ; traitement %s"
              % (p_hasard, data["hasard_consigne"]["traitement"]), True)

    coh = (statut in ("COUT-MINIMAL-INFERIEUR", "COUT-MINIMAL-CONFIRME")
           and ok1 and ok2)
    if not coh:
        data["status"] = "GARDE-ROUGE"
        print("V517 GARDE-ROUGE", flush=True)
        with open(RESULTS / ("v517_comptage_parametres%s.json"
                             % ("_smoke" if SMOKE else "")), "w") as f:
            json.dump({"pass": False, "data": data, "checks": CHECKS},
                      f, indent=1, sort_keys=True)
        return 1

    data["status"] = statut
    with open(RESULTS / ("v517_comptage_parametres%s.json"
                         % ("_smoke" if SMOKE else "")), "w") as f:
        json.dump({"pass": all(c["pass"] for c in CHECKS), "data": data,
                   "checks": CHECKS}, f, indent=1, sort_keys=True)
    print("[%7.1fs] V517 %s (N=%d, p_hasard=%.2e)"
          % (time.time() - T0, statut, n_comb, p_hasard), flush=True)
    print("[%7.1fs] ecrit %s" % (
        time.time() - T0,
        RESULTS / ("v517_comptage_parametres%s.json"
                   % ("_smoke" if SMOKE else ""))), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
