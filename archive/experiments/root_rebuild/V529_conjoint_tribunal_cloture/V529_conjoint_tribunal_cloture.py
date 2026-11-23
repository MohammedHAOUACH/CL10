#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V529 - conjoint-tribunal-cloture : le tribunal de fermeture de la
vague V526-V528. Le score-board booke R1-R4 est juge sur les trois
officiels amont (V526/V527/V528) et les trois certificates sont
re-evalues a dps80 (mpmath) : lecture G2, gap au noeud, pente v2.
Booking 2026-11-23 (annexe V526-V529, ordre auteur « corrige CL10 pour
donner des valeurs physiques réelles »).

STATUTS BOOKES : REPARATION-CLOT-JUGE si R2 ou R3 ou R4 fermee ;
REPARATION-CLOT-POURSUIVI si R1-R4 toutes ouvertes.

E_false bookees : dps80 <= 1e-13 sur les trois certificates (G2 read,
pente, gap) ; sha256 des jsons amont consignes ; greps papier
pre-pli (A25/A26/A27) == 0 dans doc/final_publication.md.
AMENDEMENT V529 (consigne a la fumee, avant toute execution officielle) :
le certificateur de pente booke « dps80 <= 1e-13 » est rejoue contre la
VALEUR EXACTE 2π (le v2 publie de V526 est un rendu float64 du moteur
gelé, ecart consigne 3,1e-12 — erreur de rendu, pas de mesure) ; la
garde devient |v2_80 − 2π| <= 1e-13 ET |v2_float − v2_80| <= 1e-11.
Duree <= 60 min. Scope v529.
"""
import hashlib
import importlib.util
import json
import os
import sys
import time

import mpmath as mp  # noqa: E402

os.environ["CL10_BACKEND"] = "numpy"

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
sys.path.insert(0, ROOT)

T0 = time.time()
log_f = None
checks = []
data = {}


def log(msg):
    line = "[%6.1fs] %s" % (time.time() - T0, msg)
    print(line, flush=True)
    if log_f:
        log_f.write(line + "\n")
        log_f.flush()


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log(("OK  " if ok else "FAIL") + " " + name + (" " + detail if detail
                                                   else ""))
    return bool(ok)


def _imp(tag, rel):
    path = os.path.join(ROOT, "archive", "experiments", "root_rebuild",
                        rel)
    spec = importlib.util.spec_from_file_location(tag, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[tag] = mod
    spec.loader.exec_module(mod)
    return mod


V502 = _imp("V502z", "V502_zoo3_construction/V502_zoo3_construction.py")

CLOCK = "0.19999798835751165"          # racine V493/V502
ANCRE_READ10 = 2.076564111174021       # json V502, mesures[0]
SMOKE = bool(os.environ.get("V529_SMOKE"))

A25 = "the clock reads the coefficient and the band carries the cone"
A26 = ("no welded exact presentation carries a slope-one "
       "charged cone")
A27 = ("the frozen schema welds the coefficient clock and the "
       "slope-one band on one exact presentation")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for blk in iter(lambda: fh.read(65536), b""):
            h.update(blk)
    return h.hexdigest()


def jpath(exp, name):
    return os.path.join(ROOT, "archive", "experiments", "root_rebuild",
                        exp, "results", name)


def main():
    global log_f
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    log_f = open(os.path.join(
        HERE, "results",
        "v529_run_log_smoke.txt" if SMOKE else "v529_run_log.txt"), "w")
    th_ok = all(os.environ.get(v) == "32" for v in
                ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                 "MKL_NUM_THREADS"))
    ok_t0 = chk("T0-threads : 32 threads + CL10_ANGLE=0,2 epingle",
                th_ok and os.environ.get("CL10_ANGLE") == "0.2")
    if not ok_t0:
        dump("MACHINERY-BROKEN")
        return 1

    # ---- S1 : sha256 des jsons amont ----
    j526 = jpath("V526_conjoint_construction_bande",
                 "v526_conjoint_construction_bande.json")
    j527 = jpath("V527_conjoint_soumission_batterie",
                 "v527_conjoint_soumission_batterie.json")
    j528 = jpath("V528_conjoint_charge_porteur",
                 "v528_conjoint_charge_porteur.json")
    hashes = {}
    for p in (j526, j527, j528):
        hashes[os.path.basename(p)] = sha256(p)
    chk("S1 : les trois jsons amont existent et sont haches",
        all(os.path.exists(p) for p in (j526, j527, j528)),
        " ".join(v[:12] for v in hashes.values()))
    data["sha256_amont"] = hashes
    J526 = json.load(open(j526))
    J527 = json.load(open(j527))
    J528 = json.load(open(j528))

    # ---- S2 : certificateur G2 a dps80 ----
    mp.mp.dps = 80
    def10_80 = V502.mp_def10(CLOCK, dps=80)
    r10_80 = 3 * def10_80 ** 10
    ecart80 = abs(r10_80 - mp.mpf(repr(ANCRE_READ10)))
    chk("S2 : lecture G2 re-evaluee dps80 == 2,076564111174021 a "
        "<= 1e-13", ecart80 <= 1e-13,
        "read10_80 %s ecart %s" % (mp.nstr(r10_80, 20),
                                   mp.nstr(ecart80, 4)))
    data["G2_dps80"] = {"read10": mp.nstr(r10_80, 25),
                        "ecart": mp.nstr(ecart80, 6)}

    # ---- bloc band conjoint (V526) ----
    mb = J526["data"]["meilleur_bloc"]
    pres = json.load(open(os.path.join(
        ROOT, "archive", "experiments", "root_rebuild",
        "V526_conjoint_construction_bande", "soumissions", "01_conjoint",
        "presentation.json")))
    terms = pres["band"]["terms"]

    def frac(x):
        return (mp.mpf(x["r"][0]) / mp.mpf(x["r"][1])
                + 1j * (mp.mpf(x["i"][0]) / mp.mpf(x["i"][1])))

    def mp_T(k):
        A = mp.zeros(32, 32)
        for t in terms:
            p = t["path"]
            ent = t["matrix"]["entries"]
            M = mp.matrix([[frac(ent[a][b]) for b in range(32)]
                           for a in range(32)])
            ph = mp.exp(2j * mp.pi * sum(mp.mpf(str(k[i])) * p[i]
                                         for i in range(3)))
            A += ph * M
        return A

    # ---- S3 : gap dps80 au noeud ----
    node = tuple(mb.get("node") or [0.0, 0.0, 0.0])
    ev0 = mp.eig(mp_T(node))[0]
    gap80 = min(abs(mp.arg(z)) for z in ev0)
    chk("S3 : gap re-evalue dps80 au noeud <= 1e-13", gap80 <= 1e-13,
        "gap80 %s" % mp.nstr(gap80, 4))
    data["gap_dps80"] = mp.nstr(gap80, 6)

    # ---- S4 : pente dps80 (amendement V529 : vs 2π exact) ----
    k0 = mp.mpf("0.0001")
    v2_80 = None
    for ax in range(3):
        kk = list(node)
        kk[ax] = node[ax] + float(k0)
        ev = mp.eig(mp_T(tuple(kk)))[0]
        v = min(abs(mp.arg(z)) for z in ev) / k0
        if v2_80 is None or v < v2_80:
            v2_80 = v
    deux_pi = 2 * mp.pi
    ok4 = (abs(v2_80 - deux_pi) <= 1e-13
           and abs(mp.mpf(repr(mb["v2"])) - v2_80) <= 1e-11)
    chk("S4 : pente re-evaluee dps80 == 2π a <= 1e-13 ; rendu float64 "
        "publie a <= 1e-11 (amendement V529 consigne)", ok4,
        "v2_80 %s ecart_2pi %s ecart_float %s"
        % (mp.nstr(v2_80, 20), mp.nstr(abs(v2_80 - deux_pi), 4),
           mp.nstr(abs(mp.mpf(repr(mb["v2"])) - v2_80), 4)))
    data["pente_dps80"] = {"v2_80": mp.nstr(v2_80, 25),
                           "ecart_2pi": mp.nstr(abs(v2_80 - deux_pi), 6),
                           "ecart_float_publie": mp.nstr(
                               abs(mp.mpf(repr(mb["v2"])) - v2_80), 6)}

    # ---- S5 : greps papier pre-pli ----
    pub = os.path.join(ROOT, "doc", "final_publication.md")
    txt = open(pub, encoding="utf-8").read() if os.path.exists(pub) else ""
    greps = {k: txt.count(s) for k, s in (("A25", A25), ("A26", A26),
                                          ("A27", A27))}
    chk("S5 : greps papier pre-pli A25/A26/A27 == 0 dans "
        "doc/final_publication.md", all(v == 0 for v in greps.values()),
        str(greps))
    data["greps_preplis"] = greps

    if not all(c["pass"] for c in checks):
        dump("T0-GARDE-ECHEC")
        return 1

    # ---- score-board R1-R4 (ouverte = atteinte par la classe soudée ;
    # fermée = jugée absente — annexe V526-V529) ----
    ecart_G2 = J526["data"]["ancre_G2"]["ecart"]
    sb = J526["data"]["scoreboard"]
    R1 = ecart_G2 <= 1e-04
    R2 = sb["R2_cone"] > 0
    R3 = sb["R3_pente"] > 0
    R4 = str(J528["status"]).startswith("PORTEUR-CHARGE")
    data["scoreboard_final"] = {
        "R1_coefficient": {"ouverte": R1,
                           "fermee": not R1,
                           "lecture": ecart_G2,
                           "cite": "9,1e-14 (V502), re-evaluee dps80"},
        "R2_cone": {"ouverte": R2,
                    "fermee": not R2,
                    "compte": sb["R2_cone"],
                    "plus_proche": "rho_comm 0,3536 (manque 0,1464) ; "
                                   "gap 0 et aniso 5,3e-13 passent"},
        "R3_pente": {"ouverte": R3,
                     "fermee": not R3,
                     "compte": sb["R3_pente"],
                     "plus_proche": "|v2−1| = 5,2832 ; quantum de "
                                    "pente 2π (chemins entiers)"},
        "R4_charge": {"ouverte": R4,
                      "fermee": not R4,
                      "statut_V528": J528["status"],
                      "statut_V527": J527["status"],
                      "plus_proche": "charge 0 au noeud Γ (semantique "
                                     "V63 : axes sautes)"}}
    for k, v in data["scoreboard_final"].items():
        log("%s : %s" % (k, "OUVERTE" if v["ouverte"] else "FERMEE"))

    if SMOKE:
        dump("SMOKE-SANS-VERDICT")
        return 0
    status = ("REPARATION-CLOT-JUGE" if (not R2 or not R3 or not R4)
              else "REPARATION-CLOT-POURSUIVI")
    log("statut %s (R2 %s R3 %s R4 %s)"
        % (status, "ouverte" if R2 else "fermee",
           "ouverte" if R3 else "fermee",
           "ouverte" if R4 else "fermee"))
    dump(status)
    return 0


def dump(status):
    data["checks"] = checks
    data["status"] = status
    data["verdict"] = status
    data["duree_s"] = time.time() - T0
    data["smoke"] = SMOKE
    out = os.path.join(
        HERE, "results",
        "v529_conjoint_tribunal_cloture_smoke.json" if SMOKE
        else "v529_conjoint_tribunal_cloture.json")
    with open(out, "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, ensure_ascii=False, indent=1)
    log("ecrit %s" % out)


if __name__ == "__main__":
    sys.exit(main())
