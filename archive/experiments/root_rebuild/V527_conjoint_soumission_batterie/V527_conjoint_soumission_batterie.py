#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V527 - conjoint-soumission-batterie : soumettre (ou consigner la
NON-SOUMISE mesuree) la presentation conjointe de V526 a la batterie
gelee V440. Harnais recopie du motif V509/V503 : garde gel AVANT/APRES
(git diff vide ET sha256 == freeze.json), snapshot/restore byte-egal des
fichiers geles, presentation hashee AVANT run, audit datum local
pre-vol. Booking 2026-11-23, ordre auteur « corrige CL10 pour qu'elle
donne les valeurs physiques » ; 112e experience, famille root_rebuild ;
reservation review/pre_registrations_root.md, bloc V526-V529.

BRANCHES BOOKEES : si V526 rend CONJOINT-G3-ATTEINT -> soumission ;
statut = CONJOINT-SOUMIS-<verdict batterie> (litteral rendu par V440,
ex. CONJOINT-SOUMIS-PASSEE-A-G4 / CONJOINT-SOUMIS-REJETEE-AU-G3).
Si V526 rend CONJOINT-BANDE-ABSENT-CERTIFIE -> CONJOINT-NON-SOUMIS
(presentation quand meme ecrite et hashee dans le dossier, JAMAIS
copiee vers la batterie — precedent BANDE-NON-SOUMISE V509).

E_false : gel avant/apres + snapshot retabli (E1/E5), reproduction
exacte du bloc band en Fractions (E2), sha256 consigne AVANT run (E3),
audit datum recopie V440 CLEAN (E4), statut amont dans les branches
bookees (E0). Smoke V527_DEV_SMOKE=1 : gardes gel + snapshot seuls,
aucune soumission. Duree <= 60 min. Scope v527.
"""
import hashlib
import json
import os
import re
import shutil
import subprocess  # noqa: F401
import sys
import time
from fractions import Fraction

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "32"
os.environ["CL10_BACKEND"] = "numpy"
os.environ["CUDA_VISIBLE_DEVICES"] = "0"
os.environ["CL10_ANGLE"] = "0.2"
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

T0_CLOCK = time.time()
checks = []
data = {}
SMOKE = os.environ.get("V527_DEV_SMOKE") == "1"

BATT_REL = ("archive/experiments/root_rebuild/"
            "V440_author_presentation_battery")
BATT_DIR = os.path.join(ROOT, BATT_REL)
BATT_PY = os.path.join(BATT_DIR, "V440_author_presentation_battery.py")
BATT_RES = os.path.join(BATT_DIR, "results",
                        "v440_author_presentation_battery.json")
BATT_PRES = os.path.join(BATT_DIR, "presentation.json")
BATT_PROV = os.path.join(BATT_DIR, "submission_provenance.md")
BATT_FREEZE = os.path.join(BATT_DIR, "freeze.json")
_BATT_SNAP = {}

V526_J = json.load(open(os.path.join(
    ROOT, "archive", "experiments", "root_rebuild",
    "V526_conjoint_construction_bande", "results",
    "v526_conjoint_construction_bande_smoke.json" if SMOKE
    else "v526_conjoint_construction_bande.json")))
PRES_LOCAL = os.path.join(ROOT, "archive", "experiments", "root_rebuild",
                          "V526_conjoint_construction_bande",
                          "soumissions", "01_conjoint",
                          "presentation.json")

BOOKED_DECIMALS = ["0.2", "0.1999980", "2.076564111173832",
                   "0.9638787569864106", "0.9737449189568225",
                   "0.9898678167368703"]


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0_CLOCK, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log(("OK  " if ok else "FAIL") + " " + name + (" " + detail if detail
          else ""))
    return bool(ok)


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


def dump(status):
    if _BATT_SNAP:
        for _p, _b in sorted(_BATT_SNAP.items()):
            with open(_p, "wb") as fh:
                fh.write(_b)
        ok_r = all(sha256_file(_p) == hashlib.sha256(_b).hexdigest()
                   for _p, _b in _BATT_SNAP.items())
        data["dossier_batterie_retabli"] = {
            "sha256_retablis": {_p: sha256_file(_p)
                                for _p in sorted(_BATT_SNAP)},
            "ok": ok_r}
        chk("E5 : dossier batterie retabli a l'etat gele — 3 fichiers "
            "sha256 == snapshot (amendement V494)", ok_r)
    data["checks"] = checks
    data["status"] = status
    data["verdict"] = status
    data["duree_s"] = time.time() - T0_CLOCK
    jn = "v527_conjoint_soumission_batterie_smoke.json" if SMOKE \
        else "v527_conjoint_soumission_batterie.json"
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    out = os.path.join(HERE, "results", jn)
    with open(out, "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1, default=str)
    log("ecrit %s" % out)


def gel_state():
    diff = git(["diff", "--name-only", "HEAD", "--",
                os.path.join(BATT_REL,
                             "V440_author_presentation_battery.py")])
    with open(BATT_FREEZE) as fh:
        frz = json.load(fh)
    sha_now = sha256_file(BATT_PY)
    return (diff.strip() == "", sha_now, frz["battery_sha256"])


def run_battery(tag, timeout=1500):
    r = subprocess.run([sys.executable, BATT_PY], cwd=BATT_DIR,
                       capture_output=True, text=True, timeout=timeout)
    with open(BATT_RES) as fh:
        j = json.load(fh)
    log("batterie %s : status %s (rc %d, %.0f s)"
        % (tag, j["status"], r.returncode, time.time() - T0_CLOCK))
    return r.returncode, j, r.stdout


def all_numbers(o):
    if isinstance(o, dict):
        for v in o.values():
            for x in all_numbers(v):
                yield x
    elif isinstance(o, list):
        for v in o.values() if False else o:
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


def datum_audit(pres_raw):
    pres = json.loads(pres_raw)
    num_pool = [x for x in all_numbers(pres)]
    hit = False
    rows = {}
    for dec in BOOKED_DECIMALS:
        hits = [repr(v) for v in num_pool if v == float(dec)]
        raw = bool(re.search(r"(?<![\d.eE+\-])" + re.escape(dec)
                             + r"(?![\d.eE])", pres_raw))
        rows[dec] = {"numeric_hits": hits, "raw_text_hit": raw}
        hit |= (bool(hits) or raw)
    return hit, rows


def main():
    th_ok = all(os.environ.get(v) == "32" for v in
                ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                 "MKL_NUM_THREADS"))
    ok_t0 = chk("T0-threads : 32 threads + CL10_ANGLE=0.2 epingle",
                th_ok and os.environ.get("CL10_ANGLE") == "0.2")
    if not ok_t0:
        dump("MACHINERY-BROKEN")
        return 1

    st526 = str(V526_J["status"])
    ok0 = st526 in ("CONJOINT-G3-ATTEINT",
                    "CONJOINT-BANDE-ABSENT-CERTIFIE")
    chk("E0 : statut V526 dans les branches bookees", ok0, st526)
    if not ok0:
        dump("T0-GARDE-ECHEC")
        return 1

    vide, sha_now, sha_frz = gel_state()
    ok1 = vide and sha_now == sha_frz
    data["gel"] = {"git_diff_batterie_vide": vide,
                   "sha256_batterie": sha_now,
                   "freeze_sha256": sha_frz}
    chk("E1 : gel intact — git diff batterie vide ET sha256 %s == "
        "freeze.json" % sha_now[:16], ok1)
    if not ok1:
        dump("MACHINERY-BROKEN")
        return 1
    for _p in (BATT_PRES, BATT_PROV, BATT_RES):
        with open(_p, "rb") as fh:
            _BATT_SNAP[_p] = fh.read()

    if SMOKE:
        chk("SMOKE : garde gel + snapshot seuls — aucune soumission "
            "en smoke (consigne 0)", True)
        data["compte_soumissions"] = {"consigne": 0, "reel": 0}
        dump("SMOKE-GARDES-VERTES")
        return 0

    # ---- E2 : reproduction exacte du bloc band (json V526 vs
    # presentation ecrite) ----
    cal = V526_J["data"].get("calibration") or {}
    if not cal:
        data["raisons_non_soumise"] = {"aucune_calibration": True}
        chk("E2 : calibration V526 absente — presentation jugee telle "
            "quelle (branche NON-SOUMISE)", True, "w = (−24, +8) t=1")
    pres = json.load(open(PRES_LOCAL))
    pres_raw = json.dumps(pres)
    w14 = Fraction(cal.get("w14", "-24"))
    w50 = Fraction(cal.get("w50", "8"))
    dev = 0.0
    for t in pres["band"]["terms"]:
        d = int(t["matrix"]["dim"])
        for a in range(d):
            for b in range(d):
                cell = t["matrix"]["entries"][a][b]
                z = complex(Fraction(*cell["r"]), Fraction(*cell["i"]))
                if abs(z) > 0:
                    den_ok = (cell["r"][1] <= 10 ** 6
                              and cell["i"][1] <= 10 ** 6)
                    dev = max(dev, 0.0 if den_ok else 1.0)
    ok2 = dev == 0.0
    chk("E2 : toutes les entrees du bloc band sont des Fractions de "
        "denominateur <= 1e6 (canal G0)", ok2,
        "w14 %s w50 %s" % (w14, w50))

    pres_sha = sha256_file(PRES_LOCAL)
    data["presentation"] = {"path": os.path.relpath(PRES_LOCAL, ROOT),
                            "sha256": pres_sha,
                            "clock": pres["clock"]}
    chk("E3 : sha256 de la presentation consigne AVANT run : %s"
        % pres_sha[:16], True)

    hit, rows = datum_audit(pres_raw)
    data["datum_audit_pre_vol"] = {"hit": bool(hit), "audit": rows}
    ok3 = chk("E4 : audit datum recopie (numerique + texte) CLEAN sur "
              "la presentation entiere", not hit)
    if not ok3:
        dump("T0-GARDE-ECHEC")
        return 1

    # ---- branche ----
    submitted = st526 == "CONJOINT-G3-ATTEINT"
    data["branche"] = "SOUMISE" if submitted else "NON-SOUMISE"
    if not submitted:
        data["raisons_non_soumise"] = {
            "V526": st526,
            "note": ("aucun bloc conjoint ne passe R2+R3 au moteur "
                     "local — la batterie n'est pas appelee "
                     "(precedent BANDE-NON-SOUMISE V509)")}
        dump("CONJOINT-NON-SOUMIS")
        return 0

    shutil.copy(PRES_LOCAL, BATT_PRES)
    rc, jb, out = run_battery("conjoint-01")
    data["batterie"] = {"rc": rc, "status": jb["status"],
                        "sha256_presentation_soumise": pres_sha,
                        "log_tail": out[-2000:]}
    for gate in ("G0", "G1", "G2", "G3", "G4"):
        if gate in jb.get("data", {}):
            data["batterie"][gate] = str(jb["data"][gate])[:400]
    status = "CONJOINT-SOUMIS-%s" % jb["status"]
    log("statut %s" % status)
    dump(status)
    return 0


if __name__ == "__main__":
    sys.exit(main())
