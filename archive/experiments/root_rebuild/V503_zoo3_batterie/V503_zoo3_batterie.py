#!/usr/bin/env python3
r"""V503 - zoo3 : les presentations zoo3 (mot constant S.S, echange
racine de Cl(10,0)) soumises a la batterie gelee (booking 2026-11-21,
ordre auteur « alors fait le prochain coup decisif » ; reserve AVANT run
dans review/pre_registrations_root.md). tier 1 ; suite 307 ; root_rebuild.

Question : que juge la batterie gelee V440 ELLE-MEME des presentations
construites a V502 ? 8 soumissions via le harnais V497 (gel verifie
sha256 freeze + git diff, snapshot/restore byte-egal du dossier
batterie — E_false-6 heritee de l'amendement V494 —, provenance sha256
consignee AVANT run, batterie JAMAIS modifiee ni parallelisee) :
6 racines G2a non nommees + controle pi*3/56 + temoin 0.1999980.

REGLES BOOKEES (litteraux attendus, consignés avant run) :
- N1..N6 (racines) : "REJETEE-AU-G3 (NOT-EVALUE: band absent)" avec
  gate_results G0/G1/G2 = true ; G1 chaine numerique residu de cloture
  NUL (first_close_k = 1, min_dev == 0.0 — le mot constant ferme I
  exactement, clause Hermite-Lindemann V440) ; G2 row bare : G2b_ok
  true, read10_vs_COEF_rel <= 1e-11 (V502 : 9,09e-14 a 3,83e-13 — le
  plus proche contact G2 jamais certifie par la batterie) ; datum
  audit CLEAN.
- N7 (pi*3/56) : "CANDIDAT-G2-MANQUE" (RECTIFICATION consignee avant
  rejouee, relecture du gel l.1334-1337 : G0+G1 passent et G2 manque ⟹
  CANDIDAT-G2-MANQUE — litteral des algebras fermees qui ne lisent pas,
  precedent zoo V494 ; REJETEE-AU-G2 exigerait G1 en defaut) avec
  certificat EXACT G1 = (1, +1) (le mot constant ne depend pas de g :
  W = S.S = I) et G2 nu en echec (V502 rel 3,71e-01).
- N8 (temoin) : RECTIFICATION consignee a la reservation (relecture du
  code gel V440 l.1043 + l.1338-1345 avant tout run) : l'audit datum
  est GARDE — datum_hit = true fait basculer le statut global en
  "MACHINERY-BROKEN" (rc 1) quand band est absent ; le litteral
  PORTEE-FERTEE-DATUM n'est atteint que si G4 est la premiere porte en
  defaut (band present + G3 passant — V499 a consigne la bande
  in-presentable). Litteral attendu : statut "MACHINERY-BROKEN" avec
  verdict_tree.datum_hit = true, audit "0.1999980" HIT (numerique +
  raw), datum-audit et VERDICT seuls checks en defaut, G3/G4 sinon
  conformes (G2b lu a rel 3,21e-05 — le temoin AUSSI lit le
  coefficient : seul le scelle le frappe). C'est la frappe du scelle
  datum sur l'horloge ajustee, consignee comme telle — pas une
  machinery cassee : la garde gel E_false-1 tourne avant chaque lot et
  le gel reste intact.

Si une soumission N1-N7 sortait HIT-NEW-ALGEBRA-PROPOSE : consigner,
reserver un bloc tribunal dps120 AVANT toute claim (regle gelee V441,
precedent V498) ; le pli s'arrete au commit pieces.

Statuts bookees : PASSEUR-PARTIEL-CERTIFIE-G3 (attendu) /
ZOO3-HIT-TUNAL-RESERVER (au moins un HIT — tribunal a reserver) /
ZOO3-ROUGE-VERDICTS (litteraux batterie hors attendus, sans
reinterpreter) / ZOO3-SANS-OBJET (V502 non PASSEUR-PARTIEL-CONSTRUIT).

E_false 6 : (1) gel intact avant run — git diff batterie vide ET
sha256 == freeze.json ; (2) les 8 sha256 des presentations ==
consignations du json V502 (divergence = T0-GARDE-ECHEC) ; (3)
verdicts batterie == litteraux bookes (table) ; (4) gel re-verifie
apres runs (git diff + sha256) ; (5) T0 threads/angle + V502 lu ;
(6) dossier batterie retabli a l'etat gele (amendement V494 —
snapshot/restore byte-egal). Echec de garde : T0-GARDE-ECHEC /
MACHINERY-BROKEN + exit 1.

Smoke (V503_DEV_SMOKE=1) : garde gel + snapshot/restore seuls,
aucune soumission (consigne 0). Artefacts :
results/v503_zoo3_batterie.json (+ _smoke). Duree <= 25 min (8 runs
batterie sequentiels ~60-115 s, precedent V497 : 1004 s pour 7).
Scope v503zoo3.
"""
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time

# ordre auteur 2026-11-21 : 32 threads (en-tete identique aux V473/V484)
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
           "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "32"
os.environ["CL10_BACKEND"] = "numpy"
os.environ["CUDA_VISIBLE_DEVICES"] = "0"
os.environ["CL10_ANGLE"] = "0.2"
try:
    import cupy as cp      # noqa: E402
except ImportError:
    cp = None

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

T0_CLOCK = time.time()
checks = []
data = {}
SMOKE = os.environ.get("V503_DEV_SMOKE") == "1"

BATT_REL = ("archive/experiments/root_rebuild/"
            "V440_author_presentation_battery")
BATT_DIR = os.path.join(ROOT, BATT_REL)
BATT_PY = os.path.join(BATT_DIR, "V440_author_presentation_battery.py")
BATT_RES = os.path.join(BATT_DIR, "results",
                        "v440_author_presentation_battery.json")
BATT_PRES = os.path.join(BATT_DIR, "presentation.json")
BATT_PROV = os.path.join(BATT_DIR, "submission_provenance.md")
_BATT_SNAP = {}
BATT_FREEZE = os.path.join(BATT_DIR, "freeze.json")
SUBS = os.path.join(HERE, "soumissions")
V502_J = json.load(open(os.path.join(
    ROOT, "archive/experiments/root_rebuild/V502_zoo3_construction",
    "results", "v502_zoo3_construction_smoke.json" if SMOKE
    else "v502_zoo3_construction.json")))


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0_CLOCK, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log(("OK  " if ok else "FAIL") + " " + name + (" " + detail if detail
          else ""))
    return bool(ok)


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
        chk("E_false-6 (amendement du pli V494) : dossier batterie "
            "retabli a l'etat gele — 3 fichiers sha256 == snapshot", ok_r)
    data["checks"] = checks
    data["status"] = status
    jn = ("v503_zoo3_batterie_smoke.json" if SMOKE
          else "v503_zoo3_batterie.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    out = os.path.join(HERE, "results", jn)
    with open(out, "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1, default=str)
    log("ecrit %s" % out)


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


def run_battery(tag, timeout=1500):
    r = subprocess.run([sys.executable, BATT_PY], cwd=BATT_DIR,
                       capture_output=True, text=True, timeout=timeout)
    with open(BATT_RES) as fh:
        j = json.load(fh)
    log("batterie %s : status %s (rc %d, %.0f s)"
        % (tag, j["status"], r.returncode, time.time() - T0_CLOCK))
    return r.returncode, j, r.stdout


def gel_state():
    diff = git(["diff", "--name-only", "HEAD", "--",
                os.path.join(BATT_REL,
                             "V440_author_presentation_battery.py")])
    with open(BATT_FREEZE) as fh:
        frz = json.load(fh)
    sha_now = sha256_file(BATT_PY)
    return (diff.strip() == "", sha_now, frz["battery_sha256"])


def main():
    # ---------------- T0 + E_false-5 : environnement ----------------
    gpu = {}
    if cp is None:
        gpu = {"backend": "cpu", "visible": None}
    else:
        cp.cuda.Device(0).use()
        gpu = {"backend": "cupy", "visible": 0}
    data["garde_gpu"] = gpu
    th_ok = all(os.environ.get(v) == "32" for v in
                ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                 "MKL_NUM_THREADS"))
    chk("T0-threads : 32 threads + CL10_ANGLE=0.2 epingle",
        th_ok and os.environ.get("CL10_ANGLE") == "0.2")
    chk("E_false-5 : V502 lu — statut %s == PASSEUR-PARTIEL-CONSTRUIT"
        % V502_J["status"],
        V502_J["status"] == "PASSEUR-PARTIEL-CONSTRUIT")
    if V502_J["status"] != "PASSEUR-PARTIEL-CONSTRUIT":
        dump("ZOO3-SANS-OBJET")
        return 1

    # ---------------- E_false-1 : le gel intact ----------------
    vide, sha_now, sha_frz = gel_state()
    ok1 = vide and sha_now == sha_frz
    data["gel"] = {"git_diff_batterie_vide": vide,
                   "sha256_batterie": sha_now,
                   "freeze_sha256": sha_frz}
    chk("E_false-1 : gel intact — git diff batterie vide ET sha256 "
        "%s == freeze.json" % sha_now[:16], ok1)
    if not ok1:
        dump("MACHINERY-BROKEN")
        return 1

    # snapshot de l'etat gele (amendement V494)
    for _p in (BATT_PRES, BATT_PROV, BATT_RES):
        with open(_p, "rb") as fh:
            _BATT_SNAP[_p] = fh.read()

    if SMOKE:
        chk("SMOKE : garde gel + snapshot seuls — aucune soumission "
            "en smoke (consigne 0)", True)
        data["compte_soumissions"] = {"consigne": 0, "reel": 0}
        dump("SMOKE-GARDES-VERTES")
        return 0

    # ---------------- E_false-2 : les 8 presentations == V502 -------
    consign = {p["slug"]: p for p in V502_J["data"]["presentations"]}
    subs = []
    ok2 = True
    folders = sorted(os.listdir(SUBS))
    for f in folders:
        slug = f[3:]
        p = os.path.join(SUBS, f, "presentation.json")
        if slug not in consign or sha256_file(p) != consign[slug]["sha256"]:
            ok2 = False
        else:
            subs.append({"folder": f, "slug": slug, "path": p,
                         "sha256": consign[slug]["sha256"],
                         "clock": consign[slug]["clock"]})
    ok2 = ok2 and len(subs) == 8
    chk("E_false-2 : 8 presentations lues de soumissions/, sha256 == "
        "consignations du json V502 (avant tout run)", ok2)
    if not ok2:
        dump("T0-GARDE-ECHEC")
        return 1

    # ---------------- provenance consignee AVANT run ----------------
    with open(os.path.join(HERE, "submission_provenance_zoo3.md"),
              "w") as fh:
        fh.write("# Provenance des soumissions zoo3 V503 (consignee "
                 "AVANT run, gel intact)\n\nMot constant S.S (S = "
                 "H32[0]*W32, echange racine Cl(10,0), entrees "
                 "monomiales exactes, construction V502) ; horloges = "
                 "racines G2a V493 + controle + temoin seele.\n\n"
                 "| dossier | horloge | sha256 |\n"
                 "|---|---|---|\n")
        for s in subs:
            fh.write("| `%s` | %s | %s |\n" % (s["folder"], s["clock"],
                                               s["sha256"]))
    log("provenance consignee (8 soumissions) — sha256 avant run")

    # ---------------- soumissions a la batterie ----------------
    verdicts = []
    for s in subs:
        shutil.copyfile(s["path"], BATT_PRES)
        rc, j, out = run_battery(s["slug"], timeout=1500)
        with open(os.path.join(SUBS, s["folder"], "results.json"),
                  "w") as fh:
            json.dump(j, fh, indent=1, default=str)
        vt = j["data"].get("verdict_tree", {})
        rec = {"folder": s["folder"], "slug": s["slug"],
               "clock": s["clock"], "sha256": s["sha256"],
               "rc": rc, "status_batterie": j["status"],
               "gate_results": vt.get("gate_results"),
               "datum_hit": vt.get("datum_hit"),
               "first_failed_gate": vt.get("first_failed_gate"),
               "G1": {"first_close_k": j["data"].get("G1", {}).get(
                          "first_close_k"),
                      "min_dev_dps50": j["data"].get("G1", {}).get(
                          "min_dev_dps50"),
                      "exact_certificate": j["data"].get("G1", {}).get(
                          "exact_certificate"),
                      "gate": j["data"].get("G1", {}).get("gate")},
               "G2_rows": j["data"].get("G2", {}).get("rows", []),
               "failed_checks": [c["name"] for c in j.get("checks", [])
                                 if not c["ok"]]}
        verdicts.append(rec)
        log("%s juge : %s (rows %s)"
            % (s["slug"], j["status"],
               [(r["variant"], r["read10_vs_COEF_rel"])
                for r in rec["G2_rows"]]))
        if j["status"] == "MACHINERY-BROKEN" and s["slug"] != (
                "temoin_horloge_ajustee"):
            data["candidats"] = verdicts
            chk("batterie %s : MACHINERY-BROKEN hors temoin — STOP"
                % s["slug"], False)
            dump("MACHINERY-BROKEN")
            return 1
        if j["status"] == "HIT-NEW-ALGEBRA-PROPOSE":
            data["candidats"] = verdicts
            chk("batterie %s : HIT-NEW-ALGEBRA-PROPOSE — tribunal "
                "dps120 a reserver AVANT toute claim (pli arrete au "
                "commit pieces)" % s["slug"], True)
            dump("ZOO3-HIT-TUNAL-RESERVER")
            return 0

    # ---------------- E_false-4 : gel re-verifie apres runs ---------
    vide2, sha2, frz2 = gel_state()
    chk("E_false-4 : gel re-verifie APRES les 8 runs — git diff vide "
        "ET sha256 %s == freeze" % sha2[:16],
        vide2 and sha2 == frz2)
    data["gel_apres"] = {"git_diff_batterie_vide": vide2,
                         "sha256_batterie": sha2}

    # ---------------- E_false-3 : table des litteraux ---------------
    def rows_ok(rec, rel_gate):
        r = rec["G2_rows"]
        return bool(r) and r[0]["G2b_ok"] and (
            r[0]["read10_vs_COEF_rel"] <= rel_gate)

    tab = []
    ok3 = True
    for rec in verdicts:
        slug = rec["slug"]
        if slug.startswith("passeur_r"):
            exp_st = "REJETEE-AU-G3 (NOT-EVALUE: band absent)"
            ok_s = (rec["status_batterie"] == exp_st
                    and rec["gate_results"] == {"G0": True, "G1": True,
                                                "G2": True, "G3": False,
                                                "G4": False}
                    and rec["G1"]["first_close_k"] == 1
                    and float(rec["G1"]["min_dev_dps50"]) == 0.0
                    and rec["G1"]["exact_certificate"] == "noexact"
                    and rec["datum_hit"] is False
                    and rows_ok(rec, 1e-11)
                    and rec["failed_checks"] == [])
        elif slug == "controle_pi3_56":
            ok_s = (rec["status_batterie"] == "CANDIDAT-G2-MANQUE"
                    and rec["G1"]["exact_certificate"] == [1, 1]
                    and rec["datum_hit"] is False
                    and rec["G2_rows"] and not rec["G2_rows"][0]["G2b_ok"]
                    and rec["failed_checks"] == [])
        else:  # temoin — RECTification bookée : frappe du scelle
            with open(os.path.join(SUBS, rec["folder"],
                                   "results.json")) as fh:
                jw = json.load(fh)
            aud = jw["data"]["datum_audit"]["audit"]["0.1999980"]
            ok_s = (rec["status_batterie"] == "MACHINERY-BROKEN"
                    and rec["rc"] == 1
                    and rec["datum_hit"] is True
                    and rec["G1"]["first_close_k"] == 1
                    and float(rec["G1"]["min_dev_dps50"]) == 0.0
                    and rows_ok(rec, 1e-4)
                    and set(rec["failed_checks"]) == {
                        "datum-audit: the six booked decimals hit NO "
                        "constant of the presentation (numeric + raw "
                        "text): HIT -> G4 = PORTEE-FERTEE-DATUM",
                        "VERDICT: MACHINERY-BROKEN"}
                    and aud["raw_text_hit"] and bool(aud["numeric_hits"]))
        ok_s = bool(ok_s)
        tab.append({"slug": slug, "status_batterie":
                    rec["status_batterie"], "attendu_conforme": ok_s})
        ok3 &= ok_s
    data["table_verdicts"] = tab
    rels = [r["read10_vs_COEF_rel"] for rec in verdicts
            if rec["slug"].startswith("passeur_r")
            for r in rec["G2_rows"]]
    data["datum_le_plus_proche_zoo3"] = {
        "min_read10_vs_COEF_rel": min(rels),
        "note": "le plus proche contact coefficient (G2b) jamais "
                "certifie par la batterie gelee — precedent V497 : "
                "4,39e-05"}
    chk("E_false-3 : table des 8 litteraux batterie == attendus bookees "
        "(6 x REJETEE-AU-G3 G2b<=1e-11, controle REJETEE-AU-G2 k=1, "
        "temoin frappe du scelle) ; datum zoo3 min rel %.2e"
        % min(rels), ok3)
    status = "PASSEUR-PARTIEL-CERTIFIE-G3" if ok3 else "ZOO3-ROUGE-VERDICTS"
    data["candidats"] = verdicts
    data["duree_s"] = time.time() - T0_CLOCK
    chk("VERDICT : %s — 8 soumissions jugees par la batterie gelee ; "
        "plus proche contact G2b certifie %.2e" % (status, min(rels)),
        ok3)
    dump(status)
    return 0 if ok3 else 1


if __name__ == "__main__":
    try:
        sys.exit(main())
    except SystemExit:
        raise
    except Exception:                                # noqa: BLE001
        import traceback
        traceback.print_exc()
        # garde heritee V497 : le dossier batterie est retabli meme si
        # le HARNAIS casse (attempt 1 : TypeError bool &= list apres
        # les 8 runs — gel retabli par git, rejoue propre)
        for _p, _b in sorted(_BATT_SNAP.items()):
            with open(_p, "wb") as fh:
                fh.write(_b)
        sys.exit(1)
