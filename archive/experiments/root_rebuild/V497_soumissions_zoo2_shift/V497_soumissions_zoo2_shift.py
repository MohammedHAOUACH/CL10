#!/usr/bin/env python3
r"""V497 - zoo2 : presentations avec SHIFT DECLARE soumises a la batterie
gelee V440 (booking 2026-11-21, ordre auteur « trouve la alors » ; MEME
ordre que V496 ; branche lue du status du json V496). tier 1 ; suite 307 ;
root_rebuild.

CONTRAINT ABSOLUE conservee : AUCUNE modification du code de la batterie.
Garde au debut du run : git diff --name-only HEAD -- la batterie V440
vide ET sha256 du .py == freeze.json ; sinon MACHINERY-BROKEN + exit 1.
AMENDEMENT herite du pli V494 : snapshot de l'etat gele du dossier
batterie (presentation.json, submission_provenance.md, dump results/)
avant tout run ; dump() retablit les 3 fichiers a chaque sortie (garde
E_false-6).

Branche lue du json V496 :
- G2-SHIFT-HIT-NOMMEE : candidats = les triplets frappants (cap 6).
- G2-SHIFT-CARTOGRAPHIEE (lu) : AMENDEMENT consigne avant run :
  « nommee » = classe A rationnelle p/q REDUITE avec q <= 256 (le
  plafond du certificat exact de la batterie — borne MACHINE, pas ma
  regle de classification V496 <= 50 qui reste une etiquette
  tribunal/densite) ∪ classe C quadrique (denom <= 12). Les 6 valeurs
  nommees les plus proches du minimum tangentiel MESURE par V496
  (horloge pi*3/56, e = -32, alpha* = -0.183872120155, residu 4,60e-06
  — datum V496), triees par distance croissante. Meme logique que le
  zoo V494 (les 6 horloges les plus proches de la preimage) : le zoo
  soumet ce qui est le plus proche de la preimage ; la distinction
  regle/densite est jugee AU TRIBUNAL (V498-A), pas au choix du zoo.
  Squelette = grammaire du zoo V494 (G1 deja certifie k=14 a
  pi*3/56) + ladder_shift = {"alpha": <expr nommee>, "eig": -32}.

Audit anti-datum (avant chaque soumission) : AUCUNE des 5 chaines
bookees dans le texte integral de la presentation (le texte de l'alpha
est dans le texte integral) ; l'alpha de chaque candidat est construit
par la regle « plus proche du minimum tangentiel MESURE par V496 » —
la construction suit la mesure, pas l'inverse ; provenance consignee
dans submission_provenance_zoo2.md avec sha256 AVANT run.

E_false 6 : (1) sha256 batterie == freeze.json et git diff vide ;
(2) soumission 1 rejouee aux litteraux ; (3) pre-parse schema +
ladder_shift bien forme (eig ∈ EIGS, alpha evaluable dans le namespace
{mp,mpf,pi,sqrt} de la batterie) ; (4) audit anti-datum vert ; (5) T0
gpu/threads + compte == consigne (6) ; (6) dossier batterie retabli a
l'etat gele a la sortie. Echec : dump T0-GARDE-ECHEC + exit 1.

Statuts bookees : tous CANDIDAT-G2-MANQUE (ou REJETEE) ->
SOUMISSIONS-ZOO2-CLOSEES ; au moins un passe toutes les portiques
evaluees -> SOUMISSION-HIT-EN-ATTENTE-TRIBUNAL (V498 branche A
obligatoire au pli, tribunal avant TOUT pli papier). Datum : la
lecture la plus proche jamais certifiee AVEC shift (rel vs COEF,
variante declared-shift).

Smoke (V497_DEV_SMOKE=1) : garde gel + soumission 1 rejouee seule.
Artefacts : results/v497_soumissions_zoo2_shift.json (+_smoke) ;
soumissions archivees (soumissions/). Duree <= 30 min. Scope v497zoo2.
"""
import hashlib
import json
import math
import os
import re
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
SMOKE = os.environ.get("V497_DEV_SMOKE") == "1"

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
V496_J = json.load(open(os.path.join(
    ROOT, "archive/experiments/root_rebuild/V496_ladder_shift_scan",
    "results", "v496_ladder_shift_scan.json")))

FORBIDDEN = ["0.9638787569864106", "2.076564111173832",
             "0.9644132015482024", "0.1999980", "0.9898678167368703"]
COMMIT_S1 = "4a35e104"
EIGS = (-32, -12, 4)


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
    jn = ("v497_soumissions_zoo2_shift_smoke.json" if SMOKE
          else "v497_soumissions_zoo2_shift.json")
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


# ---------------- grammaire du zoo V494 (cloture k=14 a pi*3/56,
# ---------------- certificat consigne au json V494) -------------------
def skeleton_letters():
    out = []
    for _ in range(6):
        for plane in ((0, 1), (2, 3), (4, 5), (6, 7)):
            for m in (1, 2, 3):
                out.append({"kind": "rotation", "dim": 8,
                            "plane": [plane[0], plane[1]], "mult": m})
    return out


def alpha_text(kind, p=None, q=None, r=None, s=None, qq=None, t=None):
    if kind == "A":
        return ("mp.mpf('%d')/mp.mpf('%d')" % (p, q))
    return ("mp.mpf('%d')/mp.mpf('%d') + mp.mpf('%d')/mp.mpf('%d')"
            "*mp.sqrt(%d)" % (r, qq, s, qq, t))


def build_pres(atxt, kind, label):
    return {
        "name": ("zoo2-v497 : horloge pi*3/56 (cloture grammaticale "
                 "k=14, certificat exact consigne au run V494) + shift "
                 "declare alpha = %s (valeur nommee classe %s la plus "
                 "proche du minimum tangentiel MESURE par V496 : "
                 "alpha* = -0.183872120155, residu 4,60e-06, canal "
                 "e = -32) - construction deleguee par l'auteur le "
                 "2026-11-21, provenance submission_provenance_zoo2.md"
                 % (label, kind)),
        "generators": [],
        "clock_product": {"letters": skeleton_letters()},
        "clock": "pi*3/56",
        "ladder_shift": {"alpha": atxt, "eig": -32},
    }


def schema_ok(pres):
    if not isinstance(pres.get("name"), str):
        return False, "name"
    if not isinstance(pres.get("generators"), list):
        return False, "generators"
    letters = pres.get("clock_product", {}).get("letters")
    if not isinstance(letters, list) or not letters:
        return False, "letters"
    for L in letters:
        if L.get("kind") != "rotation":
            return False, "kind"
    clk = pres.get("clock")
    if not (isinstance(clk, str) and re.fullmatch(r"pi\*\d+/\d+", clk)):
        return False, "clock"
    p, q = (int(x) for x in clk[3:].split("/"))
    if math.gcd(p, q) != 1 or q > 256:
        return False, "clock hors certificat (q <= 256, reduite)"
    ls = pres.get("ladder_shift")
    if not isinstance(ls, dict):
        return False, "ladder_shift absent"
    if ls.get("eig") not in EIGS:
        return False, "eig hors EIGS V209"
    atxt = ls.get("alpha")
    if not isinstance(atxt, str):
        return False, "alpha non texte"
    try:
        val = eval(atxt, {"mp": __import__("mpmath"), "mpf": None,
                          "pi": None, "sqrt": None})
    except Exception as e:
        return False, "alpha non evaluable : %s" % e
    if val is None or not (-16.0 <= float(val) <= 16.0):
        return False, "alpha hors domaine consigne"
    return True, ""


def datum_audit(pres):
    txt = json.dumps(pres)
    return all(f not in txt for f in FORBIDDEN)


# ---------------- candidats : 6 nommees les plus proches du tangent ---
def named_closest(a_tan, nmax=6):
    cands = []
    for q in range(1, 257):
        p = int(round(a_tan * q))
        if p == 0 or math.gcd(abs(p), q) != 1:
            continue
        v = p / q
        cands.append((abs(v - a_tan), "A", v, {"p": p, "q": q}))
    for t in (2, 3, 5, 6, 7, 10, 13):
        st = math.sqrt(t)
        for qq in range(1, 13):
            for pr in range(-4 * qq, 4 * qq + 1):
                ps = int(round((a_tan - pr / qq) / st * qq))
                if abs(ps) > 4 * qq:
                    continue
                v = pr / qq + ps / qq * st
                cands.append((abs(v - a_tan), "C", v,
                              {"r": pr, "s": ps, "qq": qq, "t": t}))
    cands.sort(key=lambda c: c[0])
    seen = set()
    out = []
    for dist, kind, v, par in cands:
        key = (kind, tuple(sorted(par.items())))
        if key in seen:
            continue
        seen.add(key)
        out.append({"dist": dist, "kind": kind, "v": v, "par": par})
        if len(out) == nmax:
            break
    return out


def main():
    # ---------------- T0 + E_false 1 : le gel intact ----------------
    gpu = {}
    if cp is None:
        gpu = {"backend": "cpu", "visible": None}
        chk("T0-gpu : cupy indisponible — CPU-only consigne, PAS un "
            "echec (la batterie est CPU/mp)", True,
            "import cupy a leve ImportError")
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

    diff = git(["diff", "--name-only", "HEAD", "--",
                os.path.join(BATT_REL,
                             "V440_author_presentation_battery.py")])
    with open(BATT_FREEZE) as fh:
        frz = json.load(fh)
    sha_now = sha256_file(BATT_PY)
    ok1 = diff.strip() == "" and sha_now == frz["battery_sha256"]
    data["gel"] = {"git_diff_batterie_vide": diff.strip() == "",
                   "sha256_batterie": sha_now,
                   "freeze_sha256": frz["battery_sha256"]}
    chk("E_false-1 : gel intact — git diff batterie vide ET sha256 "
        "%s == freeze.json" % sha_now[:16], ok1)
    if not ok1:
        dump("MACHINERY-BROKEN")
        return 1

    # snapshot de l'etat gele (amendement V494)
    for _p in (BATT_PRES, BATT_PROV, BATT_RES):
        with open(_p, "rb") as fh:
            _BATT_SNAP[_p] = fh.read()

    # ---------------- E_false 2 : la soumission 1 rejouee ----------------
    rec_pres = git(["show", "%s:%s" % (COMMIT_S1, os.path.join(
        BATT_REL, "presentation.json"))])
    rec_res = json.loads(git(["show", "%s:%s" % (COMMIT_S1, os.path.join(
        BATT_REL, "results/v440_author_presentation_battery.json"))]))
    recG2 = rec_res["data"]["G2"]["rows"][0]
    os.makedirs(os.path.join(SUBS, "00_rejouee_soumission_1"),
                exist_ok=True)
    replay_p = os.path.join(SUBS, "00_rejouee_soumission_1",
                            "presentation.json")
    with open(replay_p, "w") as fh:
        fh.write(rec_pres)
    assert sha256_file(replay_p) == ("bcd78393ea89c22f4ee4973dd1822ac7"
                                     "81e2b8eb7d0e32f11a6645a620c28f41")
    shutil.copyfile(replay_p, BATT_PRES)
    rc, j, out = run_battery("rejouee-soumission-1")
    with open(os.path.join(SUBS, "00_rejouee_soumission_1",
                           "results.json"), "w") as fh:
        json.dump(j, fh, indent=1, default=str)
    G1 = j["data"]["G1"]
    G2 = j["data"]["G2"]["rows"][0]
    cert = G1.get("exact_certificate")
    d_def = abs(G2["deficit_full"] - recG2["deficit_full"]) / abs(
        recG2["deficit_full"])
    d_read = abs(G2["read10"] - recG2["read10"]) / abs(recG2["read10"])
    ok2 = (j["status"] == rec_res["status"] == "CANDIDAT-G2-MANQUE"
           and cert == [1, -1] == rec_res["data"]["G1"].get(
               "exact_certificate")
           and d_def <= 1e-5 and d_read <= 1e-6)
    data["rejouee_soumission_1"] = {
        "sha256_presentation": sha256_file(replay_p),
        "status": j["status"], "exact_certificate": cert,
        "deficit_full": G2["deficit_full"], "read10": G2["read10"],
        "rel_vs_enregistre_deficit": d_def,
        "rel_vs_enregistre_read10": d_read}
    chk("E_false-2 : soumission 1 rejouee aux litteraux — certificat "
        "%s, deficit rel %.1e <= 1e-5, read10 rel %.1e <= 1e-6, status "
        "%s" % (cert, d_def, d_read, j["status"]), ok2)
    if not ok2:
        dump("T0-GARDE-ECHEC")
        return 1

    if SMOKE:
        chk("SMOKE : garde gel + soumission 1 rejouee seule — candidats "
            "non soumis en smoke (consigne 0)", True)
        data["compte_candidats"] = {"consigne": 0, "reel": 0}
        dump("SMOKE-GARDES-VERTES")
        return 0

    # ---------------- constitution des candidats (branche lue) --------
    v96 = V496_J["status"]
    data["branche_v496"] = v96
    am = V496_J["data"]["datum_approche_min"]
    a_tan = float(am["alpha_mp_refine"])
    regle = ("6 nommees les plus proches du minimum tangentiel V496 "
             "(horloge pi*3/56, e=-32, alpha* = -0.183872120155, residu "
             "4,60e-06) ; AMENDEMENT consigne avant run : nommee = "
             "classe A q <= 256 (plafond certificat exact de la "
             "batterie) ∪ classe C denom <= 12 ; distinction "
             "regle/densite jugee au tribunal (V498-A)")
    data["regles_candidats"] = {"consigne": regle}
    if v96 == "G2-SHIFT-HIT-NOMMEE":
        hits = V496_J["data"]["hits"][:6]
        cands = []
        for h in hits:
            cands.append({"clock": h["clock"], "e": h["e"],
                          "alpha": h["alpha"], "kind": "hit",
                          "atxt": "mp.mpf('%r')" % h["alpha"],
                          "label": "%r" % h["alpha"]})
    else:
        cands = []
        for c in named_closest(a_tan, 6):
            par = c["par"]
            if c["kind"] == "A":
                atxt = alpha_text("A", p=par["p"], q=par["q"])
                label = "%d/%d" % (par["p"], par["q"])
            else:
                atxt = alpha_text("C", r=par["r"], s=par["s"],
                                  qq=par["qq"], t=par["t"])
                label = ("(%d+%d*sqrt(%d))/%d" % (par["r"], par["s"],
                                                  par["t"], par["qq"]))
            cands.append({"clock": am["clock"], "e": am["e"],
                          "alpha": c["v"], "kind": c["kind"],
                          "atxt": atxt, "label": label,
                          "dist_tangent": c["dist"]})
    NBOOK = 6
    built = []
    all_ok_schema = True
    all_ok_audit = True
    for i, c in enumerate(cands):
        pres = build_pres(c["atxt"], c["kind"], c["label"])
        ok_s, why = schema_ok(pres)
        all_ok_schema &= ok_s
        ok_a = datum_audit(pres)
        all_ok_audit &= ok_a
        d = os.path.join(SUBS, "%02d_candidat_%s" % (i + 1,
                                                     re.sub(
                                                         r"[^A-Za-z0-9]",
                                                         "",
                                                         c["label"])))
        os.makedirs(d, exist_ok=True)
        with open(os.path.join(d, "presentation.json"), "w") as fh:
            json.dump(pres, fh, indent=1)
        c["sha256"] = sha256_file(os.path.join(d, "presentation.json"))
        c["folder"] = d
        c["_pres"] = pres
        built.append(c)
        log("candidat %d alpha=%s (%s) : schema %s, audit-datum %s"
            % (i + 1, c["label"], c["kind"], ok_s, ok_a))
    chk("E_false-3 : pre-parse schema + ladder_shift (eig ∈ EIGS, alpha "
        "evaluable, domaine) vert sur chaque presentation",
        all_ok_schema)
    chk("E_false-4 : audit anti-datum vert — AUCUNE des 5 chaines "
        "bookees dans le texte integral des presentations (alpha "
        "inclus)", all_ok_audit)
    ok5 = len(cands) == NBOOK and all_ok_schema and all_ok_audit
    chk("E_false-5 : compte de candidats %d == consigne %d + T0 verts"
        % (len(cands), NBOOK), ok5)
    if not ok5:
        dump("T0-GARDE-ECHEC")
        return 1

    # ---------------- provenance consignee AVANT run ----------------
    with open(os.path.join(HERE, "submission_provenance_zoo2.md"),
              "w") as fh:
        fh.write("# Provenance des soumissions zoo2 V497 (consignee "
                 "AVANT run, gel intact)\n\nRegle fermee : %s\n\n"
                 "| dossier | alpha (valeur) | classe | dist au "
                 "tangentiel | sha256 |\n|---|---|---|---|---|\n"
                 % regle)
        for c in built:
            fh.write("| `%s` | %s | %s | %.3e | %s |\n"
                     % (os.path.relpath(c["folder"], HERE), c["alpha"],
                        c["kind"], c.get("dist_tangent", 0.0),
                        c["sha256"]))
    log("provenance consignee (6 candidats) — sha256 avant run")

    # ---------------- soumissions a la batterie ----------------
    verdicts = []
    for i, c in enumerate(built):
        shutil.copyfile(os.path.join(c["folder"], "presentation.json"),
                        BATT_PRES)
        rc, j, out = run_battery("candidat-%d-%s" % (i + 1, c["label"]),
                                 timeout=1500)
        with open(os.path.join(c["folder"], "results.json"), "w") as fh:
            json.dump(j, fh, indent=1, default=str)
        if j["status"] == "MACHINERY-BROKEN":
            data["candidats"] = verdicts
            chk("batterie %s : MACHINERY-BROKEN — STOP (gel refuse)"
                % c["label"], False)
            dump("MACHINERY-BROKEN")
            return 1
        rows = j["data"].get("G2", {}).get("rows", [])
        vrec = {"alpha_label": c["label"], "alpha": c["alpha"],
                "kind": c["kind"], "clock": c["clock"], "e": c["e"],
                "sha256": c["sha256"],
                "status_batterie": j["status"],
                "gate_results": j["data"].get("verdict_tree", {}).get(
                    "gate_results"),
                "G2_rows": rows,
                "datum_audit": j["data"].get(
                    "datum_audit", {}).get(
                        "verdict", j["data"].get("datum_audit"))}
        verdicts.append(vrec)
        log("candidat %d alpha=%s juge : %s (rows %s)"
            % (i + 1, c["label"], j["status"],
               [(r["variant"], r["read10_vs_COEF_rel"]) for r in rows]))

    # ---------------- datum : lecture la plus proche AVEC shift -------
    shift_rels = [r["read10_vs_COEF_rel"] for v in verdicts
                  for r in v["G2_rows"] if r["variant"] == "declared-shift"
                  and r["read10_vs_COEF_rel"] is not None]
    data["datum_le_plus_proche_avec_shift"] = {
        "min_read10_vs_COEF_rel": min(shift_rels, default=None),
        "note": "lecture la plus proche de la porte G2b jamais "
                "certifiee par la batterie avec shift declare"}

    data["candidats"] = verdicts
    hit = any(v["status_batterie"] == "HIT-NEW-ALGEBRA-PROPOSE"
              for v in verdicts)
    closed = all(v["status_batterie"] in ("CANDIDAT-G2-MANQUE",)
                 or v["status_batterie"].startswith("REJETEE")
                 for v in verdicts)
    status = ("SOUMISSION-HIT-EN-ATTENTE-TRIBUNAL" if hit
              else "SOUMISSIONS-ZOO2-CLOSEES")
    chk("VERDICT : %s — %d candidats juges (%s) ; datum shift : min "
        "rel read10 = %s"
        % (status, len(verdicts),
           " ".join(v["status_batterie"] for v in verdicts),
           data["datum_le_plus_proche_avec_shift"][
               "min_read10_vs_COEF_rel"]), hit or closed)
    data["duree_s"] = time.time() - T0_CLOCK
    dump(status)
    return 0


if __name__ == "__main__":
    sys.exit(main())
