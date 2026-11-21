#!/usr/bin/env python3
r"""V494 - zoo de presentations a cloture exacte soumises a la batterie
gelee V440 (booking 2026-11-21, ordre auteur « construit l'algebre
nouvelle » ; MEME ordre que V493 ; branche selon le status du json
V493).

CONTRAINT ABSOLUE conservee : AUCUNE modification du code de la
batterie. Garde au debut du run : git diff --name-only HEAD -- la
batterie V440 vide ET sha256 du .py == freeze.json ; sinon
MACHINERY-BROKEN + exit 1 (la batterie se refuse elle-meme au run ;
cette garde est redondante par convention, consigne ADDENDA quater).
Seuls presentation.json et submission_provenance.md du dossier V440
sont touches — ce sont des DONNEES de soumission, pas le gel.
AMANDEMENT consigne au pli (2026-11-21) : en realite le run touche
AUSSI le dump officiel results/ de la batterie (le header original
disait « presentation.json du dossier V440 = derniere jugee ») ; le
run officiel avait laisse la derniere jugee en presentation.json et
re-dump dans results/ — dossier retabli a l'etat gele au pli (sha256
== git HEAD), et le code retablit desormais les 3 fichiers a chaque
sortie (snapshot apres le garde du gel, restauration dans dump(),
garde E_false-6).

Garde prealable rejouee : la soumission 1 (presentation.json du commit
4a35e104, extraite par git show dans un fichier HORS dossier puis
copiee en presentation.json) est rejugee ; les litteraux du 25e
compagnon doivent sortir : G1 certificat EXACT (1,-1) ; G2 deficit
0,00037745420460608717 a 1e-5 RELATIF ; read10 2,8682652741482394e+17
a 1e-6 RELATIF. Le sha256 de la soumission rejouee est consigne. Puis
la soumission suivante remplace presentation.json (historique preserve
par git + archive par soumission dans soumissions/).

Candidats (regles fermees consignees AVANT run) :
- Branche V493 = G2-PREIMAGE-RATIONNELLE : un candidat par point
  RATIONNELLE-PI hors censitaire de la preimage (cap 4, ordre de
  residu croissant).
- Branche V493 = G2-PREIMAGE-CARTOGRAPHIEE (attendu) : 6 candidats =
  les 6 horloges pi*p/q (q <= 256, reduites, hors censitaires, non
  scannees par V445-V447) les plus proches de la preimage G2b
  (distances mesurees et consignees par V493, champ
  farey_proximite_par_classe), 2 par classe de denominateurs
  {q <= 32, 32 < q <= 96, 96 < q <= 256} — la cloture sous la
  grammaire etant exigee (k <= 64, consigne grammaire_closure du json
  V493).
Grammaire = celle de la soumission 1 recopiee comme squelette : 72
lettres de rotation dim 8, 6 etages x 12, plans pairs (0,1),(2,3),
(4,5),(6,7) repetes, m_let ∈ {1,2,3} repartis comme la soumission 1
(motifs de mots V438/V333 relus) — l'horloge est le SEUL degre de
liberte. Cloture certifiee : W(g*) = +-I cherche pour k <= 64, dev
float64 <= 1e-14 avant soumission ; la batterie re-certifie en exact.

Audit anti-datum (booke, avant chaque soumission) : le texte de la
presentation ne contient AUCUNE des chaines bookees
"0.9638787569864106", "2.076564111173832", "0.9644132015482024",
"0.1999980", "0.9898678167368703" ; l'horloge de chaque candidat est
construite par la regle « plus proche de la preimage MESUREE par V493 »
— la construction suit la mesure, pas l'inverse — provenance consignee
dans submission_provenance.md (edite, pas le code de la batterie) avec
sha256 AVANT run.

E_false 5 : (1) sha256 batterie == freeze.json et git diff batterie
vide ; (2) soumission 1 rejouee aux litteraux ; (3) chaque presentation
passe le pre-parse de schema HORS batterie (dimensions uniques,
grammaire) ; (4) audit anti-datum vert sur chaque json (chaines
absentes) ; (5) T0 gpu/threads + compte de candidats == consigne ;
(6, AMANDEMENT du pli) dossier batterie retabli a l'etat gele a chaque
sortie (3 fichiers sha256 == snapshot).
Echec : dump T0-GARDE-ECHEC + exit 1.

Verdicts bookees : tous les candidats juges CANDIDAT-G2-MANQUE (ou
REJETEE) -> SOUMISSIONS-ZOO-CLOSEES ; au moins un candidat passe toutes
les portiques evaluees -> SOUMISSION-HIT-EN-ATTENTE-TRIBUNAL (V495
branche A obligatoire au pli). Datum consigne : min |deficit_full -
REQ_DEF| et min |read10/COEF - 1| sur les candidats (lecture la plus
proche de la porte jamais certifiee par la batterie).

Artefacts : results/v494_soumissions_zoo_presentations.json (+
_smoke) ; soumissions archivees dans le dossier V494 (soumissions/) ;
dossier V440 retabli a l'etat gele a la sortie (amendement). Duree attendue
<= 30 min. Scope v494soumissions.
"""
import hashlib
import json
import math
import os
import re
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

import numpy as np         # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

from cl10.paths import exp  # noqa: E402

T0_CLOCK = time.time()
checks = []
data = {}
SMOKE = os.environ.get("V494_DEV_SMOKE") == "1"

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
V493_J = json.load(open(os.path.join(
    ROOT, "archive/experiments/root_rebuild/V493_preimage_porte_G2",
    "results", "v493_preimage_porte_G2.json")))

FORBIDDEN = ["0.9638787569864106", "2.076564111173832",
             "0.9644132015482024", "0.1999980", "0.9898678167368703"]
COMMIT_S1 = "4a35e104"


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
        chk("E_false-6 (amendement du pli) : dossier batterie retabli a "
            "l'etat gele — 3 fichiers (presentation, provenance, dump "
            "results/) sha256 == snapshot", ok_r)
    data["checks"] = checks
    data["status"] = status
    jn = ("v494_soumissions_zoo_presentations_smoke.json" if SMOKE
          else "v494_soumissions_zoo_presentations.json")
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


def jload(name):
    with open(exp(name, "results", "%s.json" % name.lower())) as fh:
        return json.load(fh)


V411_J = jload("V411_planes_full_two_contact_tribunal")["data"]
COEF = float(V411_J["coef"])
REQ_DEF = (COEF / 3.0) ** 0.1


def git(args):
    return subprocess.run(["git", "-C", ROOT] + args,
                          capture_output=True, text=True, check=True).stdout


def run_battery(tag, timeout=1500):
    r = subprocess.run([sys.executable, BATT_PY], cwd=BATT_DIR,
                       capture_output=True, text=True, timeout=timeout)
    with open(BATT_RES) as fh:
        j = json.load(fh)
    log("batterie %s : status %s (rc %d, %.0f s)"
        % (tag, j["status"], r.returncode, time.time() - T0_CLOCK))
    return r.returncode, j, r.stdout


# ---------------- the frozen grammar skeleton (recopie de la
# ---------------- soumission 1, commit 4a35e104) ---------------------
def skeleton_letters():
    out = []
    for _ in range(6):
        for plane in ((0, 1), (2, 3), (4, 5), (6, 7)):
            for m in (1, 2, 3):
                out.append({"kind": "rotation", "dim": 8,
                            "plane": [plane[0], plane[1]], "mult": m})
    return out


def build_pres(p, q):
    return {
        "name": ("zoo-v494-%d%d : transposition-planaire de la structure "
                 "certifiee six-etages (6 etages x multiplicateurs "
                 "{1,2,3} x 4 plans, 72 lettres) dans la grammaire de "
                 "rotation geldee V440 ; horloge pi*%d/%d = horloge a "
                 "cloture exacte la plus proche de la preimage G2b "
                 "MESUREE par V493 dans sa classe de denominateurs - "
                 "construction deleguee par l'auteur le 2026-11-21, "
                 "voir submission_provenance.md" % (p, q, p, q)),
        "generators": [],
        "clock_product": {"letters": skeleton_letters()},
        "clock": "pi*%d/%d" % (p, q),
    }


def schema_ok(pres):
    """pre-parse HORS batterie (E_false 3) : grammaire gelée V440,
    dimensions uniques."""
    if not isinstance(pres.get("name"), str):
        return False, "name"
    if not isinstance(pres.get("generators"), list):
        return False, "generators"
    letters = pres.get("clock_product", {}).get("letters")
    if not isinstance(letters, list) or not letters:
        return False, "letters"
    dims = set()
    for L in letters:
        if L.get("kind") != "rotation":
            return False, "kind"
        dims.add(L.get("dim"))
        pl = L.get("plane")
        if (not isinstance(pl, list) or len(pl) != 2 or pl[0] >= pl[1]
                or pl[0] < 0 or pl[1] >= L.get("dim", 0)):
            return False, "plane"
        if not isinstance(L.get("mult"), int) or L["mult"] < 1:
            return False, "mult"
    if len(dims) != 1 or None in dims:
        return False, "dimensions non uniques %s" % sorted(
            map(str, dims))
    clk = pres.get("clock")
    if not (isinstance(clk, str)
            and re.fullmatch(r"pi\*\d+/\d+", clk)):
        return False, "clock"
    p, q = (int(x) for x in clk[3:].split("/"))
    if math.gcd(p, q) != 1 or q > 256:
        return False, "clock hors certificat (q <= 256, reduite)"
    return True, ""


def closure_f64(p, q, kmax=64):
    """W(g) = produit des 72 lettres (8x8) ; cherche k <= kmax avec
    W^k = +-I, dev float64 <= 1e-14."""
    g = math.pi * p / q
    W = np.eye(8)
    for L in skeleton_letters():
        a, b = L["plane"]
        th = L["mult"] * g
        R = np.eye(8)
        c, s = math.cos(th), math.sin(th)
        R[a, a] = c
        R[a, b] = -s
        R[b, a] = s
        R[b, b] = c
        W = W @ R
    Wk = np.eye(8)
    I8 = np.eye(8)
    for k in range(1, kmax + 1):
        Wk = Wk @ W
        ep = float(np.max(np.abs(Wk - I8)))
        em = float(np.max(np.abs(Wk + I8)))
        if min(ep, em) <= 1e-14:
            return {"k": k, "signe": (-1 if em < ep else 1),
                    "dev": min(ep, em), "fermee": True}
    return {"k": None, "fermee": False, "dev": None, "signe": None}


def datum_audit(pres):
    txt = json.dumps(pres, sort_keys=True)
    return all(s not in txt for s in FORBIDDEN)


# ---------------- main ----------------
def main():
    # ---------------- T0-gpu + threads ----------------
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
                ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"))
    chk("T0-threads : 32 threads + CL10_ANGLE=0.2 epingle",
        th_ok and os.environ.get("CL10_ANGLE") == "0.2")

    # ---------------- E_false 1 : le gel intact ----------------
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

    # snapshot de l'etat gele du dossier batterie (amendement du pli) :
    # les runs remplacent presentation.json et re-dumpent results/ ;
    # dump() retablit les 3 fichiers a chaque sortie.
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
    import shutil
    shutil.copyfile(replay_p, BATT_PRES)
    rc, j, out = run_battery("rejouee-soumission-1")
    with open(os.path.join(SUBS, "00_rejouee_soumission_1",
                           "results.json"), "w") as fh:
        json.dump(j, fh, indent=1, default=str)
    G1 = j["data"]["G1"]
    G2 = j["data"]["G2"]["rows"][0]
    cert = G1.get("exact_certificate")
    ok_cert = cert == [1, -1] == rec_res["data"]["G1"].get(
        "exact_certificate")
    d_def = abs(G2["deficit_full"] - recG2["deficit_full"]) / abs(
        recG2["deficit_full"])
    d_read = abs(G2["read10"] - recG2["read10"]) / abs(recG2["read10"])
    ok2 = (j["status"] == rec_res["status"] == "CANDIDAT-G2-MANQUE"
           and ok_cert and d_def <= 1e-5 and d_read <= 1e-6
           and abs(G2["deficit_full"] - 3.7745420460608717e-4)
           <= 1e-5 * 3.7745420460608717e-4)
    data["rejouee_soumission_1"] = {
        "sha256_presentation": sha256_file(replay_p),
        "status": j["status"], "exact_certificate": cert,
        "deficit_full": G2["deficit_full"], "read10": G2["read10"],
        "rel_vs_enregistre_deficit": d_def,
        "rel_vs_enregistre_read10": d_read,
        "litteraux_ledger": {"deficit": "3,77e-4", "read10": "2,87e17",
                             "certificat": "(1,-1)"}}
    chk("E_false-2 : soumission 1 rejouee aux litteraux — certificat "
        "%s, deficit %.6e (rel %.1e <= 1e-5), read10 %.6e (rel %.1e "
        "<= 1e-6), status %s" % (cert, G2["deficit_full"], d_def,
                                 G2["read10"], d_read, j["status"]), ok2)
    if not ok2:
        dump("T0-GARDE-ECHEC")
        return 1

    if SMOKE:
        chk("SMOKE : garde (1) + soumission 1 rejouee seule — candidats "
            "non soumis en smoke (consigne 0)", True)
        data["compte_candidats"] = {"consigne": 0, "reel": 0}
        dump("SMOKE-GARDES-VERTES")
        return 0

    # ---------------- constitution des candidats ----------------
    v93 = V493_J["status"]
    cands = []
    if v93 == "G2-PREIMAGE-RATIONNELLE":
        pts = ([r for r in V493_J["data"].get("racines_G2a", [])
                if r.get("classification", {}).get("class")
                == "RATIONNELLE-PI"] +
               [r for r in V493_J["data"].get("intervalles_G2b", [])
                if r.get("classification", {}).get("class")
                == "RATIONNELLE-PI"])
        pts.sort(key=lambda r: float(r.get("resid",
                                           r.get("resid_centre"))))
        seen = set()
        for r in pts[:4]:
            expr = r["classification"]["expr"]
            if expr in seen:
                continue
            seen.add(expr)
            p_, q_ = (int(x) for x in expr[3:].split("/"))
            cands.append({"clock": expr, "p": p_, "q": q_,
                          "origine": "point RATIONNELLE-PI de la "
                                     "preimage V493",
                          "dist_consquee": float(r.get(
                              "resid", r.get("resid_centre")))})
        NBOOK = len(cands)
    else:
        NBOOK = 6
        farey = V493_J["data"]["farey_proximite_par_classe"]
        for cls in ("q<=32", "32<q<=96", "96<q<=256"):
            for c in farey.get(cls, []):
                if len([x for x in cands if x["cls"] == cls]) >= 2:
                    break
                if not c["grammaire_closure"]["fermee"]:
                    continue
                cands.append({"clock": c["clock"], "p": c["p"],
                              "q": c["q"], "cls": cls,
                              "origine": "plus proche de la preimage "
                                         "G2b mesuree (classe %s)" % cls,
                              "dist_consquee": c["dist_to_preimage"]})
    data["branche_v493"] = v93
    data["regles_candidats"] = {
        "consigne": ("cap 4 par residu croissant (branche "
                     "G2-PREIMAGE-RATIONNELLE)" if
                     v93 == "G2-PREIMAGE-RATIONNELLE" else
                     "6 candidats, 2 par classe de denominateurs "
                     "{q<=32, 32<q<=96, 96<q<=256}, horloges pi*p/q "
                     "(q<=256) hors censitaires non scannees les plus "
                     "proches de la preimage G2b mesuree par V493, "
                     "cloture grammaticale exigee (k<=64)"),
        "n_candidats_lu": len(cands)}
    log("branche %s : %d candidats (consigne %d)" % (v93, len(cands),
                                                     NBOOK))

    # ---------------- construction + gardes hors batterie ----------------
    built = []
    all_ok_schema = all_ok_audit = True
    for i, c in enumerate(cands):
        pres = build_pres(c["p"], c["q"])
        ok_s, why = schema_ok(pres)
        all_ok_schema &= ok_s
        ok_a = datum_audit(pres)
        all_ok_audit &= ok_a
        clo = closure_f64(c["p"], c["q"])
        c["closure_f64"] = clo
        c["schema_ok"] = ok_s
        c["datum_audit_ok"] = ok_a
        d = os.path.join(SUBS, "%02d_candidat_%s" % (i + 1,
                                                     c["clock"].replace(
                                                         "*", "")))
        os.makedirs(d, exist_ok=True)
        with open(os.path.join(d, "presentation.json"), "w") as fh:
            json.dump(pres, fh, indent=1)
        c["sha256"] = sha256_file(os.path.join(d, "presentation.json"))
        c["folder"] = d
        c["_pres"] = pres
        built.append(c)
        log("candidat %d %s : schema %s, audit-datum %s, cloture f64 "
            "k=%s sign=%s dev=%s" % (i + 1, c["clock"], ok_s, ok_a,
                                     clo["k"], clo["signe"], clo["dev"]))
    chk("E_false-3 : pre-parse de schema vert sur chaque presentation "
        "(hors batterie, dimensions uniques, grammaire rotation gelée)",
        all_ok_schema)
    chk("E_false-4 : audit anti-datum vert — AUCUNE des 5 chaines "
        "bookees dans le texte des presentations", all_ok_audit)
    ok5 = (len(cands) == NBOOK and all_ok_schema and all_ok_audit)
    chk("E_false-5 : compte de candidats %d == consigne %d + T0 verts"
        % (len(cands), NBOOK), ok5)
    if not ok5:
        dump("T0-GARDE-ECHEC")
        return 1

    # ---------------- provenance consignee AVANT run ----------------
    with open(BATT_PROV, "a") as fh:
        fh.write(
            "\n\n## Provenance des soumissions V494 (consignee AVANT "
            "run, gel intact)\n\n"
            "Ordre auteur 2026-11-21 « construit l'algebre nouvelle » ; "
            "branche lue du json V493 : %s. Regle fermee consignee au "
            "plan V494 : %s. La grammaire est la transposition-planaire "
            "certifiee de la soumission 1 (72 lettres de rotation dim 8, "
            "6 etages x 12, plans pairs repetes, m_let ∈ {1,2,3}) — "
            "l'horloge est le seul degre de liberte. Les horloges sont "
            "les points d'horloge a cloture exacte (k <= 64 sous la "
            "grammaire) LES PLUS PROCHE de la preimage G2b MESUREE par "
            "V493 (distances consignees au json V493) — la construction "
            "suit la mesure, pas l'inverse ; les decimales du datum sont "
            "INTERDITES au texte (audit V440). sha256 de chaque "
            "presentation avant soumission :\n"
            % (v93, data["regles_candidats"]["consigne"]))
        for c in cands:
            fh.write("- %s : %s (cloture f64 k=%s, signe %s, dev %s ; "
                     "distance a la preimage consquee %s)\n"
                     % (c["clock"], c["sha256"], c["closure_f64"]["k"],
                        c["closure_f64"]["signe"],
                        c["closure_f64"]["dev"],
                        c["dist_consquee"]))
    log("provenance consignee (%d candidats) — sha256 avant run"
        % len(cands))

    # ---------------- soumissions a la batterie ----------------
    verdicts = []
    for i, c in enumerate(cands):
        shutil.copyfile(os.path.join(c["folder"], "presentation.json"),
                        BATT_PRES)
        rc, j, out = run_battery("candidat-%d-%s" % (i + 1, c["clock"]),
                                 timeout=1500)
        with open(os.path.join(c["folder"], "results.json"), "w") as fh:
            json.dump(j, fh, indent=1, default=str)
        if j["status"] == "MACHINERY-BROKEN":
            data["candidats"] = verdicts
            chk("batterie %s : MACHINERY-BROKEN — STOP (gel refuse)"
                % c["clock"], False)
            dump("MACHINERY-BROKEN")
            return 1
        rows = j["data"].get("G2", {}).get("rows", [])
        vrec = {"clock": c["clock"], "sha256": c["sha256"],
                "status_batterie": j["status"],
                "gate_results": j["data"].get("verdict_tree",
                                              {}).get("gate_results"),
                "G2_rows": rows, "closure_f64": c["closure_f64"],
                "origine": c["origine"],
                "dist_consquee": c["dist_consquee"],
                "datum_audit": j["data"].get("datum_audit",
                                             {}).get("verdict",
                                                     j["data"].get(
                                                         "datum_audit"))}
        verdicts.append(vrec)
        log("candidat %d %s juge : %s" % (i + 1, c["clock"], j["status"]))

    # ---------------- datum : lecture la plus proche jamais certifiee ----
    def10_mins, rel_mins = [], []
    for v in verdicts:
        for r in v["G2_rows"]:
            if r.get("deficit_full") is not None:
                def10_mins.append(abs(r["deficit_full"] - REQ_DEF))
            if r.get("read10_vs_COEF_rel") is not None:
                rel_mins.append(r["read10_vs_COEF_rel"])
    data["datum_le_plus_proche"] = {
        "min_abs_deficit_full_minus_REQ_DEF": min(def10_mins, default=None),
        "min_read10_vs_COEF_rel": min(rel_mins, default=None),
        "note": ("lecture la plus proche de la porte G2 jamais certifiee "
                 "par la batterie gelee, sur le zoo V494")}

    data["candidats"] = verdicts
    hit = any(v["status_batterie"] == "HIT-NEW-ALGEBRA-PROPOSE"
              for v in verdicts)
    closed = all(v["status_batterie"] in ("CANDIDAT-G2-MANQUE",)
                 or v["status_batterie"].startswith("REJETEE")
                 for v in verdicts)
    status = ("SOUMISSION-HIT-EN-ATTENTE-TRIBUNAL" if hit
              else "SOUMISSIONS-ZOO-CLOSEES")
    chk("VERDICT : %s — %d candidats jugés (%s) ; datum porte : min "
        "|deficit_full-REQ_DEF| = %s, min rel read10 = %s"
        % (status, len(verdicts),
           " ".join(v["status_batterie"] for v in verdicts),
           data["datum_le_plus_proche"][
               "min_abs_deficit_full_minus_REQ_DEF"],
           data["datum_le_plus_proche"]["min_read10_vs_COEF_rel"]),
        hit or closed)
    data["duree_s"] = time.time() - T0_CLOCK
    dump(status)
    return 0


if __name__ == "__main__":
    sys.exit(main())
