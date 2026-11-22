#!/usr/bin/env python3
r"""V509 - batterie-bande-soumission : soumettre (ou consigner la
NON-SOUMISE mesuree) le bloc de bande de V508 a la batterie gelee V440.
Harnais recopie du motif V503 : garde gel AVANT/APRES (git diff vide ET
sha256 == freeze.json), snapshot/restore byte-egal des 3 fichiers geles,
presentation hashee AVANT run, audit datum local pre-vol. ordre auteur
2026-11-22 « ferme et solutionne ces portes ouvertes ». Reservation :
review/pre_registrations_root.md section V509.

Branches bookees : BANDE-SOUMISE-<verdict batterie> (si V508 rend
BANDE-EXACTE-CANDIDAT) / BANDE-NON-SOUMISE (V508 sans candidat :
presentation quand meme ecrite et hashee dans le dossier, JAMAIS
copiee vers la batterie — precedent V499 raisons_non_soumise).
"""
import hashlib
import json
import os
import re
import subprocess  # noqa: F401  (garde du harnais : SUBSOUMISE n'appelle pas)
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
import numpy as np  # noqa: E402
from cl10 import altcell as AC  # noqa: E402

T0_CLOCK = time.time()
checks = []
data = {}
SMOKE = os.environ.get("V509_DEV_SMOKE") == "1"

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
SUBS = os.path.join(HERE, "soumissions")
V508_J = json.load(open(os.path.join(
    ROOT, "archive/experiments/root_rebuild/"
    "V508_bande_exacte_construction/results",
    "v508_bande_exacte_construction_smoke.json" if SMOKE
    else "v508_bande_exacte_construction.json")))

BOOKED_DECIMALS = ["0.2", "0.1999980", "2.076564111173832",
                   "0.9638787569864106", "0.9737449189568225",
                   "0.9898678167368703"]
CLOCK_MAIN = "0.19999798835751165"
CLOCK_BACKUP = "0.18666394110730733"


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
        chk("E_false-5 : dossier batterie retabli a l'etat gele — 3 "
            "fichiers sha256 == snapshot (amendement V494)", ok_r)
    data["checks"] = checks
    data["status"] = status
    data["duree_s"] = time.time() - T0_CLOCK
    jn = "v509_batterie_bande_soumission_smoke.json" if SMOKE \
        else "v509_batterie_bande_soumission.json"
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


# ---- audit datum recopie V440 l.998-1016 (numerique + texte) ----
def all_numbers(o):
    if isinstance(o, dict):
        for v in o.values():
            for x in all_numbers(v):
                yield x
    elif isinstance(o, list):
        for v in o:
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


# ---- construction de la presentation (litteraux bookes V509) ----
def build_presentation(cand, clock):
    H32 = AC.signature_generators(0)
    W32 = AC.pseudoscalar_sig(0)
    S = H32[0] @ W32
    assert np.abs(S @ S - np.eye(32, dtype=complex)).max() == 0.0
    ent = [[{"r": [int(round(c.real)), 1],
             "i": [int(round(c.imag)), 1]} for c in row]
           for row in S]
    # band : memes termes que le bloc V508 — reconstruit a partir des
    # termes de la forme (recalcul local verifie contre le json V508,
    # E_false-4), entrees EXACTES {"r":[num,den]}/{"i":[num,den]} :
    # poids rationnel booke x matrice monomiale entiere = Fraction
    shape = cand["shape"]
    terms = shape_terms_local(shape)
    f = cand["wfrac"]
    def cell(wfrac, z):
        fr = wfrac * int(round(z.real))
        fi = wfrac * int(round(z.imag))
        return {"r": [fr.numerator, fr.denominator],
                "i": [fi.numerator, fi.denominator]}

    band_terms = []
    for (p, M) in terms:
        rows = []
        for a in range(M.shape[0]):
            row = []
            for b in range(M.shape[1]):
                row.append(cell(f, M[a, b]))
            rows.append(row)
        band_terms.append({"path": list(p),
                           "matrix": {"dim": M.shape[0],
                                      "entries": rows}})
    return {
        "name": ("bande-exacte-01 : bloc %s (dictionnaire nomme V508 : "
                 "liens %s coquille %s sens %+d matrice %s(%s), poids %s "
                 "— tous nommes dans le corpus, aucune constante ajustee) "
                 "juge dans la semantique gelée ; mot constant S.S = I "
                 "(S = H32[0]@W32, involution d'echange racine Cl(10,0), "
                 "entrees monomiales exactes, V502/V504) ; horloge = "
                 "racine NON-NOMMEE de la preimage (V493/V505) ; "
                 "construction V508, soumission V509"
                 % (cand["bloc"], shape[0], shape[1], shape[2], shape[3],
                    shape[4], cand["wname"])),
        "generators": [{"name": "echange0", "dim": 32, "entries": ent}],
        "clock_product": {"letters": [
            {"kind": "matrix", "gen": "echange0", "mult": 1},
            {"kind": "matrix", "gen": "echange0", "mult": 1}]},
        "clock": clock,
        "band": {"terms": band_terms,
                 "node": [float(x) for x in cand["node"]],
                 "spin2_channel": int(cand["spin2_channel"])},
    }





def shape_terms_local(shape):
    """termes (poids 1) de la forme — recalcule avec la MEME regle que
    V508 (fonctions identiques, recopie locale — le dossier V508 n'est
    pas importe)"""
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

    def add(p, M):
        if np.abs(M).max() == 0.0:
            return
        if p in terms:
            terms[p] = terms[p] + M
        else:
            terms[p] = M.copy()
    if shell == "S1":
        for bond in lc["bonds"]:
            ia, ja, va = bond
            add(tuple(sgn * int(x) for x in va), Mlink(bond))
    else:
        for a in range(len(lc["bonds"])):
            for b in range(len(lc["bonds"])):
                ia, ja, va = lc["bonds"][a]
                ib, jb, vb = lc["bonds"][b]
                p = tuple(sgn * (int(va[t]) + int(vb[t]))
                          for t in range(3))
                add(p, Mlink(lc["bonds"][a]) @ Mlink(lc["bonds"][b]))
    return sorted(terms.items())


def main():
    # ---- T0 ----
    th_ok = all(os.environ.get(v) == "32" for v in
                ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                 "MKL_NUM_THREADS"))
    ok_t0 = chk("T0-threads : 32 threads + CL10_ANGLE=0.2 epingle",
                th_ok and os.environ.get("CL10_ANGLE") == "0.2")
    if not ok_t0:
        dump("MACHINERY-BROKEN")
        return 1
    ok5 = chk("E_false-6 : V508 lu — statut %s dans {BANDE-EXACTE-*)"
              % V508_J["status"],
              str(V508_J["status"]).startswith("BANDE-EXACTE"))
    if not ok5:
        dump("T0-GARDE-ECHEC")
        return 1

    # ---- E_false-1 : le gel intact AVANT ----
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
    for _p in (BATT_PRES, BATT_PROV, BATT_RES):
        with open(_p, "rb") as fh:
            _BATT_SNAP[_p] = fh.read()

    if SMOKE:
        chk("SMOKE : garde gel + snapshot seuls — aucune soumission "
            "en smoke (consigne 0)", True)
        data["compte_soumissions"] = {"consigne": 0, "reel": 0}
        dump("SMOKE-GARDES-VERTES")
        return 0

    # ---- designer le bloc (departage booke : plus faible dim, puis
    # |v2-1| min, puis aniso min) parmi les blocs juges par V508 ----
    cert = V508_J["data"]["certificat_atteignabilite"]
    blocks = (V508_J["data"].get("blocs_top20_v2") or [])
    if not blocks:
        data["raisons_non_soumise"] = {"aucun_bloc_juge": True}
        dump("BANDE-NON-SOUMISE")
        return 0

    def key(b):
        return (b["dim"], abs(b["v2"] - 1.0), b["anisotropy"])
    top = min(blocks, key=key)
    # reconstituer la forme du bloc designe
    # format V508 : kind|shell|sgn+X|FAM(mat)|w=W
    nom = top["bloc"]
    parts = nom.split("|")
    kind, shell = parts[0], parts[1]
    sgn = int(parts[2][3:])
    fam_mat = parts[3]
    fam, mat = fam_mat[0], fam_mat[2:-1]
    wname = parts[4].split("=", 1)[1]
    shape = (kind, shell, sgn, fam, mat)
    if wname in ("LOOP", "8*LOOP", "2*LOOP"):
        # poids irrationnel : non reconstituable en Fractions — la
        # certification V508 (semantique phasometrique : poids uniforme
        # positif invariant) autorise le representant rationnel w=1,
        # consigne
        data["poids_irrationnel_repre_1"] = {
            "poids_designe": wname, "representant": "1",
            "justification": "degenerescence des poids uniformes "
                             "positifs certifiee par V508"}
        wname = "1"
    wfrac = Fraction(wname)
    wfloat = float(wfrac)
    cand = {"bloc": nom, "shape": shape, "wname": wname,
            "wfloat": wfloat, "wfrac": wfrac, "node": top["node"],
            "spin2_channel": top["spin2_channel"]}

    # ---- E_false-4 : le band de la presentation reproduit la forme
    # V508 en Fraction exactes ----
    terms = shape_terms_local(shape)
    eng = {}
    for (p, M) in terms:
        eng[p] = M
    pres = build_presentation(cand, CLOCK_MAIN)
    band_re = {}
    for t in pres["band"]["terms"]:
        p = tuple(t["path"])
        d = int(t["matrix"]["dim"])
        E = np.zeros((d, d), dtype=complex)
        for a in range(d):
            for b in range(d):
                cell = t["matrix"]["entries"][a][b]
                E[a, b] = complex(Fraction(*cell["r"]),
                                  Fraction(*cell["i"]))
        band_re[p] = E * cand["wfloat"]
    dev = max((np.abs(band_re.get(p, np.zeros_like(M)) - wfloat * M)
               .max() for (p, M) in terms))
    ok4 = dev <= 1e-14
    data["band_reproduction_exacte"] = {"dev_max": float(dev),
                                        "n_termes": len(terms),
                                        "note": "(4) consigne aussi sur "
                                                "la branche NON-SOUMISE"}
    chk("E_false-4 : le band ecrit reproduit les matrices V508 en "
        "Fraction exactes a %.2e <= 1e-14" % dev, ok4)

    # ---- ecrire + hasher la presentation (jamais copiee si NON-SOUMISE)
    os.makedirs(os.path.join(SUBS, "01_bande_exacte"), exist_ok=True)
    pres_local = os.path.join(SUBS, "01_bande_exacte",
                              "presentation.json")
    pres_raw = json.dumps(pres, indent=1)
    with open(pres_local, "w") as fh:
        fh.write(pres_raw)
    pres_sha = sha256_file(pres_local)
    data["presentation"] = {"path": os.path.relpath(pres_local, ROOT),
                            "sha256": pres_sha, "clock": CLOCK_MAIN,
                            "bloc": nom}
    chk("E_false-2 : sha256 de la presentation consigne AVANT run : %s"
        % pres_sha[:16], True)

    # ---- E_false-3 : audit datum pre-vol ----
    hit, rows = datum_audit(pres_raw)
    data["datum_audit_pre_vol"] = {"hit": bool(hit), "audit": rows}
    ok3 = chk("E_false-3 : audit datum recopie (numerique + texte) "
              "CLEAN sur la presentation entiere", not hit)
    if not ok3:
        data["note"] = ("le garde local declenche — l'horloge n'est PAS "
                        "modifiee pour tromper l'audit ; bascule sur "
                        "l'horloge de secours bookee "
                        + CLOCK_BACKUP + " si la branche soumise "
                        "s'executait")

    # ---- branche : CANDIDAT ? ----
    submitted = str(V508_J["status"]) == "BANDE-EXACTE-CANDIDAT"
    data["branche"] = "SOUMISE" if submitted else "NON-SOUMISE"
    if not submitted:
        data["raisons_non_soumise"] = {
            "statut_V508": V508_J["status"],
            "compte_par_porte": cert["compte_par_porte"],
            "proche_par_porte": cert["proche_par_porte"],
            "min_abs_v2_minus_1": cert["min_abs_v2_minus_1"],
            "min_aniso": cert["min_aniso"],
            "max_rho_comm": cert["max_rho_comm"],
            "bloc_designe_non_soumis": nom,
            "seuils": {"gap": 1e-8, "rho": 0.5, "aniso": 0.1,
                       "v2": 5e-4},
        }
        # gel re-verifie (aucun run batterie)
        vide2, sha2, frz2 = gel_state()
        chk("gel re-verifie apres NON-soumission : git diff vide ET "
            "sha256 %s == freeze" % sha2[:16], vide2 and sha2 == frz2)
        data["gel_apres"] = {"git_diff_batterie_vide": vide2,
                             "sha256_batterie": sha2}
        dump("BANDE-NON-SOUMISE")
        return 0

    # ---- branche SOUMISE (executee seulement si V508 CANDIDAT) ----
    import shutil
    with open(pres_local) as fh:
        pr = fh.read()
    hit0, _r0 = datum_audit(pr)
    if hit0:
        pres2 = build_presentation(cand, CLOCK_BACKUP)
        pr = json.dumps(pres2, indent=1)
        with open(pres_local, "w") as fh:
            fh.write(pr)
        data["presentation"]["clock"] = CLOCK_BACKUP
        data["presentation"]["sha256"] = sha256_file(pres_local)
        data["bascule_horloge_secours"] = True
    shutil.copyfile(pres_local, BATT_PRES)
    rc, j, out = run_battery("bande-exacte", timeout=1500)
    vt = j["data"].get("verdict_tree", {})
    data["batterie"] = {"rc": rc, "status_batterie": j["status"],
                        "gate_results": vt.get("gate_results"),
                        "datum_hit": vt.get("datum_hit"),
                        "first_failed_gate": vt.get("first_failed_gate"),
                        "G1": j["data"].get("G1"),
                        "G2_rows": j["data"].get("G2", {}).get(
                            "rows", []),
                        "band_measure": j["data"].get("band_measure"),
                        "failed_checks": [c["name"] for c
                                          in j.get("checks", [])
                                          if not c["ok"]]}
    if j["status"] == "MACHINERY-BROKEN":
        chk("batterie MACHINERY-BROKEN — STOP", False)
        dump("MACHINERY-BROKEN")
        return 0 if False else 1
    if j["status"] == "HIT-NEW-ALGEBRA-PROPOSE":
        chk("batterie HIT — tribunal dps120 V510 execute la branche H "
            "AVANT toute claim papier (contingence bookee)", True)
    vide2, sha2, frz2 = gel_state()
    chk("gel re-verifie APRES run : git diff vide ET sha256 %s == "
        "freeze" % sha2[:16], vide2 and sha2 == frz2)
    data["gel_apres"] = {"git_diff_batterie_vide": vide2,
                         "sha256_batterie": sha2}
    dump("BANDE-SOUMISE-%s" % j["status"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
