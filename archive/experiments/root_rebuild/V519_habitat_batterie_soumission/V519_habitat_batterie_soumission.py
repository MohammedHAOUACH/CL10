#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V519 - l'habitat d'echappee devant la batterie gelée : soumission de
l'instance Trotter-m* de V518 (m* rendu par V518 ; à défaut m = 8, la
meilleure instance publiée de V491) aux horloges Farey nommées de
l'habitat g ∈ {1/192, 1/160, 1/144} (V490) plus le cinquième absent
pi*1/5. (booking 2026-11-22, ordre auteur « cherche mieux que la CL10 » ;
428e experience, famille root_rebuild ; reservations
review/pre_registrations_root.md, bloc V519.)

QUESTION BOOKEE : l'unique habitat jamais mesure vivant (couche
parity-mixing V191/V407, jugée seulement par portes privées V490/V491/
V492) est-il PRESENTABLE devant la batterie gelée V440 et y atteint-il une
porte que le corpus n'a jamais franchie ? Les facteurs exp(−i·w_c·g·O_c)
ont spectre entier : certificat cyclotomique exact (forme (k, ±1) des
precedents) — certifie ICI hors batterie, consigne. Si les entrees ne sont
pas inscriptibles dans le canal exact de la batterie (lecon V499 : « not
writable as fractions within 1e-12 at denominator cap 1e6 »), soumettre
quand meme — le verdict G0 de la batterie EST le resultat, consigne
« habitat hors grammaire exacte de la suite ».

ENCODAGE (consigne) : la grammaire gelée des lettres (rotations de plan a
mult entiers x matrices constantes exactes ou flottants REELS) ne porte
pas les exponentielles exp(−i·w_c·g·O_c) — les entrees sont
transcendantes (sonde de rationalite bookee V499 : cap 1e6, tol 1e-12,
consignee par horloge) et la voie float ne porte que le reel. Les seuls
elements nommes de l'habitat inscriptibles sont les operateurs de liaison
M14 = bloch(O14, Gamma) et M50 = bloch(O50, Gamma) — entiers exacts —
soumis comme generateurs, avec le mot Trotter squelette [M14,M50,M14] x m*
comme clock_product et le générateur A(k) = −24·bloch(O14,k) +
8·bloch(O50,k) (entiers par chemin) comme band pour G3/G4. Le verdict
G0 (generateurs non unitaires, arithmetique exacte a zero tolerance) est
le resultat attendu.

STATUTS BOOKES (litteraux exacts) : HABITAT-BATTERIE-REJETEE-AU-G0 ;
HABITAT-BATTERIE-REJETEE-AU-G1G2 (attendu V407 : la lecture rung-10 de
l'habitat manque la porte de 7,8e-02) ; HABITAT-BATTERIE-REJETEE-AU-G3
(attendu V490 : v = 96g <= 0,67 < 1) ; HABITAT-VIVANT-A-JUGER si G4 est
atteinte par une presentation passant toutes les portes (escalade
tribunal V521). Aggregateur : VIVANT si une presentation passe G0-G4 ;
sinon la plus profonde porte atteinte parmi les quatre soumissions.

HARNAIS recopie de V509 : sha256 du gel V440 verifie AVANT et APRES
(git diff vide + freeze.json), snapshot/restore byte-egal des 3 fichiers
geles (presentation.json, submission_provenance.md, results json),
presentation hashee AVANT run, audit datum pre-vol (V440 l.998-1016
recopie), timeout subprocess 1500 s, log subprocess conserve dans
results/, AUCUNE retouche de V440. NE PAS soumettre d'horloge du
dictionnaire datum (sceau V505-V507) : aucune des quatre horloges n'est
un decimal reserve.

E_false : (1) ancres V191/V491 de l'instance : 56 orbites, paire (14,50),
poids (−24,+8), niveaux (−192,−192,+192,+192) a 1e-09, |T| = 96 ;
(2) le band écrit reproduit A(k) : T(Gamma) a spectre
(−192,−192,+192,+192) a 1e-09 depuis les Fractions de la presentation, et
equivariance O_h de A <= 1e-12 ; (3) spectre ENTIER de M14 et M50 a
1e-09 (le datum « facteurs a spectre entier ») ; (4) gel intact AVANT
(git diff + sha256 == freeze) et re-verifie APRES, dossier batterie
retabli a l'identique (precedent V494/V509) ; (5) T0-threads +
CL10_ANGLE epingle ; chaque run batterie : rc consigne, log sauve.
SMOKE (V519_DEV_SMOKE=1) : gardes + encodage + hashage, AUCUNE
soumission (consigne 0, precedent V509). Duree : officiel <= 10 min.
Scope v519.
"""
import hashlib
import itertools
import json
import os
import re
import shutil
import subprocess
import sys
import time
from fractions import Fraction

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "32"
os.environ["CL10_BACKEND"] = "numpy"
os.environ["CL10_ANGLE"] = "0.2"

import numpy as np         # noqa: E402
from scipy.linalg import expm  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

from cl10.altcell import FactorizedCore          # noqa: E402

SMOKE = os.environ.get("V519_DEV_SMOKE") == "1"
T0_CLOCK = time.time()
checks = []
data = {}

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
RESULTS = os.path.join(HERE, "results")

BOOKED_DECIMALS = ["0.2", "0.1999980", "2.076564111173832",
                   "0.9638787569864106", "0.9737449189568225",
                   "0.9898678167368703"]

# horloges bookees de l'habitat (V490) + le cinquieme absent ; aucune
# n'est un decimal du dictionnaire datum (sceau)
CLOCKS = [("habitat_1_192", repr(1.0 / 192.0), "1/192"),
          ("habitat_1_160", repr(1.0 / 160.0), "1/160"),
          ("habitat_1_144", repr(1.0 / 144.0), "1/144"),
          ("cinquieme_pi_5", "pi*1/5", "pi*1/5")]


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
        chk("E_false-4b : dossier batterie retabli a l'etat gele — 3 "
            "fichiers sha256 == snapshot (harnais V509)", ok_r)
    data["checks"] = checks
    data["status"] = status
    data["verdict"] = status
    data["duree_s"] = time.time() - T0_CLOCK
    jn = "v519_habitat_batterie_soumission_smoke.json" if SMOKE \
        else "v519_habitat_batterie_soumission.json"
    os.makedirs(RESULTS, exist_ok=True)
    out = os.path.join(RESULTS, jn)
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
    with open(os.path.join(RESULTS, "batterie_log_%s.txt" % tag),
              "w") as fh:
        fh.write("$ %s\n[rc %d]\n--- stdout ---\n%s\n--- stderr ---\n%s\n"
                 % (tag, r.returncode, r.stdout, r.stderr))
    log("batterie %s : status %s (rc %d, %.0f s)"
        % (tag, j["status"], r.returncode, time.time() - T0_CLOCK))
    return r.returncode, j, r.stdout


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


# ============================================================ moteur habitat
# (V491/V191 verbatim : groupe O_h, orbites, operateurs de liaison)
C = FactorizedCore((2, 2, 2), "baseline")
NS = C.nsub
GAM = np.zeros(3)

G48 = []
for _perm in itertools.permutations(range(3)):
    for _sg in itertools.product((1, -1), repeat=3):
        R3 = np.zeros((3, 3))
        for i, (p, s) in enumerate(zip(_perm, _sg)):
            R3[i, p] = s
        G48.append(R3)


def _perm_of(R3):
    out = []
    for e in range(NS):
        x = np.array([2 * C.c["digit"](e, j) - 1.0 for j in range(3)])
        y = R3 @ x
        out.append(C.c["site_index"]((int(round((y[0] + 1) / 2)),
                                      int(round((y[1] + 1) / 2)),
                                      int(round((y[2] + 1) / 2)))))
    return np.array(out)


PERM = [_perm_of(R3) for R3 in G48]
W48 = []
for P in PERM:
    W = np.zeros((NS, NS))
    for e in range(NS):
        W[P[e], e] = 1.0
    W48.append(W)


def wrap(x):
    return np.angle(np.exp(1j * x))


terms = [(i, j, v) for i in range(NS) for j in range(NS)
         for v in itertools.product((-1, 0, 1), repeat=3)]


def key(t):
    i, j, v = t
    best = None
    for R3, P in zip(G48, PERM):
        vv = tuple(int(round(x)) for x in R3 @ np.array(v))
        k = (int(P[i]), int(P[j]), vv)
        if best is None or k < best:
            best = k
    return best


orbs = {}
for t in terms:
    orbs.setdefault(key(t), []).append(t)
orb_list = sorted(orbs.values(), key=lambda m: key(m[0]))


def bloch(mem, q):
    M = np.zeros((NS, NS), dtype=complex)
    for (i, j, v) in mem:
        M[i, j] += np.exp(1j * np.dot(q, v))
    return M + M.conj().T


# instance publiee (V191/V491) : paire (14,50), poids (−24,+8) — LUS, pas
# re-solus ; les gardes E_false verifient la lecture contre l'ancre
ORBIT_A, ORBIT_B = 14, 50
W_A, W_B = -24.0, 8.0
M14 = bloch(orb_list[ORBIT_A], GAM)   # operateurs de liaison a Gamma
M50 = bloch(orb_list[ORBIT_B], GAM)
M14 = M14.real                        # a Gamma : reel entier symetrique
M50 = M50.real


def Aq(q):
    return W_A * bloch(orb_list[ORBIT_A], q) + W_B * bloch(orb_list[ORBIT_B],
                                                           q)


def band_terms_by_path():
    """A(k) = somme_v e^{i k.v} M_v — M_v entiers (l'horloge de la batterie
    porte le facteur e^{2 i pi k.path}, donc path = v et M_v = somme des
    sauts de deplacement v, poids inclus)."""
    acc = {}
    for (oi, w) in ((ORBIT_A, W_A), (ORBIT_B, W_B)):
        for (i, j, v) in orb_list[oi]:
            # semantics de bloch : M + M^dagger — le saut (i,j,v) porte
            # e^{+i k.v} en (i,j) et e^{-i k.v} en (j,i)
            acc.setdefault(tuple(v), np.zeros((NS, NS)))
            acc[tuple(v)][i, j] += w
            acc.setdefault(tuple(-np.array(v)), np.zeros((NS, NS)))
            acc[tuple(-np.array(v))][j, i] += w
    return sorted(acc.items())


def rationality_probe(M):
    """sonde V499 transposee : le plus petit denominateur (cap 1e6)
    rendant chaque entree exacte sous 1e-12 (Fraction.limit_denominator
    rend le meilleur rationnel sous le cap) ; echec consigne None."""
    worst_q = 0
    for z in M.reshape(-1):
        ok = True
        for part in (z.real, z.imag):
            f = Fraction(part).limit_denominator(10 ** 6)
            if abs(part - float(f)) > 1e-12:
                ok = False
                break
        if not ok:
            return None
        worst_q = max(worst_q, abs(Fraction(z.real).
                                   limit_denominator(10 ** 6).denominator),
                      abs(Fraction(z.imag).
                          limit_denominator(10 ** 6).denominator))
    return worst_q


def closure_k(M, cap=64, tol=1e-10):
    best, best_k, best_sign = None, None, None
    Mk = np.eye(M.shape[0], dtype=np.complex128)
    for k in range(1, cap + 1):
        Mk = Mk @ M
        eI = float(np.max(np.abs(Mk - np.eye(M.shape[0]))))
        eM = float(np.max(np.abs(Mk + np.eye(M.shape[0]))))
        dev = min(eI, eM)
        if best is None or dev < best:
            best, best_k, best_sign = dev, k, (1 if eI <= eM else -1)
        if dev <= tol:
            return k, (1 if eI <= eM else -1), dev
    return None, best_sign, best


# =========================================================== le run
def main():
    th_ok = all(os.environ.get(v) == "32" for v in
                ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                 "MKL_NUM_THREADS"))
    ok_t0 = chk("T0-threads : 32 threads + CL10_ANGLE=0.2 epingle",
                th_ok and os.environ.get("CL10_ANGLE") == "0.2")
    if not ok_t0:
        dump("MACHINERY-BROKEN")
        return 1

    # ---- E_false (1) : ancres de l'instance habitat ----------
    chk("E1a : 56 orbites exactement", len(orb_list) == 56,
        "compte %d" % len(orb_list))
    # niveaux par composante O_h du module (protocole V191 : trace par
    # bloc de projecteur) — recopie de la machinerie V491 (lam)
    def class_of(R3):
        tr, det = round(np.trace(R3)), int(round(np.linalg.det(R3)))
        if det > 0:
            if tr == 3:
                return "E"
            if tr == 0:
                return "C3"
            if tr == 1:
                return "C4"
            w, vecs = np.linalg.eigh(R3)
            ax = vecs[:, int(np.argmax(w))]
            return "C2p" if sum(abs(x) > 1e-9 for x in ax) == 1 else "C2"
        if tr == -3:
            return "i"
        if tr == 0:
            return "S6"
        if tr == -1:
            return "S4"
        w, vecs = np.linalg.eigh(R3)
        nm = vecs[:, np.argmin(w)]
        return "sh" if sum(abs(x) > 1e-9 for x in nm) == 1 else "sd"

    CLS = [class_of(R3) for R3 in G48]
    CHAR = {
        "A1g": dict(E=1, C3=1, C2=1, C2p=1, C4=1, i=1, S6=1, sd=1, sh=1,
                    S4=1),
        "T1u": dict(E=3, C3=0, C2=-1, C2p=-1, C4=1, i=-3, S6=0, sd=1,
                    sh=1, S4=-1),
        "T2g": dict(E=3, C3=0, C2=1, C2p=-1, C4=-1, i=3, S6=0, sd=1,
                    sh=-1, S4=-1),
        "A2u": dict(E=1, C3=1, C2=-1, C2p=1, C4=-1, i=-1, S6=1, sd=1,
                    sh=-1, S4=1),
    }
    proj = {}
    for n in CHAR:
        d = CHAR[n]["E"]
        Pm = np.zeros((NS, NS), dtype=complex)
        for k in range(48):
            Pm += CHAR[n][CLS[k]] * W48[k]
        proj[n] = d * Pm / 48
    basis = {}
    for n in CHAR:
        w, v = np.linalg.eigh(proj[n].real)
        basis[n] = v[:, w > 0.5]
    lamA = {n: float(np.trace(basis[n].conj().T @ M14 @ basis[n]).real
                     / basis[n].shape[1]) for n in CHAR}
    lamB = {n: float(np.trace(basis[n].conj().T @ M50 @ basis[n]).real
                     / basis[n].shape[1]) for n in CHAR}
    lv = {n: W_A * lamA[n] + W_B * lamB[n] for n in CHAR}
    lv4 = sorted(round(lv[n], 3) for n in CHAR)
    chk("E1b : niveaux (-192,-192,+192,+192) a 1e-09 (ancre V191)",
        all(abs(a - b) < 1e-9 for a, b in zip(
            lv4, [-192.0, -192.0, 192.0, 192.0])), str(lv4))
    # T de V191 directement : dA = somme w * i v_k sur les deux orbites
    dA = [np.zeros((NS, NS), dtype=complex) for _ in range(3)]
    for (oi, w) in ((ORBIT_A, W_A), (ORBIT_B, W_B)):
        for (i, j, vv) in orb_list[oi]:
            for k in range(3):
                dA[k][i, j] += w * 1j * vv[k]
    Tm = np.stack([basis["A1g"].conj().T @ dd @ basis["T1u"]
                   for dd in dA]).reshape(3, 3)
    tscale = float(np.sqrt(np.linalg.eigvalsh(Tm @ Tm.conj().T).mean()))
    chk("E1c : |T| = 96 a 1e-09 (ancre V191)", abs(tscale - 96.0) < 1e-9,
        "%.6f" % tscale)

    # ---- E_false (3) : spectre entier des operateurs de liaison ----------
    ev14 = np.linalg.eigvalsh(M14)
    ev50 = np.linalg.eigvalsh(M50)
    okint = max(np.abs(ev14 - np.round(ev14)).max(),
                np.abs(ev50 - np.round(ev50)).max()) <= 1e-9
    data["spectre_liaison"] = {"M14": [float(x) for x in ev14],
                               "M50": [float(x) for x in ev50]}
    chk("E3 : spectre ENTIER de M14 et M50 a 1e-09 (datum « facteurs a "
        "spectre entier »)", okint,
        "ecart max %.2e" % max(np.abs(ev14 - np.round(ev14)).max(),
                               np.abs(ev50 - np.round(ev50)).max()))

    # ---- certificat cyclotomique (k, ±1) des facteurs, hors batterie ----
    mstar = 8
    v518j = os.path.join(ROOT, "archive", "experiments", "root_rebuild",
                         "V518_echappee_trotter_profondeur", "results",
                         "v518_echappee_trotter_profondeur.json")
    with open(v518j) as fh:
        v518 = json.load(fh)
    data["V518_statut"] = v518["status"]
    if str(v518["status"]).startswith("ECHAPPEE-PASSE-SEUIL"):
        mstar = int(str(v518["status"]).rsplit("-", 1)[1])
    log("instance soumise : Trotter m* = %d (V518 : %s)" % (mstar,
                                                            v518["status"]))

    def clock_value(txt):
        if txt == "pi*1/5":
            return float(np.pi / 5.0)
        return float(txt)

    cert_rows = []
    for tag, ctxt, label in CLOCKS:
        g = clock_value(ctxt)
        Fa = expm(-1j * (W_A / (2.0 * mstar)) * g * M14)
        Fb = expm(-1j * (W_B / mstar) * g * M50)
        ka, sa, da = closure_k(Fa)
        kb, sb, db = closure_k(Fb)
        Ww = Fa @ Fb @ Fa
        # mot complet : (Fa Fb Fa)^mstar
        Wm = np.linalg.matrix_power(Ww, mstar)
        kw, sw, dw = closure_k(Wm)
        rat_a = rationality_probe(Fa)  # sonde V499 (peut revenir None)
        cert_rows.append({"clock": ctxt, "label": label,
                          "Fa_closure": [ka, sa, da],
                          "Fb_closure": [kb, sb, db],
                          "mot_closure_k<=64": [kw, sw, dw],
                          "Fa_rationnel_cap1e6": rat_a})
        log("certificat %s : Fa (k=%s,sign=%s,dev=%.2e) Fb (k=%s,sign=%s,"
            "dev=%.2e) mot (k=%s,dev=%.2e)" % (label, ka, sa, da, kb, sb,
                                               db, kw, dw))
    data["certificats_facteurs"] = cert_rows

    # ---- band : A(k) par chemin (entiers exacts) ----------
    band_paths = band_terms_by_path()

    def band_json():
        out = []
        for p, Mm in band_paths:
            ent = [[{"r": [int(round(Mm[a][b])), 1], "i": [0, 1]}
                    for b in range(NS)] for a in range(NS)]
            out.append({"path": [int(x) for x in p],
                        "matrix": {"dim": NS, "entries": ent}})
        return out

    # ---- presentations : generateurs M14/M50 exacts entiers, mot Trotter
    # squelette, band A(k), horloge de l'habitat ----------
    def gen_json(name, Mm):
        ent = [[{"r": [int(round(Mm[a][b])), 1],
                 "i": [int(round(Mm[a][b].imag if np.iscomplexobj(Mm)
                                    else 0.0)), 1]}
                for b in range(NS)] for a in range(NS)]
        return {"name": name, "dim": NS, "entries": ent}

    presentations = []
    for tag, ctxt, label in CLOCKS:
        pres = {
            "name": ("habitat-echappee %s : pas Trotter m*=%d de la "
                     "couche parity-mixing V191 (paires d'orbites 14,50, "
                     "poids -24,+8 — grammaire de V491/V518) ; "
                     "generateurs = operateurs de liaison entiers M14, "
                     "M50 a Gamma (seuls elements nommes inscriptibles "
                     "dans la grammaire gelée : les facteurs "
                     "exp(-i w_c g O_c) ont entrees transcendantes — "
                     "sonde V499 consignee) ; mot = squelette Trotter "
                     "[M14,M50,M14] x %d ; band = A(k) entier par chemin "
                     "; horloge habitat %s (V490) ; aucune horloge du "
                     "dictionnaire datum ; vague V518-V521"
                     % (tag, mstar, mstar, label)),
            "generators": [gen_json("M14", M14), gen_json("M50", M50)],
            "clock_product": {"letters": (
                [{"kind": "matrix", "gen": "M14", "mult": 1},
                 {"kind": "matrix", "gen": "M50", "mult": 1},
                 {"kind": "matrix", "gen": "M14", "mult": 1}]
                * mstar)},
            "clock": ctxt,
            "band": {"terms": band_json(), "node": [0.0, 0.0, 0.0],
                     "spin2_channel": 0},
        }
        presentations.append((tag, ctxt, label, pres))

    # ---- E_false (2) : le band reproduit A(k) ; equivariance ----------
    dev_spec = 0.0
    for tag, ctxt, label, pres in presentations:
        E = {}
        for t in pres["band"]["terms"]:
            p = tuple(t["path"])
            Mm = np.zeros((NS, NS), dtype=complex)
            for a in range(NS):
                for b in range(NS):
                    cell = t["matrix"]["entries"][a][b]
                    Mm[a, b] = (Fraction(*cell["r"]) +
                                1j * Fraction(*cell["i"]))
            E[p] = Mm
        Tg = sum(E[p] for p in E)
        ev = np.sort(np.linalg.eigvalsh(Tg))
        tgt = [-192.0] * 4 + [192.0] * 4
        dev_spec = max(dev_spec, np.abs(ev - np.array(tgt)).max())
    chk("E2a : band ecrit : A(Gamma) spectre (-192,-192,+192,+192) a "
        "1e-09", dev_spec <= 1e-9, "max dev %.2e" % dev_spec)
    eqd = 0.0
    for R3, W in zip(G48, W48):
        for q in ([0.3, -0.2, 0.7], [0.9, 0.9, 0.1], [0.1, 0.4, -0.6]):
            qq = np.array(q)
            eqd = max(eqd, float(np.abs(W @ Aq(qq) @ W.T -
                                        Aq(R3 @ qq)).max()))
    chk("E2b : equivariance O_h de A <= 1e-12 (48 x 3 q)", eqd <= 1e-12,
        "defaut %.2e" % eqd)

    # ---- gel AVANT + snapshot ----------
    vide, sha_now, sha_frz = gel_state()
    ok1 = vide and sha_now == sha_frz
    data["gel"] = {"git_diff_batterie_vide": vide,
                   "sha256_batterie": sha_now,
                   "freeze_sha256": sha_frz}
    chk("E_false-4a : gel intact AVANT — git diff batterie vide ET "
        "sha256 %s == freeze.json" % sha_now[:16], ok1)
    if not ok1:
        dump("MACHINERY-BROKEN")
        return 1
    for _p in (BATT_PRES, BATT_PROV, BATT_RES):
        with open(_p, "rb") as fh:
            _BATT_SNAP[_p] = fh.read()

    if SMOKE:
        chk("SMOKE : gardes gel + snapshot + encodage seuls — aucune "
            "soumission en smoke (consigne 0, precedent V509)", True)
        data["compte_soumissions"] = {"consigne": 0, "reel": 0}
        dump("SMOKE-GARDES-VERTES")
        return 0

    # ---- soumissions sequentielles ----------
    rows = []
    for idx, (tag, ctxt, label, pres) in enumerate(presentations):
        d = os.path.join(SUBS, "%02d_habitat_%s" % (idx + 1, tag))
        os.makedirs(d, exist_ok=True)
        pl = os.path.join(d, "presentation.json")
        raw = json.dumps(pres, indent=1)
        with open(pl, "w") as fh:
            fh.write(raw)
        sha = sha256_file(pl)
        hit, _aud = datum_audit(raw)
        shutil.copyfile(pl, BATT_PRES)
        rc, j, out = run_battery(tag, timeout=1500)
        vt = j["data"].get("verdict_tree", {})
        rows.append({"tag": tag, "clock": ctxt, "label": label,
                     "presentation_sha256": sha,
                     "datum_audit_pre_vol": bool(hit),
                     "rc": rc, "status_batterie": j["status"],
                     "gate_results": vt.get("gate_results"),
                     "first_failed_gate": vt.get("first_failed_gate"),
                     "datum_hit_batterie": vt.get("datum_hit"),
                     "G0_rows": j["data"].get("G0", {}).get("rows"),
                     "G1": j["data"].get("G1"),
                     "G2_rows": j["data"].get("G2", {}).get("rows"),
                     "band_measure": j["data"].get("band_measure"),
                     "G3": j["data"].get("G3"), "G4": j["data"].get("G4")})
    data["soumissions"] = rows
    data["compte_soumissions"] = {"consigne": 4, "reel": len(rows)}

    # gel APRES
    vide2, sha2, frz2 = gel_state()
    chk("gel re-verifie APRES runs : git diff batterie vide ET sha256 "
        "%s == freeze" % sha2[:16], vide2 and sha2 == frz2)
    data["gel_apres"] = {"git_diff_batterie_vide": vide2,
                         "sha256_batterie": sha2}

    # ---- statut agrege (branches bookees) ----------
    gate_rank = {"G0": 0, "G1": 1, "G2": 1, "G3": 2, "G4": 3}
    deepest = -1
    for r in rows:
        gr = r["gate_results"] or {}
        if all(gr.get(g) is True for g in ("G0", "G1", "G2", "G3", "G4")):
            deepest = 4
        ff = r["first_failed_gate"]
        if ff in gate_rank:
            deepest = max(deepest, gate_rank[ff])
    if deepest == 4:
        status = "HABITAT-VIVANT-A-JUGER"
    elif deepest == 2:
        status = "HABITAT-BATTERIE-REJETEE-AU-G3"
    elif deepest == 1:
        status = "HABITAT-BATTERIE-REJETEE-AU-G1G2"
    else:
        status = "HABITAT-BATTERIE-REJETEE-AU-G0"
    allgreen = all(c["pass"] for c in checks)
    log("statut %s (gardes %d/%d)" % (status,
                                      sum(1 for c in checks if c["pass"]),
                                      len(checks)))
    dump(status if allgreen else "T0-GARDE-ECHEC")
    return 0 if allgreen else 1


if __name__ == "__main__":
    sys.exit(main())
