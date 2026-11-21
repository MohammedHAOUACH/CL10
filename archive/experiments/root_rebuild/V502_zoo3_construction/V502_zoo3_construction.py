#!/usr/bin/env python3
r"""V502 - zoo3-construction : la sortie Hermite-Lindemann franchissable
PAR CONSTRUCTION dans la grammaire gele elle-meme (booking 2026-11-21,
ordre auteur « alors fait le prochain coup decisif » ; reserve AVANT run
dans review/pre_registrations_root.md). tier 1 ; suite 307 ; root_rebuild.

Construction : mot constant S.S avec S = H32[0]@W32 (dix echanges racine
de Cl(10,0), bloc V201 verbatim de V492 l.307-311 : H32 =
AC.signature_generators(0), W32 = AC.pseudoscalar_sig(0), SWAP =
H32[c]@W32) — entrees monomiales +-1 exactes, S@S = I et S† = S en
arithmetique ENTIERE exacte, donc le mot ferme I a TOUTE horloge (la
clause d'echappement Hermite-Lindemann de V440 est la sortie documentee
de cette fermeture). Horloges : les 6 racines G2a de V493 (json
data.racines_G2a, 24 racines NON-NOMMEE ou def10 == REQ_DEF a <= 4e-14)
les plus proches de 0.2 par |g - 0.2| (tri conservant les LITTERAUX
chaîne), + controle pi*3/56 + temoin 0.1999980 (scelle datum ASSUME).

Mesures SANS batterie (la batterie juge a V503) :
- gardes V201/V492 recopiees sur les 10 echanges : max|S@S-I|,
  max|S-S†|, max|S@W32+W32@S|, max|S†S-I| <= 1e-12 (E_false-1) ;
  conversion de S = SWAP[0] en entiers exacts : entrees ∈ {0,+-1},
  S@S == I et S == S† en arithmetique entiere — sinon
  GRamma-REJETEE-REPLIQUE, pas de soumission V503.
- reproduction V493 : def10 mp dps50 (mp_ladder_shift recopie VERBATIM
  V496/V501, pool fork <= 32) des 24 racines vs REQ_DEF <= 1e-12
  (E_false-2) ; read10 = 3*def10^10 vs COEF sur les 6 retenues (attendu
  <= 1e-11 relatif) + consignes temoin et controle.
- G0 replica : relecture des presentations EMISES, A†A == I exact en
  Fractions (entiers) (E_false-3).
- replica exacte de l'audit datum V440 (BOOKED_DECIMALS l.179-181 +
  all_numbers/regex l.1001-1035 recopies) sur chaque presentation :
  attendu CLEAN sur N1-N7, HIT « 0.1999980 » sur le temoin N8.
  REGLE BOOKEE : si une racine frappe inopinatement, elle est exclue et
  remplacee par la suivante dans le tri (consignation JSON).

Les 8 presentations sont ecrites dans le dossier de V503
(../V503_zoo3_batterie/soumissions/NN/presentation.json ; V502 les
construit, V503 les soumet — si V502 echoue, V503 n'a rien a soumettre).
En smoke : presentations dans ./soumissions_smoke/.

Statuts bookees : PASSEUR-PARTIEL-CONSTRUIT (attendu) /
GRamma-REJETEE-REPLIQUE (matrice non exactement monomiale, ou horloge
hors 1e-11 en read10 relatif — consignation, V503 ne soumet pas).

E_false 5 : (1) ancres echanges V201 : 10 echanges, 4 gardes <= 1e-12
+ S0 monomiale exacte S0^2 = I = S0† S0 en entiers ; (2) les 24 residus
V493 reproduits |def10_mp50 - REQ_DEF| <= 1e-12 ; (3) G0 exact replica
sur les presentations emises (A†A == I entier) ; (4) audit datum
replica conforme (CLEAN x7, HIT temoin ; remplacement mecanique si
divergence racine) ; (5) T0 threads/angle + compte presentations == 8.
Echec de garde : T0-GARDE-ECHEC + exit 1.

Smoke (V502_DEV_SMOKE=1) : 3 racines seules en def10, presentations dans
soumissions_smoke/. Artefacts : results/v502_zoo3_construction.json
(+ _smoke). Duree <= 10 min (mp pool fork). Scope v502zoo3.
"""
import hashlib
import importlib.util
import json
import multiprocessing
import os
import re
import sys
import time
from fractions import Fraction

os.environ["CL10_BACKEND"] = "numpy"
os.environ.setdefault("CL10_ANGLE", "0.2")
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "32"
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "0")

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

import numpy as np  # noqa: E402
import mpmath as mp  # noqa: E402

try:
    import cupy as cp  # noqa: E402
except ImportError:
    cp = None

_spec9 = importlib.util.spec_from_file_location(
    "v209", os.path.join(ROOT, "archive", "experiments", "scales_loopfactor",
                         "V209_root_clock_degeneracy",
                         "V209_root_clock_degeneracy.py"))
V209 = importlib.util.module_from_spec(_spec9)
_spec9.loader.exec_module(V209)

from cl10 import altcell as AC  # noqa: E402

T0_CLOCK = time.time()
checks = []
data = {}
SMOKE = os.environ.get("V502_DEV_SMOKE") == "1"
NSEL = 6 if not SMOKE else 3
SUBDIR = "soumissions" if not SMOKE else "soumissions_smoke"
SUBS = os.path.join(HERE if SMOKE else os.path.join(
    HERE, "..", "V503_zoo3_batterie"), SUBDIR)

V493_J = json.load(open(os.path.join(
    HERE, "..", "V493_preimage_porte_G2", "results",
    "v493_preimage_porte_G2.json")))


def jload(name):
    from cl10.paths import exp
    with open(exp(name, "results", "%s.json" % name.lower())) as fh:
        return json.load(fh)


COEF = float(jload("V411_planes_full_two_contact_tribunal")["data"]["coef"])
REQ_DEF = (COEF / 3.0) ** 0.1                       # 0.9638787569864106
LOOP = float(V209.LOOP)                             # 1/(16 pi)
_N, BLOCKS, DENS, _D, CART, PLANES209, _TL = V209.skeleton()

# audit datum V440 recopie VERBATIM (BOOKED_DECIMALS l.179-181 ;
# all_numbers l.1001-1020 ; regex l.1029-1032)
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


def dump(status):
    data["checks"] = checks
    data["status"] = status
    jn = ("v502_zoo3_construction_smoke.json" if SMOKE
          else "v502_zoo3_construction.json")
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


# ---------------- mp_ladder_shift recopie VERBATIM (V496/V501) -------
_GC = {}


def mp_ladder_shift(angle_expr, nmax, dps, planes, blocks, dens, cart,
                    shift_term=None, shift_eig=None):
    with mp.workdps(dps + 6):
        txt = str(angle_expr)
        g = (mp.mpf(txt) if txt.replace('.', '', 1).replace('-', '', 1)
             .isdigit()
             else eval(txt, {"mp": mp, "mpf": mp.mpf, "pi": mp.pi,
                             "sqrt": mp.sqrt}))
        cosv, sinv = mp.cos(g), mp.sin(g)
        key = (txt, dps)
        if key not in _GC:
            G0 = V209.ceye(V209.D_S, mp.mpf(1), mp.mpf(0))
            for T in planes:
                Fm = [[((cosv if a == b else mp.mpf(0)) + sinv * t[1],
                        (mp.mpf(0) if a == b else mp.mpf(0))
                        - sinv * t[0])
                       for b, t in enumerate(row)]
                      for a, row in enumerate(T)]
                G0 = V209.cmm(G0, Fm)
            _GC[key] = G0
        G = _GC[key]
        Mx = [[(mp.mpf(0), mp.mpf(0))] * V209.D_S
              for _ in range(V209.D_S)]
        Mterms = {}
        for e in V209.EIGS:
            pc, ps = mp.cos(g / 2 * e), mp.sin(g / 2 * e)
            Bm, Cm = blocks[e]
            acc = [[(pc * Bm[a][b] - ps * Cm[a][b],
                     pc * Cm[a][b] + ps * Bm[a][b])
                    for b in range(V209.D_S)]
                   for a in range(V209.D_S)]
            Ma = V209.cmm(acc, G)
            inv = 1 / (dens[e] * V209.D_L)
            Ma = [[(inv * Ma[a][b][0], inv * Ma[a][b][1])
                   for b in range(V209.D_S)] for a in range(V209.D_S)]
            Mterms[e] = Ma
            Mx = [[(Mx[a][b][0] + Ma[a][b][0], Mx[a][b][1] + Ma[a][b][1])
                   for b in range(V209.D_S)] for a in range(V209.D_S)]
        if shift_eig is not None:
            alpha, e = shift_eig
            Ma = Mterms[e]
            Mx = [[(Mx[a][b][0] + alpha * Ma[a][b][0],
                    Mx[a][b][1] + alpha * Ma[a][b][1])
                   for b in range(V209.D_S)] for a in range(V209.D_S)]
        if shift_term is not None:
            alpha, mat = shift_term
            Mx = [[(Mx[a][b][0] + alpha * mp.mpf(float(z.real)),
                    Mx[a][b][1] + alpha * mp.mpf(float(z.imag)))
                   for b, z in enumerate(row)]
                  for a, row in enumerate(mat)]
        X = V209.cmm(Mx, G)
        Xp, Gp = V209.ceye(V209.D_S, mp.mpf(1), mp.mpf(0)), \
            V209.ceye(V209.D_S, mp.mpf(1), mp.mpf(0))
        out = {}
        for n in range(1, nmax + 1):
            Xp = V209.cmm(Xp, X)
            Gp = V209.cmm(Gp, G)
            cG = sum((mp.sqrt(A * A + B * B) for A, B in
                      V209.tr_AB(Gp, cart)), mp.mpf(0))
            cX = sum((mp.sqrt(A * A + B * B) for A, B in
                      V209.tr_AB(Xp, cart)), mp.mpf(0))
            out[n] = {"cnorm_G": cG, "cnorm_X": cX,
                      "F": (cX / cG) if cG != 0 else None}
        first_crossing = None
        for n in range(190, min(215, nmax) + 1):
            Fn = out.get(n, {}).get("F")
            if Fn is not None and 1e-9 < abs(Fn) <= LOOP:
                first_crossing = n
                break
        return out, first_crossing, Mterms


def mp_def10(ang_txt, alpha=None, e=None, dps=50):
    seig = None if alpha is None else (mp.mpf(repr(float(alpha))), int(e))
    r10, _, _ = mp_ladder_shift(ang_txt, 10, dps, PLANES209, BLOCKS,
                                DENS, CART, shift_eig=seig)
    F = r10[10]["F"]
    if F is None:
        return None
    return float(abs(F) / mp.mpf(repr(LOOP)))


def _mpd10_job(job):
    ang, alpha, e, dps = job
    return mp_def10(ang, alpha=alpha, e=e, dps=dps)


def _run_pool(fn, jobs):
    """Pool fork de min(32, len(jobs)) processus — les globaux du
    module (squelette V209) sont herites au fork ; mpmath est pur
    python (GIL), done parallelisme par processus, pas par threads.
    Les threads numpy f64 restent epingles a 32 (en-tete)."""
    nproc = min(32, len(jobs))
    if nproc <= 1:
        return [fn(j) for j in jobs]
    with multiprocessing.Pool(nproc) as pool:
        return pool.map(fn, jobs)


# ---------------- audit datum replica (V440 verbatim) ---------------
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


def datum_audit_file(p):
    with open(p) as fh:
        raw = fh.read()
    pres = json.loads(raw)
    num_pool = [x for x in all_numbers(pres)]
    rows = {}
    hit = False
    for dec in BOOKED_DECIMALS:
        hits = [repr(v) for v in num_pool if v == float(dec)]
        rawh = bool(re.search(r"(?<![\d.eE+\-])" + re.escape(dec)
                              + r"(?![\d.eE])", raw))
        rows[dec] = {"numeric_hits": hits, "raw_text_hit": rawh}
        hit |= (bool(hits) or rawh)
    return hit, rows


# ---------------- presentation builder ------------------------------
def pres_name(idx, kind):
    base = ("zoo3-%02d : mot constant S.S, S = H32[0]*W32 (involution "
            "d'echange racine de Cl(10,0), bloc V201 verbatim de V492 ; "
            "entrees monomiales +-1 exactes, S*S = I et S† = S en "
            "arithmetique entiere — le mot ferme I a TOUTE horloge, "
            "clause Hermite-Lindemann V440 consignee) ; band absent "
            "(G3/G4 NOT-EVALUE) ; construction V502, soumission V503"
            % idx)
    if kind == "racine":
        base += (" ; horloge = racine G2a NON-NOMMEE mesuree par V493 "
                 "(def10 rung-10 = REQ_DEF au residu consigne)")
    elif kind == "controle":
        base += (" ; horloge de controle pi*3/56 (fermeture exacte, "
                 "G2 nu attendu en echec — discrimination)")
    else:
        base += (" ; horloge = donnee ajustee des livres — SEELEE DATUM "
                 "ASSUMEE explicitement par la presentation")
    return base


def build_pres(idx, kind, clock_txt, S_int):
    entries = [[{"r": [int(S_int[a][b]), 1], "i": [0, 1]}
                for b in range(32)] for a in range(32)]
    return {
        "name": pres_name(idx, kind),
        "generators": [{"name": "echange0", "dim": 32,
                        "entries": entries}],
        "clock_product": {"letters": [
            {"kind": "matrix", "gen": "echange0", "mult": 1},
            {"kind": "matrix", "gen": "echange0", "mult": 1}]},
        "clock": clock_txt,
    }


def main():
    # ---------------- T0 (E_false-5) --------------------------------
    gpu = {}
    if cp is None:
        gpu = {"backend": "cpu", "visible": None}
        chk("T0-gpu : cupy indisponible — CPU-only consigne, PAS un "
            "echec (motif V486 ; mp seulement)", True,
            "import cupy a leve ImportError")
    else:
        cp.cuda.Device(0).use()
        ndev = cp.cuda.runtime.getDeviceCount()
        name = cp.cuda.runtime.getDeviceProperties(0)["name"]
        name = name.decode() if isinstance(name, bytes) else str(name)
        chk("T0-gpu : device visible unique = 0 (%s), count %d == 1"
            % (name, ndev), ndev == 1 and "3090" in name)
        gpu = {"backend": "cupy", "visible": 0, "name": name, "count": ndev}
    data["garde_gpu"] = gpu
    th_ok = all(os.environ.get(v) == "32" for v in
                ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                 "MKL_NUM_THREADS"))
    chk("T0-threads : 32 threads + CL10_ANGLE=0.2 epingle",
        th_ok and os.environ.get("CL10_ANGLE") == "0.2")

    # ---------------- E_false-1 : echanges V201 + replique exacte ----
    H32 = [np.asarray(m, dtype=np.complex128)
           for m in AC.signature_generators(0)]
    W32 = np.asarray(AC.pseudoscalar_sig(0), dtype=np.complex128)
    SWAP = [H32[c] @ W32 for c in range(10)]
    I32 = np.eye(32, dtype=np.complex128)
    eguard = []
    for c, S in enumerate(SWAP):
        eguard.append({
            "c": c,
            "max_S2_minus_I": float(np.abs(S @ S - I32).max()),
            "max_S_minus_Sdag": float(np.abs(S - S.conj().T).max()),
            "max_S_W_plus_W_S": float(np.abs(S @ W32 + W32 @ S).max()),
            "max_SdagS_minus_I": float(np.abs(S.conj().T @ S - I32).max())})
    ok1 = len(SWAP) == 10 and all(
        all(v <= 1e-12 for k, v in row.items() if k != "c")
        for row in eguard)
    data["echanges"] = eguard
    chk("E_false-1a : 10 echanges, gardes V201 (S2=I, herm, anti-W32, "
        "unite) max %.1e <= 1e-12"
        % max(max(v for k, v in r.items() if k != "c") for r in eguard),
        ok1)
    S0 = SWAP[0]
    monomial = (np.abs(S0.imag).max() == 0.0
                and set(np.unique(S0.real).tolist()) <= {-1.0, 0.0, 1.0})
    S_int = np.rint(S0.real).astype(np.int64)
    sq_ok = np.array_equal(S_int @ S_int, np.eye(32, dtype=np.int64))
    sym_ok = np.array_equal(S_int, S_int.T)
    nz = int((S_int != 0).sum())
    ok1b = monomial and sq_ok and sym_ok
    data["replique_exacte"] = {"monomiale": bool(monomial),
                               "nonzeros": nz,
                               "S2_eq_I_entier": bool(sq_ok),
                               "S_eq_S_transpose_entier": bool(sym_ok)}
    chk("E_false-1b : S0 monomiale +-1 (%d non nuls), S0@S0 == I et "
        "S0 == S0† en ENTIERS exacts" % nz, ok1b)
    if not (ok1 and ok1b):
        dump("GRamma-REJETEE-REPLIQUE")
        return 1

    # ---------------- E_false-2 : les 24 racines V493 reproduites ---
    racines = list(V493_J["data"]["racines_G2a"])
    chk("E_false-2a : 24 racines G2a lues du json V493 (statut %s)"
        % V493_J["status"], len(racines) == 24)
    all_clocks = [str(r["g"]) for r in racines]
    smoke_sel = sorted(all_clocks, key=lambda g: abs(float(g) - 0.2))[:3] \
        if SMOKE else all_clocks
    jobs = [(g, None, None, 50) for g in smoke_sel]
    t0p = time.time()
    vals = _run_pool(_mpd10_job, jobs)
    def10_mp = {g: v for g, v in zip(smoke_sel, vals)}
    resids = {g: abs(v - REQ_DEF) for g, v in def10_mp.items()}
    ok2 = all(r <= 1e-12 for r in resids.values())
    data["racines"] = [
        {"g": str(r["g"]), "resid_V493": r["resid"],
         "def10_mp50": def10_mp.get(str(r["g"])),
         "resid_mp50_vs_REQ_DEF": resids.get(str(r["g"]))}
        for r in sorted(racines, key=lambda x: abs(float(x["g"]) - 0.2))]
    chk("E_false-2b : def10 mp dps50 des %d racines reproduites vs "
        "REQ_DEF max residu %.2e <= 1e-12 (%.0f s pool fork)"
        % (len(smoke_sel), max(resids.values()), time.time() - t0p), ok2)
    if not ok2:
        dump("GRamma-REJETEE-REPLIQUE")
        return 1

    # ---------------- mesures : 6 retenues + temoin + controle -------
    ordered = sorted(all_clocks, key=lambda g: abs(float(g) - 0.2))
    if SMOKE:
        ordered = ordered[:3]
    extra = ["0.1999980", "pi*3/56"]
    jobs = [(g, None, None, 50) for g in extra if g not in def10_mp]
    for g, v in zip([j[0] for j in jobs], _run_pool(_mpd10_job, jobs)):
        def10_mp[g] = v
        resids[g] = abs(v - REQ_DEF)
    mesures = []
    for tag, g in ([("racine", x) for x in ordered[:NSEL]]
                   + [("temoin", "0.1999980"), ("controle", "pi*3/56")]):
        d10 = def10_mp[g]
        r10 = 3.0 * d10 ** 10
        mesures.append({"tag": tag, "clock": g, "def10": d10,
                       "resid_vs_REQ_DEF": resids[g],
                       "read10": r10,
                       "read10_rel_vs_COEF": abs(r10 - COEF) / COEF})
    data["mesures"] = mesures
    ok3 = all(m["tag"] != "racine" or (m["resid_vs_REQ_DEF"] <= 1e-12
               and m["read10_rel_vs_COEF"] <= 1e-11) for m in mesures)
    chk("E_false-2c : read10 = 3*def10^10 des %d racines retenues vs "
        "COEF max rel %.2e <= 1e-11 (temoin rel %.2e, controle rel %.2e "
        "consignes)"
        % (NSEL,
           max(m["read10_rel_vs_COEF"] for m in mesures
               if m["tag"] == "racine"),
           [m["read10_rel_vs_COEF"] for m in mesures
            if m["tag"] == "temoin"][0],
           [m["read10_rel_vs_COEF"] for m in mesures
            if m["tag"] == "controle"][0]), ok3)
    if not ok3:
        dump("GRamma-REJETEE-REPLIQUE")
        return 1

    # ---------------- 8 presentations (regle de remplacement) -------
    clock_slots = []
    replacements = []
    for g in ordered:
        if len(clock_slots) >= (6 if not SMOKE else 3):
            break
        p_tmp = os.path.join(HERE, "_datum_probe.json")
        os.makedirs(HERE, exist_ok=True)
        with open(p_tmp, "w") as fh:
            json.dump(build_pres(1, "racine", g, S_int), fh, indent=1)
        probe_hit, _ = datum_audit_file(p_tmp)
        os.remove(p_tmp)
        if probe_hit:
            replacements.append({"exclue": g,
                                 "motif": "datum replica HIT inopine"})
            continue
        clock_slots.append(g)
    data["datum_remplacements"] = replacements
    pres_list = []
    for i, g in enumerate(clock_slots, start=1):
        pres_list.append((i, "passeur_r%d" % i, "racine", g))
    nc = len(clock_slots) + 1
    pres_list.append((nc, "controle_pi3_56", "controle", "pi*3/56"))
    pres_list.append((nc + 1, "temoin_horloge_ajustee", "temoin",
                      "0.1999980"))
    built = []
    for i, slug, kind, g in pres_list:
        d = os.path.join(SUBS, "%02d_%s" % (i, slug))
        os.makedirs(d, exist_ok=True)
        p = os.path.join(d, "presentation.json")
        with open(p, "w") as fh:
            json.dump(build_pres(i, kind, g, S_int), fh, indent=1)
        built.append({"idx": i, "slug": slug, "folder": d,
                      "path": p, "clock": g,
                      "sha256": sha256_file(p)})
    chk("E_false-5 : %d presentations ecrites (%s) — compte == %d"
        % (len(built), SUBDIR, 8 if not SMOKE else 5),
        len(built) == (8 if not SMOKE else 5))

    # ---------------- E_false-3 : G0 replica sur les emises ---------
    ok4 = True
    for b in built:
        with open(b["path"]) as fh:
            pr = json.load(fh)
        gd = pr["generators"][0]
        E = [[(Fraction(int(c["r"][0]), int(c["r"][1])),
               Fraction(int(c["i"][0]), int(c["i"][1])))
              for c in row] for row in gd["entries"]]
        d = gd["dim"]
        for a in range(d):
            for bb in range(d):
                s = sum((E[t][a][0] * E[t][bb][0]
                         + E[t][a][1] * E[t][bb][1] for t in range(d)),
                        Fraction(0))
                tgt = 1 if a == bb else 0
                if s != tgt:
                    ok4 = False
    ok4 = chk("E_false-3 : G0 replica A†A == I exact (Fractions/entiers)"
              " sur les %d presentations emises" % len(built), ok4)
    if not ok4:
        dump("T0-GARDE-ECHEC")
        return 1

    # ---------------- E_false-4 : audit datum replica ---------------
    audit = {}
    ok5 = True
    for b in built:
        hit, rows = datum_audit_file(b["path"])
        audit[b["slug"]] = {"clock": b["clock"], "hit": hit, "rows": rows}
        expect_hit = b["slug"] == "temoin_horloge_ajustee"
        if hit != expect_hit:
            ok5 = False
    data["datum_audit_replica"] = audit
    chk("E_false-4 : audit datum replica (list bookee + regex V440 "
        "recopies) — CLEAN sur %d, HIT « 0.1999980 » sur le temoin"
        % (len(built) - 1), ok5)
    if not ok5:
        dump("T0-GARDE-ECHEC")
        return 1

    data["presentations"] = [{"idx": b["idx"], "slug": b["slug"],
                              "clock": b["clock"], "sha256": b["sha256"],
                              "folder": b["folder"]} for b in built]
    data["duree_s"] = time.time() - T0_CLOCK
    data["parallelisme"] = {"pool": "fork mp", "max_processus": 32,
                            "jobs_def10": len(smoke_sel) + 2}
    status = "PASSEUR-PARTIEL-CONSTRUIT"
    chk("VERDICT : %s — 8 presentations zoo3 construites et mesurees, "
        "prtes pour V503" % status, True)
    dump(status)
    return 0


if __name__ == "__main__":
    sys.exit(main())
