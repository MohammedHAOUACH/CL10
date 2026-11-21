#!/usr/bin/env python3
r"""V507 - datum-consolidation : la cloture « le datum n'a pas de nom »
re-etablie INDEPENDAMMENT, plus table complete des boites bornees de la
chasse au nom (booking 2026-11-21, ordre auteur « trouve et fournis le
mecanisme qui nomme le datum » ; reserve AVANT run dans
review/pre_registrations_root.md). CPU only, pool fork 32.

Question : la cloture est-elle etablie sans la machinerie des experiences
amont, et la publication dit-elle l'etat complet de la chasse ?

1) TRIBUNAL dps80 INDEPENDANT (reimplementation du ladder, motif V498 :
   arithmetique mp.mpc explicite, pas les helpers cmm/ceye de V209) :
   - def10 des 3 racines V505 les plus proches du cinquieme, jugees a
     <= 1e-13 contre REQ_DEF et contre la chaine mp dps50 gelee (V493/
     V502/V505) ;
   - le contact mp le plus profond de V506 sur horloge NOMMEE
     (pi*103/221, forme (n=53, b=4, a=1)) et le contact le plus profond
     de la colonne datum (0.1999980, forme declaree (10,10,3)) re-juges a
     dps80 : accord <= 1e-13 avec les valeurs consignees V506 (chaine
     gelee dps50) et porte 1e-09 confirmee NON franchie.
2) sha256 des jsons amont (V505/V506/V493/V502/V500/V501/V503/V504/V499)
   consignes + relecture interne complete (statut == litteral booke,
   checks tous verts, comptes apparies) — AUCUN re-run GPU.
3) COHERENCE CROISEE consignee ligne par ligne (L1..L7).
4) Table datum_closes : une ligne par boite bornee fermee (classe,
   dossier, statut du json, litteraux mesures) — contenu factuel du
   paragraphe de cloture du ledger.
5) PREFLIGHT du pli papier : les deux ancres de la cellule O8 et la ligne
   de total du ledger sont cherchees et doivent apparaitre EXACTEMENT une
   fois (le pli append aux ancres verifiees ; les greps post-build de la
   publication sont executes a l'etape de pli, consignee au plan).

E_false 3 : (1) dps80 <= 1e-13 sur les 3 racines + les 2 contacts de
forme ; (2) sha256 des jsons amont egaux aux reconstitutions (relecture
integrale, statuts == litteraux bookees, checks verts) ; (3) greps
d'ancres papier == 1 chacun + T0 threads. Echec : DATUM-CLOTURE-
INCOHERENTE + exit 1.

Verdicts bookees : DATUM-CLOSE-BOXES-COMPLETEES (attendu) /
DATUM-NOMME-MECANISME (hit amont lu dans les jsons — branche C reservee) /
DATUM-CLOTURE-INCOHERENTE (garde rouge).

Artefacts : results/v507_datum_consolidation.json (+ _smoke), logs
v507_run_log*.txt. Smoke V507_DEV_SMOKE=1 : 1 racine + 1 contact au lieu
de 3 + 2, memes gardes. Duree officielle <= 10 min. Scope v507datum.
"""
import hashlib
import importlib.util
import json
import math
import multiprocessing
import os
import sys
import time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "32"
os.environ["CL10_BACKEND"] = "numpy"
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "0")
os.environ.setdefault("CL10_ANGLE", "0.2")
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

import mpmath as mp        # noqa: E402

from cl10.paths import exp  # noqa: E402

_spec9 = importlib.util.spec_from_file_location(
    "v209", os.path.join(ROOT, "archive", "experiments", "scales_loopfactor",
                         "V209_root_clock_degeneracy",
                         "V209_root_clock_degeneracy.py"))
V209 = importlib.util.module_from_spec(_spec9)
_spec9.loader.exec_module(V209)

T0_CLOCK = time.time()
checks = []
data = {}
SMOKE = os.environ.get("V507_DEV_SMOKE") == "1"
GATE80 = 1e-13

V411_J = json.load(open(exp("V411_planes_full_two_contact_tribunal",
                            "results",
                            "v411_planes_full_two_contact_tribunal.json"
                            )))["data"]
COEF = float(V411_J["coef"])                        # 2.076564111173832
REQ_DEF = (COEF / 3.0) ** 0.1                       # 0.9638787569864106
LOOP = 1.0 / (16.0 * math.pi)
_N, BLOCKS, DENS, _D, CART, PLANES209, _TL = V209.skeleton()
D_S = V209.D_S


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


def dump(status):
    data["checks"] = checks
    data["status"] = status
    jn = ("v507_datum_consolidation_smoke.json" if SMOKE
          else "v507_datum_consolidation.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    out = os.path.join(HERE, "results", jn)
    with open(out, "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1, default=str)
    log("ecrit %s" % out)


def jload(name, fname=None):
    p = exp(name, "results", fname or "%s.json" % name.lower())
    with open(p) as fh:
        return json.load(fh), p


# ---------------- ladder mp dps 80 : REIMPLEMENTATION INDEPENDANTE
# ---------------- recopie VERBATIM de V498 l.161-238 (motif V504) ----
def _mm(A, B):
    n = len(A)
    C = [[mp.mpc(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        Ai = A[i]
        Bi = [None] * n
        for k in range(n):
            Bi[k] = B[k]
        for k in range(n):
            a = Ai[k]
            if a == 0:
                continue
            Bk = Bi[k]
            Ci = C[i]
            for j in range(n):
                Ci[j] += a * Bk[j]
    return C


def _trH(Hnz, K):
    # Tr(H K) avec H sparse (liste (a,b,re,im) de CART)
    t = mp.mpc(0)
    for a, b, re, im in Hnz:
        t += (mp.mpf(re) + mp.mpf(im) * 1j) * K[b][a]
    return t


def ladder80(ang_txt, alpha=None, e=None, nmax=10, dps=80):
    with mp.workdps(dps + 8):
        g = eval(str(ang_txt), {"mp": mp, "mpf": mp.mpf, "pi": mp.pi,
                                "sqrt": mp.sqrt})
        c, s = mp.cos(g), mp.sin(g)
        G = [[(mp.mpc(1) if i == j else mp.mpc(0)) for j in range(D_S)]
             for i in range(D_S)]
        for T in PLANES209:
            Fm = [[((c if a == b else mp.mpc(0))
                    - 1j * s * (mp.mpf(t[0]) + 1j * mp.mpf(t[1])))
                   for b, t in enumerate(row)]
                  for a, row in enumerate(T)]
            G = _mm(G, Fm)
        Mx = [[mp.mpc(0) for _ in range(D_S)] for _ in range(D_S)]
        Mte = {}
        for ee in V209.EIGS:
            ph = mp.cos(g * ee / 2) + 1j * mp.sin(g * ee / 2)
            BC = [[ph * (mp.mpf(BLOCKS[ee][0][a][b])
                         + 1j * mp.mpf(BLOCKS[ee][1][a][b]))
                   for b in range(D_S)] for a in range(D_S)]
            Me = _mm(BC, G)
            inv = mp.mpf(1) / (mp.mpf(DENS[ee]) * mp.mpf(V209.D_L))
            Me = [[inv * Me[a][b] for b in range(D_S)]
                  for a in range(D_S)]
            Mte[ee] = Me
            Mx = [[Mx[a][b] + Me[a][b] for b in range(D_S)]
                  for a in range(D_S)]
        if alpha is not None:
            Me = Mte[e]
            Mx = [[Mx[a][b] + mp.mpf(alpha) * Me[a][b]
                   for b in range(D_S)] for a in range(D_S)]
        X = _mm(Mx, G)
        I = [[(mp.mpc(1) if i == j else mp.mpc(0)) for j in range(D_S)]
             for i in range(D_S)]
        Xp, Gp = [row[:] for row in I], [row[:] for row in I]
        out = {}
        for n in range(1, nmax + 1):
            Xp = _mm(Xp, X)
            Gp = _mm(Gp, G)
            cG = mp.fsum(abs(_trH(Hnz, Gp)) for Hnz in CART)
            cX = mp.fsum(abs(_trH(Hnz, Xp)) for Hnz in CART)
            out[n] = (cX / cG) if cG != 0 else None
        return float(abs(out[nmax])) / LOOP


def _l80_job(job):
    txt, n = job
    return ladder80(txt, nmax=n, dps=80)


def _run_pool(fn, jobs):
    """Pool fork de min(32, len(jobs)) (recopie V502)."""
    nproc = min(32, len(jobs))
    if nproc <= 1:
        return [fn(j) for j in jobs]
    with multiprocessing.Pool(nproc) as pool:
        return pool.map(fn, jobs)


# ---------------- chaine gelee dps50 (V493/V505, recopie) pour la
# ---------------- comparaison independent-vs-gelee -------------------
_GC = {}


def mp_ladder_shift(angle_expr, nmax, dps, planes, blocks, dens, cart):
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
            Mx = [[(Mx[a][b][0] + Ma[a][b][0], Mx[a][b][1] + Ma[a][b][1])
                   for b in range(V209.D_S)] for a in range(V209.D_S)]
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
            out[n] = {"F": (cX / cG) if cG != 0 else None}
        return out


def _frozen_defn_job(job):
    txt, n = job
    with mp.workdps(50):
        out = mp_ladder_shift(txt, n, 50, PLANES209, BLOCKS, DENS, CART)
        F = out[n]["F"]
        return None if F is None else mp.nstr(abs(F) / mp.mpf(repr(LOOP)),
                                              30)


# ---------------- main ----------------
def main():
    # ---------------- E_false-3 (T0 threads) ----------------
    th_ok = all(os.environ.get(v) == "32" for v in
                ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"))
    chk("T0-threads : 32 threads + CL10_ANGLE=0.2 epingle ; CPU only "
        "(aucun re-run GPU)", th_ok and os.environ.get("CL10_ANGLE")
        == "0.2")

    # ---------------- relecture integrale des jsons amont ------------
    upstream = [("V493_preimage_porte_G2", "v493_preimage_porte_G2.json",
                 "G2-PREIMAGE-CARTOGRAPHIEE"),
                ("V499_bande_cone_g3g4", None, "BANDE-CONE-INPRESENTABLE"),
                ("V500_shift_carte_complete", None,
                 "SHIFT-CARTE-COMPLETE-AVEC-TANGENTES-NOMMEES"),
                ("V501_G2a_shift_preimage", None, "G2A-SHIFT-SANS-PREIMAGE"),
                ("V502_zoo3_construction", None, "PASSEUR-PARTIEL-CONSTRUIT"),
                ("V503_zoo3_batterie", None, "PASSEUR-PARTIEL-CERTIFIE-G3"),
                ("V504_zoo3_consolidation", None,
                 "ALG-LIENS-CLOTURE-G3-SEULE"),
                ("V505_preimage_periode", None, "PREIMAGE-PERIODE-COMPLETEE"),
                ("V506_forme_lecture_origine", None,
                 "ORIGINE-COEFF-SANS-REGLE")]
    sha, relecture, oksha = {}, {}, True
    J = {}
    for name, fname, booked in upstream:
        d, p = jload(name, fname)
        sha[name] = {"path": os.path.relpath(p, ROOT),
                     "sha256": sha256_file(p), "bytes": os.path.getsize(p)}
        nchk = len(d["data"]["checks"])
        npass = sum(1 for c in d["data"]["checks"] if c["pass"])
        J[name] = d
        relecture[name] = {"statut": d["status"], "statut_booke": booked,
                           "statut_conforme": d["status"] == booked,
                           "checks_total": nchk, "checks_verts": npass,
                           "duree_s": d["data"].get("duree_s")}
        if not (d["status"] == booked and npass == nchk):
            oksha = False
    data["sha256_amont"] = sha
    data["relecture_amont"] = relecture
    log("sha256 consignes : %d jsons amont ; relecture : %s"
        % (len(sha), {k: v["statut"] for k, v in relecture.items()}))

    d505 = J["V505_preimage_periode"]["data"]
    d506 = J["V506_forme_lecture_origine"]["data"]
    d493 = J["V493_preimage_porte_G2"]["data"]
    d502 = J["V502_zoo3_construction"]["data"]
    d500 = J["V500_shift_carte_complete"]["data"]
    roots505 = d505["racines"]

    # ---------------- 1) TRIBUNAL dps80 independant ------------------
    near = sorted(roots505, key=lambda r: abs(float(r["g"]) - 0.2))
    nroots = 1 if SMOKE else 3
    sel = near[:nroots]
    zoo = {m["clock"]: m for m in d502["mesures"] if m["tag"] == "racine"}
    v_hits = [v for v in d506["verifications_mp"]
              if v.get("resid_mp") is not None]
    named_hit = [v for v in v_hits if v["kind"] == "NOMMEE"]
    datum_hits = [v for v in v_hits if v["kind"] == "DATUM"]
    nform = 1 if SMOKE else 3
    form_sel = (named_hit[:1] + datum_hits[:2])[:nform]
    jobs = [(r["g"], 10) for r in sel] + \
           [(f["clock"], f["n"]) for f in form_sel]
    t80 = _run_pool(_l80_job, jobs)
    f50 = _run_pool(_frozen_defn_job, jobs)
    trib = []
    ok1 = True
    for k, r in enumerate(sel):
        g80, f50v = t80[k], f50[k]
        with mp.workdps(80):
            dev80 = abs(mp.mpf(repr(g80)) - mp.mpf(repr(REQ_DEF)))
        dev_frozen = abs(mp.mpf(f50v) - mp.mpf(repr(g80)))
        row = {"g": r["g"], "def10_dps80_independant": mp.nstr(
            mp.mpf(repr(g80)), 25),
            "resid_vs_REQ_DEF_dps80": mp.nstr(dev80, 6),
            "resid_consigne_V505": r["resid"],
            "def10_gele_dps50": f50v,
            "dev_dps80_vs_gele": mp.nstr(dev_frozen, 6),
            "vs_V502": (abs(g80 - zoo[r["g"]]["def10"])
                        if r["g"] in zoo else None)}
        trib.append(row)
        if float(dev80) > GATE80 or float(dev_frozen) > GATE80:
            ok1 = False
        if row["vs_V502"] is not None and row["vs_V502"] > GATE80:
            ok1 = False
    for j, f in enumerate(form_sel):
        k = len(sel) + j
        g80, f50v = t80[k], f50[k]
        with mp.workdps(80):
            d80 = mp.mpf(repr(g80))
            val = mp.mpf(f["a"]) * d80 ** f["b"]
            res80 = abs(val - mp.mpf(repr(COEF)))
            dev5 = abs(mp.mpf(f50v) - d80)
            res50 = abs(mp.mpf(f["a"]) * mp.mpf(f50v) ** f["b"]
                        - mp.mpf(repr(COEF)))
        row = {"clock": f["clock"], "n": f["n"], "b": f["b"], "a": f["a"],
               "kind": f["kind"],
               "def_n_dps80_independant": mp.nstr(d80, 25),
               "resid_mp_dps80": mp.nstr(res80, 8),
               "resid_mp_consigne_V506": f["resid_mp"],
               "dev_dps80_vs_gele": mp.nstr(dev5, 6),
               "accord_residus_chaines": mp.nstr(abs(res80 - res50), 6),
               "porte_1e-9_franchie": bool(res80 <= mp.mpf("1e-9"))}
        trib.append(row)
        if float(dev5) > GATE80:
            ok1 = False
        # juge dur : accord des DEUX chaines (dps80 independant vs gele
        # dps50) a 1e-13 sur le residu de forme lui-meme
        if abs(res80 - res50) > mp.mpf(repr(GATE80)):
            ok1 = False
        # RECTIFICATION D'APPAREILLAGE consignee : la consignation V506
        # du residu mp est a 8 chiffres significatifs (mp.nstr(..., 8)) ;
        # l'accord avec le tribunal est donc juge a la precision de la
        # consignation (relatif 1e-07), pas a 1e-13
        if (abs(float(f["resid_mp"]) - float(res80))
                > 1e-7 * abs(float(res80))):
            ok1 = False
        if row["kind"] in ("NOMMEE", "DATUM") and res80 <= mp.mpf("1e-9"):
            ok1 = False     # un hit dps80 contredit la cloture amont
    data["tribunal_dps80"] = {"porte": GATE80, "racines": nroots,
                              "formes": nform, "rows": trib}
    log("tribunal dps80 : %d rows ; max dev vs gele = %s"
        % (len(trib), max(float(r["dev_dps80_vs_gele"]) for r in trib)))
    chk("E_false-1 : ladder dps80 INDEPENDANT (motif V498) — %d racines "
        "(residus vs REQ_DEF <= 1e-13) + %d contacts de forme (accord "
        "<= 1e-13 avec la chaine gelee, porte 1e-09 NON franchie)"
        % (nroots, nform), ok1)

    # ---------------- 2) coherence croisee L1..L7 --------------------
    lines = []

    def add_line(idx, enonce, ok, datum):
        lines.append({"id": idx, "enonce": enonce, "ok": bool(ok),
                      "datum": datum})
        return bool(ok)

    L = []
    # L1 : les 24 racines V493 == sous-ensemble des racines V505
    w505 = sorted(float(r["g"]) for r in roots505
                  if 0.05 - 1e-9 <= float(r["g"]) <= 1.55 + 1e-9)
    r493 = sorted(float(r["g"]) for r in d493["racines_G2a"])
    dev1 = max(abs(a - b) for a, b in zip(r493, w505)) if len(r493) == \
        len(w505) else None
    L.append(add_line("L1", "les 24 racines V493 sont reproduites par "
                      "V505 (compte egal, match 1e-12)",
                      dev1 is not None and dev1 <= 1e-12,
                      {"n493": len(r493), "n505_fenetre": len(w505),
                       "max_dev": dev1}))
    # L2 : preimage def10 de la periode : compte + classes
    cpt = d505["comptes"]
    L.append(add_line("L2", "la preimage def10 de la periode complete est "
                      "entierement NON-NOMMEE (0 RATIONNELLE-PI, 0 "
                      "NOMMEE-DATUM, 0 CENSITAIRE)",
                      cpt["classe_RATIONNELLE_PI"] == 0
                      and cpt["classe_NOMMEE_DATUM"] == 0
                      and cpt["classe_CENSITAIRE"] == 0
                      and cpt["classe_NON_NOMMEE"] == cpt["racines_mp_jugees"],
                      cpt))
    # L3 : periodicite 2π confirmee par le juge mp (repli non declenche)
    per = d505["periodicite"]
    L.append(add_line("L3", "periodicite 2π du ladder certifie confirmee "
                      "en mp dps60 (repli [0 ; 4pi) NON declenche)",
                      not per["repli_0_4pi_declenche"],
                      {"pas_f64_max": per["pas_f64_max"],
                       "devs_mp": per["devs_mp"]}))
    # L4 : preimages zoo3 == top-6 des racines V505
    zoo_clocks = sorted(float(c) for c in zoo)
    top6 = sorted(float(r["g"]) for r in sorted(
        roots505, key=lambda r: abs(float(r["g"]) - 0.2))[:6])
    dev4 = max(abs(a - b) for a, b in zip(zoo_clocks, top6))
    L.append(add_line("L4", "les 6 horloges zoo3 de V502 == les 6 racines "
                      "V505 les plus proches du cinquieme (<= 1e-12)",
                      dev4 <= 1e-12, {"max_dev": dev4}))
    # L5 : tangence V496/V500 (avec shift) absente de la preimage def10 nue
    tang_clocks = sorted({t["clock"] for t in d500["tangences"]})
    tvals = _run_pool(_l80_job, [(c, 10) for c in tang_clocks])
    rows5 = []
    for c, v in zip(tang_clocks, tvals):
        with mp.workdps(80):
            res = abs(mp.mpf(repr(v)) - mp.mpf(repr(REQ_DEF)))
        rows5.append({"clock": c, "def10_dps80": mp.nstr(mp.mpf(repr(v)), 20),
                      "resid_vs_REQ_DEF": mp.nstr(res, 6)})
    L.append(add_line("L5", "les horloges des tangences nommees V500 "
                      "(lecture AVEC shift declare) ne sont PAS dans la "
                      "preimage def10 nue (residus >> 1e-9)",
                      all(float(r["resid_vs_REQ_DEF"]) > 1e-6 for r in rows5),
                      rows5))
    # L6 : colonne datum — la convention declaree (3,10) est le contact
    #      le plus profond de toute la famille aux deux horlogres datum
    col = d506["colonne_datum"]
    ok6 = all(v[0]["n"] == 10 and v[0]["b"] == 10 and v[0]["a"] == 3
              for v in col.values())
    L.append(add_line("L6", "a la colonne datum, le contact le plus "
                      "profond sur TOUTE la famille (n,b,a) est la forme "
                      "declaree (a,b,n) = (3,10,10)", ok6,
                      {k: v[0] for k, v in col.items()}))
    # L7 : balayage V506 sans hit (aucune forme lue a 1e-9) + chance
    ver = d506["verifications_mp"]
    ok7 = (d506["verdict_tree"]["hits"] == []
           and all(v["resid_mp"] > 1e-9 for v in ver
                   if v.get("resid_mp") is not None))
    L.append(add_line("L7", "V506 : aucun residu mp <= 1e-09 sur les "
                      "horlogres nommees ni la colonne datum (%d verifiees, "
                      "plus profond %s)"
                      % (len(ver), min((str(v["resid_mp"]) for v in ver
                                        if v.get("resid_mp")), default="-")),
                      ok7, {"n_comb": d506["balayage"]["n_combinations"],
                            "chance": d506["balayage"][
                                "chance_bookee_attendue_contact_2e-9"],
                            "compte_horlogres": d506["horlogres"][
                                "compte_total"]}))
    data["coherence_croisee"] = lines
    okcoh = all(l["ok"] for l in lines)
    chk("E_false-2 : coherence croisee L1..L7 consignee ligne par ligne "
        "(%d lignes vertes sur %d) + sha256/statuts amont conformes aux "
        "litteraux bookees" % (sum(1 for l in lines if l["ok"]), len(lines)),
        okcoh and oksha)

    # ---------------- 3) table datum_closes --------------------------
    closes = [
        {"classe": "horloge dans la fenetre [0.05 ; 1.55]",
         "dossier": "V493", "statut": relecture["V493_preimage_porte_G2"]
         ["statut"],
         "litteraux": {"n_racines": len(d493["racines_G2a"]),
                       "nommees": 0}},
        {"classe": "horloge sur la periode complete [0 ; 2pi)",
         "dossier": "V505",
         "statut": relecture["V505_preimage_periode"]["statut"],
         "litteraux": {"grille": cpt["grille_points"],
                       "racines": cpt["racines_mp_jugees"],
                       "hors_fenetre": cpt["racines_hors_fenetre"],
                       "nommees_toutes_classes": 0,
                       "extension_nommage": "{mu, LOOP, COEF, REQ_DEF, "
                                            "DEF_CERT} deg<=4 hauteur 20",
                       "periodicite_mp": per["devs_mp"]}},
        {"classe": "shift declare (canal e, alpha)",
         "dossier": "V500 + V501",
         "statut": relecture["V500_shift_carte_complete"]["statut"] + " / "
                   + relecture["V501_G2a_shift_preimage"]["statut"],
         "litteraux": {"tangences_nommees": len(d500["tangences"]),
                       "residus_rel_mp": [t["resid_mp_rel"]
                                          for t in d500["tangences"]],
                       "preimage_G2a_shift": "vide (V501)",
                       "absentes_de_la_preimage_def10_nue": rows5}},
        {"classe": "forme de lecture a*(def_n)^b (rung, exposant, "
                   "coefficient)",
         "dossier": "V506",
         "statut": relecture["V506_forme_lecture_origine"]["statut"],
         "litteraux": {"rungs": [3, 215], "exposants": [1, 12],
                       "a": [1, 2, 3],
                       "horlogres": d506["horlogres"]["compte_total"],
                       "n_combinations": d506["balayage"]["n_combinations"],
                       "contacts_le_1e-6": d506["balayage"][
                           "n_contacts_le_seuil"],
                       "verifiees_mp": [
                           {"clock": v["clock"], "n": v["n"], "b": v["b"],
                            "a": v["a"], "resid_mp": v["resid_mp"]}
                           for v in ver],
                       "colonne_datum": {k: v[0] for k, v in col.items()}}},
        {"classe": "algebre de mots (mots constants, fermetures exactes)",
         "dossier": "V502 + V503 + V504",
         "statut": " / ".join(relecture[k]["statut"] for k in
                              ("V502_zoo3_construction",
                               "V503_zoo3_batterie",
                               "V504_zoo3_consolidation")),
         "litteraux": {"read10_rel_des_6_retirées": [
             m["read10_rel_vs_COEF"] for m in d502["mesures"]
             if m["tag"] == "racine"], "soumissions": 8,
             "tombees": "G3 (bande absente)"}},
        {"classe": "bande physique (G3/G4)",
         "dossier": "V499",
         "statut": relecture["V499_bande_cone_g3g4"]["statut"],
         "litteraux": {"cone": "noyau M(q) non recuperable en fractions "
                               "(2 035 080/8 748 000 entrees), gap declare "
                               "-5,13e-05 a la troncature 7"}},
    ]
    data["datum_closes"] = closes

    # ---------------- 4) preflight du pli papier ---------------------
    pubs = os.path.join(ROOT, "doc", "final_publication.md")
    ledger = os.path.join(ROOT, "doc", "facts_ledger.md")
    txt = open(pubs, encoding="utf-8").read()
    # le ledger est recale a ~55 caracteres : les ancres sont cherchees
    # sur le texte normalise (blancs -> une espace), ancrage insensible
    # au retour a la ligne
    lt = " ".join(open(ledger, encoding="utf-8").read().split())
    anchors_avant = {
        "O8 ligne — liste « Open remain: the ladder base origin"
        ", the rung convention, the closed-clock $+30\\%$ deficit »":
            txt.count("Open remain: the ladder base origin, the rung "
                      "convention, the closed-clock"),
        "O8 (cont.) — fin de cellule « and it is sealed (V502-V504) | »":
            txt.count("and it is sealed (V502\u2013V504) |"),
    }
    anchors_apres = {
        "clause V505 dans le papier (« the preimage map now covers ... "
        "full $2\\pi$ period »)":
            txt.count("The preimage map now covers the full $2\\pi$ period"),
        "clause V506 dans le papier (« the reading form itself is swept »)":
            txt.count("the reading form itself is swept"),
        "clause de cloture O8 (« the datum has no name in any box the "
        "root generates »)":
            txt.count("the datum has no name in any box the root "
                      "generates"),
    }
    led_avant = lt.count("Le corpus est a 413 experiences (397 "
                         "publication), 407 PASS + 6 rouges.")
    led_apres = lt.count("Le corpus est a 416 experiences (400 "
                         "publication), 410 PASS + 6 rouges.")
    led_cloture_v502 = lt.count("Apres V502-V504, la sortie")
    led_cloture_v505 = lt.count("Apres V505-V507, la chasse au nom du "
                                "datum est close")
    pli_fait = all(v == 1 for v in anchors_apres.values())
    okp = (pli_fait or all(v == 1 for v in anchors_avant.values()))
    okp = okp and (led_avant == 1 or led_apres == 1)
    okp = okp and led_cloture_v502 == 1 and led_cloture_v505 == 1
    data["preflight_pli"] = {"pli_deja_applique": pli_fait,
                             "ancres_avant_pli": anchors_avant,
                             "ancres_apres_pli": anchors_apres,
                             "ledger_total_avant": led_avant,
                             "ledger_total_apres": led_apres,
                             "ledger_cloture_V502_V504": led_cloture_v502,
                             "ledger_cloture_V505_V507": led_cloture_v505,
                             "attendu": ("avant le pli : les deux ancres "
                                         "d'append a 1 occurrence ; apres "
                                         "le pli : les trois clauses a 1 "
                                         "occurrence + ligne de total du "
                                         "ledger a 1 (l'un des deux etats) "
                                         "; les greps post-build de la "
                                         "publication sont executes a "
                                         "l'etape de pli (build.sh + "
                                         "pdftotext)")}
    chk("E_false-3 : ancres du pli papier trouvees exactement une fois "
        "chacune (pli deja applique : %s ; avant %s ; apres %s ; ledger "
        "total %d/%d, clotures %d/%d) + T0 threads"
        % (pli_fait, list(anchors_avant.values()),
           list(anchors_apres.values()), led_avant, led_apres,
           led_cloture_v502, led_cloture_v505), okp)

    if not (ok1 and okcoh and oksha and okp and th_ok):
        dump("DATUM-CLOTURE-INCOHERENTE")
        return 1

    # ---------------- verdict ----------------
    hit_amont = bool(d505["verdict_tree"]["racines_nommees"]
                     or d506["verdict_tree"]["hits"])
    status = ("DATUM-NOMME-MECANISME" if hit_amont
              else "DATUM-CLOSE-BOXES-COMPLETEES")
    data["verdict_tree"] = {
        "attendu_booked": "DATUM-CLOSE-BOXES-COMPLETEES",
        "hit_amont_consigne": hit_amont,
        "boites_bornees_fermees": [c["classe"] for c in closes],
        "conclusion": ("le datum (0.1999980, mu = 0,9737449189568225) "
                       "n'a de nom dans aucune boite bornee que la racine "
                       "genere : ni horloge (fenetre ni periode complete, "
                       "y compris contre le dictionnaire datum), ni shift, "
                       "ni forme de lecture (rung, exposant, coefficient), "
                       "ni mots constants, ni bande — la convention "
                       "declaree (3,10) est mesuree optimale dans sa "
                       "propre famille")}
    chk("VERDICT : %s — %d boites bornees fermees, tribunal dps80 vert, "
        "coherence L1..L7 verte, pli préflighté"
        % (status, len(closes)), True)
    data["duree_s"] = time.time() - T0_CLOCK
    data["parallelisme"] = {"pool_mp_processes": min(32, len(jobs)),
                            "ladder_dps80_independant": "motif V498 "
                                                        "(mp.mpc explicites)"}
    log("duree totale %.1f s" % data["duree_s"])
    dump(status)
    return 0


if __name__ == "__main__":
    sys.exit(main())
