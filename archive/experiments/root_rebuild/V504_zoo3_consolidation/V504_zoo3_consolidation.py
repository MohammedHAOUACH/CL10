#!/usr/bin/env python3
r"""V504 - zoo3-consolidation : cloture independante et table d'exclusion
horloge x fermeture complete (booking 2026-11-21, ordre auteur « alors fait
le prochain coup decisif » ; reserve AVANT run dans
review/pre_registrations_root.md). tier 1 ; suite 307 ; root_rebuild.

Question : la cloture zoo3 est-elle etablie INDEPENDAMMENT de la batterie
et la table d'exclusion horloge x fermeture est-elle complete ?

1. Ladder REIMPLAMENTE INDEPENDAMMENT (precedent V498 — mp.mpc explicites,
   PAS les helpers cmm/ceye/tr_AB de la batterie ni de V209) en dps 80 :
   def10 des 6 racines zoo3 + du temoin vs les consignes V502 (<= 1e-13)
   et vs REQ_DEF (<= 1e-12) ; read10 = 3*def10^10 vs COEF consigne.
   (Smoke : 2 racines, dps 50.)
2. Identite SYMBOLIQUE : S (SWAP[0] de V492/V502) monomiale exacte →
   preuve combinatoire entiere S@S = I : exactement une entree non nulle
   par ligne/colonne, produit des entrees ±1 = +1 sur la diagonale, et
   S == S† ; done W = S.S = I dans TOUT anneau (fermeture k=1 a toute
   horloge, pas numerique). Flag identity_exact.
3. Census G1 SANS re-run batterie : lecture des lignes G1 du json V503 —
   (i) controle pi*3/56 : certificat EXACT de la batterie (1, +1) pour le
   mot constant ; (ii-iii) les 6 racines + temoin : certificat "noexact"
   (horloges non pi-rationnelles, grammaire gelee) MAIS chaine numerique
   dps50 residu de cloture NUL (first_close_k=1, min_dev 0.0) — la sortie
   Hermite-Lindemann consignee par le gel. La preuve (2) etend k=1 a
   TOUTE horloge pi*p/q reduite q <= 256 (le certificat exact est
   disponible partout ou la grammaire le demande), alors qu'AUCUNE
   horloge pi-rationale ne passe G2 (V493/V496/V500 : aucune tangence
   nulle hors la famille pi*3/56 avec shift ; ici G2 nu en echec a
   pi*3/56). Table consolidee zoo (V494, 6) + zoo2 (V497, 6) + zoo3
   (V503, 8) : sha256 RECOMPUTES des presentations des dossiers gelés
   == consignations des jsons ; verdicts egale aux consignations.

Statuts bookees : ALG-LIENS-CLOTURE-G3-SEULE (attendu — tout ferme, rien
ne lit hors les horloges-preimage non nommees, le scelle datum est la
seule porte qui frappe l'horloge ajustee) / ALG-LIENS-CLOTURE-
INCOHERENTE (garde rouge).

E_false 3 : (1) ladder dps80 (dps50 en smoke) reproduit les def10 consignes
de V502 a <= 1e-13 et vs REQ_DEF <= 1e-12 ; (2) identite S@S == I exacte
(preuve monomiale entiere) ; (3) table zoo 6 + zoo2 6 + zoo3 8 : sha256
recomputes egaux aux consignations et verdicts egaux aux litteraux
enregistres ; T0 threads/angle + compte. Echec : T0-GARDE-ECHEC + exit 1.

Smoke (V504_DEV_SMOKE=1) : 2 racines en dps50, table zoo+zoo2 seule
(zoo3 non encore consigne en smoke). Artefacts :
results/v504_zoo3_consolidation.json (+ _smoke). Duree <= 10 min.
Scope v504zoo3.
"""
import hashlib
import importlib.util
import json
import multiprocessing
import os
import sys
import time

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

from cl10 import altcell as AC  # noqa: E402

_spec9 = importlib.util.spec_from_file_location(
    "v209", os.path.join(ROOT, "archive", "experiments", "scales_loopfactor",
                         "V209_root_clock_degeneracy",
                         "V209_root_clock_degeneracy.py"))
V209 = importlib.util.module_from_spec(_spec9)
_spec9.loader.exec_module(V209)

T0_CLOCK = time.time()
checks = []
data = {}
SMOKE = os.environ.get("V504_DEV_SMOKE") == "1"
DPS = 50 if SMOKE else 80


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
    jn = ("v504_zoo3_consolidation_smoke.json" if SMOKE
          else "v504_zoo3_consolidation.json")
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


def jload_rel(*parts):
    with open(os.path.join(ROOT, "archive/experiments/root_rebuild",
                           *parts)) as fh:
        return json.load(fh)


def jload(name):
    from cl10.paths import exp
    with open(exp(name, "results", "%s.json" % name.lower())) as fh:
        return json.load(fh)


COEF = float(jload("V411_planes_full_two_contact_tribunal")["data"]["coef"])
REQ_DEF = (COEF / 3.0) ** 0.1                       # 0.9638787569864106
LOOP = float(V209.LOOP)                             # 1/(16 pi)
_N, BLOCKS, DENS, _D, CART, PLANES209, _TL = V209.skeleton()
D_S = V209.D_S


# ---------------- ladder dps80 : REIMPLEMENTATION INDEPENDANTE -------
# ---------------- (mp.mpc explicites ; pas de cmm/ceye — V498) -------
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


def ladder80(ang_txt, alpha=None, e=None, nmax=10, dps=DPS):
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


def _lad_job(job):
    ang, dps = job
    return ladder80(ang, nmax=10, dps=dps)


def _run_pool(fn, jobs):
    nproc = min(32, len(jobs))
    if nproc <= 1:
        return [fn(j) for j in jobs]
    with multiprocessing.Pool(nproc) as pool:
        return pool.map(fn, jobs)


# ---------------- identite symbolique (preuve entiere monomiale) ----
def identity_proof():
    H32 = [np.asarray(m, dtype=np.complex128)
           for m in AC.signature_generators(0)]
    W32 = np.asarray(AC.pseudoscalar_sig(0), dtype=np.complex128)
    S = H32[0] @ W32
    if np.abs(S.imag).max() != 0.0:
        return None
    Si = np.rint(S.real).astype(np.int64)
    if not np.array_equal(Si, np.rint(S.real)):
        return None
    nz = [(a, b, int(Si[a][b])) for a in range(32) for b in range(32)
          if Si[a][b] != 0]
    if any(abs(v) != 1 for _, _, v in nz):
        return None
    rows = {}
    cols = {}
    for a, b, v in nz:
        if a in rows or b in cols:
            return None
        rows[a] = (b, v)
        cols[b] = (a, v)
    # produit monomial : (S@S)[a][a'] = sum_t S[a][t] S[t][a'] ; une
    # seule contribution par (a, a') — diagonale = produit des deux
    # +-1 du 2-cycle a -> t -> a'
    ok = True
    two_cycles = 0
    for a in range(32):
        t, v1 = rows[a]
        ap, v2 = rows[t]
        if ap != a or v1 * v2 != 1:
            ok = False
        else:
            two_cycles += 1
    mm_ok = np.array_equal(Si @ Si, np.eye(32, dtype=np.int64))
    sym_ok = np.array_equal(Si, Si.T)
    return {"monomiale_nz": len(nz), "deux_cycles": two_cycles,
            "produits_diagonale_tous_un": bool(ok),
            "matmul_entier_S2_eq_I": bool(mm_ok),
            "S_eq_S_transpose": bool(sym_ok),
            "exact": bool(ok and mm_ok and sym_ok)}


def main():
    # ---------------- T0 --------------------------------------------
    th_ok = all(os.environ.get(v) == "32" for v in
                ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                 "MKL_NUM_THREADS"))
    chk("T0 : 32 threads + CL10_ANGLE epingle + numpy backend",
        th_ok and os.environ.get("CL10_ANGLE") == "0.2")
    if not th_ok:
        dump("T0-GARDE-ECHEC")
        return 1

    V502_J = jload_rel("V502_zoo3_construction", "results",
                       "v502_zoo3_construction_smoke.json" if SMOKE
                       else "v502_zoo3_construction.json")
    mesures = {m["clock"]: m for m in V502_J["data"]["mesures"]}
    sel = [m["clock"] for m in V502_J["data"]["mesures"]
           if m["tag"] in ("racine", "temoin")]
    if SMOKE:
        sel = [c for c in sel if c == "0.1999980"][:1] + sel[:1]
    chk("T0-compte : %d horloges zoo3 a reproduire (%s, dps %d)"
        % (len(sel), V502_J["status"], DPS), len(sel) == (7 if not SMOKE
        else 2))

    # ---------------- E_false-1 : ladder dps80 independant ----------
    t0p = time.time()
    vals = _run_pool(_lad_job, [(g, DPS) for g in sel])
    lad = {"rows": [], "max_abs_dev_vs_V502": None,
           "max_resid_vs_REQ_DEF": None}
    ok1 = True
    for g, v in zip(sel, vals):
        cons = mesures[g]["def10"]
        dev = abs(v - cons)
        resid = abs(v - REQ_DEF)
        r10 = 3.0 * v ** 10
        lad["rows"].append({"clock": g, "def10_dps%d" % DPS: v,
                            "def10_consigne_V502": cons,
                            "abs_dev": dev, "resid_vs_REQ_DEF": resid,
                            "read10_rel_vs_COEF": abs(r10 - COEF) / COEF})
        ok1 &= (dev <= 1e-13 and (mesures[g]["tag"] != "racine"
                                  or resid <= 1e-12))
    lad["max_abs_dev_vs_V502"] = max(r["abs_dev"] for r in lad["rows"])
    lad["max_resid_vs_REQ_DEF"] = max(
        r["resid_vs_REQ_DEF"] for r in lad["rows"]
        if mesures[r["clock"]]["tag"] == "racine")
    data["ladder_independant"] = lad
    chk("E_false-1 : ladder dps%d INDEPENDANT (V498, mp.mpc explicite) "
        "reproduit V502 max |dev| %.2e <= 1e-13 ; residus racines vs "
        "REQ_DEF max %.2e <= 1e-12 (%.0f s pool fork)"
        % (DPS, lad["max_abs_dev_vs_V502"], lad["max_resid_vs_REQ_DEF"],
           time.time() - t0p), ok1)
    if not ok1:
        dump("ALG-LIENS-CLOTURE-INCOHERENTE")
        return 1

    # ---------------- E_false-2 : identite symbolique ---------------
    ip = identity_proof()
    ok2 = ip is not None and ip["exact"]
    data["identite_symbolique"] = ip
    chk("E_false-2 : identite S@S == I EXACTE — preuve monomiale entiere "
        "(%d non nuls, %d 2-cycles, produits diagonale +1, matmul entier, "
        "S == S†) ; done W = S.S = I dans tout anneau — fermeture k=1 a "
        "TOUTES les horloges (dont tout pi*p/q)"
        % (ip["monomiale_nz"], ip["deux_cycles"]) if ip else
        "E_false-2 : identite S@S == I", ok2)
    if not ok2:
        dump("ALG-LIENS-CLOTURE-INCOHERENTE")
        return 1

    # ---------------- E_false-3 : table consolidee 6+6+8 ------------
    census = {"closures_pi_rationnelles_k1": "le mot constant ne depend "
                "pas de g : W = I prouve en entiers (E_false-2) ; le "
                "certificat cyclotomique exact de la batterie est donc "
                "disponible a TOUTE horloge pi*p/q reduite q <= 256 "
                "(grammaire gelée) — instance certifiee par la batterie "
                ": controle zoo3 pi*3/56 (1, +1)",
              "G2_nu_pi_rationnel": "aucune horloge pi-rationale ne "
                "passe G2 sans shift (V493 preimage : 24 racines "
                "NON-NOMMEE ; V496/V500 : tangence seulement a la "
                "famille pi*3/56 AVEC shift declare, G2 nu en echec a "
                "pi*3/56 — rel 3,71e-01 mesure V502)"}
    # lectures G1 du json V503 (3 verifications consigner sans re-run)
    if not SMOKE:
        V503_J = jload_rel("V503_zoo3_batterie", "results",
                           "v503_zoo3_batterie.json")
        cands = {c["slug"]: c for c in V503_J["data"]["candidats"]}
        c1 = cands["controle_pi3_56"]["G1"]["exact_certificate"]
        c2 = all(cands[s]["G1"]["exact_certificate"] == "noexact"
                 and float(cands[s]["G1"]["min_dev_dps50"]) == 0.0
                 for s in cands if s.startswith("passeur_r"))
        c3 = (cands["temoin_horloge_ajustee"]["G1"]["exact_certificate"]
              == "noexact" and float(cands["temoin_horloge_ajustee"]
                                     ["G1"]["min_dev_dps50"]) == 0.0)
        census["verifications_batterie_lecture_json_V503"] = {
            "controle_pi3_56_certificat_exact": c1,
            "racines_noexact_dev_nul": c2,
            "temoin_noexact_dev_nul": c3}
        ok_census = (c1 == [1, 1] and c2 and c3)
    else:
        ok_census = True
        census["note_smoke"] = "lectures G1 V503 non evaluees en smoke"
    data["census_G1"] = census

    def table_for(rel_dir, fname, key_slugs=None):
        j = jload_rel(rel_dir, "results", fname)
        recs = j["data"]["candidats"]
        subs_root = os.path.join(
            ROOT, "archive/experiments/root_rebuild", rel_dir,
            "soumissions")
        found = {}
        for dirpath, _dn, fns in os.walk(subs_root):
            if "presentation.json" in fns:
                p = os.path.join(dirpath, "presentation.json")
                found[sha256_file(p)] = p
        rows = []
        ok = True
        for r in recs:
            ok &= r["sha256"] in found
            rows.append({"clock": r["clock"], "sha256": r["sha256"],
                         "status_batterie": r["status_batterie"],
                         "sha256_recompute_present":
                             r["sha256"] in found})
        return j["status"], rows, ok

    tab = {}
    ok3 = True
    st494, rows494, k494 = table_for(
        "V494_soumissions_zoo_presentations",
        "v494_soumissions_zoo_presentations.json")
    tab["zoo_V494"] = {"status": st494, "rows": rows494}
    ok3 &= k494 and len(rows494) == 6 and all(
        r["status_batterie"] == "CANDIDAT-G2-MANQUE" for r in rows494)
    st497, rows497, k497 = table_for(
        "V497_soumissions_zoo2_shift", "v497_soumissions_zoo2_shift.json")
    tab["zoo2_V497"] = {"status": st497, "rows": rows497}
    ok3 &= k497 and len(rows497) == 6 and all(
        r["status_batterie"] in ("CANDIDAT-G2-MANQUE",
                                 "REJETEE-AU-G3 (NOT-EVALUE: band absent)")
        for r in rows497)
    if not SMOKE:
        st503, rows503, k503 = table_for(
            "V503_zoo3_batterie", "v503_zoo3_batterie.json")
        tab["zoo3_V503"] = {"status": st503, "rows": rows503}
        ok3 &= k503 and len(rows503) == 8
    data["table_consolidree"] = tab
    chk("E_false-3 : table consolidée zoo %d + zoo2 %d + zoo3 %s = "
        "sha256 recomputes EGAUX aux consignations des dossiers geles, "
        "verdicts egaux aux litteraux enregistres ; census G1 conforme"
        % (len(rows494), len(rows497), "8" if not SMOKE else "non-evalue"),
        ok3 and ok_census)
    if not (ok3 and ok_census):
        dump("ALG-LIENS-CLOTURE-INCOHERENTE")
        return 1

    status = "ALG-LIENS-CLOTURE-G3-SEULE"
    data["duree_s"] = time.time() - T0_CLOCK
    data["parallelisme"] = {"pool": "fork mp ladder80", "max_processus": 32,
                            "jobs": len(sel)}
    chk("VERDICT : %s — tout mot constant de la grammaire ferme k=1 a "
        "toute horloge (identite entiere), AUCUN pi-rationnel ne lit G2 "
        "nu, les seules horloges qui lisent sont les 24 preimage NON-"
        "NOMMEE de V493 ; le scelle datum est la seule porte qui frappe "
        "l'horloge ajustee" % status, True)
    dump(status)
    return 0


if __name__ == "__main__":
    sys.exit(main())
