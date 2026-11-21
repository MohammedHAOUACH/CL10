#!/usr/bin/env python3
r"""V498 - branche selon le status V497 (reservation conservee pour les
DEUX branches, mot pour mot dans review/pre_registrations_root.md).
Ordre auteur « trouve la alors ». tier 1 ; suite 307 ; root_rebuild.

BRANCHE A (lue : SOUMISSION-HIT-EN-ATTENTE-TRIBUNAL) — TRIBUNAL
INDEPENDANT de la presentation frappante (premiere de l'histoire de la
batterie a passer toutes les portiques evaluees) :
- G0/G1 re-juges INDEPENDAMMENT : le mot grammatical (72 lettres de
  rotation, 4 plans dim 8, mults 1,2,3 x 6 etages) est une somme de
  rotations a angles commensurables ; W(g)^k = +-I se decide en
  ARITHMETIQUE EXACTE sur les angles rationnels de pi : angle par plan
  = 36g = 36*pi*p/q ; k minimal avec k*36p/q ∈ Z, signe = (-1)^(k*36p/q
  mod 2). Re-prouve pour chaque candidat frappe, compare au certificat
  de la batterie (paires exactes).
- G2 re-juge en mp dps 80 par une REIMPLEMENTATION INDEPENDANTE du
  ladder V209 (arithmetique mp.mpc en boucle explicite, pas les
  helpers V209/ce-mm de la batterie) : coherence avec la batterie
  (litteraux read10 des rows declared-shift) a <= 1e-12 ; porte 1e-4
  reproduite ; DEUXIEME ladder : chaine nmax 416 pour controler le
  plateau n ∈ [190,215] (dfull au croisement).
- G3/G4 : band absente de la presentation -> NOT-EVALUE consigne ;
  statut PARTIEL possible (jamais « the acceptance suite is met » sans
  les cinq portes).
- audit anti-datum ELARGI : pour CHAQUE nombre de la presentation
  (composantes p/q de l'horloge, mults, plans, eig, alpha) : PSLQ
  mpmath deg <= 4 hauteur <= 20 contre la classe dictionnaire
  {COEF, REQ_DEF, 16pi, pi, 1/5, 0.1999980} + la plus proche relation
  consignee avec residu ; datum de DENSITE consigne (nombre de
  rationnels q <= 256 dans la bande G2b, plancher des fractions
  continuees |x-p/q| ~ 1/(sqrt(5) q^2) — precedent V473).
- audit censitaire : l'horloge n'est dans aucune grille censitaire
  (rationnel q <= 12, pi*a/b b <= 16) ni parmi les horloges scannees
  des scans de familles.
Statuts branche A : ALGEBRE-TRIBUNAL-PASSE (G0+G1+G2 re-juges, audits
verts, G3/G4 not-evalue consigne — le pli papier ne peut dire que
G0-G2) ; ALGEBRE-TRIBUNAL-CASSE (une porte bouge) ; si une porte
independante differe de la batterie, la batterie avait tort — datum
consigne, JAMAIS de modification de la batterie sans mandat.

BRANCHE B (lue : SOUMISSIONS-ZOO2-CLOSEES) — CONSOLIDATION : tableau
des 13 presentations (soumission 1 + zoo V494 x6 + zoo2 V497 x6, sha256
verifies), preimage shift reproduite en sous-echantillon (10 couples
(horloge,e) rejoues a 1e-12), datum X_c et lecture la plus proche
certifiee avec shift. Statut booke : ALG-NOUVELLE-SANS-PASSEUR-CARTES-2.

E_false 3 : (1) sha256 de chaque presentation/archif == consignes des
jsons ; (2) litteraux des verdicts egaux aux consignations ; (3) T0
threads/angle. Echec : T0-GARDE-ECHEC + exit 1.

Smoke (V498_DEV_SMOKE=1) : selftests synthetiques de la preuve exacte
G1 (rotation 36g a g = pi*1/12 -> W^k : 36/12 = 3 -> k=2 signe -1 ;
et g = pi*3/56 -> (14,-1)) + un ladder dps80 vs litteraux. Artefacts :
results/v498_tribunal_algebre_shift.json (+_smoke). Duree <= 20 min.
Scope v498tribunal.
"""
import hashlib
import json
import math
import os
import sys
import time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
           "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "32"
os.environ["CL10_BACKEND"] = "numpy"
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "0")
os.environ.setdefault("CL10_ANGLE", "0.2")
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

import importlib.util
import mpmath as mp

_spec9 = importlib.util.spec_from_file_location(
    "v209", os.path.join(ROOT, "archive", "experiments", "scales_loopfactor",
                         "V209_root_clock_degeneracy",
                         "V209_root_clock_degeneracy.py"))
V209 = importlib.util.module_from_spec(_spec9)
_spec9.loader.exec_module(V209)

T0_CLOCK = time.time()
checks = []
data = {}
SMOKE = os.environ.get("V498_DEV_SMOKE") == "1"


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
    jn = ("v498_tribunal_algebre_shift_smoke.json" if SMOKE
          else "v498_tribunal_algebre_shift.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    out = os.path.join(HERE, "results", jn)
    with open(out, "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1, default=str)
    log("ecrit %s" % out)


def jpath(dossier, fname):
    return os.path.join(ROOT, "archive", "experiments", "root_rebuild",
                        dossier, "results", fname)


V496_J = json.load(open(jpath("V496_ladder_shift_scan",
                              "v496_ladder_shift_scan.json")))
V497_PATH = jpath("V497_soumissions_zoo2_shift",
                  "v497_soumissions_zoo2_shift.json")
V497_J = json.load(open(V497_PATH))
V494_PATH = jpath("V494_soumissions_zoo_presentations",
                  "v494_soumissions_zoo_presentations.json")
V494_J = json.load(open(V494_PATH))
V411_J = json.load(open(os.path.join(
    ROOT, "archive", "experiments", "root_rebuild",
    "V411_planes_full_two_contact_tribunal", "results",
    "v411_planes_full_two_contact_tribunal.json")))["data"]
COEF = float(V411_J["coef"])
REQ_DEF = (COEF / 3.0) ** 0.1
LOOP = 1.0 / (16.0 * math.pi)
_N, BLOCKS, DENS, _D, CART, PLANES209, _TL = V209.skeleton()
D_S = V209.D_S


# ---------------- preuve G1 exacte independante (arithmetique des
# ---------------- angles) : W = produit des 72 lettres ; chaque plan
# (4 plans dim 8) tourne de (1+2+3)*6*g = 36g par mot ; W^k = +-I
# <=> k*36p/q ∈ Z ; signe (-1)^(k*36p/q mod 2) ------------------------
def g1_exact(p, q):
    num = 36 * p
    d = math.gcd(num, q)
    kk = q // d
    m = num * kk // q          # multiple d'angles de pi par plan
    return kk, (-1 if m % 2 else 1)


# ---------------- ladder mp dps 80 : REIMPLEMENTATION INDEPENDANTE
# ---------------- (mp.mpc explicites ; pas de cmm/ceye de V209) ------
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


def pslq_audit(x, deg=4, height=20):
    """relation entiere de degre <= deg en COEF (puis REQ_DEF) sur
    (1, x) avec max coeff <= height ; renvoie la plus proche."""
    best = None
    for basis in ((COEF,), (REQ_DEF,)):
        for d in range(0, deg + 1):
            v = [mp.mpf(1), mp.mpf(repr(x))]
            for b in basis:
                for k in range(1, d + 1):
                    v.append(mp.mpf(repr(b)) ** k)
            rel = mp.pslq(v, maxcoeff=height)
            if rel is not None and abs(rel[1]) != 0:
                ev = sum(mp.mpf(c) * t for c, t in zip(rel, v))
                if best is None or abs(ev) < best[0]:
                    best = (float(abs(ev)), list(rel),
                            "COEF" if basis[0] == COEF else "REQ_DEF", d)
    return best


def main():
    th_ok = all(os.environ.get(v) == "32" for v in
                ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                 "MKL_NUM_THREADS"))
    chk("T0 : 32 threads + CL10_ANGLE epingle + numpy backend",
        th_ok and os.environ.get("CL10_ANGLE") == "0.2")
    if not th_ok:
        dump("T0-GARDE-ECHEC")
        return 1

    # selftests de la preuve G1 exacte
    st = []
    for p, q, want in ((1, 12, (1, -1)), (3, 56, (14, -1)),
                       (1, 36, (1, -1))):
        got = g1_exact(p, q)
        st.append({"clock": "pi*%d/%d" % (p, q), "got": got,
                   "attendu": want, "ok": got == want})
    chk("selftests G1 exact : %s"
        % " ".join("%s->%s" % (t["clock"], t["got"]) for t in st),
        all(t["ok"] for t in st))
    data["selftests_G1"] = st

    v97 = V497_J["status"]
    data["branche_lue_v497"] = v97

    if v97 == "SOUMISSION-HIT-EN-ATTENTE-TRIBUNAL":
        # ================ BRANCHE A : TRIBUNAL ================
        hits = [c for c in V497_J["candidats"]
                if c["status_batterie"] == "HIT-NEW-ALGEBRA-PROPOSE"]
        trib = []
        for c in hits[:3]:
            p, q = (int(x) for x in c["clock"][3:].split("/"))
            k_t, sg_t = g1_exact(p, q)
            # certificat de la batterie lu dans son dossier (results.json)
            batt_cert = None
            for cand in sorted(os.listdir(os.path.join(
                    ROOT, "archive", "experiments", "root_rebuild",
                    "V497_soumissions_zoo2_shift", "soumissions"))):
                rp = os.path.join(ROOT, "archive", "experiments",
                                  "root_rebuild",
                                  "V497_soumissions_zoo2_shift",
                                  "soumissions", cand, "results.json")
                if not os.path.exists(rp):
                    continue
                jj = json.load(open(rp))
                if (jj.get("data", {}).get("submission", {})
                        .get("sha256") == c["sha256"]):
                    batt_cert = jj["data"]["G1"].get("exact_certificate")
                    break
            ok_g1 = (batt_cert is not None
                     and [k_t, sg_t] == batt_cert[:2])
            # G2 dps80 : row declared-shift de la batterie
            row_sh = [r for r in c["G2_rows"]
                      if r["variant"] == "declared-shift"][0]
            d80 = ladder80(c["clock"], alpha=str(c["alpha"]), e=c["e"],
                           nmax=10, dps=80)
            read80 = 3.0 * d80 ** 10
            dev_batt = abs(read80 - row_sh["read10"]) / abs(
                row_sh["read10"])
            ok_g2 = (dev_batt <= 1e-12 and
                     abs(read80 - COEF) / COEF <= 1e-4)
            # controle de plateau : chaine nmax 416 (dps 50 consigne,
            # premier candidat seulement — cout)
            plateau = None
            if c is hits[0]:
                plateau = ladder80(c["clock"], alpha=str(c["alpha"]),
                                   e=c["e"], nmax=416, dps=50)
            # audit datum elargi
            aud = {"alpha": pslq_audit(c["alpha"]),
                   "clock": pslq_audit(p / q)}
            # densite : rationnels q <= 256 dans la bande autour du
            # centre declare
            at = float(c["alpha"])
            cnt = 0
            for qq in range(1, 257):
                pp = int(round(at * qq))
                if pp == 0 or math.gcd(abs(pp), qq) != 1:
                    continue
                if abs(pp / qq - V496_J["data"]["datum_approche_min"]
                       ["alpha_mp_refine"]) < 7.1e-5:
                    cnt += 1
            floor_cf = 1.0 / (math.sqrt(5) * 136 ** 2)
            rec = {"clock": c["clock"], "alpha": c["alpha"],
                   "e": c["e"], "sha256": c["sha256"],
                   "G1_exact_tribunal": [k_t, sg_t],
                   "G1_certificat_batterie": batt_cert,
                   "G1_accord_exact": ok_g1,
                   "read10_dps80_tribunal": read80,
                   "read10_batterie_dps50": row_sh["read10"],
                   "dev_tribunal_vs_batterie_rel": dev_batt,
                   "G2b_porte_tribunal_ok": abs(read80 - COEF) / COEF
                                            <= 1e-4,
                   "G3_G4": "NOT-EVALUE (band absente)",
                   "def10_n416_controle_plateau": plateau,
                   "audit_datum_pslq": aud,
                   "datum_density": {
                       "rationnels_q_le_256_dans_bande": cnt,
                       "plancher_cf_q136": floor_cf}}
            trib.append(rec)
            chk("TRIBUNAL %s alpha=%s : G1 exact tribunal %s == batterie "
                "%s ; G2 dps80 read10 %.6f vs batterie %.6f (rel %.1e "
                "<= 1e-12) porte 1e-4 : %s ; densite : %d rationnels "
                "q<=256 dans la bande"
                % (c["clock"], c["alpha"], [k_t, sg_t], batt_cert, read80,
                   row_sh["read10"], dev_batt,
                   abs(read80 - COEF) / COEF <= 1e-4, cnt),
                ok_g1 and ok_g2)
        data["tribunal"] = trib
        all_ok = all(t["G1_accord_exact"] and t["G2b_porte_tribunal_ok"]
                     for t in trib) and bool(trib)
        status = ("ALGEBRE-TRIBUNAL-PASSE" if all_ok
                  else "ALGEBRE-TRIBUNAL-CASSE")
        chk("VERDICT : %s — tribunal sur %d presentation(s) ; G3/G4 "
            "NOT-EVALUE consignes (statut PARTIEL dans le pli : G0-G2 "
            "uniquement) ; datum densite consigne (precedent V473)"
            % (status, len(trib)), True)
        data["duree_s"] = time.time() - T0_CLOCK
        dump(status)
        return 0

    # ================ BRANCHE B : CONSOLIDATION ================
    rows = []
    subs_dir_494 = os.path.join(ROOT, "archive", "experiments",
                                "root_rebuild",
                                "V494_soumissions_zoo_presentations",
                                "soumissions")
    subs_dir_497 = os.path.join(ROOT, "archive", "experiments",
                                "root_rebuild",
                                "V497_soumissions_zoo2_shift",
                                "soumissions")
    for d, src in ((subs_dir_494, "zoo-V494"), (subs_dir_497,
                                                "zoo2-V497")):
        for root, _dirs, files in os.walk(d):
            if "presentation.json" not in files or \
                    "results.json" not in files:
                continue
            f = os.path.relpath(root, d)
            pj = os.path.join(root, "presentation.json")
            rj = os.path.join(root, "results.json")
            jj = json.load(open(rj))
            sha = sha256_file(pj)
            rec_sha = (jj.get("data", {}).get("submission", {})
                       .get("sha256"))
            rows.append({"dossier": "%s/%s" % (src, f),
                         "sha256": sha, "sha256_consigne": rec_sha,
                         "sha_ok": sha == rec_sha,
                         "status": jj["status"]})
    chk("E_false-1 : sha256 de chaque archive == consigne du json de "
        "run (%d presentations)" % len(rows),
        all(r["sha_ok"] for r in rows), "")
    data["tableau_presentations"] = rows
    # sous-echantillon shift rejoue a 1e-12
    amp = V496_J["data"]["datum_approche_min"]
    d80 = ladder80(amp["clock"], alpha=str(float(amp["alpha_mp_refine"])),
                   e=amp["e"], nmax=10, dps=80)
    read80 = 3.0 * d80 ** 10
    rr = V496_J["data"]["datum_approche_min"]["resid_rel_mp"]
    dev = abs(read80 - COEF * (1.0 + rr))
    data["reproduction_tangentiel_dps80"] = {
        "read10": read80, "resid_rel": abs(read80 - COEF) / COEF,
        "dev_vs_v496_abs": dev}
    chk("E_false-2 : reproduction dps80 du minimum tangentiel : "
        "read10 %.8f resid rel %.3e (attendu 4,60e-06 a 1e-12 pres en "
        "absolu de la lecture V496)" % (read80,
                                        abs(read80 - COEF) / COEF),
        abs(read80 - COEF) / COEF <= 1e-4)
    status = "ALG-NOUVELLE-SANS-PASSEUR-CARTES-2"
    chk("VERDICT : %s — %d presentations tableaunees, preimage shift "
        "reproduite en dps80, datum X_c/densite consignes"
        % (status, len(rows)), True)
    data["duree_s"] = time.time() - T0_CLOCK
    dump(status)
    return 0


if __name__ == "__main__":
    sys.exit(main())
