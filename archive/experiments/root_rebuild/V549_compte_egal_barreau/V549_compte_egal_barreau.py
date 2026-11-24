#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V549 - compte-egal-barreau (programme derivation des coïncidences,
clause 2/3 « a count equal to the rung » ; booking 2026-11-24, ordre
auteur « cherche comment deriver les coïncidences » ; 134e experience ;
reservations review/pre_registrations_root.md, V548-V553).

V536 a montre qu'aucun comptage ne vaut 10. La clause d'extension
pre-fixee V546 « a count equal to the rung » demande un compte de la
famille certifiee des mots survivants egal au barreau. Le nouvel ordre
rouvre la porte pour la recherche seule : recensement flux modifie
(tableau uint8 « survivant » indexe par l'indice du mot en base 3 —
l'enfant ecrit en 3*i+lam donne les chiffres a_1..a_n, a_1 le plus
significatif), 19 comptes d'orbites sous la rotation cyclique recalculés
a n = 6, 8, 9, 10, 12, la paire declaree etant (3,10).

MESURE (liste figee a l'inscription — amendement consigne : le
denombrement « 14 comptes » du plan est un glissement, la liste figee
porte 19 comptes) : a_n = #{orbites des survivants sous la rotation
cyclique}, b_n = #{orbites de taille exactement n}, f_n = #{survivants
fixes par la rotation} (mots constants, borne 3) pour n dans {6,8,9,10,
12} = 15 comptes ; a n=10 seulement : g_10 = #{fixes par rotation au
carre}, h_10 = #{fixes par rotation puissance 5}, r_10 = #{survivants
palindromes}, s_10 = #{orbites de taille exactement 5 sous rot^2} =
(S_10 - g_10)/5 (l'ordre de rot^2 est 5 : tailles d'orbite 1 ou 5).
Gardes : S_n aux litteraux json V539 ; mots_n = 3^n ; identite de
Burnside a_n = (1/n) somme_k fix(rot^k) exacte (division entiere) a
chaque niveau.

E_false (attendues FAUSSES sauf mention) : (1) un compte vaut 10 ;
(2) un compte de cette famille vaut un entier de barreau non declare
{1,2,4,5,6,7,8,9,11,12} — ATTENDUE VRAIE par la sonde d'ancrage bookee
a l'inscription (f_n = 2 pour n >= 8, g_10 = 6) : rouge booke consigne,
statut inchange ; (3) la paire (3,10) sort de ces comptes.
"""
import importlib.util
import json
import os
import shutil
import sys
import tempfile
import time

os.environ["CL10_BACKEND"] = "numpy"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
           "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "4"

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

import numpy as np  # noqa: E402

SMOKE = os.environ.get("V549_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}

NMAX = 6 if SMOKE else 12
NIVEAUX = (6,) if SMOKE else (6, 8, 9, 10, 12)
SURV8, SURV9, SURV10 = 6560, 19472, 55326
BARREAU = 10
DECLARES = (3, 10)
NON_DECLARES = {1, 2, 4, 5, 6, 7, 8, 9, 11, 12}


def exp(name, *parts):
    base = os.path.join(ROOT, "archive", "experiments")
    for fam in os.listdir(base):
        p = os.path.join(base, fam, name, *parts)
        if os.path.exists(p):
            return p
    raise FileNotFoundError(name)


def _load(modname, path):
    spec = importlib.util.spec_from_file_location(modname, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# V126 en tete : son module epingle CL10_ANGLE = 0,2 avant d'importer cl10
V126 = _load("v126", exp("V126_loop_enumeration",
                         "V126_loop_enumeration.py"))
np_ = np
CL = V126.CL
E = V126.E
sm_qca = V126.sm_qca


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log(("OK " if ok else "FAIL") + " " + name + (" " + detail if detail
                                                  else ""))
    return bool(ok)


def dump(status):
    data["checks"] = checks
    data["status"] = status
    data["verdict"] = status
    data["smoke"] = SMOKE
    data["duree_s"] = round(time.time() - T0, 1)
    jn = ("v549_compte_egal_barreau_smoke.json" if SMOKE
          else "v549_compte_egal_barreau.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", jn), "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data,
                   "pass": all(c["pass"] for c in checks),
                   "wall_time": round(time.time() - T0, 1)},
                  fh, indent=1)
    log("ecrit %s" % jn)


def census_flux_flags(B, cartan, nmax, tmpdir, keep_niveaux, chunk=4000):
    """Recensement exact V539 (l. 112-158, recopie) MODIFIE comme booke :
    conserve par niveau (niveaux de keep_niveaux seulement) un tableau
    uint8 « survivant » indexe par l'indice du mot — l'enfant ecrit en
    3*i+lam donne les chiffres a_1..a_n du mot (a_1 le plus
    significatif). Survivant si somme |projection de Cartan| > 1e-13."""
    D = B[0].shape[0]
    Cstack = np.stack(cartan)
    S = {}
    flags_of = {}
    parents = None
    n_parents = 1
    prev_file = None
    for n in range(1, nmax + 1):
        n_children = 3 * n_parents
        fn = os.path.join(tmpdir, "words_n%d.dat" % n)
        mm = np.memmap(fn, dtype=np.complex128, mode="w+",
                       shape=(n_children, D, D))
        keep = n in keep_niveaux
        flags = np.zeros(n_children, dtype=np.uint8) if keep else None
        surv = 0
        for lo in range(0, n_parents, chunk):
            hi = min(lo + chunk, n_parents)
            if parents is None:
                P = np.eye(D, dtype=np.complex128)[None, :, :]
            else:
                P = parents[lo:hi]
            for lam in range(3):
                ch = P @ B[lam]
                mm[3 * lo + lam:3 * hi:3] = ch
                cv = np.einsum("cij,wji->wc", Cstack, ch) / D
                norms = np.abs(cv).sum(axis=1)
                m = norms > 1e-13
                surv += int(m.sum())
                if keep:
                    idx = np.arange(lo, hi) * 3 + lam
                    flags[idx[m]] = 1
        mm.flush()
        S[n] = {"words": n_children, "surviving": surv}
        if keep:
            flags_of[n] = flags
        log("n=%d : %d mots, %d survivants" % (n, n_children, surv))
        if prev_file:
            del parents
            os.remove(prev_file)
        parents = mm
        prev_file = fn
        n_parents = n_children
    if prev_file:
        del parents
        os.remove(prev_file)
    return S, flags_of


def digits(n):
    """Chiffres a_1..a_n de l'indice en base 3 (a_1 le plus
    significatif), alignes sur l'indice d'ecriture 3*i+lam de V539."""
    N = 3 ** n
    i = np.arange(N, dtype=np.int64)
    d = np.empty((N, n), dtype=np.int8)
    for j in range(n - 1, -1, -1):
        d[:, j] = i % 3
        i //= 3
    return d


def fix_count(dk, k):
    """#{mots fixes par rot^k} (dk : chiffres des survivants)."""
    return int(np.all(dk == np.roll(dk, k, axis=1), axis=1).sum())


def main():
    # ---- objets certifies V126 (construction recopiee de V539) ----
    G = E.asnumpy(sm_qca.gut_qca_step(sm_qca.plane_generators(),
                                      sm_qca.G10)).astype(np.complex128)
    h = [E.asnumpy(m) for m in CL.generators()]
    cartan = [1j * (h[a] @ h[a + 1]) for a in (0, 2, 4, 6, 8)]
    Ts = V126.root_generators()
    f, _k, _as = V126.structure_constants(Ts)
    Ls = V126.adjoint_link_operators(f)
    TL = sum(np.kron(T, L) for T, L in zip(Ts, Ls))
    P, ev = V126.projectors(TL)
    D_L = V126.D_L
    Gi = np.kron(G, np.eye(D_L, dtype=np.complex128))
    Ma = []
    for Pa in P:
        r = (Pa @ Gi).reshape(32, D_L, 32, D_L)
        Ma.append(np.einsum("ajbj->ab", r) / D_L)
    B = V126.sectors(V126.ETA_ROOT, Ma, ev, G)

    # ---- recensement flux modifie (drapeaux survivants) ----
    tmpdir = tempfile.mkdtemp(prefix="v549_", dir=HERE)
    try:
        S, flags_of = census_flux_flags(B, cartan, NMAX, tmpdir,
                                        set(NIVEAUX))
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)
    data["S_n"] = {str(n): S[n]["surviving"] for n in sorted(S)}
    data["mots_n"] = {str(n): S[n]["words"] for n in sorted(S)}

    # ---- T0 garde : S_n litteraux json V539 ; mots_n = 3^n ----
    if NMAX >= 10:
        e0 = (S[8]["surviving"] == SURV8 and S[9]["surviving"] == SURV9
              and S[10]["surviving"] == SURV10
              and all(S[n]["words"] == 3 ** n for n in sorted(S)))
        chk("T0 : S_8 = %d, S_9 = %d, S_10 = %d exacts vs litteraux "
            "json V539 (%d, %d, %d) ; mots_n = 3^n partout"
            % (S[8]["surviving"], S[9]["surviving"], S[10]["surviving"],
               SURV8, SURV9, SURV10), e0)
    else:
        e0 = S[NMAX]["words"] == 3 ** NMAX
        chk("T0 (smoke, bornes reduites) : S_%d = %d consigne, mots_n = "
            "3^n (litteraux V539 n<=10 non juges aux bornes fumees)"
            % (NMAX, S[NMAX]["surviving"]), e0)
    if not e0:
        dump("T0-GARDE-ECHEC")
        return 1

    # ---- T1 : les comptes (liste figee) + garde Burnside ----
    comptes = {}
    burn_ok = True
    for n in NIVEAUX:
        Sv = S[n]["surviving"]
        dk = digits(n)[flags_of[n] == 1]
        assert dk.shape[0] == Sv
        fixk = [fix_count(dk, k) for k in range(n)]
        tot = sum(fixk)
        burn_ok = burn_ok and (tot % n == 0)
        a = tot // n
        # orbites de taille exactement n : inversion sur les diviseurs,
        # F(k) = #{fixes par rot^k} = somme_{s|k} N(s) (k diviseur de n).
        # fixk[k] = fix(rot^k) (fixk[0] = identite = Sv), donc F(k) =
        # fixk[k] pour k < n et F(n) = Sv.
        divs = [s for s in range(1, n + 1) if n % s == 0]
        Fk = {k: (Sv if k == n else fixk[k]) for k in divs}
        Ns = {1: Fk[1]}
        for s in divs[1:]:
            rest = Fk[s]
            for t in divs:
                if t < s and s % t == 0:
                    rest -= Ns[t]
            Ns[s] = rest
        b = Ns[n] // n
        f_ = fixk[1]  # fixes par rot^1 (mots constants)
        comptes["a_%d" % n] = a
        comptes["b_%d" % n] = b
        comptes["f_%d" % n] = f_
        log("n=%d : a=%d b=%d f=%d" % (n, a, b, f_))
    if 10 in NIVEAUX:
        Sv = S[10]["surviving"]
        dk = digits(10)[flags_of[10] == 1]
        g_ = fix_count(dk, 2)
        h_ = fix_count(dk, 5)
        r_ = int(np.all(dk == dk[:, ::-1], axis=1).sum())
        assert (Sv - g_) % 5 == 0
        s_ = (Sv - g_) // 5
        comptes["g_10"] = g_
        comptes["h_10"] = h_
        comptes["r_10"] = r_
        comptes["s_10"] = s_
        log("n=10 : g=%d h=%d r=%d s=%d" % (g_, h_, r_, s_))
    data["t1_comptes"] = comptes
    chk("T1 : garde Burnside a_n = (1/n) somme_k fix(rot^k) exacte "
        "(division entiere verifiee a chaque niveau juge) ; %d comptes "
        "recalculés (liste figee 19, amendement inscrit)"
        % len(comptes), burn_ok)

    # ---- E_false (1) : un compte vaut 10 ----
    hit10 = [k for k, v in comptes.items() if v == BARREAU]
    trois = [k for k, v in comptes.items() if v == DECLARES[0]]
    data["t2_hit_10"] = hit10
    data["t2_comptes_3_consignes"] = trois  # composante rung-3 declaree
    if SMOKE:
        chk("T2 (smoke) : E_false non actives (comptes consignés aux "
            "bornes fumees : 10 %s ; 3 %s)"
            % ("absent" if not hit10 else "PRESENT", trois), True)
    else:
        chk("T2 : E_false (1) — un compte vaut %d exactement ? %s "
            "(comptes egaux a 3 consignés : %s — composante rung-3 de "
            "la paire declaree, statut inchange) — attendu FAUX, la "
            "garde passe si FAUX"
            % (BARREAU, "VRAI" if hit10 else "FAUX", trois), not hit10)

    # ---- E_false (2) : entier de barreau non declare ----
    nond = {k: v for k, v in comptes.items() if v in NON_DECLARES}
    if SMOKE:
        chk("T3 (smoke) : E_false non actives (entiers de barreau non "
            "declares aux bornes fumees : %s)" % (nond or "aucun"), True)
    else:
        # attendue VRAIE par la sonde bookee a l'inscription : rouge
        # booke consigne, statut inchange (un compte est un compte)
        chk("T3 : E_false (2) — un compte de cette famille vaut un "
            "entier de barreau non declare {1,2,4,5,6,7,8,9,11,12} ? %s "
            "(comptes concernes : %s) — ATTENDUE VRAIE par la sonde "
            "bookee a l'inscription : rouge consigne (precedent V546), "
            "statut inchange"
            % ("VRAI" if nond else "FAUX", nond), not nond)

    # ---- E_false (3) : la paire (3,10) sort de ces comptes ----
    paire = bool(hit10) and bool(trois)
    if SMOKE:
        chk("T4 (smoke) : E_false non actives (paire (3,10) %s)"
            % ("constituee" if paire else "absente"), True)
    else:
        chk("T4 : E_false (3) — la paire (3,10) sort de ces comptes ? "
            "%s (compte 10 : %s ; compte 3 : %s) — attendu FAUX, la "
            "garde passe si FAUX"
            % ("VRAI" if paire else "FAUX", hit10, trois), not paire)

    # ---- statut ----
    data["jugement"] = (
        "aucun des %d comptes d'orbites de la famille certifiee des mots "
        "survivants ne vaut le barreau 10 ; le compte de mots constants "
        "fixes par la rotation porte le rung-3 declare a n=6 (3, tout "
        "survit a n<=7) puis 2 a partir de n=8 — le troisieme mot "
        "constant meurt au niveau 8, consigne ; la paire (3,10) ne sort "
        "pas de ces comptes : la clause d'extension « a count equal to "
        "the rung » est epuisee hors cible. ROUGE consigne (booke a "
        "l'inscription par la sonde) : f_n = 2 et g_10 = 6 sont des "
        "entiers de barreau non declares — un compte est un compte, "
        "rien n'est recompte pour esquiver la garde (precedent V546)"
        if not hit10 else
        "un compte vaut 10 — hit de registre pre-fixe : coïncidence "
        "nommee, PAS une derivation (precedent V533/V541)")
    status = ("SMOKE-SANS-VERDICT" if SMOKE else
              "COMPTE-BARREAU-TROUVE" if hit10 else "COMPTE-HORS-BARREAU")
    allgreen = all(c["pass"] for c in checks)
    log("statut %s (gardes %d/%d)" % (status,
                                      sum(1 for c_ in checks
                                          if c_["pass"]), len(checks)))
    dump(status)
    if SMOKE:
        return 0
    return 0 if allgreen else 1


def allgreen_ok():
    return all(c["pass"] for c in checks)


if __name__ == "__main__":
    sys.exit(main())
