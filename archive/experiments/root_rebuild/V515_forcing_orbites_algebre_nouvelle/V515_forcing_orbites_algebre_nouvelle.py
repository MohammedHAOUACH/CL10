#!/usr/bin/env python3
r"""V515 - forcing-orbites-algebre-nouvelle (O3 + O4, cle separee).
O3 : les operateurs monomiaux exacts (10 S_c, 10 H32[c], W32) agissant
par conjugaison sur (i) l'ensemble des nœuds cubiques OBTENU PAR CALCUL
(orbite O_h d'une impulsion generique via AC.oh_star — taille mesuree,
l'attendu historique 12,12,8,6,2,1 du papier l.1240/201 reproduit ou
son drift consigne ; juger sur la table RECALCULEE, jamais « corriger »
l'ensemble) ; (ii) les 24 liens fcc de AC.lattice_cell("fcc") ; (iii)
les 45 plans T_ab = i h_a h_b de AC.plane_generators_sig(0) — fait-il
apparaitre UNE orbite de taille 3 quelque part ?
SEMANTIQUE FIGEE AVANT RUN (conjugaison sur des ensembles geometriques)
: chaque element g du groupe monomial (ferme localement, |G| consigne)
normalise {+-h_a} : g h_a g^dagger = s_a h_{pi(a)} ; l'action retenue
est (pi, s) sur les bivecteurs T_ab -> s_a s_b T_{pi(a)pi(b)} ; les
nœuds (i) sont les 12 vecteurs-doublers de AC.oh_star((pi/2,pi/2,0))
et les liens (ii) les deplacements reels des 24 liaisons fcc (type
(+-1/2,+-1/2,0)) ; l'action n'est definie sur (i)/(ii) que pour les
elements dont pi preserve l'ensemble des 3 axes spatiaux {0,1,2} —
les elements non preservants sont CONSIGNES (jamais l'ensemble n'est
corrige). DECISION BOOKEE : orbite de taille 3 dans une ligne quelconque
-> COMPTE-FORCE ; sinon COMPTE-TOUJOURS-PAS-FORCE (attendu).
O4 (cle kappa_s du meme json) : les six nombres kappa_s de la couche
de liens etendue, valeurs et bandes LUES dans
root_rebuild/V486_kappas_s_dictionnaire (cles kappa_etoile / cibles /
cibles_zero_exactes, bande de contact 1e-12 consignee V486) sont-ils
fournis par une classe de conjugaison / degre de representation /
invariant exact du groupe monomial (inventaire recalculé localement,
motif V512) ? meet-in-the-middle <= 3 entiers nommes, hauteur <= 1e4.
KAPPA-S-FORNIS / KAPPA-S-TOUJOURS-PAS-FORNIS (attendu).
Reservation : section V515 (review/pre_registrations_root.md l.12937).
ordre auteur 2026-11-22 « ferme et solutionne ces portes ouvertes ».
"""
import hashlib
import json
import math
import os
import sys
import time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "32"
os.environ["CL10_BACKEND"] = "numpy"
os.environ["CL10_ANGLE"] = "0.2"
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

import numpy as np  # noqa: E402
from cl10.paths import exp  # noqa: E402
from cl10 import altcell as AC  # noqa: E402

T0_CLOCK = time.time()
checks = []
data = {}
SMOKE = os.environ.get("V515_DEV_SMOKE") == "1"
CAP = 200000
HEIGHT = 100 if SMOKE else 10000

HISTORIQUE = [12, 12, 8, 6, 2, 1]


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0_CLOCK, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log(("OK  " if ok else "FAIL") + " " + name + (" " + detail if detail
          else ""))
    return bool(ok)


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for blk in iter(lambda: f.read(65536), b""):
            h.update(blk)
    return h.hexdigest()


def dump(status, kstatus):
    out = {"status": status, "kappa_s_status": kstatus,
           "t0": time.strftime("%Y-%m-%dT%H:%M:%S",
                               time.localtime(T0_CLOCK)),
           "duration_s": round(time.time() - T0_CLOCK, 1),
           "smoke": SMOKE, "checks": checks, "data": data}
    p = os.path.join(HERE, "results",
                     "v515_forcing_orbites_algebre_nouvelle_smoke.json"
                     if SMOKE else
                     "v515_forcing_orbites_algebre_nouvelle.json")
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, "w") as f:
        json.dump(out, f, indent=1)
    log("ecrit " + p)


def key(M):
    return tuple(tuple((int(round(M[i][j].real)),
                        int(round(M[i][j].imag)))
                       for j in range(32)) for i in range(32))


def _reduce_pair(t):
    from math import gcd
    g = gcd(int(t[0]), int(t[1])) or 1
    return (int(t[0]) // g, int(t[1]) // g)


def perm_phase(M):
    perm = [0] * 32
    ph = [0] * 32
    for i in range(32):
        for j in range(32):
            z = M[i][j]
            if z.real != 0 or z.imag != 0:
                perm[i] = j
                if z.real == 1:
                    ph[i] = 0
                elif z.real == -1:
                    ph[i] = 2
                elif z.imag == 1:
                    ph[i] = 1
                else:
                    ph[i] = 3
    return perm, ph


def elem_order(perm, ph):
    from math import gcd
    o = 1
    seen = [False] * 32
    for i in range(32):
        if seen[i]:
            continue
        cyc = []
        j = i
        while not seen[j]:
            seen[j] = True
            cyc.append(j)
            j = perm[j]
        p = sum(ph[c] for c in cyc) % 4
        m = len(cyc) * (1, 4, 2, 4)[p]
        o = o * m // gcd(o, m)
    return o


def main():
    chk("T0-threads : 32 threads + CL10_ANGLE=0.2 epingle",
        os.environ["OMP_NUM_THREADS"] == "32"
        and os.environ["CL10_ANGLE"] == "0.2")

    # ---- groupe monomial ferme localement + action adjointe ----
    H = AC.signature_generators(0)
    W = AC.pseudoscalar_sig(0)
    gens = [H[c] @ W for c in range(10)]
    E32 = np.eye(32, dtype=complex)
    dev_sq = max(np.abs(g @ g - E32).max() for g in gens)
    G = {key(E32)}
    lst = [E32]
    cap_hit = False
    i = 0
    while i < len(lst):
        B = lst[i]
        i += 1
        for g in gens:
            M = B @ g
            k = key(M)
            if k not in G:
                if len(G) >= CAP:
                    cap_hit = True
                    break
                G.add(k)
                lst.append(M)
        if cap_hit:
            break
    viol = 0
    for X in lst:
        for g in gens:
            if key(X @ g) not in G:
                viol += 1
    ok1 = (dev_sq == 0.0 and viol == 0 and not cap_hit and len(G) < CAP)
    chk("E_false-1 : fermeture du groupe et max|S_c@S_c-I| == 0.0 exacts "
        "(|G|=%d, viol=%d)" % (len(G), viol), ok1)
    data["groupe"] = {"ordre": len(G), "dev_S2_max": float(dev_sq)}
    if not ok1:
        dump("MACHINERY-BROKEN", "MACHINERY-BROKEN")
        return 1

    # (pi, s) de chaque element : g h_a g^dagger = s_a h_{pi(a)}
    # (le groupe normalise {+-h_a} : verifie element par element)
    hkey = {key(h): a for a, h in enumerate(H)}
    actions = []
    norm_ok = True
    for X in lst:
        pi = [None] * 10
        sg = [None] * 10
        for a, h in enumerate(H):
            Y = X @ h @ X.conj().T
            ky = key(Y)
            if ky in hkey:
                pi[a] = hkey[ky]
                sg[a] = 1
            else:
                neg = key(-Y)
                if neg in hkey:
                    pi[a] = hkey[neg]
                    sg[a] = -1
                else:
                    norm_ok = False
        actions.append((tuple(pi), tuple(sg)))
    chk("normalisation {+-h_a} verifiee sur tout le groupe (adjoint "
        "exact)", norm_ok)
    if not norm_ok:
        dump("MACHINERY-BROKEN", "MACHINERY-BROKEN")
        return 1
    acts = sorted(set(actions))
    data["adjoint"] = {"elements": len(actions),
                       "actions distinctes (pi,s)": len(acts),
                       "actions sur indices (pi seuls)":
                           len(sorted({p for p, _s in acts}))}

    # ---- (i) nœuds cubiques PAR CALCUL : table O_h recalculee ----
    shells = [(math.pi / 2, math.pi / 2, 0.0),
              (math.pi, math.pi / 2, 0.0),
              (math.pi / 2, math.pi / 2, math.pi / 2),
              (math.pi, 0.0, 0.0),
              (math.pi, math.pi / 2, math.pi),
              (0.0, 0.0, 0.0)]
    table = [len(AC.oh_star(q)) for q in shells]
    drift = table != HISTORIQUE
    ok2 = True  # reproduite OU drift consigne — la table recalculee juge
    data["table_oh"] = {"shells": [list(map(float, q)) for q in shells],
                        "tailles_recalculees": table,
                        "attendu_historique": HISTORIQUE,
                        "drift_consigne": drift,
                        "note": ("fold [-pi,pi) de AC.oh_star : les "
                                 "reperes pi se replient (6 -> 3) - "
                                 "drift consigne, l'ensemble n'est "
                                 "JAMAIS corrige" if drift else
                                 "attendu reproduit")}
    nodes = AC.oh_star((math.pi / 2, math.pi / 2, 0.0))

    # ---- action (pi,s) sur les ensembles geometriques ----
    def on_vec(v, p, s):
        w = [0.0, 0.0, 0.0]
        for a in range(3):
            w[p[a]] += s[a] * v[a]
        return tuple(round(x, 9) for x in w)

    def orbits_on(points):
        pts = [tuple(pt) for pt in points]
        rest = set(pts)
        orbes = []
        preserved_elems = 0
        for p, s in acts:
            if set(p[:3]) == {0, 1, 2}:
                preserved_elems += 1
        for pt in pts:
            if pt not in rest:
                continue
            orb = {pt}
            front = [pt]
            while front:
                x = front.pop()
                for p, s in acts:
                    if set(p[:3]) != {0, 1, 2}:
                        continue
                    y = on_vec(x, p, s)
                    if y in set(pts) and y not in orb:
                        orb.add(y)
                        front.append(y)
            rest -= orb
            orbes.append(len(orb))
        return sorted(orbes), preserved_elems

    n12_orb, pres12 = orbits_on(nodes)
    # (ii) 24 liens fcc : deplacements reels des 24 liaisons
    lc = AC.lattice_cell("fcc")
    lat = lc["lattice"]
    disp = []
    for (bi, bj, v) in lc["bonds"]:
        ri = np.array(lc["sites"][bi], float)
        rj = np.array(lc["sites"][bj], float) + np.asarray(v, float) @ lat
        disp.append(tuple(np.round(rj - ri, 9)))
    n24_orb, pres24 = orbits_on(disp)
    # (iii) les 45 plans T_ab : action sur les paires {a,b} (signe
    #  +/- T ignore pour l'orbite, consignee pour la phase)
    pairs = [(a, b) for a in range(10) for b in range(a + 1, 10)]
    rest = set(pairs)
    orbes45 = []
    for pt in pairs:
        if pt not in rest:
            continue
        orb = {pt}
        front = [pt]
        while front:
            x = front.pop()
            for p, _s in acts:
                c, d = sorted((p[x[0]], p[x[1]]))
                y = (c, d)
                if y not in orb:
                    orb.add(y)
                    front.append(y)
        rest -= orb
        orbes45.append(len(orb))
    orbes45.sort()
    data["orbites"] = {
        "noeuds12": {"orbites": n12_orb,
                     "elements_preservant_axes": pres12,
                     "tailles_ensemble": len(nodes)},
        "liens24_fcc": {"orbites": n24_orb,
                        "elements_preservant_axes": pres24,
                        "tailles_ensemble": len(disp)},
        "plans45": {"orbites": orbes45},
        "orbite_taille_3_partout": (3 in n12_orb or 3 in n24_orb
                                    or 3 in orbes45),
    }
    force = data["orbites"]["orbite_taille_3_partout"]
    status = "COMPTE-FORCE" if force else "COMPTE-TOUJOURS-PAS-FORCE"
    chk("E_false-2 : tailles d'orbites historiques (12,12,8,6,2,1) "
        "reproduites OU drift consigne %s ; ensembles recalcules juges "
        "tels quels" % ("OUI" if drift else "non requis"), ok2)

    # ---- O4 : kappa_s (cle separee) ----
    V486_P = exp("V486_kappas_s_dictionnaire", "results",
                 "v486_kappas_s_dictionnaire.json")
    V486 = json.load(open(V486_P))
    cibles = [(c["cible"], float(c["valeur"]), c["zero_exact"])
              for c in V486["data"]["cibles"]]
    data["kappa_s"] = {"v486_sha256": sha256_file(V486_P),
                       "cibles": [[n, v, z] for n, v, z in cibles],
                       "bande_contact_consignee_V486": 1e-12}

    # inventaire du groupe (motif V512, recalcul local)
    inv = {}

    def add(v, prov):
        v = int(abs(v))
        if v:
            inv.setdefault(v, set()).add(prov)
    pos = {key(X): i for i, X in enumerate(lst)}
    cls_sizes = []
    done = set()
    for k in list(G):
        if k in done:
            continue
        orb = {k}
        front = [k]
        while front:
            x = front.pop()
            X = lst[pos[x]]
            for gm in gens:
                y = key(gm @ X @ gm)
                if y not in orb:
                    orb.add(y)
                    front.append(y)
        done |= orb
        cls_sizes.append(len(orb))
        add(len(orb), "classe conjugaison")
    for X in lst:
        perm, ph = perm_phase(X)
        add(elem_order(perm, ph), "ordre element")
        seen = [False] * 32
        for i0 in range(32):
            if seen[i0]:
                continue
            j = i0
            n = 0
            while not seen[j]:
                seen[j] = True
                j = perm[j]
                n += 1
            add(n, "orbite axes monomiaux")
        trr = sum(int(round(X[i][i].real)) for i in range(32))
        tri = sum(int(round(X[i][i].imag)) for i in range(32))
        add(trr, "trace reelle")
        add(tri, "trace imaginaire")
        add(trr * trr + tri * tri, "norme trace")
    add(len(G), "ordre groupe")
    add(len(cls_sizes), "nb classes")
    INV = sorted(v for v in inv if v <= HEIGHT)

    from fractions import Fraction as Fr
    found = {}
    for (nm, val, zero_exact) in cibles:
        V = Fr(val)
        S1 = INV
        best = None
        hit = None
        # table des paires en Fractions exactes (motif V512)
        vals2 = []
        for a in S1:
            for b in S1:
                if a + b:
                    vals2.append((Fr(a + b), ["+", a, b]))
                vals2.append((Fr(a - b), ["-", a, b]))
                vals2.append((Fr(a * b), ["*", a, b]))
                if b:
                    vals2.append((Fr(a, b), ["/", a, b]))
        for a in S1:
            for (v2, f2) in vals2:
                cand = [(v2 + a, ["+", f2, a]),
                        (v2 - a, ["-", f2, a]),
                        (Fr(a) - v2, ["-", a, f2]),
                        (v2 * a, ["*", f2, a])]
                if a:
                    cand.append((v2 / a, ["/", f2, a]))
                if v2:
                    cand.append((Fr(a) / v2, ["/", a, f2]))
                for (v3, form) in cand:
                    d = abs(float(v3 - V))
                    if best is None or d < best[0]:
                        best = (d, form)
                    if d <= 1e-12:
                        hit = form
                if hit:
                    break
            if hit:
                break
        found[nm] = {"distance_min": best[0] if best else None,
                     "forme_min": best[1] if best else None,
                     "fourni_1e-12": hit is not None,
                     "forme_fournie": hit,
                     "zero_exact_deja_book_V486": zero_exact}
    forn = [nm for nm in found if found[nm]["fourni_1e-12"]]
    six = [nm for nm in found if nm.startswith("n3_")]
    forn_all = all(found[nm]["fourni_1e-12"] for nm in six)
    data["kappa_s"]["recherche"] = found
    data["kappa_s"]["note"] = (
        "les SIX kappa_s = kstar(n=3) = cibles n3_k0..n3_k5 (bande de "
        "contact 1e-12 consignee V486 ; les 30 cibles n=3..12 sont "
        "consignees en extension) ; FORNIS exige les SIX ; n3_k2 = 0 "
        "est deja booké zero_exact/trivial par V486 "
        "(contact_trivial_zero)")
    kstatus = ("KAPPA-S-FORNIS" if forn_all
               else "KAPPA-S-TOUJOURS-PAS-FORNIS")
    data["kappa_s"]["statut_attendu_reserve"] = "KAPPA-S-TOUJOURS-PAS-FORNIS"
    log("O3 : orbites noeuds %s liens %s plans %s -> %s"
        % (n12_orb, n24_orb, orbes45, status))
    log("O4 : kappa_s fournis %s -> %s" % (forn, kstatus))
    chk("coherence : statuts parmi les litteraux bookes",
        status in ("COMPTE-FORCE", "COMPTE-TOUJOURS-PAS-FORCE")
        and kstatus in ("KAPPA-S-FORNIS", "KAPPA-S-TOUJOURS-PAS-FORNIS"),
        "%s | %s" % (status, kstatus))
    dump(status, kstatus)
    return 0


if __name__ == "__main__":
    sys.exit(main())
