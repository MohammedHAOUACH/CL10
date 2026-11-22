#!/usr/bin/env python3
r"""V512 - lambda-B-inverse : la force du portail lambda_B =
4.0623088619285984e-14 est-elle FOURNIE par l'algèbre nouvelle en SENS
INVERSE : une combinaison rationnelle de <= 3 entiers nommes de
l'inventaire EXACT du groupe monomial engendre par {I32, W32, H32[c],
S_c = H32[c]@W32, c=0..9} (Cl(10,0)) atterrit-elle sur lambda_B dans sa
bande 5% (band_rel consigne V327 dictionary_class) ? Inventaire consigne
aussi pour V515/V516 (recalcul local chez eux, pas de fichier partage).
ordre auteur 2026-11-22 « ferme et solutionne ces portes ouvertes ».
Reservation : section V512 (review/pre_registrations_root.md l.12840).
"""
import hashlib
import json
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
SMOKE = os.environ.get("V512_DEV_SMOKE") == "1"

LAMBDA_B_BOOKED = 4.0623088619285984e-14
CAP = 200000            # plafond consigne de taille d'ensemble (garde)
HEIGHT = 100 if SMOKE else 10000    # hauteur <= 10^4 bookee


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


def dump(status):
    out = {"status": status,
           "t0": time.strftime("%Y-%m-%dT%H:%M:%S",
                               time.localtime(T0_CLOCK)),
           "duration_s": round(time.time() - T0_CLOCK, 1),
           "smoke": SMOKE, "checks": checks, "data": data}
    p = os.path.join(HERE, "results",
                     "v512_lambda_B_inverse_smoke.json" if SMOKE
                     else "v512_lambda_B_inverse.json")
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, "w") as f:
        json.dump(out, f, indent=1)
    log("ecrit " + p)


def key(M):
    return tuple(tuple((int(round(M[i][j].real)),
                        int(round(M[i][j].imag)))
                       for j in range(32)) for i in range(32))


def perm_phase(M):
    """(perm, phases) d'une matrice monomiale exacte a phases {+-1,+-i}."""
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


def _reduce_pair(t):
    from math import gcd
    g = gcd(int(t[0]), int(t[1])) or 1
    return (int(t[0]) // g, int(t[1]) // g)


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
    # ---- T0 + E_false-3 : threads / angle ----
    chk("T0-threads : 32 threads + CL10_ANGLE=0.2 epingle",
        os.environ["OMP_NUM_THREADS"] == "32"
        and os.environ["CL10_ANGLE"] == "0.2")

    # ---- E_false-2 : cible lue == consignee (V327/V397) a 1e-12 ----
    V327_P = exp("V327_algebraicity_lambda_B", "results",
                 "v327_algebraicity_lambda_B.json")
    V397_P = exp("V397_real_world_contact_sheet", "results",
                 "v397_real_world_contact_sheet.json")
    j327 = json.load(open(V327_P))
    j397 = json.load(open(V397_P))
    lam_a = j327["data"]["t0"]["v195_lambda_fi"]
    lam_b = j327["data"]["t0"]["v193_variant0_lambda_fi"]
    band = j327["data"]["dictionary_class"]["band_rel"]
    ptr = [r for r in j397["data"]["sheet"]
           if "lambda_B" in str(r.get("paper_status", ""))]
    ok2 = (abs(lam_a - LAMBDA_B_BOOKED) / LAMBDA_B_BOOKED <= 1e-12
           and abs(lam_a - lam_b) / lam_b <= 1e-12
           and band == 0.05 and len(ptr) == 1)
    chk("E_false-2 : cible lue == consignee V327 (2 variantes) + ancre "
        "nommee V397 a 1e-12 relatif", ok2)
    data["cible"] = {"lambda_B": lam_a, "band_rel": band,
                     "v327_sha256": sha256_file(V327_P),
                     "v397_sha256": sha256_file(V397_P),
                     "v397_pointeur": ptr[0]["row"]}
    if not ok2:
        dump("MACHINERY-BROKEN")
        return 1

    # ---- E_false-1 : groupe monomial re-ferme ----
    H = AC.signature_generators(0)
    W = AC.pseudoscalar_sig(0)
    gens = [H[c] @ W for c in range(10)]
    E = np.eye(32, dtype=complex)
    dev_sq = max(np.abs(g @ g - E).max() for g in gens)
    G = {key(E)}
    lst = [E]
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
    viol = -1
    ok1 = False
    if not cap_hit:
        viol = 0
        for X in lst:
            for g in gens:
                if key(X @ g) not in G:
                    viol += 1
        ok1 = (dev_sq == 0.0 and viol == 0 and len(G) < CAP)
    chk("E_false-1 : fermeture du groupe monomial : max|S_c@S_c-I|==0.0 "
        "exact, fermeture verifiee sur generateurs, plafond %d non "
        "atteint (|G|=%d, dev_sq=%.1e, viol=%d)"
        % (CAP, len(G), dev_sq, viol if not cap_hit else -1), ok1)
    data["groupe"] = {"ordre": len(G), "generateurs": 10,
                      "cap_consigne": CAP, "cap_atteint": bool(cap_hit),
                      "dev_S2_max": float(dev_sq),
                      "fermeture_scan": "exhaustif generateurs-droite"}
    if not cap_hit and not ok1:
        dump("MACHINERY-BROKEN")
        return 1
    if cap_hit:
        dump("MACHINERY-BROKEN")
        return 1

    # ---- inventaire exact (entiers nommes + provenance) ----
    inv = {}

    def add(v, prov):
        v = int(abs(v))
        if v == 0:
            return
        inv.setdefault(v, set()).add(prov)

    # classes de conjugaison : orbites sous conj par generateurs
    gmat = gens
    pos = {key(X): i for i, X in enumerate(lst)}
    lstk = list(G)
    cls_sizes = []
    done = set()
    for k in lstk:
        if k in done:
            continue
        orb = {k}
        front = [k]
        while front:
            x = front.pop()
            X = lst[pos[x]]
            for gm in gmat:
                y = key(gm @ X @ gm)
                if y not in orb:
                    orb.add(y)
                    front.append(y)
        done |= orb
        cls_sizes.append(len(orb))
        add(len(orb), "taille classe de conjugaison")
    # ordres (produits fermes = elements)
    orders = set()
    axis_orb_seen = set()
    for X in lst:
        perm, ph = perm_phase(X)
        o = elem_order(perm, ph)
        orders.add(o)
        add(o, "ordre d'element (produit ferme)")
        # orbites sur les 32 axes monomiaux
        seen = [False] * 32
        szs = []
        for i0 in range(32):
            if seen[i0]:
                continue
            j = i0
            n = 0
            while not seen[j]:
                seen[j] = True
                j = perm[j]
                n += 1
            szs.append(n)
        for s in szs:
            axis_orb_seen.add(tuple(sorted(szs)))
            add(s, "orbite d'axes monomiaux")
        # trace exacte (entier de Gauss) -> norme
        trr = sum(int(round(X[i][i].real)) for i in range(32))
        tri = sum(int(round(X[i][i].imag)) for i in range(32))
        add(trr, "trace exacte (partie reelle)")
        add(tri, "trace exacte (partie imaginaire)")
        add(trr * trr + tri * tri, "norme de trace exacte")
        # degre diagonal : cardinal du spectre exact (valeurs propres
        # distinctes portees par les cycles — element d'ordre fini,
        # diagonalisable)
        nspec = set()
        seen2 = [False] * 32
        for i0 in range(32):
            if seen2[i0]:
                continue
            cyc = []
            j = i0
            while not seen2[j]:
                seen2[j] = True
                cyc.append(j)
                j = perm[j]
            p = sum(ph[c] for c in cyc) % 4
            L = len(cyc)
            for m in range(L):
                nspec.add(_reduce_pair((p + m, L)))
        add(len(nspec), "degre diagonal (spectre exact)")
    add(len(G), "ordre du groupe")
    add(len(cls_sizes), "nombre de classes de conjugaison")

    INV = sorted(v for v in inv if v <= HEIGHT)
    data["inventaire"] = {
        "n_entiers": len(INV),
        "entiers": {str(v): sorted(inv[v]) for v in INV},
        "classes": sorted(cls_sizes),
        "ordres": sorted(orders),
        "ordre_groupe": len(G),
    }
    log("inventaire : %d entiers <= %d" % (len(INV), HEIGHT))

    # ---- meet-in-the-middle <= 3 entiers, bande 5% (motif V461/V489 :
    # table droite triee + searchsorted) — valeurs des combinaisons en
    # FRACTIONS EXACTES (le tamis par intervalles float64 s'effondre
    # sous l'ulp quand lam << |x| ; la porte de bande est re-evaluee
    # exactement a chaque contact) ----
    from fractions import Fraction as Fr
    lam = lam_a
    L = Fr(lam)
    lo, hi = lam * (1 - band), lam * (1 + band)
    S1 = INV
    # table droite : paires (a op b) avec FORME nommee, valeur exacte
    pform = []
    for a in S1:
        for b in S1:
            pform.append((a + b, Fr(a + b), ("+", a, b)))
            pform.append((a - b, Fr(a - b), ("-", a, b)))
            pform.append((a * b, Fr(a * b), ("*", a, b)))
            pform.append((a / b, Fr(a, b), ("/", a, b)))
    pform = [t for t in pform if t[1] > 0]
    pform.sort(key=lambda t: t[0])
    pvals = np.array([t[0] for t in pform])

    def pidx(vlo, vhi):
        i0 = np.searchsorted(pvals, vlo, "left")
        i1 = np.searchsorted(pvals, vhi, "right")
        return range(max(i0, 0), min(i1, len(pform)))

    def near(vstar):
        i = int(np.searchsorted(pvals, vstar, "left"))
        return [j for j in (i - 1, i) if 0 <= j < len(pform)]

    def gate(vfr):
        return abs(vfr - L) <= L * band

    contacts = []
    best = None

    def upd(vfr, form):
        nonlocal best
        if vfr <= 0:
            return
        d = float(abs(vfr / L - 1))
        if best is None or d < best[0]:
            best = (d, float(vfr), str(form))

    for a in S1:
        upd(Fr(a), ("simple", a))
        if gate(Fr(a)):
            contacts.append(["simple", a])
    for j in range(len(pform)):
        upd(pform[j][1], pform[j][2])
        if gate(pform[j][1]):
            contacts.append(["paire", list(pform[j][2])])
    N_ext = 4 * len(S1) * len(pform)
    for x in S1:
        # formes externes x op y (y paire) ; + et * commutatifs couvrent
        # les deux ordres ; - et / dans les deux sens ; le tamis
        # d'intervalles est CORRECT (les extrema de la porte exacte sur
        # la table triee tombent aux frontieres de l'intervale, ou aux
        # bornes de la table si l'intervalle est vide — ajoutes par les
        # voisins `near`) puis chaque contact est juge en exact
        for j in pidx(lo - x, hi - x):
            if gate(x + pform[j][1]):
                contacts.append(["+", ["pair", list(pform[j][2])], x])
        for j in pidx(x - hi, x - lo):
            if gate(Fr(x) - pform[j][1]):
                contacts.append(["-", x, ["pair", list(pform[j][2])]])
        for j in pidx(lo / x, hi / x):
            if gate(Fr(x) * pform[j][1]):
                contacts.append(["*", ["pair", list(pform[j][2])], x])
        for j in pidx(x / hi, x / lo):
            if gate(Fr(x) / pform[j][1]):
                contacts.append(["/", x, ["pair", list(pform[j][2])]])
        # tamis vide -> candidats extremes : y* = image inverse de lam
        # par la fonction monotone en y, voisins dans la table triee
        for ystar, op in ((lam - x, "+"), (x - lam, "-"),
                          (lam / x, "*"), (x / lam, "/")):
            for j in near(ystar):
                yfr = pform[j][1]
                vfr = {"+": Fr(x) + yfr, "-": Fr(x) - yfr,
                       "*": Fr(x) * yfr, "/": Fr(x) / yfr}[op]
                upd(vfr, ["ext", op, ["pair", list(pform[j][2])], x])
                if gate(vfr):
                    contacts.append([op, x,
                                     ["pair", list(pform[j][2])]])
    N_comb = len(S1) + len(pform) + N_ext
    min_dist, min_val, min_form = best
    allmin = min(float(pvals[0]), float(S1[0]))
    allmax = max(float(pvals[-1]), float(S1[-1]))
    span = float(np.log10(allmax / allmin))
    chance = (2 * np.log10(1 + band)) / span * N_comb
    data["recherche"] = {"N_comb_consigne": int(N_comb),
                         "table_paires": len(pform),
                         "extendue_log10": span,
                         "chance_bookee": float(chance),
                         "contacts_bande": len(contacts),
                         "contacts_exemples": contacts[:10],
                         "distance_min_rel": min_dist,
                         "valeur_au_plus_proche": min_val,
                         "forme_au_plus_proche": min_form}
    log("recherche : N_comb=%d, contacts=%d, dist_min=%.3e"
        % (N_comb, len(contacts), min_dist))

    # ---- statut (litteraux bookes) ----
    if contacts:
        # tout atterrissage est NOMME : chaque entier doit tracer a
        # l'inventaire consigne (garde de traçabilite)
        def ints_of(c):
            out = []
            stack = list(c)
            while stack:
                t = stack.pop()
                if isinstance(t, (list, tuple)):
                    stack.extend(t)
                elif isinstance(t, int):
                    out.append(t)
            return out
        prov_ok = all(v in inv for c in contacts
                      for v in ints_of(c))
        status = ("LAMBDA-B-NOMME" if prov_ok
                  else "LAMBDA-B-SANS-NOM-CERTIFIE")
    else:
        status = "LAMBDA-B-SANS-NOM-CERTIFIE"
    data["statut_attendu_reserve"] = "LAMBDA-B-SANS-NOM-CERTIFIE"
    chk("coherence : statut parmi les litteraux bookes",
        status in ("LAMBDA-B-NOMME", "LAMBDA-B-SANS-NOM-CERTIFIE"),
        status)
    dump(status)
    return 0


if __name__ == "__main__":
    sys.exit(main())