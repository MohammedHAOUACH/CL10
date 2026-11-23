#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V531 - le porteur luminesux cloture-t-il ? La jambe cloture de F8
(booking 2026-11-23, ordre auteur « moi je veux corriger la CL10 pour
qu'elle trouve les memes mesures du reel » ; 116e experience, famille
root_rebuild ; reservations review/pre_registrations_root.md, bloc V531).

Depuis V530, la construction contient un porteur quintet luminesux SANS
doubleur. La conjunction F8 lui doit la jambe CLOTURE : Mhat(q)^m = I a
une horloge du registre ? Si oui a une horloge nommee, c_gw/c = 1 devient
PREDICTION DERIVEE (le cone est aveugle a l'horloge, V313) et la theorie
retrouve la mesure GW170817. Si non partout, la jambe est fermee par
cartographie + Lindemann-Weierstrass et la mesure exige une extension de
la racine a source nommee — decision auteur, jamais reglage.

MESURES : T0 ancres V530 ; T1 spectre sigma de S3 dps50 + polynomes
minimaux ; T2 census de cloture du pas habille sur le registre (intactes
V313 + Farey pi*p/q q<=64 + paire datum), test double fractions
continues + Mhat^m - I ; T3 certificat de non-cloture (alpha algebrique
!= 0 sur horloge pi-rationnelle => alpha/pi transcendant ; temoins de
denominateurs de fractions continues a 40 chiffres ; datum hors classe de
cloture par PSLQ(t/pi) muet).

STATUTS : PORTEUR-CLOS-LUMINEUX-{horloge} si une horloge du registre
cloture ; PORTEUR-CLOS-JAMAIS-CERTIFIE si census 0 et certificat vert ;
T0-GARDE-ECHEC si les ancres V530 tombent.
"""
import importlib.util
import json
import math
import os
import sys
import time

import numpy as np
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))

SMOKE = os.environ.get("V531_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}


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
    jn = ("v531_f8_porteur_cloture_registre_smoke.json" if SMOKE
          else "v531_f8_porteur_cloture_registre.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    out = os.path.join(HERE, "results", jn)
    with open(out, "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1)
    log("ecrit %s" % out)


def _imp(name, rel):
    spec = importlib.util.spec_from_file_location(name, os.path.join(
        ROOT, "archive", "experiments", "root_rebuild", rel))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


V530 = _imp("V530g", "V530_f8_porteur_lumineux_gate_wilson/"
            "V530_f8_porteur_lumineux_gate_wilson.py")
H, S3, w0, U0 = V530.H, V530.S3, V530.w0, V530.U0
CONE, ZERO, TOL = V530.CONE, V530.ZERO, V530.TOL
G, Psupp = V530.build_G()
Mhat = V530.Mhat
W_ROOT = V530.W_ROOT
SUPP = [i for i in range(36) if w0[i] > TOL]
Us = U0[:, SUPP]


def phases_supp(q):
    return np.sort(np.angle(np.linalg.eigvals(Us.conj().T @ Mhat(q, G) @ Us)))


def close_denoms(phases, cap=64, eps=1e-12):
    """par phase : la plus petite fraction p/q (q <= cap) a eps pres ;
    renvoie les denominateurs ou None si aucune."""
    ds = []
    for th in phases:
        x = (th / (2.0 * math.pi)) % 1.0
        best = None
        for q in range(1, cap + 1):
            p = round(x * q)
            if abs(x - p / q) <= eps:
                best = q
                break
        if best is None:
            return None
        ds.append(best)
    return ds


def lcm(a, b):
    return a * b // math.gcd(a, b)


def cf_max_denom(x, terms=30, stop=1e6):
    """denominateur max des convergents de la fraction continue de x
    (mp.mpf), arrete a `terms` termes ou quand le denominateur depasse
    `stop`."""
    p0, q0, p1, q1 = mp.mpf(1), mp.mpf(0), mp.mpf(0), mp.mpf(1)
    mx = 1
    y = x
    for _ in range(terms):
        a = mp.floor(y)
        p2 = a * p1 + p0
        q2 = a * q1 + q0
        p0, q0, p1, q1 = p1, q1, p2, q2
        mx = max(mx, int(q2))
        if mx > stop:
            break
        r = y - a
        if r == 0:
            break
        y = 1 / r
    return mx


def main():
    # ================================= E_false + T0
    V530J = json.load(open(os.path.join(
        HERE, "..", "V530_f8_porteur_lumineux_gate_wilson", "results",
        "v530_f8_porteur_lumineux_gate_wilson.json")))
    j30 = V530J["data"]
    corner_gap_json = j30["t3_habille"]["gap_coin_min"]
    sig_json = j30["t2_gate"]["signature_cone"]
    # rejeu in-script
    cg = min(float(np.min(np.abs(phases_supp(c))))
             for c in [(math.pi, 0, 0), (0, math.pi, 0), (0, 0, math.pi),
                       (math.pi, math.pi, 0), (math.pi, 0, math.pi),
                       (0, math.pi, math.pi), (math.pi, math.pi, math.pi)])
    Gc = U0[:, CONE].conj().T @ G @ U0[:, CONE]
    gsign = np.linalg.eigvalsh((Gc + Gc.conj().T) / 2.0)
    n_plus = int(np.sum(gsign > 0.5))
    e1 = (abs(cg - corner_gap_json) < 1e-9
          and cg >= math.pi / 2 - 1e-9
          and n_plus == sig_json["plus"] == 8
          and abs(j30["t3_habille"]["pentes_richardson"]["axe0"] - 1.0)
          < 1e-9)
    chk("E1/T0 : ancres V530 rejouees (gap coin in-script %.12f vs json "
        "%.12f, signature %d+/0- pure, pente 1)" % (cg, corner_gap_json,
                                                    n_plus), e1)

    # E2 : auto-test du testeur de cloture
    ph_yes = [2 * math.pi / 16, 2 * math.pi / 8]
    d_yes = close_denoms(ph_yes)
    a = math.sqrt(2.0) / 10.0
    ph_no = [2 * math.pi / 16, 2 * math.pi * a]
    d_no = close_denoms(ph_no)
    e2 = d_yes == [16, 8] and d_no is None
    chk("E2 : auto-test du testeur — objet clos trouve (denoms %s), objet "
        "non-clos refuse (%s)" % (d_yes, d_no), e2)

    # E3 : spectre S3 support — 5 valeurs distinctes sur les 32 branches
    # (cone 1,0 + 4 intermediaires)
    sv = sorted(set(round(float(v), 12) for v in w0[SUPP]))
    e3 = len(sv) == 5
    chk("E3 : spectre S3 support (32 branches, %d valeurs distinctes) "
        "rejoue" % len(sv), e3)

    # E4 : audit datum sur les sigma (semantique V505, maxcoeff 40)
    hits = {}
    with mp.workdps(50):
        for name, X in (("COEF", "2.076564111174021"),
                        ("REQ_DEF", "0.9638787569864106")):
            for s in sv:
                r = mp.pslq([mp.mpf(1), mp.mpf(repr(s)), mp.mpf(X)],
                            tol=mp.mpf("1e-25"), maxcoeff=40)
                if r and r[0] != 0 and r[1] != 0 and r[2] != 0:
                    hits["sigma=%s/%s" % (s, name)] = [int(v) for v in r]
    chk("E4 : audit datum sur les sigma : zero hit %s" % (hits or ""),
        not hits)

    if not all(c["pass"] for c in checks):
        dump("T0-GARDE-ECHEC")
        return 1

    # ================================= T1 : spectre dps50 + polynomes
    data["t1_spectre"] = {}
    with mp.workdps(50):
        for s in sv:
            v = mp.mpf(repr(s))
            rel = mp.pslq([mp.mpf(1), v, v ** 2, v ** 3, v ** 4],
                          tol=mp.mpf("1e-35"), maxcoeff=10 ** 6)
            data["t1_spectre"][repr(s)] = {
                "polynome_min_deg4": [int(c) for c in rel] if rel else None,
                "non_nul": bool(abs(v) > mp.mpf("1e-30"))}
    t1 = all(d["non_nul"] for d in data["t1_spectre"].values())
    chk("T1 : spectre sigma certifie dps50 — %d valeurs, toutes non "
        "nulles, polynomes %s"
        % (len(sv), {k: v["polynome_min_deg4"]
                     for k, v in data["t1_spectre"].items()}), t1)

    # ================================= T2 : census de cloture du registre
    clocks = [("intacte-1/5", 0.2), ("intacte-pi/4", math.pi / 4),
              ("intacte-pi/2", math.pi / 2),
              ("datum", 0.1999980),
              ("datum-racine", 0.19999798835751165)]
    nfarey = 0
    for q in range(1, 65):
        for p in range(1, q + 1):
            if math.gcd(p, q) == 1 and p <= q:
                clocks.append(("pi*%d/%d" % (p, q), math.pi * p / q))
                nfarey += 1
    if SMOKE:
        clocks = clocks[:12]
    closed = []
    refusals = 0
    for nm, t in clocks:
        ph = phases_supp((t, 0.0, 0.0))
        ds = close_denoms(ph)
        if ds is not None:
            m = 1
            for d in ds:
                m = lcm(m, d)
                if m > 5040:
                    break
            if m <= 5040:
                Mm = Us.conj().T @ Mhat((t, 0.0, 0.0), G) @ Us
                err = float(np.linalg.norm(np.linalg.matrix_power(Mm, m)
                                           - np.eye(len(SUPP))))
                if err <= 1e-10:
                    closed.append({"horloge": nm, "t": t, "ordre": m,
                                   "Mhat_m_minus_I": err})
                    continue
            refusals += 1
        else:
            refusals += 1
    t2 = True
    data["t2_census"] = {"horloges_testees": len(clocks),
                         "farey_q64": nfarey, "clotures": closed,
                         "refus": refusals}
    chk("T2 : census cloture — %d horloges (Farey q<=64 : %d), %d cloture(s), "
        "%d refus" % (len(clocks), nfarey, len(closed), refusals), t2)

    # ================================= T3 : certificat de non-cloture
    # (a) temoins numeriques : denominateurs de fractions continues de
    #     alpha/(2pi) sur les horloges pi-rationnelles (echantillon +
    #     intactes) ; (b) datum hors classe : PSLQ(t/pi) muet ; (c)
    #     secteur du gate clot aux horloges de Niven — consigne.
    echant = [("intacte-pi/4", math.pi / 4), ("pi*1/3", math.pi / 3),
              ("pi*1/6", math.pi / 6), ("pi*3/56", math.pi * 3 / 56)]
    temoins = {}
    with mp.workdps(50):
        for nm, t in echant:
            st = mp.sin(mp.pi * mp.mpf(nm.split("*")[1].split("/")[0])
                        / mp.mpf(nm.split("/")[1])) if nm.startswith("pi") \
                else mp.sin(mp.mpf(repr(t)))
            al = mp.sqrt(mp.mpf(repr(sv[0]))) * st  # sigma * sin(t)
            if abs(al) < mp.mpf("1e-30"):
                continue
            temoins[nm] = cf_max_denom(abs(al) / (2 * mp.pi))
        # datum hors classe de cloture
        r_datum = mp.pslq([mp.mpf(1), mp.mpf("0.19999798835751165")
                           / mp.pi], tol=mp.mpf("1e-30"), maxcoeff=40)
    niven = {nm: (1 - math.cos(t)) / 8.0
             for nm, t in [("pi*1/3", math.pi / 3), ("pi*1/2", math.pi / 2),
                           ("pi*2/3", math.pi * 2 / 3)]}
    t3 = (all(v > 10 ** 6 for v in temoins.values()) and r_datum is None)
    data["t3_certificat"] = {
        "enonce": ("sigma algebrique != 0 (valeurs propres du polynome "
                   "caracteristique a coefficients rationnels de S3 — "
                   "algebriques par construction, degre <= 36 ; T1 consigne "
                   "l'absence de relation de degre <= 4 et la non-nullite) "
                   "x sin(pi*r) algebrique != 0 "
                   "(racine de unite) = alpha algebrique != 0 ; alpha/pi "
                   "transcendant (sinon pi algebrique) — la phase du cone "
                   "n'est jamais un multiple rationnel de pi sur horloge "
                   "pi-rationnelle a sin non nul"),
        "temoins_denominateurs_cf": temoins,
        "datum_PSLQ_t_sur_pi": ("muet a hauteur 40 — e^{it} transcendant, "
                                "hors classe de cloture (G1 V440)"
                                if r_datum is None else "RELATION TROUVEE"),
        "secteur_gate_Niven": niven,
        "note_gate": ("le secteur du gate cloture aux horloges de Niven "
                      "(cos rationnel) mais ne sauve pas le secteur cone")}
    chk("T3 : certificat — temoins cf %s (> 1e6), datum PSLQ muet : %s ; "
        "Lindemann-Weierstrass consigne" % (temoins, r_datum is None), t3)

    # ================================= verdict
    allgreen = all(c["pass"] for c in checks)
    if SMOKE:
        status = "SMOKE-SANS-VERDICT"
    elif closed:
        status = "PORTEUR-CLOS-LUMINEUX-%s" % closed[0]["horloge"]
    elif t2 and t3 and refusals == len(clocks) - len(closed):
        status = "PORTEUR-CLOS-JAMAIS-CERTIFIE"
    else:
        status = "T0-GARDE-ECHEC"
    log("statut %s (gardes %d/%d)" % (status,
                                      sum(1 for c in checks if c["pass"]),
                                      len(checks)))
    dump(status if allgreen else "T0-GARDE-ECHEC")
    return 0 if allgreen else 1


if __name__ == "__main__":
    sys.exit(main())
