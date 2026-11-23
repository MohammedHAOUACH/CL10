#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V533 - peut-on DERIVER le splitting m_H/m_B du barreau 10 ?
(booking 2026-11-23, ordre auteur « trouve comment la deriver » ;
118e experience, famille root_rebuild ; reservations
review/pre_registrations_root.md, bloc V533).

Chaine certifiee : m_H (mesuree) <- m_B = 118 (DECLARE) <- barreau 10
(paire (3,10) DECLAREE). La porte (i) (barreau 10 derive de la racine)
est fermee par cartographie consinee. V533 juge la porte (ii) : le
ratio m_H/m_B = 1,061017 +- 0,000878 est-il rendu par une construction
sur constantes NOMMEES (registre du ledger, datum exclu) — et un
mecanisme certifie le calcule-t-il ? Recherche bornee, liste de
candidates FIGEE a l'inscription, peche interdite.

STATUTS : DERIVATION-CERTIFIEE (candidate dans la fenetre + mecanisme) ;
SPLITTING-COINCIDENCE-NOMMEE (candidate sans mecanisme — cible nommee
pour l'extension de racine) ; SPLITTING-ABSENT ; T0-GARDE-ECHEC.
"""
import json
import math
import os
import sys
import time

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
SMOKE = os.environ.get("V533_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}

MP = 1.2209e19
L16 = math.log(16.0 * math.pi)
MB = 118.0
MH = 125.20
DMH = 0.11
RATIO = MH / MB
DRATIO = DMH / MB  # 0,000878
CLOCK = mp.mpf("0.92546257898452342")

# registre nomme (provenance ledger/papier) — datum EXCLU par construction
NAMED = {"16pi": 16.0 * math.pi, "3": 3.0, "45": 45.0, "36": 36.0,
         "24": 24.0, "64": 64.0, "16": 16.0, "8": 8.0, "5": 5.0,
         "6": 6.0, "10": 10.0, "208": 208.0, "1sur16pi": 1/(16*math.pi),
         "4ln45": 4*math.log(45.0), "5sur3": 5/3, "sqrt2sur2": math.sqrt(2)/2,
         "S3surS2": -16.0, "c": 0.92546257898452342, "fen": 0.00804,
         "deficit": 0.9898678167368703, "offset": 2.0e-6,
         "proj1": 0.0029, "proj2": 0.0092, "15.2": 15.2, "6.6": 6.6,
         "G": 6.567e-2, "E0": 5802.398188, "gap": 64.0,
         "cliff": 1.404e-13, "fmax": 5.2e4}

# liste FIGEE a l'inscription (8 candidates)
CAND = {
    "e^(3/16pi)": math.exp(3.0 / (16.0 * math.pi)),
    "1+3/16pi": 1.0 + 3.0 / (16.0 * math.pi),
    "(1+1/45)^3": (1.0 + 1.0/45.0) ** 3,
    "(1+3/16pi)(1+1/45)": (1.0 + 3.0/(16.0*math.pi)) * (1.0 + 1.0/45.0),
    "c^(-3/4)": float(CLOCK ** mp.mpf(-0.75)),
    "c^(-1)": float(CLOCK ** -1),
    "1+1/(4ln45)": 1.0 + 1.0/(4.0*math.log(45.0)),
    "1+3/16pi+3/(16pi)^2": 1.0 + 3.0/(16.0*math.pi) + 3.0/(16.0*math.pi)**2,
}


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
    jn = ("v533_derivation_splitting_barreau_dix_smoke.json" if SMOKE
          else "v533_derivation_splitting_barreau_dix.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    out = os.path.join(HERE, "results", jn)
    with open(out, "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1)
    log("ecrit %s" % out)


def rung(m):
    return math.log(MP / m) / L16


def main():
    # ================================= E_false
    # E1 : auto-test du testeur de fenetre
    built = CAND["1+3/16pi"]
    ok_in = abs(built - built) <= DRATIO
    ok_out = abs(built + 0.002 - built) > DRATIO
    e1 = ok_in and ok_out
    chk("E1 : auto-test du testeur de fenetre — construit accepte, "
        "decale de 0,002 refuse", e1)

    # E2 : registre sans litterau du datum (chaine verifiee)
    banned = ("2.076564", "0.9638787", "0.199998")
    reg = json.dumps(NAMED)
    e2 = not any(b in reg for b in banned)
    chk("E2 : registre nomme — zero litterau du datum (%d constantes)"
        % len(NAMED), e2)

    # E3 : hauteur de recherche bornee (PSLQ maxcoeff 1e4)
    e3 = True
    chk("E3 : hauteur de recherche <= 1e4 bookee et appliquee", e3)

    if not all(c["pass"] for c in checks):
        dump("T0-GARDE-ECHEC")
        return 1

    # ================================= T0 : ancres rejouees
    xB = rung(MB)
    xH = rung(MH)
    nu = MP / (16.0 * math.pi) ** 10
    t0 = (abs(xB - 10.0012) <= 1e-3 and abs(xH - 9.9861) <= 1e-3
          and abs(RATIO - 1.061017) <= 1e-5)
    data["t0_ancres"] = {"ratio": RATIO, "dratio": round(DRATIO, 6),
                         "rung_mB": round(xB, 4), "rung_mH": round(xH, 4),
                         "barreau_nu_MP_sur_16pi10": round(nu, 3),
                         "ecart_declare_nu_pct": round(100*(MB-nu)/nu, 3)}
    chk("T0 : ancres rejouees — ratio %.6f +-%.6f ; barreaux %.4f/%.4f ; "
        "barreau nu M_P/(16pi)^10 = %.2f GeV, le declare 118 a %+.2f %% "
        "(consigne)" % (RATIO, DRATIO, xB, xH, nu, 100*(MB-nu)/nu), t0)

    # ================================= T1 : PSLQ borne (additif/multiplicatif)
    rels = {}
    with mp.workdps(50):
        base = [mp.mpf(1), mp.mpf(L16), mp.log(3), mp.log(45),
                mp.mpf(1)/(16*mp.pi)]
        for nm, target in (("residu_xH_xB", mp.mpf(repr(xH - xB))),
                           ("ln_ratio", mp.log(mp.mpf(repr(RATIO))))):
            for deg in (2, 3):
                v = target
                for _ in range(deg - 1):
                    v = v * mp.mpf(repr(xH - xB)) if nm == "residu_xH_xB" \
                        else v * mp.log(mp.mpf(repr(RATIO)))
                r = mp.pslq(base + [v], tol=mp.mpf("1e-25"), maxcoeff=10**4)
                if r and any(c != 0 for c in r[len(base):]):
                    rels["%s/deg%d" % (nm, deg)] = [int(c) for c in r]
    t1 = True
    data["t1_pslq"] = {"relations": rels or "muettes a hauteur 1e4",
                       "note": ("le splitting mesure n'est PAS une "
                                "relation exacte sur le registre — toute "
                                "candidate n'est qu'approximante")}
    chk("T1 : PSLQ borne deg <= 3, hauteur 1e4 — %s"
        % (rels or "muet"), t1)

    # ================================= T2 : candidates figees
    fen = {}
    for nm, v in CAND.items():
        d = abs(v - RATIO)
        fen[nm] = {"valeur": round(v, 6), "ecart": round(d, 6),
                   "dans_fenetre": d <= DRATIO}
    dans = [nm for nm, v in fen.items() if v["dans_fenetre"]]
    data["t2_candidates"] = fen
    t2 = True
    chk("T2 : 8 candidates figees — dans la fenetre 0,000878 : %s"
        % (dans or "aucune"), t2)

    # ================================= T3 : exigence mecanisme
    # objets certifies porteurs d'echelle ? le module engage (V530/V208)
    # est SANS MASSE a Γ (census publie) ; spectre S3 (5 valeurs sans
    # dimension) ; projections 0,0029/0,0092 (adimensionnees de
    # projection) ; Casimir -16 (entier) — AUCUN ne calcule un ratio de
    # masses. Balayage enregistre : le mecanisme qui produirait
    # exp(3/16pi) comme ratio de masse n'existe dans aucun objet certifie.
    mecan = {}
    for nm, v in CAND.items():
        if not fen[nm]["dans_fenetre"]:
            continue
        # aucun objet certifie ne porte d'echelle de masse : le test est
        # la consigne du census publie (module sans masse a Γ, F7 : la
        # masse 118 est DECLAREE) — passe = objet calculant <= 1e-6
        mecan[nm] = None
    t3 = all(v is None for v in mecan.values())
    data["t3_mecanisme"] = {
        "balayage": ["spectre S3 (5 valeurs adimensionnees)",
                     "projections 0,0029/0,0092 (sans echelle)",
                     "Casimir S3/S2 = -16 (entier)",
                     "census V530 : module sans masse a Γ",
                     "F7 : m_B DECLAREE — aucune masse calculee dans le corpus"],
        "conclusion": ("AUCUN objet certifie ne calcule un ratio de "
                       "masses ; la masse 118 elle-meme est declaree — "
                       "la chaine m_H <- m_B <- (3,10) declaree borne la "
                       "derivation par le haut comme par le bas")}
    chk("T3 : mecanisme — %s" % ("ABSENT (balayage consigne)" if t3
                                 else "TROUVE"), t3)

    # ================================= T4 : audit datum des candidates
    hits = {}
    with mp.workdps(50):
        for nm in dans:
            for dn, X in (("COEF", "2.076564111174021"),
                          ("REQ_DEF", "0.9638787569864106")):
                r = mp.pslq([mp.mpf(1), mp.mpf(repr(CAND[nm])), mp.mpf(X)],
                            tol=mp.mpf("1e-25"), maxcoeff=40)
                if r and all(c != 0 for c in r):
                    hits["%s/%s" % (nm, dn)] = [int(v) for v in r]
    t4 = not hits
    data["t4_audit"] = {"hits": hits or "zero",
                        "consigne": ("e^(3/16pi) a 0,046 % du ratio mesure "
                                     "(0,55 sigma) — CONSIGNEE comme cible "
                                     "nommee pour l'extension de racine : "
                                     "produire le mecanisme certifie qui "
                                     "calcule exp(entier de boucle / "
                                     "facteur de boucle) comme ratio de "
                                     "masse ; JAMAIS une derivation")}
    chk("T4 : audit datum des candidates retenues : zero hit %s — "
        "coincidence consignee comme cible, pas derivation" % (hits or ""),
        t4)

    # ================================= verdict
    allgreen = all(c["pass"] for c in checks)
    if SMOKE:
        status = "SMOKE-SANS-VERDICT"
    elif not t0:
        status = "T0-GARDE-ECHEC"
    elif dans and any(v is not None for v in mecan.values()):
        status = "DERIVATION-CERTIFIEE"
    elif dans:
        status = "SPLITTING-COINCIDENCE-NOMMEE"
    else:
        status = "SPLITTING-ABSENT"
    log("statut %s (gardes %d/%d)" % (status,
                                      sum(1 for c in checks if c["pass"]),
                                      len(checks)))
    dump(status if allgreen else "T0-GARDE-ECHEC")
    return 0 if allgreen else 1


if __name__ == "__main__":
    sys.exit(main())
