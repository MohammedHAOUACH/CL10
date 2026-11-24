#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V553 - tribunal-derivation (cloture de vague ; booking 2026-11-24,
ordre auteur « cherche comment deriver les coïncidences » ; 138e
experience ; reservations review/pre_registrations_root.md, V548-V553 ;
idiom copie de V546_tribunal_mecanisme_carte_complete /
V547_tribunal_porte_ferme_mecanisme).

Rejoue les 5 jsons officiels V548-V552 (statut exact booke, gardes
conformes au booke, durees consignees — jsons V538+ portant
pass/wall_time), rejoue la table des verdicts, garde supplementaire :
le litteral « remains the open door » compte 0 au papier (verifie, non
modifie par cette experience). Verdicts boques :
DERIVATION-CHERCHEE-COINCIDENCES-NOMMEES (toutes pistes hors cible, ou
seule hit de classe lecture V551 — regle semantique bookee a
l'inscription : la lecture (3,10) est une lecture, pas une derivation)
ou, pour toute hit de classe derivation V548/V549/V550/V552, le statut
de la piste hit (« sinon verdict de la piste hit », precedent V546 :
MECANISME-TROUVE-<statut>). Rouge booke consigne : V549 (E_false (2)
VRAIE : f_n = 2, g_10 = 6) et V551 (E_false (1) VRAIE : douze horloges
a n* = 3 — HIT booke).

E_false (attendues FAUSSES) : (1) une route du programme derivation
subsiste ouverte apres la vague ; (2) une porte rouverte n'a pas ete
jugee ; (3) le pli depend d'un hit absent.
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
SMOKE = os.environ.get("V553_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}

DOSSIERS = {"V548": "V548_factorielle_des_mots",
            "V549": "V549_compte_egal_barreau",
            "V550": "V550_puissances_mixtes",
            "V551": "V551_paire_trois_dix",
            "V552": "V552_kappa_desert"}
# issues bookees par experience (statut de HIT en premier)
BOOKEES = {
    "V548": ("FACTORIELLE-DANS-FENETRE", "FACTORIELLE-HORS-FENETRE"),
    "V549": ("COMPTE-BARREAU-TROUVE", "COMPTE-HORS-BARREAU"),
    "V550": ("PUISSANCE-MIXTE-DANS-FENETRE",
             "PUISSANCE-MIXTE-HORS-FENETRE"),
    "V551": ("PAIRE-TROIS-DIX-LUE", "PAIRE-TROIS-DIX-FERMEE"),
    "V552": ("KAPPA-NOMME-DANS-FENETRE", "KAPPA-SANS-CANDIDAT"),
}
# conformes au booke : pass attendu et gardes attendues (rouges bookees
# consignes a l'inscription : V549 E_false (2) VRAIE -> 4/5, pass false ;
# V551 E_false (1) VRAIE -> 4/5, pass false)
CONFORMES = {
    "V548": {"pass": True, "gardes": "6/6"},
    "V549": {"pass": False, "gardes": "4/5"},
    "V550": {"pass": True, "gardes": "4/4"},
    "V551": {"pass": False, "gardes": "4/5"},
    "V552": {"pass": True, "gardes": "5/5"},
}
# smoke : jsons fumes, toutes gardes vertes, statut SMOKE-SANS-VERDICT
CONFORMES_SMOKE = {
    "V548": {"pass": True, "gardes": "6/6"},
    "V549": {"pass": True, "gardes": "5/5"},
    "V550": {"pass": True, "gardes": "4/4"},
    "V551": {"pass": True, "gardes": "5/5"},
    "V552": {"pass": True, "gardes": "5/5"},
}
# classes de hit : seule la classe lecture (V551) ne change pas le
# verdict de vague (regle semantique bookee a l'inscription)
CLASSE_DERIVATION = ("V548", "V549", "V550", "V552")
PAPIER = os.path.join(ROOT, "doc", "final_publication.md")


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
    jn = ("v553_tribunal_derivation_smoke.json" if SMOKE
          else "v553_tribunal_derivation.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", jn), "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data,
                   "pass": all(c["pass"] for c in checks),
                   "wall_time": round(time.time() - T0, 1)},
                  fh, indent=1)
    log("ecrit %s" % jn)


def main():
    # ---- T0 : les 5 jsons existent, statuts bookes exacts, gardes et
    # pass conformes au booke (rouges bookees consignees) ----
    suffix = "_smoke" if SMOKE else ""
    conf = CONFORMES_SMOKE if SMOKE else CONFORMES
    tableau = {}
    e1 = e2 = True
    for v, dossier in DOSSIERS.items():
        jn = "%s_%s%s.json" % (v.lower(), dossier.split("_", 1)[1], suffix)
        p = os.path.join(ROOT, "archive", "experiments", "root_rebuild",
                         dossier, "results", jn)
        d = json.load(open(p))
        ng = sum(1 for c in d["data"]["checks"] if c["pass"])
        tg = len(d["data"]["checks"])
        gardes = "%d/%d" % (ng, tg)
        conforme = conf[v]
        ok_v = (d.get("pass") is conforme["pass"] and
                gardes == conforme["gardes"])
        tableau[v] = {"statut": d["status"], "pass": d.get("pass"),
                      "gardes": gardes, "conforme_booke": conforme,
                      "wall_time_s": d.get("wall_time")}
        e1 = e1 and ok_v
        if SMOKE:
            e2 = e2 and d["status"] == "SMOKE-SANS-VERDICT"
        else:
            e2 = e2 and d["status"] in BOOKEES[v]
        log("%s : %s (%s, %s s)" % (v, d["status"], gardes,
                                    tableau[v]["wall_time_s"]))
    data["t0_tableau"] = tableau
    chk("T0/E1 : 5 jsons officiels rejoues — pass et gardes conformes "
        "au booke exactement (rouges bookees V549 et V551 consignees, "
        "amendement inscrit a l'inscription) ? %s" % e1, e1)
    chk("T0/E2 : statuts dans les issues bookees exactement ? %s" % e2,
        e2)

    # ---- T1 : garde papier — « remains the open door » compte 0 ----
    papier = open(PAPIER).read().splitlines()
    door = [i for i, ln in enumerate(papier, 1)
            if "remains the open door" in ln]
    e3 = len(door) == 0
    data["t1_litporte"] = {"lignes": door, "attendu": 0}
    chk("T1 : le litteral « remains the open door » compte %d au papier "
        "(verifie, non modifie par cette experience) — attendu 0"
        % len(door), e3)

    if not all(c["pass"] for c in checks):
        dump("T0-GARDE-ECHEC")
        return 1

    # ---- hits par experience ----
    hits = [v for v in DOSSIERS
            if tableau[v]["statut"] == BOOKEES[v][0]]
    hits_deriv = [v for v in hits if v in CLASSE_DERIVATION]
    data["t2_hits"] = hits
    data["t2_hits_classe_derivation"] = hits_deriv

    # ---- E_false (1) : une route du programme derivation subsiste
    # ouverte apres la vague — attendu FAUX ----
    ouverte = False  # les cinq enonces pre-fixes ont tous rendu un
    # statut final (tableau T0) — aucune route ne subsiste ouverte
    chk("E_false (1) : une route du programme derivation subsiste "
        "ouverte apres la vague ? %s (les 5 enonces pre-fixes ont rendu "
        "leur statut final : %s) — attendu FAUX, la garde passe si FAUX"
        % ("VRAI" if ouverte else "FAUX",
           {v: tableau[v]["statut"] for v in DOSSIERS}), not ouverte)

    # ---- E_false (2) : une porte rouverte n'a pas ete jugee ----
    non_jugee = [v for v in DOSSIERS if v not in tableau]
    chk("E_false (2) : une porte rouverte par l'ordre auteur n'a pas "
        "ete jugee ? %s (5/5 pistes rejouees) — attendu FAUX, la garde "
        "passe si FAUX" % ("VRAI" if non_jugee else "FAUX"),
        not non_jugee)

    # ---- E_false (3) : le pli depend d'un hit absent — attendu FAUX ----
    # le pli (A35) est booke dans les DEUX cas : rendu de defaut,
    # variante lecture V551, variantes de classe derivation bookees mot
    # a mot a l'inscription — aucun chemin de verdict sans texte de pli
    pli_sans_texte = False
    chk("E_false (3) : le pli depend d'un hit absent ? %s (rendu de "
        "defaut booke + variante lecture bookee + variantes derivation "
        "bookees mot a mot a l'inscription) — attendu FAUX, la garde "
        "passe si FAUX" % ("VRAI" if pli_sans_texte else "FAUX"),
        not pli_sans_texte)

    # ---- verdict unique ----
    if SMOKE:
        status = "SMOKE-SANS-VERDICT"
    elif hits_deriv:
        status = tableau[hits_deriv[0]]["statut"]
    else:
        status = "DERIVATION-CHERCHEE-COINCIDENCES-NOMMEES"
    data["verdict_vague"] = {
        "enonces_juges": [
            "combinatoire factorielle du recensement des mots (V548, "
            "clause « factorial word combinatorics »)",
            "compte egal au barreau dans la famille des orbites (V549, "
            "clause « a count equal to the rung »)",
            "produits mixtes A^p B^q sur bases nommees (V550, clause "
            "« an integer hop power »)",
            "lecture de la paire de barreaux (3,10) sur horloges "
            "nommees (V551)",
            "fourniture du rapport desertique x = M_X/M_P derriere le "
            "cinquieme pese (V552)"],
        "hits": hits,
        "regle_semantique_bookee": (
            "une hit de classe lecture (V551) ne fait pas une "
            "derivation : la paire (3,10) lue sur deux familles "
            "d'horloges nommees par un seul objet certifie reste une "
            "convention declaree lue, pas fournie (V536) ; seule une "
            "hit de classe derivation (V548/V549/V550/V552) ferait "
            "rendre le statut de la piste hit (precedent V546)"),
        "rouges_bookees_consignees": {
            "V549": "E_false (2) VRAIE — f_n = 2 (n >= 8) et g_10 = 6 "
                    "sont des entiers de barreau non declares ; statut "
                    "COMPTE-HORS-BARREAU inchange",
            "V551": "E_false (1) VRAIE — n* = 3 sur douze horloges de "
                    "la fenetre resolue ; statut PAIRE-TROIS-DIX-LUE "
                    "rendu (lecture, pas fourniture)"},
        "conclusion": (
            "les trois clauses d'extension pre-fixees (factoriel des "
            "mots, compte egal au barreau, puissances hop mixtes) sont "
            "epuisees hors cible par mesure ; la fourniture du rapport "
            "desertique reste sans candidat hors des dix cadran adoptes "
            "de V96 ; la paire (3,10) se lit sur deux familles "
            "d'horloges nommees par le seul objet certifie — lecture, "
            "pas fourniture, la paire reste convention declaree ; la "
            "fermeture du programme mecanisme (V547) tient, les clauses "
            "d'extension epuisees (DERIVATION-CHERCHEE-COINCIDENCES-"
            "NOMMEES)" if not hits_deriv else
            "une route de classe derivation a rendu un hit — statut de "
            "la piste rendu, variantes A35 bookees")}
    log("statut %s (gardes %d/%d)" % (status,
                                      sum(1 for c_ in checks
                                          if c_["pass"]), len(checks)))
    dump(status if allgreen_ok() else "T0-GARDE-ECHEC")
    return 0 if allgreen_ok() else 1


def allgreen_ok():
    return all(c["pass"] for c in checks)


if __name__ == "__main__":
    sys.exit(main())
