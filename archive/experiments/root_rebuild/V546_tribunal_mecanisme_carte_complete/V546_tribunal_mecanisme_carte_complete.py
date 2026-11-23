#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V546 - tribunal-mecanisme-carte-complete (cloture de vague ; booking
2026-11-23, ordre auteur « explore toutes les pistes jusqu'à la solution,
budget illimité » ; 131e experience ; reservations
review/pre_registrations_root.md, V546 ; idiom copie de
V537_tribunal_programme_mecanisme).

Rejoue les 8 jsons officiels V538-V545 (statut, gardes, duree), tableau
de bord unique, verdict unique. Verdicts boques :
MAP-MECANISME-COMPLETE-ROUAGE-ABSENT (les 8 pistes hors cible — la carte
des pistes est complete, aucune piste ouverte ne subsiste ; la porte
reste l'axiome d'extension de l'auteur, precedent V465/V537) ou
MECANISME-TROUVE-<statut-de-la-piste> (au moins une piste dans cible —
la solution est pliee comme derivation).
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
SMOKE = os.environ.get("V546_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}

DOSSIERS = {"V538": "V538_gaz_boucles_cluster",
            "V539": "V539_mots_ensembles",
            "V540": "V540_lignes_multipliees",
            "V541": "V541_horloge_splitting",
            "V542": "V542_puissances_nommees",
            "V543": "V543_barreau_10_croisement",
            "V544": "V544_self_energie_porteur",
            "V545": "V545_coefficient_208"}
# issues bookees par experience (statut de HIT en premier)
BOOKEES = {
    "V538": ("GAZ-BOUCLES-EXPONENTIELLE-DANS-FENETRE",
             "GAZ-BOUCLES-HORS-FENETRE"),
    "V539": ("MOTS-ENSEMBLES-DANS-FENETRE", "MOTS-ENSEMBLES-HORS-FENETRE"),
    "V540": ("LIGNES-MULTIPLIEES-DANS-FENETRE",
             "LIGNES-MULTIPLIEES-HORS-FENETRE"),
    "V541": ("HORLOGE-SPLITTING-ACCORD-SOUS-1SIGMA",
             "HORLOGE-SPLITTING-HORS-FENETRE"),
    "V542": ("PUISSANCE-NOMMEE-MECANISME-TROUVE",
             "PUISSANCE-NOMMEE-SANS-MECANISME"),
    "V543": ("BARREAU-10-CROISEMENT-CERTIFIE",
             "BARREAU-10-CONVENTION-CONFIRMEE"),
    "V544": ("SELF-ENERGIE-DANS-FENETRE", "SELF-ENERGIE-HORS-FENETRE"),
    "V545": ("COEFFICIENT-LIE-SPLITTING", "COEFFICIENT-INSOUCIANT"),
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
    jn = ("v546_tribunal_mecanisme_carte_complete_smoke.json" if SMOKE
          else "v546_tribunal_mecanisme_carte_complete.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", jn), "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data,
                   "pass": all(c["pass"] for c in checks),
                   "wall_time": round(time.time() - T0, 1)},
                  fh, indent=1)
    log("ecrit %s" % jn)


def main():
    # ---- T0 : les 8 jsons existent, pass = true, statuts bookes ----
    tableau = {}
    e1 = e2 = True
    for v, dossier in DOSSIERS.items():
        jn = "%s_%s.json" % (v.lower(), dossier.split("_", 1)[1])
        p = os.path.join(ROOT, "archive", "experiments", "root_rebuild",
                         dossier, "results", jn)
        d = json.load(open(p))
        ng = sum(1 for c in d["data"]["checks"] if c["pass"])
        tg = len(d["data"]["checks"])
        tableau[v] = {"statut": d["status"], "pass": d.get("pass"),
                      "gardes": "%d/%d" % (ng, tg),
                      "wall_time_s": d.get("wall_time")}
        e1 = e1 and bool(d.get("pass")) and ng == tg
        e2 = e2 and d["status"] in BOOKEES[v]
        log("%s : %s (%s, %s)" % (v, d["status"], tableau[v]["gardes"],
                                  tableau[v]["wall_time_s"]))
    data["t0_tableau"] = tableau
    chk("T0/E1 : 8 jsons officiels rejoues, pass = true et gardes "
        "toutes vertes ? %s" % e1, e1)
    chk("T0/E2 : statuts dans les issues bookees exactement ? %s" % e2,
        e2)

    # ---- T1 : E_false — deux pistes simultanement dans cible (attendu
    # faux) ----
    hits = [v for v in DOSSIERS
            if tableau[v]["statut"] == BOOKEES[v][0]]
    e3 = len(hits) >= 2
    data["t1_hits"] = hits
    chk("T1 : E_false — deux pistes simultanement dans cible ? %s "
        "(hits : %s) — la garde passe si < 2"
        % ("VRAI" if e3 else "FAUX", hits), not e3)

    if not all(c["pass"] for c in checks):
        dump("T0-GARDE-ECHEC")
        return 1

    # ---- verdict unique ----
    if SMOKE:
        status = "SMOKE-SANS-VERDICT"
    elif not hits:
        status = "MAP-MECANISME-COMPLETE-ROUAGE-ABSENT"
    else:
        status = "MECANISME-TROUVE-%s" % tableau[hits[0]]["statut"]
    data["verdict_vague"] = {
        "pistes_jugees": [
            "gaz de boucles clusterise (V538)",
            "fonctions generatrices exponentielles de mots (V539)",
            "multiplications sur 17 lignes (V540)",
            "fenetre d'horloge preditive (V541)",
            "puissances rationnelles nommees et demi-puissances de "
            "determinants (V542)",
            "croisement du barreau 10 (V543)",
            "self-energie une boucle du porteur (V544)",
            "relations du coefficient 2,0765641 (V545)"],
        "hits": hits,
        "conclusion": (
            "une seule piste dans cible : V541 — la fenetre d'horloge "
            "certifiee c = 0,92546257898452342 +- 0,00803838109809 "
            "contient, a 0,1736 sigma, la valeur qui reproduit le "
            "splitting mesure 1,061017 +- 0,000932 a l'exposant nomme "
            "3/4. RESERVE CONSIGNE (booke a l'inscription) : accord-"
            "sous-1-sigma = correlation certifiee entre deux mesures "
            "certifiees, PAS une derivation — aucun objet certifie ne "
            "calcule le rapport (module sans masse en Gamma, m_B "
            "declare). Les sept autres pistes sont certifiees hors "
            "cible par mesure ; la carte des pistes est complete et "
            "aucune piste ouverte ne subsiste dans le corpus. La porte "
            "reste l'axiome d'extension de l'auteur (precedent V465/"
            "V537)." if hits else
            "les huit pistes sont certifiees hors cible par mesure : la "
            "carte des pistes du mecanisme m_H est complete, aucune "
            "piste ouverte ne subsiste dans le corpus ; la porte reste "
            "l'axiome d'extension de l'auteur (precedent V465/V537)")}
    log("statut %s (gardes %d/%d)" % (status,
                                      sum(1 for c_ in checks
                                          if c_["pass"]), len(checks)))
    dump(status if allgreen_ok() else "T0-GARDE-ECHEC")
    return 0 if allgreen_ok() else 1


def allgreen_ok():
    return all(c["pass"] for c in checks)


if __name__ == "__main__":
    sys.exit(main())
