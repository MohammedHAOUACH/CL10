#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V547 - tribunal-porte-fermee (fermeture de la porte ouverte du
programme mecanisme m_H ; booking 2026-11-23, ordre auteur « ferme
cette porte ouverte » ; 132e experience ; reservations
review/pre_registrations_root.md, V547 ; idiom copie de
V546_tribunal_mecanisme_carte_complete).

Rejoue les 14 jsons officiels V533-V546 (statut, gardes, duree),
rejoue la correlation V541 (ecart_sigma, reserve « PAS une
derivation »), cense les litteraux de porte du programme (papier +
ledger), verdict unique. Fermeture par jugement (precedent V537/V546),
pas par mesure nouvelle : aucune physique calculee. Verdicts boques :
PORTE-FERMEE-MECANISME-CLOS (fermeture rendue ; rien de certifie
n'est perdu ; aucune porte residuelle dans le programme) ou
PORTE-RESIDUELLE-PROGRAMME-OUVERT (le recensement trouve une porte
residuelle du programme — la fermeture ne rend pas).
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
SMOKE = os.environ.get("V547_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}

DOSSIERS = {"V533": "V533_derivation_splitting_barreau_dix",
            "V534": "V534_mot_exponentiation",
            "V535": "V535_rapport_pas_a_pas",
            "V536": "V536_barreau_10_force",
            "V537": "V537_tribunal_programme_mecanisme",
            "V538": "V538_gaz_boucles_cluster",
            "V539": "V539_mots_ensembles",
            "V540": "V540_lignes_multipliees",
            "V541": "V541_horloge_splitting",
            "V542": "V542_puissances_nommees",
            "V543": "V543_barreau_10_croisement",
            "V544": "V544_self_energie_porteur",
            "V545": "V545_coefficient_208",
            "V546": "V546_tribunal_mecanisme_carte_complete"}
# issue bookee par experience (statut exact, booke a l'inscription)
ATTENDU = {
    "V533": "SPLITTING-COINCIDENCE-NOMMEE",
    "V534": "MOT-PUISSANCE",
    "V535": "RAPPORT-PAS-A-PAS-ABSENT",
    "V536": "BARREAU-10-CONVENTION",
    "V537": "ROUAGE-ABSENT-CARTE-COMPLETE",
    "V538": "GAZ-BOUCLES-HORS-FENETRE",
    "V539": "MOTS-ENSEMBLES-HORS-FENETRE",
    "V540": "LIGNES-MULTIPLIEES-HORS-FENETRE",
    "V541": "HORLOGE-SPLITTING-ACCORD-SOUS-1SIGMA",
    "V542": "PUISSANCE-NOMMEE-SANS-MECANISME",
    "V543": "BARREAU-10-CONVENTION-CONFIRMEE",
    "V544": "SELF-ENERGIE-HORS-FENETRE",
    "V545": "COEFFICIENT-INSOUCIANT",
    "V546": "MECANISME-TROUVE-HORLOGE-SPLITTING-ACCORD-SOUS-1SIGMA",
}
# ancre bookee : ecart_sigma du json officiel V541
ANCRE_ECART = 0.17359263258883417
# litteraux de porte du programme dans le ledger (historique, jamais
# reecrit) — lignes bookees
LITTERAUX_LEDGER = {
    "porte laissee a l'intervention physique de l'auteur": [5000, 6912],
    "porte ouverte (precedent V465/V537)": [7015],
}
# hits « porte » du ledger appartenant a d'autres programmes (V394,
# G0-G4, suite gelee, echappee profondeur) — consignes, non juges
HORS_PERIMETRE = [2087, 2713, 6001, 6071, 6178, 6465, 6489]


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
    jn = ("v547_tribunal_porte_ferme_mecanisme_smoke.json" if SMOKE
          else "v547_tribunal_porte_ferme_mecanisme.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    with open(os.path.join(HERE, "results", jn), "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data,
                   "pass": all(c["pass"] for c in checks),
                   "wall_time": round(time.time() - T0, 1)},
                  fh, indent=1)
    log("ecrit %s" % jn)


def main():
    # ---- T0 : les 14 jsons existent, statuts bookes exacts, gardes
    # toutes vertes ; pass = true et wall_time pour V538-V546 (jsons
    # V533-V537 anterieurs a la convention racine — amendement consigne
    # a l'inscription) ----
    tableau = {}
    j41 = None
    e1 = e2 = True
    for v, dossier in DOSSIERS.items():
        jn = "%s_%s.json" % (v.lower(), dossier.split("_", 1)[1])
        p = os.path.join(ROOT, "archive", "experiments", "root_rebuild",
                         dossier, "results", jn)
        d = json.load(open(p))
        ng = sum(1 for c in d["data"]["checks"] if c["pass"])
        tg = len(d["data"]["checks"])
        passe = d.get("pass")
        ok_pass = (passe is True) if passe is not None else (ng == tg)
        duree = d.get("wall_time")
        if duree is None:
            duree = d["data"].get("duree_s")
        tableau[v] = {"statut": d["status"], "pass": passe,
                      "gardes": "%d/%d" % (ng, tg), "duree_s": duree}
        e1 = e1 and ok_pass and ng == tg
        e2 = e2 and d["status"] == ATTENDU[v]
        if v == "V541":
            j41 = d
        log("%s : %s (%s, %s s)" % (v, d["status"], tableau[v]["gardes"],
                                    duree))
    data["t0_tableau"] = tableau
    chk("T0/E1 : 14 jsons officiels rejoues, pass = true (ou gardes "
        "toutes vertes pour V533-V537, amendement consigne), statuts "
        "dans les issues bookees exactement ? %s" % (e1 and e2),
        e1 and e2)

    # ---- T1 : correlation V541 rejouee (ancre bookee, |ecart| <= 1,
    # reserve « PAS une derivation ») ----
    ecart = j41["data"]["t1"]["ecart_sigma"]
    t1 = {"ecart_sigma": ecart,
          "ancre_bookee": ANCRE_ECART,
          "delta_vs_ancre": abs(ecart - ANCRE_ECART),
          "sous_1sigma": abs(ecart) <= 1.0,
          "reserve_PAS_une_derivation":
              "PAS une derivation" in json.dumps(j41["data"]["reserve"])}
    data["t1_correlation"] = t1
    e3 = (t1["delta_vs_ancre"] <= 1e-6 and t1["sous_1sigma"]
          and t1["reserve_PAS_une_derivation"])
    chk("T1 : ecart_sigma rejoue a <= 1e-06 de l'ancre, |ecart| <= 1, "
        "reserve presente ? %s (ecart %.6f sigma)"
        % (e3, ecart), e3)

    if not all(c["pass"] for c in checks):
        dump("T0-GARDE-ECHEC")
        return 1

    # ---- T2 : recensement des litteraux de porte du programme ----
    papier = open(os.path.join(ROOT, "doc",
                               "final_publication.md")).read().splitlines()
    p_hits = [i for i, ln in enumerate(papier, 1) if "open door" in ln]
    p_ok = (len(p_hits) == 1
            and "remains the open door (V546" in papier[p_hits[0] - 1])
    ledger = open(os.path.join(ROOT, "doc",
                               "facts_ledger.md")).read().splitlines()
    l_hits = {}
    l_ok = True
    for lit, lignes in LITTERAUX_LEDGER.items():
        got = [i for i, ln in enumerate(ledger, 1) if lit in ln]
        l_hits[lit] = got
        l_ok = l_ok and got == lignes
    data["t2_census"] = {
        "papier_open_door": {"lignes": p_hits, "attendu": 1,
                             "conforme": p_ok},
        "ledger_programme": {"litteraux": l_hits, "total": sum(
            len(g) for g in l_hits.values()), "attendu": 3,
            "conforme": l_ok},
        "hors_perimetre": [{"ligne": n, "texte": ledger[n - 1].strip()}
                           for n in HORS_PERIMETRE]}
    # E_false : une porte ouverte du programme mecanisme subsiste APRES
    # la porte qui est fermee — attendu FAUX ; la garde passe si FAUX
    residuel = not (p_ok and l_ok)
    chk("T2 : E_false — une porte ouverte du programme subsiste APRES "
        "la porte fermee ? %s (papier %d hit(s) l. %s ; ledger %d "
        "litteraux historiques) — la garde passe si FAUX"
        % ("VRAI" if residuel else "FAUX", len(p_hits), p_hits,
           sum(len(g) for g in l_hits.values())), not residuel)

    if residuel:
        dump("PORTE-RESIDUELLE-PROGRAMME-OUVERT")
        return 1

    # ---- verdict unique ----
    if SMOKE:
        status = "SMOKE-SANS-VERDICT"
    else:
        status = "PORTE-FERMEE-MECANISME-CLOS"
    data["fermeture"] = {
        "ordre_auteur": "ferme cette porte ouverte",
        "date_ordre": "2026-11-23",
        "axiome_retire": (
            "l'axiome d'extension laisse ouvert aux plis V465/V537/"
            "V546 — fournir une extension de la racine supplyant le "
            "mecanisme qui calcule l'exposant nomme 3/4 comme ratio de "
            "masse — est retire par ordre auteur"),
        "enonce_final": (
            "la correlation d'horloge certifiee V541 (ecart 0,1736 "
            "sigma, reserve « PAS une derivation ») reste l'enonce "
            "final du programme mecanisme m_H"),
        "mecanisme": (
            "le mecanisme de l'exposant nomme reste absent PAR MESURE "
            "(V534-V546) ; la porte est close par ordre (jugement, "
            "precedent V537/V546) — aucune porte ouverte ne subsiste "
            "dans le programme"),
        "precedents": ["V465 (porte laissee a l'auteur)",
                       "V537 (tribunal de programme)",
                       "V546 (tribunal de vague)"]}
    log("statut %s (gardes %d/%d)" % (status,
                                      sum(1 for c_ in checks
                                          if c_["pass"]), len(checks)))
    dump(status if allgreen_ok() else "T0-GARDE-ECHEC")
    return 0 if allgreen_ok() else 1


def allgreen_ok():
    return all(c["pass"] for c in checks)


if __name__ == "__main__":
    sys.exit(main())
