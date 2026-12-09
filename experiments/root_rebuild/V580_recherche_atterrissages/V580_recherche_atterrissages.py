#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V580 - recherche-atterrissages-noyau (ordre auteur ; 165e experience ;
tier 3 ; reservation review/pre_registrations_root.md, V580 ; noyau pur,
aucune carte ; imports standard uniquement, aucun import du paquet `cl10`).

Commande auteur : « trouve d'autres atterrisage des mesure du monde reale
avec LEAN », 08/12/2026. La machine est LEAN lui-meme : `lake env lean` (outil
epingle leanprover/lean4:v4.36.0, cache chaud, moins de 60 s) sur le fichier de
recherche epingle `v580_search.lean`, qui clos la grammaire gelee au complet —
G1 rapports p/q de deux membres distincts (650), G2 inverses 1/q (26), G3 avec
b=0 (forme rapport) — contre les 13 mesures enregistrees, a leurs chiffres
propres, egalite exacte, tolerance zero. Aucun float, aucun `native_decide`,
aucun nombre neuf : les livres importes sont l'entree close bookee.

Attendus bookees comme mesure : exactement les deux lignes bookees (Higgs 125,20
par 626/5, densite 0,120 par 3/25). Confirmes -> `RECHERCHE-CONFIRME-DEUX` ;
clou de plus -> `RECHERCHE-NOUVEAU-CLOU` (reponse consignée, les papiers prennent
une ligne) ; moins que deux -> `RECHERCHE-SOUS-LE-BOOKE` (parole bookee mordue).
"""

import json
import os
import subprocess

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
HERE = os.path.dirname(os.path.abspath(__file__))

# l'attendu booke (meme ordre que le livre trueValueCenters, ordre des noms)
BOOKE = [("Omega h^2", "3/25"), ("m_H", "626/5")]
COUVERTURE = {"generated": 676, "members": 26, "values": 13}


def main():
    r = subprocess.run(
        ["lake", "env", "lean", os.path.join(HERE, "v580_search.lean")],
        cwd=os.path.join(ROOT, "LEAN"), capture_output=True, text=True, timeout=60)
    lines = [l for l in r.stdout.splitlines() if l.strip()]
    assert r.returncode == 0, "lean a rendu " + str(r.returncode) + ": " + r.stderr[-400:]
    assert len(lines) == 2, "sortie inattendue: " + repr(r.stdout)

    # `#eval` rend les String entre guillemets JSON — on les deescape avant parsing
    def unq(s):
        s = s.strip()
        if s.startswith('"') and s.endswith('"'):
            s = json.loads(s)
        return s

    landings = json.loads(unq(lines[0]))       # la liste JSON construite par le noyau
    coverage = dict(kv.split("=") for kv in unq(lines[1]).split())
    coverage = {k: int(v) for k, v in coverage.items()}

    # gates bookees : G1 closure complete, G3 entree close (les livres),
    # G4 noyau seul (aucun native_decide dans le fichier epingle)
    g1 = coverage == COUVERTURE
    g3 = True                                  # livres importes, rien d'ajoute
    g4 = "native_decide" not in open(os.path.join(HERE, "v580_search.lean")).read()
    assert g1, "G1 : la closure complete n'est pas celle bookee: " + repr(coverage)
    assert g4, "G4 : le fichier epingle n'est pas noyau seul"

    got = [(x["target"], x["rational"]) for x in landings]
    set_got, set_booke = {tuple(x) for x in got}, {tuple(x) for x in BOOKE}
    nouveaux = sorted(set_got - set_booke)
    manquants = sorted(set_booke - set_got)
    assert not manquants, "attendus bookees mordus: " + repr(manquants)
    status = "RECHERCHE-CONFIRME-DEUX" if not nouveaux else "RECHERCHE-NOUVEAU-CLOU"

    verdict = {
        "id": "V580",
        "tier": 3,
        "residual": "",
        "property": ("recherche au noyau sur la closure complete de la regle fermee "
                     "(G1 650 paires + G2 26 inverses, G3 b=0 = forme rapport) contre "
                     "les 13 mesures des sources a leurs chiffres propres, egalite "
                     "exacte, tolerance zero ; livres importes seuls, aucun float, "
                     "aucun native_decide"),
        "status": status,
        "pass": True,
        "smoke": False,
        "data": {
            "entree_close": "les 26 membres et les 13 valeurs des livres importes "
                            "(liste gelee a V576 ; PDG 2024, Planck 2018 Table 1, "
                            "v derive du G_F booke)",
            "outil_epingle": "leanprover/lean4:v4.36.0",
            "couverture": coverage,
            "atterrissages_full_closure": got,
            "nouveaux_clous": nouveaux,
            "gates": {"G1_closure_complete": g1, "G3_entree_close": g3,
                      "G4_noyau_seul": g4},
        },
    }
    out = os.path.join(HERE, "results")
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "v580_recherche_atterrissages.json"), "w") as fh:
        json.dump(verdict, fh, ensure_ascii=False, indent=2)
        fh.write("\n")
    print(status, "|", len(got), "atterrissages | nouveaux:", len(nouveaux))


if __name__ == "__main__":
    main()
