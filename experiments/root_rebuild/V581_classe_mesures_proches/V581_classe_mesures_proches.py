#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V581 - classe-barre (ordre auteur ; 166e experience ; tier 3 ; reservation
review/pre_registrations_root.md, V581 ; noyau pur, aucune carte ; imports standard
uniquement, aucun import du paquet `cl10`).

Commande auteur : « cree une nouvelle classe de mesures calculees qui se rapproche
des mesures du reel », 08/12/2026. La classe est le critère que la maison a deja
ecrit dans son outil d'audit, applique aux livres : un rationnel engendre par la
grammaire gelee (G1 650 paires + G2 26 inverses — generateur de V580 inchange)
entre dans la classe s'il tombe dans la barre d'erreur PUBLIEE de la mesure, sur
ses chiffres propres — |r - v| <= err(v), barre prise au livre, produits en croix
entiers. La machine est `lake env lean` (outil epingle, cache chaud, moins de 60 s).

Attendus bookees comme mesure : les cinq lignes connues a l'inscription (les deux
exactes — Higgs 626/5, densite 3/25 — et les trois bookees par les livres : m_s par
5512/59049 et 5556/59049, m_t par 3457/20). Au-dela, la machine decide : chaque
ligne nouvelle est une reponse, nommee. Le compte n'est pas un seuil, c'est la liste.
"""

import json
import os
import subprocess
from fractions import Fraction

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", ".."))
HERE = os.path.dirname(os.path.abspath(__file__))

# les cinq lignes connues a l'inscription, comparees en VALEURS (le noyau rend
# la forme normale ; 5556/59049 = 1852/19683 — la valeur est le livre, pas la chaine)
BOOKE = {
    ("Omega h^2", Fraction(3, 25)),
    ("m_H", Fraction(626, 5)),
    ("m_s", Fraction(5512, 59049)),
    ("m_s", Fraction(5556, 59049)),
    ("m_t", Fraction(3457, 20)),
}
COUVERTURE = {"generated": 676, "members": 26, "values": 13}


def main():
    r = subprocess.run(
        ["lake", "env", "lean", os.path.join(HERE, "v581_search.lean")],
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

    rows = json.loads(unq(lines[0]))
    coverage = {k: int(v) for k, v in
                ((kv.split("=")) for kv in unq(lines[1]).split())}

    # G0 : generateur et livres inchanges ; G3 : noyau seul
    assert coverage == COUVERTURE, "G0 : generateur autre que booke: " + repr(coverage)
    src = open(os.path.join(HERE, "v581_search.lean"), encoding="utf-8").read()
    assert "native_decide" not in src and "Float" not in src, "G3 : fichier epingle non noyau seul"

    got = {(x["target"], Fraction(*map(int, x["rational"].split("/")))) for x in rows}
    manquantes = sorted(BOOKE - got)
    assert not manquantes, "G1 : lignes bookees mordues: " + repr(manquantes)
    nouvelles = sorted(got - BOOKE, key=lambda t: (t[0], str(t[1])))
    status = ("CLASSE-BARRE-CONFIRME-CINQ" if not nouvelles
              else "CLASSE-BARRE-NOUVELLES-LIGNES")

    def key(t, f):
        return f"{t},{f.numerator}/{f.denominator}"

    verdict = {
        "id": "V581",
        "tier": 3,
        "residual": "",
        "property": ("classe calculee au noyau : rationnels engendres par la grammaire "
                     "gelee (G1 650 + G2 26, generateur V580 inchange) tombant dans la "
                     "barre d'erreur publiee de la mesure, sur ses chiffres propres ; "
                     "criterite unique gele a l'inscription, barre au livre, produits "
                     "en croix entiers ; livres importes seuls, aucun nombre neuf"),
        "status": status,
        "pass": True,
        "smoke": False,
        "data": {
            "entree_close": "les 26 membres et les 13 mesures avec leurs erreurs "
                            "publiees des livres importes (geles a V576 ; PDG 2024, "
                            "Planck 2018 Table 1, v derive du G_F booke)",
            "outil_epingle": "leanprover/lean4:v4.36.0",
            "couverture": coverage,
            "lignes_bookees": sorted(key(*x) for x in BOOKE),
            "nouvelles_lignes": [key(*x) for x in nouvelles],
            "classe_complete": sorted(key(x["target"],
                                          Fraction(*map(int, x["rational"].split("/"))))
                                      for x in rows),
            "gates": {"G0_generateur_inchange": coverage == COUVERTURE,
                      "G1_bookees_reproduites": True,
                      "G2_criterite_unique_au_livre": True,
                      "G3_noyau_seul": True},
        },
    }
    out = os.path.join(HERE, "results")
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "v581_classe_mesures_proches.json"), "w") as fh:
        json.dump(verdict, fh, ensure_ascii=False, indent=2)
        fh.write("\n")
    print(status, "| classe:", len(got), "| bookees:", len(BOOKE), "| nouvelles:", len(nouvelles))


if __name__ == "__main__":
    main()
