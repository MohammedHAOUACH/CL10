# Provenance des soumissions du zoo V494 (consignee AVANT run)

Gel verifie au run : sha256 de la batterie gelee
`8435101c66f8de9d55dd89cb7da294f730e4cf9e18d7c702379e3d2fdc887eb2`
== freeze.json ; `git diff` de `V440_author_presentation_battery.py`
vide. La batterie est lancee comme module charge depuis son chemin
d'origine, non touchee ; chaque run re-verifie son propre gel.

Regle bookee (lue de la reservation V494, figee avant run) : 6
candidats = squelette exact de la soumission 1 (72 lettres de
rotation dim 8, 6 etages x 12, m_let ∈ {1,2,3}) — l'horloge seul
degre de liberte ; horloges pi*p/q (q <= 256) HORS les censitaires
non scannees, les plus proches de la preimage G2b MESUREE par V493,
2 par classe de denominateurs {q<=32, 32<q<=96, 96<q<=256} ;
cloture grammaticale exigee (k <= 64 — realise k <= 31).

Chaque text de presentation est hache (sha256 ci-dessous) AVANT
d'etre interprete ; le sha256 est consigne dans le json officiel
(dossier `candidats`, cle `sha256`) et l'audit anti-datum (chaines
bookees du root absentees du text) est consigne par candidat.

| dossier | horloge | k (Fermat) | sha256 du text | verdict batterie |
|---|---|---|---|---|
| `soumissions/00_rejouee_soumission_1/` | 0.2 | — (exact (1,-1)) | (copie byte-identique de la soumission V440) | rejugee AU BIT PRES vs enregistrements du 25e compagnon |
| `soumissions/01_candidat_pi2/27/` | pi*2/27 | k <= 31 | f057b46e47db4d69fa22bc20b256c90af2513038b4e5b12313a81f520c106703 | G0 OK, G1 certificat exact, G2 FAIL |
| `soumissions/02_candidat_pi11/25/` | pi*11/25 | k <= 31 | 3e7f5140b2b4728b71c00375a5f5a6391e272d5093b57fa33e546451746d22d7 | G0 OK, G1 certificat exact, G2 FAIL |
| `soumissions/03_candidat_pi3/56/` | pi*3/56 | k <= 31 | bcdfb84a14ae4400e73e6d2885506840d7ebd35d83d9e6c1ec98f685d9a76f8d | G0 OK, G1 certificat exact, G2 FAIL |
| `soumissions/04_candidat_pi5/68/` | pi*5/68 | k <= 31 | 3e223f03bb745ad4285190767de6ec3c44a109d4eb094d69bad28391b8c0235f | G0 OK, G1 certificat exact, G2 FAIL |
| `soumissions/05_candidat_pi83/186/` | pi*83/186 | k <= 31 | 468d0e2c2d8cba2f94b49be89e824a9399b42b849a9043123ffc918512fe772c | G0 OK, G1 certificat exact, G2 FAIL (rel 3,489e-02 — plus proche lecture jamais certifiee) |
| `soumissions/06_candidat_pi49/120/` | pi*49/120 | k <= 31 | e0c136876d0740e0fd35bf0d9a21d8806347079ecef72ea39513c33e27685cc3 | G0 OK, G1 certificat exact, G2 FAIL |

Note de layout : le nom d'horloge « pi2/27 » (etc.) porte un `/` —
le dossier du candidat porte donc un sous-dossier nomme du
denominateur, coherent avec l'archive lue recursivement par V495.
Les 7 verdicts complets (litteraux de la batterie, lignes G2,
audits) sont dans `results/v494_soumissions_zoo_presentations.json`
(cle `candidats`) et par dossier (`results.json`).

Amendement du pli : le run a temporairement remplace
`presentation.json` et le dump `results/` du dossier V440
(comportement documente par le header original) ; le dossier V440 a
ete retabli a l'etat gele au pli (sha256 == git HEAD, verifie) et le
script corrige (snapshot/restore a chaque sortie, garde E_false-6) —
smoke rejoue le 2026-11-21 avec la garde verte.
