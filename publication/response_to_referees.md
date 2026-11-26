# Réponse au rapporteur — `publication/paper_exact.pdf`

Révision majeure reçue (`publication/referee_report.md`). Chaque remarque
pertinente est traitée ci-dessous ; les deux mesures nouvelles exigées par
les conditions (1) et (3) ont été pré-enregistrées avant exécution
(`review/pre_registrations_root.md`, bloc V555-V556) et jouées : V555
`ARITHMETIQUE-EXACTE-TENUE`, V556 `CENSUS-ORDRE-FAMILLE` (rouge consigné).
Le manuscrit est re-certifié après pli : V554
`CERTIFICATION-PAPIER-EXACT-VERT`, 7/7.

## Corrections conditionnant l'acceptation

**M1 — frontière exact / machine.** Option (a) retenue là où l'algèbre le
permet, option (b) partout ailleurs. V555 vérifie en arithmétique exacte
(entiers Python / `Fraction`, aucun flottant) : les huit coefficients
d'anomalie sont **exactement 0** (charges rationnelles de dénominateur
≤ 6, table flottante certifiée en accord à 2,2×10⁻¹⁶) ; Tr Y²(5) = 5/6
et le rapport 5/3 sont exacts ; les constantes de structure f_ABC sont
des entiers (720 non nuls), l'identité de Jacobi a un défaut exactement
nul sur les 91 125 triples, les Casimirs valent exactement 45 et 64 ; le
recensement des 63 classes de phase est un dénombrement entier exact
(3¹⁰ = 59 049 mots, k_range [−160, 20]). Ailleurs le mot « exact » est
requalifié : la note de méthode (§1) énonce désormais que « exact »
marque l'identité, pas la numéricité, et l'abstract sépare explicitement
les deux régimes. Table 1 : la valeur U(1)³ est affichée
2,2×10⁻¹⁶ « float floor ; exactement 0 en rationnels ».

**M2 — jauge gelée dans l'abstract.** Le titre porte désormais « a frozen
exact Gauss law » ; l'abstract dit : « the composites it allows are born
frozen at Casimir values, so the bond layer supplies kinematics, not
forces ». La conclusion du §5 est inchangée (elle était déjà correcte).

**M3 — census d'ordres.** V556 joue la famille figée de 299 ordres
(inscrite avant exécution). Résultat consigné, y compris là où il
contredit l'attente : la fermeture d'ordre 8 à π/4 tient pour 79/299
ordres — les 44 rotations cycliques (conjuguées du produit), le
renversement, les 7 transpositions de paires commutantes, 2 renversements
d'étapes, 24 des 200 mélanges — et est détruite pour 220/299 (déviation
≥ 0,75). L'identité U(π/2) = w est indépendante de l'ordre **au signe
près** : U(π/2) = ±w pour les 299 ordres (défaut ≤ 9,8×10⁻¹⁶ partout,
signe = parité du réordonnancement). La phrase du manuscrit « the
identity U(π/2)=w itself fails at 9.797174393178828e-16 » était fausse
(9,8×10⁻¹⁶ est le plancher machine : l'identité tient) ; elle est
remplacée par l'énoncé du census (§4.3), et l'abstract porte : « the
ordering of the 45 factors is an input of the model, and a census of 299
re-orderings finds the order-eight closure destroyed in 220 of them ».
§9 ajoute : « the census gives 79 realizations and no selection
principle ».

**M4 — « loop factor » du titre.** Titre : « … and the cosine traced
bond weight ». §6 re-titré « The traced bond weight, and why the loop
factor cannot come from decimation ». §9 : « The loop factor is not
derived by the construction, and this paper does not claim otherwise :
what is measured inside the automaton is the traced bond weight … with
its deficit against 1/(16π) named as one factor ». La phrase « the one
number the construction was asked to explain » est supprimée.

**M5 — nouveauté / littérature.** Le papier ne prétend pas épuiser la
littérature QCA + fermillons ; la passe de non-nouveauté par un second
lecteur est acceptée comme étape de soumission (arXiv d'abord). Les
travaux 't Hooft/Bargmann et QCAs chirals récents sont hors du périmètre
des théorèmes énoncés (qui sont des identités de la construction, pas
des comparaisons) ; le paragraphe de nouveauté itemisée (§1) reste la
réponse de fond.

**M6 — démonstration du comptage chiral.** §4.4 ajoute la convention
(nœud = moment sans gap du specteur un-pas du secteur 16 sur la zone de
Brillouin en bloc ; chiralité = signe du produit des deux pentes
tangentes non plates, le troisième axe étant exactement plat partout) et
la **Table 3** des douze momenta (unités de π/2) et charges : 3 nœuds
+1, 9 nœuds −1, somme −6. La phrase explique pourquoi ce n'est pas le
−4 du comptage naïf 3+1D : l'ensemble de nœuds de ce pas n'est pas le
naïf (momenta en π/2 à composante nulle, axe plat entrant par la
convention de pente).

**M7 — où va la physique.** Phrase finale ajoutée en fin d'introduction
: substrat fini, causal, machine-checkable pour un programme
phénoménologique ; les phases de singulet déclarées sont l'entrée des
masses ; §8 énonce ce que le programme devrait fournir.

## Points mineurs

1. Abstract découpé en trois phrases thématiques (construction + input
   d'ordre ; identités exactes vs machine + jauge gelée ; poids de lien
   tracé + non-déduction du facteur de boucle + négatifs).
2. Table 1 : valeurs compactes, plus de césure des mantisses.
3. Césures des exposants : corrigées par les valeurs compactes (Table 1)
   et le reformatage 3,4×10⁶ (§7) ; les littéraux complets restent dans
   les artefacts et le texte de certification.
4. Majorana : année corrigée **1928** (réf. 30).
5. « the 63 simple subalgebras » (§9) : supprimé — c'était une confusion
   avec les 63 classes de phases ; §9 dit désormais « the anomaly
   cancellation of all eight coefficients of Table 1 ». La génération
   exacte des 63 classes est donnée au §6.2 (indices pairs distincts
   réalisés par les sommes des demi-valeurs propres de Cartan
   {−16, −6, 2} le long des mots de longueur 10 ; 58 à coefficient non
   nul ; table (indice, comptage) à l'artefact V555).
6. Fig. 1b : multiplicités affichées ; Fig. 5a : légende portant les
   quatre croisements (0,19810 ; 0,57785 ; 1,0049 ; 1,3474 — valeurs
   complètes au §6.2, bookées à la certification).
7. « a factor 3400006.6 away » → « a factor 3,4×10⁶ away ».
8. Table de reproductibilité : lignes séparées (le rendu PDF fusionnait
   visuellement deux lignes ; re-vérifié après reconstruction).
9. « certified » réduit de 20 à 10 occurrences (le mot reste défini une
   fois en §1 ; ailleurs « verified » / « archived »).
10. Elitzur : phrase ajoutée — le parallèle est rhétorique (Elitzur
    interdit la brisure spontanée d'une symétrie locale ; l'énoncé ici
    est l'absence d'état invariant à une particule).

## Questions Q1–Q10

**Q1.** Oui : les charges sont des rationnels exacts (dénominateur ≤ 6) ;
V555 rend les huit coefficients **exactement 0** en `Fraction` ; les
flottants ne restent que dans le texte de certification (accord 2,2×10⁻¹⁶).
**Q2.** Le mécanisme prédit l'absence de pairing réel pour les signatures
quaternioniques (Table 2 : type de Frobenius–Schur périodique en p−q
mod 8, sources [28,29,31]) ; un témoin explicite Cl(q,r) avec q>0 n'est
pas construit dans ce papier — c'est consigné comme travail futur, la
classification elle-même étant citée, pas redémontrée.
**Q3.** Le pairing est uniforme en g (Th. 5, résidu 1,78×10⁻¹⁵ sur toute
la grille) ; g = π/4 a un statut spécial non par le pairing mais par la
**quantification** : c'est la valeur où le produit ordonné a l'ordre
exact 8 (Th. 6), ce qui rend l'horloge périodique ; g = 1/5 est un input
phénoménologique hors de la classe fermée.
**Q4.** La troncature 1⊕45⊕210 est un sous-module exact (défaut de Gram
1,78×10⁻¹⁵) ; la fermeture est énoncée et vérifiée sur le noyau neutre
(défaut de Gauss du Hamiltonien complet 7,7×10⁻¹⁴ ; défaut de Gauss de la
chaîne 1,76×10⁻¹⁵). Un contrôle du commutateur hors noyau sur le module
tronqué n'est pas affirmé comme exact et ne l'est pas.
**Q5.** Démonstration en deux lignes ajoutée au §5 : sur le noyau neutre
C₂,matière = C₂,ℓ = C₂,lien (appariement en charge totale nulle) et
0 = C₂,tot = C₂,matière + C₂,lien + 2 J·L donne J·L|ker = −C₂,ℓ|ker ;
en substituant dans H = ½C₂,lien + g J·L vient H|ker = (½−g)C₂,ℓ|ker
identiquement ; le coefficient mesuré 0,3000000000000001 est l'image
flottante de ½−1/5.
**Q6.** Génération donnée au §6.2 (voir mineur 5) ; la table complète
(indice, comptage) est consignée au json V555 — reproductible
indépendamment du script V202.
**Q7.** Dit explicitement au §6.3 : le doublement est *dérivé* par la
renormalisation de bloc elle-même, ce qui est précisément pourquoi le
retirer à la main est un input.
**Q8.** Clarifié au §6.4 : la cellule icosaédrique est la cellule certifiée
I_h à 12 faces utilisée comme facteur tensoriel de l'extension (V358), pas
la cellule cubique de transport ; le rang de Burnside compte les orbites de
sa batterie de rotations certifiée.
**Q9.** Normalisation précisée au §8 : le pas certifié est un polynôme
trigonométrique de degré 1 en chaque quasi-impulsion (rayon exactement une
cellule, §4.5) ; 0,2716 est l'amplitude des modes de Fourier de degré 2
et 3 du lien non-abélien (celle du pas local est 0) — test de support
radius-1, pas un rayon en unités de cellule.
**Q10.** Le dépôt (scripts numérotés + pré-enregistrements + artefacts,
dont V554 rejouable sans GPU ni réseau) sera taggé et déposé avec DOI au
moment de la soumission ; la Table 5 (claim→script) est la carte de
rejouabilité.

## État après pli

`publication/paper_exact.pdf` : 12 p., 5 figures, 5 tables ; V554 VERT
7/7 sur le manuscrit replié (littéraux étendus aux quatre croisements,
amendement consigné à l'inscription ; paragraphes « l'angle de fermeture
élu par la charge de Cartan » puis « the measured remainder » ajoutés —
ce dernier avec 4 litteraux bookés V564/V565 et exception d'officialité
consignée, jsons sans champ pass global, precedent V534) ;
corpus 474 expériences (458 publication), 464 PASS + 10 rouges (V556
rouge consigné, non caché).
