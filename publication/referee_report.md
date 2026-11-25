# Rapport de relecture (référendum de journal majeur)

**Manuscrit :** *An exactly unitary Clifford quantum cellular automaton with Spin(10) content: exact anomaly cancellation, an exact Gauss law, and the traced-word structure of the loop factor* — `publication/paper_exact.pdf`, 1 auteur (Mohammed Haouach), ~10 pages + 5 figures + 4 tables.

**Journal cible simulé :** revue de physique théorique générale (type PRD / Phys. Rev. Research / JHEP).

**Recommandation : révision majeure** (le fonds est sérieux et vérifiable, mais plusieurs surclarations, un point technique central et la structuration de la revendication principale doivent être corrigés avant publication).

---

## 1. Résumé du manuscrit (tel que lu par le rapporteur)

L'auteur construit un automate cellulaire quantique sur réseau cubique dont la cellule porte le module 36-niveaux de l'algèbre de Clifford Cl(10,0) ≃ M₃₂(ℝ) (le spinor de Dirac 32-dim + deux paires de singulets neutres), mis à jour par un produit fixé d'ordre huit de rotations planes de Spin(10). Les revendications sont :

1. **Théorèmes exacts** (identités vérifiées à la précision machine sur la construction) : unitarité et det U = 1 ; miroir spectral ± (mécanisme : forme réelle/Majorana de Cl(10,0)) ; annulation des huit coefficients d'anomalie d'une génération du Modèle Standard dans le 16 ; le 5/3 comme rapport de traces ; fermeture exacte d'une loi de Gauss locale sur une couche de liens adjoints ; composites « nés figés » sous un lien dynamique.
2. **Une mesure structurelle interne** : le « facteur de boucle » comme fonctionnelle cosinusoïdale exacte de l'angle de Wilson (63 classes de phases paires), avec une décimation exacte en block-spin qui exclut toute provenance par renormalisation à une particule (angles internes s'additionnent, jamais ne se divisent).
3. **Négatifs assumés** : douze nœuds sans gap exacts (doublage, somme chirale −6, Nielsen–Ninomiya affiché et non masqué) ; pas de terme de Wilson/overlap/domain-wall ; pas de mode chiral léger connu ; phases de singulet déclarées en input ; aucun nombre du papier n'est une mesure physique.

La reproductibilité est un point fort déclaré : script de certification unique (V554) rejouant les artefacts archivés d'expériences numérotées, pré-enregistrements antérieurs au calcul.

---

## 2. Points forts

1. **Honnêteté disciplinaire rare.** Le papier fait la liste exhaustive de ce que la construction ne fait pas (Section 8), refuse la limite continue, refuse toute phénoménologie, et déclare les inputs (ordre canonique, poids de stage, couplage, phases de singulet). C'est le comportement attendu d'un papier honnête sur un objet non physique encore, et il faut le saluer.
2. **Reproductibilité de niveau ingénierie.** La carte claim→script (Table IV), les pré-enregistrements datés, la certification unique rejouable avant soumission : le rapporteur a vérifié la présence de `V554_certification_papier_exact` dans l'arborescence du dépôt ainsi que l'index des expériences ; la chaîne existe telle que décrite. Peu de soumissions font cela.
3. **Le miroir spectral a un mécanisme, pas une coïncidence.** La démonstration que le pairing ± vient de la forme réelle (Frobenius–Schur, table sur les onze signatures p−q mod 8, Table II) est le meilleur passage du papier : c'est une explication, pas une observation.
4. **La position vis-à-vis de Nielsen–Ninomiya est la bonne.** Afficher les doubleurs plutôt que les masquer, et montrer qu'un terme de type Wilson re-ègappe aussi les nœuds physiques (l'ensemble des nœuds sans gap est un *input*), est exactement la discussion qu'un lecteur exige et qu'on ne voit presque jamais.
5. **Le no-go additif des angles (Théorème 11)** est un vrai théorème d'énoncé net, démontré sur l'algèbre et testé constructivement sur trois tirages Haar et le choix structuré R = G†. Il ferme proprement une route entière de "coarse-graining produit un facteur de boucle".

---

## 3. Préoccupations majeures

### M1. « Exact » signifie ici « à la précision machine », pas « exact ». 
La quasi-totalité des « théorèmes » (Th. 2, 4, 5, 7, 8, 9, 10) est « prouvée » par une valeur numérique à ~10⁻¹⁵–10⁻¹⁶. Le texte oscille entre « exact » et « à la précision machine » sans fixer la frontière. Pour un lecteur de mathématiques physiques, une identité d'opérateurs n'est pas certifiée par un floor de flottant : ou (a) une vérification en arithmétique exacte (rationnels/entiers de Hurwitz — la structure est algébrique, c'est faisable au moins pour Th. 2, 3, 7 et 10) est fournie, ou (b) chaque théorème est re-qualifié (« vérifié à la précision machine, déviation max 1,9×10⁻¹⁴ ») et le mot « exact » est réservé aux items réellement démontrés en une ligne d'algèbre (Th. 6, U(π/2)=w ; le no-go Th. 11). Le papier dit déjà « l'annulation est arithmétique exacte, pas un fit » pour les anomalies — mais 2,22×10⁻¹⁶ n'est pas 0. Cette reformulation partout est la première correction exigée.

### M2. La couche de jauge ne produit aucune dynamique. 
Le théorème 9 (composites nés figés) et la conclusion de la Section 5 le disent : la loi de Gauss est exacte, mais la couche adjoint « fournit de la cinématique, pas des forces ». Le rapporteur considère que cela doit remonter dans le titre ou l'abstract : l'abstract promet « an exact Gauss law » sans mentionner que le secteur de jauge est gelé. Un lecteur pressé conclura qu'une théorie de jauge interagissante est construite ; en réalité, un champ de jauge sans interaction effective (H|_ker = (−g)C₂,ℓ|_ker, échange inter-composites nul) est construit. Ce n'est pas un défaut technique — c'est honnête — mais la surfacturation de l'abstract ne l'est pas.

### M3. L'ordre canonique des 45 facteurs est un input non expliqué, et il porte tout.
Section 4.3 : cinq shuffles cassent la fermeture d'ordre huit « à la déviation 1,0 » (cassure, pas perturbation) — c'est convaincant comme sensibilité, mais cinq essais ne font pas un census. Le papier admet que « l'origine de l'ordering canonique lui-même » reste ouverte (Section 9). Or c'est *l'input central* du modèle : sans justification de pourquoi CET ordre, la construction a le statut d'une bijection choisie à la main, et les théorèmes 4–6 dépendent de ce choix. Exiger : (a) un census d'ordres (au moins un échantillonnage systématique : rotations, inversions, 45! est inaccessible mais une famille paramétrée est atteignable), (b) une formulation explicite dans l'abstract que le quantifié du papier est conditionnel à cet input.

### M4. Le « facteur de boucle » du titre n'est pas le facteur de boucle. 
Le papier le dit lui-même : déficit 0,9644 contre 1/(16π), aucun angle fermé du root n'est un croisement, le rapport de Cartan qui fixerait le déficit est 0/0 sur toute la classe d'horloge fermée. Le titre et l'abstract (« the traced-word structure of the loop factor ») sont défendables, mais la phrase « the one number the construction was asked to explain » (Section 9) surstate : la construction n'explique pas 1/(16π), elle le *mesure en face* et nomme le déficit. Recommandation : réécrire l'abstract et la Section 9 en « le poids tracé du lien est une fonctionnelle cosinusoïdale exacte ; le facteur de boucle n'en est pas déduit, et le papier montre qu'il ne peut pas venir de la décimation ». C'est presque déjà écrit — mais alors retirer « loop factor » du champ sémantique du titre.

### M5. Le contenu Modèle Standard est du bookkeeping emprunté. 
Le papier le reconnaît (Th. 1 = [1–6]). Ce qui est nouveau, c'est que ce module est l'état interne d'un automate exactement unitaire qui le met à jour, avec l'horloge qui se quantifie elle-même (Th. 6). C'est une vraie et belle contribution — mais alors le papier doit s'assurer qu'il n'existe pas de littérature QCA + fermions de chiralité qu'il n'a pas citée (les QCAs de Schumacher–Nielsen [16] et de Gottesman [11] sont cités ; la littérature « lattice fermion + Clifford » de type t'Hooft–Bargmann constructions et les travaux récents sur fermions de réseau sans doubleurs par automates ne sont pas couverts). Une passe de recherche de non-nouveauté par un second lecteur est demandée.

### M6. Le comptage chirale des nœuds mérite sa démonstration. 
12 nœuds sans gap exacts, somme chirale −6, un nœud de plus que les 15 momenta réels de la zone de Brillouin en bloc (Fig. 3a parle de « 15 node momenta » pour les masses des doubleurs). La convention (qu'est-ce qui compte comme nœud vs croisement, qui porte quel chiral charge −1/+1, pourquoi la somme est −6 et non −4 comme pour les doubleurs usuels 3+1D) n'est pas dérivée dans le texte. Une sous-section de deux colonnes avec la table des 12 momenta et leurs charges chirales est exigée.

### M7. Aucune limite continue, aucun régime physique — et c'est assumé, mais alors où va la physique ?
Le papier déclare qu'aucun nombre n'est une masse, un angle de mélange ou un couplage mesuré de la nature. Correct. Mais un jury de revue majeure doit pouvoir dire au lecteur *pourquoi* cet objet intéresse la physique : la réponse implicite (fondation finie, machine-checkable, sur laquelle le programme phénoménologique pourra se construire : les phases de singulet porteraient les masses) doit être explicite et courte en fin d'Introduction. Actuellement le lecteur doit deviner le programme.

---

## 4. Points mineurs

1. **Abstract :** une seule phrase de 9 lignes, incompressible, avec cinq revendications empilées. Le découper en trois phrases thématiques.
2. **Table I :** la mise en page du PDF casse les lignes (les valeurs de l'anomalie U(1)³ « 2,220446049250313×10⁻¹⁶ » se lisent sur une ligne isolée après « SU(2) ») ; re-régénérer la table avec une colonne unique « coefficient | valeur ».
3. **Notation italique :** « Cl(10*,*0) » partout (l'italique s'étend sur la virgule) ; « det*U* = 1 » ; «*−*16 » ; plusieurs exposants orphelins en début de ligne (lignes 89–90, 112–113 : « −14 » / « −15 » sur leur propre ligne). Passer le preprocess LaTeX avec soin.
4. **Référence [30] :** Majorana, *Nuovo Cimento* 5, 129 — vérifier l'année (le fac-simile usuel est 1928, « Teoria simmetrica dell'elettrone »).
5. **« the 63 simple subalgebras »** (Section 9) apparaît une seule fois, sans définition, et contredit le dénombrement des « huit coefficients d'anomalie » de la Table I. Élucider (63 = 63 classes de phases paires ? 63 sous-algèbres de quoi ?).
6. **Fig. 1–5 :** le rapporteur n'a pas accès aux rendus finaux dans le flux de relecture ; s'assurer que (a) les multiplicités de Fig. 1b sont lisibles en gris, (b) Fig. 5a marque explicitement les 4 croisements avec leurs valeurs numériques en légende, pas seulement visuellement.
7. **Section 7 :** « a factor 3400006,6 away » — c'est 340 000 6,6 ? Formater (3,4×10⁶ ?). Le passage « the certified count is 55326, a factor 3400006.6 away » est illisible tel quel.
8. **Table IV :** les entrées « chain kernel 12 | W(J·L)W=−64I » et « V272 dynamical chain | V370 singlet leakage » partagent une cellule ; séparer.
9. **Anglais :** globalement très bon, mais quelques calques (« the book », « the tower ») gagneraient une paraphrase ; « certified » est utilisé 40+ fois, envisager « archived/verified » après la première définition pour éviter l'effet mantra.
10. **Référence manquante :** le papier cite Elitzur [27] pour l'obstruction du no-gauge-breaking ; le lien exact entre « kernel singulet vide sous porte gelée » et le théorème d'Elitzur mérite une phrase de plus (l'analogue est faible : Elitzur interdit la brisure *spontanée* d'une symétrie *locale* ; ici il s'agit d'absence d'état invariant à une particule — le parallèle est rhétorique, le dire).

---

## 5. Questions à l'auteur (réponses attendues en révision)

**Q1.** Th. 2 : les huit anomalies s'annulent « en arithmétique exacte » sur la table de charges certifiée. Les charges sont-elles des rationnels exacts dans le script (fractions d'entiers de la table SU(5)) ? Si oui, donner la sortie en valeur exacte (0 exactement), et réserver les flottants au texte de certification. Si non, justifier le mot « exact ».

**Q2.** Th. 5 : l'intertwine Q est unique (nullité 1). Que se passe-t-il pour les signatures quaternioniques de la Table II — le mécanisme prédit-il explicitement l'absence de pairing dans ces signatures, et est-ce testé sur au moins une construction témoin Cl(q,r), q>0 ?

**Q3.** Th. 6 : U(π/2)=w est démontré en une ligne. Pourquoi le couplage fermé g=π/4 n'est-il pas le couplage physique — le papier l'appelle « the closed value of Theorem 6 » mais le couplage implémenté est 1/5. Quelle est la relation exacte entre les deux (les spectres à g=1/5 sont-ils aussi exactement ±-pairés — oui, d'après Th. 5, uniformément en g) ? Si le pairing est uniforme, pourquoi l'horloge fermée a-t-elle un statut spécial ?

**Q4.** Section 5 : le module de lien dynamique est tronqué à 1⊕45⊕210 (λ₂₁₀ = 96,0, défaut de Gram 1,8×10⁻¹⁵). Quel est le coût de la troncature sur la fermeture de la loi de Gauss — le commutateur [Q_A,Q_B] = if_ABC Q_C est-il encore exact sur le sous-espace tronqué, et sinon, à quel point ?

**Q5.** Th. 9 : H|_ker = (−g)C₂,ℓ|_ker *exactement* — c'est un énoncé fort. D'où vient l'exactitude (une identité d'algèbre ou un annulant au floor) ? Démonttrer en deux lignes dans le texte, pas seulement en script.

**Q6.** Section 6.2 : les 63 classes de phases paires — donner leur liste ou leur génération (63 = 3·21 ? 2⁶−1 ?) en annexe, sinon le théorème 10 n'est pas reproductible indépendamment du script.

**Q7.** Section 6.3 : le block-spin niveau 1 donne le bloc on-site exact 2(GR)² — « la doublage cinématique dérivée d'un RG spatial ». Est-ce un argument en faveur d'une interprétation physique (les doubleurs sont *dérivés* ici, pas éliminés) ? Si oui, c'est un point fort sous-exploité — le dire explicitement.

**Q8.** Section 6.4 : « Burnside rank 25 » de la cellule icosaédrale fermée — d'où vient l'icosaèdre ? La cellule est cubique (Section 2) et icosaédrale (Section 6.4). Si « icosaédral » désigne la structure d'icosaedre du 45 des rotations planes, le dire ; sinon, contradiction apparente à lever.

**Q9.** Section 8 : le coût de causalité du bond non-abélien (rayon dégradé à 0,2716) — le rayon du bond certifié est-il exactement 1 en unités de cellule (donc 0,2716 exprimé en quoi) ? Préciser la normalisation.

**Q10.** Reproductibilité : le dépôt est-il public (DOI Zenodo ou GitHub taggé) au moment de la soumission ? Le Table IV référence V196…V554 ; le rapporteur a vérifié la présence de V554 et de l'index des pré-enregistrements — confirmer que chaque script de la table est rejouable sans GPU et sans réseau.

---

## 6. Vérification locale du rapporteur

Le rapporteur a vérifié, dans l'arborescence du dépôt soumis :

- `archive/experiments/root_rebuild/V554_certification_papier_exact/V554_certification_papier_exact.py` — présent, en-tête conforme (« certification-papier-exact, 139e expérience, booking reservations review/pre_registrations_root.md, V554 ») ;
- `review/pre_registrations.md` et `review/pre_registrations_root.md` — présents ;
- `results/` — 172 entrées de logs/artefacts datés 2026-10 à 2026-11, dont les logs V132–V135 cités ;
- `publication/` — `paper_exact.pdf`, `template.tex`, `preprocess.py`, `make_figures_exact.py`, `doi.json`, `fetch_dois.py` — la chaîne de build déclarée existe.

Non vérifié par le rapporteur (et à mettre en annexes ou à publier) : le rejeu réel de V554 sur artefacts, et la comparaison sortie de V554 ↔ Table IV.

---

## 7. Verdict

**Révision majeure.** Le manuscrit est d'une honnêteté technique rare, la reproductibilité est exemplaire pour un papier solo, et la contribution réelle — une horloge de Clifford qui se quantifie elle-même sur un module de Spin(10), un no-go additif sur les angles, un affichage assumé du doubleur — est publiable. Mais trois corrections conditionnent l'acceptation : (1) la frontière « identité exacte / vérifié à la précision machine » doit être propre partout, ou remplacée par de l'arithmétique exacte là où c'est possible ; (2) l'abstract ne doit pas laisser croire à un champ de jauge dynamique ni à une déduction du facteur de boucle ; (3) l'ordre canonique, input central, doit recevoir au moins un census d'ordres et une phrase sur son statut épistémique dans l'abstract. Les questions Q1–Q10 attendent des réponses item par item.

*— Le rapporteur*
