# CL10 — formalisation Lean du papier exact

Portée Lean des identités exactes de `doc/paper_exact.md`
(« An exactly unitary Clifford quantum cellular automaton with Spin(10)
content… »). Chaque couche du papier devient un module Lean ; chaque
identité est vérifiée par le noyau Lean (`decide` / `native_decide` /
règles exactes), pas par un flottant. Les données embarquées (tables
`f_ABC`, comptages de survivants, classes de phase) sont les entiers
certifiés des scripts d'archives V555/V539/V202 — jamais réajustés.
Les **livres de valeurs** (livre des mots V539/V126, grille factorielle
V548, orbites V549, lectures V565, tore et amas V372, noyaux
V259/V270/V272, rangs V403/V418/V78/V117/V43/V196, recensement
`(index, count)` des classes de phase V555, intrication
V129/V448/V451/V100/V373) sont importés comme
*données* par `export_data.py` et relus par le noyau ; ce qu'aucun livre ne
porte — les décimales comme `1/(16π)` — est encadré, jamais calculé.
Compte : 619 théorèmes et lemmes (599 théorèmes, 20 lemmes), `lake build`
vert, zéro `sorry`.

## Construction

```
cd LEAN
lake build            # mathlib requis (toolchain épinglée dans lean-toolchain)
```

## Carte : papier → module → théorème

| Énoncé du papier | Module | Théorèmes Lean | Source certifiée |
|---|---|---|---|
| Axiome 1 : module Cl(10,0), 10 générateurs, `h_a² = 1`, `{h_a,h_b} = 0` | `CL10/Clifford.lean` | `h_sq`, `h_anti` (+ versions matrices `h_sq_mat`, `h_anti_mat` via `Φ`) | V555 E1 ; `cl10/clifford.py` |
| Forme réelle, pseudoscalaire `w`, `w² = −1`, ordre 4 | `CL10/Clifford.lean` | `w_sq`, `w_pow4`, `w_trace` | V117 |
| Théorème 1 (partie) : `U(π/2)` = produit des 45 facteurs = `w` ; clôture d'ordre 8 | `CL10/Clifford.lean` | `U2_eq_w`, `U2_pow4` | V131 |
| Théorème 1 (note) : **livre de Cartan certifié** — les cinq plans choisis `(0,1)`, `(2,3)`, `(4,5)`, `(6,7)`, `(8,9)` donnent `I·(h_a h_b)` involutifs, de trace `0`, deux à deux commutants ; les `32` espaces de poids communs sont de dimension `1` (trace du numérateur de projecteur `= 2⁵`) ; le pseudoscalaire **est** leur produit à l'unité `i⁵ = i` près ; la découpe de Weyl est celle de `i·w` (car `w² = −1`), chaque projecteur ayant pour trace `32 / 2 = 16` | `CL10/Clifford.lean` | `cartan_sq_one`, `cartan_trace_zero`, `cartan_commute`, `weight_spaces_one_dim`, `w_is_cartan_product`, `w_split_sixteen` | V555 E1 ; `cl10/clifford.py` |
| Recensement ± (miroir matière/antimatière) | `CL10/Clifford.lean` | `census_pm_w` | V117/V556 |
| Théorème 4 : unitarité exacte de `U₂`, `det U₂ = 1` | `CL10/Step.lean` | `U2_unitary`, `det_U2`, `det_MonMat`, `det_permMat`, `conj_h`, `conj_conj` | V43 |
| Théorème 4 (partie cellule) : l'unitarité est **héritée** du produit de Kronecker (`(A ⊗ₖ B)† (A ⊗ₖ B) = (A† A) ⊗ₖ (B† B)`), et la partie position est unitaire sur la permutation certifiée du pas interne (`P† P = I`) — la matrice `36` niveaux et sa phase de déterminant restent `V43` | `CL10/Step.lean` | `kronecker_unitary`, `perm_step_unitary` | V43 |
| Théorème 4 (module cellule, `36` niveaux sur l'index `Fin 32 ⊕ Fin 4`) : la parité `B` `diag(I₃₂, +1, +1, −1, −1)` est une involution (`G² = I`) et son déterminant vaut `1` — source `cl10/cell.py : parity_np` (« exact by construction »), mêmes quatre signes que `Limits.bParity` | `CL10/Step.lean` | `parityCell_sq`, `parityCell_det` (+ `parityInts`, `parityCell`) | `cl10/cell.py` ; V43 |
| Théorème 4 (module cellule) : les `45` générateurs étendus agissent comme `h_a h_b` sur `S` et comme `0` sur les singlets — ils commutent avec la parité `B`, tuent la direction singulière (`X_A e₃₂ = 0`) et ne sont donc **pas** inversibles sur la cellule, ce qui fait de `det M = 1` une loi du pas et non d'un générateur — source `cl10/cell.py : gauge_ext_np` (« the singlets are singlets ») | `CL10/Step.lean` | `bivCell_sq`, `parityCell_comm_bivCell`, `bivCell_kills_singlets` (+ `bivCell`, `singletBasis`) | `cl10/cell.py` ; V79/V555 E4 |
| Théorème 4 (`det M = 1` sur `36` niveaux, angles symboliques) : le déterminant du pas de cellule vaut `1` pour **tout** couple d'angles singulets — chaque niveau est apparié à son conjugué (`e^{iθ}e^{−iθ} = 1`) et le bloc `32` contribue `1` (`det_U2`) ; les deux angles de phase restent des entrées d'échelle, la matrice `36×36` construite et sa phase de déterminant imprimée restent `V43` | `CL10/Step.lean` | `phaseDiag_det`, `det_cell_step` (+ `phaseEntry`, `phaseDiag`) | `cl10/cell.py : internal` ; V43 |
| Théorème 5 : le miroir `±` **décidé** par les sommes de puissances de `Q` (parties imaginaires nulles → spectre stable par `ζ ↦ ζ⁻¹`), les valeurs entières exactes de ces sommes (`2²⁵`, `−2⁷⁰`, `−2¹¹⁵`, `2¹⁶⁰`, `0`, `−32·2⁹⁰`, `32·2¹⁸⁰`) et les multiplicités `(10, 6, 10, 6)` de la figure 1(a) en arithmétique rationnelle | `CL10/Step.lean` | `mirror_pairing`, `power_sum_values`, `phase_multiplicities` (+ `qCube`, `qFifth`, `qSixth`, `qSeventh`, `cosCleared`, `cosCleared3`) | V117/V52 ; figure 1(a) |
| Théorème 6 : clôture d'ordre **exactement 8** à `g = π/4` sur entiers gaussiens (`Q⁸ = 2¹⁸⁰ • 1`, `Q⁴ ≠ 2⁹⁰ • 1`, `Q² ≠ 2⁴⁵ • 1`) ; la clôture ne sélectionne aucun ordre — témoin non canonique tiré des `79` archivés | `CL10/Step.lean` | `closure_order_eight`, `closure_not_selecting`, `closure_witness_ne_canonical` | V131/V556 ; `census_order.py` |
| Théorème 2 : les 8 coefficients d'anomalie du **16** = 0 | `CL10/Matter.lean` | `anom_su3_cubed`, `anom_u1_cubed`, `anom_grav_u1`, `anom_u1_su3_sq`, `anom_u1_su2_sq` (les 3 triviaux : texte) | V11/V555 E2 |
| §3 (note du théorème 2) : anomalie globale `SU(2)` de [39] — la condition `Z₂` (doublets en nombre pair) décidée sur la même table de charges certifiée | `CL10/Matter.lean` | `witten_doublets_eight`, `witten_su2_even`, `witten_doublet_species_two` | [39] ; table V555 E2 |
| Théorème 3 : `Tr Y²(5̄) = 5/6`, rapport `5/3`, re-derive `20/12` | `CL10/Matter.lean` | `trY2_5`, `ratio_53`, `ratio_20_12` | V196/V555 E3 |
| Théorèmes 2-3 (normalisation) : les indices Dynkin du plongement sont **décidés** sur la normalisation `Y = 2 T` — sommes de carrés d'entrées `= 1/2` pour les huit génératrices `su(3)` et les trois `su(2)` (`λ₈/2` contribuant `1/12 + 1/12 + 4/12`, donc aucun `√3`), et forme `Tr T_a T_b = (1/2) δ_ab` sur les `64` couples | `CL10/Matter.lean` | `t3_half`, `t2_half`, `t_pair_delta` (+ `tSqEntries`, `pauliSqEntries`, `tPair`) | V196/V555 E3 ; `cl10/gauge.py` |
| Théorème 7 : algèbre de lien exacte — `f_ABC` entiers (720 non nuls), antisymétrie, Jacobi défaut 0, Casimir adjoint `64 δ`, Casimir spineur `45`, et clôture de Gauss `[L_A, L_B] = i f_AB^C L_C` **décidée sur le module** (les `2025` couples, l'unité étant celle que porte `biv`) | `CL10/Link.lean` | `f_nonzero_count`, `f_antisym`, `jacobi`, `adjoint_casimir`, `biv_sq`, `spinor_casimir`, `charge_bracket_realizes_f` | V79/V555 E4 |
| §6.1 : survivants `S_n` (table 4), EGF(1) exact, ancre `μ`, négatif-factoriel, min-polynôme de `T·L` | `CL10/Words.lean` | `S_free`, `egf1_val`, `egf1_anchor`, `mu_anchor`, `neg_factoriel`, `minpoly_roots`, `minpoly_distinct` | V539/V534/V548 |
| §5 (table 5) : les multiplicités `32 ⊕ 288 ⊕ 1120` sont **forcées** par le système des moments sur les valeurs propres certifiées de `T·L` (`4, −12, −32`, soit `minpoly_roots`) — le déterminant du système est le Vandermonde publié `-11520`, le triplet publié résout le système publié `1440, 0, 92160`, et un déterminant non nul rend cette solution unique : élimination décidée, pas ajustement (l'ordre des valeurs propres fixe le signe publié) | `CL10/Words.lean` | `moment_det`, `moment_matrix_nonsing`, `moment_system` (+ `momentLambdas`, `momentMatrix`, `momentRhs`, `towerMults`, `towerVec`) | V251 ; `doc/final_publication.md` §10.1 |
| §5 (moments de `T·L`) : les mêmes données certifiées reproduisent le troisième moment publié et se lisent à l'envers comme la liste de multiplicités certifiée `Precision.towerEigs` | `CL10/Words.lean` | `third_moment`, `tower_matches_precision` | V251/V555 ; `CL10/Precision.lean` |
| Théorème 9 : `H|ker = (1/2 − g) C₂,ℓ|ker`, coefficient `0.3`, échelle `0, 19.2, 28.8`, `W†(J·L)W = −64 I₂` | `CL10/Composite.lean` | `coeff_3_10`, `ladder_values`, `ladder_restriction`, `singlet_pair_value` | V269/V271 |
| Théorème 8 (livret) : la fente du fibré est du **livret certifié** — `1568 = 128 + 1440` (ce qui reste recensement : le noyau vide sur la grille `6³` et le noyau dynamique de dimension `6`) | `CL10/Composite.lean` | `fiber_sum` | V251/V259 |
| §6.2 : poids de boucle = fonctionnelle cosinus, 63 classes de phase, `3^10 = 59049` mots, période, parité ; §6.3 : moyenne plate nulle du poids certifié, cible `1/(16π)` non rationnelle, multiplicité `16 = 2^4` certifiée ; classe fermée de l'horloge = poids entier exact (`59049`, `237`, `1`), donc aucune traversée de la cible ; héritage de l'extension tensorielle : le multiplicateur `μ_O(10)` de la factorisation de V418, certifié sur les `120` éléments de `I_h`, tombe dans `{0,1}` — `1` ssi `O^10 = I` (ordre divisant `10`), `0` si `3` divise l'ordre — donc l'écran du dixième rung est **hérité à l'identique** par les `48` porteurs du cinquième, **annulé** par les `40` d'ordre `3`/`6`, et la composante `√5` (le `φ/3` de la cellule dorée) est absente de ce rung | `CL10/Loop.lean` | `kTable_card`, `kTable_total`, `kTable_range`, `kTable_nonempty`, `cosine_period`, `cosine_even`, `cos_period_pi`, `integral_cos_class_vanishes`, `haar_class_vanishes`, `intervalIntegrable_oneClass`, `intervalIntegrable_listSum`, `integral_listSum`, `haar_classSum_vanishes`, `loop_target_not_rational`, `loop_sixteen_certified`, `clockCosR`, `clockCos`, `clockValue`, `clockPairs`, `clockWeights`, `clockCos_closed`, `clockCos_eq`, `clockWeights_value`, `clock_class_integer_part`, `clock_class_values`, `clock_class_ge_one`, `clock_not_target`, `heritageTable`, `heritage_census_partition`, `heritage_census_orders`, `heritage_mu_law`, `heritage_mu_rational`, `heritage_mu_one_eighty`, `heritage_mu_one_orders`, `heritage_mu_zero_orders`, `heritage_carriers_forty_eight`, `heritageScale`, `heritage_scale_one`, `heritage_scale_zero`, `heritage_inherited_not_target`, `heritage_annihilated_below`, `golden`, `golden_law`, `goldenThird`, `goldenThird_law`, `goldenThird_sqrt5_nonzero` | V202/V555 E5 + `LEAN/loop_weight_residuals.json` + V418/V421 (`mu_exact_table`) |
| §6.2 (angles rationnels) : la valeur tracée du théorème 10 aux deux angles rationnels est un **rationnel exact** sur `kTable` — `1` à `η = 0` (tous les cosinus valent `1`, les comptes sont la normalisation `3¹⁰`) et le compte signé des classes à `η = π/2` (cosinus `±1`, compte signé `1`), soit `1/3¹⁰` pour `F₁₀` ; les quatre traversées de `1/(16π)` restent des *positions* | `CL10/Loop.lean` | `f10_at_zero`, `f10_at_half_pi` (+ `cosAtHalfPi`) | V202/V555 E5 |
| Théorème 8 (entropies de canal) : chaque entropie imprimée est le logarithme de la dimension de son canal — `log 1 = 0`, `exp (log d) = d` pour `d = 45` et `d = 210` ; l'affectation secteur ↔ dimension reste la mesure | `CL10/Loop.lean` | `channel_entropy_one`, `channel_entropy_log_45`, `channel_entropy_log_210` | V555/V79 |
| §4.3 : indépendance d'ordre de `U(π/2)` — tout permutation des 45 facteurs donne `±w`, signe = parité des inversions anti-commuantes | `CL10/Orders.lean` | `prod_perm_w_or_negw`, `census_sign_parity`, `swap_adj_dichotomy`, `phase_mul` | V556 |
| Renforcement noyau : anomalies & `5/3` sur entiers, critère « générateurs partagés » (loi de signe du théorème d'ordre), classification mod-8 des 11 signatures (Table 2), pied exact-entier de la tour | `CL10/Precision.lean` | `anom_*_int`, `trY2_5_*`, `ratio_53_int`, `shared_dichotomy`, `antiCodePairs_val`, `adjacent_commuting_count`, `fs_*`, `tower_*` | V117/V555/V556 |
| §8 : les cinq ouvertures (chiralité, masse, multiplicité, CP, ordre) — pied exact-entier au noyau, **réponses dérivées** et résiduels nommés ; grille nodale des `40` modes gapless (entiers du tore, pas `π/4`) | `CL10/Openings.lean` | `w_comm_biv`, `w_anti_gen`, `w_comm_U2`, `singlet_Y0`/`anom_*_singlet`/`singlet_is_unique_bare`/`_int`/`ratio_not_an_integer_power`, `shell_chiral_sum`/`_not_evaded`/`_is_Mpoint`/`shell_one_orbit`/`shell_closed_under_oh`/`oh_order_48`/`shell_orbit_is_12`/`shell_stabilizer_is_4`/`wilson_amp_is_two`/`wilson_amp_zero_only_at_gamma`, `cp_forbidden_10_0`/`cl10_not_cp_capable`/`h_cp_capable`/`cpPhaseCount`/`cp_phase_count_*`, `order_origin_half_angle`/`canonical_sign_structure`/`block_boundary_positions_val`/`block_boundary_anticommits_one`/`block_boundaries_val`/`canonical_cadj_is_block_floor`/`cadjOf`/`blockTransitions`/`shared_pos_of_same_first`/`commute_only_at_block_change`/`cadj_le_blockTransitions_census`/`cadj_witness_zero`/`block_layout_ceiling_val`/`block_layout_modal`, `bzGrid_card`, `nodal_gapless_count`, `nodalNodes_card`, `nodalNodes_nodup`, `nodalNodes_in_grid`, `nodal_shape`, `nodal_mag_histogram`, `nodal_R_corners`, `nodal_M_slice_count`, `nodal_M_slice_is_table3` | Table 3 / V556 / `order_census.json` + `bz_residuals.json` (GPU 0 + 32 threads) |
| §4.4 (livret de la table 3) : le livret de charges n'est **pas** un caractère de signes `Oh` — les `48` actions sur les douze directions sont distinctes et bijectives, l'inversion sans point fixe, et tout livret `{±1}` préservé ou retourné pointwise par les `48` a pour somme `±12` ou `0` (seules les deux constantes sont atteintes) ; la somme imprimée `-6` n'est dans aucune branche | `CL10/Openings.lean` | `oh_shell_actions_card48`, `oh_shell_actions_bij`, `oh_inversion_free`, `shell_sign_dichotomy`, `shell_printed_book_not_equivariant` | table certifiée ; V556 |
| §8 + §4.5 : **le remède à deux pièces** — l'étoile de saut `Oh`-améliorée (coquille des axes au carré `1` poids `1`, coquille des diagonales de face au carré `2` poids `2`, ratio face:axe `2` = donnée déclarée ; moments quartiques normalisés `2`, `1`, `2/3` côté axes seuls contre `6` sur quatre directions non coplanaires ; degré 2 isotrope des deux côtés ; carrés de saut `1`/`2`/`3`, donc rayon causal `√2` **payé**) et la multiplicité quaternionique certifiée (`def J` : l'unité complexe *est* le pseudoscalar certifié `w`, ses quatre faits étant certifiés où l'élément vit — `w_sq` : `J² = −1`, `w_anti_gen` : antipermet avec les dix génératrices, `w_comm_biv`/`w_comm_U2` : commute avec les bivecteurs et avec l'horloge → aucune phase au saut ; `32² = 16²·4 = 1024`, même dimension réelle) | `CL10/Remedy.lean` | `faceShell_card12`, `faceShell_multiplicity_book`, `hopLenSq_values`, `axial_star_anisotropy`, `quartIso_improved`, `star_degree2_isotropic`, `w_face_ratio_is_two`, `weyl_half_multiplicity_sixteen`, `def J`, `dimR_real_h_eq`, `no_phase_on_words` | table 3 (les douze directions `faceShell`/`faceChir`, `Openings.lean`) ; `wMon`/`w_sq`/`w_pow4`/`w_anti_gen` (`Clifford.lean`), `w_comm_biv`/`w_comm_U2` (`Openings.lean`) ; `no_imaginary_word_trace` (`Limits.lean`) ; config `cell`, papier court §4.5/§8 ; `cl10/continuum.py` (groupe de lien interne `2048`, ordres `{1,2,4}`, `Oh` premier degré anisotrope `4`, `I_h` ordre `60` degré `6`) ; compagnon `LEAN/remedy_residuals.py` (GPU 0, 32 threads) |
| §4.5 — **la hiérarchie des moments de l'étoile de saut** : degré 2 isotrope (tenseur `10 δ_ij` en entiers effacés, `mom2 = 60·(e.e)` sur les `26` points de la grille test), degré 4 isotrope (`mom4 = 216·(e.e)²` — le poids déclaré `2` égalise le quartique), l'étoile des axes seuls reproduit l'ancre `(2, 1, 2/3, 34/25)` du compagnon, et l'anisotropie atterrit au **sextique** : valeurs bookées `864, 8208, 22032, 120960`, forme fermée `mom6 = 216·(15(e.e)(Σe⁴) − 11Σe⁶)` vérifiée sur toute la grille, ratios croisés `18/17` (axe/corps) et `171/136` (face/corps) ; dénominateurs effacés par coquille (`mult2/4/6`, ppcm `6/36/216`) — `12` énoncés tous `decide` noyau, aucune division `Rat` dans les égalités finales | `CL10/Star.lean` | `star_m2_isotropic`, `star_deg2_tensor`, `star_m4_isotropic`, `star_m4_axial`, `star_m6_values`, `star_sextic_identity`, `star_m6_ratios`, `star_m6_anisotropic`, `star_length`, `star_face_is_faceShell`, `star_jump_lengths`, `star_jump_counts` | V571 (l'étoile lit `Openings.faceShell` — rien n'est retapé) |
| §4.4 : platitude quadratique de `Γ` **par construction** des poids améliorés `(1,2,0)` — aucun terme linéaire (moments premiers pondérés nuls), forme quadratique isotrope (second moments égaux `1·2 + 2·8 = 18`, termes croisés nuls) : l'exposant `2` de la dispersion n'est pas une pente ajustée | `CL10/Remedy.lean` | `imp_linear_sum_vanishes`, `imp_quadratic_form_value` | V555 ; `remedy_residuals.py` |
| §8 : **l'ombre des six « ne fait pas »** — la *raison* de chaque limite est décidée : moments entiers du jeu de nœuds de la coquille des faces (`Σ t tᵀ = 8·I` au degré 2, quartique `96` le long de la grande diagonale contre `72` pour la loi isotrope calibrée sur l'axe, écart `24` → pas de limite continue) ; les douze directions portent une **structure certifiée unique** (amplitude de Wilson `2`, norme `2`, |charge| `1`) → le mode chiral léger n'est pas sélectionnable ; traces des `1024` mots du groupe monomial (`32` à l'identité seule, `0` ailleurs, aucune partie imaginaire) → pas d'invariant CP-odd à un mot ; livret des barreaux `3`/`10` apparié + parité B = la partition des barreaux ; coût de liaison `96/5 < 144/5` strictement positif → cinématique seule | `CL10/Limits.lean` | `faceShell_nodup`, `node_moment2_isotropic`, `node_moment4_axis`/`_face_diagonal`/`_body_diagonal`, `node_quartic_not_isotropic`, `node_structure_homogeneous`, `node_charge_magnitude_homogeneous`, `Φ_diag`, `subsets_card`, `trace_h_zero`, `trace_h_pair`, `basisTrace_zero_off_identity`, `no_imaginary_word_trace`, `massBook_pairing`, `rung_book_two_rungs`, `rung_decade_gap`, `bParity_involution`, `grading_matches_rungs`, `ladder_cost_positive` | table 3 (les douze directions `faceShell`/`faceChir`, `Openings.lean`) ; `cl10/cell.py` + config `cell` (`rung_A = 3`, `rung_B = 10`) ; `cl10/continuum.py` (petits groupes d'ordre `4`, compteurs de Molien, degré `4`) ; V269 (échelle de canaux `{0, 64, 96}`) ; compagnon `LEAN/limits_residuals.py` (GPU 0, 32 threads) |
| Théorème 11 (loi de phase de la décimation) : le déterminant du bloc « conservé + supprimé » du fibré à une particule se factorise par le complément de Schur du bloc conservé — la loi est énoncée **avec son hypothèse** (`A` inversible, et `det A ≠ 0` dans la forme quotient), donc l'additivité des angles est la multiplicativité des déterminants ; les quatre portes `V72` réalisent la loi sur flottants (leurs valeurs restent mesurées) | `CL10/Limits.lean` | `schur_phase_law`, `schur_quotient` | V72 ; Mathlib `Matrix.det_fromBlocks₁₁` |
| Passe de valeurs — livre des mots (§6.1) : le triplet `(n, 3^n, S_n)` de V539 est une **table** importée, croisée avec l'énumération indépendante de V126 ; le compte libre est `3^n` à chaque niveau relou, la colonne des survivants est celle de la table 4, et le déficit `mots n − S n` est décidé (`0` jusqu'à `n = 7`, puis `1, 211, 3723, 7965, 111444`) — le prédicat de survie (seuil de Cartan `1e-13` de V539 sur `complex128`) reste un fait certifié de la mesure, pas un théorème | `CL10/Words.lean` | `word_words_pow`, `S_book_matches_Slist`, `S_deficit_values` | V539 + V126 |
| Passe de valeurs — négatifs du §7 : `246` formes factorielles et leurs `0` succès (propriété de liste sur la grille certifiée), le livret d'orbites de V549 avec sa propre garde `5 ∣ S_10 − g_10` et `s_10 = (S_10 − g_10)/5` re-décidées (verdict d'archive `COMPTE-HORS-BARREAU`), `195625 = Nat.choose 626 2` paires lues sur `626` lectures avec `8` touches, l'ancre `μ` encadrée par `(298/100)^10 < S_10 < (299/100)^10`, les rapports `0.82`/`0.77` en inégalités rationnelles contre le facteur imprimé | `CL10/Words.lean` | `factorialGrid_neg`, `burnside_values`, `g10`, `orbit_count_derived`, `quotient_pairs_choose`, `quotient_hits_eight`, `mu_bracket_rat`, `factorialTarget`, `factorial_completion_rat` | V548/V549/V565 |
| Passe de valeurs — secteurs de `T·L` : exactement trois secteurs distincts, et le compte certifié des secteurs vaut `3` | `CL10/Loop.lean` | `sectorEigs`, `sector_count_three` | V565 |
| Passe de valeurs — positions de croisement (§6.2) : les quatre abscisses certifiées sont des décimales exactes **dans** `(0, π/2)` (bornes grossières de `π` seulement) et ne sont égales à aucun poids d'horloge fermé (`1`, `237`, `59049`), à la cible imprimée, au couplage `1/5` ni à l'angle fermé `π/4` — l'intervalle est noyau, le recensement d'égalités est compilé, la séparation d'avec `π/4` est une tactique ordinaire | `CL10/Loop.lean` | `crossingAbscissae`, `crossing_Ioo`, `crossings_in_interval`, `clockClassWeights`, `targetDecimal`, `quarterPi_ne_crossing`, `crossings_ne_closed_angles` | V202 |
| Passe de valeurs — facteur de boucle encadré, jamais calculé : `1/64 < 1/(16π) < 1/48`, la même réciproque entre les bornes de `π` à vingt chiffres que prouve l'arbre épinglé, les dix-sept chiffres imprimés à `1e-17` de l'exact, et marge `> 3/1000` sur les deux complétions factorielles — les chiffres restent le float64 de V126 | `CL10/Loop.lean` | `loop_factor_pi_bracket`, `loop_factor_pi_bracket_d20`, `loop_factor_rounded`, `loop_factor_vs_rats` | V126 |
| Passe de valeurs — tailles de module : `32` = cardinalité du module spineur = nombre de niveaux de l'objet unique (V43), `32 + 2·2 = 36` pour le module cellule (V196), et le rang certifié `32` / nullité `1` de l'intertwineur de la forme réelle (V117) reliés à la même cardinalité — les rangs restent des mesures `numpy.linalg.matrix_rank` ; le noyau décide la **forme** exacte | `CL10/Step.lean` | `module_dim_32`, `cell_levels_36`, `real_form_book_rank` | V43/V196/V117 |
| Passe de valeurs — les lectures imprimées du §5 : les arrondis de Casimir à `1e-13` près de `45` et `36` (et le plancher `1e-13` des valeurs propres de la tour), le module de lien tronqué `1 + 45 + 210 = 256 = 2^8`, les dimensions de noyau `(0, 6, 12)` et leur répartition de canal `3 × 2` ; le `0` de la grille `6^3` reste la mesure de V259 | `CL10/Precision.lean` | `casimir_rounding_brackets`, `link_module_256`, `kernel_dim_book`, `neutral_kernel_split` | V259/V270/V272 |
| Passe de valeurs — tore et amas (§5, théorème 8/9) : `2·12 = 24` paires adjacentes, `8·3/2 = 12` liaisons dont les `3` orbites sont les directions de coordonnées, fibrés `45·1024 = 46080` et `45·46080 = 2073600` avec la couche de mots `1024 = 2^10`, noyaux de canal `2 < 6` (le canal `ℓ = 1` seul ne peut pas lier) | `CL10/Openings.lean` | `torus_book_counts`, `cluster_fiber_arith`, `cluster_kernel_dims` | V372 |
| Passe de valeurs — recensements d'ordre (§4.3 et §8) : `census.length = 299`, `closed.length = 79`, et les compositions imprimées `[1,44,1,44,9,200]` / `[1,44,1,7,2,24]` sont **lues** sur la même famille gelée (la partition `[220,79]` est décidée en arithmétique `Nat`), le taux de clôture est comparé en rationnels (`24/200 < 537/4000 < 79/299`, fractions réduites) | `CL10/Orders.lean` | `orderCensus_lengths`, `censusComposition`, `closedComposition`, `orderCensus_partition`, `closure_rates_rat` | V556 |
| Passe de valeurs — livrets de la table 1 et de l'échafaudage adjoint : les `6` lignes de la table de charges relues, et le rang certifié `55` de la base adjointe (V403) confronté à sa forme exacte `Nat.choose 11 2 = 55` | `CL10/Matter.lean`, `CL10/Link.lean`, `CL10/Composite.lean` | `charge_book_count`, `adjoint_basis_rank_fiftyfive` | V196/V403 |
| §4.3 + figure 1(a) — **le miroir ± survit à toute la famille close** : sur les `79` ordres de `Data.closed`, les sept sommes de puissances `Tr(Q^k)` ont partie imaginaire nulle (coordonnées entières du réseau `√2`) ; la famille se partitionne en `6` livres de tailles `53/15/6/2/2/1`, le livre canonique `(2, 18, 2, 234, 8, 2916, 32)` n'est porté que par les `53` clôtures structurées (les `26` accidentées portent d'autres livres, aucune le canonique), la clôture d'ordre `4` unique porte `(8, 0, 8, 0, 8, 0, 8, 0)` ; la table `trace → multiplicités` des six livres est décidée en coordonnées entières (`traceOfCounts`, facteurs `2^(45k/2)`) | `CL10/Robust.lean` | `mirror_all79`, `six_books_partition`, `canon_row_bookCanon`, `structured_length`, `structured_all_closed`, `bookA_rows_are_structured`, `accidents_26`, `accidents_not_bookA`, `order4_book_is_Four`, `interpret_books` | V570 (`Data.closed`, `Data.census`) |
| §4.3 + A.2 — **les `53` écritures canoniques sont un seul opérateur** : les `7` transpositions de paires commutantes donnent des produits LITTÉRALEMENT égaux ; les `44` rotations entrelacent `P_k · Q(rot k) = Q · P_k` par les produits préfixes, et les témoins miroir `P_k · M_k = 2^k • 1` (`G² = −1`) décident l'inversibilité sur `Q(i)` — conjonction certifiée, spectre identique ; le renversement porte les mêmes sommes de puissances (mesuré : non, la transposée) ; les `53` ranges structurées portent TOUTES le livre canonique (converse de `bookA_rows_are_structured`, l'équivalence devient totale) ; les `26` accidentées sont séparées dès la première somme de puissances (`Tr Q = 2^25` canonique contre `0`, `−2^24` ou `−2^25`), table certifiée `closedPsumDelta` | `CL10/Select.lean` | `swap_spells_identical`, `intertwine_rotations`, `mirror_prefix_witness`, `reverse_same_psums`, `structured_carry_bookA`, `psum_separation_accidents` | V572 (`ORDRE-53-UN-OPERATEUR-CONJUGUE`) |
| §7.3 du manuscrit consolidé — **l'intrication reçoit une assise exacte sous des lectures déjà bookées** : la loi entropique générale sur le simplexe est prouvée une fois sans aucun nombre de la construction (Cauchy–Schwarz, son cas d’égalité, le critère de produit, l’entropie de la loi uniforme) ; les lectures des cinq artefacts officiels sont lues puis épinglées aux bornes exactes que la loi donne — `1/45` et `1/90` à `1/10^15`/`1/10^16`, `1/32` à `1/10^15` par les deux lectures indépendantes, le plafond `1/16` à `1/10^7`, le NPT à plus d’un centième sous la borne PPT, le cadran au-dessus de son seuil booké `1/10^6` ; les entiers qui portent le compte sont décidés — `45 = C(10,2)`, `90 = 2·45`, `32 = 2^5`, `16 = 2^4`, `24 = 4·6`, les trois rangées de fusion bookées, le census `1+45+54+210+945+770 = 2025 = 45²`, la croissance `1,1,6,23,141` et `141 = 3·47` ; les formes closes `ln 32 = 5 ln 2`, `ln 16 = 4 ln 2`, `2 ln 45 − ln 90 = ln(45/2)` et `ln 141 = ln 3 + ln 47` fermées sous les clous de Mathlib, les facteurs imprimés `9,0`, `2,25`, `7,61`, `3,11` encadrés à `1/100` ; `ln 47` n’a pas de clou, le `6,6` reste un arrondi | `CL10/Entangle.lean` | quatre lois (ordinaire) : `purity_bound_on_the_simplex`, `purity_bound_equality_is_uniform`, `purity_one_is_a_product_state`, `entropy_of_the_uniform_law` ; onze décisions (noyau) : `the_bond_mixture_sits_on_the_exact_bound`, `the_contact_purity_is_the_exact_bound`, `the_contact_purity_is_flat_on_the_sphere`, `no_product_state_is_decided`, `the_matter_floor_is_the_exact_bound`, `the_matter_ceiling_is_rank_sixteen`, `the_dial_amplitude_passes_the_booked_threshold`, `npt_is_decided_on_the_book`, `the_bond_dimensions_are_the_certified_integers`, `the_vertex_pair_and_triple_are_the_booked_fusion_counts`, `the_vertex_growth_on_the_books` ; quatre lignes de closes (ordinaire) : `ln_141_is_ln_3_plus_ln_47`, `ln_32_and_ln_16_are_powers_of_two`, `the_vertex_subtraction_is_ln_45_half`, `the_printed_factors_are_roundings` | V129, V448, V451, V100, V373 ; `export_data.py` |
| §8 + §9.5 du manuscrit consolidé — **le compte gravité booké devient arithmétique du noyau** : le stabilisateur du cadre causal `21 = 6 + 15`, coset `45 − 21 = 24` (V211) ; le census des mots-cinq `1090 + 20 = 1110` et `10 + 100 + 1000 = 1110` (V474) ; `0` instance au registre du porteur (V472) ; croisements de flux `3 + 5 = 8` (V483) ; le module de liaison à `3` sommants irréductibles (V208) ; le contact F8 `0.600004023285` au-dessus de la bande `10^-15` (V471) ; la clôture du moteur cubond jugée à `5.77 × 10^-15 < 10^-14` (V476) ; le déplacement `2.0924` manquant la cible observée `2.0766` de plus d'un centième (V478) | `CL10/Gravity.lean` (ledger) | `grav_stabiliser_partition`, `grav_mots_cinq_census`, `grav_porteur_registre_zero`, `grav_flux_crossings`, `grav_bond_module_summands`, `grav_contact_hors_bande`, `grav_cloture_jugee`, `grav_deplacement_hors_cible` | V471–V483 |
| §4.3 — le recensement V556 **en tant que famille certifiée** : clôture sans unité `Q^8 = 2^180 • 1` sur les `79` ordres fermés, coupure d'ordre `78` / `1` (la ligne d'indice `56` de `closed`, seule à `Q^4 = +2^90 • 1`, donc `S^4 = I`), et aucun des `220` détruits ne ferme | `CL10/Step.lean` | `closure_order_eight_closed79`, `closure_order_eight_count`, `closure_order_four_count`, `closure_destroyed_count`, `closure_destroyed_not_closed` (prédicats `closes8`, `orderEight`, puissances partagées `powers8`) | V556 (`Data.closed`, `Data.census`) |
| §7 — le rang réservé `55` est le rang de la **forme** : les `55` paires `i < j` des onze directions sont `ℚ`-indépendantes dans le `ℚ`-module libre des `121` paires ordonnées | `CL10/Link.lean` | `adjoint_bivectors_independent` (+ `dirsEleven`, `bivectorPairs` ; `adjoint_basis_rank_fiftyfive` étendue) | V403 `adjoint_table.basis_rank` |
| §6.2 — la table du noyau **est** le recensement `(index, count)` exact de V555, rangée par rangée | `CL10/Loop.lean` | `kTable_matches_indexCensus` (livre `Data.indexCensus`) | V555 `e5.table_k_count` |
| §6.1 — le déficit `3723` à `n = 10` a une **forme** certifiée : cinq classes du recensement portent `1 + 90 + 3150 + 262 + 220` mots, soit `59049 − 55326` | `CL10/Words.lean` | `deficit_shape_is_five_classes` (+ `zeroClassWitness`) | V539 + V555 (`V202` pour `nonzero = 58`) |
| §6.2 — l'encadrement à vingt décimales du facteur de boucle est strictement **dans** l'encadrement grossier | `CL10/Loop.lean` | `loop_factor_bracket_nested` | V126 (les dix-sept chiffres) + `Real.pi_gt_d20`/`Real.pi_lt_d20` |
| Maillons faibles — le facteur de boucle `1/(16π)` est **irrationnel** (`irrational_pi`) : aucun rationnel booké ne l'égale, l'encadrement est la forme honnête de l'énoncé | `CL10/Loop.lean` | `loop_factor_irrational`, `loop_factor_ne_rat`, `loop_factor_ne_booked` | Mathlib épinglé : `irrational_pi` |
| Maillons faibles — le prédicat de survie de V539 énoncé **sur les entiers** : projection de Cartan nulle, ou de taille au moins `1` ; aucun mot entre `0` et `1`, le seuil `1e-13` ne se règle pas | `CL10/Words.lean` | `cartanProjsW`, `survivesW`, `projSizeW`, `survivor_discrete` (+ `nat_le_sum_of_mem`) | V539 (seuil `1e-13` sur `complex128`) |
| Maillons faibles — les `1024` monômes de Clifford des dix générateurs sont deux à deux orthogonaux pour le produit de Hilbert–Schmidt (`32` sur la diagonale, `0` ailleurs) : le socle exact des lectures « nullité `1` », « `32` niveaux » | `CL10/Clifford.lean` | `monoStep`, `monos`, `monos_shape`, `monoPair`, `monomial_system_orthogonal` | V117 `T1.intertwiner_rank/nullity`, V43 `one_object.n_levels` (lus par `numpy.linalg.matrix_rank`) |
| Maillons faibles — la branche factorisée de la porte V72 : son commutateur nul **est** la loi d'identité `M * 1 = 1 * M`, car sa seconde porte est l'identité ; la branche non factorisée reste mesurée | `CL10/Limits.lean` | `gate_commutator_factorized` | V72 `factorized (R = I)` (aucune entrée de bloc exportée) |
| Maillons faibles — lettres de secteur exactes à l'horloge certifiée : les quinze traces `tr(C_k L_a)` sont `0`, la dégénérescence consignée par V539 à `π/4` ; le recensement booké vient de la branche épinglée `CL10_ANGLE = 0,2` | `CL10/Words.lean` | `letterEntry`, `cartanEntry`, `letterCartanTrace`, `letter_cartan_traces_zero` (livres `Data.letterRows`, `Data.letterDen`, `Data.sectorMult`) | `LEAN/sector_letters.py` (`SECTOR-LETTERS-EXACT`, 18 gardes) |
| Horloge certifiée fermée — le recensement des survivants à `π/4` est **décidé**, plus échantillonné : les trois lettres et les cinq plans de Cartan sont **monomiaux** (une entrée non nulle par ligne et par colonne, certifiés sur les lignes bookées), la marche monomiale concorde avec `qMul` dense sur les `39` mots de longueurs `1…3` (pont de correction), et le test entier annihile **tout** mot jusqu'à `n = 10` — `88 572` mots au total, `59 049` au niveau `10`, `6561` au niveau `8`, zéro survivant — contre le `6560` sur `6561` booké à `0,2` ; l'échelle `n = 12` (`797 160` mots) a été menée à son terme (`3 h 42 min` en fichier unique) et consignée, la fenêtre énoncée est `1…10` | `CL10/Words.lean` | `giMono`, `giMonoOfRow`, `giMonoMul`, `letterMonoBook`, `letterTabBook`, `wordMono`, `wordTab`, `wordCartanTraces`, `survivesMonoWord`, `letters_monomial`, `mono_matches_dense`, `word_bridge_dense`, `quarter_clock_survivors_empty`, `quarter_clock_census_is_zero` | `LEAN/sector_letters.py` (`censusExact`, `census_mod`) ; V539 (branche bookée) |
| Horloge certifiée fermée — l'achèvement factoriel contre la cible de boucle : ni `3^10/10!` ni `S_10/10!` (`S_10 = 55 326` booké) n'égale `1/(16π)`, la cible est irrationnelle | `CL10/Loop.lean` | `factorial_completion_ne_loop_factor` (sur `loop_factor_irrational`) | V534/V548 (rapports bookés) |
| Ce que le jeu ne donne pas — **l'unité** : le front d'un étage de durée `t` vaut `2√2/t` cellules (largeur `2` de l'axiome 1, rayon `√2` de `hopLenSq_values`), la causalité est le critère rationnel `8 ≤ t²` décidé à chaque candidate, `t = 1` et `t = 2` sont superluminaires, `t = 2√2` sature la borne, `√8` est irrationnel et aucune durée rationnelle ne la sature, l'amplification au dixième barreau du déficit réservé est encadrée en rationnels | `CL10/Anchor.lean` | `frontSpeed_eq`, `speed_sq`, `two_sqrt_two`, `causal_iff_sq`, `causal_integers`, `anchor_one_superluminal`, `anchor_two_superluminal`, `anchor_min_saturates`, `anchor_entropic_causal`, `log_45_ge_two`, `no_rational_anchor_saturates`, `rung_ten_amplification` | Axiome 1 ; `hopLenSq_values` ; V202 (déficit `0,9644`) ; Mathlib `irrational_sqrt_two` |
| Les **lois** du papier consolidé sont décidées comme arithmétique sur les lectures bookées : loi des barreaux `2·10 − 3 = 17`, identité du balancier `m_ν = m_B²/M_A` (échelle lue via `m_D²/M_N`), pont GeV↔eV et sa non-confusion avec `0,0501`, loi de relique `Ω h² = C_FI·λ_B²` encadrée, branche thermique exclue (sur-densité) et porteuse invisible (`10²⁰` en `σ_SI`), scan des quinze candidats de liaison vide dans la bande observée, parité impaire du grade de Majorana et spans `45,126,208,291,352,407` sans contenu impair | `CL10/Law.lean` | `rung_law`, `seesaw_value_law`, `omega_law`, `relic_band_empty`, `majorana_grade_odd`, `link_span_carries_no_odd_grade`, `higgs10_norm_mismatch` | V197, V54, V193, V147, V136, V195 (relus par `export_data.py`) |
| Les **racines** bookées, décidées comme arithmétique sur les entiers bookés : `2.I` est le double recouvrement du groupe icosaédrique (`120 = 2 × 60`), l'ordre du groupe de Weyl `E8` en forme fermée `2^14·3^5·5^2·7`, Euler de la cellule dodécaédrique fermée (`12 + 20 = 30 + 2`), le recensement des ordres d'éléments épuise le groupe de clôture du pentagone, et les recensements indépendants tombent d'accord (`120`, `60`) | `CL10/Root.lean` | `twoI_double_cover_of_icosa`, `weylE8_order_closed_form`, `dodeca_closed_cell_euler`, `pentagon_census_partitions_group`, `engine_order_censuses_agree`, `icosa_group_censuses_agree` | V336, V345, V356, V439, V339, V244 (relus par `export_data.py`) |
| La **théorie des invariants** du recensement V244, décidée en arithmétique entière exacte sur les groupes rebâtis par l'exportateur et épinglée ligne à ligne aux lectures bookées de `V244_icosahedral_node_census` : cardinaux `60`/`48`/`2`, multiset d'ordres de chaque groupe, clôture, les trois rangées Molien (centre icosaédrique `[0,1,0,1,0,2]`, contrôle `O_h` `[0,1,0,2,0,3]`, stabilisateur d'axe `[1,4,4,9,9,16]`), le quadratique unique aux deux centres et le compte de l'axe, les premiers degrés anisotropes `6`/`4`/`1`, le drapeau d'isotropie forcée et l'accord avec la loi `SO(3)` jusqu'au degré quatre | `CL10/Molien.lean` | `icosahedral_group_card`, `icosahedral_order_multiset`, `icosahedral_closed`, `octahedral_group_card`, `octahedral_order_multiset`, `octahedral_closed`, `pi_rotation_group_card`, `molien_row_icosahedral`, `molien_row_octahedral`, `molien_row_axis_stabilizer`, `quadratic_unique_at_icosahedral_center`, `quadratic_unique_at_octahedral_control`, `quadratic_count_at_axis_stabilizer`, `first_anisotropic_icosahedral`, `first_anisotropic_octahedral`, `first_anisotropic_axis_stabilizer`, `isotropy_forced_flags`, `agrees_with_so3_through_degree_four`, `pi_rotation_is_a_pi_rotation` | V244 (relu par `export_data.py`) |
| Le **balayage d'atterrissage du facteur de boucle** (V569, gardes gelées à l'inscription, statut `DERIVE-BOUCLE-TOMBE`) est reposé sur les livres et décidé comme arithmétique : Parseval exacte sur la table `kTable` (égale à la lecture mesurée du compagnon à `1e-15` — assertée par l'exportateur avant émission), les atterrissages d'horloge `59049`, `237`, `1`, l'écho de fraction continue `18634/936647` — la seule entrée dans `1e-9` relatif de la cible, le nombre imprimé du compagnon reproduit, pas ré-inventé —, les livres `wordBook`, `letterRows` et la garde stricte P4 : aucun atterrissage exact des données certifiées n'égale la cible (le noyau prouve qu'aucune fraction rationnelle ne l'égale) | `CL10/Scan.lean` | `parsevalGridExact`, `clockEta0Exact`, `clockPi4Exact`, `clockPi2Exact`, `closestRationalGuard`, `wordGuardP3`, `noExactLandingEqualsTarget`, `survivalRatesGuardP5`, `burnsideGuardP4`, `guardP5TableComplete`, `scanVerdictLanding`, `completionsNeTarget` | V569 (artefact officiel seul), `loop_weight_residuals.json`, V539, V126, V549, `sector_letters.json`, `kTable` relu du source Lean |
| **Passe des rangs exacts** : l'intertwineur de Majorana du test de forme réelle V117 est un monomial booké d'unités — il conjugue chacun des dix générateurs certifiés à son conjugué coefficient (la loi anti-linéaire lue en flottant), carré `+1` (type réel), inversible par son inverse booké (la lecture `intertwiner_rank = 32`, nullité `1`) ; les vingt-cinq lignes Burnside de V418 sont exactement sur le décalage `ζ^(b j)` de `i = j + a mod 5` en coordonnées entières de `(1, ζ, ζ², ζ³)`, la lecture `burnside_rank = 25` reliée aux cinq blocs de Vandermonde non dégénérés (normes assertées par l'exportateur) | `CL10/Ranks.lean` | `intertwiner_is_monomial_book`, `intertwiner_conjuncts_the_ten`, `intertwiner_square_is_one_book`, `intertwiner_rank_matches_the_book`, `burnside_rank_matches_the_book` | V117/V418 (relus par `export_data.py`) |
| **Passe des compagnons dans le noyau** : le 2-groupe interne de la racine rebâti comme la clôture des vingt générateurs signés — `2048 = 2^11`, image des ordres d'éléments `[1, 2, 4]`, donc ni `3` ni `5`, donc `O_h` (`48`) ni `I` (`60`) ne s'y logent par Lagrange ; le census des mots CP sur les dix générateurs certifiés — `11110` mots de longueurs 1-4, `0` trace imaginaire, `290` traces non nulles, l'assise des `1024` mots de base de `Limits.lean` ; les petits groupes des douze nœuds de la coquille de face — ordre `4` à chaque nœud, même rangée de Molien `[1, 3, 3, 6, 6, 10, 10, 15]` sur les douze, trois invariants quadratiques et premier degré anisotrope `1` | `CL10/Companions.lean` | `root_group_rebuild_card_is_the_book`, `root_group_element_orders_match_the_book`, `root_group_no_order_three_no_order_five`, `lagrange_excludes_oh_from_root_group`, `lagrange_excludes_ih_from_root_group`, `root_group_is_two_to_eleven`, `cp_word_census_imaginary_zero`, `cp_word_census_nonzero_trace_is_the_book`, `cp_word_census_tested_is_the_book`, `little_group_orders_all_four`, `little_group_rows_all_match_the_book`, `node_quadratic_count_is_three_not_one`, `node_first_aniso_degree_is_the_book` | `LEAN/remedy_residuals.py` (`remedy_residuals.json`) et `LEAN/limits_residuals.py` (`limits_residuals.json`), relus par `export_data.py` ; aucune expérience relancée |

## Ce qui n'est PAS formalisé (frontière assumée)

- Les identités certifiées en précision machine (défauts `1e-16`–`1e-14`
  du papier : tours `32 ⊕ 288 ⊕ 1120`, noyaux singulets, croisements)
  restent des mesures ; seuls leurs énoncés exacts rationnels sont ici Les multiplicités `32, 288, 1120` ont désormais un pied exact
  (le polynôme spectral de `T·L` s'annule en entiers et les projecteurs de Lagrange
  sont entiers, `LEAN/sector_letters.py`), livrées comme `Data.sectorMult` ; la lecture
  `numpy` du rang reste une mesure.
- La clôture de Gauss **sur le module** est désormais décidée
  (`Link.lean`, `charge_bracket_realizes_f`, évaluateur compilé — l'unité étant
  celle que portent les plans `i·(h_a h_b)`) ; reste hors formalisation la
  version chaîne `C_x = T_x + L − R` de V79 (produit de Kronecker, défaut
  flottant `0`).
- L'ordre canonique des 45 facteurs est une donnée du modèle
  (`pairs45`, `Data.lean`) ; le recensement de V556 (299 ordres) est un
  fait d'archive. Son énoncé exact — le produit ordonné vaut `±w` pour
  TOUTE permutation (`prod_perm_w_or_negw`, 45! ordres) et le signe est
  la parité des inversions anti-commuantes sur le recensement
  (`census_sign_parity`) — est, lui, un théorème Lean (`Orders.lean`).

- Le **remède** est certifié depuis `Remedy.lean` : les douze moments de nœuds de la table 3 *sont* la coquille des diagonales de face de l'étoile de saut, une seule liste certifiée (`faceShell`, comptée `4×3` par `faceShell_card12`) qui porte le livret chiral (`faceChir`, `faceShell_multiplicity_book`) ; les trois coquilles sautent aux carrés `1`, `2`, `3` (`hopLenSq_values`), donc le rayon causal `√2` est **payé** comme donnée déclarée, pas démontré optimal ; le ratio de poids face:axe `2` annule la composante quartique anisotrope (`w_face_ratio_is_two`, `quartIso_improved` — `6` sur quatre directions non coplanaires, contre `2`, `1`, `2/3` côté axes seuls, `axial_star_anisotropy`) et le degré 2 reste isotrope des deux côtés (`star_degree2_isotropic`) ; la multiplicité quaternionique `J = w` est antipermutante avec les génératrices et inerte vis-à-vis des bivecteurs et de l'horloge (certifiés où l'élément vit : `w_sq`, `w_anti_gen`, `w_comm_biv`, `w_comm_U2`) sur une couche de même dimension réelle `1024` (`dimR_real_h_eq`) — donc aucune phase CP au saut, et pas davantage sur les mots (`no_phase_on_words`, `16 = 2⁴` pour la multiplicité de demi-Weyl, `weyl_half_multiplicity_sixteen`). Le remède ne re-dérive ni le livre d'anomalies (`Matter.lean`), ni l'algèbre de lien (`Link.lean`), ni les mots ni la table de poids de boucle (`Words.lean`, `Loop.lean`).
- L'ombre des limites de la section 8 est **certifiée** depuis `Limits.lean` : l'anisotropie quartique du jeu de nœuds (`96 ≠ 72`, écart `24`), l'indiscernabilité structurelle des douze nœuds, la nullité des traces hors identité et l'absence de partie imaginaire sur les `1024` mots, la dégénérescence forcée par le livret des barreaux et l'identité « parité B = partition des barreaux ». Restent des inputs assumés : les **valeurs** de nature (masses en GeV, résiduel O6 d'une hiérarchie à trois niveaux avec seulement deux barreaux certifiés), le **principe de sélection** de l'ordre — que les `53` clôtures structurées soient une seule écriture de l'opérateur est décidé (`Select.lean`, V572) ; ce qui reste déclaré est le choix de la famille elle-même —, le **facteur de boucle**, et l'unité du réseau : la convention reste déclarée, mais ses lectures sont **décidées** depuis `Anchor.lean` — le front d'un étage de durée `t` vaut `2√2/t` cellules (largeur `2` de l'axiome 1, rayon `√2` de `hopLenSq_values`), la causalité est le critère rationnel `8 ≤ t²`, les lectures `t = 1` et `t = 2` sont superluminaires, `t = 2√2` sature la borne, et `√8` est irrationnel.

**Frontière de vérification.** Les preuves `decide` sont vérifiées par le
**noyau Lean. Les preuves `native_decide` (174 sites de preuve
dans les corps des `theorem`/`lemma`, portés par 171 des 619 déclarations,
dont un dans `Remedy.lean`) évaluent la
décidabilité par code compilé et ne passent pas par le noyau : le
statut « vérifié noyau » de ces identités est celui d'un test compilé,
consigné ici, pas caché.

**Sondage du site compilé ajouté par la passe de valeurs**
(`crossings_ne_closed_angles`, `Loop.lean`) : `decide` seul ne réduit pas —
sonde de 3,7 s bloquée sur `Rat.mul … (10 ^ 16).inv`, c'est-à-dire
`Rat.inv`/`Rat.normalize`, le même plafond que sur les 40 sites du sondage
ci-dessous ; `native_decide` ferme le recensement d'égalités en moins d'une
seconde, très sous le budget de 10 min. Le site reste compilé, et le sondage
est consigné ici. Aucun autre énoncé de la passe de valeurs ne demande
`native_decide` : les livres sont fermés par `decide`, les encadrements de
`1/(16π)` par `positivity` + `linarith` sur les bornes de `π`, les ratios de
clôture par `norm_num`.

**Passe du recensement de clôture (`Step.lean`).** Cinq énoncés et trois
définitions de plus : `powers8` (les trois puissances partagées d'un ordre — `48`
multiplications denses `32 × 32` par ligne du recensement, contre `≈ 52` pour la chaîne
naïve `qEighth (qProd o)`, qui recalcule son argument deux fois), `closes8` (clôture
exacte sans unité Gaussienne, `Q^8 = 2^180 • 1`) et `orderEight` (la conjonction du
théorème `closure_order_eight`, donc l'ordre exact `8` du pas `2^(-45/2) Q`). Les énoncés
parlent sur les livres archivés eux-mêmes : `closure_order_eight_closed79` décide la
clôture sur **les `79`** ordres fermés de `Data.closed`, `closure_order_eight_count`
décide `78` et `closure_order_four_count` décide `1` — la ligne d'indice `56` de
`closed`, second des `24` mélangeurs amortis qui ferment, la seule à `Q^4 = +2^90 • 1`,
donc `S^4 = I` : ordre `4` (les `59` autres sont à `Q^4 = -(2^90) • 1`, soit `S^4 = -I`,
et `Q^2` n'est jamais le scalaire `2^45 • 1`) —, `closure_destroyed_count` décide `220`
par `decide` sur les deux livres (le compte est exactement census-moins-closed, les
livres sont disjoints) et `closure_destroyed_not_closed` décide qu'aucun des `220`
détruits ne ferme (`Q^8 ≠ 2^180 • 1`), l'exact pendant du critère flottant du papier
(déviation `≥ 0.75`). Les sondeures qui ont fixé ces énoncés sont interprétées
(`cd LEAN && lake env lean /tmp/probe_*.lean`) : les `79` lignes en puissances partagées
en `2 min 52 s`, les `284` lignes du côté détruit (les `64` premières puis les `220`) en
`11 min 13 s` — le seuil de coût porte sur le build compilé, pas sur ces sondeures. Les
quatre sites de clôture sont `native_decide`, le compte `220` est `decide` noyau : la
frontière ci-dessus s'applique à quatre sites de plus (`114 → 118`).

**Passe forme du rang, recensement `(index, count)` et emboîtement de l'encadrement.**
`Link.lean` : `dirsEleven` (les onze directions de la charpente, une seule liste) et
`bivectorPairs` (les `55` paires `i < j` de leur produit, longueur et
`Nodup` fermés par `decide` — le test est la comparaison `Fin` rendue en `Bool`, car ce
`List.filter` prend `α → Bool`, et les onze directions sont partagées par un `def` :
inlinées, la réduction noyau dépasse la profondeur de récursion et `decide` s'arrête ;
c'est ce qui garde au théorème `adjoint_basis_rank_fiftyfive` son nom — cité par
`LEAN/README.md` et l'annexe A.3 — et sa route `decide`) et `adjoint_bivectors_independent` — les `55` générateurs `Λ²` sont
`ℚ`-indépendants dans le `ℚ`-module libre des `121` paires ordonnées
(`Finsupp.linearIndependent_single_one` transporté le long de `Subtype.val`), donc le
rang réservé est celui de la *forme* et non d'une tolérance de flottant ; la preuve est
un terme, ni `decide` ni `native_decide`. `Loop.lean` : `kTable_matches_indexCensus`
ferme par `decide` que la table du noyau est rangée par rangée le recensement exact
`V555 e5.table_k_count` (livré en `Data.indexCensus` par `export_data.py`, qui asserte
`63` lignes et la somme `59049` ; l'artefact écrit son dictionnaire en ordre
d'énumération, le littéral `kTable` en ordre trié-par-`str` des clés — l'égalité décidée
est ce qui certifie que les deux ordres disent une seule table), et
`loop_factor_bracket_nested` ferme par `norm_num` que l'encadrement à vingt décimales
est strictement *dans* l'encadrement grossier (deux inégalités rationnelles, aucun
`Real.pi`). `Words.lean` : `zeroClassWitness` et `deficit_shape_is_five_classes`
(`decide`) donnent la **forme** du déficit `3723` à `n = 10` — cinq classes de phase du
recensement certifié portent `1 + 90 + 3150 + 262 + 220` mots — et le commentaire dit
pourquoi ce n'est pas le prédicat de survie : l'identité des classes qui s'annulent
n'est certifiée nulle part (`V202 phase_classes` livre `classes = 63` et `nonzero = 58`,
jamais les indices) et `18` sous-ensembles de cinq classes de la table certifiée somment
à `3723`.

**Ce qui reste mesuré, et pourquoi (commentaires, aucune preuve nouvelle).** Le compte
« croise exactement `4` fois » (`V202 crossings.n_roots_0_pi2 = 4`) est le verdict d'un
racine-sonde flottant du poids *tracé*, dont les coefficients de classes sont les
regroupements flottants de `V202 phase_classes` (`grouped_vs_census_error = 8.570e-16`) ;
le seul objet exact de cette couche est le recensement `(index, count)` de `V555`, et la
fonctionnelle « comptes comme coefficients » construite sur lui — `classSum`, dont le
noyau parle par ailleurs — est un **autre objet** : une grille de `1e-3` en `(0, π/2)` y
trouve six fenêtres au-dessus de `1/(16π)`, pas quatre. Le noyau possède donc les quatre
*abscisses* (leur intervalle, leur distance à tout angle certifié) et ne redit jamais le
`4` comme compte de racines. Les rangs `25` / `50` / `32` / `1` / `32` (`V418 t0_v`,
`V78`, `V117 T1`, `V43 one_object`) n'ont pas de théorème de rang sur `ℚ` : ces artefacts
stockent la lecture `numpy.linalg.matrix_rank` et ses déviations flottantes, jamais les
matrices dont le rang a été pris — contrairement à la forme adjointe ci-dessus, qui est
reconstruisible. La réalisation de la loi de décimation sur les quatre portes reste
mesurée : `v72_block_rg.json` n'exporte, sous ses deux clés de porte
`factorized (R = I)` et `non-factorized ([G,R] != 0)`, que des lignes flottantes
(`p`, `L`, `alpha_dir` de l'ordre de `1e-17`, `ratio_to_level1`, `level1_identity_dev`,
`target_16pi_pow_p`) **sans aucune entrée de bloc** — sans bloc exporté, rien à brancher
dans `schur_phase_law`.

**Audit `native_decide` → `decide` (sondage complet, chaque sonde < 60 s,
bien sous le budget 10 min/site).** `decide` seul ne réduit en AUCUN des
40 sites de preuve : la réduction coince sur `Rat.inv`/`Rat.normalize`
et les projections `Rat.num` côté arithmétique (Composite, Matter,
Words), et sur le `DecidableEq` des fonctions `Fin 32 → Fin 32` et des
plis `List` côté couche monomiale (Clifford, Link, Loop, Step, Orders) ;
`unfold` + `decide` sur les sommes d'anomalie ne change rien (0/6).
`norm_num` (noyau-sûr) ferme 4 des 17 sites arithmétiques (3 Composite,
1 Words), 0/8 dans Matter. Conclusion assumée : `native_decide` reste
le contrôleur de la couche monomiale ; la frontière ci-dessus s'applique.

**Résondage des cinq fin-de-budget au budget maison entier — 10 min par
site (suite 27, 08/12/2026, bookée avant exécution).** Un seul ferme :
`cartan_commute`, 180 s, recette R1 (`simp only` sur la closure des `def`
du but puis `decide`), converti — le théorème porte les deux lignes d'option
maison (`maxHeartbeats 200000000`, `maxRecDepth 2000000`) au-dessus du
commentaire, précédent `Words.lean:541`. Les quatre autres restent sur
`native_decide` : `w_split_sixteen` casse au plafond de pas de `simp`
(recette invalide), et `mirror_prefix_witness`, `word_bridge_dense`,
`quarter_clock_survivors_empty` ne rendent pas dans 600 s. La conclusion se
resserre donc à ces quatre-là — et aux sites sans recette fermée. Les comptes
publiés suivent le mesuré : recensement `619 365 171 83 0`, sonde `174 171`,
greps publiés `599`/`20`/`0`, `#print axioms` du converti « depends on axioms:
[propext, Quot.sound] ».

**Renforcement noyau (`Precision.lean`).** Ce module déplace une partie de
la frontière vers le noyau : l'hypercharge est relevée en entier `y6 = 6·Y`, si
bien que les cinq coefficients d'anomalie non triviaux et `Tr Y²` (donc `5/3`)
deviennent des sommes entières closes par `decide` (ni `Rat.inv`, ni bloc
compilé) ; la loi de signe du théorème d'ordre est décidée directement sur les
*codes* des facteurs — deux facteurs anti-commutent ssi leurs paires de
générateurs partagent l'un des dix générateurs (`decide`, et elle reproduit
`720` paires anti-commuantes ordonnées sur `990` et les `7` transpositions
adjacentes commutantes du recensement V556) ; la classification de
Frobenius–Schur des onze signatures (`fs_*`, Table 2 : réelle si
`p − q ≡ 0, 2 mod 8`, quaternionique si `4, 6` ; six et cinq signatures) est
prouvée par `decide` — seul énoncé exact du papier sans pendant Lean avant cela ;
la tour `32 ⊕ 288 ⊕ 1120` reçoit un pied exact-entier (les multiplités partitent
`32·45 = 1440`, les Casimirs de secteur sont des entiers distincts). Le module est
`decide` / `norm_num` / `native_decide` sur entiers certifiés, `lake build` vert,
zéro `sorry`.

**Réponses des cinq ouvertures (`Openings.lean`).** Le module ne donne plus
seulement un pied aux cinq ouvertures, il énonce ce qui en est dérivé. Masse :
`singlet_is_unique_bare` (et `_int`, `decide` sur la table entière relevée
`y6 = 6Y`) décide qu'un seul des six champs de la table a `Y = 0` *et* des
représentations non abéliennes triviales — une masse bare invariante de jauge ne
peut vivre que sur le singulet `(0,0,0,1)` ; l'opérateur effectif est le
`16 × 10 × 16̄ → 1` `0`-paramètre, hors-diagonal (Dirac), couplant le singulet
inerte. CP : le comptage des phases est décidé — `cpPhaseCount nL nN =
max (nL-1) 0 * max (nN-1) 0` (fidèle à `cl10.four_limits._irreducible_phases`),
`cp_phase_count_two_flavor : = 1`, `cp_phase_count_three : = 2` ; la valeur
(l'angle CKM) reste nommée. Ordre : ce que le critère « 7 paires adjacentes
commutantes » *est* — `firstGen`, `blockBoundaryPositions`, `blockBoundaries` et
les trois décisions `block_boundary_positions_val : = 8`,
`block_boundary_anticommits_one : = 1` (la jonction `{7,9} | {8,9}` est la seule
frontière qui anti-commute), `block_boundaries_val : = 7`, reliées au compte de
`canonical_sign_structure` par `canonical_cadj_is_block_floor`. Sur les neuf
enonces ajoutes, un seul site `native_decide` (la version `Rat` de
`singlet_is_unique_bare`, le noyau passant par la version entiere `_int`) ; les
huit theoremes restants sont `decide`.

**Décisions ajoutées (ordre, doublement, masse, CP).** Le compte d'adjacence
commutante est encadré des deux côtés : une adjacency ne peut commuter qu'au
saut du premier générateur du code de facteur (`commute_only_at_block_change`,
et `cadj_le_blockTransitions_census` sur les 299 ordres archivés) ; sa planche
est atteinte (`cadj_witness_zero : = 0`, chemin hamiltonien du graphe
d'intersection des générateurs, certifié permutation par
`cadj_witness_is_permutation`) ; et sur la classe des `9! = 362880` dispositions
contiguës par blocs (les neuf blocs dans l'ordre voulu, intérieurs lex), le
plafond est `8` (14833 dispositions) tandis que la valeur canonique `7` en est
le *mode* (148328 dispositions ; `block_layout_ceiling_val`,
`block_layout_ceiling_attainments`, `block_layout_modal`). Le compte encadre
l'ordre canonique sans jamais le sélectionner. Multiplicité : les douze directions de la coquille des faces de Table 3 forment une seule orbite octaédrique (`shell_one_orbit`, fermée par
`shell_closed_under_oh`), le groupe est d'ordre 48 avec stabilisateur
`48/12 = 4` (`oh_order_48`, `shell_orbit_is_12`, `shell_stabilizer_is_4`) —
les deux axes tangents plats de Table 3 — et l'amplitude Wilson
`sum_j(1-cos q_j)` vaut `2` sur toute la coquille et `0` en `Gamma` seul
(`wilson_amp_is_two`, `wilson_amp_zero_only_at_gamma`) : le gapage identique des
douze est combinatoire, pas numérique. Masse : `313/295` n'est la puissance
d'aucun entier `<= 45` (`ratio_not_an_integer_power`). CP : le cas de rang `1`
est décidé (`cp_phase_count_rank1 : = 0`). Sur ces vingt enonces, trois sont
`decide` noyau (`wilson_amp_is_two`, `wilson_amp_zero_only_at_gamma`,
`cp_phase_count_rank1`), les autres sont fermes par le recenseur compile
`native_decide` — meme regle d'audit que le reste du module.

**Compagnons GPU (artefacts persistés).** `census_order.py` →
`order_census.json` : fermeture ordre-8 isolée (`err8` non canonique min
`3.3e-15`), insensibilité du demi-angle, `cadj_canonical = 7`,
`cadj_random_min = 16`, `cadj_attain_canonical = 1`. `bz_residuals.py` →
`bz_residuals.json` : mode léger = `Gamma` (gap `9.0e-17`, dispersion `delta^2/4`,
exposant mesuré `2.00`, little group octaédrique d'ordre `48`, grille gapless
`Gamma` + `39` points à une composante nulle et deux de module égal) ; Wilson :
`W(0) = I` à `1.1e-15`, les `12` noeuds de la Table 3 gapés *identiquement* (écart
`2e-15`), grille réduite à `Gamma` ; CP : `max |Im Tr| = 0` sur `45^2` et `45^3`,
porteur = flux de Peierls épinglé à `4.0e-4` / `1.0e-4` rad ; masse : `6510`
candidats de phases, meilleur écart `3.9e-3` → `313/295` non reproduit ; ordre :
`7` n'est PAS un plancher (une transposition adjacente donne `6`, la descente
atteint `0`), moyenne aléatoire `28.0`, écart-type `3.2`, min `15` → le `7`
canonique est un *outlier* à `6.6 σ`. `loop_weight_residuals.py` →
`loop_weight_residuals.json` : table des `63` classes et multiplicités du `16` relues
dans `LEAN/` (aucun nombre V-numéro saisi à la main) ; moyenne plate du poids certifié sur
`32768` angles = `-3.9e-17`, pic `1.000`, rms `0.142041` (= `7.14 × 1/(16π)`), période `π` à
`3.8e-14`, couplage `F(η)=F(π-η)` à `5.2e-14` ; secteur `π` : cible `1/(16π)`, `16·cible = 1/π`,
obstruction rationnelle `>= 1e-7` sur dénominateurs `<= 1e6` ; grille nodale `512` points à `π/4`
(heure fermée `g = π/4`) : gapless `40` = `Gamma` (`9.0e-17`) + `39`, histogramme `12/12/12/3`,
coquille `M` = `12` moments de la Table 3, chiralité du cône tangent assignable sur `37` noeuds
(somme `-3`, `-2` sur la coquille `M` — convention distincte du livre `-6`). Ce que le noyau ne
dérive pas reste input :
valeurs de masse, jeu de noeuds survivant, valeur CKM, unicité de l'ordre.
`remedy_residuals.py` → `remedy_residuals.json` : l'étoile de saut mesurée en
rationnels exacts (`2`, `1`, `2/3` côté axes seuls contre `6` sur quatre
directions non coplanaires, `hopLenSq_spectrum = [1, 2, 3]`, `18` directions
pondérées sur `26`, coquille des faces relue depuis `def faceShell` et égale) ;
l'anisotropie quartique mesurée sur la bande certifiée une fois la part
quadratique retirée (calibration des axes `0.25 = 1/4`, rapport quartique
`0.111` le long de la grande diagonale et `0.600` sur `(2,1,0)` — mesure,
jamais assertie) ; livret de la multiplicité relu depuis `def faceChir`
(`12` nœuds, `3` fois `+1`, `9` fois `-1`, somme `-6`), contrôle de
reproductibilité `40` gapless sur la grille `π/4` (`gap1(Gamma) = 9.0e-17`) et
facteur modèle `Delta_star` à zéro unique (`Gamma`) ; coût de localité en
coefficients de Fourier exacts (`certified_degree2_fourier_amplitude = 0.0`
exact, masse de degré ≥ 2 introduite par la coquille des faces `24`, amplitude
`0.8`, rayon `sqrt 2`) ; groupe de lien interne `2048` éléments d'ordres
`[1, 2, 4]` contre `Oh` (ordre `48`, premier degré anisotrope `4`) et `I_h`
(ordre `60`, degré `6`).

`sector_letters.py` → `sector_letters.json` : les lettres de secteur à l'horloge
certifiée (`π/4`) — les projecteurs spectraux de `T·L` comme polynômes de Lagrange à
numérateur entier (le cubique spectral s'annule en entiers), `G = 2^(-45/2) • Ĝ`, les trois
lettres `32 × 32` en entiers gaussiens, et les quinze traces `tr(C_k L_a)` nulles **exactement*
(dégénérescence consignée par V539 à `π/4` ; le recensement booké vient de la branche épinglée
`CL10_ANGLE = 0,2`) ; `18` gardes, statut `SECTOR-LETTERS-EXACT`.

**Passe des trois livres et de la table de cos (`Molien.lean`, `Scan.lean`).** Quatre
enonces de plus, colonne 0, aucun livre nouveau. Les deux multisets d'ordres des groupes
rebatis decident desormais **contre leurs livres** — `orderMultiset icosahedralMats =
icosahedralOrders` et `orderMultiset octahedralMats = octahedralOrders` (les jumeaux contre
litteral, `icosahedral_order_multiset` et `octahedral_order_multiset`, sont en place depuis la
passe qui a rebati les groupes ; ce qui manquait etait l'egalite au livre exporte) — et la
liste bookee `[1, 1, 6]` des premiers degres anisotropes est decidee d'un coup par la regle
`firstAniso` sur les trois rangees et le referentiel `so3Law`, dans l'ordre du recensement
(axe, axe, centre). La table de cos `scanCos8Table` recoit son pendant exact sur `R`, qui
manquait : huit cas (`interval_cases`), les formes fermees de `Real.cos` aux angles fermes et
`ring` sur les coordonnees `Q(sqrt 2)` ; la `def q2ToReal` qui traverse `Real.sqrt` est
`noncomputable` (frontiere de l'idiome `GIZ`) et le recensement ne la voit pas, lui qui ne
compte que `theorem` et `lemma`. Sonde : la table de cos, re-inline en litteral puisque les
livres de `Data` sont prives a leur groupe de modules, ferme en `3,7 s`, l'import domine ; les
trois enonces de livres ne sont pas sondables depuis un fichier du bout et rejouent les calculs
deja decides par leurs freres — le build les fait, `CL10.Molien` en `62 s`, `CL10.Scan` en
`5,8 s`, `Data` re-elabore pour ses quatre docstrings en `330 s`. Le split de la figure suit :
`263/158` -> `264/161`, `ordinaire` `71` — le theoreme de cos tombe au noyau (`norm_num` sur
litteraux `Rat`), pas a l'ordinaire, et les commentaires des sites compiles sont ecrits sans le
mot-cle pour ne pas deplacer le bucket de leur voisin `decide`.

**Passe de la gravite (`Gravity.lean`).** Dix-sept enonces, colonne 0, sur les livres de
V129, V208 et V101 — deux formes fermees (`ln 45 = 2 ln 3 + ln 5`, `ln 90 = ln 2 + ln 45`),
sept brackets d'epingles aux tolerances gelees (l'entropie de liaison a `10^-9`, la borne de
paire, la coupure qui la sature, `G`, sa contraction, la cellule et le deficit a `10^-8` et
`10^-10`), trois lois exactes (reciproque, contraction, carre) et quatre lois de dimension sur
les entiers bookes (160 - 107 = 53, 4 + 4 = 8, 90 * 45 = 4050, 24 = 24). Les cinq epingles du
module (`pin45_lower`, `pin45_upper`, `pinpi_lower`, `pinpi_upper`, `hlog45_pos`) sont
`private` : le seuil maison ne compte que `theorem` et `lemma` en colonne 0, et leurs preuves
sont sans mot-moteur pour ne pas deplacer le bucket de leur voisin. Les documents alignes :
README (breakdown `493 + 20 = 513`, split `277/163`, tuple, trois sites de prose),
`doc/README.md`, `doc/reproduction.md` (grep du compte `# 493`, breakdown, phrase du one-liner,
table), `LEAN/README.md`, `publication/README.md`, `.zenodo.json` ; `doc/paper_exact.md` (les 5
occurrences `496 -> 513`, bullet des dix-sept noms en A.3 — nouveau bullet, le fichier passe a
543 lignes). **Aucune decimale nouvelle** dans les deux manuscrits — les tolerances sont des
puissances de dix. Les dix-sept livres sont a l'exportateur ; les buckets viennent des preuves
seules : noyau `264 -> 277`, compile `161 -> 163` (les deux produits `Rat`), ordinaire `71 -> 73`
(la reciproque et le carre). Sonde : les dix-sept formes verrouillees sonde par sonde, ~`4 s`
par run, l'import Mathlib domine ; la derniere sonde ne laissait qu'une ligne surnumeraire a
retirer. Le build a 32 fils fait `18292 jobs`, 0 erreur, uniquement les warnings deplumes de la
maison ; le recensement mesure `513 277 163 73 0` et l'assert de la figure a pris ce nombre.

**Passe des rangs exacts (`Ranks.lean`).** Cinq enonces sur les livres de V117 et V418 —
trois noyaux (la bijection et les phases de l'intertwineur, son carre `+1` lu en `Fin 4`,
le decalage Burnside en coordonnees entieres de `(1, z, z^2, z^3)` avec la reduction
`z^4 = -1 - z - z^2 - z^3`) et deux compilés (la loi de conjugaison sur les dix generateurs
certifies, et les deux lois d'inverse qui encadrent la preuve d'unite). Les livres sont au
nombre de cinq : `intertwinerPerm`, `intertwinerPhase`, `intertwinerInvPerm`,
`intertwinerInvPhase`, `burnsideRows` — l'exporteur rattrape le vecteur nul de V117 lui-meme
(les snaps exacts assertent la monomialite, la loi et le carre avant emission, l'entier ne
flotte jamais jusqu'au livre) et rebat les rangees Burnside du couple de Weyl certifie de
V418 ; le rang `25` est certifie par la norme entiere de Vandermonde de chaque bloc de
decalage, assertee a l'exportateur, jamais bookee, et le systeme flottant de `10 240` rangees
n'est pas booke non plus — sa nullite reste une lecture. La forme compilee qui tombait sur le
produit `qMul` mourait a `900 s` : l'egalite `MonMat` passe, precedent des sites compiles de
la maison. Les cinq formes verrouillees sonde par sonde, `3,4 s` a `9,3 s` par run. **Aucune
decimale nouvelle** dans les deux manuscrits. Documents alignes : README (breakdown
`498 + 20 = 518`, split `280/165`, tuple, trois sites de prose), `doc/README.md` (lignes
`543 -> 544`), `doc/reproduction.md` (grep du compte `# 498`, breakdown, phrase du one-liner,
table, compte de jobs `18292 -> 18294`), `LEAN/README.md`, `publication/README.md`,
`.zenodo.json` (`496 -> 518`, chiffre gelé depuis la passe precedente) ; `doc/paper_exact.md`
(les 5 occurrences `513 -> 518`, ligne d'A.3, bullet des cinq noms en A.3, et la clause de
`module_dim_32` corrigee : V117 et V418 sont bookes en entiers, V78 et V43 restent des
lectures ; ligne 5 de la table 6 enrichie et `LEAN/Ranks` en colonne scripte ; citations
en corps en §4.2 et §6.4). Les buckets viennent des preuves seules : noyau `277 -> 280`, compile
`163 -> 165` (la conjugaison, les deux inverses), ordinaire `73 -> 73`. Le build a 32 fils
fait `18294 jobs`, 0 erreur, uniquement les warnings deplumes de la maison ; le recensement
mesure `518 280 165 73 0` et l'assert de la figure a pris ce nombre.

## Passe de la suite 17 (03/12/2026)

Deux modules nouveaux portent les entiers certifiés de V570 et V571 :
`CL10/Star.lean` (`12` énoncés, tous `decide` noyau — hiérarchie des moments
de l'étoile de saut, anisotropie sextique `18/17`, forme fermée vérifiée sur
`26` points) et `CL10/Robust.lean` (`10` énoncés : `2` `decide` noyau, `8`
`native_decide` — miroir sur les `79` clôtures, partition en six livres
`53/15/6/2/2/1`, table d'interprétation trace→multiplicités). Le noyau bute
sur les égalités de `Rat` issues d'une chaîne `mul`/`inv` (le projecteur
`.num` ne réduit pas) : les moments sont donc énoncés en **entiers à
dénominateurs effacés par coquille** (`mult2/4/6`, ppcm `6/36/216`) — c'est
passé au noyau sans passer par l'évaluateur compilé. Le build complet passe ;
la batterie d'axiomes des `22` énoncés nouveaux est propre (`1` sans axiome,
`13` sur le trio classique, `8` avec la constante de confiance
`native_decide`, précédent des sites existants). Le recensement officiel
mesure `540 294 173 73 0` (théorèmes `520`, lemmes `20`) et l'assert de la
figure 32 a pris `540` ; `fig32_kernel_map` (et son double
`fig8_kernel_map`) est redessiné. Sites `native_decide` re-mesurés à la
commande de `doc/reproduction.md` §3 : `177` sites, `173` déclarations
portées. Les comptes suivent : `doc/paper_exact.md` (les 5 occurrences
`518 → 540`), `doc/reproduction.md` (tuple et split), `README.md` et
`.zenodo.json` (`479 → 481` expériences, `468 → 470` PASS — le rollup complet
du gate V571 est en disque), `doc/README.md`, `publication/README.md`.

## Passe de la suite 18 (03/12/2026)

Le théorème de sélection et le compte gravité, sur une seule passe. La
`157e` expérience `V572_orthogonale_conjugaison` (verdict
`ORDRE-53-UN-OPERATEUR-CONJUGUE`, arithmétique entière exacte, aucune
float ne juge) : les `7` swaps de paires commutantes donnent des produits
**littéralement** égaux, les `44` rotations **entrelacent** par les
produits préfixes `P_k` et sont **conjuguées** par les témoins miroir
`P_k · M_k = 2^k • 1` (`G² = −1`), le renversement partage le vecteur des
sommes de puissances (lecture bookée `spectral` — pas la transposée), et
les `26` clôtures accidentées sont séparées du vecteur canonique dès la
première somme de puissances (norme de séparation minimale `2^25`).
Module nouveau `CL10/Select.lean` (`6` énoncés, tous `native_decide`
compilé ; `structured_carry_bookA` ferme la converse de
`bookA_rows_are_structured` en équivalence) et registre gravité de
`CL10/Gravity.lean` (`8` énoncés, `5` `decide` noyau et `3` `norm_num`,
sur les livres lus des artefacts V211, V208, V471, V472, V474, V476,
V478, V481, V483 — discipline de l'exportateur : assert puis émission).
Le build complet passe (`18298 jobs`) ; la batterie d'axiomes des `14`
énoncés nouveaux est propre (`5` sans axiome, `3` sur le trio classique,
`6` avec la constante de confiance `native_decide`, précédent des sites
existants). Le recensement officiel mesure `554 302 179 73 0` (théorèmes
`534`, lemmes `20`), l'assert de la figure 32 a pris `554` et la figure
est redessinée ; sites `native_decide` `183`, portées `179`. Les comptes
suivent : `doc/paper_exact.md` (phrase de sélection du résumé et de
l'annexe A.2, deux lignes de la carte des énoncés, phrase gravité de la
section 8, `540 → 554`), `doc/reproduction.md` (tuple, sites, jobs),
`doc/final_publication.md` (§9.5 le compte gravité, cellule O9 pointant
dessus — O9 reste ouvert), `README.md` et `.zenodo.json` (`481 → 482`
expériences, `470 → 471` PASS — rollup obtenu par exécutions bornées
(`V572`, `V554`) seules, batterie complète non relancée sur ordre de
l'auteur), `doc/README.md`, `publication/README.md`.

## Passe de la suite 19 (03/12/2026)

La grammaire exhaustive des étages, sur une seule passe. La `158e`
expérience `V573_selection_grammaire_blocs` (verdict booké
`GRAMMAIRE-BLOCS-HORS-LIVRES`, garde E_false(1) déclenchée — 10e FAILED
consigné ; crible flottant `1e-8` par le code de V556 sur GPU, jugement en
entiers de Gauss exacts par la machinerie de V572) : les `362,880`
réassemblages `9!` des `9` étages certifiés et les `512` renversements
`2^9` ferment en `39,674` horloges exactes (`39,627` permutations, `48`
masques, la ligne canonique dédoublée entre les deux grammairies) —
`36,217` sur les six livres certifiés, `3,457` dans `7` classes de trace
nouvelles ; le livre canonique est porté par `18` survivantes : les `9` écritures
certifiées (ordre canonique et `8` rotations par blocs) et `9` nouvelles
écritures au même vecteur de traces certifiées — neuf nouvelles écritures de
l'unique opérateur de V572 ; les `18` plages de recouvrement exact entre les
deux mondes (identité, rotations de pas `5`, étapes seules) concordent entre
crible et jugement exact, zéro tué. Export : `Data.stageSurvivors` (rangées de `45` codes `10a+b` empaquetées
en base `100`), `Data.stageSurvivorClasses` (indice de classe par rangée),
`Data.stageSurvivorBooks` (table des `13` classes),
`Data.stageBlockRotations`, `Data.stageGrammarCounts`, plus les livres du
contenu hélicité-2 (table de caractères `O_h` de V230/V208, canaux
V459/V132/V138 — assert-then-export).
`CL10/Select.lean` (`5` énoncés neufs : les quatre registres
`stage_survivors_books_known`, `stage_books_all_realized`,
`stage_canonical_book_is_eighteen`, `stage_block_rotations_survive` au
`native_decide` compilé sur les listes exportées ;
précédent des énoncés de registre bookés ; le re-check de clôture par ligne
sort de cadence à `39,674` survivantes, la branche books-only inscrite à
l'inscription s'applique) ; `stage_books_extend_robust` au `decide` noyau
sur la table des `13` classes ; et registre hélicité-2 de `CL10/Gravity.lean`
(`6` énoncés neufs tous `decide` noyau sur les livres exportés : la
restriction `Eg (+) T2g` entrée par entrée, `12/12` cônes vectoriels au
contenu `3`, le sous-espace `Gamma` épinglé à `64`, le noyau `T2g` de `Gamma`
plat, les deux livres clos à `3 + 92 = 95`). Le build complet passe
(`18,298` jobs) ; la batterie d'axiomes
des `11` énoncés neufs est propre (les `4` registres avec leur constante
`native_decide` publiée, `stage_books_extend_robust` sur le trio classique,
les `6` hélicité-2 sur `propext` — précédent des sites existants).
Le recensement mesure
`565 309 183 73 0` (théorèmes `545`, lemmes `20`), l'assert de la figure 32
a pris `565` et la figure est redessinée ; sites `native_decide` `187`,
portées `183`. Les comptes suivent : `doc/paper_exact.md` (phrase de
grammaire de la section 4.3, deux lignes de la carte des énoncés,
`554 → 565`), `doc/reproduction.md` (tuple, sites), `doc/final_publication.md`
(§9.5 registre hélicité-2 et phrase de grammaire), `README.md` et
`.zenodo.json` (`482 → 483` expériences, `471 → 471` PASS — 10e FAILED booké,
rollup lu sur l'exécution bornée de `V573` seule, batterie complète non
relancée sur ordre de l'auteur), `doc/README.md`, `publication/README.md`
(lignes et pages mesurées après reconstruction des PDF).

## Passe de la suite 20 (04/12/2026)

Le cinquième déclaré, récensé en exact. La `159e` expérience
`V574_principe_cinquiemes` (verdict booké
`PRINCIPE-CINQUIEME-SOUS-DETERMINE`, `pass`, la branche prédite à
l'inscription ; `Fraction` et entiers seuls jugent, aucune float, précédent
V572/V573 ; imports standard, ni GPU ni `cl10`) : sur la liste close des
entiers canoniques bookés et la grammaire close de l'inscription (G1 rapport
de deux entiers distincts de L, G2 inverse d'un entier de L, G3
`(a + b*sqrt5)/c` à partie irrationnelle), la valeur **déclarée** `1/5` du
couplage est atteinte exactement par `3` constructions sans rapport l'une à
l'autre — `2/10` (le poids de face booké sur les dix directions Clifford),
`9/45` (les neuf blocs — tailles 9..1, moyenne 5 — sur les
quarante-cinq facteurs) et `1/5`
(l'inverse du rang Cartan) — donc aucune ne le sélectionne. Aucune
construction à partie `sqrt5` non nulle n'y atteint (`5b*sqrt5 = c - 5a`
force `b = 0` par irrationalité — `36000` lignes jugées, `0` hit) et aucune
n'égale le croisement officiel `0.1981004295290223` de V202. La lecture
auto-référente — `1/5` des cinq types d'entrée, le couplage étant l'un des
cinq — est consignée à part et exclue du verdict, comme réservé à
l'inscription. Gardes T0 : croisement V202 rendu, ordre canonique regrupé en
`9` groupes de `5` codes `10a+b` (croisé `Data.pairs45`), atterrissage V569
figé — seule l'entrée `18634/936647` est à `1e-9` relatif de la cible, sa
fraction continue au dénominateur `<= 1e6` reproduit le nombre imprimé.

Export : `Data.etaPrincipleHits` — liste assertie contre le JSON, tri par
numérateur croissant booké à l'inscription, `[(1, 5), (2, 10), (9, 45)]`
(assert-then-export, précédents `gravity_books`/`v573_books`).
`CL10/Select.lean` : `eta_principle_overdetermined` au `decide` noyau sur le
littéral booké (précédents `Ranks`/`Gravity`), un seul `def`, pas d'en-tête
`set_option`. Batterie mesurée sur le nom neuf : **aucun** axiome
(`does not depend on any axioms`) ; l'attendu consigné à l'inscription était
`[propext]` (le précédent `decide` de `Gravity`, qui passe par l'égalité des
`Rat`) — le littéral clos `Nat × Nat` ferme au noyau sans axiome, et c'est
le mesuré qui est consigné. Le build complet passe (`18,298` jobs) ; le
recensement mesure `566 310 183 73 0` (théorèmes `546`, lemmes `20`),
l'assert de la figure 32 a pris `566` et la figure est redessinée ; sites
`native_decide` `187`, portées `183`, inchangés. Les comptes suivent :
`doc/paper_exact.md` (ligne A.1, phrase de l'Ordering du §8, cinq cellules),
`doc/reproduction.md`, `README.md`, `doc/README.md`,
`publication/README.md`, `.zenodo.json` — rollup `484` expériences,
`472` PASS lu sur exécutions bornées seules, batterie complète non relancée
(règle debout).

## Passe de la suite 21 (05/12/2026)

Ce que le noyau pouvait atteindre des trois items, sur des artefacts déjà
archivés — huit énoncés, aucune mesure nouvelle, donc ni numéro d'expérience
ni pré-inscription (précédent : les passes `Law.lean`/`Gravity.lean`, écritures
du ledger). Les items gardent leur statut : rien n'est dérivé au sens d'un
mécanisme qui calcule un nombre, chaque énoncé est un recensement ou une
comparaison décidée sur des décimales bookées.

Livres nouveaux, assert-then-export (`export_data.py`, style des blocs
V572-V574) : `Data.rungRulerEeV` (les douze masses `data.t1_census` de V532,
entiers exacts de eV), `Data.rungResiduesScaled` (les mêmes lignes, résidus
× 10⁴), `Data.rungSlotBoundsEeV` et `Data.rungSlotMembers` (`data.t2_fente`) ;
`Data.cpFluxAtm`, `Data.cpFluxOoeq` (les paires `(Phi_required, J_required)` de
V125) et `Data.cpFluxMax` (`data.J_available_max`). Asserts en `Fraction`
exactes sur les décimales imprimées avant émission — masse = décimale × 10⁹,
résidu = (barreau − entier le plus proche) × 10⁴ ligne par ligne, filtre des
masses bookées par les bornes bookées rendant `membres = ["m_H"]`, `m_H`
résidu le plus petit en valeur absolue (unique), rapport `Phi/J` à `1e-7`
relatif de `4` sur les deux branches, marge `Phi_max/Phi > 100` sur les deux.

Les huit énoncés. `Law.lean` — `rung10_slot_membership_decided` (`decide`),
`higgs_residue_unique_minimum` (`decide`),
`rung10_higgs_over_carrier_is_the_datum` (`norm_num [massDatum]`, le ratio du
slot `125.2 / 118.0` est le datum déclaré `313/295`). `Openings.lean` —
`cp_flux_is_four_times_J_on_both_branches`,
`cp_flux_budget_exceeds_both_requirements` (`norm_num` sur les livres).
`Loop.lean` — `higgs_residue_is_no_loop_weight` (terme sur `loop_factor_ne_rat`,
même forme que `loop_factor_ne_booked`). `Gravity.lean`, sans livre nouveau —
`no_closed_clock_puts_a_branch_at_c_one` (aux heures closes `{k*pi/4}` les
branches `{0, g, 2g}` ne valent pas `1` : chaque égalité forcerait
`pi = 4`, `2`, `1`, `4/3` ou `2/3`, fermé sur `Real.pi_gt_three` /
`Real.pi_lt_four`, la route déjà prise par `Loop.lean`) et
`repair_clock_is_outside_the_closure_class` (le clock qui forcerait une branche
à la vitesse observée sur une liaison diagonale unité, `g = 1/2`, est hors de la
classe — `omega`, `nlinarith` sur `Real.pi_pos`). Le facteur d'étoile `1.9021`
reste hors du kernel : arrondi d'irrationnel, non lecture bookée.

Batterie mesurée sur les huit noms : `rung10_slot_membership_decided` —
`[propext]` seul (la décidabilité `String × Nat`) ; `higgs_residue_unique_minimum`
— **aucun axiome** ; les six autres (`rung10_higgs_over_carrier_is_the_datum`, les
deux `cp_flux_*`, `higgs_residue_is_no_loop_weight`, les deux de `Gravity.lean`) —
le trio classique `propext`, `Classical.choice`, `Quot.sound` ; aucun axiome
**admis** — les axiomes standards de Mathlib ne sont pas des axiomes admis
(précédent : la batterie du flagship). Le build complet passe (`18 298` jobs, `0`
erreur, recompilation réelle après le changement de `Data.lean`) ; le recensement
mesure
`574 317 183 74 0` (théorèmes `554`, lemmes `20`), greps `554`/`20`/`0`, sonde
`native_decide` `187` sites sur `183` déclarations, inchangée ; l'attendu du plan
était `318`/`183`/`73`, le mesuré garde `317`/`74` parce que l'énoncé du loop
est un terme. L'assert de la figure 32 a pris `574` et la figure (plus son
double `publication/figures_extra/fig8_kernel_map`) est redessinée ; figures 31
et 33 redessinées par le même module en numpy explicite (`--cpu`, carte GPU1
occupée), pixels inchangés. Les cellules suivent le mesuré :
`doc/paper_exact.md` (cinq cellules, trois phrases du §8, quatre bullets A.3),
`doc/final_publication.md` (liste du ledger gravité), `doc/reproduction.md`,
`publication/README.md`, le présent fichier, `.zenodo.json`.

## Passe de la suite 22 (05/12/2026)

La machine à prédire le réel — 160e expérience, programme relecture, tier 3,
pré-inscrite à `review/pre_registrations_root.md` (V575) avant toute exécution
(précédents V572/V573/V574 : jugement en exact uniquement,
`fractions.Fraction` et entiers, aucune float ne juge ; imports standard, aucun
GPU, aucun import du paquet `cl10`). Le reposoir ne fait que CONFIRMER des
mesures bookées — aucune closed form de la construction ne produit un décimal
mesuré ; la machine demandée est le test d'exactitude, une fois pour toutes.

Liste A, close à l'inscription : les vingt entiers propres de la construction,
chacun avec son ancre, lue à l'exécution (jamais retapée), `Data.pairs45`
recroisée comme chez V574. Trois gloses de recopie du plan, corrigées à
l'inscription avant toute exécution et consignées — `59409 → 59049` (l'ancre lit
`CL10/Loop.lean` `kTable_total` / `Data.wordBook` niveau 10 = 3^10), `217 →
36217` (l'écriture à séparateur de milliers `36 217` du compte V573 des classes
0..5 avait été tronquée), `510 → 6510` (`LEAN/bz_residuals.json`
`mass_ratio.n_candidates`, asserté `== 6510` par `export_data.py`) ; elles ne
changeraient pas le verdict — sous l'une comme sous l'autre écriture, le jugement
sur B est zéro et les huit contrôles, qui tournent sur la liste close de V574,
sont inchangés. Le `ln 45 = 2 ln 3 + ln 5` booké (`Data.gravityLn45`) est consigné
comme membre **non jugeable** : la grammaire close ne fabrique que des
rationnels, un irrationnel ne peut atterrir sur un décimal.

Liste B, close à l'inscription : dix-sept feuilles numériques lues de leur
artefact et jugées comme le rationnel exact qu'elles sont
(`Fraction(repr(float(v)))`, la maison). Sont retirées et consignés : la lecture
de Newton `2,0766` — aucune feuille clavéée dans son artefact — et les deux
lectures bibliographiques, le `0,0501 eV [51]` et le `Σm_ν < 0,0642 [61]`. Le
chemin de la famille LZ, corrigé à l'inscription : la famille mesurée est
`cosmology_darkmatter` (`V193_freeze_in`), la famille du plan était une glose.

Grammaire close, bornes gelées de V574 : G1 — rapport `p/q` de deux entiers
distincts de la liste (60 lignes par liste) ; G2 — inverse `1/q` d'un entier de
la liste (20) ; G3 — `(a+b√5)/c` avec `b ≠ 0`, `|a|,|b| ≤ 12`, `1 ≤ c ≤ 60` :
36 000 lignes énumérées, 0 coup, la garde T0d consigne l'argument — `5b√5 =
c − 5a` force `b = 0` par irrationalité de √5, donc G3 ne rend AUCUNE égalité
rationnelle. 36 080 jugements par liste, tolérance zéro ; la construction
auto-référente (1/nombre-de-types) reste exclue du verdict, consignée à part,
comme booké. Les huit contrôles épinglés reproduisent exactement les valeurs des
addenda V572/V573/V574 : `1/5` → 3, `5/3` → 3, `1/2` → 7, `1/3` → 5,
`2/3`/`3/2`/`3/5` → 3 chacun, `1/(16π)` → 0 par l'argument épinglé
(`loop_factor_ne_rat`).

Verdict mesuré : **`PREDICTEUR-RIEN-CONSOLE`**, `pass=true`, gardes
T0a/T0b/T0c/T0d vertes, les trois `E_false` aux attendus — **zéro atterrissage
sur les dix-sept cibles**, multiplicités toutes à zéro ; le plus proche abord par
cible est rapporté (valeur, membre, écart relatif à quatre chiffres), jamais
accepté ; pas de re-fit, aucun chiffre de A ne bouge.

Livre nouveau, assert-then-export (`export_data.py`, style des blocs V572-V574) :
`Data.predictorLandingTable` — la table bookée de la machine, assertée contre le
JSON de l'expérience avant émission. Énoncé nouveau, `CL10/Select` —
`predictor_lands_on_nothing_measured` : `decide` sur le littéral booké (précédent
`eta_principle_overdetermined`).

Batterie sur le nom neuf, consignée telle que mesurée : `predictor_lands_on_nothing_measured` — **aucun axiome** (littéral clos `String × Nat`, comme à l'inscription — précédent `eta_principle_overdetermined`). Le build complet passe (`18 298` jobs, `0` erreur — `Select` `364` s, recompilation réelle après le changement de `Data.lean`). Le recensement mesure **`575 318 183 74 0`** (théorèmes `555`, lemmes `20`), greps `555`/`20`/`0`, sonde `native_decide` `187` sites sur `183` déclarations, inchangée (aucun site ajouté). L'assert de la figure 32 a pris `575` et la figure (plus son double `publication/figures_extra/fig8_kernel_map`) est redessinée en numpy explicite (`--cpu`, carte sans mémoire libre). Les cellules suivent le mesuré : `doc/paper_exact.md` (cinq cellules ; le bullet qui ouvre `parsevalGridExact` reçoit `predictorLandingTable` et `predictor_lands_on_nothing_measured`, étiquette « noyau », sans aucun nombre — les inventaires d'audit ne bougent pas), `doc/reproduction.md`, `publication/README.md`, `doc/README.md`, `LEAN/README.md` (les vivantes ; la ligne `594` garde le mesuré de la passe 21), `.zenodo.json`. `V554_certification_papier_exact` VERT (7/7) ; `number_audit` PASS `0` inexpliqué aux deux manuscrits (`1028` jetons consolidé, `134` au court) ; rollup lu sur exécutions bornées seules : `485` expériences, `473` PASS, `10` FAILED bookés, `2` sans verdict ; `json.load(.zenodo.json)` OK.

## Passe de la suite 23 (05/12/2026)

La solution demandee — « trouve une solution pour reduire le max l'ecart et
trouver les atterisages » — 161e experience, programme relecture, tier 3,
pre-inscrite a `review/pre_registrations_root.md` (V576) avant toute execution
(précédents V572/V573/V574/V575 : jugement en exact uniquement,
`fractions.Fraction` et entiers, aucune float ne juge ; imports standard, aucun
GPU, aucun import du paquet `cl10`).

Regle close, fermee a l'inscription : y entrent les entiers qui apparaissent
comme OPERANDES d'une identite exacte deja bookee — `C(10,2)=45`, `C(45,2)=990`,
`C(11,2)=55`, `C(626,2)=195625` (le tissu binomial booké), `ln 45 = 2 ln 3 +
ln 5` et `ln 90 = ln 2 + ln 45` (les formes fermees bookees), `2 · 60` (la
double couverture) — soit six membres nouveaux : 2, 3, 5, 10, 11, 60. Chacun est
re-ancre a l'execution en recomputant son identite bookee depuis les livres
(jamais retape) ; la liste A de V575 reste verbatim. Grammaire gelée de V574 :
G1, G2, G3 aux bornes gelées — 676 lignes G1+G2 sur les 26 membres, 36 000
lignes G3 et 0 coup (l'irrationalité forcant `b = 0`, garde T0d debout depuis
V575).

Verdict mesuré : **`PREDICTEUR-PLUSIEURS-CONSOLES`**, `pass=true`, gardes
T0a–T0d vertes, les trois E bookees a l'attendu VRAI — **deux atterrissages
exactement**, `m_H` par `G1 626/5` et la densité observée `Omega h^2` par
`G1 3/25`, une ligne chacun ; les huit contrôles épinglés reproduisent
exactement (3/3/7/5/3/3/3 et `1/(16π)` à 0 par l'argument épinglé) ; **le
maximum des plus proches abords descend de `6,1251 %` (`m_e`, V575) à
`5,7114 %` (`phi_atm`)**, `m_e` descendant lui-même à `5,6667 %` ; les plus
proches abords sont rapportés, jamais acceptés ; pas de re-fit, la réponse avait
été fixée à l'inscription. L'attendu de V574 — « la multiplicité est une
propriété de la liste close » — est renversé par la règle close : elle n'est
plus uniforme (2, 1 et quinze zéros), consigné.

Livres nouveaux, assert-then-export (`export_data.py`, style des blocs
V572-V575) : `Data.predictorAnchoredLandings` — la table bookée des deux
atterrissages, assertée contre le JSON de l'expérience avant émission. Énoncé
nouveau, `CL10/Select` — `predictor_lands_on_two_anchored_targets` : `decide`
sur le littéral booké (précédent `predictor_lands_on_nothing_measured`).

Batterie sur le nom neuf, consignée telle que mesurée :
`predictor_lands_on_two_anchored_targets` — **aucun axiome** (littéral clos de
couples de `String`, comme à l'inscription — précédent
`predictor_lands_on_nothing_measured`, aucun axiome aussi). Le build complet
passe (`18 298` jobs, `0` erreur). Le recensement mesure **`576 319 183 74 0`** (théorèmes `556`, lemmes
`20`), greps `556`/`20`/`0`, sonde `native_decide` `187` sites sur `183`
déclarations, inchangée (aucun site ajouté). L'assert de la figure 32 a pris
`576` et la figure (plus son double `publication/figures_extra/fig8_kernel_map`)
est redessinée en numpy explicite (`--cpu`, carte sans mémoire libre). Les
cellules suivent le mesuré : `doc/paper_exact.md` (cinq cellules ; le bullet qui
ouvre `parsevalGridExact` reçoit `predictorAnchoredLandings` et
`predictor_lands_on_two_anchored_targets`, étiquette « noyau », sans aucun
nombre — les inventaires d'audit ne bougent pas), `doc/reproduction.md`,
`publication/README.md`, `doc/README.md`, le présent fichier (les vivantes ; la
ligne 594 garde le mesuré de la passe 21), `.zenodo.json`.
`V554_certification_papier_exact` VERT (7/7) ; `number_audit` PASS `0`
inexpliqué aux deux manuscrits (`1028` jetons consolidé, `134` au court) ;
rollup lu sur exécutions bornées seules : `486` expériences, `474` PASS, `10`
FAILED bookés, `2` sans verdict ; `json.load(.zenodo.json)` OK.

## Passe de la suite 24 (05/12/2026)

La solution demandee — « trouve une solution LEAN pour les autres ecarts surtout
les plus grand », avec l'interjection « peut etre il y a une erruer dans leur
genenration ou dans les valeur mesurer reale charehce bien sur internet les vrai
valeurs » — 162e experience, programme relecture, tier 3, pre-inscrite a
`review/pre_registrations_root.md` (V577) avant toute execution (precedents
V572–V576 : jugement en exact uniquement, `fractions.Fraction` et entiers,
aucune float ne juge ; imports standard, aucun GPU, aucun import du paquet
`cl10` ; la batterie complete n'est pas relancee).

**Audit des valeurs, d'abord — c'etait la suspicion.** Les quatorze cibles de la
liste B adossees a une mesure du monde ont ete relues sur les sources primaires
cherchees sur internet : `PDG 2024` (S. Navas et al., Phys. Rev. D 110, 030001,
table machine `mass_width_2024.txt`) pour les onze masses, `Planck 2018 VI`
(A&A 641, A6, Table 1, TT,TE,EE+lowE+lensing) pour la densite observee, et `v`
derve du `G_F` booke. resultat mesure : les decimales bookees **sont** les
valeurs vraies lues a leur propre precision pour huit cibles (`e`, `mu`, `c`,
`b`, `u`, `H`, `v`, `Omega h^2`) ; quatre sont d'une revision plus ancienne que
la table 2024 — `tau` (booke 1,77686, source 1,77693), `W` (booke 80,377, source
80,369), `Z` (booke 91,1876, source 91,1880), `t` (booke 172,5, source 172,57) —
et une est a la demi-unite du dernier chiffre imprime (`s` : booke 0,093, source
0,0935). Aucune erreur de generation ; et la plus grosse derive de lecture, `u`
(1,85 %), reste sous le plus petit des grands ecarts. Les trois lectures propres
de la construction et le plafond LZ (constante derivee) ne sont pas des mesures
du monde : hors liste, consignees.

**La regle close, gelees, sur les valeurs vraies** (liste verbatim de V576 :
vingt ancres + six operandes ; grammaire gelée de V574 ; G3 a zéro coup) —
egalite exacte, tolerance 0 : **exactement deux atterrissages**, `m_H` par
`G1 626/5` et `Omega h^2` par `G1 3/25`, une ligne chacun — les deux controles
bookes **tiennent sur la verite** : le central PDG du Higgs est 125,20 = `626/5`
et le central Planck est 0,1200 = `3/25`, exactement. Les onze autres a zero.

**Les barres du monde** (l'erreur symetrique publiee, en ratios exacts des
chiffres des sources) — decision close : parmi les onze cibles qui n'atterrissent
pas, **exactement deux** portent des lignes de la regle dans leur barre — `m_s`
(deux lignes nommees : `5512/59049`, `5556/59049` ; la barre est la barre du
monde, 0,8556 %) et `m_t` (une ligne : `3457/20`, a 0,1623 % pour une barre a
0,1681 % — le passage est d'un cheveu, consigne comme tel) ; les neuf autres a
zero, `m_u` au plus pres d'y entrer (4,6102 % pour une barre a 3,2407 %). Le plus
grand ecart sur les valeurs vraies reste `m_e` a **5,6669 %** (barre ±2,9e-08 %),
devant `m_u` 4,6102 %, `m_mu` 3,2487 %, `m_W` 2,6366 %, `m_c` 1,8068 % —
rapportes, jamais acceptes. Gloss consigne : la phrase d'inscription « exactement
deux cibles dans leur barre » se lit parmi les onze sans atterrissage — les deux
atterrissages sont trivialement dans leur propre barre.

**Lean consigne** — `export_data.py` : `Data.closedRuleMembers`,
`Data.trueValueCenters`, `Data.trueValueLandingTable`, `Data.trueValueBarTable`,
`Data.trueValueInsideTable`, assert-then-export sur le JSON de l'experience
(style des blocs V572–V576 ; les valeurs sont des litteraux epingles avec citation,
precedents les logs Mathlib et l'arbre a 20 chiffres). `CL10/Select` :
`true_values_land_on_exactly_two`, `no_closed_line_lands_on_the_other_eleven`,
`the_two_bars_hold_the_lines_named`, `the_eleven_bars_hold_exactly_two_named_targets`
et `the_biggest_gaps_stay_gaps_decided` — cinq decisions `decide` sur les livres
fermes (livres ranges par nom, egalites de litteraux closes au noyau, precedents
`predictor_lands_on_two_anchored_targets` et les livres V574–V576). La fermeture
de grammaire sur liste close reste au script, bookee comme mesuree : le moteur
compile n'a pas ferme dans le budget de build de la maison, la clause de
contingence de l'inscription le prevoit.

Batterie sur les cinq noms, consignee telle que mesuree : **aucun axiome** sur les
cinq. Le build complet passe — **vert, 18298 jobs** (6 min 49 s à 32 fils). Le recensement mesure **`581 324 183 74 0`** (theoremes
`561`, lemmes `20`), greps `561`/`20`/`0`, sonde `native_decide` `187` sites sur
`183` declarations (inchangée — aucun site ajoute, les cinq decisions sont `decide`). L'assert de la figure 32 a pris
`581` et la figure (plus son double `publication/figures_extra/fig8_kernel_map`)
est redessinee en numpy explicite (`--cpu`, carte sans memoire libre). Les
cellules suivent le mesure : `doc/paper_exact.md` (cinq cellules ; le bullet qui
ouvre `parsevalGridExact` recoit les quatre noms, etiquettes « noyau » et
« compile », sans aucun nombre — les inventaires d'audit ne bougent pas),
`doc/reproduction.md`, `publication/README.md`, `doc/README.md`, le present
fichier (les vivantes), `.zenodo.json`. `V554_certification_papier_exact` VERT
(7/7) ; `number_audit` PASS `0` inexplique aux deux manuscrits (`1028` jetons
consolide, `134` au court) ; rollup lu sur executions bornees seules : `487`
experiences, `475` PASS, `10` FAILED bookes, `2` sans verdict ;
`json.load(.zenodo.json)` OK.

## Passe de la suite 25 (06/12/2026)

Le principe unique demandé — « trouve ce principe unique », 06/12/2026 — 163e
experience, programme relecture, tier 3, pre-inscrite a
`review/pre_registrations_root.md` (V578) avant toute execution (precedents
V572–V577 : jugement en exact uniquement, `fractions.Fraction` et entiers,
aucune float ne juge ; imports standard, aucun GPU, aucun import du paquet
`cl10` ; la batterie complete n'est pas relancee). L'arithmetique est close et
deterministe : l'experience mesure et confirme, elle ne decide pas apres coup —
le motif exact du precedent V574.

**La regle close, son tissu, la propriete, gelees a l'inscription** — la liste A
de V576 (vingt membres) et ses six operandes bookees (2, 3, 5, 10, 11, 60), soit
vingt-six nombres, croisee sur la liste close L de V574 (dix-neuf membres,
verbatim de son artefact) ; grammaire close bookee de V574 reprise verbatim (G1
rapport de deux membres distincts, G2 inverse d'un membre, G3 forme
`a + b*sqrt(5)` sur `c` a `b = 0`, bornes gelees), jugement par forme reduite,
mecanismes dedupliques par lecture reduite ; tissu precedent V576 — arcs
`x -> C(x,2)` quand les deux bouts sont dans la liste close, boucle consignee a
part. Propriete gelee, sans chiffres : « P — un mecanisme atteint la valeur
declaree et son DENOMINATEUR est la racine unique de la chaine maximale du tissu
de la liste close ».

**Le mesure** : sur la regle close, quatre mechanisms atteignent la valeur
declaree — `(2,10)`, `(5,25)`, `(11,55)`, `(1/5)` — et sur L exactement les trois
mesures de V574 — `(2,10)`, `(9/45)`, `(1/5)` — correspondance octet par octet
avec l'artefact ; les arcs du tissu sont exactement `{(5,10), (10,45), (45,990),
(11,55), (626,195625)}` d'un cote et `{(5,10), (10,45), (45,990), (9,36)}` de
l'autre, plus la boucle `(3,3)` consignee a part dans les deux cas, aucuns
autres ; la chaine maximale descendue a l'interieur de la liste close a longueur
trois et **racine unique en 5 des deux cotes** (les autres racines : `11 -> 55`
et `626 -> 195625` longueur 1 ; sur L, `9 -> 36` longueur 1). P selectionne
exactement un mecanisme de chaque cote, et c'est le meme : `(1/5)` — l'inverse de
5. Croisement recompte sur les deux listes closes : zero. Les trois anatomies
semantiques de V574 et l'auto-reference restent enregistrees hors decision, comme
booke. La phrase du papier, sans chiffre, est donc ecrite (§6) ; le pli A.3 recoit
les trois livres et les trois noms, etiquettes « noyau », sans nombre aucun.

**Lean consigne** — `export_data.py` : `Data.etaPrincipleMechanism`,
`Data.tissueClosedRule`, `Data.tissueMaxChainRoot` — assert-then-export sur le
JSON de l'experience, asserte aussi contre les artefacts V576 (`liste_A`,
`regle_operandes`) et V574 (`liste_L`) avant emission ; la boucle `(3,3)` reste
hors des books (consigned in the artefacts and the JSON, as the addendum booked it
for V576). `CL10/Select` : `the_fifth_is_the_inverse_of_the_unique_tissue_root`,
`the_tissue_of_the_closed_rule_has_exactly_five_edges`,
`the_unique_root_of_the_maximal_chain_is_five` — trois `decide` sur les livres
fermes ranges dans l'ordre booke (precedent `eta_principle_overdetermined`, livre
litteral closes au noyau, pas de lourdeur — lecon suite 24). Diff `Data.lean` :
38 lignes ajoutees, 0 deplacee — append seul, le block `export_data`/`scanGuard`
(9 block sizes) et les blocs des livres precedents byte-identiques ; diff
`Select.lean` : 26 lignes ajoutees, 0 deplacee.

Batterie sur les trois noms, consignee telle que mesuree : **aucun axiome** sur
les trois (« does not depend on any axioms », litteraux clos — comme le
precedent `eta_principle_overdetermined`, lui aussi sans axiome ; l'attendu du
plan lisait `[propext]`, c'est le mesure qui est booke). Le build complet passe —
**vert, 18298 jobs** (`CL10.Select` 391 s ; la premiere passe a depasse le budget
maison 25-60 min et le build a repris sur cache a deux reprises, consigne tel
quel). Le recensement mesure **`584 327 183 74 0`** (theoremes `564`, lemmes `20`),
greps `564`/`20`/`0`, sonde `native_decide` `187` sites sur `183` declarations
(inchangee — aucun site ajoute, les trois decisions sont `decide`, la colonne
`decide` passe de `324` a `327`). L'assert de la figure 32 a pris `584` et la
figure (plus son double `publication/figures_extra/fig8_kernel_map`) est
redessinee en numpy explicite (`--cpu`, carte sans memoire libre). Les cellules
suivent le mesure : `doc/paper_exact.md` (cinq cellules, le bullet qui ouvre
`parsevalGridExact` recoit les trois livres et les trois noms, etiquettes
« noyau », sans aucun nombre, et la phrase sans chiffres du §6 — les inventaires
d'audit ne bougent pas), `doc/reproduction.md`, `publication/README.md`,
`doc/README.md`, le present fichier (la vivante `183`/`584`), `.zenodo.json`.
`V554_certification_papier_exact` VERT (7/7) ; `number_audit` PASS `0` inexplique
aux deux manuscrits (`1028` jetons consolidé, `134` au court) ; rollup lu sur
executions bornees seules : `488` experiences, `476` PASS, `10` FAILED bookes,
`2` sans verdict ; `json.load(.zenodo.json)` OK ; PDF court redessine aux pages
mesurees — 34 pp, 0 erreur, 0 undefined, 0 overfull, references bookees en ordre
ascendant (43 cles, 1 → 43) ; le consolide (99/85) n'a aucun nombre change, non
touche.


## Passe de la suite 26 (08/12/2026)

Passe de frontiere consignee : les conversions `native_decide` -> noyau.
Pre-inscrite a `review/pre_registrations.md` (« Passe noyau 26 ») avant toute
execution, gates G1-G6 gelees a l'inscription ; budget maison 60 s par sonde,
10 min par site construit, aucun site ne l'a depasse.

**Sondage, consigne site par site.** Les 55 sites nommes (40 recette R1, 14
recette R2) : **19 sites ferment dans le budget, portes par 18 declarations** —
10 par la recette bookee (`norm_num`, ou `simp only [def du projet]; norm_num`),
7 par la closure complete des `def` du but plus le moteur du noyau (`simp only`
sur les noms du but puis `norm_num`/`decide`), 2 sur la declaration `Ranks`
(recette R2, `MonMat.mk.injEq` + `funext` + `decide` point par point). Ces
18 declarations sont converties. Quatre sites ferment a la sonde mais posent sur
une ligne d'enonce (`Composite.coeff_3_10` 5,3 s, `Gravity.newton_times_deficit_is_one`
5,6 s, `Gravity.bond_cut_saturates_pair_bound` 5,2 s, `Matter.ratio_20_12` 5,2 s) :
les enonces sont cites par leur nom dans les papiers, le ledger et les asserts des
figures ; ils RESTENT sur `native_decide`, consignes comme tels. Deux sites etaient
deja au noyau (`Precision.ratio_20_12_kernel`, `Words.letter_denominator_is_the_projector_law`) :
rien a convertir. Les fin-de-budget reconfirmes (60 s) : `Clifford.cartan_commute`,
`Clifford.w_split_sixteen`, `Select.mirror_prefix_witness`,
`Words.quarter_clock_survivors_empty`, `Words.word_bridge_dense` — les issus morts
de l'audit tiennent.

**Gates, au mesure.** G1 build complet **vert, 18298 jobs, 0 erreur**.
G2 recensement publie **`587 347 165 75 0`** (noyau > 329 ✓, compile < 183 ✓,
somme 587 ✓). G3 sonde des sites compiles **`168 165`** — egal au compte des sites
convertis et declarations totalement retirees (187−19, 183−18) ✓. G4
`git diff -U0 LEAN/CL10 | grep -cE '^[-+](theorem|lemma) '` = **0**, greps publies
**567 / 20 / 0** ✓. G5, les neuf modules convertis (`Composite`, `Limits`, `Loop`,
`Precision`, `Ranks`, `Remedy`, `Robust`, `Scan`, `Words`) : plus **aucune** entree
`._native.native_decide.ax_*` dans `#print axioms` ✓. G6 `number_audit.py` **PASS**
(0 inexplique, inventaires inchanges) et `V554_certification_papier_exact`
**VERT (7/7)** ✓.

**Chiffres prononces, chiffres corriges.** `README.md`, `doc/reproduction.md` §3,
paragraphes de la frontiere et de l'audit du present fichier, et la passe datee du
`doc/facts_ledger.md` — les sections « Passe de la suite N » datees restent
historiques. Figure 32 (carte du noyau) et son double `publication/figures_extra`
redessinnees par la route numpy explicite avec la repartition nouvelle ; figure 33
redessinee **byte-identique** — sept des huit figures du papier court rendent donc
toujours le byte-identique mesure. Rollup atterri avant la passe pour isoler son
delta : `488 477 10 1` (V373 a rendu son verdict booke, `FULL-LATTICE-MACHINERY-BUILT`).

## Désambiguïsation des données

`Data.lean` embarque les données certifiées (`hdata`, `pairs45`, les livres
de valeurs `wordBook`, `rankBook`, `indexCensus`, et les lettres `letterRows`,
`letterDen`, `sectorMult`) lues sur les artefacts Python ; `Basic.lean` définit la couche monôme
(`MonMat`, `Φ : MonMat → Matrix (Fin 32) (Fin 32) GaussianInt`) sur
laquelle tout est `decidable`.

## Passe de la suite 27 (08/12/2026)

Passe de frontière consignée : le résondage des cinq sites fin-de-budget de
la suite 26 au budget maison entier (10 min par site), bookée à
`review/pre_registrations.md` (« Passe noyau 27 ») avant toute exécution,
gates G1-G6 gelées à l'inscription.

**Sondage, consigné site par site.** Cinq sondes séquentielles, cache chaud,
timeout 600 s, recette R1 de la passe 26 inchangée (`simp only` sur la closure
des `def` du but, puis `decide` — `norm_num` là où le but porte une division
de `Rat`). **Un seul ferme dans le budget : `cartan_commute`, 180 s — seule
conversion de la passe.** Les quatre autres restent sur `native_decide` :
`w_split_sixteen` casse au plafond de pas de `simp` (recette invalide, consignée
comme issue morte) ; `mirror_prefix_witness`, `word_bridge_dense` et
`quarter_clock_survivors_empty` ne rendent pas dans 600 s — le budget est
consommé. Seule la tactique a changé au site converti, plus les deux lignes
d'option maison au-dessus du commentaire (`Words.lean:541`, précédent).

**Gates, au mesuré.** G1 build complet **vert, 18298 jobs, 0 erreur** (menuiserie :
l'option ne peut pas se glisser entre le commentaire doc et l'énoncé — deux
builds complets l'ont payé, la remise en place a passé). G2 recensement publié
**`587 348 164 75 0`** (noyau 348 > 347 ✓, compilé 164 < 165 ✓, somme 587 ✓,
`sorry` 0 ✓). G3 sonde des sites compilés **`167 164`** — exactement 168−1 et
165−1, la conversion unique ✓. G4 `git diff -U0 LEAN/CL10 | grep -cE
'^[-+](theorem|lemma) '` = **0**, greps publiés **567 / 20 / 0** ✓. G5
`#print axioms` du converti — « depends on axioms: [propext, Quot.sound] »,
aucune entrée `._native.native_decide.ax_*` ✓. G6 `number_audit.py` **PASS**
(0 inexpliqué, inventaires 1029 / 134 inchangés — les deux manuscrits n'ont pas
bougé) et `V554_certification_papier_exact` **VERT (gardes 7/7)**, JSON byte-
identique replié depuis le disque ✓. Carte du noyau (fig. 32 et son double
`publication/figures_extra/fig8_kernel_map`) redessinée par la route numpy
explicite — les deux seuls fichiers d'image bougés, titre lu « 587 declarations,
0 `sorry`: 348 closed by the kernel, 164 by the compiled evaluator » ; les sept
autres figures du papier court rendues **byte-identiques**, le compte du README
ne bouge pas ✓. Comptes propagés : `README.md` (phrase de répartition + ligne de
recensement), `doc/reproduction.md` (sorties attendues du recensement et de la
sonde), paragraphes « Frontière de vérification » et audit ci-dessus. Papiers :
aucun mot de moteur n'est asserté sur `cartan_commute` (grep par identifiant sur
les deux manuscrits, le README noyau et le ledger) — rien d'ajouté. Le budget
maison est consommé sur les cinq sites : **la frontière est close, il n'y a plus
rien à convertir en LEAN.**

## Passe de la suite 28 (09/12/2026)

Passe d'assise consignée : l'assise exacte de l'intrication. Bookée à
`review/pre_registrations.md` (« passe 28 ») avant toute exécution, addenda consigné avant
exécution aussi (deux livres de plus, nés de la lecture des artefacts ; la répartition par
moteur corrigée : `11` au noyau, `8` à l'ordinaire), gardes G1-G6 gelées à l'inscription.

**Commande.** « lit papier exact et le code LEAN et trouve une solution a l'intrication
avec LEAN », 09/12/2026 — l'intrication du papier (l'entropie du canal de liaison, la
pureté `1/45` constante sur toute la sphère, le plafond `1/16`, le NPT, les invariants du
sommet) repose sur des lectures : eigsh, Nelder–Mead, grilles Monte-Carlo. Ce que le papier
imprime, la maison ne le redémontre pas ; ce que la loi donne en exact, personne ne l'avait
écrit. Cette passe écrit la loi une fois, et épingle les lectures sur ses bornes.

**La loi, prouvée une fois, sans aucun nombre de la construction** — `CL10/Entangle.lean`
(module neuf, importé par `CL10.lean`) : sur le simplexe des lois de probabilité,
Cauchy–Schwarz donne pureté au moins `1/d` ; le cas d'égalité est exactement la loi
uniforme ; pureté `1` est rang `1` — un état produit ; et l'entropie de la loi uniforme sur
`d` points est `log d`. Quatre théorèmes généraux, tactiques ordinaires (Mathlib) ; aucun
entier du corpus n'y apparaît.

**Les livres, lus puis épinglés avant émission** — `export_data.py` : quinze livres neufs
(`entangle*`), lus sur les artefacts officiels seuls — la rangée saturée de V129, le témoin
`KERNEL-ENTANGLANT-AUCUN-PRODUIT` de V448 (`pass=true`), le cadran `COUPURE-MATIERE-CADRE`
de V451 (`pass=true`), les cinq lectures MC de V100 avec leur barre, les entiers exacts de
V373 — les grilles sont asserties monotones entre leurs deux bouts, les barres assertées à
l'intérieur d'elles-mêmes, l'assertion précède l'émission, comme à chaque passe de livres.

**Ce qui devient décidable, consigné tel que mesuré.** Onze décisions au noyau : huit
comparaisons `norm_num` sur les `Rat` bookés — la borne exacte `1/45` à `1/10^15`, et la
planéité (les deux bouts de la plage bookée à `1/10^16` l'un de l'autre) ; `1/90` à
`1/10^16` ; `1/32` à `1/10^15` par les deux lectures indépendantes, toutes deux en dessous
de la borne ; le plafond `1/16` à `1/10^7` ; le NPT à plus d'un centième sous la borne PPT ;
le cadran au-dessus de son seuil booké `1/10^6` ; et le critère de produit : toute la plage
manque `1` de plus de `40/45`, la grille de V448 a mesuré ce que la loi défend. Trois
`decide` sur les listes closes — `45 = C(10,2)`, `90 = 2·45`, `32 = 2^5`, `16 = 2^4`,
`24 = 4·6`, les trois rangées de fusion bookées et leur `Σ N_r² = 3`, le census
`1+45+54+210+945+770 = 2025 = 45²`, la croissance `1,1,6,23,141`, `141 = 3·47`, `12 = 2·6`.
Quatre lignes d'ordinaire : `ln 32 = 5 ln 2`, `ln 16 = 4 ln 2`,
`2 ln 45 − ln 90 = ln(45/2)` (par `log90_closed_form`), `ln 141 = ln 3 + ln 47` ; et
l'encadrement des facteurs imprimés (`2 ln 90` strictement sous `9`, `7,61`, `2,25`, `3,11`
à `1/100`) sous les clous de Mathlib. `ln 47` n'a pas de clou : le `6,6` du papier reste un
arrondi d'une forme close, consigné comme tel.

**Le nom rendu n'est pas le nom gelé** (un écart, consigné) : l'inscription gelait
`the_vertex_pair_triple_four_are_the_fusion_counts` ; le nom rendu est
`the_vertex_pair_and_triple_are_the_booked_fusion_counts` — la virgule de trop de
l'inscription. Les dix-huit autres noms sont ceux de l'inscription.

**Gates, au mesuré.** G1 build complet **vert, 18300 jobs, 0 erreur** — le compte de jobs
bouge de `18298` à `18300` avec le module neuf et ses artéfacts. G2 recensement
**`606 359 164 83 0`**, exactement l'attendu gelé (théorèmes `586`, lemmes `20`, `sorry`
`0`). G3 sonde des sites compilés **`167 164`** inchangée (aucun site nouveau).
G4 `git diff -U0 LEAN/CL10 | grep -cE '^[-+](theorem|lemma) '` = **0** — l'append seul de
`Data.lean` (152 lignes, `0` retirée) et le module neuf portent la passe ; greps publiés
**586 / 20 / 0**. G5 batterie sur les dix-neuf noms, consignée telle que mesurée : les trois
`decide` sur les listes d'entiers — « depends on axioms: [propext] » ; les huit `norm_num`
et les huit ordinaires — « [propext, Classical.choice, Quot.sound] » ; **aucun** `sorryAx`,
**aucune** entrée `._native.native_decide.ax_*`. G6 `number_audit.py` **PASS** aux deux
manuscrits (`0` inexpliqué, inventaires `1029` / `134` inchangés — les comptes du
recensement ne sont pas des décimales) et `V554_certification_papier_exact` **VERT
(gardes 7/7)**, `json.load(.zenodo.json)` OK.

**Figures, au mesuré.** Carte du noyau (fig. 32 et son double
`publication/figures_extra/fig8_kernel_map`) redessinées par la route numpy explicite — le
titre lu « 606 declarations, 0 `sorry`: 359 closed by the kernel, 164 by the compiled
evaluator » ; les deux seuls PNG bougés du dépôt (mesuré `git status`). L'assert de
`make_figures/openings.py` a pris `606` et `MODS` a reçu `Entangle`. Les autres figures du
papier court n'ont pas été retouchées : leur générateur n'a pas bougé, le byte-identical
mesuré aux passes précédente tient.

**Chiffres prononcés, chiffres corrigés.** `README.md` (six cellules), `doc/README.md`,
`publication/README.md`, `doc/reproduction.md` §3 (greps, tuple, ligne de recensement —
sonde inchangée), `LEAN/README.md` (les cellules vivantes `16`/`121`, la clause d'audit, la
liste des livres, la carte), `.zenodo.json` (« 606 declarations, 0 sorry »),
`make_figures/openings.py` (assert et `MODS`) ; les cinq cellules de recensement de
`doc/paper_exact.md` (`587 → 606`) et son PDF reconstruit à **35 pp**. Le manuscrit
consolidé ne prononçait pas le compte : aucun octet de texte pour lui, son PDF n'a pas été
reconstruit. Les sections datées « Passe de la suite N » restent historiques.

**La réponse est l'assise, pas la mesure.** Aucun nombre d'intrication des manuscrits ne
bouge : la passe ajoute une assise exacte sous des lectures déjà bookées, elle ne re-mesure
rien. Ce qui reste mesure est nommé à l'inscription : l'espace nul lui-même, les grilles, le
facteur `ln 47`, le `0,78` de la porte pleine, la vitesse `1,0` du front. La loi, elle, est
prouvée — une fois, sur le simplexe, sans aucun nombre du corpus.

## Passe de la suite 45 (11/12/2026)

Passe de conversion consignée : la physique que les deux compagnons GPU mesurent
entre au noyau. Bookée à `review/pre_registrations.md` (« suite 45 ») avant toute
exécution, gardes G1–G7 gelées à l'inscription, aucun nombre gelé qui ne suive la mesure.

**Commande.** « fait cette physique en LEAN », 11/12/2026. L'audit de frontière ne
laissait aucun énoncé publié non converti ; le résiduel décidable sur les entiers
DÉJÀ bookés était exactement trois paquets — le 2-groupe interne de la racine
(`remedy_residuals.py`), le census des mots CP (`limits_residuals.py`), le census des
petits groupes des douze nœuds de la coquille de face (`limits_residuals.py`). Aucun
livre booké n'a été touché, aucune expérience relancée, aucun GPU, aucun float au
jugement.

**Les livres, assertés avant émission** — `export_data.py`, neuf livres neufs
(`rootGroupGensBook`, `rootGroupOrderBook`, `rootGroupElementOrdersBook`,
`cpCensusWordsTestedBook`, `cpCensusNonzeroTraceBook`, `cpCensusImaginaryBook`,
`littleGroupOrderBook`, `littleGroupRowBook`, `littleGroupFirstAnisoBook`) lus sur les
deux artefacts archivés tels qu'ils sont : les dix générateurs, l'ordre `2048`, l'image
`[1, 2, 4]` et les drapeaux de l'artefact, les comptes `11110` / `290` / `0`, la garde
script-side `identity_words_per_length = 10` (aucun livre Lean — sa sémantique est celle
du script), les douze nœuds assertés sur l'ordre de `CL10.Openings.faceShell`, leurs douze
rangées assertées égales au livre, `node_order = 4`, `node_first_aniso_degree = 1`,
`quadratic_invariants = 3`, `isotropy_forced = false` nulle part. L'assertion précède
l'émission ; `Data.lean` est en append seul (`+88`, `0` retirée).

**Ce qui devient décidable, consigné tel que mesuré** — `CL10/Companions.lean` (module
neuf, importé par `CL10.lean` après `Entangle`) : le groupe de la racine rebâti comme la
clôture multiplicative sans doublon des vingt générateurs signés, `2048` éléments distincts
dont l'image triée des ordres est `[1, 2, 4]` — donc ni `3` ni `5`, donc `O_h` (`48`) ni `I`
(`60`) ne s'y logent par Lagrange, et l'ordre est `2^11` ; le census des mots CP sur les dix
générateurs certifiés — les `11110` mots de longueurs 1–4, `0` trace imaginaire, `290` traces
non nulles, l'assise des `1024` mots de base de `Limits.lean` ; les petits groupes des douze
nœuds — ordre `4` à chaque nœud, même rangée de Molien `[1, 3, 3, 6, 6, 10, 10, 15]`, premier
degré anisotrope `1`, trois invariants quadratiques et non, pas d'isotropie forcée au nœud.
Sept sites au compilateur (budget maison 10 min par site) : `72,4 s` / `65,4 s` / `1,64 s` /
`1,06 s` / le douze-fois-quarante sans temps mesurable / `3,38 s` / `303 ms` ; six sites au
noyau, `780 ms` au total. Le module porte `set_option maxRecDepth 60000` (précédent
`Openings.lean`, `Data.lean`) pour le site noyau du census ; il importe `CL10.Openings`
puisque `faceShell` y vit.

**Gates, au mesuré.** G1 build complet **VERT, 18302 jobs, 0 erreur** — le compte de jobs suit
la mesure. G2 recensement **`619 365 171 83 0`**, greps publiés **599 / 20 / 0** — exactement
l'attendu gelé. G3 sonde des sites compilés **`174 171`** — exactement l'attendu gelé
(+7 sites sur +7 déclarations). G4 `git diff -U0 LEAN/CL10 | grep -cE '^[-+](theorem|lemma) '`
= **0** — append seul. G5 batterie sur les treize noms, consignée telle que mesurée : cinq des
six `decide` — « depends on axioms: [propext] » ; `root_group_no_order_three_no_order_five` —
« [propext, Classical.choice, Quot.sound] » (le livre gelait `[propext]` seul ; la mesure
commande) ; les sept `native_decide` — le livre standard de l'arbre
« [propext, Classical.choice, Quot.sound] » **plus** leur entrée propre
`._native.native_decide.ax_1_1` ; **aucun** `sorryAx`. G6 `number_audit.py` **PASS** aux deux
manuscrits (`0` inexpliqué, inventaires `1029` / `134` inchangés — les comptes du recensement
ne sont pas des décimales). G7 carte du noyau (fig. 32 et son double
`publication/figures_extra/fig8_kernel_map`) redessinée par la route numpy explicite —
l'assert a pris `619` et `MODS` a reçu `Companions` (la liste est alphabétique : la ligne est
donc insérée avant `Composite`) ; les deux seuls PNG bougés du dépôt.

**Chiffres prononcés, chiffres corrigés.** `README.md` (les six cellules), `doc/README.md`,
`doc/reproduction.md` §3 (greps, tuple, ligne de recensement, sonde), `LEAN/README.md` (les
cellules vivantes `17`/`122`, la ligne des comptes publiés, la carte), `.zenodo.json`
(« 619 declarations, 0 sorry »), `make_figures/openings.py` (assert et `MODS`) ; les cinq sites
de compte de `doc/paper_exact.md` (`606 → 619`), son point A.3 pour les treize noms et son PDF
reconstruit à **35 pp** (inchangé, donc les citations de pages ne bougent pas) ;
`doc/final_publication.md` ne prononçait pas le compte : aucun octet de texte pour lui, son PDF
n'a pas été reconstruit. Les sections datées « Passe de la suite N » restent historiques.

**Verdict rendu.** `COMPAGNONS-CONVERTIS-CONFORME` — G1 à G7 tiennent au mesure.
