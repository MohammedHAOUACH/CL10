# CL10 — formalisation Lean du papier exact

Portée Lean des identités exactes de `doc/paper_exact.md`
(« An exactly unitary Clifford quantum cellular automaton with Spin(10)
content… »). Chaque couche du papier devient un module Lean ; chaque
identité est vérifiée par le noyau Lean (`decide` / `native_decide` /
règles exactes), pas par un flottant. Les données embarquées (tables
`f_ABC`, comptages de survivants, classes de phase) sont les entiers
certifiés des scripts d'archives V555/V539/V202 — jamais réajustés.
Compte : 161 théorèmes et lemmes (145 théorèmes, 16 lemmes), `lake build`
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
| Recensement ± (miroir matière/antimatière) | `CL10/Clifford.lean` | `census_pm_w` | V117/V556 |
| Théorème 4 : unitarité exacte de `U₂`, `det U₂ = 1` | `CL10/Step.lean` | `U2_unitary`, `det_U2`, `det_MonMat`, `det_permMat`, `conj_h`, `conj_conj` | V43 |
| Théorème 2 : les 8 coefficients d'anomalie du **16** = 0 | `CL10/Matter.lean` | `anom_su3_cubed`, `anom_u1_cubed`, `anom_grav_u1`, `anom_u1_su3_sq`, `anom_u1_su2_sq` (les 3 triviaux : texte) | V11/V555 E2 |
| Théorème 3 : `Tr Y²(5̄) = 5/6`, rapport `5/3`, re-derive `20/12` | `CL10/Matter.lean` | `trY2_5`, `ratio_53`, `ratio_20_12` | V196/V555 E3 |
| Théorème 7 : algèbre de lien exacte — `f_ABC` entiers (720 non nuls), antisymétrie, Jacobi défaut 0, Casimir adjoint `64 δ`, Casimir spineur `45` | `CL10/Link.lean` | `f_nonzero_count`, `f_antisym`, `jacobi`, `adjoint_casimir`, `biv_sq`, `spinor_casimir` | V79/V555 E4 |
| §6.1 : survivants `S_n` (table 4), EGF(1) exact, ancre `μ`, négatif-factoriel, min-polynôme de `T·L` | `CL10/Words.lean` | `S_free`, `egf1_val`, `egf1_anchor`, `mu_anchor`, `neg_factoriel`, `minpoly_roots`, `minpoly_distinct` | V539/V534/V548 |
| Théorème 9 : `H|ker = (1/2 − g) C₂,ℓ|ker`, coefficient `0.3`, échelle `0, 19.2, 28.8`, `W†(J·L)W = −64 I₂` | `CL10/Composite.lean` | `coeff_3_10`, `ladder_values`, `ladder_restriction`, `singlet_pair_value` | V269/V271 |
| §6.2 : poids de boucle = fonctionnelle cosinus, 63 classes de phase, `3^10 = 59049` mots, période, parité | `CL10/Loop.lean` | `kTable_card`, `kTable_total`, `kTable_range`, `kTable_nonempty`, `cosine_period`, `cosine_even` | V202/V555 E5 |
| §4.3 : indépendance d'ordre de `U(π/2)` — tout permutation des 45 facteurs donne `±w`, signe = parité des inversions anti-commuantes | `CL10/Orders.lean` | `prod_perm_w_or_negw`, `census_sign_parity`, `swap_adj_dichotomy`, `phase_mul` | V556 |
| Renforcement noyau : anomalies & `5/3` sur entiers, critère « générateurs partagés » (loi de signe du théorème d'ordre), classification mod-8 des 11 signatures (Table 2), pied exact-entier de la tour | `CL10/Precision.lean` | `anom_*_int`, `trY2_5_*`, `ratio_53_int`, `shared_dichotomy`, `antiCodePairs_val`, `adjacent_commuting_count`, `fs_*`, `tower_*` | V117/V555/V556 |
| §8 : les cinq ouvertures (chiralité, masse, doublement, CP, ordre) reçoivent un pied exact-entier au noyau | `CL10/Openings.lean` | `w_comm_biv`, `w_anti_gen`, `w_comm_U2`, `singlet_Y0`/`anom_*_singlet`, `doubler_chiral_sum`/`_not_evaded`/`_is_Mpoint`, `cp_forbidden_10_0`/`cl10_not_cp_capable`/`h_cp_capable`, `order_origin_half_angle`/`canonical_sign_structure` | Table 3 / V556 / `order_census.json` (GPU 0 + 32 threads) |

## Ce qui n'est PAS formalisé (frontière assumée)

- Les identités certifiées en précision machine (défauts `1e-16`–`1e-14`
  du papier : tours `32 ⊕ 288 ⊕ 1120`, noyaux singulets, croisements)
  restent des mesures ; seuls leurs énoncés exacts rationnels sont ici.
- La fermeture de Gauss `[Q_A, Q_B] = i f_AB^C Q_C` côté charges est le
  même calcul `f` que `Link.lean` (chaîne `C_x = T_x + L − R`), vérifié
  flottant à 0 par V79 ; la formalisation porte sur l'algèbre `f`.
- L'ordre canonique des 45 facteurs est une donnée du modèle
  (`pairs45`, `Data.lean`) ; le recensement de V556 (299 ordres) est un
  fait d'archive. Son énoncé exact — le produit ordonné vaut `±w` pour
  TOUTE permutation (`prod_perm_w_or_negw`, 45! ordres) et le signe est
  la parité des inversions anti-commuantes sur le recensement
  (`census_sign_parity`) — est, lui, un théorème Lean (`Orders.lean`).

**Frontière de vérification.** Les preuves `decide` sont vérifiées par le
noyau Lean. Les preuves `native_decide` (42 occurrences) évaluent la
décidabilité par code compilé et ne passent pas par le noyau : le
statut « vérifié noyau » de ces identités est celui d'un test compilé,
consigné ici, pas caché.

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

## Désambiguïsation des données

`Data.lean` embarque les données certifiées (`hdata`, `pairs45`) lues
sur les artefacts Python ; `Basic.lean` définit la couche monôme
(`MonMat`, `Φ : MonMat → Matrix (Fin 32) (Fin 32) GaussianInt`) sur
laquelle tout est `decidable`.
