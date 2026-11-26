#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""V554 - certification-papier-exact (139e experience ; booking
2026-11-25, ordre auteur « cree une nouvelle publication defendable » ;
reservations review/pre_registrations_root.md, V554 ; idiom copie de
V553_tribunal_derivation).

Rejoue la liste figee a l'inscription des litteraux qui ont le droit
d'apparaitre dans le manuscrit court doc/paper_exact.md (papier
« structure exacte », cible Phys. Rev. D). Lit les jsons OFFICIELS des
experiences certifiantes (aucune experience recourue) ; verifie
presence, officialite (pass=true, exception V549 consignee a
l'inscription : rouge booke, certificat officiel quand meme) et valeur
de chaque litteraux (float a 1e-9 relatif, 1e-15 absolu si 0.0 ;
int/bool/string exacts). Puis, le manuscrit existant, verifie que tout
nombre de >= 6 chiffres significatifs du manuscrit matche un litteral
booke. Verdicts boques : CERTIFICATION-PAPIER-EXACT-VERT ou
CERTIFICATION-DIVERGENTE.
"""
import json
import os
import re
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
EXP = os.path.join(ROOT, "archive", "experiments")
MANUSCRIT = os.path.join(ROOT, "doc", "paper_exact.md")
SMOKE = os.environ.get("V554_DEV_SMOKE") == "1"
T0 = time.time()
checks = []
data = {}

# (experience, dossier relatif sous archive/experiments/, chemin de
# champs (tokens), attendu, kind) — liste figee a l'inscription.
LITTERAUX = [
    # V11 anomalies
    ("V11_anomaly", "spacetime_matter/V11_anomaly/results/v11_anomaly.json",
     ["data", "max_abs_anomaly"], 2.220446049250313e-16, "float"),
    ("V11_anomaly", "spacetime_matter/V11_anomaly/results/v11_anomaly.json",
     ["data", "u1_cubed"], 2.220446049250313e-16, "float"),
    ("V11_anomaly", "spacetime_matter/V11_anomaly/results/v11_anomaly.json",
     ["data", "su3_cubed"], 0.0, "float"),
    ("V11_anomaly", "spacetime_matter/V11_anomaly/results/v11_anomaly.json",
     ["data", "su2_cubed"], 0.0, "float"),
    ("V11_anomaly", "spacetime_matter/V11_anomaly/results/v11_anomaly.json",
     ["data", "grav2_su3"], 0.0, "float"),
    ("V11_anomaly", "spacetime_matter/V11_anomaly/results/v11_anomaly.json",
     ["data", "grav2_su2"], 0.0, "float"),
    ("V11_anomaly", "spacetime_matter/V11_anomaly/results/v11_anomaly.json",
     ["data", "grav2_u1"], 0.0, "float"),
    ("V11_anomaly", "spacetime_matter/V11_anomaly/results/v11_anomaly.json",
     ["data", "u1_su3_sq"], 0.0, "float"),
    ("V11_anomaly", "spacetime_matter/V11_anomaly/results/v11_anomaly.json",
     ["data", "u1_su2_sq"], 0.0, "float"),
    # V43 spectre du pas
    ("V43_qca_spectrum", "spacetime_matter/V43_qca_spectrum/results/v43_qca_spectrum.json",
     ["data", "one_object", "n_levels"], 32, "int"),
    ("V43_qca_spectrum", "spacetime_matter/V43_qca_spectrum/results/v43_qca_spectrum.json",
     ["data", "one_object", "det_U_minus_1"], 1.8984944158298135e-14, "float"),
    ("V43_qca_spectrum", "spacetime_matter/V43_qca_spectrum/results/v43_qca_spectrum.json",
     ["data", "one_object", "zero_point"], 8.881784197001252e-16, "float"),
    ("V43_qca_spectrum", "spacetime_matter/V43_qca_spectrum/results/v43_qca_spectrum.json",
     ["data", "one_object", "pairing_resid"], 8.881784197001252e-16, "float"),
    ("V43_qca_spectrum", "spacetime_matter/V43_qca_spectrum/results/v43_qca_spectrum.json",
     ["data", "one_object", "commutes_with_pseudoscalar"], 3.3465051065045716e-16, "float"),
    ("V43_qca_spectrum", "spacetime_matter/V43_qca_spectrum/results/v43_qca_spectrum.json",
     ["data", "one_object", "max_trace_T45"], 0.0, "float"),
    # V52 miroir et CP
    ("V52_parameter_audit", "algebra_root/V52_parameter_audit/results/v52_parameter_audit.json",
     ["data", "spectral_mirror", "mirror_resid"], 5.551115123125783e-16, "float"),
    ("V52_parameter_audit", "algebra_root/V52_parameter_audit/results/v52_parameter_audit.json",
     ["data", "spectral_mirror", "mirror_resid_all_g10"], 1.7763568394002505e-15, "float"),
    ("V52_parameter_audit", "algebra_root/V52_parameter_audit/results/v52_parameter_audit.json",
     ["data", "spectral_mirror", "commute_Uw"], 3.3465051065045716e-16, "float"),
    ("V52_parameter_audit", "algebra_root/V52_parameter_audit/results/v52_parameter_audit.json",
     ["data", "cp_odd_theorem", "max_cpodd_2rot"], 2.0293072715139053e-17, "float"),
    ("V52_parameter_audit", "algebra_root/V52_parameter_audit/results/v52_parameter_audit.json",
     ["data", "cp_odd_theorem", "max_cpodd_3rot"], 8.881784197001252e-16, "float"),
    # V63 doubling
    ("V63_bz_chirality", "dynamics_spectrum/V63_bz_chirality/results/v63_bz_chirality.json",
     ["data", "n_doubler_nodes"], 12, "int"),
    ("V63_bz_chirality", "dynamics_spectrum/V63_bz_chirality/results/v63_bz_chirality.json",
     ["data", "max_M_node_gap"], 7.407269242420975e-16, "float"),
    ("V63_bz_chirality", "dynamics_spectrum/V63_bz_chirality/results/v63_bz_chirality.json",
     ["data", "chirality_sum"], -6.0, "float"),
    ("V63_bz_chirality", "dynamics_spectrum/V63_bz_chirality/results/v63_bz_chirality.json",
     ["data", "gap_q0_16"], 1.1102230246251514e-16, "float"),
    # V72 bloc-spin
    ("V72_block_rg", "scales_loopfactor/V72_block_rg/results/v72_block_rg.json",
     ["data", "factorized (R = I)", "commutator_G_R"], 0.0, "float"),
    ("V72_block_rg", "scales_loopfactor/V72_block_rg/results/v72_block_rg.json",
     ["data", "factorized (R = I)", "rows", 0, "level1_identity_dev"], 2.220446049250313e-16, "float"),
    ("V72_block_rg", "scales_loopfactor/V72_block_rg/results/v72_block_rg.json",
     ["data", "factorized (R = I)", "rows", 1, "ratio_to_level1"], 4.592573973244149, "float"),
    ("V72_block_rg", "scales_loopfactor/V72_block_rg/results/v72_block_rg.json",
     ["data", "non-factorized ([G,R] != 0)", "commutator_G_R"], 0.27059805007309856, "float"),
    # V78 protection Lambda
    ("V78_lambda_protection", "algebra_root/V78_lambda_protection/results/v78_lambda_protection.json",
     ["data", "trace_slope"], 32.000000000000114, "float"),
    ("V78_lambda_protection", "algebra_root/V78_lambda_protection/results/v78_lambda_protection.json",
     ["data", "traceless_max_S"], 3.6415315207705135e-14, "float"),
    ("V78_lambda_protection", "algebra_root/V78_lambda_protection/results/v78_lambda_protection.json",
     ["data", "n_A"], 50, "int"),
    # V79 couche jaugée
    ("V79_gauged_bond_layer", "gauged_layer/V79_gauged_bond_layer/results/v79_gauged_bond_layer.json",
     ["data", "link_algebra", "k_TrTT"], 32.0, "float"),
    ("V79_gauged_bond_layer", "gauged_layer/V79_gauged_bond_layer/results/v79_gauged_bond_layer.json",
     ["data", "link_algebra", "f_antisym_err"], 0.0, "float"),
    ("V79_gauged_bond_layer", "gauged_layer/V79_gauged_bond_layer/results/v79_gauged_bond_layer.json",
     ["data", "link_algebra", "jacobi_err"], 0.0, "float"),
    ("V79_gauged_bond_layer", "gauged_layer/V79_gauged_bond_layer/results/v79_gauged_bond_layer.json",
     ["data", "link_algebra", "L_commutator_err"], 0.0, "float"),
    ("V79_gauged_bond_layer", "gauged_layer/V79_gauged_bond_layer/results/v79_gauged_bond_layer.json",
     ["data", "link_algebra", "adjoint_casimir"], 64.0, "float"),
    ("V79_gauged_bond_layer", "gauged_layer/V79_gauged_bond_layer/results/v79_gauged_bond_layer.json",
     ["data", "link_algebra", "adjoint_casimir_err"], 0.0, "float"),
    ("V79_gauged_bond_layer", "gauged_layer/V79_gauged_bond_layer/results/v79_gauged_bond_layer.json",
     ["data", "spinor_casimir", "value"], 45.0, "float"),
    ("V79_gauged_bond_layer", "gauged_layer/V79_gauged_bond_layer/results/v79_gauged_bond_layer.json",
     ["data", "spinor_casimir", "err"], 0.0, "float"),
    ("V79_gauged_bond_layer", "gauged_layer/V79_gauged_bond_layer/results/v79_gauged_bond_layer.json",
     ["data", "gauss_algebra", "err"], 0.0, "float"),
    ("V79_gauged_bond_layer", "gauged_layer/V79_gauged_bond_layer/results/v79_gauged_bond_layer.json",
     ["data", "K", "unitarity_probe_err"], 9.296485497502517e-16, "float"),
    ("V79_gauged_bond_layer", "gauged_layer/V79_gauged_bond_layer/results/v79_gauged_bond_layer.json",
     ["data", "K_gauss", "single_site_Gauss_leak"], 7.523474505615699, "float"),
    ("V79_gauged_bond_layer", "gauged_layer/V79_gauged_bond_layer/results/v79_gauged_bond_layer.json",
     ["data", "causality", "radius_1"], True, "bool"),
    # V117 forme reelle
    ("V117_real_form", "baryogenesis/V117_real_form/results/v117_real_form.json",
     ["data", "T1", "module_type"], "real", "str"),
    ("V117_real_form", "baryogenesis/V117_real_form/results/v117_real_form.json",
     ["data", "T1", "J2"], 1.0, "float"),
    ("V117_real_form", "baryogenesis/V117_real_form/results/v117_real_form.json",
     ["data", "T1", "intertwiner_nullity"], 1, "int"),
    ("V117_real_form", "baryogenesis/V117_real_form/results/v117_real_form.json",
     ["data", "T1", "intertwiner_rank"], 32, "int"),
    ("V117_real_form", "baryogenesis/V117_real_form/results/v117_real_form.json",
     ["data", "T1", "J_commutates_with_h"], 9.9909177351302e-16, "float"),
    ("V117_real_form", "baryogenesis/V117_real_form/results/v117_real_form.json",
     ["data", "T1", "J_commutates_with_45"], 1.4708464947457413e-15, "float"),
    ("V117_real_form", "baryogenesis/V117_real_form/results/v117_real_form.json",
     ["data", "T1", "J_commutates_with_step"], 7.386582113839282e-16, "float"),
    ("V117_real_form", "baryogenesis/V117_real_form/results/v117_real_form.json",
     ["data", "T2", "roots_p_plus_q_10", "Cl(10,0)", "type"], "real", "str"),
    ("V117_real_form", "baryogenesis/V117_real_form/results/v117_real_form.json",
     ["data", "T2", "roots_p_plus_q_10", "Cl(8,2)", "type"], "quaternionic", "str"),
    ("V117_real_form", "baryogenesis/V117_real_form/results/v117_real_form.json",
     ["data", "T2", "roots_p_plus_q_10"], {"real": 6, "quaternionic": 5}, "count_types"),
    # V120/V121 algebre tangente
    ("V120_entangling_bond", "dynamics_spectrum/V120_entangling_bond/results/v120_entangling_bond.json",
     ["data", "regression", "phi0_vs_implemented"], 3.072762853257378e-16, "float"),
    ("V121_three_axis_bond", "dynamics_spectrum/V121_three_axis_bond/results/v121_three_axis_bond.json",
     ["data", "structure", "su2_err"], 1.4601273973465145e-15, "float"),
    ("V121_three_axis_bond", "dynamics_spectrum/V121_three_axis_bond/results/v121_three_axis_bond.json",
     ["data", "structure", "radius1_fourier"], 0.2716226746883185, "float"),
    # V126 enumeration de boucles
    ("V126_loop_enumeration", "scales_loopfactor/V126_loop_enumeration/results/v126_loop_enumeration.json",
     ["data", "sectors", "count"], 3, "int"),
    ("V126_loop_enumeration", "scales_loopfactor/V126_loop_enumeration/results/v126_loop_enumeration.json",
     ["data", "sectors", "eigenvalues"], [-32.0, -12.0, 4.0], "list_float"),
    ("V126_loop_enumeration", "scales_loopfactor/V126_loop_enumeration/results/v126_loop_enumeration.json",
     ["data", "regression", "word_decomposition_error"], 7.351626287044711e-17, "float"),
    ("V126_loop_enumeration", "scales_loopfactor/V126_loop_enumeration/results/v126_loop_enumeration.json",
     ["data", "regression", "F10_v126"], 0.019186391026184534, "float"),
    ("V126_loop_enumeration", "scales_loopfactor/V126_loop_enumeration/results/v126_loop_enumeration.json",
     ["data", "ladder", "entropy_rate_mu"], 2.980526, "float"),
    ("V126_loop_enumeration", "scales_loopfactor/V126_loop_enumeration/results/v126_loop_enumeration.json",
     ["data", "ladder", "per_word_decay_r"], 0.223168, "float"),
    ("V126_loop_enumeration", "scales_loopfactor/V126_loop_enumeration/results/v126_loop_enumeration.json",
     ["data", "ladder", "loop_factor"], 0.019894367886486918, "float"),
    # V131 cloture algebrique
    ("V131_algebraic_closure", "algebra_root/V131_algebraic_closure/results/v131_algebraic_closure.json",
     ["data", "theorem_U_pi_2_equals_w", "coefficient_on_h0_h9"], 1.0, "float"),
    ("V131_algebraic_closure", "algebra_root/V131_algebraic_closure/results/v131_algebraic_closure.json",
     ["data", "theorem_U_pi_2_equals_w", "max_other_coefficient"], 6.123233995736769e-17, "float"),
    ("V131_algebraic_closure", "algebra_root/V131_algebraic_closure/results/v131_algebraic_closure.json",
     ["data", "theorem_U_pi_2_equals_w", "ordering_shuffle_max_err"], 9.797174393178828e-16, "float"),
    ("V131_algebraic_closure", "algebra_root/V131_algebraic_closure/results/v131_algebraic_closure.json",
     ["data", "quantized_step_pi_4", "U4_minus_minusI"], 2.48114158201048e-15, "float"),
    ("V131_algebraic_closure", "algebra_root/V131_algebraic_closure/results/v131_algebraic_closure.json",
     ["data", "quantized_step_pi_4", "U8_minus_I"], 4.96228316402096e-15, "float"),
    ("V131_algebraic_closure", "algebra_root/V131_algebraic_closure/results/v131_algebraic_closure.json",
     ["data", "quantized_step_pi_4", "max_phase_resid_k_pi4"], 1.7763568394002505e-15, "float"),
    ("V131_algebraic_closure", "algebra_root/V131_algebraic_closure/results/v131_algebraic_closure.json",
     ["data", "quantized_step_pi_4", "shuffle_breaks_order8_max_err"], 1.0000000000000009, "float"),
    ("V131_algebraic_closure", "algebra_root/V131_algebraic_closure/results/v131_algebraic_closure.json",
     ["data", "doublers_repaired", "exactly_gapless_nodes"], 12, "int"),
    ("V131_algebraic_closure", "algebra_root/V131_algebraic_closure/results/v131_algebraic_closure.json",
     ["data", "doublers_repaired", "M_node_min_gap_pi_4"], 2.0816681711721765e-17, "float"),
    ("V131_algebraic_closure", "algebra_root/V131_algebraic_closure/results/v131_algebraic_closure.json",
     ["data", "doublers_repaired", "Gamma_gap_pi_4"], 1.1102230246251514e-16, "float"),
    ("V131_algebraic_closure", "algebra_root/V131_algebraic_closure/results/v131_algebraic_closure.json",
     ["data", "loop_machinery_pi_4", "odd_loop_max_Fn"], 6.500849247751002e-15, "float"),
    ("V131_algebraic_closure", "algebra_root/V131_algebraic_closure/results/v131_algebraic_closure.json",
     ["data", "loop_machinery_pi_4", "even_decay_per_step"], 0.9780302704295719, "float"),
    ("V131_algebraic_closure", "algebra_root/V131_algebraic_closure/results/v131_algebraic_closure.json",
     ["data", "loop_machinery_pi_4", "even_crossing_first_n_below_1_over_16pi"], 208, "int"),
    # V196 cellule
    ("V196_cell_definition", "algebra_root/V196_cell_definition/results/v196_cell_definition.json",
     ["data", "content", "levels"], 36, "int"),
    ("V196_cell_definition", "algebra_root/V196_cell_definition/results/v196_cell_definition.json",
     ["data", "content", "trY"], 0.0, "float"),
    ("V196_cell_definition", "algebra_root/V196_cell_definition/results/v196_cell_definition.json",
     ["data", "content", "trY3"], 0.0, "float"),
    ("V196_cell_definition", "algebra_root/V196_cell_definition/results/v196_cell_definition.json",
     ["data", "content", "five_thirds"], 1.6666666666666665, "float"),
    ("V196_cell_definition", "algebra_root/V196_cell_definition/results/v196_cell_definition.json",
     ["data", "commutators", "unitarity"], 1.3322676295501878e-15, "float"),
    ("V196_cell_definition", "algebra_root/V196_cell_definition/results/v196_cell_definition.json",
     ["data", "commutators", "G_squared"], 0.0, "float"),
    ("V196_cell_definition", "algebra_root/V196_cell_definition/results/v196_cell_definition.json",
     ["data", "commutators", "G_U"], 0.0, "float"),
    ("V196_cell_definition", "algebra_root/V196_cell_definition/results/v196_cell_definition.json",
     ["data", "commutators", "G_45_max"], 0.0, "float"),
    ("V196_cell_definition", "algebra_root/V196_cell_definition/results/v196_cell_definition.json",
     ["data", "commutators", "spinor_block_diff"], 0.0, "float"),
    ("V196_cell_definition", "algebra_root/V196_cell_definition/results/v196_cell_definition.json",
     ["data", "full_cell_theorems", "pairing"], 8.881784197001252e-16, "float"),
    ("V196_cell_definition", "algebra_root/V196_cell_definition/results/v196_cell_definition.json",
     ["data", "full_cell_theorems", "det_phase"], 7.037488538967629e-17, "float"),
    ("V196_cell_definition", "algebra_root/V196_cell_definition/results/v196_cell_definition.json",
     ["data", "full_cell_theorems", "vacuum_sum"], 1.3322676295501878e-15, "float"),
    ("V196_cell_definition", "algebra_root/V196_cell_definition/results/v196_cell_definition.json",
     ["data", "bloch_factorisation_err", "M"], 3.412665739753481e-16, "float"),
    ("V196_cell_definition", "algebra_root/V196_cell_definition/results/v196_cell_definition.json",
     ["data", "bloch_factorisation_err", "GAMMA"], 6.661338156367404e-16, "float"),
    ("V196_cell_definition", "algebra_root/V196_cell_definition/results/v196_cell_definition.json",
     ["data", "bloch_factorisation_err", "R"], 2.7755575615628914e-16, "float"),
    # V202 selection d'angle
    ("V202_loop_angle_selection", "scales_loopfactor/V202_loop_angle_selection/results/v202_loop_angle_selection.json",
     ["data", "phase_classes", "classes"], 63, "int"),
    ("V202_loop_angle_selection", "scales_loopfactor/V202_loop_angle_selection/results/v202_loop_angle_selection.json",
     ["data", "phase_classes", "grouped_vs_census_error"], 8.569533971325427e-16, "float"),
    ("V202_loop_angle_selection", "scales_loopfactor/V202_loop_angle_selection/results/v202_loop_angle_selection.json",
     ["data", "structure", "pairing_pi_minus_eta_error"], 1.0516761073109393e-17, "float"),
    ("V202_loop_angle_selection", "scales_loopfactor/V202_loop_angle_selection/results/v202_loop_angle_selection.json",
     ["data", "structure", "period_error"], 3.0032400177848473e-16, "float"),
    ("V202_loop_angle_selection", "scales_loopfactor/V202_loop_angle_selection/results/v202_loop_angle_selection.json",
     ["data", "crossings", "n_roots_0_pi2"], 4, "int"),
    # AMENDEMENT consigne a l'inscription V555-V556 (relecture) : les
    # quatre croisements eta_star entrent a la legende fig5 du manuscrit
    ("V202_loop_angle_selection", "scales_loopfactor/V202_loop_angle_selection/results/v202_loop_angle_selection.json",
     ["data", "crossings", "eta_star"],
     [0.1981004295290223, 0.5778508619180092, 1.0048607861890555,
      1.3473565810237371], "list_float"),
    ("V202_loop_angle_selection", "scales_loopfactor/V202_loop_angle_selection/results/v202_loop_angle_selection.json",
     ["data", "crossings", "pi_pairs_in_(0,pi/2]"], 0, "int"),
    ("V202_loop_angle_selection", "scales_loopfactor/V202_loop_angle_selection/results/v202_loop_angle_selection.json",
     ["data", "selection", "nearest_crossing"], 0.1981004295290223, "float"),
    ("V202_loop_angle_selection", "scales_loopfactor/V202_loop_angle_selection/results/v202_loop_angle_selection.json",
     ["data", "selection", "angle_gap_g10_to_crossing"], 0.0018995704709777184, "float"),
    ("V202_loop_angle_selection", "scales_loopfactor/V202_loop_angle_selection/results/v202_loop_angle_selection.json",
     ["data", "named", "F10_at_g10"], 0.019186391026184756, "float"),
    ("V202_loop_angle_selection", "scales_loopfactor/V202_loop_angle_selection/results/v202_loop_angle_selection.json",
     ["data", "named", "F10_at_eta0"], 0.2433744036366277, "float"),
    ("V202_loop_angle_selection", "scales_loopfactor/V202_loop_angle_selection/results/v202_loop_angle_selection.json",
     ["data", "named", "deficit_vs_loop"], -0.03558679845178947, "float"),
    ("V202_loop_angle_selection", "scales_loopfactor/V202_loop_angle_selection/results/v202_loop_angle_selection.json",
     ["data", "named", "interference_deficit_ratio"], 0.9644132015482105, "float"),
    # V209 degenerescence
    ("V209_root_clock_degeneracy", "scales_loopfactor/V209_root_clock_degeneracy/results/v209_root_clock_degeneracy.json",
     ["data", "open_branch", "F_10_30dp"], 0.019186391026184593, "float"),
    ("V209_root_clock_degeneracy", "scales_loopfactor/V209_root_clock_degeneracy/results/v209_root_clock_degeneracy.json",
     ["data", "open_branch", "deficit"], 0.9644132015482024, "float"),
    ("V209_root_clock_degeneracy", "scales_loopfactor/V209_root_clock_degeneracy/results/v209_root_clock_degeneracy.json",
     ["data", "float64_crossings", "pi/2"], 102, "int"),
    ("V209_root_clock_degeneracy", "scales_loopfactor/V209_root_clock_degeneracy/results/v209_root_clock_degeneracy.json",
     ["data", "float64_crossings", "pi/4"], 208, "int"),
    # V251 tour de Gauss
    ("V251_gauged_two_particle_sector", "dynamics_spectrum/V251_gauged_two_particle_sector/results/v251_gauged_two_particle_sector.json",
     ["data", "tower", "eigenvalues"], [-32, -12, 4], "list_float"),
    ("V251_gauged_two_particle_sector", "dynamics_spectrum/V251_gauged_two_particle_sector/results/v251_gauged_two_particle_sector.json",
     ["data", "tower", "multiplicities"], {"-32": 32, "-12": 288, "4": 1120}, "dict_exact"),
    ("V251_gauged_two_particle_sector", "dynamics_spectrum/V251_gauged_two_particle_sector/results/v251_gauged_two_particle_sector.json",
     ["data", "tower", "integrality_defect"], 9.237055564881302e-14, "float"),
    ("V251_gauged_two_particle_sector", "dynamics_spectrum/V251_gauged_two_particle_sector/results/v251_gauged_two_particle_sector.json",
     ["data", "tower", "tl_gauss_comm"], 0.0, "float"),
    ("V251_gauged_two_particle_sector", "dynamics_spectrum/V251_gauged_two_particle_sector/results/v251_gauged_two_particle_sector.json",
     ["data", "tower", "c2_32"], 45.0, "float"),
    ("V251_gauged_two_particle_sector", "dynamics_spectrum/V251_gauged_two_particle_sector/results/v251_gauged_two_particle_sector.json",
     ["data", "tower", "c2_45"], 64.0, "float"),
    ("V251_gauged_two_particle_sector", "dynamics_spectrum/V251_gauged_two_particle_sector/results/v251_gauged_two_particle_sector.json",
     ["data", "tower", "c2_tot_per_sector", "-32.0"], 45.0, "float"),
    ("V251_gauged_two_particle_sector", "dynamics_spectrum/V251_gauged_two_particle_sector/results/v251_gauged_two_particle_sector.json",
     ["data", "tower", "c2_tot_per_sector", "-12.0"], 85.0, "float"),
    ("V251_gauged_two_particle_sector", "dynamics_spectrum/V251_gauged_two_particle_sector/results/v251_gauged_two_particle_sector.json",
     ["data", "tower", "c2_tot_per_sector", "4.0"], 117.0, "float"),
    ("V251_gauged_two_particle_sector", "dynamics_spectrum/V251_gauged_two_particle_sector/results/v251_gauged_two_particle_sector.json",
     ["data", "spectrum", "dim"], 1568, "int"),
    # V259 noyau vide
    ("V259_singlet_kernel_census", "dynamics_spectrum/V259_singlet_kernel_census/results/v259_singlet_kernel_census.json",
     ["data", "c2_spectrum", "kernel_dim"], 0, "int"),
    ("V259_singlet_kernel_census", "dynamics_spectrum/V259_singlet_kernel_census/results/v259_singlet_kernel_census.json",
     ["data", "c2_spectrum", "first_nonzero"], 44.99999999999993, "float"),
    # V269 module lien
    ("V269_dynamical_link_module", "gauged_layer/V269_dynamical_link_module/results/v269_dynamical_link_module.json",
     ["data", "lambda_210"], 96.0, "float"),
    ("V269_dynamical_link_module", "gauged_layer/V269_dynamical_link_module/results/v269_dynamical_link_module.json",
     ["data", "c2_adjoint"], 64.0, "float"),
    ("V269_dynamical_link_module", "gauged_layer/V269_dynamical_link_module/results/v269_dynamical_link_module.json",
     ["data", "sector_gram_defect"], 1.7763568394002505e-15, "float"),
    # V270 noyau neutre
    ("V270_neutral_composite_sector", "gauged_layer/V270_neutral_composite_sector/results/v270_neutral_composite_sector.json",
     ["data", "kernel_dim"], 6, "int"),
    ("V270_neutral_composite_sector", "gauged_layer/V270_neutral_composite_sector/results/v270_neutral_composite_sector.json",
     ["data", "next_eigenvalue_above_kernel"], 35.99999999999992, "float"),
    ("V270_neutral_composite_sector", "gauged_layer/V270_neutral_composite_sector/results/v270_neutral_composite_sector.json",
     ["data", "kernel_residual_max"], 2.103934600771746e-15, "float"),
    ("V270_neutral_composite_sector", "gauged_layer/V270_neutral_composite_sector/results/v270_neutral_composite_sector.json",
     ["data", "entropies_by_sector"], 3.80666248977032, "contains"),
    ("V270_neutral_composite_sector", "gauged_layer/V270_neutral_composite_sector/results/v270_neutral_composite_sector.json",
     ["data", "entropies_by_sector"], 5.3471075307174685, "contains"),
    # V271 dynamique figee
    ("V271_composite_dynamics", "gauged_layer/V271_composite_dynamics/results/v271_composite_dynamics.json",
     ["data", "casimir_alpha_measured"], 0.3000000000000001, "float"),
    ("V271_composite_dynamics", "gauged_layer/V271_composite_dynamics/results/v271_composite_dynamics.json",
     ["data", "casimir_identity_defect"], 1.7763568394002505e-14, "float"),
    ("V271_composite_dynamics", "gauged_layer/V271_composite_dynamics/results/v271_composite_dynamics.json",
     ["data", "gauss_defect"], 7.698474841966662e-14, "float"),
    ("V271_composite_dynamics", "gauged_layer/V271_composite_dynamics/results/v271_composite_dynamics.json",
     ["data", "kernel_H_channel_spectrum"], 19.199999999999996, "contains"),
    ("V271_composite_dynamics", "gauged_layer/V271_composite_dynamics/results/v271_composite_dynamics.json",
     ["data", "kernel_H_channel_spectrum"], 28.80000000000003, "contains"),
    # V272 chaine
    ("V272_dynamical_chain", "gauged_layer/V272_dynamical_chain/results/v272_dynamical_chain.json",
     ["data", "chain_kernel_dim"], 12, "int"),
    ("V272_dynamical_chain", "gauged_layer/V272_dynamical_chain/results/v272_dynamical_chain.json",
     ["data", "chain_gauss_defect"], 1.7599243851486652e-15, "float"),
    # V370 fuite nulle
    ("V370_singlet_leakage", "dynamics_spectrum/V370_singlet_leakage/results/v370_singlet_leakage.json",
     ["data", "B_eigs"], [-64.00000000000007, -63.99999999999999], "list_float"),
    ("V370_singlet_leakage", "dynamics_spectrum/V370_singlet_leakage/results/v370_singlet_leakage.json",
     ["data", "l_total"], 8.780863294571945e-14, "float"),
    ("V370_singlet_leakage", "dynamics_spectrum/V370_singlet_leakage/results/v370_singlet_leakage.json",
     ["data", "residue"], 0.0, "float"),
    # V372 tore
    ("V372_torus_singlet_tower_census", "dynamics_spectrum/V372_torus_singlet_tower_census/results/v372_torus_singlet_tower_census.json",
     ["data", "cluster_census", "ker_ell1"], 2, "int"),
    ("V372_torus_singlet_tower_census", "dynamics_spectrum/V372_torus_singlet_tower_census/results/v372_torus_singlet_tower_census.json",
     ["data", "cluster_census", "ker_ell2"], 6, "int"),
    ("V372_torus_singlet_tower_census", "dynamics_spectrum/V372_torus_singlet_tower_census/results/v372_torus_singlet_tower_census.json",
     ["data", "torus", "bonds"], 12, "int"),
    ("V372_torus_singlet_tower_census", "dynamics_spectrum/V372_torus_singlet_tower_census/results/v372_torus_singlet_tower_census.json",
     ["data", "torus", "adjacent_pairs"], 24, "int"),
    # V403 presentation A(5)
    ("V403_fifth_division_scaffold", "root_rebuild/V403_fifth_division_scaffold/results/v403_fifth_division_scaffold.json",
     ["data", "adjoint_table", "basis_rank"], 55, "int"),
    ("V403_fifth_division_scaffold", "root_rebuild/V403_fifth_division_scaffold/results/v403_fifth_division_scaffold.json",
     ["data", "adjoint_table", "antisym_defect_max"], 3.861916815434377e-16, "float"),
    # V418 factorisation tensorielle
    ("V418_icosahedral_tensor_extension_tribunal", "root_rebuild/V418_icosahedral_tensor_extension_tribunal/results/v418_icosahedral_tensor_extension_tribunal.json",
     ["data", "t0_iii_factor_devs", "C2rot_x_cartan0_bare"], 0.0, "float"),
    ("V418_icosahedral_tensor_extension_tribunal", "root_rebuild/V418_icosahedral_tensor_extension_tribunal/results/v418_icosahedral_tensor_extension_tribunal.json",
     ["data", "t0_iii_factor_devs", "C5rot_x_step@0.2_dressed"], 9.295854349305554e-16, "float"),
    ("V418_icosahedral_tensor_extension_tribunal", "root_rebuild/V418_icosahedral_tensor_extension_tribunal/results/v418_icosahedral_tensor_extension_tribunal.json",
     ["data", "t0_iii_factor_devs", "C3perm_x_step@fifth_twin_dressed"], 2.708290941765933e-16, "float"),
    ("V418_icosahedral_tensor_extension_tribunal", "root_rebuild/V418_icosahedral_tensor_extension_tribunal/results/v418_icosahedral_tensor_extension_tribunal.json",
     ["data", "t0_v", "burnside_rank"], 25, "int"),
    ("V418_icosahedral_tensor_extension_tribunal", "root_rebuild/V418_icosahedral_tensor_extension_tribunal/results/v418_icosahedral_tensor_extension_tribunal.json",
     ["data", "absence_census", "step_tensor_reconstruction_dev"], 0.0, "float"),
    # V534/V539/V548/V549 mots
    ("V534_mot_exponentiation", "root_rebuild/V534_mot_exponentiation/results/v534_mot_exponentiation.json",
     ["data", "t1", "mult10_factoriel_pred"], 0.016272321428571428, "float"),
    ("V534_mot_exponentiation", "root_rebuild/V534_mot_exponentiation/results/v534_mot_exponentiation.json",
     ["data", "t1", "mult10_certifie"], 55326, "int"),
    ("V534_mot_exponentiation", "root_rebuild/V534_mot_exponentiation/results/v534_mot_exponentiation.json",
     ["data", "t1", "facteur_ecart"], 3400006.6, "float"),
    ("V534_mot_exponentiation", "root_rebuild/V534_mot_exponentiation/results/v534_mot_exponentiation.json",
     ["data", "t1", "croissance_10racine"], 2.9805, "float"),
    ("V534_mot_exponentiation", "root_rebuild/V534_mot_exponentiation/results/v534_mot_exponentiation.json",
     ["data", "t1", "seuil_factoriel_10racine"], 0.6624, "float"),
    ("V539_mots_ensembles", "root_rebuild/V539_mots_ensembles/results/v539_mots_ensembles.json",
     ["data", "S_n", "8"], 6560, "int"),
    ("V539_mots_ensembles", "root_rebuild/V539_mots_ensembles/results/v539_mots_ensembles.json",
     ["data", "S_n", "9"], 19472, "int"),
    ("V539_mots_ensembles", "root_rebuild/V539_mots_ensembles/results/v539_mots_ensembles.json",
     ["data", "S_n", "10"], 55326, "int"),
    ("V539_mots_ensembles", "root_rebuild/V539_mots_ensembles/results/v539_mots_ensembles.json",
     ["data", "S_n", "12"], 419997, "int"),
    ("V539_mots_ensembles", "root_rebuild/V539_mots_ensembles/results/v539_mots_ensembles.json",
     ["data", "mots_n", "10"], 59049, "int"),
    ("V539_mots_ensembles", "root_rebuild/V539_mots_ensembles/results/v539_mots_ensembles.json",
     ["data", "mots_n", "12"], 531441, "int"),
    ("V539_mots_ensembles", "root_rebuild/V539_mots_ensembles/results/v539_mots_ensembles.json",
     ["data", "e2_mu"], 2.980526, "float"),
    ("V539_mots_ensembles", "root_rebuild/V539_mots_ensembles/results/v539_mots_ensembles.json",
     ["data", "e3", "E1"], 19.083148141885122, "float"),
    ("V539_mots_ensembles", "root_rebuild/V539_mots_ensembles/results/v539_mots_ensembles.json",
     ["data", "t1", "a_E"], 2.948805649363787, "float"),
    ("V548_factorielle_des_mots", "root_rebuild/V548_factorielle_des_mots/results/v548_factorielle_des_mots.json",
     ["data", "t1_grille_n_evalues"], 246, "int"),
    ("V548_factorielle_des_mots", "root_rebuild/V548_factorielle_des_mots/results/v548_factorielle_des_mots.json",
     ["data", "hits"], [], "empty_list"),
    ("V548_factorielle_des_mots", "root_rebuild/V548_factorielle_des_mots/results/v548_factorielle_des_mots.json",
     ["data", "e2_egf1", "delta"], 0.0, "float"),
    ("V549_compte_egal_barreau", "root_rebuild/V549_compte_egal_barreau/results/v549_compte_egal_barreau.json",
     ["data", "t1_comptes", "a_10"], 5556, "int"),
    ("V549_compte_egal_barreau", "root_rebuild/V549_compte_egal_barreau/results/v549_compte_egal_barreau.json",
     ["data", "t1_comptes", "b_10"], 5512, "int"),
    ("V549_compte_egal_barreau", "root_rebuild/V549_compte_egal_barreau/results/v549_compte_egal_barreau.json",
     ["data", "t1_comptes", "s_10"], 11064, "int"),
    ("V549_compte_egal_barreau", "root_rebuild/V549_compte_egal_barreau/results/v549_compte_egal_barreau.json",
     ["data", "t1_comptes", "g_10"], 6, "int"),
    # AMENDEMENT consigne a l'inscription V564-V565 (pli « measured
    # remainder » du manuscrit) : le datum exact et la table des
    # quotients entrent au paragraphe 8 ; officialite par exception
    # consignee (jsons sans champ pass global, precedent V534)
    ("V564_splitting_rationnel", "root_rebuild/V564_splitting_rationnel/results/v564_splitting_rationnel.json",
     ["c_requise_exacte"], 0.92406723429378017, "float"),
    ("V564_splitting_rationnel", "root_rebuild/V564_splitting_rationnel/results/v564_splitting_rationnel.json",
     ["ratio_exact"], "313/295", "str"),
    ("V565_quotients_lectures", "root_rebuild/V565_quotients_lectures/results/v565_quotients_lectures.json",
     ["n_paires"], 195625, "int"),
    ("V565_quotients_lectures", "root_rebuild/V565_quotients_lectures/results/v565_quotients_lectures.json",
     ["n_hits"], 8, "int"),
]

# jsons officiels dont l'officialite ne se lit pas au pass=true :
# V549 rouge booke de la vague precedente ; V534 json anterieur a la
# convention pass (amendement consigne a l'inscription, precedent V547).
PASS_EXCEPTIONS = {"V549_compte_egal_barreau", "V534_mot_exponentiation",
                   "V564_splitting_rationnel",
                   "V565_quotients_lectures"}

NUM_RE = re.compile(r"[-+]?\d+\.\d+(?:[eE][-+]?\d+)?|[-+]?\d+[eE][-+]?\d+")
LATEX_SCI_RE = re.compile(r"(\d+\.\d+)\s*\\times10\^?\{?(-?\d+)\}?")


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    return bool(ok)


def resolve(obj, tokens):
    cur = obj
    for t in tokens:
        if isinstance(t, int):
            if not isinstance(cur, list) or t >= len(cur):
                return None
            cur = cur[t]
        elif isinstance(cur, dict) and t in cur:
            cur = cur[t]
        else:
            return None
    return cur


def compare(kind, got, want):
    if got is None:
        return False, "champ absent"
    if kind == "float":
        if not isinstance(got, (int, float)) or isinstance(got, bool):
            return False, "type %s" % type(got).__name__
        if want == 0.0:
            return (abs(got) <= 1e-15), ""
        return (abs(got - want) <= 1e-9 * abs(want)), ""
    if kind == "int":
        return (got == want), ""
    if kind == "bool":
        return (got is want), ""
    if kind == "str":
        return (got == want), ""
    if kind == "list_float":
        if not isinstance(got, list) or len(got) != len(want):
            return False, "liste %s" % (got,)
        for g, w in zip(got, want):
            if w == 0.0:
                if abs(g) > 1e-15:
                    return False, "%s vs %s" % (got, want)
            elif abs(g - w) > 1e-9 * abs(w):
                return False, "%s vs %s" % (got, want)
        return True, ""
    if kind == "dict_exact":
        if not isinstance(got, dict):
            return False, "type %s" % type(got).__name__
        for k, w in want.items():
            if k not in got or got[k] != w:
                return False, "%s vs %s" % (got, want)
        return True, ""
    if kind == "count_types":
        if not isinstance(got, dict):
            return False, "type %s" % type(got).__name__
        compte = {}
        for v in got.values():
            t = v.get("type") if isinstance(v, dict) else None
            compte[t] = compte.get(t, 0) + 1
        return (compte == want), "compte %s" % compte
    if kind == "contains":
        if not isinstance(got, list):
            return False, "type %s" % type(got).__name__
        for g in got:
            if isinstance(g, (int, float)) and not isinstance(g, bool):
                if want == 0.0:
                    if abs(g) <= 1e-15:
                        return True, ""
                elif abs(g - want) <= 1e-9 * abs(want):
                    return True, ""
        return False, "%s ne contient pas %s" % (got, want)
    if kind == "empty_list":
        return (got == want), ""
    return False, "kind inconnu %s" % kind


def sig_digits(tok):
    s = tok.lstrip("+-")
    s = s.split("e")[0].split("E")[0]
    s = s.replace(".", "").lstrip("0")
    return len(s)


def dump(status):
    data["checks"] = checks
    data["status"] = status
    data["verdict"] = status
    data["smoke"] = SMOKE
    data["duree_s"] = round(time.time() - T0, 1)
    jn = os.path.join(HERE, "results",
                      "v554_certification_papier_exact%s.json"
                      % ("_smoke" if SMOKE else ""))
    os.makedirs(os.path.dirname(jn), exist_ok=True)
    with open(jn, "w") as f:
        json.dump(data, f, indent=1, ensure_ascii=False)
    log("ecrit %s" % jn)


def main():
    litteraux = LITTERAUX[:12] if SMOKE else LITTERAUX
    cache = {}
    manquants = []
    divergents = []
    non_officiels = []
    tableau = []
    for (exp, rel, tokens, want, kind) in litteraux:
        if rel not in cache:
            p = os.path.join(EXP, rel)
            if os.path.exists(p):
                try:
                    cache[rel] = json.load(open(p))
                except Exception as e:
                    cache[rel] = None
                    log("json illisible %s : %s" % (rel, e))
            else:
                cache[rel] = None
        d = cache[rel]
        champ = ".".join(str(t) for t in tokens)
        if d is None:
            manquants.append((exp, champ))
            tableau.append({"exp": exp, "champ": champ, "attendu": want,
                            "etat": "json absent"})
            continue
        officiel = d.get("pass") is True or exp in PASS_EXCEPTIONS
        if not officiel:
            non_officiels.append((exp, champ))
        got = resolve(d, tokens)
        ok, detail = compare(kind, got, want)
        if not ok:
            divergents.append((exp, champ, got, want, detail))
        tableau.append({"exp": exp, "champ": champ, "attendu": want,
                        "obtenu": got, "ok": ok, "officiel": officiel})
    data["t0_tableau"] = tableau
    data["n_litteraux"] = len(litteraux)

    # T0/E1 : tous les litteraux se resolvent dans un json present
    chk("T0/E1 : %d litteraux bookes resolus dans les jsons officiels ? "
        "%s" % (len(litteraux), "oui" if not manquants else manquants[:4]),
        not manquants)
    # T0/E2 : officialite (pass=true, exceptions consignees)
    chk("T0/E2 : chaque certificat est officiel (pass=true ; exception "
        "consignee V549 rouge booke) ? %s"
        % ("oui" if not non_officiels else non_officiels[:4]),
        not non_officiels)
    # T1 : valeurs identiques aux litteraux bookes
    chk("T1 : valeurs rejouees aux litteraux (float 1e-9 relatif, 0.0 a "
        "1e-15 absolu, int/bool/str exacts) ? %s"
        % ("oui" if not divergents else
           ["%s.%s" % (e, c) for e, c, _, _, _ in divergents[:4]]),
        not divergents)

    # T2 : tracabilite du manuscrit (garde E_false (3))
    hors_liste = []
    if SMOKE:
        data["t2_manuscrit"] = "NON-JUGE (smoke ; l'officiel tourne apres " \
                               "redaction du manuscrit, ordre consigne)"
    else:
        if not os.path.exists(MANUSCRIT):
            data["t2_manuscrit"] = "MANQUANT"
            hors_liste = ["<manuscrit absent>"]
        else:
            texte = open(MANUSCRIT, encoding="utf-8").read()
            # retirer le tableau de reproductibilite et les references
            corps = re.split(r"##\s+\d+\.\s+Reproducibility|"
                             r"##\s+References", texte)[0]
            bookees = []
            for (_, _, _, w, k) in LITTERAUX:
                if k in ("float", "int", "contains") and isinstance(
                        w, (int, float)) and not isinstance(w, bool):
                    bookees.append(float(w))
                elif k == "list_float":
                    bookees += [float(x) for x in w]
                elif k == "dict_exact":
                    bookees += [float(x) for x in w.values()]

            def in_list(val):
                return any(abs(val - w) <= 1e-9 * max(abs(w), 1e-300) or
                           abs(abs(val) - abs(w)) <= 1e-9 * max(abs(w), 1e-300)
                           for w in bookees)

            vus = []
            # notation scientifique LaTeX d'abord, puis decimaux bruts
            def sci_repl(m):
                mant, expo = m.group(1), int(m.group(2))
                if sig_digits(mant) >= 6:
                    vus.append(m.group(0))
                    if not in_list(float(mant) * 10.0 ** expo):
                        hors_liste.append(m.group(0))
                return " "
            corps = LATEX_SCI_RE.sub(sci_repl, corps)
            for m in NUM_RE.finditer(corps):
                tok = m.group(0)
                if sig_digits(tok) < 6:
                    continue
                vus.append(tok)
                if not in_list(float(tok)):
                    hors_liste.append(tok)
            data["t2_manuscrit"] = {"nombres_ge_6_chiffres": len(vus),
                                    "hors_liste": sorted(set(hors_liste))}
            chk("T2 : tout nombre >= 6 chiffres significatifs du manuscrit "
                "est dans la liste figee ? %s"
                % ("oui" if not hors_liste else sorted(set(hors_liste))[:6]),
                not hors_liste)

    # E_false bookées (attendu FAUX)
    chk("E_false (1) : un litteral de la liste ne se resout dans aucun "
        "json officiel ? %s (attendu FAUX)" % ("VRAI" if manquants else "FAUX"),
        not manquants)
    chk("E_false (2) : un certificat a bouge (absent, non officiel ou "
        "divergent) ? %s (attendu FAUX)"
        % ("VRAI" if (divergents or non_officiels) else "FAUX"),
        not (divergents or non_officiels))
    if not SMOKE:
        chk("E_false (3) : le manuscrit contient un nombre >= 6 chiffres "
            "hors liste ? %s (attendu FAUX)"
            % ("VRAI" if hors_liste else "FAUX"), not hors_liste)

    def allgreen_ok():
        return all(c["pass"] for c in checks)

    if SMOKE:
        status = "SMOKE-SANS-VERDICT"
    elif allgreen_ok():
        status = "CERTIFICATION-PAPIER-EXACT-VERT"
    else:
        status = "CERTIFICATION-DIVERGENTE"
    log("statut %s (gardes %d/%d)" % (status,
        sum(1 for c_ in checks if c_["pass"]), len(checks)))
    dump(status if (SMOKE or allgreen_ok()) else "T0-GARDE-ECHEC")
    return 0 if (SMOKE or allgreen_ok()) else 1


if __name__ == "__main__":
    sys.exit(main())
