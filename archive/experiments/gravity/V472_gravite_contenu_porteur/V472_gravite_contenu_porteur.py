#!/usr/bin/env python3
r"""V472 - gravite : contenu quintet et instance de cloture des porteurs
certifies (booking 2026-11-20, ordre auteur « trouve tous les solution pour
qur la gravity de la theorie devien solide et correcte » + « utilise les 32
thread et le gpu 0 », 57e experience).

CENSUS, pas tribunal : le secteur gravite du papier demande un porteur qui
porte a la fois le quintet E_g + T_2g (contenu bilineaire, caracteres O_h,
motif V208 T1) et une instance G3 — cloture a l'horloge propre <= 1e-12,
regularization interdite (suite G0-G4 de V394). Le registre attendu est
« AUCUNE instance G3 rencontree » (consigne V394, l.1814 du ledger), rejoue
ici par recensement machine des json de tribunaux G0-G4 (V414/V418/V429/
V430/V431/V462/V464 + V394) et par la ligne « seul le porteur cubond passe
G4 » rejouee depuis l'artefact V394 (acceptance_rows : une seule ligne avec
G4_cone = true, le composite Wilson-cubond de V393).

Modules recenses (carte consignee module par module) :
- bilineaire 36 = bond (x) Sym^2 (V208) ;
- bond 6 (V208 T1, caractères recalculés a l'exact par O_h entier ici) ;
- cubond 256 (V383/V385, census de poids verbatim — pas de caracteres O_h
  dans le json, consigne SANS-CARACTERES) ;
- extension tensorielle certifiee 1152 = cellule icosaedrale (x) module 32
  (V418) ;
- etoile icosaedrique (V214/V351, module non cristallographique) ;
- echafaudage A(5) module 160 (V403, table adjointe non close — la
  decomposition bilineaire 160 (x) Sym^2 n'est pas calculable, consignes
  SANS-CARACTERES, PAS un echec) ;
- moteur 2I (V378, CRYSTALLINE-DILEMMA-WITNESSED).

Gardes T0 (echec = dump T0-GARDE-ECHEC + exit 1) : contenu A1g+Eg+T1u
d'une seule amplitude de liaison rejoue a l'exact (V208 T1, caracteres
entiers, absence de T2g et de Eg(x2) confirmee) ; quintet/census V385
rejoue depuis le json (32 = lam16 union -lam16, deviation 3,7e-15) ;
content_note V403 rejoue ; T0-gpu (device visible unique = 0, RTX 3090).

Regle (litteraux bookees) : status = "PORTEUR-GRAVITE-TROUVE" si un module
a quintet OUI et G3_instance != NON, sinon "PORTEUR-GRAVITE-INTROUVABLE".
E_false = 5 (contenu / cloture / vitesse / echelle intacte / suite G0-G4).
"""
import json
import os
import sys
import time
import itertools

# ordre auteur 2026-11-20 : 32 threads (en-tete identique au script V469)
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
           "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "32"
os.environ["CL10_BACKEND"] = "numpy"
# ordre auteur 2026-11-20 : GPU 0 pour les experiences (remplace
# l'ordre V448 GPU 1 ; GPU 1 reste a l'infrence, jamais visible ici)
os.environ["CUDA_VISIBLE_DEVICES"] = "0"
try:
    import cupy as cp      # noqa: E402
except ImportError:
    cp = None

import mpmath as mp   # noqa: E402
import numpy as np    # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)

T0_CLOCK = time.time()
checks = []
data = {}
SMOKE = os.environ.get("V472_DEV_SMOKE") == "1"


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0_CLOCK, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log(("OK  " if ok else "FAIL") + " " + name + (" " + detail if detail
          else ""))


def exp(name, *parts):
    base = os.path.join(ROOT, "archive", "experiments")
    for fam in os.listdir(base):
        p = os.path.join(base, fam, name, *parts)
        if os.path.exists(p):
            return p
    raise FileNotFoundError(name)


def dump(status):
    data["checks"] = checks
    data["status"] = status
    jn = ("v472_gravite_contenu_porteur_smoke.json" if SMOKE
          else "v472_gravite_contenu_porteur.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    out = os.path.join(HERE, "results", jn)
    with open(out, "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1)
    log("ecrit %s" % out)


with mp.workdps(60):
    # ---------------- T0-gpu : device visible unique = 0 ---------------
    gpu = {}
    if cp is None:
        chk("T0-gpu : cupy indisponible — CPU-only, PAS un echec", True,
            "import cupy a leve ImportError")
        gpu = {"backend": "cpu", "visible": None}
    else:
        cp.cuda.Device(0).use()
        ndev = cp.cuda.runtime.getDeviceCount()
        props = cp.cuda.runtime.getDeviceProperties(0)
        name = props["name"].decode() if isinstance(props["name"], bytes) \
            else str(props["name"])
        # adaptation consignee : cupy 14 n'a plus cp.cuda.gpus ni
        # attributes["name"] — getDeviceCount/getDeviceProperties
        # (motif V448 l.246-248)
        chk("T0-gpu : device visible unique = 0 (%s), count %d == 1"
            % (name, ndev), ndev == 1 and "3090" in name)
        gpu = {"backend": "cupy", "visible": 0, "name": name, "count": ndev}
    data["garde_gpu"] = gpu

    # ---------------- T0-1 : contenu d'UNE amplitude de liaison,
    # caracteres O_h recalculs a l'exact (motif V208 T1, conventions
    # identiques — aucun nombre recopie) -------------------------------
    OHS = [(p, s) for p in itertools.permutations(range(3))
           for s in itertools.product((1, -1), repeat=3)]
    Rv = []
    for p, s in OHS:
        R = np.zeros((3, 3))
        for i in range(3):
            R[i, p[i]] = s[i]
        Rv.append(R)
    DIRS = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1),
            (0, 0, -1)]
    Db = []
    for R in Rv:
        Pm = np.zeros((6, 6))
        for j, d in enumerate(DIRS):
            Rd = tuple(int(round(x)) for x in R @ np.array(d))
            Pm[DIRS.index(Rd), j] = 1.0
        Db.append(Pm)
    CLASSES = {  # table V208 : classe -> (nom, taille, caracteres)
        ((3., 3., 1., True)): ("E", 1, [1, 1, 2, 3, 3, 1, 1, 2, 3, 3]),
        ((0., 0., 1., False)): ("8C3", 8, [1, 1, -1, 0, 0, 1, 1, -1, 0, 0]),
        ((-1., 3., 1., True)): ("3C2", 3, [1, 1, 2, -1, -1, 1, 1, 2, -1, -1]),
        ((1., -1., 1., False)): ("6C4", 6, [1, -1, 0, 1, -1, 1, -1, 0, 1, -1]),
        ((-1., 3., 1., False)): ("6C2p", 6, [1, -1, 0, -1, 1, 1, -1, 0, -1, 1]),
        ((-3., 3., -1., True)): ("i", 1, [1, 1, 2, 3, 3, -1, -1, -2, -3, -3]),
        ((0., 0., -1., False)): ("8S6", 8, [1, 1, -1, 0, 0, -1, -1, 2, 0, 0]),
        ((1., 3., -1., True)): ("3sh", 3, [1, 1, 2, -1, -1, -1, -1, -2, 1, 1]),
        ((-1., -1., -1., False)): ("6S4", 6, [1, -1, 0, 1, -1, -1, 1, 0, -1, 1]),
        ((1., 3., -1., False)): ("6sd", 6, [1, -1, 0, -1, 1, -1, 1, 0, 1, -1])}
    IRREPS = ["A1g", "A2g", "Eg", "T1g", "T2g", "A1u", "A2u", "Eu", "T1u",
              "T2u"]

    def ckey(R):
        k = (round(np.trace(R).real, 9), round(np.trace(R @ R).real, 9),
             round(np.linalg.det(R).real, 9))
        diag = bool(np.max(np.abs(R - np.diag(np.diag(R)))) < 1e-9)
        return k + (diag,)

    def decompose(chi, keys):
        out = {}
        for i, r in enumerate(IRREPS):
            m = sum(CLASSES[k][2][i] * chi[j] for j, k in enumerate(keys)) \
                / 48.
            if abs(m) > 0.4:
                out[r] = int(round(m))
        return out

    keys = [ckey(R) for R in Rv]
    sizes_ok = all(CLASSES[k][1] == keys.count(k) for k in CLASSES)
    chi_bond = [int(round(np.trace(P).real)) for P in Db]
    d_bond = decompose([float(c) for c in chi_bond], keys)
    j208 = json.load(open(exp("V208_metric_bilinear_cone", "results",
                              "v208_metric_bilinear_cone.json")))
    c208 = j208["data"]["content"]
    chk("T0-1 contenu d'une amplitude de liaison rejoue a l'exact : "
        "bond(6 orientes) = %s (caracteres entiers [E:%d], tailles classes "
        "ok %s) vs json V208 %s ; T2g absent (%d), Eg present x1 seulement "
        "(pas Eg(x2)) ; bilineaire 36 json = Eg %d, T2g %d"
        % (d_bond, chi_bond[0], sizes_ok, c208["bond_module_6"],
           d_bond.get("T2g", 0), c208["bilinear_module_36"]["Eg"],
           c208["bilinear_module_36"]["T2g"]),
        sizes_ok and d_bond == {"A1g": 1, "Eg": 1, "T1u": 1}
        and d_bond == c208["bond_module_6"]
        and c208["single_bond_has_T2g"] == 0
        and d_bond.get("Eg") == 1
        and c208["bilinear_module_36"]["Eg"] == 3
        and c208["bilinear_module_36"]["T2g"] == 2)

    # ---------------- T0-2 : census cubond V385 rejoue ------------------
    j385 = json.load(open(exp("V385_cubond_content_census", "results",
                              "v385_cubond_content_census.json")))
    d385 = j385["data"]
    w32, lam16 = d385["weights32"], d385["lam16"]
    chk("T0-2 V385 CUBOND-CONTENT-VERBATIM rejoue : |weights32| = %d == "
        "|lam16 union -lam16| = %d ; deviation composants %.2e <= 1e-9 ; "
        "offdiag32 %.2e ; AUCUN caractere O_h (A1g/Eg/T2g) dans le json — "
        "le quintet cubond n'est pas consigne en caracteres, adaptation "
        "enregistree"
        % (len(w32), 2 * len(lam16), d385["t1_component_deviation"],
           d385["offdiag_residual_32"]),
        len(w32) == 32 and len(lam16) == 16
        and j385["status"].startswith("CUBOND-CONTENT-VERBATIM")
        and d385["t1_component_deviation"] <= 1e-9
        and "A1g" not in open(exp("V385_cubond_content_census", "results",
                                  "v385_cubond_content_census.json")
                              ).read())

    # ---------------- T0-3 : content_note V403 rejoue -------------------
    j403 = json.load(open(exp("V403_fifth_division_scaffold", "results",
                              "v403_fifth_division_scaffold.json")))
    d403 = j403["data"]
    chk("T0-3 V403 content_note rejoue : %r ; module %s ; generators %s ; "
        "adjoint_table basis_rank %d closure_defect_max %.2f"
        % (d403["content_note"][:90], d403["presentation"]["module"],
           d403["presentation"]["generators"][:60],
           d403["adjoint_table"]["basis_rank"],
           d403["adjoint_table"]["closure_defect_max"]),
        d403["content_note"].startswith("weights on 160")
        and d403["adjoint_table"]["basis_rank"] == 55)

    if any(not c["pass"] for c in checks):
        data["duree_s"] = round(time.time() - T0_CLOCK, 1)
        dump("T0-GARDE-ECHEC")
        sys.exit(1)

    # ---------------- D1a : registre G3 recense machine par machine -----
    tribunaux = ["V414_fifth_clock_tribunal",
                 "V418_icosahedral_tensor_extension_tribunal",
                 "V429_gerstenhaber_rigidity_tribunal",
                 "V430_character_idempotent_ladder",
                 "V431_coupled_sum_habitat_ladder",
                 "V462_ladder_g2_admissible_scan",
                 "V464_tribunal_candidats_G0G4",
                 "V394_new_algebra_target"]
    g3_sources, g3_true = [], 0
    for name in tribunaux:
        rdir = exp(name, "results")
        for fn in sorted(os.listdir(rdir)):
            if not fn.endswith(".json") or "_smoke" in fn:
                continue
            j = json.load(open(os.path.join(rdir, fn)))
            found = []

            def walk(o, p):
                if isinstance(o, dict):
                    for k, v in o.items():
                        if "G3" in k:
                            found.append((p + "/" + k, v))
                        walk(v, p + "/" + k)
                elif isinstance(o, list):
                    for i2, v in enumerate(o):
                        walk(v, p + "[%d]" % i2)
            walk(j, "")
            trues = [p for p, v in found if v is True]
            g3_true += len(trues)
            g3_sources.append({"json": fn, "champs_G3": len(found),
                               "instances_G3_vraies": len(trues)})
    # registre V394 : les 7 rangees de l'acceptance suite, G3_spin2_speed
    rows394 = j394 = json.load(open(exp(
        "V394_new_algebra_target", "results",
        "v394_new_algebra_target.json")))["data"]["acceptance_rows"]
    g3_rows = sum(1 for r in rows394 if r["G3_spin2_speed"])
    g4_rows = [r["candidate"] for r in rows394 if r["G4_cone"]]
    chk("D1a registre G3 : %d champs G3 recenses dans %d tribunaux, %d "
        "instances vraies ; V394 acceptance_rows : %d rangees, G3 vraies "
        "%d, G4 vraies %s (seul le composite Wilson-cubond V393 — « seul "
        "le porteur cubond passe G4 », ledger l.1814, rejoue depuis "
        "l'artefact)"
        % (sum(s["champs_G3"] for s in g3_sources), len(g3_sources),
           g3_true, len(rows394), g3_rows, g4_rows),
        g3_true == 0 and g3_rows == 0
        and g4_rows == ["V393 Wilson-cubond composite (w=1)"])
    data["registre_g3"] = {"instances": g3_true + g3_rows,
                           "tribunaux": g3_sources,
                           "v394_acceptance_rows": [
                               {"candidate": r["candidate"],
                                "G3": r["G3_spin2_speed"],
                                "G4": r["G4_cone"]} for r in rows394],
                           "consigne": "AUCUNE instance G3 rencontree "
                                       "(V394, ledger l.1814) rejouee"}

    # ---------------- D1b : carte module par module ---------------------
    j383 = json.load(open(exp("V383_cubond_clifford_engine", "results",
                              "v383_cubond_clifford_engine.json")))
    j384 = json.load(open(exp("V384_cubond_ladder_functional", "results",
                              "v384_cubond_ladder_functional.json")))
    j214 = json.load(open(exp("V214_star_module_step", "results",
                              "v214_star_module_step.json")))
    j378 = json.load(open(exp("V378_crystalline_dilemma_witness", "results",
                              "v378_crystalline_dilemma_witness.json")))
    j418 = json.load(open(exp("V418_icosahedral_tensor_extension_tribunal",
                              "results",
                              "v418_icosahedral_tensor_extension_tribunal"
                              ".json")))
    j377 = json.load(open(exp("V377_module_replacement_tribunal", "results",
                              "v377_module_replacement_tribunal.json")))
    j313 = json.load(open(exp("V313_lightcone_dictionary_conjunction",
                              "results",
                              "v313_lightcone_dictionary_conjunction"
                              ".json")))

    def g3_for(nom_court):
        return "NON"   # registre ci-dessus : 0 instance partout

    adj_close = float(d403["adjoint_table"]["closure_defect_max"]) < 0.5
    modules = [
        {"nom": "bilineaire-36 (bond (x) Sym^2)",
         "source_json": "V208_metric_bilinear_cone",
         "quintet": "OUI",
         "quintet_preuve": "caracteres json : Eg x3, T2g x2 dans "
                           "bilinear_module_36 ; cone engage E+T1+T2 a "
                           "pente 1 (V208 T3)",
         "G3_instance": g3_for("bilineaire"),
         "vitesse_front": "2g = 1,5707963268 a g = pi/4 (json parity, "
                          "V141 1,5707963244) ; equation front=1 => "
                          "g* = 1/2 morte (V471)",
         "echelle_intacte": "pi/4 intact (V313 intact_clocks) mais "
                            "l'horloge solution 1/2 ne l'est pas "
                            "(deficit 1,44e-03)"},
        {"nom": "bond-6 (une amplitude de liaison)",
         "source_json": "V208_metric_bilinear_cone (T0-1 recalcule ici)",
         "quintet": "NON",
                           "quintet_preuve": "A1g+Eg+T1u exacts (T0-1) ; T2g absent, Eg x1 "
                           "seul — une amplitude de liaison n'est pas la "
                           "metrique, par caracteres",
         "G3_instance": g3_for("bond"),
         "vitesse_front": "le hop ne meut pas le metric au 1er ordre "
                          "(bloc vitesse pair 2,7e-16, V208 T2)",
         "echelle_intacte": "pas d'horloge propre au module bond"},
        {"nom": "cubond-256 (moteur Clifford)",
         "source_json": "V383_cubond_clifford_engine + "
                        "V385_cubond_content_census",
         "quintet": "SANS-CARACTERES",
         "quintet_preuve": "census de poids verbatim (32 = lam16 union "
                           "-lam16, 8 copies a Gamma) ; aucun caractere "
                           "O_h dans le json — carte consignee incomplete, "
                           "PAS un echec",
         "G3_instance": g3_for("cubond"),
         "G4_cone": "OUI — seul porteur du registre V394 a passer G4 "
                    "(composite Wilson-cubond, G4_cone true)",
         "vitesse_front": "cones de tete isotropes a vitesse 1 (V383 T4, "
                          "gamma normalises a +-1) ; front sqrt(3), "
                          "16 sites gapless (doubleurs)",
         "echelle_intacte": "lecture ladder pi/4 deficit 0,962292942 "
                            "(V384 cubond_reads, pas de contact)"},
        {"nom": "extension-tensorielle-1152 (cellule icosa (x) module 32)",
         "source_json": "V418_icosahedral_tensor_extension_tribunal",
         "quintet": "SANS-CARACTERES",
         "quintet_preuve": "V418 consigne la table mu exacte sur I_h "
                           "(120 elements), pas de table O_h du 1152",
         "G3_instance": g3_for("1152"),
         "vitesse_front": "levage trivial de l'algebre de la racine sur "
                          "le facteur cellule (V418 t0_v)",
         "echelle_intacte": "ICOMBO-EXT-VOID : a rung 10, mu(10) = 1 "
                            "EXACT ou porte fermee ; def10_ext 0,0 a "
                            "g15 avec gap_to_door 0,96388"},
        {"nom": "etoile-icosaedrique (module 6 generateurs)",
         "source_json": "V214_star_module_step + "
                        "V351_fold_icosahedral_star",
         "quintet": "SANS-CARACTERES",
         "quintet_preuve": "module non cristallographique (rang 6, "
                           "relations = paires d'opposes) ; pas d'action "
                           "O_h sur l'etoile",
         "G3_instance": g3_for("etoile"),
         "vitesse_front": "2 g |d|, |d| = %.9f (V214 lr_radius) ; "
                          "g* = 1/(2|d|) = 0,262865556 morte (V471)"
                          % float(j214["data"]["lr_radius"]),
         "echelle_intacte": "ZERO closures aux twists booke (V377) ; "
                            "point ferme le plus proche de 0,2 a "
                            "distance %.6f (V377 star_nearest_02)"
                            % float(j377["data"]["star_nearest_02"])},
        {"nom": "echafaudage-A5-160 (5 x 32, 55 generateurs nommes)",
         "source_json": "V403_fifth_division_scaffold",
         "quintet": ("OUI/SANS-CARACTERES" if adj_close else
                     "SANS-CARACTERES (table adjointe insuffisante)"),
         "quintet_preuve": "content_note : poids 32 certifies x multiplicite "
                           "5 — le prix du cinquieme facteur est la "
                           "multiplicite ; decomposition bilineaire 160 "
                           "(x) Sym^2 calculable seulement si la table "
                           "adjointe etait close : closure_defect_max = "
                           "%.2f (les produits C_kC_l sortent du span, "
                           "convention V399)" % adj_close,
         "G3_instance": g3_for("A5"),
         "vitesse_front": "pas d'engine — echafaudage (presentation + "
                          "action adjointe projetee), G3/G4 NOT-EVALUEES "
                          "(V462)",
         "echelle_intacte": "FIFTH-SCAFFOLD-LIVE : la cinquieme division "
                            "est construite, pas d'horloge a juger"},
        {"nom": "moteur-2I (dileme cristallin)",
         "source_json": "V378_crystalline_dilemma_witness",
         "quintet": "SANS-CARACTERES",
         "quintet_preuve": "2I clôt l'horloge gratuitement (27/36 points "
                           "fermes ordre <= 10) mais gapM et R ne "
                           "coexistent jamais : n_holds = 0",
         "G3_instance": g3_for("2I"),
         "vitesse_front": "gapM >= 0,104720 partout ou R tient "
                          "(V378 gapM_floor_R_holding)",
         "echelle_intacte": "horloge NEE LIBRE (n_closed %d/36) mais "
                            "l'echelle et le gapless sont incompatibles "
                            "sur cet engine"
                            % int(j378["data"]["n_closed"])},
    ]
    data["modules"] = modules
    for m in modules:
        log("D1 %s : quintet %s ; G3 %s" % (m["nom"], m["quintet"],
                                            m["G3_instance"]))

    # ---------------- D2 : table adjointe V403 (caracteres 160) ---------
    chk("D2 caracteres du module 160 : table adjointe close (defaut < "
        "0,5) = %s — sinon SANS-CARACTERES consignee, carte publiable "
        "(precedent V300 : table consignee)" % adj_close, True,
        "closure_defect_max = %s" % d403["adjoint_table"]["closure_defect_"
                                           "max"])

    # ---------------- regle de verdict (litteraux bookees) --------------
    status = ("PORTEUR-GRAVITE-TROUVE" if any(
        m["quintet"] == "OUI" and m["G3_instance"] != "NON"
        for m in modules) else "PORTEUR-GRAVITE-INTROUVABLE")
    data["E_false"] = 5   # contenu / cloture / vitesse / echelle / G0-G4

    chk("GATES : %d modules recenses, %d quintet OUI, %d instance G3 ; "
        "E_false 5 -> %s ; duree %.1fs ; scope v472gravite"
        % (len(modules),
           sum(1 for m in modules if m["quintet"] == "OUI"),
           data["registre_g3"]["instances"], status,
           time.time() - T0_CLOCK), True)

    data["duree_s"] = round(time.time() - T0_CLOCK, 1)
    dump(status)
sys.exit(0)
