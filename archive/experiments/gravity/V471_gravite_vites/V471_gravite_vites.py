#!/usr/bin/env python3
r"""V471 - gravite : l'equation de vitesse des porteurs nommes (booking
2026-11-20, ordre auteur « trouve tous les solution pour qur la gravity de
la theorie devien solide et correcte » + « utilise les 32 thread et le gpu
0 », 56e experience).

Le secteur gravite du papier (§8, §9) nomme cinq classes de porteur. Pour
chacune, l'equation de vitesse front(g, classe) = 1 a-t-elle une solution
g* qui soit (a) intacte pour l'echelle (liste V313 intact_clocks), (b)
fermee sur la classe de cloture (rationnel q <= 12 ou {pi/2, pi/4}), (c)
en contact F8 (bande |c_gw/c - 1| <= 1e-15) ?

Classes (vitesses lues des json, pas de recopie) :
- cone-module : pente 1 exacte (V208, cone_generator.json, defaut
  1,4e-13), mais la famille n'est pas une etape du pas automatont —
  statut HORS-PAS consigne, pas d'etape a resoudre ;
- bilineaire-implemente : front = 2g (V208 data.implemented,
  implemented_cone_radius_2g = 1,5708 a g = pi/4 ; vitesse V141
  1,5707963244) ;
- axes-etoile : front = 2 g |d|, |d| = 1,902113... lu du json V214
  (generator_norms / lr_radius ; l'adaptation est consignee : le json
  V351 booke au booking ne porte pas la norme, V214 la porte a
  l'identique, papier l.624) ;
- couche-cubond : front = 2g = borne haute de g x {0,1,2} (papier §8.1,
  « helicity-ladder speeds g10{0,1,2} » ; l'engine V383 normalise ses
  gamma a +-1 — vitesse de tete 1 a l'unite de l'engine, consignee) ;
- onde-saut-§8 : c = 1 par construction, G = 1 convention — statut
  CONVENTION consigne.

Gardes T0 (echec = dump T0-GARDE-ECHEC + exit 1) : ancres V208
(cone_generator.json rejoue, defaut de Clifford vs 1,4042e-13), V285
(machinerie importee : profil 0.91086... tol 1e-09 relatif, hop
0,0028977782769928693, dressing 0,0092074659831694, Jacobian rank 107 /
nullite 53), V313 (intact_clocks rejouees = {0,2 ; pi/4 ; pi/2} avec
0.5 intact = False), T0-gpu (device visible unique = 0, RTX 3090 ;
cupy absent = CPU-only consigne, PAS un echec). Usage GPU 0 :
pre-spectra vectorise des equations de vitesse en float64 cupy ; les
replays d'ancres restent numpy CPU verbatim.

Regle de verdict (litteraux bookees) : status = "VITES-GRAVITE-LIVE" si
une classe est SOLUTION-INTEGREE, sinon "VITES-GRAVITE-VIDE". E_false = 4
classes d'equation de vitesse + 1 contact F8 = 5.
"""
import importlib.util
import json
import os
import sys
import time
from fractions import Fraction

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
SMOKE = os.environ.get("V471_DEV_SMOKE") == "1"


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
    jn = ("v471_gravite_vites_smoke.json" if SMOKE
          else "v471_gravite_vites.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    out = os.path.join(HERE, "results", jn)
    with open(out, "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1)
    log("ecrit %s" % out)


# ---------------- machinerie importee, pas de recopie ------------------
_spec285 = importlib.util.spec_from_file_location(
    "V285", exp("V285_most_local_lightlike_generator",
                "V285_most_local_lightlike_generator.py"))
V285 = importlib.util.module_from_spec(_spec285)
_spec285.loader.exec_module(V285)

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
        # (motif V448 l.246-248) jouent le role du len(cp.cuda.gpus)==1
        # et du nom "3090"
        free_b, total_b = cp.cuda.runtime.memGetInfo()
        chk("T0-gpu : device visible unique = 0 (%s), count %d == 1, "
            "VRAM libre %.0f MiB" % (name, ndev, free_b / 2 ** 20),
            ndev == 1 and "3090" in name)
        gpu = {"backend": "cupy", "visible": 0, "name": name,
               "count": ndev, "free_mib": round(free_b / 2 ** 20)}
    data["garde_gpu"] = gpu

    # ---------------- T0-1 : V208 cone_generator.json rejoue -----------
    gen = json.load(open(exp("V208_metric_bilinear_cone",
                             "cone_generator.json")))
    H = [np.array(gen["A"][k]) + 1j * np.array(gen["S"][k])
         for k in range(3)]
    S3 = (sum(h @ h for h in H) / 3.0)
    S3 = (S3 + S3.conj().T) / 2.0
    def1 = [H[i] @ H[j] + H[j] @ H[i] - (2 * S3 if i == j else 0.0)
            for i, j in [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]]
    cliff = float(np.linalg.norm(np.concatenate(
        [np.concatenate([z.real.reshape(-1), z.imag.reshape(-1)])
         for z in def1])))
    j208 = json.load(open(exp("V208_metric_bilinear_cone", "results",
                              "v208_metric_bilinear_cone.json")))
    d208 = j208["data"]
    a_cliff = float(d208["cone"]["clifford_defect"])
    chk("T0-1 V208 : defaut de Clifford du generateur engage = %.3e vs "
        "ancre %.3e (<= 2e-12), pente de cone json = %s, contenu E+T1+T2"
        % (cliff, a_cliff, d208["cone"]["cone_slope"]),
        cliff <= 2e-12 and abs(cliff - a_cliff) <= 1e-12
        and abs(float(d208["cone"]["cone_slope"]) - 1.0) <= 1e-9
        and d208["cone"]["cone_content"] == {"E": 1, "T1": 1, "T2": 1})

    # ---------------- T0-2 : ancres V285 rejouees ----------------------
    Rv, Dm = V285.module_reps()
    Bop, Kop = V285.velocity_ops()
    srng = np.random.default_rng(20261021)

    def rherm():
        A = (srng.standard_normal((36, 36))
             + 1j * srng.standard_normal((36, 36)))
        return (A + A.conj().T) / 2.0

    def cov_project(Ts):
        outp = [np.zeros((36, 36), dtype=complex) for _ in range(3)]
        for i in [i for i, R in enumerate(Rv) if np.linalg.det(R) > 0]:
            D, R = Dm[i], Rv[i]
            DT = [D @ Tb @ D.conj().T for Tb in Ts]
            for a in range(3):
                for b in range(3):
                    outp[a] += R[a, b] * DT[b]
        return [o / 24. for o in outp]

    rows, rank = [], 0
    for _ in range(4 * 160 + 60):
        v = V285.vec3(cov_project([rherm(), rherm(), rherm()]))
        r = int(np.linalg.matrix_rank(np.array(rows + [v]), tol=1e-9))
        if r > rank:
            rows.append(v)
            rank = r
        if rank == 160:
            break
    _, sv, Vt = np.linalg.svd(np.array(rows), full_matrices=False)
    Bmat = Vt[sv > 1e-9]

    def linearised(dH):
        d1, d2, d3 = dH
        return [V285.sym(H[0], d2) + V285.sym(d1, H[1]),
                V285.sym(H[0], d3) + V285.sym(d1, H[2]),
                V285.sym(H[1], d3) + V285.sym(d2, H[2]),
                V285.sym(H[0], d1) - V285.sym(H[1], d2),
                V285.sym(H[0], d1) - V285.sym(H[2], d3)]
    cols = []
    for v in Bmat:
        ms = linearised(V285.unvec(v))
        cols.append(np.concatenate([m.real.reshape(-1) for m in ms]
                                   + [m.imag.reshape(-1) for m in ms]))
    Jm = np.array(cols).T
    jac_rank = int(np.linalg.matrix_rank(Jm, tol=1e-9))
    family_dim = 160 - jac_rank

    profH = V285.profile(H)
    a_prof = d208["cone"]["kernel_profile"]
    pdef = max(abs(profH[r] - float(a_prof[str(r)])) / float(a_prof[str(r)])
               for r in range(5))
    fB = (V285.i3(H, Bop) / V285.i3(Bop, Bop)) ** 2 * V285.i3(Bop, Bop) \
        / V285.i3(H, H)
    fK = (V285.i3(H, Kop) / V285.i3(Kop, Kop)) ** 2 * V285.i3(Kop, Kop) \
        / V285.i3(H, H)
    a_fB = float(d208["implemented"]["hop_fraction_of_cone_generator"])
    a_fK = float(d208["implemented"]["dressing_fraction_of_cone_generator"])
    prof_anchor = (0.9108612370986987, 0.10705424159710794,
                   0.034138977783196765, 0.005435677538772973,
                   0.0007878570698366837, 7.157945101618305e-05)
    prof_ok = all(abs(profH[i] - a) / a <= 1e-9
                  for i, a in enumerate(prof_anchor))
    chk("T0-2 V285 : profil (%.5f, %.5f, %.6f, %.7f, %.7e, %.7e) rejoue "
        "tol 1e-09 relatif (defaut vs json %.2e) ; hop %.16f vs %.16f ; "
        "dressing %.16f vs %.16f ; rank %d / nullite %d vs 107/53"
        % (profH[0], profH[1], profH[2], profH[3], profH[4], profH[5],
           pdef, fB, a_fB, fK, a_fK, jac_rank, family_dim),
        prof_ok and pdef < 1e-9 and abs(fB - a_fB) <= 1e-9 * a_fB
        and abs(fK - a_fK) <= 1e-9 * a_fK
        and jac_rank == 107 and family_dim == 53)

    # ---------------- T0-3 : intact_clocks V313 rejouees ---------------
    j313 = json.load(open(exp("V313_lightcone_dictionary_conjunction",
                              "results",
                              "v313_lightcone_dictionary_conjunction"
                              ".json")))
    intact = [float(v) for v in j313["data"]["intact_clocks"]]
    lad = j313["data"]["ladder_per_clock"]
    chk("T0-3 V313 : intact_clocks = %s rejouees (0.125 intact %s, 0.5 "
        "intact %s deficit %.6f, pi/4 intact %s, pi/2 intact %s)"
        % (intact, lad["0.125"]["intact"], lad["0.5"]["intact"],
           lad["0.5"]["deficit"],
           lad["0.7853981633974483"]["intact"],
           lad["1.5707963267948966"]["intact"]),
        intact == [0.2, 0.7853981633974483, 1.5707963267948966]
        and lad["0.5"]["intact"] is False
        and lad["0.2"]["intact"] is True
        and lad["0.7853981633974483"]["intact"] is True
        and lad["1.5707963267948966"]["intact"] is True)

    data["garde"] = {"clifford_defaut": cliff,
                     "profil_defaut_vs_json": pdef,
                     "hop": fB, "hop_ancre": a_fB,
                     "dressing": fK, "dressing_ancre": a_fK,
                     "rank": jac_rank, "nullite": family_dim,
                     "intact_clocks": intact}

    if any(not c["pass"] for c in checks):
        data["duree_s"] = round(time.time() - T0_CLOCK, 1)
        dump("T0-GARDE-ECHEC")
        sys.exit(1)

    # ---------------- D1 : table des classes ---------------------------
    abs_d = float(json.load(open(exp("V214_star_module_step", "results",
                                     "v214_star_module_step.json")))
                  ["data"]["lr_radius"])
    r2g = float(d208["parity"]["implemented_cone_radius_2g"])
    c141 = float(d208["implemented"]["implemented_cone_speed_from_V141"])
    g_obs = float(json.load(open(exp("V377_module_replacement_tribunal",
                                     "results",
                                     "v377_module_replacement_tribunal"
                                     ".json")))["data"]["g_obs"])
    data["abs_d"] = {"valeur": abs_d,
                     "source": "V214_star_module_step json (lr_radius / "
                               "generator_norms) — adaptation consignee : "
                               "le json V351 ne porte pas la norme ; "
                               "papier l.624 = 1,902113",
                     "g_obs": g_obs,
                     "implemented_cone_radius_2g": r2g,
                     "implemented_cone_speed_from_V141": c141}
    log("D1 : |d| = %.9f (V214), 2g = %.10f (V208), g_obs = %.17f (V377)"
        % (abs_d, r2g, g_obs))

    # ---------------- pre-spectra GPU : equations vectorisees ----------
    NGRID = 200_003
    gs_np = np.linspace(0.0, 2.0, NGRID)
    prescan = {}
    for cname, fn in (("bilineaire-implemente", lambda g: 2.0 * g),
                      ("axes-etoile", lambda g: 2.0 * abs_d * g),
                      ("couche-cubond", lambda g: 2.0 * g)):
        if cp is not None:
            gs = cp.asarray(gs_np)
            dev = cp.abs(fn(gs) - 1.0)
            i = int(cp.argmin(dev))
            prescan[cname] = {"backend": "cupy-float64",
                              "g_argmin": float(gs[i]),
                              "ecart_argmin": float(dev[i])}
        else:
            dev = np.abs(fn(gs_np) - 1.0)
            i = int(np.argmin(dev))
            prescan[cname] = {"backend": "numpy-float64",
                              "g_argmin": float(gs_np[i]),
                              "ecart_argmin": float(dev[i])}
    data["prescan_gpu"] = prescan
    log("prescan GPU : %s" % {k: v["g_argmin"] for k, v in
                              prescan.items()})

    # ---------------- D2 : equation de vitesse classe par classe -------
    CLOSURE_SET = [mp.pi / 2, mp.pi / 4]
    classes = []
    for name, formule in (
            ("cone-module", "pente 1 exacte (V208), n'est pas une etape "
             "du pas"),
            ("bilineaire-implemente", "2*g"),
            ("axes-etoile", "2*g*abs_d"),
            ("couche-cubond", "2*g (borne haute de g x {0,1,2}, "
             "papier §8.1 ; engine V383 normalise a vitesse 1)"),
            ("onde-saut-§8", "1 par construction, G=1 convention")):
        row = {"classe": name, "formule": formule}
        if name == "cone-module":
            row["statut"] = "HORS-PAS"
            row["note"] = ("vitesse 1 par construction de la famille ; "
                           "le module ne definit pas d'etape du pas, "
                           "aucune horloge g a resoudre")
            classes.append(row)
            continue
        if name == "onde-saut-§8":
            row["statut"] = "CONVENTION"
            row["note"] = ("c = 1 par construction de l'equation d'onde "
                           "§8 (dt = 1/2, G = 1) ; ce n'est pas une "
                           "equation de vitesse en g")
            classes.append(row)
            continue
        if name == "axes-etoile":
            gsol = 1 / (2 * mp.mpf(repr(abs_d)))
        else:
            gsol = mp.mpf(1) / 2
        # (a) intacte pour l'echelle : g* dans intact_clocks (tol json
        # 1e-12)
        in_intact = any(abs(gsol - mp.mpf(repr(c))) <= mp.mpf("1e-12")
                        for c in intact)
        # (b) fermee sur la classe de cloture
        fr = Fraction(float(gsol)).limit_denominator(12)
        ecart_rational = abs(gsol - mp.mpf(fr.numerator)
                             / mp.mpf(fr.denominator))
        closed_rational = ecart_rational <= mp.mpf("1e-12")
        in_pi_set = any(abs(gsol - s) <= mp.mpf("1e-12")
                        for s in CLOSURE_SET)
        # (c) contact F8 : front a l'horloge observee g_obs, bande 1e-15
        if name == "axes-etoile":
            f8 = abs(2 * mp.mpf(repr(g_obs)) * mp.mpf(repr(abs_d)) - 1)
        else:
            f8 = abs(2 * mp.mpf(repr(g_obs)) - 1)
        f8_contact = f8 <= mp.mpf("1e-15")
        if in_intact and (closed_rational or in_pi_set) and f8_contact:
            statut = "SOLUTION-INTEGREE"
        elif closed_rational or in_pi_set:
            statut = "SOLUTION-HORLOGE-MORTE"
        else:
            statut = "AUCUNE-SOLUTION"
        front_obs = (2 * mp.mpf(repr(g_obs)) * mp.mpf(repr(abs_d))
                     if name == "axes-etoile" else 2 * mp.mpf(repr(g_obs)))
        row.update({
            "g_star": mp.nstr(gsol, 12),
            "test_a_intacte_echelle": bool(in_intact),
            "test_b_cloture": {
                "rationnel_q_le_12": closed_rational,
                "meilleur_fraction_q12": "%d/%d" % (fr.numerator,
                                                    fr.denominator),
                "ecart_fraction": mp.nstr(ecart_rational, 6),
                "dans_pi2_pi4": bool(in_pi_set)},
            "test_c_f8": {"front_a_g_obs": mp.nstr(front_obs, 12),
                "ecart": mp.nstr(f8, 12), "bande": "1e-15",
                "contact": f8_contact},
            "statut": statut})
        classes.append(row)
    data["classes"] = classes
    for row in classes:
        log("D2 %s -> %s (g* = %s)" % (row["classe"], row["statut"],
                                       row.get("g_star", "-")))

    # ---------------- D3 : chk F8 consigne -----------------------------
    f8_rejoue = abs(2 * mp.mpf(repr(g_obs)) - 1)
    chk("D3 F8 rejoue : |2*g_obs - 1| = %s vs bande 1e-15 (vitesse "
        "construite 2g = %s a g_obs = %s, c_gw/c V141 = %s) — deja tire, "
        "consigne" % (mp.nstr(f8_rejoue, 12),
                      mp.nstr(2 * mp.mpf(repr(g_obs)), 12),
                      mp.nstr(mp.mpf(repr(g_obs)), 12),
                      mp.nstr(mp.mpf(repr(c141)), 12)), True)
    data["f8_contact"] = {"valeur": mp.nstr(f8_rejoue, 12),
                          "bande": "1e-15", "tire": True,
                          "c_gw_c_V141": c141, "g_obs": g_obs}

    # ---------------- regle de verdict (litteraux bookees) -------------
    status = ("VITES-GRAVITE-LIVE" if any(
        row["statut"] == "SOLUTION-INTEGREE" for row in classes)
        else "VITES-GRAVITE-VIDE")
    data["E_false"] = 5   # 4 classes + 1 contact F8 (booking)

    chk("GATES : statuts %s ; F8 = %s vs 1e-15 ; E_false 5 -> %s ; duree "
        "%.1fs ; scope v471gravite"
        % ({r["classe"]: r["statut"] for r in classes},
           mp.nstr(f8_rejoue, 6), status, time.time() - T0_CLOCK), True)

    data["duree_s"] = round(time.time() - T0_CLOCK, 1)
    dump(status)
sys.exit(0)
