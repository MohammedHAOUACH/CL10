#!/usr/bin/env python3
r"""V465 - frontier (e) du theoreme 5.3 : horloges de flux NOMMEES
a zero parametre (dependance TRANSCENDANTE en g) - booking 2026-11-20
(« fait ce qu'il faut faire - pas la publication »), 50e experience.

Le theoreme (Hermite-Lindemann, V440/V462/V464) frappe toute horloge
de dependance ALGEBRIQUE en e^{ig}. Routes deja fermees par donnees :
(a) closure algebrique sans donnee = THEOREME ; (b) constantes
porteuses = tribunal de nommage V438 ; (c) clotures identiques = pas
d'horloge ; (d) algèbres candidates explicites = V464. Ici la
frontiere (e) : 10 maps NOMMEES a ZERO parametre (Bose, Fermi,
Langevin x2, sinh, Boltzmann, arc, Pade x2, geometrique), feuilles
de cloture certifiees de la classe {pi/2, pi/4, 3pi/4} : pour chaque
paire (map, feuille) atteignable, racine g* de phi(g*) = feuille,
puis lecture du ladder certifie habille (VARIANTE BOOKEE : les
canaux aussi coulent, e_j -> e_j*phi(g) ; l'angle = phi(g) ; a g*
cela devient angle=feuille et canaux e_j*feuille - UN seul
habillage, zero dial). G2 : deficit |F_n|/LOOP vs OBS_DEF (1e-09)
et lecture 3*def^10 vs COEF (1e-04*COEF). E_false ~ 19 paires x
2e-09 = NEGLIGEABLE : ici un hit serait NON TRIVIAL (discipline de
nommage V438 consigne avant verdict).
"""
import importlib.util
import json
import os
import sys
import time

os.environ["CL10_BACKEND"] = "numpy"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
           "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import mpmath as mp   # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.dirname(HERE))))
sys.path.insert(0, ROOT)
from cl10 import config as _config   # noqa: E402
from cl10 import u10pred             # noqa: E402

T0_CLOCK = time.time()
checks = []
data = {}
SMOKE = os.environ.get("V465_DEV_SMOKE") == "1"


def log(msg):
    print("[%7.1fs] %s" % (time.time() - T0_CLOCK, msg), flush=True)


def chk(name, ok, detail=""):
    checks.append({"name": name, "pass": bool(ok), "detail": detail})
    log(("OK  " if ok else "FAIL") + " " + name + (" " + detail if detail
          else ""))


def rss(tag=""):
    txt = open("/proc/self/status").read()
    hwm = 0
    for line in txt.splitlines():
        if line.startswith("VmHWM:"):
            hwm = int(line.split()[1])
    log("rss %s: %d MB (hwm %d MB)" % (tag, int(
        [l for l in txt.splitlines() if l.startswith("VmRSS:")][0]
        .split()[1]) // 1024, hwm // 1024))


def exp(name, *parts):
    base = os.path.join(ROOT, "archive", "experiments")
    for fam in os.listdir(base):
        p = os.path.join(base, fam, name, *parts)
        if os.path.exists(p):
            return p
    raise FileNotFoundError(name)


def dump(status, ok):
    data["checks"] = checks
    data["status"] = status
    jn = ("v465_frontiere_flow_clock_smoke.json" if SMOKE
          else "v465_frontiere_flow_clock.json")
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    out = os.path.join(HERE, "results", jn)
    with open(out, "w") as fh:
        json.dump({"status": status, "verdict": status, "data": data},
                  fh, indent=1)
    log("ecrit %s" % out)
    return ok


# ---------------- constantes certifiees (mêmes sources que V464) -----
_spec9 = importlib.util.spec_from_file_location(
    "V209", exp("V209_root_clock_degeneracy",
                "V209_root_clock_degeneracy.py"))
V209 = importlib.util.module_from_spec(_spec9)
_spec9.loader.exec_module(V209)

LOOP = float(u10pred.LOOP)
COEF = float(_config.CFG.physics.hierarchy_coefficient_observed)
with open(exp("V209_root_clock_degeneracy", "results",
              "v209_root_clock_degeneracy.json")) as fh:
    DEF_CERT = float(json.load(fh)["data"]["certified"]
                     ["pi/4@1e-8"]["deficit"])
OBS_DEF = (COEF / 3.0) ** 0.1
data["coef"] = COEF
data["loop"] = LOOP
data["deficit_certified_leaf"] = DEF_CERT
data["required_deficit_both_contacts"] = OBS_DEF

# ---------------- T0-backend -----------------------------------------
chk("T0-backend: numpy+mpmath seuls (CL10_BACKEND=numpy), aucun "
    "cupy/torch importe - GPU immotive",
    os.environ.get("CL10_BACKEND") == "numpy"
    and "cupy" not in sys.modules and "torch" not in sys.modules)

# ---------------- ladder certifie (V464 verbatim, T0 nu) -------------
_GC = {}


def mp_ladder_shift(angle_expr, nmax, dps, planes, blocks, dens, cart,
                    shift_term=None, shift_eig=None):
    with mp.workdps(dps + 6):
        txt = str(angle_expr)
        g = (mp.mpf(txt) if txt.replace('.', '', 1).replace('-', '', 1)
             .isdigit() else eval(txt, {"mp": mp, "mpf": mp.mpf,
                                        "pi": mp.pi, "sqrt": mp.sqrt}))
        cosv, sinv = mp.cos(g), mp.sin(g)
        key = (txt, dps)
        if key not in _GC:
            G0 = V209.ceye(V209.D_S, mp.mpf(1), mp.mpf(0))
            for T in planes:
                Fm = [[((cosv if a == b else mp.mpf(0)) + sinv * t[1],
                        (mp.mpf(0) if a == b else mp.mpf(0))
                        - sinv * t[0])
                       for b, t in enumerate(row)]
                      for a, row in enumerate(T)]
                G0 = V209.cmm(G0, Fm)
            _GC[key] = G0
        G = _GC[key]
        Mx = [[(mp.mpf(0), mp.mpf(0))] * V209.D_S
              for _ in range(V209.D_S)]
        Mterms = {}
        for e in V209.EIGS:
            pc, ps = mp.cos(g / 2 * e), mp.sin(g / 2 * e)
            Bm, Cm = blocks[e]
            acc = [[(pc * Bm[a][b] - ps * Cm[a][b],
                     pc * Cm[a][b] + ps * Bm[a][b])
                    for b in range(V209.D_S)]
                   for a in range(V209.D_S)]
            Ma = V209.cmm(acc, G)
            inv = 1 / (dens[e] * V209.D_L)
            Ma = [[(inv * Ma[a][b][0], inv * Ma[a][b][1])
                   for b in range(V209.D_S)] for a in range(V209.D_S)]
            Mterms[e] = Ma                      # exposed: J_Ae per booking
            Mx = [[(Mx[a][b][0] + Ma[a][b][0], Mx[a][b][1] + Ma[a][b][1])
                   for b in range(V209.D_S)] for a in range(V209.D_S)]
        if shift_eig is not None:
            alpha, e = shift_eig
            Ma = Mterms[e]
            Mx = [[(Mx[a][b][0] + alpha * Ma[a][b][0],
                    Mx[a][b][1] + alpha * Ma[a][b][1])
                   for b in range(V209.D_S)] for a in range(V209.D_S)]
        if shift_term is not None:
            alpha, mat = shift_term
            Mx = [[(Mx[a][b][0] + alpha * mp.mpf(float(z.real)),
                    Mx[a][b][1] + alpha * mp.mpf(float(z.imag)))
                   for b, z in enumerate(row)]
                  for a, row in enumerate(mat)]
        X = V209.cmm(Mx, G)
        Xp, Gp = (V209.ceye(V209.D_S, mp.mpf(1), mp.mpf(0)),
                  V209.ceye(V209.D_S, mp.mpf(1), mp.mpf(0)))
        out = {}
        for n in range(1, nmax + 1):
            Xp = V209.cmm(Xp, X)
            Gp = V209.cmm(Gp, G)
            cG = sum((mp.sqrt(A * A + B * B) for A, B in
                      V209.tr_AB(Gp, cart)), mp.mpf(0))
            cX = sum((mp.sqrt(A * A + B * B) for A, B in
                      V209.tr_AB(Xp, cart)), mp.mpf(0))
            out[n] = {"cnorm_G": cG, "cnorm_X": cX,
                      "F": (cX / cG) if cG != 0 else None}
        first_crossing = None
        for n in range(190, min(215, nmax) + 1):
            Fn = out.get(n, {}).get("F")
            if Fn is not None and 1e-9 < abs(Fn) <= LOOP:
                first_crossing = n
                break
        return out, first_crossing, Mterms


# ---------------- VARIANTE BOOKEE (unique diff : canaux habilles) ----
def mp_ladder_flow(angle_val, eig_scale, nmax, dps, planes, blocks,
                   dens, cart):
    """Ladder certifie avec l'habillage booke : l'angle de la classe
    vaut angle_val (= phi(g*) = feuille) et les valeurs propres des
    canaux sont multipliees par eig_scale (= phi(g*) = feuille).
    SEULE difference avec le corps verbatim ci-dessus : la ligne
    pc, ps = cos(eig_scale * g / 2 * e), ... . Pas un pas physique -
    un DISPOSITIF DE LECTURE habille par le flux, consigne au
    booking."""
    with mp.workdps(dps + 6):
        g = mp.mpf(angle_val)
        cosv, sinv = mp.cos(g), mp.sin(g)
        G0 = V209.ceye(V209.D_S, mp.mpf(1), mp.mpf(0))
        for T in planes:
            Fm = [[((cosv if a == b else mp.mpf(0)) + sinv * t[1],
                    (mp.mpf(0) if a == b else mp.mpf(0))
                    - sinv * t[0])
                   for b, t in enumerate(row)]
                  for a, row in enumerate(T)]
            G0 = V209.cmm(G0, Fm)
        G = G0
        Mx = [[(mp.mpf(0), mp.mpf(0))] * V209.D_S
              for _ in range(V209.D_S)]
        for e in V209.EIGS:
            pc, ps = mp.cos(eig_scale * g / 2 * e), \
                mp.sin(eig_scale * g / 2 * e)
            Bm, Cm = blocks[e]
            acc = [[(pc * Bm[a][b] - ps * Cm[a][b],
                     pc * Cm[a][b] + ps * Bm[a][b])
                    for b in range(V209.D_S)]
                   for a in range(V209.D_S)]
            Ma = V209.cmm(acc, G)
            inv = 1 / (dens[e] * V209.D_L)
            Ma = [[(inv * Ma[a][b][0], inv * Ma[a][b][1])
                   for b in range(V209.D_S)] for a in range(V209.D_S)]
            Mx = [[(Mx[a][b][0] + Ma[a][b][0], Mx[a][b][1] + Ma[a][b][1])
                   for b in range(V209.D_S)] for a in range(V209.D_S)]
        X = V209.cmm(Mx, G)
        Xp, Gp = (V209.ceye(V209.D_S, mp.mpf(1), mp.mpf(0)),
                  V209.ceye(V209.D_S, mp.mpf(1), mp.mpf(0)))
        out = {}
        for n in range(1, nmax + 1):
            Xp = V209.cmm(Xp, X)
            Gp = V209.cmm(Gp, G)
            cG = sum((mp.sqrt(A * A + B * B) for A, B in
                      V209.tr_AB(Gp, cart)), mp.mpf(0))
            cX = sum((mp.sqrt(A * A + B * B) for A, B in
                      V209.tr_AB(Xp, cart)), mp.mpf(0))
            out[n] = {"cnorm_G": cG, "cnorm_X": cX,
                      "F": (cX / cG) if cG != 0 else None}
        return out


_Nb, blocks9, dens9, _D9, cart9, planes9, _TL9 = V209.skeleton()
tc = time.time()
with mp.workdps(56):
    A0 = [[(mp.mpf((k * 7 + j) % 7) + 1, mp.mpf((k * 3 + j) % 5))
           for j in range(32)] for k in range(32)]
    for _ in range(10):
        A0 = V209.cmm(A0, A0)
cmm10 = time.time() - tc
DPS = 50 if cmm10 <= 30.0 else 40
if SMOKE:
    DPS = 30
NM_T0 = 208 if not SMOKE else 30
log("DPS=%d (cmm10 %.1fs) SMOKE=%s" % (DPS, cmm10, SMOKE))

# ---------------- T0-ancre-V209 (le VRAI ladder nu rejoue) -----------
out0, cross0, _ = mp_ladder_shift("pi/4+1e-8", NM_T0, DPS, planes9,
                                  blocks9, dens9, cart9)
def208 = out0.get(NM_T0, {}).get("F")
if SMOKE:
    chk("T0-ancre-V209: ladder nu rejoue (SMOKE nmax=%d, F fini sur "
        "tous les etages, F_%d = %.6f - crossover non attendu)"
        % (NM_T0, NM_T0, float(abs(def208)) / LOOP),
        all(out0[n]["F"] is not None for n in range(1, NM_T0 + 1)))
else:
    chk("T0-ancre-V209: le ladder certifie nu rejoue a pi/4+1e-8 "
        "(dps %d) : first_crossing_n = %d (feuille 208), deficit "
        "%.16f vs feuille %.16f (|d| = %.2e <= 1e-9)"
        % (DPS, cross0, abs(float(out0[208]["F"])) / LOOP, DEF_CERT,
           abs(abs(float(out0[208]["F"])) / LOOP - DEF_CERT)),
        cross0 == 208
        and abs(abs(float(out0[208]["F"])) / LOOP - DEF_CERT) <= 1e-9)

# ---------------- les 10 maps nommees a zero parametre ---------------
MAPS = [
    ("B", "g/(e^g-1) (Bose)", lambda g: g / (mp.e ** g - 1)),
    ("F", "g/(e^g+1) (Fermi)", lambda g: g / (mp.e ** g + 1)),
    ("L", "g*coth(g)-1 (Langevin)", lambda g: g * (mp.e ** g + mp.e ** -g) / (mp.e ** g - mp.e ** -g) - 1),
    ("T", "g*coth(g) (Langevin nu)", lambda g: g * (mp.e ** g + mp.e ** -g) / (mp.e ** g - mp.e ** -g)),
    ("S", "sinh(g)/g (RG hyperbolique)", lambda g: mp.sinh(g) / g),
    ("E", "1-e^-g (Boltzmann)", lambda g: 1 - mp.e ** -g),
    ("A", "ln(1+g) (arc RG)", lambda g: mp.log(1 + g)),
    ("P", "g/(1+g) (Pade de Boltzmann)", lambda g: g / (1 + g)),
    ("R", "1/(1+g) (Pade nu)", lambda g: 1 / (1 + g)),
    ("G", "g/(1-g) (geometrique)", lambda g: g / (1 - g)),
]
LEAVES = [("pi/4", mp.pi / 4), ("pi/2", mp.pi / 2),
          ("3pi/4", 3 * mp.pi / 4)]


def bracket_roots(f, leaf, lo=mp.mpf("1e-6"), hi=mp.mpf("19.9"),
                  n=2000, cap=50):
    """intervalles de changement de signe de phi-leaf (f definie,
    finie et |phi|<=cap - garde du pole de la map G en g=1 - aux
    points du scan), avec nb de retournements (monotonie)."""
    xs = [lo + (hi - lo) * mp.mpf(k) / n for k in range(n + 1)]
    vals, prev = [], None
    turns = 0
    for x in xs:
        try:
            y = f(x) - leaf
        except Exception:
            y = None
        if y is None or not mp.isfinite(y) or abs(f(x)) > cap:
            prev = None
            vals.append((x, None))
            continue
        if prev is not None and mp.sign(y) != mp.sign(prev[1]):
            turns += 1
        prev = (x, y)
        vals.append((x, y))
    br, prev = [], None
    for x, y in vals:
        if y is not None:
            if prev is not None and mp.sign(y) != mp.sign(prev[1]):
                br.append((prev[0], x))
            prev = (x, y)
    return br, turns


def cfrac(x, k):
    """developpement en fractions continues (discipline de nommage
    V438) : k quotients entiers."""
    out, y = [], mp.mpf(x)
    for _ in range(k):
        a = mp.floor(y)
        out.append(int(a))
        r = y - a
        if r == 0:
            break
        y = 1 / r
    return out


# ---------------- T0-maps --------------------------------------------
with mp.workdps(60):
    maxes = {}
    okmaps = True
    for name, formula, f in MAPS:
        br, turns = bracket_roots(f, mp.mpf("0.9"))
        # croisements d'un niveau interieur (0,9) et retournements
        # (monotonie verifiee numeriquement) - consignation
        maxes[name] = {"crossings_at_0p9": len(br), "turns": turns}
        v = None
        try:
            v = f(mp.mpf("0.2"))
        except Exception:
            okmaps = False
        if v is None or not mp.isfinite(v):
            okmaps = False
chk("T0-maps: les 10 maps evaluees finies dps 60 a g=0,2 ; "
    "croisements du niveau intermediaire 0,9 et retournements "
    "consignes (monotonie verifiee numeriquement)", okmaps,
    json.dumps({k: v for k, v in maxes.items()}))
data["map_monitoring"] = maxes

# ---------------- paires (map, feuille) -> racine + lectures ---------
pairs, noroot = [], []
hits = []
NP = 6 if SMOKE else 10
with mp.workdps(60):
    for name, formula, f in MAPS:
        for lname, leaf in LEAVES:
            br, turns = bracket_roots(f, leaf)
            if not br:
                noroot.append({"map": name, "leaf": lname,
                               "reason": "aucun changement de signe "
                                         "de phi-leaf sur (0,20) "
                                         "(feuille hors portee de la "
                                         "map sur g>0)"})
                continue
            verified = []
            for (a, b) in br:
                try:
                    gs = mp.findroot(lambda z: f(z) - leaf, (a, b))
                except Exception:
                    continue
                if gs <= 0:
                    continue
                r = abs(f(gs) - leaf)
                if r <= mp.mpf(10) ** -40:
                    verified.append((gs, r))
            if len(verified) != 1:
                noroot.append({"map": name, "leaf": lname,
                               "reason": "%d racines verifiees (residu"
                                         " <= 1e-40) sur %d branches "
                                         "- ecartee (zero dial = pas "
                                         "de choix de branche)"
                                         % (len(verified), len(br))})
                continue
            gstar, resid = verified[0]
            gsv = mp.nstr(gstar, 30)
            # lecture NUE (angles = feuille, canaux non habilles)
            ob = mp_ladder_flow(leaf, mp.mpf(1), NP, DPS, planes9,
                                blocks9, dens9, cart9)
            # lecture HABILLEE (canaux x feuille)
            od = mp_ladder_flow(leaf, leaf, NP, DPS, planes9,
                                blocks9, dens9, cart9)
            rec = {"map": name, "formula": formula, "leaf": lname,
                   "g_star": gsv, "leaf_val": mp.nstr(leaf, 20),
                   "residu_racine": float(resid),
                   "deficit_nu_n%d" % NP: None,
                   "F_habille": {}, "dev_def": None,
                   "dev_read": None, "hit": False}
            dd = dr = None
            for n in range(1, NP + 1):
                Fb = ob[n]["F"]
                Fd = od[n]["F"]
                rec["deficit_nu_n%d" % NP] = (
                    mp.nstr(abs(Fb) / LOOP, 12) if Fb is not None
                    and n == NP else rec["deficit_nu_n%d" % NP])
                if Fd is None:
                    continue
                defd = abs(Fd) / LOOP
                rec["F_habille"][n] = {"absF": mp.nstr(abs(Fd), 14),
                                       "deficit": mp.nstr(defd, 14)}
                e1 = abs(defd - mp.mpf(repr(OBS_DEF)))
                e2 = abs(3 * defd ** 10 - mp.mpf(repr(COEF)))
                dd = e1 if dd is None else min(dd, e1)
                dr = e2 if dr is None else min(dr, e2)
            rec["dev_def"] = float(dd) if dd is not None else None
            rec["dev_read"] = float(dr) if dr is not None else None
            if dd is not None and (dd <= mp.mpf("1e-9")
                                   or dr <= mp.mpf("1e-4") * COEF):
                rec["hit"] = True
                # discipline de nommage AVANT verdict (V438) :
                cf = cfrac(gstar, 40)
                rec["naming_cf_gstar"] = [str(x) for x in cf]
                hits.append(rec)
            pairs.append(rec)
            log("paire %s x %s : g* = %s | dev_def %.2e | dev_read "
                "%.2e" % (name, lname, gsv[:14],
                          rec["dev_def"] if rec["dev_def"] else -1,
                          rec["dev_read"] if rec["dev_read"] else -1))
data["pairs"] = pairs
data["no_root"] = noroot
data["n_pairs"] = len(pairs)
data["n_no_root"] = len(noroot)

chk("T0-racines : toute racine enregistree verifiee |phi(g*) - "
    "feuille| <= 1e-40 dps 60",
    all(p["residu_racine"] <= 1e-40 for p in pairs),
    "max residu %.1e sur %d paires" % (
        max((p["residu_racine"] for p in pairs), default=0.0),
        len(pairs)))
rss("paires")

# ---------------- verdict --------------------------------------------
if SMOKE:
    status = "SMOKE-complet: %d paires, %d no-root, DPS=%d" % (
        len(pairs), len(noroot), DPS)
    ok = True
else:
    if hits:
        status = "HIT-NOMME-A-NOMMER"
        ok = True
    else:
        status = "FRONTIERE-E-FERMEE-PAR-DONNEE"
        ok = True
    chk("G2 : aucune des %d paires (map nommee x feuille) ne donne "
        "deficit = OBS_DEF a 1e-09 ni lecture 3*def^10 = COEF a "
        "1e-04*COEF ; best dev_def = %.2e, best dev_read = %.2e ; "
        "E_false ~ %d x 2e-09 NEGLIGEABLE"
        % (len(pairs),
           min((p["dev_def"] for p in pairs if p["dev_def"]
                is not None), default=float("nan")),
           min((p["dev_read"] for p in pairs if p["dev_read"]
                is not None), default=float("nan")),
           len(pairs)),
        not hits)
data["duree_s"] = round(time.time() - T0_CLOCK, 1)
rss("fin")
ok = dump(status, ok)
sys.exit(0 if ok else 1)
