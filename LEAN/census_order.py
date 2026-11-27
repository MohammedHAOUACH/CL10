#!/usr/bin/env python3
"""Accelerated certification of the ordering-selection and chirality facts that
back CL10/Openings.lean, on GPU 0 (cupy) + 32 CPU threads."""
import os, sys, json, time
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "0")
os.environ.setdefault("OMP_NUM_THREADS", "32")
sys.path.insert(0, "/home/yo/Desktop/code/CL10")
import numpy as np
from cl10 import clifford, engine as E
try:
    import cupy as cp
    cp.zeros(1)  # force context
    GPU = True
except Exception as e:
    cp = np; GPU = False
    sys.stderr.write("cupy fallback (%s)\n" % e)

T0 = time.time()
def log(m): print("[%6.1fs] %s" % (time.time() - T0, m), flush=True)

gens = [E.asnumpy(m).astype(np.complex128) for m in clifford.generators()]
planes = [1j * (gens[a] @ gens[b]) for a in range(10) for b in range(a + 1, 10)]  # 45
w32 = np.eye(32, dtype=np.complex128)
for a in range(10):
    w32 = w32 @ gens[a]
I32 = np.eye(32, dtype=np.complex128)

c4, s4 = np.cos(np.pi/4), np.sin(np.pi/4)
F4 = np.stack([c4*I32 - 1j*s4*T for T in planes])          # clock pi/4 factors
c2, s2 = 0.0, 1.0                                          # pi/2: F_k = -i T_k = h_a h_b
F2 = np.stack([-1j*T for T in planes])

F4g = cp.asarray(F4); F2g = cp.asarray(F2); wg = cp.asarray(w32); I32g = cp.asarray(I32)

def prod(base, order):
    P = base[order[0]].copy()
    for k in order[1:]:
        P = P @ base[k]
    return P

def err8(base, order):
    P = prod(base, order)
    P2 = P @ P; P4 = P2 @ P2; P8 = P4 @ P4
    return float(cp.abs(P8 - I32g).max()) if GPU else float(np.abs(P8 - I32).max())

def errw(base2, order):
    Ph = prod(base2, order)
    a = float(cp.abs(Ph - wg).max()) if GPU else float(np.abs(Ph - w32).max())
    b = float(cp.abs(Ph + wg).max()) if GPU else float(np.abs(Ph + w32).max())
    return min(a, b)

N_RAND = 4000
rng = np.random.default_rng(20261127)
fam = [("canonique", tuple(range(45)))]
fam += [("roll_%d" % r, tuple(int(x) for x in np.roll(np.arange(45), r))) for r in (1, 7, 23, 30)]
fam += [("renverse", tuple(range(44, -1, -1)))]
fam += [("melange_%d" % j, tuple(int(x) for x in rng.permutation(45))) for j in range(N_RAND)]
log("famille: %d ordres (%d melanges aleatoires)" % (len(fam), N_RAND))

B4 = F4g if GPU else F4
B2 = F2g if GPU else F2
res = [(name, err8(B4, o), errw(B2, o)) for (name, o) in fam]
closes = [r for r in res if r[1] < 1e-9]
noncanon = res[1:]
min_nc = min(r[1] for r in noncanon)
half_ok = all(r[2] < 1e-9 for r in res)
log("canonique: err8=%.3e errw=%.3e" % (res[0][1], res[0][2]))
log("fermetures ordre-8 a pi/4 : %d/%d -> %s" % (len(closes), len(res), [c[0] for c in closes]))
log("err8 non-canonique min = %.3e (canonique isole)" % min_nc)
log("U(pi/2)=+-w pour TOUS les ordres (insensibilite demi-angle) : %s" % half_ok)

# chirality: [w, U_clock] exact on certified generators (numpy, exact)
Uc = prod(F4, list(range(45)))
comm_w = float(np.abs(Uc @ w32 - w32 @ Uc).max())
log("[U_horloge, w] = %.3e (chiralite preservee exactement)" % comm_w)

# commuting-adjacency: canonical vs random (numpy, integer combinatorics)
def comm_adj(order):
    c = 0
    for i in range(44):
        P, Q = planes[order[i]], planes[order[i+1]]
        if np.abs(P @ Q - Q @ P).max() < 1e-9:
            c += 1
    return c
ca = [comm_adj(o) for (_n, o) in fam]
log("comm-adjacent canonique=%d ; aleatoires min=%d max=%d moy=%.2f"
    % (ca[0], min(ca[1:]), max(ca[1:]), float(np.mean(ca[1:]))))

summary = {
    "gpu": bool(GPU), "device": "GPU 0 (cupy)" if GPU else "numpy CPU",
    "threads": os.environ.get("OMP_NUM_THREADS"),
    "n_orderings": len(res), "n_random": N_RAND,
    "err8_canonique": res[0][1], "errw_canonique": res[0][2],
    "n_closures_pi4": len(closes), "closures": [c[0] for c in closes],
    "err8_noncanonique_min": float(min_nc), "half_angle_all_pm_w": bool(half_ok),
    "comm_w_clock": comm_w,
    "canon_commuting_adjacent": int(ca[0]),
    "comm_adj_random_min": int(min(ca[1:])), "comm_adj_random_max": int(max(ca[1:])),
    "comm_adj_random_mean": float(np.mean(ca[1:])),
}
with open("/tmp/gpu_openings.json", "w") as f:
    json.dump(summary, f, indent=2, ensure_ascii=False)
log("gpu=%s ; json -> /tmp/gpu_openings.json" % GPU)
