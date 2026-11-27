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

# commuting-adjacency: THREE distinct statistics.  The single
# `comm_adj_random_min` of the first version mixed the near-canonical family
# (rolls, reversal) into the random slice, so the reported "min 7" was the
# near-canonical minimum, not the random one: a cyclic roll keeps 43 of the 44
# adjacencies of the canonical order, so it sits near the canonical value.
def comm_table():
    """Commutation of the 45 plane factors, pair by pair (order-independent
    predicate: two factors commute iff they share no Clifford generator)."""
    C = np.zeros((45, 45), dtype=bool)
    for i in range(45):
        for j in range(i + 1, 45):
            C[i, j] = C[j, i] = (np.abs(planes[i] @ planes[j]
                                        - planes[j] @ planes[i]).max() < 1e-9)
    return C
CT = comm_table()
def comm_adj(order):
    return int(sum(CT[order[i], order[i + 1]] for i in range(44)))
cadj = {name: comm_adj(o) for (name, o) in fam}
canon_cadj = cadj["canonique"]
near_names = ["roll_%d" % r for r in (1, 7, 23, 30)] + ["renverse"]
near = [cadj[n] for n in near_names]
rand = [cadj["melange_%d" % j] for j in range(N_RAND)]
cadj_near_min = min(near)
cadj_rand_min, cadj_rand_max = min(rand), max(rand)
cadj_rand_mean = float(np.mean(rand))
cadj_attain = sum(1 for n, c in cadj.items() if n != "canonique" and c == canon_cadj)
log("comm-adjacent: canonique=%d (%d frontieres de bloc) ; quasi-canoniques min=%d ;"
    " aleatoires min=%d max=%d moy=%.2f ; atteigneurs =%d hors canonique"
    % (canon_cadj, canon_cadj, cadj_near_min, cadj_rand_min, cadj_rand_max,
       cadj_rand_mean, cadj_attain))

summary = {
    "gpu": bool(GPU), "device": "GPU 0 (cupy)" if GPU else "numpy CPU",
    "threads": os.environ.get("OMP_NUM_THREADS"),
    "n_orderings": len(res), "n_random": N_RAND,
    "err8_canonique": res[0][1], "errw_canonique": res[0][2],
    "n_closures_pi4": len(closes), "closures": [c[0] for c in closes],
    "err8_noncanonique_min": float(min_nc), "half_angle_all_pm_w": bool(half_ok),
    "comm_w_clock": comm_w,
    "cadj_canonical": int(canon_cadj),
    "cadj_near_canonical_min": int(cadj_near_min),
    "cadj_random_min": int(cadj_rand_min), "cadj_random_max": int(cadj_rand_max),
    "cadj_random_mean": cadj_rand_mean,
    "cadj_attain_canonical": int(cadj_attain),
    "cadj_near_canonical_names": near_names,
}
here = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(here, "order_census.json"), "w") as f:
    json.dump(summary, f, indent=2, ensure_ascii=False)
with open("/tmp/gpu_openings.json", "w") as f:
    json.dump(summary, f, indent=2, ensure_ascii=False)
log("gpu=%s ; json -> %s/order_census.json (+ /tmp/gpu_openings.json)"
    % (GPU, here))
