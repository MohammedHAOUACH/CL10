# Diagnostic jete (V457 smoke span) : Mfull ~= 0 ? invariance
# reelle ? Voie DIRECTE (tensordot explicite), independante de
# la voie B/einsum du script.
import os, sys, zipfile
import numpy as np
os.environ["CL10_BACKEND"] = "numpy"
ROOT = "/home/yo/Desktop/code/CL10"
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "archive", "experiments",
                                "gauged_layer", "V79_gauged_bond_layer"))
from cl10.paths import exp
from V79_gauged_bond_layer import (adjoint_link_operators,
                                   root_generators,
                                   structure_constants)

Ts = [np.asarray(t, dtype=np.complex128) for t in root_generators()]
f, k, a = structure_constants(Ts)
Ls = np.stack([np.asarray(l, dtype=np.complex128)
               for l in adjoint_link_operators(f)])
print("scale |L| max:", np.abs(Ls).max())

Z = zipfile.ZipFile(exp("V373_full_lattice_pair_string", "results",
                        "v373_channels_ell3.npz"))
metas = [float(x) for x in np.load(Z.open("metas.npy"))]
ch64 = [i for i, m in enumerate(metas) if m == 64.0]
print("ch64:", ch64)


def load(i):
    return np.load(Z.open("m%d.npy" % i))


u6 = load(6)
print("u6 shape", u6.shape, "norm", np.linalg.norm(u6))
for (ai, j) in [(22, 2), (0, 0), (7, 1), (44, 2)]:
    L = Ls[ai]
    Ou = np.moveaxis(np.tensordot(L, u6, axes=(1, j + 1)), 0, j + 1)
    nrm = np.linalg.norm(Ou)
    mvals = []
    for q in ch64:
        uq = load(q)
        mvals.append(np.vdot(uq, Ou))
    Mm = np.array(mvals)
    print("(a,j)=(%d,%d): ||Ou6||=%.4f  <u_q,Ou6> max=%.4e  values[:4]=%s"
          % (ai, j, nrm, np.abs(Mm).max(),
             np.array2string(Mm[:4], precision=4)))
# symetrie : <u_p, O u_q> == conj(<u_q, O u_p>) ? (O hermitienne)
up = load(5)
L = Ls[22]
Ou6 = np.moveaxis(np.tensordot(L, u6, axes=(1, 3)), 0, 3)
Ou5 = np.moveaxis(np.tensordot(L, up, axes=(1, 3)), 0, 3)
print("<u5,Ou6>=", np.vdot(up, Ou6), " conj(<u6,Ou5>)=",
      np.conj(np.vdot(u6, Ou5)))
print("||u6||^2=", np.vdot(u6, u6).real, " <u6,Ou6>=", np.vdot(u6, Ou6))
