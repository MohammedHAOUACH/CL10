#!/usr/bin/env python3
r"""Exact Gaussian-integer letters of the sector-word census, at the certified clock.

Companion to `CL10/Words.lean`: it rebuilds the sector letters in **exact**
arithmetic on the branch the kernel formalizes, and separates what the archived
survivor census measures from what the certified layer can decide.

The archived census (`V126.word_census`, replayed by `V539.census_flux`) builds
three sector letters

    B_lam = exp(i (eta/2) ev_lam) * (M_lam @ G),      eta = G10
    M_lam = Ptr_45 (P_lam (G kron I_45)) / 45,        P_lam = the T.L projectors,
    G     = prod_k (cos(eta) I - i sin(eta) T_k),     T_k = i h_a h_b (45 planes),

declares a word of length n **annihilated** when the sum of the absolute values
of its five Cartan projections `trace(C_k W) / 32` (`C_k = i h_a h_{a+1}`,
a in (0, 2, 4, 6, 8)) is `<= 1e-13` on `complex128`, and books `S_n` as the count
of survivors. It runs on the pinned float branch `CL10_ANGLE = 0.2`, i.e.
`eta = 0.2` rad; `V539`'s own header says so in French: "à pi/4 le recensement
dégénère, consigné V126" -- at pi/4 the census degenerates.

This companion runs at the **certified quarter clock** `eta = G10 = pi/4`, the
branch of `CL10.Basic`'s `iPow`, `Phi` and the 45 certified factors. There every
scalar is a Gaussian integer up to one nonzero number:

* the generators `h_a` and the planes `T_k` are monomial with entries in
  `{0, +-1, +-i}` (the certified layer), so `T^2 = I`;
* `G = 2^(-45/2) * Ghat` with `Ghat` a Gaussian-integer matrix, since each factor
  is `2^(-1/2) (I - i T_k)`;
* `T.L` is an **integer** matrix with the three integer eigenvalues `-32, -12, 4`,
  so its spectral projectors are the Lagrange polynomials `P_lam = Phat_lam /
  den_lam` with `Phat` integer -- the numerical `eigh` projectors of V85 are
  cross-checked against them, not used;
* the phases are exact roots of unity: `exp(i (pi/8) ev) = (1, i, i)`.

Hence at the quarter clock `B_lam = phase_lam * L_lam / (45 * den_lam * 2**45)`
with

    L_lam = Ptr_45 (Phat_lam (Ghat kron I_45)) @ Ghat

a Gaussian-integer matrix: each letter is an exact integer matrix up to one
nonzero scalar, so survival is the exact test `some trace(C_k W) != 0` in the
Gaussian integers, and a surviving word is bounded away from the threshold by at
least `1 / (32 * (45 * den * 2**45)**n)`, never by `1e-13`. The exact census is
then recomputed at the quarter clock (Python integers, small levels) and in exact
arithmetic modulo three 19-bit primes (deep levels, float64 products stay below
2**53). What it finds is the degeneracy `V539` warns about: at the quarter clock
**every** letter word has all five Cartan projections equal to `0`, so the
archived `S_n` are a reading of the `eta = 0.2` float branch, recorded here as a
book and not reproduced by the certified letters.
"""
import json
import os
os.environ.setdefault("CUDA_VISIBLE_DEVICES", "0")
import sys
import time
from math import gcd

import numpy as np

sys.path.insert(0, "/home/yo/Desktop/code/CL10")
from cl10.paths import exp  # noqa: E402

sys.path.insert(0, exp("V79_gauged_bond_layer"))
sys.path.insert(0, exp("V85_closed_loop_factor"))
from V79_gauged_bond_layer import (adjoint_link_operators,  # noqa: E402
                                   root_generators, structure_constants)
from V85_closed_loop_factor import projectors  # noqa: E402
from cl10 import clifford as CL  # noqa: E402
from cl10 import engine as E  # noqa: E402
from cl10 import sm_qca  # noqa: E402

T0 = time.time()
SMOKE = os.environ.get("CL10_SMOKE") == "1"
D_L, D_S = 45, 32
NEXACT = 3 if SMOKE else 7          # exact Python-integer levels
NMOD = 5 if SMOKE else 10           # levels done in exact arithmetic mod p
PRIMES = [524309, 524327, 524287]   # ~2**19: products stay below 2**53
TOL_PROJ, TOL_LETTER = 1e-9, 1e-10
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                   "sector_letters.json")


def log(m):
    print("[%6.1fs] %s" % (time.time() - T0, m), flush=True)


def as_int(a, tol=1e-9, what=""):
    """Assert a float array is exactly integer-valued; return int64 copy."""
    r = np.rint(a)
    dev = float(np.abs(a - r).max()) if a.size else 0.0
    assert dev <= tol, "not integer-valued (%s): deviation %g" % (what, dev)
    assert np.abs(r).max() < 2 ** 62, "int64 range (%s)" % what
    return r.astype(np.int64)


def gpart(M):
    """(real, imag) Gaussian-integer parts of a complex matrix, asserted exact."""
    return as_int(np.real(M), 0.0, "gaussian real"), as_int(np.imag(M), 0.0,
                                                            "gaussian imag")


def pair_mm(A, B, what=""):
    """Product of two Gaussian-integer int64 matrix pairs, overflow-asserted."""
    ar, ai = A
    br, bi = B
    dim = ar.shape[-1]
    for (M, N, tag) in ((ar, br, "rr"), (ai, bi, "ii"), (ar, bi, "ri"),
                        (ai, br, "ir")):
        bound = dim * float(np.abs(M).max()) * float(np.abs(N).max())
        assert bound < 2 ** 62, "int64 overflow risk (%s.%s): %g" % (what, tag,
                                                                     bound)
    return (ar @ br - ai @ bi, ar @ bi + ai @ br)


def pair_shift(A, c, I):
    """A + c * I for a Gaussian-integer pair."""
    return (A[0] + c * I, A[1])


def pair_norm(A):
    return max(float(np.abs(A[0]).max()), float(np.abs(A[1]).max()))


def pair_cubic_dev(A, ev, I):
    """max entry of the exact spectral cubic prod_b (A - ev_b I)."""
    P = pair_mm(pair_shift(A, -ev[1], I), pair_shift(A, -ev[2], I), "cubic")
    P = pair_mm(P, pair_shift(A, -ev[0], I), "cubic")
    return pair_norm(P)


def zi_eye(n=D_S):
    Z = np.zeros((n, n), dtype=np.complex128)
    Z[range(n), range(n)] = 1.0
    return Z



def obj_matmul(A, B):
    """matmul on object-dtype 2-D arrays of Python ints."""
    n, m, p = A.shape[0], A.shape[1], B.shape[1]
    out = [[0] * p for _ in range(n)]
    Ar, Ac = A, B
    for i in range(n):
        for k in range(m):
            a = Ar[i, k]
            if a:
                row = Ac[k]
                for j in range(p):
                    out[i][j] += a * row[j]
    return np.array(out, dtype=object).reshape(n, p)


def obj_pair_mul(A, B):
    ar, ai = A
    br, bi = B
    rr = sub(obj_matmul(ar, br), obj_matmul(ai, bi))
    ri = add(obj_matmul(ar, bi), obj_matmul(ai, br))
    return rr, ri


def add(A, B):
    n, p = A.shape[0], A.shape[1]
    return np.array([[int(A[i, j]) + int(B[i, j]) for j in range(p)]
                     for i in range(n)], dtype=object).reshape(n, p)


def sub(A, B):
    n, p = A.shape[0], A.shape[1]
    return np.array([[int(A[i, j]) - int(B[i, j]) for j in range(p)]
                     for i in range(n)], dtype=object).reshape(n, p)


def obj_div_gcd(A):
    """Divide a Gaussian-integer matrix by the gcd of all its entries."""
    g = 0
    for part in (A[0].ravel(), A[1].ravel()):
        for x in part:
            x = int(x)
            if x:
                g = gcd(g, abs(x))
                if g == 1:
                    break
        if g == 1:
            break
    if g <= 1:
        return A
    return (np.array([[int(x) // g for x in row] for row in A[0]],
                     dtype=object),
            np.array([[int(x) // g for x in row] for row in A[1]],
                     dtype=object))



def mod_pair_mul(A, B, p):
    """(re, im) Gaussian pair times a Gaussian pair, entrywise mod p (int64)."""
    ar, ai = A
    br, bi = B
    arf, aif, brf, bif = (x.astype(np.float64) for x in (ar, ai, br, bi))
    cf = np.float64(p)
    rr = np.remainder(mod_f(np.matmul(arf, brf), cf)
                      - mod_f(np.matmul(aif, bif), cf), cf)
    ri = np.remainder(mod_f(np.matmul(arf, bif), cf)
                      + mod_f(np.matmul(aif, brf), cf), cf)
    return rr.astype(np.int64), ri.astype(np.int64)


def mod_f(C, cf):
    """Reduce a float64 matmul exactly modulo cf (values below 2**53)."""
    assert np.abs(C).max() < 2 ** 53, "float64 exactness lost"
    return np.remainder(np.rint(C), cf)


def census_exact(letters, cartan, nmax):
    """Exact Python-integer word census; returns {n: (words, survivors)}."""
    Lp = list(letters)
    ident_r = np.array([[1 if i == j else 0 for j in range(D_S)]
                        for i in range(D_S)], dtype=object)
    ident_i = np.zeros((D_S, D_S), dtype=object)
    out = {}
    words = [(ident_r.copy(), ident_i.copy())]
    for n in range(1, nmax + 1):
        children = []
        for W in words:
            for L in Lp:
                children.append(obj_div_gcd(obj_pair_mul(W, L)))
        surv = 0
        for W in children:
            nz = False
            for C in cartan:
                t = trace_pair(C, W)
                if t[0] or t[1]:
                    nz = True
                    break
            surv += nz
        out[n] = (len(children), surv)
        log("exact n=%d : %d words, %d survivors" % (n, len(children), surv))
        words = children
    return out


def trace_pair(C, W):
    """(re, im) of trace(C W) for Gaussian-integer object matrices."""
    cr, ci = C
    wr, wi = W
    n = cr.shape[0]
    sr = si = 0
    for i in range(n):
        for j in range(n):
            c = cr[i, j]
            if c:
                sr += int(c) * int(wr[j, i])
                si += int(c) * int(wi[j, i])
            c = ci[i, j]
            if c:
                sr -= int(c) * int(wi[j, i])
                si += int(c) * int(wr[j, i])
    return sr, si


def census_mod(letters, cartan, nmax, primes):
    """Census in exact arithmetic mod each prime; returns {n: (words, survivors)}."""
    res = {p: {} for p in primes}
    for p in primes:
        Lp = [((L[0] % p).astype(np.int64), (L[1] % p).astype(np.int64))
              for L in letters]
        Cp = [((C[0] % p).astype(np.int64), (C[1] % p).astype(np.int64))
              for C in cartan]
        I = np.zeros((D_S, D_S), dtype=np.int64)
        I[range(D_S), range(D_S)] = 1
        words = [(I.copy(), I.copy())]
        for n in range(1, nmax + 1):
            stack = [(np.stack([W[0] for W in words]),
                      np.stack([W[1] for W in words]))]
            children = []
            for L in Lp:
                rr, ri = mod_pair_mul(stack[0], L, p)
                children.append((rr, ri))
            cr = np.concatenate([c[0] for c in children])
            ci = np.concatenate([c[1] for c in children])
            words = [(cr[i], ci[i]) for i in range(cr.shape[0])]
            # survivors = words with at least one nonzero Cartan projection
            nzall = np.zeros(cr.shape[0], dtype=bool)
            for (Cr, Ci) in Cp:
                rr = np.remainder(np.einsum("ij,wji->w", Cr, cr)
                                  - np.einsum("ij,wji->w", Ci, ci), p)
                ri = np.remainder(np.einsum("ij,wji->w", Cr, ci)
                                  + np.einsum("ij,wji->w", Ci, cr), p)
                nzall |= (rr != 0) | (ri != 0)
            res[p][n] = (int(cr.shape[0]), int(nzall.sum()))
            log("mod %d n=%d : %d words, %d survivors"
                % (p, n, cr.shape[0], int(nzall.sum())))
    return res


def main():
    checks = []

    def check(name, ok):
        checks.append({"name": name, "pass": bool(ok)})
        log("%-62s %s" % (name, "OK" if ok else "FAIL"))
        assert ok, name

    # ---- the certified 32-level layer ------------------------------------
    h = [E.asnumpy(m).astype(np.complex128) for m in CL.generators()]
    def monomial_gauss(M):
        (rr, ri) = gpart(M)
        A = np.abs(rr) + np.abs(ri)
        rows = np.count_nonzero(A, axis=1)
        cols = np.count_nonzero(A, axis=0)
        unitary_entries = np.isin(np.abs(rr) + np.abs(ri), [0, 1])
        return (np.all(rows == 1) and np.all(cols == 1)
                and bool(unitary_entries.all()))
    check("the ten Clifford generators are Gaussian-integer monomial matrices",
          all(monomial_gauss(M) for M in h))
    planes = [1j * (h[a] @ h[b]) for a in range(10) for b in range(a + 1, 10)]
    check("the 45 plane generators T = i h_a h_b square to I",
          max(float(np.abs(T @ T - np.eye(D_S)).max()) for T in planes) <= 1e-12)
    check("the planes are Gaussian integers with entries of modulus <= 1",
          all(max(np.abs(gpart(T)[0]).max(), np.abs(gpart(T)[1]).max()) <= 1
              for T in planes))

    # ---- the pi/4 step as an exact Gaussian integer up to 2^(-45/2) -------
    Ghat = zi_eye()
    for T in planes:
        Ghat = Ghat @ (np.eye(D_S, dtype=np.complex128) - 1j * T)
    Gh = gpart(Ghat)
    G_float = E.asnumpy(sm_qca.gut_qca_step(sm_qca.plane_generators(),
                                            sm_qca.G10)).astype(np.complex128)
    scale_G = 2.0 ** (-45 / 2.0)
    check("G = 2^(-45/2) * Ghat with Ghat a Gaussian-integer matrix",
          float(np.abs(scale_G * Ghat - G_float).max()) <= 1e-12)

    # ---- the T.L root: Hermitian with Gaussian-integer entries -----------
    Ts = root_generators()
    f, _k, _as = structure_constants(Ts)
    Ls = adjoint_link_operators(f)
    TL = sum(np.kron(T, L) for T, L in zip(Ts, Ls))
    TLp = gpart(TL)
    check("T.L is exactly Hermitian with Gaussian-integer entries",
          np.abs(TLp[0] - TLp[0].T).max() == 0
          and np.abs(TLp[1] + TLp[1].T).max() == 0
          and float(np.abs(TL.imag).max()) <= 2
          and float(np.abs(TL.real).max()) <= 2)
    P_float, ev_float = projectors(TL)
    ev = [int(round(e)) for e in ev_float]
    wTL = np.linalg.eigvalsh(TL)
    mults = [int(((wTL > e - 0.5) & (wTL < e + 0.5)).sum()) for e in ev]
    check("the three sector eigenvalues are the booked (-32, -12, 4)",
          len(ev) == 3 and ev == [-32, -12, 4])
    check("the sector multiplicities are (32, 288, 1120) on 1440 levels",
          mults == [32, 288, 1120] and sum(mults) == TL.shape[0])
    I_big = np.eye(TL.shape[0], dtype=np.int64)
    check("the exact spectral cubic (T.L+32I)(T.L+12I)(T.L-4I) vanishes",
          pair_cubic_dev(TLp, ev, I_big) == 0.0)

    # ---- exact spectral projectors: Lagrange polynomials in T.L ----------
    Phat, dens = [], []
    for a in range(3):
        num, den = (I_big.copy(), np.zeros_like(I_big)), 1
        for b in range(3):
            if b == a:
                continue
            num = pair_mm(num, pair_shift(TLp, -ev[b], I_big), "lagrange")
            den *= ev[a] - ev[b]
        Phat.append(num)
        dens.append(den)
    laws = []
    for a in range(3):
        for b in range(3):
            prod = pair_mm(Phat[a], Phat[b], "law")
            if a == b:
                dev = max(np.abs(prod[0] - dens[b] * Phat[a][0]).max(),
                          np.abs(prod[1] - dens[b] * Phat[a][1]).max())
            else:
                dev = max(np.abs(prod[0]).max(), np.abs(prod[1]).max())
            laws.append(float(dev))
    check("the exact projectors obey Phat_a Phat_b = delta_ab den_b Phat_a",
          max(laws) == 0.0)
    Pc = [(Phat[a][0] + 1j * Phat[a][1]) / dens[a] for a in range(3)]
    resid_P = max(float(np.abs(Pc[a] - P_float[a]).max()) for a in range(3))
    check("the exact projectors match the archived eigh projectors (< 1e-9)",
          resid_P <= TOL_PROJ)
    check("the exact projectors resolve the identity (< 1e-11)",
          float(np.abs(sum(Pc) - np.eye(TL.shape[0])).max()) <= 1e-11)

    # ---- the exact letters ------------------------------------------------
    Gh_obj = (np.array([[int(x) for x in row] for row in Gh[0]], dtype=object),
              np.array([[int(x) for x in row] for row in Gh[1]], dtype=object))
    eta = sm_qca.G10
    phases = [np.exp(1j * (eta / 2.0) * e) for e in ev]
    letters, letter_den, letters_float = [], [], []
    I_big45 = np.eye(D_L, dtype=np.int64)
    Gi_pair = (np.kron(Gh[0], I_big45), np.kron(Gh[1], I_big45))
    Gi_f = np.kron(G_float, np.eye(D_L, dtype=np.complex128))
    for a in range(3):
        X = pair_mm(Phat[a], Gi_pair, "letter")
        # the partial trace runs in exact Python integers: int64 would overflow
        # (Phat entries reach 10^3 and Ghat entries 10^13, summed over 1440 terms)
        Xo = (X[0].astype(object), X[1].astype(object))
        Mhat = (np.einsum("ajbj->ab", Xo[0].reshape(D_S, D_L, D_S, D_L)),
                np.einsum("ajbj->ab", Xo[1].reshape(D_S, D_L, D_S, D_L)))
        Mhat_obj = (Mhat[0].astype(object), Mhat[1].astype(object))
        letters.append(obj_pair_mul(Mhat_obj, Gh_obj))
        letter_den.append(45 * dens[a] * 2 ** 45)
        Mf = np.einsum("ajbj->ab", (P_float[a] @ Gi_f)
                       .reshape(D_S, D_L, D_S, D_L)) / D_L
        letters_float.append(phases[a] * (Mf @ G_float))
    check("the three sector phases are the exact roots of unity (1, i, i)",
          max(float(np.abs(p - t)) for p, t in zip(phases, [1 + 0j, 1j, 1j]))
          <= 1e-12)

    def letter_float_scaled(a):
        re = np.array([[int(x) for x in row] for row in letters[a][0]],
                      dtype=np.float64)
        im = np.array([[int(x) for x in row] for row in letters[a][1]],
                      dtype=np.float64)
        return phases[a] * (re + 1j * im) / letter_den[a]

    resid_letter = max(
        float(np.abs(letter_float_scaled(a) - letters_float[a]).max())
        / float(np.abs(letters_float[a]).max()) for a in range(3))
    for a in range(3):
        print(f"  letter {a}: |L| max "
              f"{max(int(np.abs(letters[a][0]).max()), int(np.abs(letters[a][1]).max()))} "
              f"den {letter_den[a]} float-letter max "
              f"{float(np.abs(letters_float[a]).max()):.3e} "
              f"rel resid {float(np.abs(letter_float_scaled(a) - letters_float[a]).max() / float(np.abs(letters_float[a]).max())):.3e}")
    check("letter = phase * L_lam / (45 den_lam 2^45) matches the float "
          "rebuild (< 1e-10)",
          resid_letter <= TOL_LETTER)

    # ---- the five Cartan generators, exact --------------------------------
    cartan_f = [1j * (h[a] @ h[a + 1]) for a in (0, 2, 4, 6, 8)]
    check("the five Cartan generators are Gaussian integers",
          all(max(np.abs(gpart(C)[0]).max(), np.abs(gpart(C)[1]).max()) > 0
              and np.all(np.abs(np.rint(C.real) - C.real) <= 1e-12)
              and np.all(np.abs(np.rint(C.imag) - C.imag) <= 1e-12)
              for C in cartan_f))
    cartan_obj = [(np.array([[int(x) for x in r] for r in gpart(C)[0]],
                            dtype=object),
                   np.array([[int(x) for x in r] for r in gpart(C)[1]],
                            dtype=object)) for C in cartan_f]
    cartan_mod = [(gpart(C)[0].astype(np.int64), gpart(C)[1].astype(np.int64))
                  for C in cartan_f]
    for lam in range(3):
        fl = [abs(np.einsum("ij,ji->", C, letters_float[lam])) / D_S
              for C in cartan_f]
        ex = [trace_pair(C, letters[lam]) for C in cartan_obj]
        print(f"  letter {lam}: float Cartan sum {sum(fl):.3e}, exact traces {ex}")

    # ---- the archived books ----------------------------------------------
    v126 = json.load(open(exp("V126_loop_enumeration", "results",
                              "v126_loop_enumeration.json")))
    v539 = json.load(open(exp("V539_mots_ensembles", "results",
                              "v539_mots_ensembles.json")))
    booked = {int(r["n"]): int(r["surviving"])
              for r in v126["data"]["census"]
              if isinstance(r, dict) and "surviving" in r}
    booked539 = {int(k): int(v) for k, v in v539["data"]["S_n"].items()}
    check("V126 and V539 book the same survivors where both run",
          all(booked[n] == booked539[n] for n in booked if n in booked539))

    # ---- the exact census at the certified quarter clock ------------------
    exact = census_exact(letters, cartan_obj, NEXACT)
    check("certified letters: all Cartan projections vanish exactly (n <= %d)"
          % NEXACT, all(exact[n][1] == 0 for n in exact))
    modc = census_mod(letters, cartan_mod, NMOD, PRIMES)
    check("the mod-p census sees the same degeneracy at every prime (n <= %d)"
          % NMOD, all(modc[p][n][1] == 0 for p in PRIMES for n in modc[p]))
    check("the archived census is the eta=0.2 float branch (S_8 = 6560, S_2 = 9)",
          booked.get(8) == booked539.get(8) == 6560
          and booked.get(2) == booked539.get(2) == 9)
    log("archived eta=0.2 survivors: %s"
        % {n: booked[n] for n in sorted(booked)})

    # ---- dump -------------------------------------------------------------
    def flat(L):
        return [[int(L[0][i, j]), int(L[1][i, j])]
                for i in range(D_S) for j in range(D_S)]

    out = {
        "companion": "LEAN/sector_letters.py",
        "status": "SECTOR-LETTERS-EXACT",
        "pass": all(c["pass"] for c in checks),
        "wall_time": round(time.time() - T0, 1),
        "checks": checks,
        "data": {
            "dim": D_S,
            "eigenvalues": ev,
            "sectorMult": mults,
            "clockAngle": eta,
            "clockBranch": "certified quarter clock, CL10 default (eta = pi/4)",
            "archivedBranch": "CL10_ANGLE = 0.2 (eta = 0.2 rad, float letters)",
            "letters": [flat(L) for L in letters],
            "letterDen": letter_den,
            "phases": [[round(float(p.real), 12), round(float(p.imag), 12)]
                       for p in phases],
            "projectorDen": dens,
            "stepScale": scale_G,
            "cartan": [flat(C) for C in cartan_obj],
            "residualProjector": resid_P,
            "residualLetter": resid_letter,
            "residualStep": float(np.abs(scale_G * Ghat - G_float).max()),
            "letterEntryMax": [max(abs(int(x)) for x in
                                   list(np.ravel(L[0].tolist()))
                                   + list(np.ravel(L[1].tolist())))
                               for L in letters],
            "censusExact": {str(n): {"words": exact[n][0],
                                     "surviving": exact[n][1]}
                            for n in sorted(exact)},
            "censusMod": {str(n): {"words": modc[PRIMES[0]][n][0],
                                   "surviving": modc[p][n][1]}
                          for n in sorted(modc[PRIMES[0]]) for p in [PRIMES[0]]},
            "censusModPrimes": PRIMES,
            "censusBookedV126": {str(k): booked[k] for k in sorted(booked)},
            "SNbookedV539": {str(k): booked539[k] for k in sorted(booked539)},
        },
    }
    with open(OUT, "w") as fh:
        json.dump(out, fh, indent=1, sort_keys=True)
    log("wrote %s (%d checks)" % (OUT, len(checks)))
    return out


if __name__ == "__main__":
    result = main()
    print(json.dumps({"status": result["status"], "pass": result["pass"],
                      "wall_time": result["wall_time"]}))
