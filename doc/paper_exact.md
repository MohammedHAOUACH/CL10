An exactly unitary Clifford quantum cellular automaton with $\mathrm{Spin}(10)$ content: anomaly cancellation, a frozen Gauss law, and a measured loop factor

**Mohammed Haouach**
*Independent researcher; correspondence: haouach.mohammed@gmail.com*

---

## Abstract

A quantum cellular automaton on a cubic lattice in three spatial dimensions: each cell carries the $36$-level module of the real Clifford algebra $\mathrm{Cl}(10,0)$ — the $32$-dimensional Dirac module plus two neutral singlet pairs — and is updated by one fixed order-eight product of $\mathrm{Spin}(10)$ plane rotations and swap-rotations. The ordering of the $45$ factors is an input of the model: a census of $299$ re-orderings destroys the order-eight closure in $220$ of them and preserves it in $79$, and no principle selects the canonical one. The structural identities are verified in exact integer or rational arithmetic where the algebra allows and at machine precision elsewhere, with every deviation printed: the step is unitary with $\det U = 1$; the eight anomaly coefficients of one Standard Model generation vanish; the hypercharge normalization $5/3$ is an exact trace ratio; the $32$ spinor levels are exactly $\pm$-paired, the mechanism being the real (Majorana) form forced by $\mathrm{Cl}(10,0) \simeq M_{32}(\mathbb R)$; and with one adjoint link per bond the local Gauss constraint closes as an operator identity with integer structure constants and exact Casimirs $45$ and $64$, but the composites it allows are born frozen at Casimir values, so the bond layer supplies kinematics, not forces. The traced bond weight is an exact cosine functional of the Wilson angle with $63$ even phase classes; the loop factor $1/(16\pi)$ is not derived from it — its deficit is named, not closed — and an exact block-spin decimation proves that no single-particle renormalization can produce it, internal angles adding, never dividing. Twelve exactly gapless doubler nodes are displayed, not removed, and no continuum limit is claimed.
**Keywords.** quantum cellular automaton; Clifford algebra $\mathrm{Cl}(10,0)$; $\mathrm{Spin}(10)$; anomaly cancellation; fermion doubling; lattice gauge theory; exactly unitary lattice dynamics

---

## 1. Introduction

Grand unification and discrete dynamics are two literatures that have grown separately. The first established, in the 1970s, that one generation of quarks and leptons fits exactly into the $\mathbf{16}$ spinor of $\mathrm{Spin}(10)$ [1–4], with the hypercharge normalization and the cancellation of all gauge and mixed anomalies following from the embedding [2,3]; Clifford-algebra formulations of the same structure are long-standing [5,6]. The second asks whether dynamics itself can be a finite, causal, unitary update: causal sets [7], lattice gauge theory [8,9], quantum cellular automata, lattice gases, and cellular-automaton computation [10–18], and the cellular-automaton interpretation of quantum mechanics [14,15]. What has been missing is a single object in which both hold simultaneously and exactly.

This paper presents such an object and keeps the claim deliberately narrow. A cubic lattice cell carries the $36$-level module of $\mathrm{Cl}(10,0)$ and is updated by one fixed product of internal rotations. The internal algebra is $\mathrm{Spin}(10)$, the matter module is the $\mathbf{16}$, and the update is exactly unitary with unit determinant. The lattice has three spatial dimensions and discrete time, and the claims are identities of this specified construction: the paper is an existence-and-identity result, and none of its numbers is a fit to experiment. The paper then does three things and only three things.

**(i) It states the exact theorems.** Unitarity and $\det U = 1$; the $\pm$ matter/antimatter spectral mirror with its mechanism (the real form of $\mathrm{Cl}(10,0)$, tabulated over all eleven signatures); the vanishing of all eight anomaly coefficients; the $5/3$ as a trace ratio; the exact closure of the local Gauss constraint of an adjoint bond layer, with exact Casimirs and an exact decomposition of the gauge-invariant content; the exact restriction of the composite Hamiltonian to the neutral kernel. Each is an identity of the construction, verified on the construction itself — in exact integer or rational arithmetic where the algebraic data are integers or rationals, at machine precision elsewhere — with the deviation printed.

**(ii) It measures one structural object inside the automaton.** The loop factor $1/(16\pi)$ is the scale-separating number of a lattice approach to the Standard Model; here the traced loop weight of the automaton's own link operator is shown to be an exact real cosine functional of the Wilson angle — $63$ even phase classes, period $\pi$, an exact $\eta \to \pi-\eta$ pairing — and the word sums that build it are enumerated exactly, with an exact decomposition over the three Casimir eigenspaces of the link. A real-space block-spin decimation then supplies an exact level-1 identity and a structural no-go: every exact single-particle renormalization of the automaton composes internal angles additively, so no loop factor can come from single-particle coarse-graining at any level. What the loop factor is, inside this construction, is a traced-word functional; what it would take to compute it from the root alone is named exactly and not achieved.

**(iii) It states the negatives.** The lattice spectrum doubles: twelve exactly gapless doubler nodes with chiral sum $-6$, the Nielsen–Ninomiya book displayed rather than hidden [19–21]; no Wilson, overlap, or domain-wall term is present in the construction [22–25], and no light chiral mode of the construction is known. The singlet phases that would carry mass scales are declared inputs. The numbers of nature that appear below — the mass ratio of Section 2, the baryon asymmetry of Section 4.2 — enter as declared inputs and never as derived outputs: no mass, mixing angle, or coupling of nature is computed here, and the phenomenological program of this construction is not developed.

The novelty claim is itemized with the prior work named for everything that is **not** new. The $\mathbf{16}$ kinematics, the $5/3$, and anomaly cancellation from Clifford algebras are due to [1–6]; Section 3's theorems are that algebra, and what is added is that the *same* module is the internal state of an exactly unitary automaton that updates it, with a fixed order-eight update whose quantization is proved (Section 4). The adjoint bond layer with an exact Gauss law is standard lattice gauge machinery [8,9,26,27]; what is measured here is its exact content on this module — the tower $32\oplus288\oplus1120$, the empty singlet kernel under a frozen gate, and the exactly frozen composites under a dynamical link. The cosine-functional structure of the traced loop weight and the additive-angle no-go are, to our knowledge, new statements about this class of automata.
The noncommutative-geometry reformulation of the same generation data [36–38] reaches the gauge and Higgs sector from a spectral triple rather than from an update; what this paper adds is the update — a fixed order-eight unitary product that carries the module and preserves the matter/antimatter split exactly.

It is a finite, causal, machine-checkable substrate on which a phenomenological program could be built without ever leaving certified identities — the declared singlet phases are where masses would enter — and Section 8 states exactly what such a program would have to supply.

A note on method, since every number is machine-checked. By *certified* we mean computed once by a numbered, publicly archived script, stored as a machine-readable artifact, and replayed against those artifacts by one certification script before submission (Appendix A); each check is pre-registered — its quantities and acceptance tests fixed before the run — and this paper reports the outcome. By *measured* we mean computed on the certified construction by such a script, not measured in a laboratory: the numbers of nature that appear below enter only as declared inputs. By *exact* we mean an identity of a structure whose data are integers or rationals — the anomaly bookkeeping, the trace normalization, the link algebra, the phase census — verified in exact arithmetic with zero deviation; where a deviation is printed instead it is the honest floor, quoted to four significant digits. This exact-arithmetic layer is additionally formalized in a proof assistant over the same certified integer data — $190$ theorems and lemmas, a green build, no admitted fact (Appendix A.2) — so the identities of Sections 3–6 are re-derived in a proof kernel rather than recomputed; the machine-precision statements remain archived measurements.

## 2. The construction

**The module.** Let $h_0,\dots,h_9$ be $32\times32$ real matrices realizing $\mathrm{Cl}(10,0)$: $h_a h_b + h_b h_a = 2\delta_{ab}$, with $h_a^\dagger = h_a$ and $h_a^{\mathsf T} = -h_a$. Such a representation exists because $\mathrm{Cl}(10,0) \simeq M_{32}(\mathbb{R})$ [5,28,29]. The $45$ products $T_{ab} = \tfrac{\mathrm i}{2}[h_a,h_b]$ ($a<b$) are the $\mathrm{Spin}(10)$ generators in the spinor representation; they are even in the $\mathbb Z_2$ grading and commute with the pseudoscalar $w = h_0\cdots h_9$, which splits the $32$ into the Weyl eigenspaces $\mathbf{16}\oplus\overline{\mathbf{16}}$.

**The step.** The internal update is a product over a fixed list of $45$ plane rotations,
$$U(g) \;=\; \prod_{a<b}^{\text{fixed order}} \exp\!\big(\mathrm i\, g\, \alpha_{ab}\, T_{ab}\big)\cdot(\text{swap stages}),$$
with the $45$ factors in one canonical order and $g$ a single real coupling (implemented value $g = 1/5$; the closed value $g = \pi/4$ of Theorem 6); the swap stages act on the eight sub-sites of the cell. The ordering is an input of the model, not a derived object; Section 4.3 shows it is not cosmetic — the census of $299$ re-orderings finds the order-eight closure destroyed in $220$ of them and preserved in $79$. The cell adds two neutral singlet pairs carrying two declared on-site phases; the phases are inputs of the model (they would carry mass scales in a phenomenological reading, and no such reading is used in this paper). The state space is complex; the real form of Section 4.2 is a property of the module's intertwiner, not of the state space. The on-site space is $\mathbb C^{288}$ per cell, $36$ levels on eight sub-sites.

**The transport.** One full cell step factorizes as a Kronecker product of a position permutation and the internal step, $M = P\otimes U^{6}$ at the level of the Bloch factorization, verified to $3.413\times10^{-16}$ on the step factor, $6.661\times10^{-16}$ on the band projector $\Gamma$, and $2.776\times10^{-16}$ on the dressing $R$ of the archived Bloch factorization. The permutation is a nearest-neighbour swap: the causal radius of the step is exactly one cell (Section 4.5).

**Inputs.** The model has five kinds of input: the module representation above, the canonical ordering of the $45$ factors, the stage weights $\alpha_{ab}$, the coupling $g$, and the two singlet phases — counting the $45$ weights individually, $48$ real parameters and one ordering. Everything else in this paper is derived from these or measured on them.

**What the exact layer fixes about mass.** Of the five kinds of input, the two singlet phases are the ones a mass reading would touch, and the exact layer pins their *carrier*: the certified charge table has exactly one field with vanishing hypercharge *and* trivial $\mathrm{SU}(3)$ and $\mathrm{SU}(2)$ representations — the singlet $(0,0,0,1)$ — so a gauge-invariant bare mass can only be written there, a fact decided in the proof kernel over the integer-lifted charge table (Appendix A.2). The mass operator of the implementation is the $0$-parameter $\mathbf{16}\times\mathbf{10}_{\rm Higgs}\times\overline{\mathbf{16}}\to\mathbf 1$, off-diagonal (a Dirac term, not Majorana) and coupling that inert singlet — the seesaw. The *value* stays input: the declared mass datum $125.20/118.00 = 313/295$ (input mass scales in GeV) is reproduced by none of the $6510$ candidate ratios built from natural pairs of the two declared phases and the ratio forms $r^{1/m}$ (best deviation $3.9\times10^{-3}$ relative), nor by the named candidate forms of the archived census (best $1.4\times10^{-4}$); the companion measurement is indexed in Appendix A.1.

**Conventions.** Three spatial dimensions and discrete time; angles in radians; the coupling $g$ is dimensionless; the lattice unit is the cell, and node momenta are quoted in units of $\pi/2$ (Section 4.4). Nothing in this paper fixes the lattice unit in physical terms.

## 3. The algebraic theorems: content, anomalies, normalization

**Theorem 1 (module and gauge content).** *The $45$ generators $T_{ab}$ close on $\mathfrak{so}(10)$ in the spinor representation; the pseudoscalar $w$ splits the $32$ into $\mathbf{16}\oplus\overline{\mathbf{16}}$; the $\mathbf{16}$ weights, under the standard $\mathrm{SU}(3)\times\mathrm{SU}(2)\times\mathrm U(1)$ embedding, are exactly the charges of one Standard Model generation.*

This is the Clifford bookkeeping of [1–6]; it is stated here because the automaton's internal state *is* this module, and the update preserves the split exactly: $[U,w]=0$ to $3.347\times10^{-16}$ at the closed clock and to the same bound at the implemented coupling.

**Theorem 2 (anomaly cancellation).** *All eight gauge and mixed anomaly coefficients of the $\mathbf{16}$ vanish.*
The check is of the perturbative triangle and mixed coefficients; the global $\mathrm{SU}(2)$ anomaly [39] is not addressed.

The coefficients are the cubic sums over the $\mathbf{16}$ charges fixed by the $\mathrm{SU}(5)$ embedding, with Dynkin indices $T(\mathbf 3)=T(\mathbf 2)=\tfrac12$. The charges are rationals of denominator at most $6$; evaluated in exact rational arithmetic on the archived charge table, every one of the eight coefficients is exactly $0$, and the float table agrees with the rational table to $2.2\times10^{-16}$:

**Table 1.** The eight anomaly coefficients of one $\mathbf{16}$, in exact rational arithmetic; the float charge table agrees to $2.2\times10^{-16}$, which is its rounding floor and not a physical anomaly. The five non-trivially checked coefficients are $\mathrm{SU}(3)^3$, $\mathrm{U}(1)^3$, $\mathrm{U}(1)\times\mathrm{SU}(3)^2$, $\mathrm{U}(1)\times\mathrm{SU}(2)^2$ and gravitation$^2\times\mathrm{U}(1)$; the other three vanish for representation reasons.

| coefficient | value (exact) |
|---|---|
| $\mathrm{SU}(3)^3$ | $0$ |
| $\mathrm{SU}(2)^3$ | $0$ |
| $\mathrm{U}(1)^3$ | $0$ (float floor $2.2\times10^{-16}$) |
| gravitation$^2$ $\times$ $\mathrm{U}(1)$ | $0$ |
| $\mathrm{U}(1)$ $\times$ $\mathrm{SU}(3)^2$ | $0$ |
| $\mathrm{U}(1)$ $\times$ $\mathrm{SU}(2)^2$ | $0$ |
| gravitation$^2$ $\times$ $\mathrm{SU}(2)$ | $0$ |
| gravitation$^2$ $\times$ $\mathrm{SU}(3)$ | $0$ |

The maximum absolute value over the eight, $2.220\times10^{-16}$, is the rounding floor of the float charge table: in exact rational arithmetic all eight coefficients are $0$. The cancellation is arithmetic, not a fit, and the $\mathrm{U}(1)^3$ residue is a float artifact, not a physical anomaly.

**Theorem 3 (the $5/3$).** *In the $\mathbf 5$ of $\mathrm{SU}(5)$ the hypercharge generator obeys $\mathrm{Tr}\,Y^2 = \tfrac56$ while the non-Abelian generators obey $\mathrm{Tr}\,T_aT_b = \tfrac12\delta_{ab}$; requiring one unified coupling gives $g_1^2/g'^2 = 5/3$.*

The trace ratio is computed on the module as $1.6666666666666665$; in exact rational arithmetic $\mathrm{Tr}\,Y^2 = \tfrac56$ over the $\mathbf 5$ and the ratio to $\tfrac12$ is exactly $5/3$. The same number re-derives from the cell's own combinatorics as the ratio $20/12$ of two counted orbit classes of the eight sub-sites, a consistency of the module with the cell that does not depend on the embedding.

## 4. The dynamical theorems

### 4.1 Unitarity and the unit determinant

**Theorem 4.** *For every $g$, $U U^\dagger = I$ and $\det U = 1$; the full cell step $M$ is unitary with $\det M = 1$.*

The machine statement: $|\det U - 1| = 1.898\times10^{-14}$ on the $32$-level internal step; the internal commutator deviation $1.332\times10^{-15}$; the cell-level determinant phase $7.037\times10^{-17}$ and the vanishing of the quasi-energy sum to $1.332\times10^{-15}$ on all $36$ levels. The unit determinant has a structural consequence measured on the construction: under any of $50$ traceless Hermitian perturbations $\exp(\mathrm i\epsilon A)\,U$, the trace of the generator sum grows with slope $32.000000000000114$ — the dimension of the module — and stays below $3.642\times10^{-14}$ over the scanned range: the zero-point $\sum_k\omega_k = \arg\det U$ is protected by $\mathrm{SU}(32)$, not tuned.

### 4.2 The spectral mirror and the real form

**Theorem 5 (matter/antimatter mirror).** *$U$ preserves the $\mathbf{16}$ and $\overline{\mathbf{16}}$ and its $32$ eigenphases are exactly $\pm$-paired; the $0$-point vanishes.*

At the closed clock the $32$ levels sit at the two algebraic values $\pm\pi/4$ ($10$ each) and $\pm3\pi/4$ ($6$ each) (Fig. 1); the pairing residual is $8.882\times10^{-16}$ and the zero-point $8.882\times10^{-16}$. The mirror holds for every $g$: the residual is $5.551\times10^{-16}$ at the closed clock and $1.776\times10^{-15}$ uniformly in $g$.

The mechanism is the real form. The intertwiner between the $32$-dimensional module and its conjugate is unique (nullity $1$, rank $32$); it satisfies $Q h_a Q^\dagger = h_a^{*}$ to $9.991\times10^{-16}$ for the ten generators, $Q T_{ab} Q^\dagger = -T_{ab}^{*}$ to $1.471\times10^{-15}$ for the $45$, and it commutes with the step to $7.387\times10^{-16}$. The associated antiunitary $\mathcal J$ has $\mathcal J^2 = +1$: the module is of real (Majorana) type [30]. This is the content of $\mathrm{Cl}(10,0)\simeq M_{32}(\mathbb R)$: $\mathrm{Spin}(10)$ lands in $\mathrm{SO}(32)$, and a real form of $\mathrm{U}(32)$ carries no CP-odd invariant — measured directly, the maximal CP-odd phase combination over two- and three-rotation products is $2.029\times10^{-17}$ and $8.882\times10^{-16}$.

**Table 2.** Frobenius–Schur type of the $32$-dimensional module over all eleven signatures $p+q=10$ [28,29,31].

| signature | $p-q \bmod 8$ | type |
|---|---|---|
| $\mathrm{Cl}(10,0)$ | $2$ | real |
| $\mathrm{Cl}(9,1)$ | $0$ | real |
| $\mathrm{Cl}(8,2)$ | $6$ | quaternionic |
| $\mathrm{Cl}(7,3)$ | $4$ | quaternionic |
| $\mathrm{Cl}(6,4)$ | $2$ | real |
| $\mathrm{Cl}(5,5)$ | $0$ | real |
| $\mathrm{Cl}(4,6)$ | $6$ | quaternionic |
| $\mathrm{Cl}(3,7)$ | $4$ | quaternionic |
| $\mathrm{Cl}(2,8)$ | $2$ | real |
| $\mathrm{Cl}(1,9)$ | $0$ | real |
| $\mathrm{Cl}(0,10)$ | $6$ | quaternionic |

Six signatures are real and five quaternionic, the type being periodic in $p-q \bmod 8$ [28,29]. The choice $\mathrm{Cl}(10,0)$ is an input of the construction, justified by a compatibility rather than by a uniqueness theorem: it is the signature whose certified generators realize the real form of Theorem 5 while the complex $\mathbf{32}$ splits under $\mathrm{Spin}(10)$ into the $\mathbf{16}\oplus\overline{\mathbf{16}}$ that carries the embedding of Theorem 1. The absence of a CP phase is therefore a theorem of the signature, not an assumption — and it is also a limitation: the construction as stated cannot host a physical CKM phase without leaving the real form.

**The measured CP bookkeeping.** Two numbers attached to this limitation are derivable or pinned. The *count* of CP phases is derived: a full-rank $n_L \times n_N$ Yukawa carries $(n_L-1)(n_N-1)$ rephasing-invariant phases, one for the two-flavor sector with two heavy $N$ and two for three light flavors with two heavy $N$ (the count is formalized in the proof kernel, Appendix A.2). The CP-odd invariant of the step is zero as measured, not only as typed: over the $45^2$ two-rotation and $45^3$ three-rotation products the maximum of $|\operatorname{Im}\operatorname{Tr}|$ is $0$ at the float64 floor at the closed clock (Appendix A.1). The carrier is therefore external to the step: the bond-layer Peierls flux, which costs nothing of unitarity, of $\det U = 1$, of the mirror or of the causal radius, and which the measured baryon asymmetry requires at $\Phi = 4.0\times10^{-4}$ rad (atmospheric Yukawa) or $1.0\times10^{-4}$ rad (out-of-equilibrium) against the $0.25$ rad the flux variable admits. The phase *value* — the CKM angle — stays named.
The rank-$1$ case is decided with it: a single heavy $N$ has no $2\times 2$ minor and carries no irreducible phase (Appendix A.2).

![The 32-level spectrum at the closed clock](figures/fig1_one_object_32spectrum.png)
*(a) The $32$ spinor eigenphases of $U$ at the closed clock: the levels sit at $\pm\pi/4$ ($10$ each) and $\pm3\pi/4$ ($6$ each); the $16$ matter and $16$ antimatter levels are exactly $\pm$-paired and $\arg\det U = 0$. (b) The four algebraic eigenphase values with their verified multiplicities.*

### 4.3 The step quantizes itself

**Theorem 6.** *At $g=\pi/2$ the ordered product equals the pseudoscalar: $U(\pi/2) = w$, hence $U^4 = I$; at $g=\pi/4$ the step has exact order $8$ with eigenphases $\pm\pi/4,\pm3\pi/4$.*

The proof is one line of algebra — $U(\pi/2) = (-\mathrm i)^{45}\,\mathrm i^{45}\prod_{a<b}h_ah_b = \prod_{a<b}h_ah_b = w$ with $w^2=-I$ — and it is verified on the matrices: the coefficient of the pseudoscalar in the ordered product is $1.0$, every other basis coefficient is at most $6.123\times10^{-17}$, and $U^4+I$ and $U^8-I$ vanish to $2.481\times10^{-15}$ and $4.962\times10^{-15}$. The order is exact: the maximal phase residual to $\pm\pi/4,\pm3\pi/4$ is $1.776\times10^{-15}$.

The ordering is load-bearing, but the closure is not fragile in a naive way: a census of $299$ re-orderings — the canonical order, all $44$ nontrivial cyclic rotations, the reversal, all $44$ adjacent transpositions, $9$ stage reversals, and $200$ seeded random shuffles — destroys the order-eight closure at $\pi/4$ in $220$ cases (deviation $\geq 0.75$) and preserves it in $79$: the canonical order, the $44$ rotations (conjugacies of the product), the reversal, the $7$ transpositions of commuting factor pairs, $2$ stage reversals, and $24$ of the $200$ shuffles. The order-four identity at $g=\pi/2$ is order-independent up to sign: $U(\pi/2) = \pm w$ for all $299$ re-orderings (deviation $\leq 9.8\times10^{-16}$), the sign being the parity of the re-ordering. This $\pm$ statement is now a theorem of the formalization rather than a sample: for every permutation of the $45$ factors — all $45!$ orderings, not only the $299$ sampled — the ordered product is exactly $\pm w$, and on the census the sign equals the parity of the anticommuting inversions (both in Appendix A.2). The quantization of the clock is therefore carried by the pair (canonical order, $g$), both inputs: the canonical order is one of $79$ closures, and the census gives no principle selecting it among them.

The closure angle is not only ordered but *selected* by the Cartan charge. At $g=\pi/4$ each plane factor of the step is $(1/\sqrt2)(I - \mathrm i T)$ with $T$ an integer Cartan generator, so the ordered product is $2^{-45/2}Q$ with $Q$ a Gaussian-integer matrix, and the tenfold step is $2^{-225}Q^{10}$: $\mathrm{Tr}(C_a\,Q^{10}) = 0$ holds *exactly* in Gaussian integers for each of the five Cartan generators $C_a$ — the Cartan charge of the closed step is exactly zero, and the float64 residual is the machine floor. A census of $62\,832$ angles over the full period $[0,2\pi)$ puts $C_{10}(g) = \max_a|\mathrm{Tr}(C_a\,U(g)^{10})|$ below $10^{-10}$ only at the eight closure angles $\{k\pi/4\}$, and with a contiguous plateau (width $0.0844$) only at $\pi/4$ and $5\pi/4$.

The flatness of that zero is quantified. In $50$-digit arithmetic it is of *order* $12$: $C_{10}(2\delta)/C_{10}(\delta) \to 2^{12}$ as $\delta \to 0$, and the order is a property of the period-$4$ class of the clock filter, not of the tenfold power — for every $n \equiv 2 \pmod 4$ the zero of $\max_a|\mathrm{Tr}(C_a\,U(g)^n)|$ at $\pi/4$ is of order exactly $12$, while the classes $n \equiv 0 \pmod 4$ and odd $n$ do not vanish there at all. Off the diagonal, on the $45$-torus of plane angles, the charge vanishes identically along all $45$ coordinate lines through $\pi/4$, and the pairs of planes that break the zero form the complete bipartite graph $K_{10,10}$, its two classes named: one side the Hamiltonian step-$1$ cycle of the ten Clifford directions, the other the ten step-$3$ chords (mod $10$), the remaining $25$ chords isolated. The re-ordering census leaves the canonical order unselected; the Cartan charge selects the closure angle, and the integer $12 = 3 \times 4$ is the flatness of the selected zero.

### 4.4 The doubling book

The step transports with a doubler spectrum: twelve gapless nodes, not the eight of a naive nearest-neighbour fermion. Over the block Brillouin zone of the $\mathbf{16}$ sector the spectrum is gapless at $q=0$ to $1.110\times10^{-16}$ and at exactly $12$ further node momenta, each with one exactly flat tangent axis (node gap $7.407\times10^{-16}$); the sum of the two-axis chiral charges over the nodes is $-6$ (Fig. 2). At the closed clock the $12$ nodes remain exactly gapless (minimum node gap $2.082\times10^{-17}$) and the $\Gamma$ gap is $1.110\times10^{-16}$.

That node star is not the whole gapless set, and its shape is now measured. Over a $\pi/4$ grid of the block zone the $\mathbf{16}$-sector spectrum is gapless at $40$ grid momenta: $\Gamma$ plus $39$ points, each with exactly one vanishing component and the other two of equal magnitude — a nodal grid, not isolated points (Appendix A.1). At $\Gamma$ the gap is exactly zero ($9.0\times10^{-17}$) and grows as $\delta^2/4$ along an axis: the measured dispersion exponent is $2.00$ and the coefficient is constant to $10^{-4}$ over four decades of $\delta$. The light mode of the construction is $\Gamma$ itself, and it is *quadratically flat* — no Fermi velocity — with the full octahedral little group (order $48$) and a unique quadratic invariant, so isotropy is forced at leading order. No conical chiral mode of the zone is measured, and the two-axis charge convention of the node book does not apply at $\Gamma$.

A node is a gapless momentum of the $\mathbf{16}$-sector one-step spectrum over the block Brillouin zone; its chirality is the sign of the product of the two non-flat tangent slopes of the gap at the node (the third tangent axis is exactly flat at every node, so the charge bookkeeping is two-dimensional at each node). The twelve nodes and their charges are listed in Table 3: three nodes of charge $+1$, nine of charge $-1$, sum $-6$ — not the $-4$ of a naive nearest-neighbour species count, because the node set of this step is not the naive one: the momenta come in $\pi/2$ units with one vanishing component, and the flat axis enters the count through the slope convention just stated.

**Table 3.** The twelve node momenta (in units of $\pi/2$) and chiral charges.

| $q_x$ | $q_y$ | $q_z$ | chirality |
|---|---|---|---|
| $+1$ | $+1$ | $0$ | $+1$ |
| $+1$ | $0$ | $+1$ | $+1$ |
| $0$ | $+1$ | $+1$ | $-1$ |
| $+1$ | $-1$ | $0$ | $-1$ |
| $+1$ | $0$ | $-1$ | $-1$ |
| $0$ | $+1$ | $-1$ | $-1$ |
| $-1$ | $+1$ | $0$ | $-1$ |
| $-1$ | $0$ | $+1$ | $-1$ |
| $0$ | $-1$ | $+1$ | $-1$ |
| $-1$ | $-1$ | $0$ | $-1$ |
| $-1$ | $0$ | $-1$ | $+1$ |
| $0$ | $-1$ | $-1$ | $-1$ |

This is the Nielsen–Ninomiya book [19–21], displayed rather than hidden: the construction contains no Wilson, overlap, or domain-wall term [22–25], and the doublers are not removed. The theorem's premise — one chiral mode with every partner gapped — is what fails here, since all twelve nodes stay gapless and their net index is $-6$: nothing is evaded. A Wilson-type mass term can be put on the bond and gaps the doublers selectively (Fig. 3), but it re-gaps the physical nodes too unless a node set is chosen by hand; the selection is an input, and no chiral light mode of the construction is known. Section 8 states the consequence.

The Wilson option is now measured on the zone, not only displayed. With the bond factor $W(q) = \exp(-i w \sum_j (1-\cos q_j) D)$, $D$ a Cartan combination of the root, the internal layer stays closed, $W(0) = I$ holds to $1.1\times10^{-15}$ and $W$ is unitary to $2.2\times10^{-15}$: the $\Gamma$ gap survives every bond weight tested ($w = 0.1$ to $1.0$), while all twelve Table-3 nodes acquire a nonzero gap — the spread across the twelve is $2\times10^{-15}$, i.e. the twelve gap *identically*, because the node star is one $\mathrm O_h$ orbit and $\sum_j (1-\cos q_j) = 2$ on it. On the $\pi/4$ grid the gapless set collapses from $40$ momenta to $\Gamma$ alone at $w = 1$. A uniform weight therefore selects nothing: which node set survives with one chiral light mode is chosen by hand (Appendix A.1).
The reason the twelve gap *identically* is now decided rather than measured: the twelve Table-3 nodes form one orbit of the octahedral bond symmetry and are closed under it, the bond group has order $48$ with an $M$-point site group of order $48/12 = 4$ (the Klein four-group $C_{2v}$ of the node), and the Wilson amplitude $\sum_j(1-\cos q_j)$ equals $2$ on the whole star and $0$ only at $\Gamma$ (all of this decided in the proof kernel, Appendix A.2). Identical gapping is therefore combinatorial, not numeric, and the surviving node set is an input of the bond term.

**The measured remainder.** The two measured quantities of the phenomenological reading have an exact form, certified on the archived verdicts: the mass splitting is exactly the declared decimal datum, $125.20/118.00 = 313/295$ (the certified float64 equals ${\rm fl}(313/295)$ bit for bit), and the implemented clock is exactly $1/5$; the clock value reproducing the datum at the exponent $3/4$ is $0.92406723429378017$, at $0.17\sigma$ of the resolved window. No certified object of the construction produces the datum: the named candidate forms and the secant slope of the named clock pair miss $313/295$ by more than $10^{-4}$ relative, and the quotient table of the certified readings — $195625$ pairs of the clock grid — meets the measured window $8$ times, the closest at $1.8\times10^{-5}$, none reproducing it exactly. The datum has an exact form and no supplier.

![Brillouin-zone doublers](figures/fig2_brillouin_doublers.png)
*(a) The gapless set of the $\mathbf{16}$-sector one-step spectrum over the block Brillouin zone: $\Gamma$ plus $12$ node momenta, each with one flat tangent axis. (b) The chiral charges at the nodes sum to $-6$.*

![Wilson selection on the bond](figures/fig3_wilson_mechanism.png)
*(a) A Wilson-type bond term gaps the doubler momenta: the verified doubler masses at the $15$ node momenta. (b) For every bond weight $w$ the only gapless momentum is $\Gamma$ — the gapless node set is an input of the bond term, not a consequence of the module.*

### 4.5 Causality

The cell step is a nearest-neighbour permutation tensored with the internal step, so the light-cone radius of the update is exactly one cell per step, verified in Fourier space on the step itself. A deliberately single-site (non-local) control step leaks outside the bond-diagonal charge at $7.523474505615699$ where the local step leaks $0$: the causal radius is a measured property of the certified gate, not of the module.

## 5. The gauged bond layer: an exact Gauss law on the same module

Put one $\mathrm{Spin}(10)$ adjoint link degree of freedom (a $45$-dimensional link space) on each bond and the matter $\mathbf{16}$ on the sites. The link operators are the adjoint representation of the same generators, with $\mathrm{Tr}\,T^AT^B = 32\,\delta^{AB}$ as the normalization convention.

**Theorem 7 (exact Gauss closure).** *The local Gauss charges $Q_A$ close exactly: $[Q_A,Q_B] = \mathrm i f_{AB}{}^{C}Q_C$ with error $0$; the link algebra $[L_A,L_B]=\mathrm i f_{AB}{}^{C}L_C$ is exact (Jacobi and antisymmetry errors $0$); the adjoint Casimir is exactly $64$ and the spinor Casimir exactly $45$, both with error $0$.*

The algebraic content of Theorem 7 is exact in the strict sense: the structure constants $f_{AB}{}^{C}$ of the certified generators are integers ($720$ nonzero entries, verified in exact integer arithmetic on the Clifford basis), the Jacobi identity holds with zero defect over all $91\,125$ triples, and the two Casimirs are the exact integers $45$ and $64$; the float verification of the same identities reproduces them to $0$.

The step built from these links is unitary to $9.296\times10^{-16}$ and preserves the causal radius. The gauge-invariant content of one site with its six half-bonds — the gauge-invariant factorization question of [33] — is $1440$ states, decomposing under the joint Casimir as $32\oplus288\oplus1120$ — the tower of the operator $T\!\cdot\!L$ on $32\otimes\mathbf{45}$, eigenvalues $-32,-12,4$ with multiplicities $32,288,1120$, integrality verified to $9.237\times10^{-14}$, and total Casimir per sector $45,85,117$ (Fig. 4).

![Gauged bond layer](figures/fig4_gauged_bond_layer.png)
*(a) The bond layer on the cell: one adjoint link per bond, matter on the sites. (b) The $T\!\cdot\!L$ tower $32\oplus288\oplus1120$ with Casimir labels $45,85,117$.*

**Theorem 8 (singlet kernels, frozen and dynamical).** *With a frozen gate, the gauge-singlet kernel of the coupled two-particle fiber $1568 = 128\oplus1440$ is empty at every momentum of a $6^3$ grid: kernel dimension $0$, smallest nonzero Casimir $44.99999999999993$. With a dynamical adjoint link truncated to the exact module $1\oplus45\oplus210$ ($\lambda_{210}=96.0$, Gram defect $1.776\times10^{-15}$), the neutral kernel of the atom (spinor pair $\times$ link) is exactly $6$-dimensional (next eigenvalue $35.99999999999992$, residual $2.104\times10^{-15}$), split by the channel Casimir as $\{0,64,96\}\times2$ with channel entropies $0$, $3.80666248977032$, $5.3471075307174685$.*

The emptiness under a frozen gate is an Elitzur-type obstruction [27]: the adjoint flux cannot screen a spinor source, and no gauge-invariant one-particle state exists. The analogy is rhetorical rather than logical: Elitzur's theorem forbids the spontaneous breaking of a local symmetry, whereas the statement here is the absence of any gauge-invariant one-particle state for the frozen gate. The dynamical link removes the obstruction — singlet composites exist — and the next theorem says what they are worth:

**Theorem 9 (composites are born frozen).** *On the neutral kernel, the Gauss-preserving composite Hamiltonian $H = \tfrac12 C_{2,\mathrm{link}} + g\,\mathbf J\!\cdot\!\mathbf L$ restricts to $H|_{\ker} = (\tfrac12-g)\,C_{2,\ell}|_{\ker}$ exactly: measured coefficient $0.3000000000000001$ against the expected $0.3$, identity defect $1.776\times10^{-14}$, Gauss defect of the full Hamiltonian $7.698\times10^{-14}$. The channel ladder is $0,19.199999999999996,28.80000000000003$. For the certified bond-current interaction, $W^\dagger(\mathbf J\!\cdot\!\mathbf L)W = -64\,I_2$ on the singlet pair (eigenvalues $-64.00000000000007$ and $-63.99999999999999$; total leakage $8.781\times10^{-14}$, residue $0.0$): the interaction neither binds nor breaks at this cut.*

Two composites sharing one link form a neutral chain whose charge kernel is exactly $12$-dimensional (predicted $\sum_r m_r^2 = 12$; Gauss defect $1.760\times10^{-15}$), and the tree-level link-mediated exchange between chain ground states vanishes. On the torus the singlet channel tower survives beyond one flux line: $2$ channels on each of $12$ bonds at one flux unit, $6$ channels on each of $24$ adjacent pairs at two — the exact intertwiner basis, all Casimir anchors reproduced. The restriction of Theorem 9 is not a numerical accident but two lines of algebra: on the neutral kernel the matter and link channels pair to total charge zero, so $C_{2,\mathrm{matter}} = C_{2,\ell} = C_{2,\mathrm{link}}$ there, and $0 = C_{2,\mathrm{tot}} = C_{2,\mathrm{matter}} + C_{2,\mathrm{link}} + 2\,\mathbf J\!\cdot\!\mathbf L$ gives $\mathbf J\!\cdot\!\mathbf L|_{\ker} = -C_{2,\ell}|_{\ker}$; substituting into $H = \tfrac12 C_{2,\mathrm{link}} + g\,\mathbf J\!\cdot\!\mathbf L$ yields $H|_{\ker} = (\tfrac12 - g)\,C_{2,\ell}|_{\ker}$ identically, and the measured coefficient $0.3000000000000001$ is the float image of $\tfrac12 - \tfrac15$.

## 6. The traced bond weight, and why the loop factor cannot come from decimation

The scale-separating number of the Standard Model on a lattice is the loop factor [32], $1/(16\pi) = 0.019894367886486918$. This section measures what produces loop-like numbers *inside* the automaton, and proves a no-go for the usual route.

### 6.1 The word algebra of the link

The link operator of Section 5 acts on $32\otimes\mathbf{45}$; its Casimir $T\!\cdot\!L$ has exactly $3$ eigenspaces, eigenvalues $-32,-12,4$. Words of length $n$ in the link generators decompose exactly over these three eigenspaces: the decomposition error of the full word sum at $n=10$ is $7.352\times10^{-17}$. The number of words is $3^n$ over the three Cartan directions; the surviving (non-annihilated) count grows with entropy rate $\mu = 2.980526$, and the mean Cartan weight per surviving word decays at rate $0.223168$. The traced loop weight at ladder length $10$ computed from the word sums agrees, across two independent enumerations, to the printed value $0.019186391026184534$.

### 6.2 The weight is an exact cosine functional

**Theorem 10.** *The traced loop weight $F_{10}(\eta)$ of the link operator is an exact real cosine functional of the Wilson angle $\eta$: it is built from $63$ even phase classes (grouped-vs-census error $8.570\times10^{-16}$), has period $\pi$ (error $3.003\times10^{-16}$) and an exact pairing $F_{10}(\eta)=F_{10}(\pi-\eta)$ (error $1.052\times10^{-17}$).*

The structural consequence is a selection statement (Fig. 5): $F_{10}(\eta)$ crosses $1/(16\pi)$ exactly $4$ times in $(0,\pi/2]$, at $0.1981004295290223$, $0.5778508619180092$, $1.0048607861890555$ and $1.3473565810237371$, and **none** of the closed or rational angles of the root is a crossing (at the closed clock class the certified cosine sum of Theorem 10 — the multiplicity-weighted skeleton the kernel discharges — takes exact integer values: $59049 = 3^{10}$ at $\eta = 0$, $237$ at the odd multiples of $\pi/4$, $1$ at $\pi/2$ and $3\pi/2$, while the target is below $1$; `clock_class_values`, `clock_not_target`) — the nearest crossing sits at $0.1981004295290223$, a distance $0.0018995704709777184$ from the implemented coupling. The $63$ classes of Theorem 10 are generated exactly: the phase index of a length-$10$ word is the sum of the Cartan half-eigenvalues $\{-16,-6,2\}$ picked along the word, and the $63$ classes are the distinct even indices realized, $58$ of them with nonzero coefficient; the full (index, count) census is exact integer arithmetic and is stored with the artifacts. The loop factor is not selected by the angle algebra: at the implemented coupling $g = 1/5$ the weight reads $0.019186391026184756$ and at zero angle $0.2433744036366277$, with an interference deficit $-0.03558679845178947$ against the loop factor and a deficit ratio $0.9644132015482105$. The closed clock class is exactly phase-degenerate for the Cartan ratio that would fix the deficit: the ratio is $0/0$ on the whole closure class, and the deficit is a measurement on the open branch, $0.9644132015482024$, with the ladder crossing at length $208$ on the closed clock against $102$ at $\pi/2$. The same census is inside the proof kernel: the table has $63$ classes whose counts sum to $59049 = 3^{10}$ (`kTable_card`, `kTable_total`), no class carries frequency $0$ (`kTable_no_zero_frequency`), every frequency is even — which is Theorem 10's period law (`cos_period_pi`) — and each class has zero average over the angle torus, so the whole certified functional has zero average (`haar_class_vanishes`, `integral_listSum`, `haar_classSum_vanishes`); the target $1/(16\pi)$ is not a rational number (`loop_target_not_rational`, over the irrationality of $\pi$ as Mathlib's `irrational_pi`). Re-derived from the certified table alone ($32\,768$ angles on GPU 0), that flat average is $-3.9\times10^{-17}$, with peak $1.000$ and root-mean-square $0.1420$ — $7.14$ times the loop factor, not a twelfth of it — and the period-$\pi$ and pairing laws reproduce to $3.8\times10^{-14}$ and $5.2\times10^{-14}$ (`LEAN/loop_weight_residuals.py`).

![Loop angle selection](figures/fig5_loop_selection.png)
*(a) The exact cosine functional $F_{10}(\eta)$ with its $63$ even phase classes and its four crossings of $1/(16\pi)$ in $(0,\pi/2]$: $0.19810$, $0.57785$, $1.0049$, $1.3474$. (b) No closed or rational angle of the root is a crossing; the nearest crossing is $0.1981004295290223$.*

### 6.3 Real-space block spin: an exact identity and a no-go

The usual hope — that a loop factor emerges from coarse-graining the single-particle step — is settled by exact real-space decimation of the bond layer (Schur complement, iterated). At level $1$ the on-site block of the coarse step is exactly $2\,(GR)^2$: two-hop paths accumulating two internal rotations, the kinematic doubling *derived* from a spatial renormalization group, identity deviation $2.220\times10^{-16}$. This point deserves to be stated plainly because it inverts the usual reading: the doubling of Section 4.4 is not an artifact the construction fails to remove — it is what the spatial renormalization of the certified step itself produces, level after level, which is precisely why removing the doublers by hand (Fig. 3) is an input and not a derivation. At deeper levels the on-site block is a path polynomial in $(GR)^2$ whose ratio to level $1$ is $4.592573973244149$ at level $2$ — not the $(16\pi)^{-1}$ the loop program needs — and no level of either the factorized ($[G,R]=0$) or the non-factorized ($[G,R]=0.27059805007309856$) flow follows $(16\pi)^{-p}$.

**Theorem 11 (additive-angle no-go).** *Every exact single-particle renormalization of the automaton whose level-$1$ block is the Schur complement of the certified one-particle fiber composes internal angles additively, weighted by path counts; none divides them, for any bond gate. A loop factor requires a trace over fluctuating internal fields.*

The additivity is a property of the recursion, not of a sampled gate: the level-$1$ on-site block is a Schur complement in the one-particle fiber, and the internal angles enter it only through products of the hop matrices, weighted by the number of paths of each length, so no composition divides an angle. The test is constructive over four realizations — three Haar-random $\mathrm{Spin}(10)$ gates and the structured choice $R=G^\dagger$ — all of which fail the loop law at every level. What survives the no-go is the word picture of Sections 6.1–6.2: the loop factor, in this construction, is a traced-word functional — multiplicity $\times$ mean-word Cartan amplitude $\times$ Wilson interference — and its deficit against $1/(16\pi)$ is one named factor, not a computation. The alternative the no-go leaves open is now an exact statement: an unweighted trace over the fluctuating angle *is* the torus average, and the certified class functional has average zero (`haar_classSum_vanishes`, measured $-3.9\times10^{-17}$) while its peak is $1.000$ — a uniform average over the internal angle projects the loop weight out entirely, so a surviving factor can come only from a *weighted* trace, and the weight's own fluctuation scale is its root-mean-square $0.1420$, $7.14$ times the target. A certified *tensor* extension of the screen operator inherits this functional rather than moving it: the multiplicator $\mu_O(n) = \mathrm{tr}(O^n)/36$ of the factorization law of V418 is certified exactly over the $120$ elements of the icosahedral group and lands in $\{0, 1\}$ — $1$ on the $80$ elements with $O^{10} = I$ (the identity, $31$ involutions and the $48$ carriers of the fifth) and $0$ on the $40$ of orders $3$ and $6$ — with a vanishing $\sqrt5$ component at this rung, so the golden section of the cell rescales the first rung and not the tenth (`heritageTable`, `heritage_mu_law`, `heritage_mu_rational`, kernel).

### 6.4 The certified tensor factorization

The word functional itself factorizes exactly over certified tensor extensions. For the certified extension cell $\times$ spinor module, the traced product obeys $\mathrm{ctrace}\big((I\otimes D)(O\otimes U)^n\big) = c_D\big((DU)^n\big)\,\mu_O(n)$ with $\mu_O(n)=\mathrm{tr}(O^n)/36$ measured on the true $1152\times1152$ operators: deviations $0.0$, $9.296\times10^{-16}$ and $2.708\times10^{-16}$ across the three pre-registered combinations. The census is closed by construction: every certified constructor produces operators in the algebra generated by $\{\text{cell factor}\}\otimes\{\text{spinor factor}\}$ — the reconstruction deviation is $0.0$ — and the closed icosahedral cell has Burnside rank $25$ (the certified $12$-face $I_h$ cell of the extension, not the cubic transport cell of Section 2; the rank counts orbits of its certified rotation battery). The fifth-division presentation on the module $160 = 5\times32$ (rank $55$ adjoint table, antisymmetry defect $3.862\times10^{-16}$) is the exact scaffold of the extension; its existence is structure, and its use would be a new input.

## 7. The combinatorics of the word sums

The survivor counts of Section 6.1 are enumerated exactly to $n=12$ on the link:

**Table 4.** Words and survivors of the link, over the pre-registered window $8\le n\le12$ ($n=8$ is the shortest length the enumeration certifies).

| $n$ | words $3^n$ | survivors $S_n$ |
|---|---|---|
| 8 | 6561 | 6560 |
| 9 | 19683 | 19472 |
| 10 | 59049 | 55326 |
| 11 | 177147 | 169182 |
| 12 | 531441 | 419997 |

The exponential generating function [35] $E(t)=\sum_n S_n t^n/n!$ is evaluated at $t=1$: $E(1) = 19.083148141885122$, $\ln E(1) = 2.948805649363787$. The growth rate is $\mu = 2.980526$, the $10$th root of the survivor count; the ratio $E(1)/\sum_{n\le12}S_n = 2.8\times10^{-5}$ falls far below the factorial-completion threshold $0.6624$ that a $1/n!$ denominator would require, so the completed series is not dominated inside the verified window.

This settles a structural question with a negative, stated as a comparison of like with like: a $1/n!$ completion of the $n=10$ census gives $3^{10}/10! = 0.01627$ for the free word count and $S_{10}/10! = 0.01525$ for the survivors, against the loop factor $1/(16\pi) = 0.019894$ — ratios $0.82$ and $0.77$, so no factorial completion reproduces the loop factor. The word algebra grows freely: no factorial completion exists in the verified family, and a scan of $246$ factorial-shaped forms built from the survivor counts (ratios $S_n/n!$, $n!/S_n$, second-quotient regularities, and their reciprocal and logarithmic variants) finds zero exact hits. The orbit census of the survivor set under cyclic word rotation (Burnside [34]) is reported with its definitions: $a_{10} = 5556$ orbits of survivors, $b_{10} = 5512$ of exact size $10$, $s_{10} = 11064$ orbits of exact size $5$ under the squared rotation (order $5$, so $s_{10} = (S_{10}-g_{10})/5$), and $g_{10} = 6$ survivors fixed by the square. These reconcile with the survivor count through the orbit sizes they force, $5512\cdot10 + 40\cdot5 + 2\cdot2 + 2\cdot1 = 55326$, and supply no count that closes the gap. The combinatorics of the word sums is exact, free, and factorial-free.

## 8. What the construction does not do

The discipline of this paper is that its theorems are identities; the following are not identities of the construction and are stated as its limits. Each of these limits now carries a *decided reason* in the proof kernel (`LEAN/CL10/Limits.lean`), so it is a property of the construction and not an unfitted number: the doubler node lattice of Table 3 is isotropic at degree two ($\sum_t t_i t_j = 8\,\delta_{ij}$) yet its quartic moment is $96$ along a body diagonal and $40$ along a face diagonal, where the law fixed by the axial moment $8$ gives $72$ and $32$ — an exact excess of $24$ and $8$, which is why no continuous limit is claimed (`node_moment2_isotropic`, `node_moment4_axis`, `node_moment4_face_diagonal`, `node_moment4_body_diagonal`, `node_quartic_not_isotropic`); the twelve nodes carry a *single* certified structure and $|q| = 1$ each, so the light chiral node is not selectable from the certified data (`node_structure_homogeneous`, `node_charge_magnitude_homogeneous`); of the $1024$ square-free words of the ten certified generators only the identity has nonzero trace and no word carries an imaginary part, so the real form forbids a CP-odd one-word invariant at the level of words (`trace_h_zero`, `trace_h_pair`, `basisTrace_zero_off_identity`, `no_imaginary_word_trace`); the certified rung book $\{3,10\}$ pairs every level with its conjugate, has two rungs and a $7$-decade gap, and the parity that stabilises the carrier *is* the rung partition (`massBook_pairing`, `rung_book_two_rungs`, `rung_decade_gap`, `bParity_involution`, `grading_matches_rungs`); and the certified binding ladder is strictly positive and increasing, $96/5 < 144/5$, so the bond layer supplies a scale, not a binding direction (`ladder_cost_positive`, the compiled evaluator).

**Doubling.** The spectrum doubles (Section 4.4): twelve exactly gapless nodes, chiral sum $-6$, no light chiral mode known. The Nielsen–Ninomiya obstruction is met rather than evaded [19–21]: its premise — one chiral mode with every partner gapped — is what fails, since all twelve nodes stay gapless and their net index is $-6$. A Wilson-type bond term gaps the doublers but its gapless node set is an input (Fig. 3).

**Masses.** The singlet phases are declared. No mass, mixing angle, or coupling of nature is computed here; the loop-factor structure of Section 6 is a measurement of what the automaton's own trace does, and its deficit against $1/(16\pi)$ is named, not closed.

The carrier is unique in the certified charge table (Fig. 6), and the exact zeros of the anomaly bookkeeping are proved twice: once by the compiled evaluator on the rationals, once by the kernel on the integer-lifted sums.

![The charge table of the 16 and its unique bare-mass carrier](figures/fig6_charge_singlet.png)
*(a) The certified charge table of the $\mathbf{16}$: the integer hypercharge $y_6 = 6Y$, the $\mathrm{SU}(2)$ flag, the colour marker and the multiplicity. Exactly one field has $Y = 0$ and trivial representations — the singlet that can carry a bare mass. (b) The same exact zeros, proved twice: on the rationals in the compiled evaluator, and on the integer-lifted sums in the proof kernel; the $\mathrm{tr}\,Y^2 = 5/6$ of the $\bar 5$ gives the normalization $5/3$.*

**Forces from the bond layer.** The Gauss law is exact and the composites are exactly frozen (Section 5): the bond layer supplies a constructible gauge field and a Casimir ladder, not an interaction that binds.

**Non-abelian bonds.** Replacing the certified bond by a three-axis non-abelian hop reproduces the tangent algebra exactly ($\mathrm{SU}(2)$ error $1.460\times10^{-15}$) but costs causality: the certified step is a trigonometric polynomial of degree one in each quasi-momentum — radius exactly one cell per step, Section 4.5 — and the non-abelian bond violates radius-one locality at $0.2716226746883185$, the amplitude of its degree-two and degree-three Fourier modes (the local step's amplitude is $0$): the causal radius is a property of the specific certified gate.

**CP.** The real form forbids a CP-odd invariant (Section 4.2): the construction as stated cannot host the observed CP violation without a verified extension leaving $M_{32}(\mathbb R)$.

**The lattice unit.** Nothing here fixes the cell size in physical units; no number in this paper is a physical measurement.

**Answers and named residuals for the five open items.** Each of the five — masses, chirality, doubling, CP, ordering — now has an exact statement inside the proof kernel and a named remainder measured by the GPU companions (the statements and the companion keys are indexed in Appendices A.1 and A.2).

*Masses.* The carrier is unique: the charge table admits exactly one field with $Y = 0$ and trivial non-abelian representations, the singlet $(0,0,0,1)$, whose contribution to every non-trivial anomaly coefficient is exactly zero, so the exact layer is structurally blind to the mass sector; the operator is the $0$-parameter $\mathbf{16}\times\mathbf{10}\times\overline{\mathbf{16}}\to\mathbf 1$, Dirac and off-diagonal, coupling the inert singlet. Residual: the values — $313/295$ is matched by no natural phase pair ($6510$ candidates, best $3.9\times10^{-3}$) nor by the named forms ($1.4\times10^{-4}$).

*Chirality.* The Weyl $\mathbf{16}/\overline{\mathbf{16}}$ grading is a *proven* invariant of the internal step. Residual: the light mode is measured to be $\Gamma$, exactly gapless ($9.0\times10^{-17}$) and quadratically flat (exponent $2.00$, octahedral little group of order $48$), and the zone's gapless set is a $40$-point nodal grid — $\Gamma$ plus $39$ nodes, decided over the integers of the torus: shells $12/12/12/3$ by gap magnitude, three $R$ corners, and an $M$ shell equal to the twelve Table-3 momenta (`nodal_gapless_count`, `nodal_mag_histogram`, `nodal_R_corners`, `nodal_M_slice_is_table3`). Which of those modes is the physical fermion stays input, and the tangent-cone chirality is numeric and convention-bound — assignable at $37$ of the $39$ nodes, where it sums to $-3$ (and to $-2$ on the $M$ shell), not the $-6$ of the Table-3 book.

*Doubling.* The Table-3 charge book is an integer table with sum $-6$ — the Nielsen–Ninomiya obstruction met, not evaded. Measured: a Wilson bond factor with $W(0)=I$ gaps the twelve nodes identically ($2\times10^{-15}$ spread) and collapses the gapless grid to $\Gamma$, at every weight; the twelve nodes and the grid's $M$ shell are the same set, decided twice (`doubler_is_Mpoint`, `nodal_M_slice_is_table3`). Residual: the node set that survives is an input of the bond term, not a consequence of the module.

*CP.* The obstruction is the real Frobenius–Schur type of $\mathrm{Cl}(10,0)$ (residue $2$), the quaternionic signatures that could host a phase number exactly five with $\mathrm{Cl}(0,2)\simeq\mathbb H$ minimal, the phase count is derived ($1$ and $2$), and the step's CP-odd invariants measure zero. Residual: the flux that carries the CP-odd rate is pinned ($\Phi = 4.0\times10^{-4}$ / $1.0\times10^{-4}$ rad of the measured baryon asymmetry), the CKM value is named.

*Ordering.* The half-angle carries no order information (all $45!$ reorderings give $\pm w$), and closure does not isolate: a GPU census of $4000$ random reorderings closes $537$ of them, $13.4\%$ — the rate of the $200$ random shuffles in the Section 4.3 census, $24/200 = 12\%$, and not the $26\%$ of its $79$ closures, which include the structured conjugacies that close by construction. What is decided is what the canonical count *is*: its $7$ commuting adjacent pairs are the block boundaries of the lexicographic list — $8$ boundary positions minus the one junction that shares a generator — and the canonical ordering attains that value. What is *not* true is optimality: the count is not floored at $7$ — one adjacent transposition across a boundary gives $6$ and swap descent reaches $0$ — while $20000$ random orderings sit at mean $28.0$ (sd $3.2$, min $15$), so the canonical value is a $6.6\sigma$ low outlier and the uniqueness of the ordering stays census evidence, not a proof.

The ordering count is now bracketed at both ends by decided facts: a commuting adjacency can sit only where the first generator of the factor code changes, which is checked over the $299$ archived orderings; its floor is attained at $0$ by an ordering whose consecutive pairs always share a generator — a Hamiltonian path of the generator-intersection graph; and over the block-contiguous class — the nine blocks of the lexicographic list in any order, lexicographic interiors, $9! = 362\,880$ layouts — the ceiling is $8$, attained by $14\,833$ layouts, while the canonical value $7$ is the class's *modal* value ($148\,328$ layouts). The count brackets the canonical ordering and never selects it. On the mass side the datum is additionally proved not of ladder type: no power $b^k$ of an integer $b\le 45$ with $k\le 12$ equals $313/295$.

The residual of the ordering is measured, not argued (Fig. 7): the canonical value is an outlier of the ensemble of orderings, and the count itself selects no ordering.

![The canonical ordering as nine blocks, and the commuting-adjacency census](figures/fig7_order_outlier.png)
*(a) The lexicographic list of the $45$ factor codes, grouped by their first generator: eight block junctions, seven of them between disjoint generator pairs, so the commuting-adjacency count is $7$ — an identity decided in the proof kernel (Appendix A.2). (b) The same count over $20\,000$ random orderings (mean $28.0$, floor $15$) and over the $9!$ block-contiguous layouts (modal $7$, ceiling $8$): the canonical value sits $6.6\sigma$ below the draw mean, and one bounded swap drops it to $6$.*

## 9. Conclusion

The object is finite and the claims are identities: a $36$-level Clifford cell and one fixed order-eight $\mathrm{Spin}(10)$ update reproduce, exactly, the chiral charge pattern of one Standard Model generation, the anomaly cancellation of all eight coefficients of Table 1, an exact local Gauss law on the gauged bond, and the $\pm$ spectral mirror of the $32$ spinor levels with its mechanism in the signature of the Clifford algebra. The loop factor is not derived by the construction, and this paper does not claim otherwise: what is measured inside the automaton is the traced bond weight — a word functional of the link, enumerated exactly, governed by a cosine selection law that excludes every closed angle of the root — with its deficit against $1/(16\pi)$ named as one factor; the routes that could have produced the loop factor without new input are closed by an exact decimation identity and by exhaustive combinatorial census. What remains open is stated in Section 8 without gloss: doubling, chirality, masses, CP, and the origin of the canonical ordering itself — of which the census of Section 4.3 gives $79$ realizations and no selection principle. The contribution of this paper is that these questions now sit on a finite, machine-checkable foundation: every identity printed above is falsified by a single failed reproduction, and the repository ships the script that attempts it.

## Appendix A. The certified layer: scripts, proofs, companions

This appendix collects everything of the implementation that Sections 1–8 state as physics: the archived experiment scripts that produced each number, the formalized statements that carry the exact identities, and the three companion computations that measure the named residuals. Every number printed in the main text is reproduced, before submission, by one certification script that replays the archived artifacts; the check list is fixed before the run and the verdict is stored with the artifacts. The repository is organized as numbered experiment directories, each with its script, its pre-registration, and its result artifacts.

### A.1 The claim-to-script map {-}

**Table 5.** Claim-to-script map of this paper.

| claim | script |
|---|---|
| module, cell, Bloch factorization, $5/3$ | `V196_cell_definition` |
| anomalies (Table 1) | `V11_anomaly` |
| spectrum, pairing, $\det U$; mirror over all $g$, CP-odd vanishing; $\Lambda$-protection slope | `V43_qca_spectrum`, `V52_parameter_audit`, `V78_lambda_protection` |
| doubling census | `V63_bz_chirality` |
| order-8 closure, shuffles, loop machinery | `V131_algebraic_closure` |
| Gauss closure, Casimirs, causality | `V79_gauged_bond_layer` |
| tower $32\oplus288\oplus1120$ | `V251_gauged_two_particle_sector` |
| empty singlet kernel | `V259_singlet_kernel_census` |
| dynamical link module | `V269_dynamical_link_module` |
| neutral kernel $6$ | `V270_neutral_composite_sector` |
| frozen composites | `V271_composite_dynamics` |
| chain kernel $12$; $W^\dagger(\mathbf J\!\cdot\!\mathbf L)W=-64I$; torus channel tower | `V272_dynamical_chain`, `V370_singlet_leakage`, `V372_torus_singlet_tower_census` |
| word enumeration, $\mu$, $r$; survivors to $n=12$, EGF | `V126_loop_enumeration`, `V539_mots_ensembles` |
| cosine functional, crossings | `V202_loop_angle_selection` |
| loop-weight flat average, $40$-mode nodal grid | `LEAN/loop_weight_residuals.py` |
| phase degeneracy | `V209_root_clock_degeneracy` |
| block-spin identity and no-go | `V72_block_rg` |
| tensor factorization, Burnside $25$; fifth-division scaffold | `V418_icosahedral_tensor_extension_tribunal`, `V403_fifth_division_scaffold` |
| factorial negative; orbit census | `V534_mot_exponentiation`, `V548_factorielle_des_mots`, `V549_compte_egal_barreau` |
| order census ($299$ re-orderings) | `V556_census_ordres` |
| exact-arithmetic verification (Th. 2, 3, 7, 10) | `V555_arithmetique_exacte` |
| Lean formalization of the exact identities and of the limits' shadow, and its GPU companions (the order census, the five residuals, the loop-weight and nodal grid, and the limits' residuals) | `LEAN/` (265 theorems and lemmas, `lake build`), `LEAN/census_order.py`, `LEAN/bz_residuals.py`, `LEAN/loop_weight_residuals.py`, `LEAN/limits_residuals.py` |
| tangent algebra, non-abelian cost | `V120_entangling_bond`, `V121_three_axis_bond` |
| certification of this paper's numbers | `V554_certification_papier_exact` |

### A.2 The formalized layer {-}

The exact layer is formalized in Lean 4 over Mathlib on a *decidable monomial substrate*: each of the ten certified Clifford generators is a monomial matrix — exactly one nonzero entry per row and column, equal to $\mathrm i^k$ — so a product of them is again monomial and every identity among them is a decidable computation on functions $\mathrm{Fin}\,32\to\mathrm{Fin}\,32$, checked by the kernel rather than by a float. A monoid hom $\Phi$ embeds this substrate into $32\times32$ Gaussian-integer matrices, invoked only where genuinely non-monomial matrices appear (the quarter-clock step, the link algebra).

The formalization upgrades one census statement from a sample to a law. The order-independence of Theorem 6's pseudoscalar identity was a census of $299$ re-orderings; it is now a theorem for all $45!$ orderings — for every permutation of the $45$ factors the ordered product is exactly $w$ or $-w$ — proved by showing that every re-ordering is reachable by adjacent transpositions and that each adjacent swap changes the product only by a sign. On the archived census the sign equals the parity of the anticommuting inversions. The canonical order itself is model data (certified as $45$ distinct factor codes), not a theorem; what is formalized is the permutation-invariance.

A deliberate audit separates what the kernel checks itself from what rests on a compiled evaluator. The small decidables — associativity and folding of the products, the factor count, the arithmetic closable by `norm_num` — are kernel-checked; the commutation and anticommutation relations of the $\binom{45}{2}=990$ factor pairs and the decidable equality on $\mathrm{Fin}\,32\to\mathrm{Fin}\,32$ are discharged by `native_decide`, compiled code that bypasses the kernel. Plain `decide` reduces none of the $40$ such proof sites (it stalls on `Rat.inv`/`Rat.normalize` and on function-decidability) and `norm_num` closes $4$ of $17$ arithmetic sites, so the permutation theorem is kernel-checked *modulo* that compiled factor-pair census. The machine-precision identities (the tower, the singlet kernels, the crossings), the Gauss closure on the charge side, and the canonical order are left outside: the formalization covers the exact-integer statements, not the floats.

A further hardening pass moves part of that boundary onto the kernel and closes the one exact claim that had no formal counterpart. The anomaly bookkeeping and the $5/3$ trace ratio are re-derived as *integer* computations: the hypercharge is lifted to $y_6 = 6Y$, so the five non-trivial anomaly coefficients and $\mathrm{Tr}\,Y^2$ become integer sums the kernel discharges by `decide` — no `Rat.inv`, no compiled block. The sign rule behind the ordering theorem is shown to be a decidable statement on the factor *codes* — two factors anticommute exactly when their generator pairs share one of the ten generators, which the kernel decides directly, so the compiled factor-pair census certifies a kernel-decidable rule rather than an opaque sample; it reproduces the certified counts ($720$ anticommuting ordered pairs of the $990$, and the $7$ commuting adjacent transpositions of the V556 census). The eleven-signature Frobenius–Schur classification of Table 2 — the mechanism behind the absent CP phase, real for $p - q \equiv 0, 2 \pmod 8$ and quaternionic for $4, 6$, six and five signatures respectively — is proved by `decide`, and the tower $32 \oplus 288 \oplus 1120$ is given an exact-integer footing (its multiplicities partition $32 \cdot 45 = 1440$ and the sector Casimirs are distinct integers).

A third pass moves the loop-factor and nodal-grid claims of Sections 6 and 8 onto the same decidable footing. The (index, count) census of Theorem 10 is a closed integer list (`kTable`: $63$ entries, counts summing to $59049$, all positive), and its arithmetic is decided — no frequency $0$, all frequencies even, which is the period-$\pi$ law. The class weight is a constant multiple of a cosine, so its average over the angle torus vanishes class by class (`integral_cos_class_vanishes`, `haar_class_vanishes`) and, by additivity of the integral over the certified class list, for the whole functional (`integral_listSum`, `haar_classSum_vanishes`); the integrability side conditions are discharged by continuity of each class. At the eight closed clock angles $n\pi/4$ the certified cosine sum is an *exact integer*: all $63$ frequencies are even, so $\cos(m\pi/4)$ enters only through the residue of $m$ modulo $8$ (`clockCosR`, `clockCos_eq`), the class sum equals the sum of those exact lookups (`clockWeights_value`), and the values are $59049 = 3^{10}$, $237$, $1$, $237$, $59049$, $237$, $1$, $237$ with no $\sqrt 2$ coefficient anywhere (`clock_class_integer_part`, `clock_class_values`); since $1/(16\pi) < 1$, no closed clock angle is a crossing of the loop factor (`clock_not_target`). The normalization target is out of reach of exact rational arithmetic by law: $1/(16\pi)$ is no rational number (`loop_target_not_rational`, over the irrationality of $\pi$ as Mathlib's `irrational_pi`), and the multiplicity it is normalized by is the certified matter count $16 = 2^4$ (`loop_sixteen_certified`). The nodal grid of Section 8 is integer arithmetic on the torus: the swept block zone is $8^3 = 512$ nodes at $\pi/4$ spacing (`bzGrid_card`); the measured gapless set is the zone centre plus $39$ nodes, each with one vanishing component and two components of equal magnitude (`nodal_gapless_count`, `nodal_shape`), with shells $12/12/12/3$ (`nodal_mag_histogram`), three $R$ corners (`nodal_R_corners`), and an $M$ shell exactly the twelve doubler momenta of Table 3 (`nodal_M_slice_count`, `nodal_M_slice_is_table3`). What stays numeric is the tangent cone: the chiral sign of a node is a slope computation, its convention is not the Table-3 charge book, and the formalization claims nothing about it.

**Table 6.** The eleven numbered statements, what discharges each, and the script that produced it (full script names in Table 5).

| statement | engine | script |
|---|---|---|
| 1 module and gauge content | certified matrices, measured split | `V196` |
| 2 anomaly cancellation | kernel on integer-lifted sums, compiled on rationals | `V11`, `V555` |
| 3 the $5/3$ trace ratio | kernel and compiled | `V196`, `V555` |
| 4 unitarity and $\det U = 1$ | measured | `V43`, `V52` |
| 5 spectral mirror, real form | kernel (Frobenius–Schur), measured pairing | `V117`, `V52` |
| 6 order-eight closure, $\pm w$ for all $45!$ | kernel (sign rule) over a compiled factor census | `V131`, `LEAN/Orders` |
| 7 Gauss closure, Casimirs $45$ and $64$ | exact integers, measured to $0$ | `V79`, `V555` |
| 8 singlet kernels, empty and $6$-dimensional | measured | `V259`, `V270` |
| 9 composites born frozen | algebra on the kernel, measured | `V271`, `V370` |
| 10 cosine traced weight, $63$ classes | exact integer census, kernel class averages, measured crossings | `V126`, `V202`, `LEAN/Loop` |
| 11 additive-angle no-go | algebra on the decimation recursion, tested on $4$ gates | `V72` |

The audit of that boundary is countable (Fig. 8): the declarations of the formalization, and what closes each of them. This figure and the two of Section 8 are rendered for this paper at its own figure numbers by `make_figures/openings.py`, which writes each render twice: once under the companion paper's numbering in `doc/figures/` (its numbers 31, 32, 33) and once as the renumbered copy this paper's build overlays in `publication/figures_extra/` (Figs. 6-8).

![The declaration census of the formalization, by engine](figures/fig8_kernel_map.png)
*(a) Every module's declarations, split by what discharges them: the kernel (`decide`, `norm_num`), the compiled evaluator (`native_decide`), an ordinary tactic or term. (b) The five open items of Section 8, each with the exact statement the formalization proves for it, and that statement's engine.*

### A.3 The certified names {-}

The identifiers below are the ones the formalization and the companions attach to the statements quoted in Sections 1–8; they are gathered here so that the main text carries physics only. In the formalization, *kernel* means the proof is discharged by the kernel itself (`decide`, `norm_num`), *compiled* means it runs through the compiled evaluator (`native_decide`); the census of both over the $265$ declarations is Fig. 8.

- `singlet_is_unique_bare`, `singlet_is_unique_bare_int` — the charge table admits exactly one field with $Y=0$ and trivial representations (*kernel*).
- `singlet_Y0`, `singlet_trivial`, `anom*_singlet` — that singlet's contribution to each non-trivial anomaly coefficient is zero (*kernel*).
- `w_comm_biv`, `w_anti_gen`, `w_comm_U2` — the Weyl $\mathbf{16}/\overline{\mathbf{16}}$ grading survives the internal layer and the clock factor (*kernel*).
- `doubler_chiral_sum`, `doubler_pos`, `doubler_neg`, `doubler_count`, `doubler_not_evaded`, `doubler_is_Mpoint` — the node book of Table 3: twelve nodes, their charges, the sum $-6$, the obstruction not evaded (*kernel*).
- `doubler_one_orbit`, `doubler_closed_under_oh`, `oh_order_48`, `doubler_orbit_is_12`, `doubler_stabilizer_is_4` — the twelve nodes are one octahedral orbit, with a stabilizer of order $4$ (*kernel*).
- `wilson_amp_zero_only_at_gamma`, `wilson_amp_is_two` — the Wilson amplitude is $2$ on the whole star and $0$ only at $\Gamma$ (*kernel*).
- `fsReal 10 0`, `cp_forbidden_10_0`, `cl10_not_cp_capable`, `h_cp_capable`, `cp_capable_count` — the real Frobenius–Schur type forbids a CP-odd invariant; five quaternionic signatures (*kernel*).
- `cpPhaseCount`, `cp_phase_count_two_flavor`, `cp_phase_count_three`, `cp_phase_count_rank1` — the phase count $(n_L-1)(n_N-1)$: $1$, $2$, and $0$ in the rank-$1$ case (*kernel*).
- `prod_perm_w_or_negw`, `census_sign_parity` — every ordered product of the $45$ factors is $\pm w$, and the sign is the parity of the re-ordering (*compiled*, then *kernel*).
- `commute_only_at_block_change`, `cadj_le_blockTransitions_census` — a commuting adjacency can sit only where the first generator of the factor code changes (*kernel*, and the census of the $299$ archived orderings).
- `cadj_witness_zero` — an ordering whose consecutive pairs all share a generator, attaining count $0$ (*compiled*).
- `block_boundary_positions_val`, `block_boundary_anticommits_one`, `block_boundaries_val`, `canonical_sign_structure` — the canonical count is $7$: eight boundary positions, one junction that shares a generator (*kernel*).
- `block_layout_ceiling_val`, `block_layout_ceiling_attainments`, `block_layout_modal` — the $9!$ block-contiguous class: ceiling $8$ attained by $14\,833$ layouts, modal value $7$ (*kernel*).
- `ratio_not_an_integer_power` — $313/295$ is no power $b^k$ of an integer $b\le45$ with $k\le12$ (*kernel*).
- `anom_*`, `trY2_*`, `ratio_53*` — the anomaly zeros and the $5/3$ normalization, on the rationals and on the integer-lifted sums (*compiled and kernel*).
- the three laws of the monoid hom $\Phi$ — multiplicativity, unit, negation — so the monomial substrate embeds into the $32\times32$ Gaussian-integer matrices (*kernel*).
- `kTable`, `kTable_card`, `kTable_total`, `kTable_nonempty`, `kTable_no_zero_frequency`, `kTable_frequencies_nonzero`, `kTable_frequencies_even`, `cosine_period`, `cosine_even`, `cos_period_pi` — the $63$ certified phase classes as a closed integer table: counts summing to $59049$, no frequency $0$, all even, and the period law (*kernel* for the closed arithmetic, *compiled* for the pointwise census).
- `integral_cos_class_vanishes`, `haar_class_vanishes`, `intervalIntegrable_oneClass`, `intervalIntegrable_listSum`, `integral_listSum`, `haar_classSum_vanishes` — the flat average over the angle torus vanishes class by class and for the whole certified functional; integrability is discharged by continuity of each class (*ordinary tactics over the interval-integral API, on the decided class data*).
- `loop_target_not_rational`, `loop_sixteen_certified` — $1/(16\pi)$ is no rational number, and the normalizing multiplicity is $16 = 2^4$ (*kernel*).
- `clockCosR`, `clockCos`, `clockValue`, `clockPairs`, `clockWeights`, `clockCos_closed`, `clockCos_eq`, `clockWeights_value`, `clock_class_integer_part`, `clock_class_values`, `clock_class_ge_one`, `clock_not_target` — at the closed clock class the certified cosine sum is an exact integer: the cosine period step is an integer identity on the residue modulo $8$, the class sum equals the sum of those lookups, the values are $59049 = 3^{10}$, $237$ and $1$, and none of them is the loop target (*tactics over the residue arithmetic; `native_decide` on the certified class table*).
- `heritageTable`, `heritage_census_partition`, `heritage_census_orders`, `heritage_mu_law`, `heritage_mu_rational`, `heritage_mu_one_eighty`, `heritage_mu_one_orders`, `heritage_mu_zero_orders`, `heritage_carriers_forty_eight`, `heritageScale`, `heritage_scale_one`, `heritage_scale_zero`, `heritage_annihilated_below`, `golden`, `golden_law`, `goldenThird`, `goldenThird_law`, `goldenThird_sqrt5_nonzero` — the certified multiplicator of a tensor extension at the tenth rung: $\mu_O(10) = 1$ exactly when $O^{10} = I$ and $0$ on the orders divisible by $3$, so the $48$ carriers of the fifth inherit the screen verbatim and the $40$ of orders $3$ and $6$ annihilate it; the $\sqrt5$ component (the cell's $\phi/3$, which satisfies $\phi^2 = \phi + 1$ in the pair ring) is absent from this rung (*kernel*).
- `bzGrid_card`, `nodal_gapless_count`, `nodalNodes_card`, `nodalNodes_nodup`, `nodalNodes_in_grid`, `nodalNodes_no_gamma`, `nodal_shape`, `nodal_mag_histogram`, `nodal_R_corners`, `nodal_M_slice_count`, `nodal_M_slice_is_table3` — the measured gapless grid as integers on the torus: $512$ swept nodes, $\Gamma$ plus $39$, shells $12/12/12/3$, three $R$ corners, the $M$ shell equal to Table 3 (*compiled*).
- `doublerMom_nodup`, `node_moment2_isotropic`, `node_moment4_axis`, `node_moment4_face_diagonal`, `node_moment4_body_diagonal`, `node_quartic_not_isotropic`, `node_structure_homogeneous`, `node_charge_magnitude_homogeneous`, $\Phi\_diag$, `subsets_card`, `trace_h_zero`, `trace_h_pair`, `basisTrace_zero_off_identity`, `no_imaginary_word_trace`, `massBook_pairing`, `rung_book_two_rungs`, `rung_decade_gap`, `bParity_involution`, `grading_matches_rungs`, `ladder_cost_positive` — the shadow of Section 8: the node lattice isotropic at degree two ($8\,\delta_{ij}$) and anisotropic at degree four ($96\neq72$, faces $40\neq32$); the twelve nodes one certified structure; the $1024$ monomial words with $\operatorname{tr} h_a = 0$, $\operatorname{tr}(h_a h_b) = 32\,\delta_{ab}$, no trace off the identity and no imaginary part; the rung book $\{3,10\}$ paired, two-rung, $7$ decades apart, its $B$-parity the rung partition; the binding ladder $96/5 < 144/5$ (*kernel*, except the word census, the $1024$-word bookkeeping and the rational comparison, which are *compiled*). The $20$ declarations are `CL10/Limits.lean`.
- `LEAN/limits_residuals.py`, with keys `node_moments`, `little_group_census`, `cp_word_census` — the same three objects measured on the certified tables: the node moments cross-checked against `def doublerMom`, the order-$4$ little groups of the twelve nodes with three quadratic invariants each (isotropy not forced at the node, first anisotropic invariant of the lattice group at degree $4$), and the traces of the $11\,110$ words of length $\le 4$ with repetition, none with an imaginary part (companion computation, GPU 0, 32 threads).
- `LEAN/census_order.py` — the ordering census at the closed clock: closure, $\pm w$, adjacency counts (companion computation).
- `LEAN/bz_residuals.py`, with keys `light_mode`, `wilson`, `cp_carrier`, `mass_ratio`, `order_floor` — the five named residuals of Section 8 (companion computation).
- `LEAN/loop_weight_residuals.py`, with keys `class_table`, `pi_sector`, `nodal_grid` — the flat average of the certified weight with its period and pairing laws re-derived from the certified tables, the integer/measure split of the loop target, and the $40$-mode nodal census (companion computation, GPU 0).
- `V554_certification_papier_exact` — the replay of this paper's numbers before submission (companion computation).

## Data and code availability {-}

The code, the numbered experiment scripts with their pre-registrations, and every artifact quoted here are public: the repository (`github.com/MohammedHAOUACH/CL10`) and its v1.2 release (the compiled PDFs), with the v1.0.2-era snapshot archived as Zenodo record 23321228. Every number printed above is replayed before submission by one certification script (`V554_certification_papier_exact`, guards 7/7), and the exact-identity layer is formalized in 265 Lean theorems and lemmas over Mathlib `v4.36.0`, with no `sorry` (`LEAN/`).

## Funding {-}

No external funding was received for this work.

## Competing interests {-}

The author declares no competing interests.

## Author contribution {-}

Single author: theory, code, proofs, computations, and their certification.

## References

1. H. Georgi and S. L. Glashow, "Unity of all elementary particles," *Phys. Rev. Lett.* **32**, 438 (1974).
2. H. Fritzsch and P. Minkowski, "Unified interactions of leptons with hadrons," *Ann. Phys. (N.Y.)* **93**, 193 (1975).
3. P. Slansky, "Group theory for unified model building," *Phys. Rep.* **79**, 1 (1981).
4. H. Georgi, *Lie Algebras in Particle Physics*, Frontiers in Physics (Benjamin/Cummings, 1982).
5. R. Coquereaux, "Clifford algebras, spinors and fundamental interactions: twenty years after," *Int. J. Geom. Methods Mod. Phys.* **3**, 1013 (2006), arXiv:math-ph/0509040.
6. M. H. Ansari, "A Clifford algebra-based grand unification program of gravity and the Standard Model: a review study," *Can. J. Phys.* **92**, 1195 (2014), arXiv:1312.4892.
7. L. Bombelli, J. Lee, D. Meyer, and R. D. Sorkin, "Space-time as a causal set," *Phys. Rev. Lett.* **59**, 521 (1987); R. D. Sorkin, "Causal sets: Discrete gravity," *arXiv:gr-qc/0309009* (2003).
8. K. G. Wilson, "Confinement of quarks," *Phys. Rev. D* **10**, 2445 (1974).
9. C. Montvay and G. Münster, *Quantum Fields on a Lattice*, Cambridge Monographs on Mathematical Physics (Cambridge University Press, 1994).
10. D. A. Meyer, "From quantum cellular automata to quantum lattice gases," *J. Stat. Phys.* **85**, 551 (1996).
11. D. Gottesman, "Chiral quantum walks," *arXiv:1001.2407* (2010).
12. A. Arrighi, N. Nesme, and R. Werner, "Unitarity and causality in a bipartite world," *Commun. Math. Phys.* **323**, 283 (2013).
13. J. Kempe, "Quantum random walks: An introductory overview," *Contemp. Phys.* **44**, 307 (2003).
14. G. 't Hooft, "The cellular automaton interpretation of quantum mechanics," *Fundam. Theor. Phys.* **186**, 1 (2016), arXiv:1405.0533.
15. G. 't Hooft, "Determinism and quantum mechanics," in *Between Science and Geometry*, Lecture Notes in Pure Mathematics **231** (Chapman & Hall, 2003).
16. B. Schumacher and M. A. Nielsen, "Quantum circuits and quantum cellular automata," *arXiv:quant-ph/9409017* (1994).
17. N. P. Margolus, "Physics-like computation in cellular automata," *Physica D* **45**, 72 (1990).
18. D. F. V. James, "Classification of one-dimensional quantum cellular automata," *Phys. Rev. A* **76**, 032323 (2007).
19. H. B. Nielsen, "A no-go theorem for regularizing chiral fermions," *Phys. Lett. B* **105**, 219 (1981).
20. H. B. Nielsen and M. Ninomiya, "Absence of neutrinos on a lattice (I). Proof by homological symmetry," *Nucl. Phys. B* **185**, 20 (1981).
21. F. Strocchi and A. Van Proeyen, "Continuum limits of odd-dimensional lattice regularizations and the problem of determining the physical Hilbert space," *Nucl. Phys. B* **376**, 299 (1992).
22. D. B. Kaplan, "A method for simulating chiral fermions on the lattice," *Phys. Lett. B* **288**, 348 (1992).
23. R. Narayanan and H. Neuberger, "New lattice chiral gauge theories," *Nucl. Phys. B* **443**, 305 (1995); H. Neuberger, "More about exactly massless quarks on the lattice," *Phys. Lett. B* **417**, 141 (1998).
24. P. Hasenfratz and F. Niedermayer, "Perfect lattice action for asymptotically free theories," *Nucl. Phys. B* **433**, 575 (1994).
25. J. Smit, "Introduction to fermions and the domain wall fermion formulation," *Prog. Theor. Phys. Suppl.* **131**, 185 (1998).
26. J. Kogut and L. Susskind, "Hamiltonian formulation of Wilson's lattice gauge theories," *Phys. Rev. D* **11**, 395 (1975).
27. S. Elitzur, "Impossibility of spontaneously breaking local symmetries," *Phys. Rev. D* **12**, 3978 (1975).
28. M. F. Atiyah, R. Bott, and A. Shapiro, "Clifford modules," *Topology* **3**, 3 (1964).
29. H. B. Lawson and M.-L. Michelsohn, *Spin Geometry*, Princeton Mathematical Series **38** (Princeton University Press, 1989).
30. E. Majorana, "Teoria simmetrica dell'elettrone e del positrone," *Nuovo Cimento* **5**, 129 (1928).
31. M. Simon, *Representations of Finite and Compact Groups*, Graduate Studies in Mathematics **10** (American Mathematical Society, 1996).
32. G. 't Hooft, "Naturalness, chiral symmetry, and spontaneous chiral symmetry breaking," in *Cargèse 1979, Recent Developments in the Quark Theory*, Lecture Notes in Physics **90** (1980).
33. H. Casini, M. Huerta, and J. A. Rosabal, "Remarks on entanglement entropy for gauge fields," *Phys. Rev. D* **89**, 085012 (2014).
34. G. Pólya, "Über die Zählung der gerichteten Bäume," *Acta Math.* **68**, 145 (1937).
35. P. Flajolet and R. Sedgewick, *Analytic Combinatorics* (Cambridge University Press, 2009).
36. A. Connes and J. Lott, "Particle models and noncommutative geometry," *Commun. Math. Phys.* **124**, 731 (1989).
37. A. Connes, J. Cresson, and I. Peytchev, "The action principle in noncommutative geometry," *J. Geom. Phys.* **11**, 431 (1994).
38. A. Connes, "Noncommutative geometry and particle physics," in *Proceedings of the XVII Winter School on Noncommutative Geometry and Physics* (World Scientific, Singapore, 1999), arXiv:hep-th/9907017.
39. E. Witten, "An SU(2) anomaly," *Nucl. Phys. B* **195**, 109 (1982).
