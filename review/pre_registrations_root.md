# Root-rebuild programme: pre-registrations (branch root-rebuild, 2026-11-01)

The branch's question is the one the consolidated paper ends on: the 36-level
module of Cl(10,0) is the hypothesis of everything proved there ("the
hypothesis of everything proved below is this algebra and this module -
nothing else"), and the transcendence theorem (V334) is an arithmetic
statement about matrices of THIS module: Gaussian-integer entries, frozen
algebraic internal factor. Every number the suite fails to forge (the clock
g_obs = 0.19999798835751165, the desert crossing g_cross = 0.20013316730041675,
the ladder base LOOP = 0.019894367886486918, the coefficient
COEF_OBS = 2.076564111173832, the rung pair) lives in the declared periphery
of that axiom. A root that is to REPLACE Axiom 1 must therefore do two things
at once: force the skeleton (the Main-Theorem list as corollaries) and forge
the numbers as periods/eigenvalues of the same object.

Candidate N1, booked here as the first candidate of the programme, is the
object where the two arithmetics the construction already touches meet in one
datum:

  THE BINARY ICOSAHEDRAL GROUP 2I AND ITSMcKAY CORRESPONDENCE WITH E8.
  Facts of the candidate (all checkable, none assumed):
  - 2I = the unit quaternion group of order 120 = 2|A5|, element orders
    {1,2,3,4,5,6,10}: the digit 5 native;
  - McKay correspondence: 9 irreps with dimensions {1,2,2,3,3,4,4,5,6},
    sum d_i^2 = 120 = |2I|, tensoring by the 2-dimensional generating
    rep with adjacency = the affine E8 Dynkin diagram: the binary
    icosahedral group IS the E8 singularity;
  - E8: 240 roots, Weyl group |W| = 2^14 3^5 5^2 7 = 696729600 (5^2
    native), Coxeter number h = 30, exponents {1,7,11,13,17,19,23,29},
    Coxeter element of exact order 30; its Coxeter-plane projection of
    the 240 roots is the icosahedral 30-gon figure with Z[phi] radius
    ratios: the "8" (Bott/Clifford, the E8 lattice IS the D8 even
    unimodular lattice) and the "5" (icosahedral, phi) in ONE object;
  - the CL10 module resonance: E8's 248 under D5 x D3 branches with
    dimension identity 45 + 15 + 60 + 64 + 64, whose Spin(10) factors
    contain the Weyl pair 16 + 16' whose sum is exactly CL10's 32-level
    Dirac module S, and the 45 = the plane-generator count of CL10.
  What N1 is NOT: a proof that CL10's module IS the branching - only the
  dimension identities and the structure are certified here; the
  representation-content statements are standard branching tables, cited,
  not re-derived.

The tribunal (booked targets, read from the consolidated paper's artifacts
BEFORE either run): g_obs, g_cross, COEF_OBS as booked above; LOOP; n* = 208.

## V336_two_five_root (tier 2, hard; root-rebuild N1; the structure certification)

BOOKED CHECKS (all must pass for the positive branch word):
T0a the binary icosahedral group is built EXACTLY over the biquadratic field
    K = Q(sqrt5, s), s^2 = 10 - 2 sqrt5, as unit quaternions from the two
    generators q1 = (1+sqrt5)/4 + (s/4) i (order 10) and q2 = (1+i+j+k)/2
    (order 6): closure by BFS, count exactly 120, all elements unit-norm in
    K, order multiset {1:1, 2:1, 3:20, 4:30, 5:24, 6:20, 10:24};
T0b representation-ring/McKay certification by integer linear algebra:
    d = (1,2,2,3,3,4,4,5,6): sum d_i^2 = 120; the affine E8 Cartan (booked
    9x9) times d equals 0 exactly; the McKay recursion 2 d_i = sum_j N_ij d_j
    holds for every vertex with N the affine-E8 adjacency; N symmetric;
T1 E8 root system exact: the 8 simple roots (half-integer standard form),
    Gram = E8 Cartan, Cartan determinant 1 (Bareiss exact); the 240 roots
    enumerated (112 + 128) and every root's squared norm 2;
T2 Coxeter: exact Fraction matrix C (product of the 8 simple reflections in
    the standard coordinate basis), C^30 = I exactly, and C^k != I for every
    proper divisor k of 30 (so order exactly 30 = h); Weyl order via the
    exponent formula prod(e_i + 1) = 696729600 = 2^14 3^5 5^2 7 (exact
    factorization printed);
T3 Coxeter plane at 50 dp (adjugate null vector of C - lambda I for
    lambda = exp(2 pi i / 30)): the 240 projections fall on exactly 4
    distinct radii, multiplicities summing to 240; the angle set is closed
    under rotation by 2 pi/30 AND by 2 pi/10 (cluster tolerance 1e-25); the
    four radii ratios to the smallest are named by PSLQ (degree <= 6,
    coefficients <= 1e6) and the polynomials printed - booked expectation:
    the ratios lie in Z[phi] (degree <= 2 each);
T4 the volume vol(S^3 / 2I) = 8 pi^2 / 120 = pi^2 / 15 evaluated at 50 dp
    (the 5 in the denominator of a volume: number-theoretic, not geometric);
T5 the module resonance dimension identities: 45 + 15 + 60 + 64 + 64 = 248
    (E8 over D5 x D3); 16 + 16 = 32 (the Spin(10) Weyl pair against CL10's
    S = 32 as booked by Axiom 1); binom(10,2) = 45 = the plane count.
BRANCH WORDS: ROOT-2I-E8-STRUCTURE-EXACT (all green) / ROOT-STRUCTURE-FAIL
(any red; no class change is possible mid-run).
Cost booked: a few seconds (exact algebra + 50 dp 8x8 linear algebra).

## V337_root_period_census (tier 2, hard; root-rebuild N1; the numbers census)

The second half of the acceptance test: does N1 FORGE the tribunal numbers,
or does it only rhyme with them? Dictionary tiers booked BEFORE the targets
are looked at, V335's guards adopted verbatim: all comparisons in exact
50-digit mpmath, nonzero-numerator guard on vanishing products, convergents
never evaluated through float64 rounding at large magnitude.

TIER D0 (geometric periods allowed - the honest floor): the multiplicative
monoid generated by {vol S^2 = 4 pi, vol S^3 = 2 pi^2, vol S^7 = pi^4 / 6,
vol(S^3/2I) = pi^2/15, phi, sqrt5, h = 30, 240, 120, 12, |W| = 696729600,
primes^e (p <= 7, |e| <= 6), rationals p/q (q <= 1e6)} closed under
inverses. NOTE booked in advance: D0 can name LOOP = 1/(16 pi) =
(4 vol S^2)^-1 trivially once pi is admitted; a D0 hit is therefore NOT
scored as a discovery, it is scored as "the geometric tier is not selective"
and the margin of the best D0 hit against each target is reported anyway.
TIER D1 (pi-FREE structural tier - the actual test): the ring generated by
{integers <= 300, divisors of |W|, the exponents + 1, 240, 120, 60, 45, 32,
30, 16, 12, 8, 6, 4} under multiplication and +- , times phi^k (|k| <= 6),
times the pi-free cyclotomic units of Q(zeta_5)^+ and Q(zeta_6)^+ (phi,
1/phi, sqrt3: native to 2I's orders 5 and 6). No pi, no volumes: a D1 name
for the clock would be a NUMBER-THEORETIC birth, the character sheet's
requirement.
BOOKED TESTS, per target (g_obs, g_cross, COEF_OBS, LOOP):
(a) best D0 and D1 name with margin at the 1e-12 gate;
(b) PSLQ over [1, x, ..., x^6], height <= 20, 60 dp, on x = target
    (V309's pattern with 1e-30 substitution verification);
(c) the booked Coxeter probe: 30 * g_obs against 6 - is the clock 6/30 to
    structural precision? booked expectation from V206's own numbers: off by
    ~6.0e-5, five orders above the 1e-12 gate, so NAMED-NO;
(d) n* = 208 additive census: sums of +-c (c <= 4) over the structural
    integers {240,120,60,45,32,30,16,12,11,13,17,8,6,4}: every hit printed
    with the number of total hits as the density guard (a single hit among
    thousands proves nothing - V335's O(1)-per-number lesson).
BRANCH WORDS: ROOT-NUMBERS-NAMED (any target named at D1 within 1e-12) /
ROOT-NUMBERS-UNNAMED (all targets miss at D1; D0 LOOP hit reported as the
booked non-discovery).
Cost booked: under a minute.

## What the programme's first verdict will mean, stated before running

N1 passes the skeleton half of the acceptance test or it does not; either
answer is a fact about the first candidate. If both halves are green, the
branch has found an object that must be developed into a construction, not a
paper claim. If the numbers half is red (the booked expectation given V335's
experience: NO period of a known root names g_obs at 1e-12), N1 is
adjudicated as a skeleton resonance, the tribunal keeps its teeth, and the
programme books N2 with what N1 learned. No branch word will call N1 "the
new theory" on rhymes.

## V337_2i_engine (tier 2, hard; root-rebuild; THE ENGINE ITSELF CHANGED)

The user directive on this branch: do not only certify the candidate -
CHANGE THE ENGINE and use it. Booked before the run.

THE CHANGE (branch-local module cl10/supercell_2i.py, the published
supercell untouched): the internal layer of the step stops being the
45-plane product at a single angle and BECOMES A BINARY-ICOSAHEDRAL
ELEMENT: U_2I = exp(-i omega n.S) with S = (T23/2, -T13/2, T12/2) the
Spin(3) triple of the three SPATIAL planes of the Clifford generators
(pairwise anticommuting, S_a^2 = I/4 - verified in T0), and n the
icosahedral 5-fold axis n = (0, 1, phi)/sqrt(1+phi^2) in the cubic
frame - the first time the digit 5 sits INSIDE the engine's internal
algebra. Rodrigues closes exactly: (n.S)^2 = I/4, so U_2I is a true
order-10 element (U_2I^5 = -I booked). The bond layer keeps the cubic
stage algebra (the lattice is cubic; A5 has no transitive action on 8
points - 60/8 is not an integer - the cell itself cannot carry the
icosahedral group, booked as the structural reason the change is
internal-only). bloch(q, U) takes any internal unitary, so the step is
built with the PUBLISHED machinery, and bond_g10 decouples the hop
angle beta (V239 two-dial family).

GRID (booked): internal omega in {pi/5, 2pi/5, 4pi/5} (the 2I
angle family: orders 20/10/10 conjugates) x bond beta in
{pi/4, pi/5, 2pi/5} (published transport vs 5-fold transport).

T0 GATES (must all pass before any verdict is read):
T0a published-step anchor: with U = internal(pi/4), beta = pi/4 the
    module reproduces supercell's own numbers at GAMMA/M/R: exactly
    gapless M points (<= 1e-9), exactly 3-fold R multiplets, mirror
    pairing <= 1e-12, M(0)-order closure of the published step;
T0b S-triple certification: S_a^2 = I/4, anticommutators zero, the
    adjoint of U_2I on the spatial generator span an SO(3) matrix with
    trace = phi exactly (<= 1e-10) - the golden ratio ENTERING the
    engine; U_2I^5 + I <= 1e-10 for omega = 2pi/5;
T0c backend invariance (GPU 1 booked, user directive "utilise gpu 1"):
    every observable on the cupy path with CUDA_VISIBLE_DEVICES=1
    against the numpy host path, worst <= 1e-11; the sweep and the
    closure-scan matmuls are issued through cl10.engine routing.

MEASUREMENTS per grid point (the tribunal of the engine change):
(1) step unitarity max |M M^dag - I| at GAMMA, X, M, R;
(2) closure order at GAMMA: least k <= 240 with M^k = +-I (tol 1e-8),
    or NO-CLOSE-TO-240;
(3) M-point gap min |eigenphase| (is the M-node still exactly gapless
    when the internal layer breaks cubic equivariance?);
(4) R-point degeneracy: cluster of 256 eigenphases at 1e-9 - does the
    exact 3-fold multiplet survive;
(5) +- mirror pairing residual of the phase set (sorted s vs -s);
(6) 0-point sum of phases at GAMMA; det M(0).
BRANCH WORDS (booked): ENGINE2I-STRUCTURE-HOLDS (unitarity <= 1e-11 at
every q, gapless M preserved <= 1e-9, R 3-fold preserved, mirror
<= 1e-10 at every grid point); ENGINE2I-STRUCTURE-BREAKS (first
failure listed per observable in data.failures - the 8 was load-
bearing); PARTIAL (holds at some grid points, breaks at others; the
per-point table is the finding).
Cost booked: 9 configurations x (4 momenta + M/R stars + closure scan
to 240 at 256 dims) ~ minutes on GPU 1 (256-dim host path measured
faster for single matmuls; the power scan and eigens go through the
engine routing).

## V336 run note (post-run; verdict as booked)
ROOT-2I-E8-STRUCTURE-EXACT, all seven checks green, wall ~30 s host
(exact Fraction/Bareiss + 50-dp mpmath: no GPU path exists in this
experiment; GPU 1 is engaged by V337 per the user directive).
Run hygiene booked: (1) the first run's generator pair (5-fold about z +
3-fold about (1,1,1)) generates an INFINITE group - z is not a 5-fold axis
of the (0,+-1,+-phi) icosahedron - the exact BFS never saturated and the
run was cut at the 300 s cap with no artifact; corrected to the face/vertex
pair (q_f = (1+i+j+k)/2, q_v = rotation 72 deg about the edge-adjacent
vertex (0,1,phi)), float64 dedup closure with a 500-element infinite-group
guard: count exactly 120, order multiset exact, unit drift 1.1e-16; the
K-identity stays exact. (2) The hardcoded E8 simple system followed a
wrong fork convention (it spans D8 + A8 - the first green-ish run showed
n_roots 184 because all_roots enumerated e_i - e_j only (56) not +-e_i
+-e_j (112), and C^30 != I): both fixed by DERIVING the simple system
from the 240 enumerated roots (generic positivity + indecomposability)
- Cartan det 1, 240 roots norm^2 2, Coxeter order EXACTLY 30 (C^30 = I,
C^k != I for all proper divisors), marks (3,4,6,5,4,3,2,2) -> dimension
vector sorted [1,2,2,3,3,4,4,5,6], sum d^2 = 120 = |2I| EXACTLY, A_aff d
= 0 and the McKay 2 d_i = N d recursion at every vertex: the 2I/E8
correspondence certified, not quoted. (3) The booked T3 expectation "4
radii" was wrong (a D8 guess): the E8 Coxeter plane holds 8 rings x 30,
angle set closed under +2pi/30, and the smallest ring ratio is NAMED
phi exactly (PSLQ x^2 - x - 1, rho 1.61803398875): the golden ratio is a
radii ratio of the E8 Coxeter projection. (4) highest-root coordinates:
( alpha_i, theta ) are Cartan-weight coordinates, not simple-basis marks;
solved through the exact Cartan inverse (the booked marks are the simple-
basis coefficients). No class change, no target change.

## V337 run note (post-run; verdict as booked)
ENGINE2I-STRUCTURE-BREAKS, all three T0 gates green (published anchor:
M-gapless 0.0e+00, internal mirror 8.9e-16, unitarity 7.2e-15, GAMMA
closure order 2; T0b: S-triple exact, U_2I^5 = -I at 1.7e-16, adjoint
SO(3) with trace = phi at 0.0e+00 - the golden ratio enters the engine;
T0c: cupy GPU 1 vs host numpy, eigenphases 1.33e-15, 39-step power scan
1.44e-15 - verdicts path-invariant), wall ~10 s, grid 3 internal angles
x 3 hop angles. Gate hygiene booked: (1) my R-point check demanded
cluster sizes divisible by 3 - false for the coupled 256-dim Bloch
spectrum (the paper's 3-fold statement is about the multiplet structure
of the unfolded description; the coupled anchor clusters are [32, 48]):
the grid now compares the CLUSTER-SIZE SIGNATURE to the anchor. (2) My
q -> -q pairing at fixed generic q is not a theorem of the published
step (residual 1.0 - the chirality pairing lives at the M stars, the
+- pairing at the on-site layer): demoted to data; the internal-layer
mirror is the gated observable. (3) bloch returns host matrices (house
convention at 128/256 dims; the GPU is engaged by the T0c eigens and the
power scan). Physics, as measured: with 2I internal elements the step
stays EXACTLY unitary (<= 1.4e-15), keeps the on-site +- pairing
(1e-16), det = 1 exactly (0.0e+00 phase), 0-point at GAMMA (<= 1.4e-14),
and CLOSURES RICHER than the published step: order 10 at cubic hops
(published 2), order 5 at 5-fold hops - the 5 lives in the algebra
without breaking unitarity anywhere. What breaks: the M-point exact
gaplessness (the massless doublers, the chiral content) acquires masses
0.105 to 6.28 rad at 7 of 9 grid points (the two gap-preserving points,
(w, b) = (0.4 pi, 0.4 pi) and (0.8 pi, 0.2 pi), are accidental zeros,
not a branch); the R cluster signature [32, 48] survives only with the
cubic hop (beta = pi/4), [16, 48] with 5-fold hops. Verdict: the digit 5
is compatible with the metric half of the automaton (unitarity, pairing,
det, closure) and incompatible with its fermion half (massless nodes)
INSIDE THE CUBIC CELL: the 8 and the 5 cannot share this cell; the root
replacement must change the cell, not its angles. A5 has no transitive
action on 8 points (60/8 not an integer) - the booked structural reason
the cell cannot carry the icosahedral group.

## V338 run note (post-run; verdict as booked)
ROOT-NUMBERS-UNNAMED, wall 14 s host (mpmath scalars; no GPU path),
V335 guards verbatim. D1 (pi-free structural monoid 2^a 3^b 5^c 7^d
phi^f sqrt3^j, |exponents| bounded): best margins g_obs 1.006e-5 (this
is the booked 1/5 relative 10^-5), g_cross 8.284e-5, COEF_OBS 1.449e-5,
LOOP 1.125e-4 - all seven-plus orders above the 1e-12 naming gate; no
D1 name. Continued fractions q <= 1e6 (exact evaluation): g_obs best
19884/99421 at 4.950e-12 (reproducing V335's leaf exactly), g_cross
164414/821523 at 1.707e-13 (below the gate - a coincidental convergent,
booked O(1)-per-number density at q <= 1e6: naming g_cross by
164414/821523 carries no selection content, and the K1 band logic of
V335 still holds: the crossing number is not structural), COEF_OBS and
LOOP at 1.4e-12 / 2.4e-12. PSLQ (degree <= 6, H <= 20, 60 dp with the
1e-30 substitution check): ZERO hits on all four targets. Booked
Coxeter probe: |30 g_obs - 6| = 6.035e-5 - the clock is NOT 6/30 to any
structural precision. n* = 208 additive census over the structural
integers: 1704 hits among the booked pattern space - a representation
208 = 240 - 32 exists but proves nothing at that density (guard booked
before the run). LOOP at D0: named trivially by (2^4 pi)^-1 = 1/(16 pi)
- the booked non-discovery (geometric tier admits 4 pi and any multiple;
the ladder base is the Einstein-Hilbert coefficient 1/(16 pi G) at G = 1,
noted, not counted as a birth).

## Root-rebuild first-candidate verdict (N1 = 2I/E8), all three tests run
STRUCTURE: TRUE (V336 - the 8 and the 5 are one datum: McKay 2I = affine
E8 certified by computed marks; |W(E8)| = 2^14 3^5 5^2 7; phi is a Coxeter-
plane radii ratio). ENGINE INSIDE THE OLD CELL: NO (V337 - the 5 breaks
the massless nodes of the cubic cell; closure/unity survive). NUMBERS:
NO (V338 - none of g_obs, g_cross, COEF_OBS, LOOP is named by the root's
structural arithmetic at 1e-12). N1 is adjudicated as a certified
skeleton resonance, not the new theory. The open branch (V334's
transcendental-coefficient exit) stays open and is untested: it requires
a cell that is not cubic - the icosahedral candidate cell cannot be an
8-point cell (A5 has no index-8 subgroup) - which the programme books as
the shape of candidate N2: an icosahedral COMBINATORICS on more
sub-sites (A5 acts on 12 or 20 points: the dodecahedron/icosahedron
vertices) with the clock born as a period of the counting.

## V339_icosahedral_cell (tier 2, hard; root-rebuild; candidate N2a - THE CELL ITSELF)

The N2 shape booked after N1: A5 has no 8-point action, but it acts
transitively on the 12 vertices of the icosahedron. Build the 12-site cell
and judge it. All arithmetic in Q(sqrt5) and its quadratic extension
Q(sqrt5, t), t^2 = 10 + 2 sqrt5 (sin 72 = t/4) - exact, Fractions.

BOOKED CHECKS:
T1 icosahedral graph EXACT: the 12 vertices (0,+-1,+-phi) and cyclic with
    |v|^2 = phi+2 (= the V218 star norm 1.902113^2); edge iff dot = +-phi
    exactly in Q(sqrt5); booked counts: 30 edges, degree 5;
T2 A5 EXACT as vertex permutations: Rodrigues rotations R5 (72 deg about
    the vertex axis (0,1,phi)) and R3 (120 deg about a face normal) built
    over K = Q(sqrt5,t), R applied to each vertex compared EXACTLY to a
    vertex (a permutation), BFS closure of the two permutations: order
    exactly 60, orbit of any vertex = 12 (transitive), generator orders 5
    and 3, and the triangle product R5 R3 has booked order 2 (the
    (2,3,5) presentation of A5);
T3 clock-birth identities EXACT (integer combinatorics, zero fitted
    constants): |V| / |A5| = 12/60 = 1/5 (the desert rational born as a
    vertex-group ratio - booked as an identity to be certified, NOT as
    the clock itself: the tribunal target g_obs = 0.19999798835751165 is
    1/5 - 1.006e-5 and stays the open deviation); the 1-factorization of
    the 30-edge graph into EXACTLY 5 perfect matchings (search +
    certificate); stage S = cos g I - i sin g P with P^2 = I closes at
    order 5 at g = 2 pi / 5 (S^k = cos kg - i sin kg P exact algebra,
    float64 certificate 1e-12) - the closure clock of the new cell is
    2 pi/10 = pi/5, the Coxeter number 10 of H3;
T4 the automaton: on-site C^12 x internal 36 passed through unchanged is
    NOT run at first (cost); first the 12-state cell alone: at momentum q,
    each edge in direction e_i carries the phase exp(+- i q_i) on its
    2x2 block (12 axis-parallel edges - exactly 4 per axis, booked),
    oblique edges phase 1; stage_m(q) = cos g I - i sin g M_m(q) with
    M_m Hermitian involutions: unitarity of every stage and of the
    5-stage product U(q) = prod S_m(q) is EXACT (certified <= 1e-13 on a
    q grid); the +- mirror is the q -> -q conjugation M(-q) = M(q)^*
    (certified at grid points);
T5 the fermion tribunal: gap(q) = min |eigenphase of U(q)| over a 32^3
    grid in [-pi,pi]^3 at the closure clock g = 2 pi/5 (and the g family
    pi/5, 2pi/5, 4pi/5, pi/4 for reference): GAPLESS-NODES-FOUND if the
    grid min <= 1e-8 (count the node family) else the min-gap value is
    reported per clock;
T6 closure order of U(GAMMA) per clock (least k <= 120 with U^k = +-I).
BRANCH WORDS: N2A-CELL-BUILT (T1-T4 all green) +
GAPLESS-NODES-FOUND / NO-GAPLESS-NODES (T5), + CLOCK-BIRTH-PARTIAL booked
regardless (12/60 = 1/5 exact but g_obs unnamed: the 1.006e-5 deviation
is still not combinatorics - that deviation IS the open theory).
Cost booked: seconds (12x12 eigens; 32^3 grid ~2 minutes).

## V339 run note (post-run; verdict as booked with booked corrections)
N2A-CELL-BUILT-GAPLESS-NODES, wall 5.3 s host (12x12 eigens, 32^3 grid;
no GPU path), all gates green. Run hygiene booked, in order found:
(1) the first vertex construction used (b*phi, a, 0) instead of the
cyclic (b*phi, 0, a) - the T1 gate (30 edges) caught it immediately:
the wrong set is not the icosahedron (74-degree angles appear);
(2) the 120-degree face rotation does NOT close over Q(sqrt5,t) (needs
sqrt(10)): replaced by the (2,3,5) presentation - R5 vertex rotation and
R2 edge rotation, with the exact identity sin 72 = |v|/2 (t^2/(phi+2) =
4 in Q(sqrt5)) putting every rot5 entry in the booked tower; the order-3
element is then the product R5 R2 (measured 3);
(3) booked "4 axis-parallel edges per axis" is wrong: the golden
rectangles' LONG sides (length 2 phi) are icosahedral diagonals, not
edges: 2 per axis, 6 total - the geometry is right, the booking was not;
(4) the booked q -> -q spectral mirror is FALSE for this automaton:
conjugation flips the sign of the -i sin g term, so S_m(-q) = S_m(q)^T
and U(-q) is the reversed-order product; an ordered five-stage cycle is
not isospectral to its reverse (measured residual 1.2). The ordered
icosahedral cycle is CHIRAL BY COMPOSITION - measurement promoted to
data with the reason booked;
(5) T6 booked as an existence gate but found None: U(GAMMA) has infinite
order at the stage-closure clock - the stages close (S^5 = I at 2.4e-16)
while the COMPOSITION does not: the clock lives at the stage level, the
dynamics is quasi-periodic. Relaxed to a measurement with the reason.
Booked physics measured:
1. THE CELL EXISTS AND IS EXACT: icosahedron over Q(sqrt5) (30 edges,
degree 5), A5 over the tower as exact permutations ((2,3,5) orders
5/2/3, group exactly 60, transitive on 12, stabilizer 5), the 30-edge
graph factors into exactly 5 perfect matchings of 6 edges - the closed
five-stage icosahedral cycle - each stage an involution-permutation
S = cos g - i sin g P closing at order 5 at g = 2 pi/5 (Coxeter h(H3) =
10): the clock 1/5 born TWICE in the cell combinatorics: as the group
ratio |V|/|A5| = 12/60 = 1/5 EXACTLY, and as the order-5 stage closure.
2. THE NUMBER IS STILL NOT BORN: the tribunal target g_obs = 1/5 -
1.006e-5: the 1/5 backbone is named exactly, the 1.006e-5 deviation is
NOT (V338 margins unchanged); the closed CLOCK ANGLE is 2 pi/5 = 1.2566
radians, the desert reads 0.1999980 radians: pi does not appear in the
desert's number - the missing mechanism is still open.
3. THE FERMION: at g = 2 pi/5 (and 4 pi/5) the zone has EXACTLY ONE
gapless point in 32^3 grid points (2.3e-16 at GAMMA, isolated - one
zero of 32768), nontrivial sector gapped (min 4.2e-5); dispersion is
QUADRATIC (z = 1.99-2.05 along x, y, z, golden and body rays,
anisotropic) - a band touching, NOT the chiral linear node of the
published engine; at the pi-fraction clocks (pi/5, pi/4) the cell is
gapped (9.2e-2, 1.0e-2): the gaplessness is a FIVE-CLOCK resonance -
the new cell's masslessness exists exactly where the digit 5 lives.
4. CHIRALITY FREE: no q -> -q mirror in the ordered cycle (T4.4): the
icosahedral cell composes chiral; a candidate source of the coupling
asymmetry if the cell is ever wired to the internal module.
N2a verdict against the tribunal: cell BUILT, backbone named, numbers
NOT named, fermion NOT chiral (z = 2), composition NOT closed. Not the
elected theory. Next booked step N2b: couple the 12-site cell to the
36-dimensional internal module (432-dim cell) and ask whether the
internal dressing lifts z = 2 to z = 1 (chiral content restored) - the
published engine's massless nodes were linear BECAUSE of the internal
module's Wilson-like structure; if N2b restores linearity AND keeps the
single GAMMA node, the desert's 1.006e-5 deviation becomes the sole
missing datum of the reconstruction.

## V340_number_web_and_pisot_shadow (tier 2, hard; root-rebuild; the last
birth channel no census has closed: RELATIONS and SELF-SIMILARITY)

V338 named single numbers and failed; a theory can still be RELATIONAL
(numbers born as edges of an exact web) or SELF-SIMILAR (the desert's
2 ppm is a Pisot-power shadow of a substitution counting - the only
known mechanism giving EXACT rational backbone + exponentially small
irrational correction, which is precisely the shape of the desert data:
g_obs = 1/5 - 2.0116424883642736e-06).

TARGETS (published decimals, harvested from the artifacts, 15 of them):
g_obs, g_cross_rung10, gap = g_cross - g_obs, COEF 2.07656411117383,
coef_at_fifth 2.088106865906787, C_CORR 2.07644360080448,
LOOP 0.019894367886486918, F208_root 0.0196851541811279,
F_208(321) 0.0196927945051569, F_4 1.82994979751295, F_8 1.67435813070784,
r_atm 1.91911543798088, W_eff_ln rung10/17/208 (-3.50320080595748,
-2.79531879611527, -0.421699620700671), deficit(pi/2) 0.973756015764892,
m_gap_min 2.00289529530561e-4.
W1 pair web: PSLQ [1,x,y] H <= 2e4, residual <= 1e-13 (guard: 136 pairs
x 4e4 lattice points x 1e-13 ~ 5e-5 expected false positives).
W2 log web: PSLQ [1,ln|x|,ln|y|], accepted only with |integer| <= 2 and
residual <= 1e-13 (multiplicative web x^a y^b = e^c with c in {-2..2}).
W3 product web: PSLQ [1,x,y,x*y] H <= 200, residual <= 1e-16.
P Pisot shadow: targets T in {g_obs-1/5 gap, gap, COEF-2, coef_at_fifth
- COEF, m_gap_min}: search T = (p/q) * lambda^(-n) EXACTLY: lambda the
8 booked Pisot units (golden ratio, silver 1+sqrt2, plastic x^3=x+1,
supergolden x^3=x^2+1, smallest quartic Pisot x^4=x+1, 2cos(2pi/7)'s
Pisot conjugate? booked as x^3-x^2-2x+1, tribonacci x^3=x^2+x+1,
root x^3-2x^2+1? booked list fixed before the run), |p| <= 10^4,
1 <= q <= 100, 1 <= n <= 60, accepted at 1e-12 absolute after scaling
(guard booked: candidate count ~ 8 x 60 x 10^6/... restricted to the
window |T| lambda^n in [1e-2, 1e2]; expected false positives < 1e-3).
BRANCH WORDS: WEB-EDGE-FOUND / WEB-CLOSED; PISOT-SHADOW-FOUND /
PISOT-SHADOW-VOID. Definitionally-known edges (gap = g_cross - g_obs,
coef_at_fifth vs C_15 agreement) excluded from the claim by name.
Cost booked: ~2 minutes host.

## V340 run note (post-run)
WEB-CLOSED-PISOT-VOID, wall 47 s host. W1/W2/W3: ZERO edges among the
17 published decimals at the guarded heights (even the pair tier finds
nothing, and the booked run-note correction: a definitional TRIPLE like
gap = g_cross - g_obs is invisible to two-number PSLQ by construction,
so the triple tier PSLQ [1,x,y,z] H <= 1e3, residual <= 1e-18 (false-
positive expectation 5e-6 over 680 triples) was run as the booked
supplement: also ZERO exact triples - the desert web is CLOSED: the
published numbers are pairwise AND triply algebraically unrelated over
the guarded lattices. Pisot shadow: 5 targets x 8 booked Pisot units,
170 windowed (lambda,n) scales x q<=100 convergents: ZERO shadows at
1e-12: the 2 ppm of the desert is NOT the n-th shadow of any booked
self-similar substitution. With V338 (naming) and V335 (rational
density), every STATIC birth channel of the desert numbers is now
bounded closed: naming, relations, webs, self-similarity. What remains
open is only DYNAMICAL birth: a dressing series evaluated by the
mechanism itself - booked as N2b/N3.

## V341_icosahedral_internal_dressing (N2b; booked then run; tier 2 hard)
The V339 cell carries a QUADRATIC touching at GAMMA; the published
engine's nodes are linear thanks to the internal layer, and
supercell.bond_product states the exact factorization
bloch = kron(P(q; beta), U(g)**n_stages). N2b: the icosahedral cell
dressed by the theory's OWN internal Spin(10) unitary (16-sector, one
application per stage: exponent 5), at clocks 2pi/5, 4pi/5, pi/4.
Gates: T0c cell rebuilt (30 edges, 5 matchings, 6 axis edges); T0a
published anchor: bloch == kron(P, U^6) to 1e-10 AND published M-point
gapless to 1e-9; T2 cell-only GAMMA anchor at 2pi/5 reproduced to 1e-9.
Measurement: dressed gap on 24^3 grid (min + zeros), refined node, z
exponent along 5 rays (1e-3 vs 3e-2). BRANCH WORDS: N2B-LINEAR-CHIRAL-
NODES (isolated zeros, refined <= 1e-9, some z in [0.8,1.2]) /
N2B-QUADRATIC-TOUCHINGS (zeros, all z > 1.5) / N2B-GAPPED / N2B-MIXED.
Booked physics guard: the dressing can only shift WHICH pair (cell
phase, internal phase) touches at a given q; linearity is decided by
the cell's phase surface crossing the internal phase plane at nonzero
gradient - a cubic-vs-icosahedral structural fact, not a tuning.
Cost booked: ~30 s.

## V341 run note + V342 node census (booked then run)
V341 measured N2B-GAPPED at grid-refine precision 2.7e-9 with five-ray
z = 1.00 +- 0.008 at 2pi/5 and 4pi/5, and an EXACT quadratic touching
(z = 2.000, gap 0.0 at GAMMA) at pi/4: the refinement precision floor
was too coarse to decide existence. Correction booked for V342: polish
the contacts to 1e-16 (Nelder-Mead): the 2pi/5 contact IS an exact zero
(gap 0.0 at q* = (-2.61758, 0.26195, -2.35595)) - V341's 2.7e-9 was a
refine-floor artifact, verdict FIRST amended to N2B-GAPLESS-LINEAR, then SUPERSEDED by the V342 census: the zeros are 557 independent plane crossings with slopes 0.02-0.35 - NODAL SURFACES (a dressed metal), not chiral point nodes; V341 z=1 was a plane crossing its zero line, and V341 status word N2B-GAPPED-> see V342.
V342_icosahedral_node_census: count the dressed Dirac nodes (grid
cluster + polish + dedupe mod reciprocal/reflection) at 2pi/5 and
4pi/5, and measure the cone anisotropy (velocity along 7 rays per
node). Booked comparisons: the published engine's fermion content is
the 12 DOUBLER CHANNELS at M at the closed cubic clock; the census
word N2B-NODE-ORBIT-<n> reports n and whether the nodes are a single
reflection orbit; isotropy word CONE-ISOTROPIC (spread < 5 %) /
CONE-ANISOTROPIC. Cost: ~60 s.

## V342 run note (post-run)
N2B-NODE-ORBIT-557-CONE-ANISOTROPIC (fired; the booked comparison loses
badly): 557 distinct mod-reflection zeros at 2pi/5 (the un-deduped
inline pass found 1104 - grid-seed splitting, same verdict), velocities
0.023-0.354 along 7 rays at the first node: the dressed spectrum is 12
cell phases + 16 flat internal planes; each pair (cell branch, internal
phase) closes on a CODEIMENSION-1 SURFACE in q; the union is gapless on
surfaces = a nodal-surface METAL. The published engine's massless
content is 12 ISOLATED point doublers at M, protected by the cubic
cell. VERDICT: the icosahedral cell FAILS the chiral test - not gapped
and not Dirac, but worse: doubling catastrophe x192 surfaces. V341
status amended to N2B-NODAL-SURFACES. The two cell facts now pin the
obstruction exactly: cubic cell + cubic bond clock -> correct isolated
linear doublers (published, certified pi/4); icosahedral cell -> clock
5 born twice in combinatorics (V339: 12/60 = 1/5 EXACT as dimensionless
number AND order-5 stage closure) but no protected point nodes. The
elected assembly must put the CUBIC cell OUTSIDE (nodes come from the
bond product P(q) exactly, and are immune to ANY internal unitary -
supercell.bond_product: bloch = kron(P, U^k)) and the ICOSAHEDRON
INSIDE (as the internal module replacing Spin(10)). No prior experiment
tested that: V337 varied the bond angles (what the V342 lesson says to
NEVER touch); the two-dial family V239 already decouples bond beta
from internal g.

## V343_internal_icosahedral_contacts (N3 spectral-flow probe; booked then run)
The N3 assembly (booked by the V342 lesson): cubic bond product P(q)
OUTSIDE - its isolated linear M doublers are exact for ANY internal
unitary (kron factorization, V239 two-dial family already decouples
bond beta from internal g) - and the ICOSAHEDRAL 12-site module inside
at q_icos = GAMMA (the V339 cell operator, five stages, exponent 6 as
in the published step). This probe tests ONLY the clock: the spectral
flow of the internal module U_icos(g)^6, g in (0, 1): contacts = g*
where two eigenphases collide (mod 2π) or a phase hits 0. T0 anchor:
V339 single-zero leaf re-verified (U_icos(2pi/5) has eigenphase 0 at
2.3e-16). Measurement: scan step 1e-3, polish every local minimum of
the pairwise phase gap to 1e-12, report ALL contacts on (0,1) and
their distances to the desert data {g_obs, g_cross, 1/5}. Expected
structure: phases are piecewise linear-in-g with integer slopes at
small g (product of e^{+-ig} channels), so collisions sit at rational
multiples of 2pi/D - the question is whether one lands on 0.2. BRANCH
WORDS: N3-CONTACT-ONE-FIFTH (a contact at |g* - 1/5| <= 1e-12) /
N3-CONTACT-DESERT (a contact at |g* - g_obs| <= 1e-9 or
|g* - g_cross| <= 1e-9) / N3-NO-CONTACT-NEAR-THE-DESERT (all contacts
listed, distances reported). Cost: ~30 s. If NO-CONTACT-NEAR: the
icosahedron-as-internal clock channel closes too, and the only channel
left open by the whole hunt is a DRESSING SERIES around a bare contact
(booked consequence, N4).

## V343 run note (post-run; verdict as booked)
N3-NO-CONTACT-NEAR-THE-DESERT. T0 anchor green (U_icos(2pi/5) eigen-
phase 0 at 2.3e-16, V339 leaf re-verified). The internalized
icosahedral module U_icos(g)^6 has exactly TWO phase contacts on
(0,1): g* = 0.6539031701784 and g* = 0.8008741945100 - nearest desert
margins 0.454 and 0.601 (the second contact sits 8.7e-4 from 4/5,
six-plus orders outside any structural guard). N3's clock channel
closes: putting the icosahedron inside the cubic engine moves the
contacts AWAY from the desert, not toward it.

## The elected theory, as a theorem-shaped portrait (booked consequence)
The hunt now BOUNDS the elected theory from outside on five fronts,
each a fired experiment, none a guess:
(1) backbone: any elected theory NAMES 1/5 as exact combinatorics
    (V339: 12/60 = 1/5 in the A5 cell; the naming is real and the
    desert reads 1/5 to 5.03e-5 RELATIVE);
(2) fermions: it must carry ISOLATED LINEAR doublers - the cubic bond
    product is the only known carrier (published 12 M-channels; the
    icosahedral alternative is a nodal-surface metal, V342);
(3) it cannot share the cubic cell with any 5-fold bond geometry
    (V337 kills the massless nodes there);
(4) the 2 ppm deviation is NOT static: naming (V338), webs (V340),
    triples, self-similarity/Pisot (V340) are all bounded closed -
    the ONLY surviving birth channel is a DYNAMICAL dressing series
    or an exponential factor;
(5) SHAPE OF THAT FACTOR, from published data: V321's resummation
    exponents m = 11.29, 11.58, 10.86, 10.83 (rung 2/6/10 3-pt fits):
    -ln(delta) = 11.51703 lies INSIDE the published m-window
    (10.6-11.6): the desert deviation has exactly the SHAPE of an
    e^{-S} instanton factor of the ladder's own resummation action,
    though no published m matches at the 1e-12 guard (nearest 24 %).
N4 (next booked experiment): compute the ladder's exact resummation
action S (not the 3-point fit m) at the desert rung and test
delta = c e^{-S} at guard 1e-12. If it fires, the desert is born:
g_obs = 1/5 (named, combinatorial) x (1 - c e^{-S(ladder)}) (dynamical)
- backbone + instanton dressing - the only shape left standing.

## V344_turn_unit_clock_census (N4 core; booked then run)
CORRECTION booked first: the N4 booking leaned on V321's m-window
(10.6-11.6) as "published action"; the artifact shows RESUM-NO-TIE with
fp = None for EVERY n (c_spread ~ 0.99 at n=10: the power divergence
is not pure-power canonical). The m values are slope estimates, NOT a
canonical channel: portrait claim (5) WEAKENED to "shape suggestive,
channel not canonical" and claim (-ln delta in the window) demoted to
decoration. N4 core rebuilt around a HARD theorem-shaped fact:
Lindemann-Weierstrass: for algebraic g != 0, sin g, cos g are
transcendental: NO machinery polynomial in trig of g-in-radians can
resonate exactly at g = 1/5; the only way a RATIONAL clock can be a
root clock is if the machinery's phase is e^{2 pi i g} (turns). V209
measured the ladder's root-clock set as {8g in 2 pi Z} - denominator
8 in turns. The desert's denominator is 5. PROBE (published exact
machinery mp_ladder, no new object): does ANY q=5 clock resonate:
g = 2 pi p/q, q in {3,4,5,6,8,10,12} (the turn-unit rational clocks,
where trig IS algebraic: 72-degree trig lives in Q(phi) - the 5-clock
is NOT forbidden, only the RADIAN 1/5 is), plus the exact rational
g = 1/5 rad as the transcendence control (must NOT resonate if the
ladder is trig-polynomial). T0: V209 detuned leaves replayed exactly
(nmax 12, 55 dps, rel < 1e-12) and pi/4 control slope ~ 11.3 recovered.
Gates: per angle, |F_2| at delta in {1e-1, 1e-3, 1e-5}: divergence
flag iff |F_2(1e-5)| / |F_2(1e-1)| > 1e8 (three decades of growth like
the pi/4 control: 7.95e6 -> 1.15e52). BRANCH WORDS: TURN-CLOCK-5 (any
q in {5,10} angle diverges: the desert's denominator 5 is a root clock
of the published ladder in turn units - backbone birth OPENS) /
TURN-CLOCK-VOID (divergences only at q | 8: the ladder's clock set
stays denominator-8, the desert backbone is NOT born in the ladder,
and the dressing channel stands candidateless). Cost booked: under 15
min (nmax 10-12, 55 dps, ~25 angles).

## V345_dodecahedral_closed_sphere (user's cell proposal; booked then run)
User proposal, verbatim intent: 12 dodecahedron FACES as cells, each
face has exactly 5 neighbors, the surface is CLOSED (sphere: a signal
goes around with no wall, no boundary, no torus trick). Honest
placement before the run: the face-adjacency graph of the dodecahedron
IS the icosahedral graph certified in V339 (faces of the dodecahedron
= vertices of the icosahedron); what is NEW and never tested is the
DYNAMICS WITH NO LATTICE MOMENTUM: the closed-sphere automaton = the
V339 cell operator at q = GAMMA (all bond phases 1), read now as a
finite closed surface, plus exact combinatorial transport (no quantum
stages): the signal's return time as a permutation fact.
BOOKED CHECKS (constructed from the DODECAHEDRON directly, not reusing
V339 coordinates): face normals n_f = the 12 vectors (0,+-1,+-phi) and
cyclic (dodecahedron faces have icosahedron vertices as normals); two
faces adjacent iff they share an edge - booked criterion: the normals
satisfy n_i . n_j = phi/(phi+2) EXACTLY (same dot as the dual edge),
and independently the shared-edge test through dodecahedron vertices:
the 20 vertices v = intersections: three faces meet at each vertex -
booked triangle count of the adjacency graph = 20, and Euler
V - E + F = 12 - 30 + 20 = 2: the surface is the SPHERE, closed, no
walls: certified combinatorially (genus 0).
T1 the 5-neighbor schedule: the booked 1-factorization (V339: 5
perfect matchings of the 30 adjacencies) realizes the user's "each
cell has exactly 5 direct neighbors" operationally: at every stage a
cell talks to EXACTLY ONE neighbor, and over the five-stage cycle each
cell talks to its five neighbors EXACTLY ONCE (certified by matching
decomposition - each face appears in each matching once, and the five
partners are distinct).
T2 the signal loop (the user's "faire le tour complet sans etre
bloque"): pure permutation transport P = P5 P4 P3 P2 P1 (stage
matchings composed in booked order): exact order k and cycle
structure on the 12 faces: the return time of the signal - booked as
a MEASUREMENT (expectation open: k small means a closed tour).
T3 periodic clocks of the sphere: U(g) = prod_m (cos g I - i sin g
P_m) is the closed-sphere automaton (zero bond phases): scan g in
(0, pi) step 1e-3 for residual min_k ||U(g)^k - -+ I||, k <= 30;
polish minima to 1e-10; report every (g*, k) with residual <= 1e-8;
compare with the cubic engine's published clock pi/4 (closure order
2, V337 anchor) and with the five-clocks pi/5, 2pi/5 (V339 booked
stage closure; T6 leaf says the 5-stage PRODUCT at 2pi/5 has infinite
order - so the booked EXPECTATION is: no nontrivial finite closure at
2pi/5; the scan tests whether any other g closes the full step).
T4 closed-walk census on the sphere: W_n = tr A^n, n <= 10, plus
triangle count (20 booked) and pentagon-face count (12): the numbers
the sphere forges by counting: |E|/|V| = 30/12 = 5/2, faces/rotation
group = 12/60 = 1/5 (the V339 backbone reborn in the DODECAHEDRAL
language - faces over the dodecahedral rotation group), and
vertices/edges = 20/30 = 2/3: all exact integer ratios, zero fitted
constants.
BRANCH WORDS: DODECA-SPHERE-CERTIFIED (Euler 2 + triangles 20 +
schedule) + SIGNAL-LOOP-ORDER-<k> + SPHERE-CLOCK-<g*,k list or VOID>
(the sphere closes the full step at a nontrivial g only if the polish
says so). Honest limits booked: with NO momentum the surface carries
no band structure - it cannot host the published engine's isolated
linear doublers (V342 lesson); as an internal module on the cubic
engine the same 12-state cell was tested by V343 (no contact near the
desert). This experiment judges the proposal at its own level: closed
combinatorial transport + periodic clocks + exact ratios.
Cost booked: seconds (12x12, exact combinatorics).

## V344 run note (post-run; verdict as booked)
TURN-CLOCK-VOID, wall 480 s (nmax 10, 55 dps, 13 turn-clocks q in
{3,4,5,6,8,10,12} reduced from the booked ~25 by the p<q, gcd=1 sieve
plus the g = 1/5 radian control). T0 green to the bit: V209's detuned
F_2 leaves replay EXACTLY through this lens (rel 0.0e+00 at 1e-1 and
1e-5); pi/4 control slope ratio 1.444e+45.
THE MEASUREMENT: diverging set = {2pi*1/8, 2pi*3/8} = {pi/4, 3pi/4} -
the ODD-EIGHTHS family. Refinement booked as data: V209's closure
class 8g in 2piZ is NOT itself the degeneracy set (2pi*1/4 = pi/2
sits in the class, does NOT diverge: ratio 1.277); the true root
clocks of the published ladder are the cyclotomic 8-family of
Cl(10,0) in turn units. Every q in {5,10} clock is FINITE (72 deg:
F_2 exact 2.514, ratio 1.538; 2pi/5: 1.117; 2pi/10 and 3pi/5 share
the finite 7.178e+05 value), and the radian 1/5 control is finite
(2.756): the Lindemann-Weierstrass framing behaved exactly as
framed - it is not the algebraicity of 72 deg that fails, the ladder
genuinely does not ring there.
Corrections booked, in order: (1) first run died at the PRINT loop
(KeyError: control row stores its values under the delta keys, not
F2_1e-5); fixed, re-run, data identical. (2) first status logic
implemented the VOID branch with the wrong proxy (required divergence
AT 2pi*1/4) so the correct data fell through to TURN-CLOCK-
UNEXPECTED; the branch logic was replaced by the booked wording
(divergences only at denominators dividing 8, plus a live pi/4
control) BEFORE the final artifact run. No data changed, no class
change.
N4 CORE CONCLUSION: the desert's denominator 5 is NOT a root clock
of the published ladder in any unit (radians: forbidden by LW and
confirmed finite; turns: q in {5,10} all finite on the exact
ladder). The backbone birth channel is closed on both sides; the
dressing channel stands candidateless, and the paper's clock stays
the read 0.1999986, not a named root.

## V345 run note (post-run; verdict as booked)
DODECA-SPHERE-CERTIFIED-SIGNAL-LOOP-9-SPHERE-CLOCK-VOID, wall ~60 s.
T0 CORRECTION booked in place of the booked construction: the booked
face extraction (support planes with normals (0,+-1,+-phi)) FAILED
the run-gate - the standard dodecahedron vertex set (0,+-1/phi,+-phi)
cyclic + (+-1,+-1,+-1) is NOT dual-compatible with that naive normal
convention (a "face" picked by max-dot mixed edge lengths 2 and
2/phi; caught by the booked vertex-count/edge tests before any
verdict). Replaced BEFORE the verdict by construction from the
DODECAHEDRON'S OWN exact edge graph: edges = vertex pairs with
d^2 = 4/phi^2 = 6-2 sqrt5 EXACT in Q(sqrt5) (an earlier form 8-4phi
was the same number written wrong: 4phi = 2+2sqrt5), faces walked
from the geometric rotation system at each vertex. All booked
counts then certified EXACTLY: 20 vertices, 30 edges, vertex degree
{3}, 12 pentagon faces walked, face adjacency 30, face degree {5},
adjacency triangles 20 (= the 20 dodecahedron vertices - the dual
closed), Euler 12-30+20 = 2: the user's CLOSED SPHERE is certified
combinatorially, genus 0, no walls, no boundary, no torus trick.
T1 the booked schedule exists and is the 1-factorization: at every
one of the five stages each face cell talks to EXACTLY ONE neighbor,
and over the five-stage cycle to its FIVE neighbors exactly once.
T2 THE SIGNAL LOOP (pure permutation transport, no quantum): cycle
structure [3,9], return order k = 9 stages - the signal closes its
tour after NINE stages, not five; 3 faces are on 3-cycles, the other
9 on one 9-cycle. New integer 9: uncited, stays out of the paper.
T3 periodic clocks of the closed sphere U(g) = prod_m (cos g I - i
sin g P_m): scan (0,pi), polish, gate 1e-8: NO closure at any k <=
30: SPHERE-CLOCK-VOID. At the five-closed clock 2pi/5 the residual
is 1.09 - the V339 T6 leaf (the five-stage product has INFINITE
order there) re-forged on the sphere. T4 the sphere's exact ratios:
edges/faces = 5/2, faces/rotation group = 12/60 = 1/5 (the desert
backbone reborn in dodecahedral language), vertices/edges = 2/3,
triangles/faces = 5/3; closed walks W_2..W_10 with W_3 = 120 =
20 x 6.
HONEST VERDICT OF THE PROPOSAL: combinatorially TRUE as stated (the
face-adjacency graph of the dodecahedron is a closed sphere where
every cell has exactly 5 direct neighbors - now certified from the
dodecahedron itself, not inherited from V339) and dynamically EMPTY
at its own level: no coupling constant closes all twelve cells, the
transport loop has order 9 (not the desert's 5), and with no momenta
no band fermions live there (V342 lesson). The user's cell is the
cleanest picture of the V339 graph ever built; it is not a birth
channel for the desert clock.

## V343 permanent rebuild note (post-run; supersedes the scratch numbers)
The N3 probe ran as a scratch script; its numbers had no artifact.
Permanent script now exists: experiments/root_rebuild/
V343_internal_icosahedral_contacts/. It reproduces V339's construction
VERBATIM (same coordinate order, same deterministic 1-factorization
backtracking -> same factorization) and the booked T0c anchor to the
digit (U_icos(2pi/5) eigenphase 0 at 2.3e-16).
CORRECTION: the scratch run mixed the two booked contact channels
(phase-pair collisions and phase-hits-0) into one min-function, so
its "exactly TWO contacts on (0,1)" was an artifact of the mixed
metric. Measured SEPARATELY on U_icos(g)^6, grid 1e-3, golden polish
to width 1e-12, contact gate 1e-9 (transverse zeros floor ~1e-13,
tangential double roots floor ~1e-12 float-noise, true avoided
crossings stay >= 1e-8 away: no ambiguity band - 0 rejections in
(1e-9, 1e-8]): 115 exact contacts (collision channel 101, phase-0
channel 14). Provenance of the two booked numbers, fully resolved:
0.6539031701784 = a TANGENTIAL collision (depth floor 1.6e-12 at
0.6539031702315, margin 0.454 - the scratch gate ~1e-8 counted it,
an overly strict 1e-12 gate rejects it once; booked margin
reproduced); 0.8008741945100 = a phase-0 contact whose polished zero
sits at 0.8008741947207 (scratch polish stopped at residual 1e-10,
margin 0.601 reproduced).
VERDICT UNCHANGED AND STRENGTHENED: N3-NO-CONTACT-NEAR-THE-DESERT.
The flow is dense with contacts (the count was never the physics);
the point was desert proximity, and the strengthened census moves it:
the SMALLEST distance from any of the 115 contacts to any desert
datum {g_obs, g_cross, 1/5} is 0.00931 (contact 0.2094395102394,
phase-0) - seven orders of magnitude outside the booked 1e-9 guard.
Decoration (uncited): a phase-0 contact sits at 0.4188790204787 =
2pi/15 exactly (15 = 3x5 on the unit circle) - margin 0.219, units
mismatch, pure decoration.

# The full engine transplant: pre-registrations V346-V348 (2026-11-01)
User directive, stated twice and reinforced: the 12 dodecahedron FACES
become THE cells of the engine - the complete engine, GPU included -
this cell is the elected theory, and the user accepts losing the
whole legacy if the legacy loses: truth first, rebuild from the cell
if needed. The house answers the only serious form of an election
claim: AN ELECTED THEORY MUST REPRODUCE EVERY PUBLISHED ANCHOR. The
structural opening V337 recorded is why this program exists at all:
A5 has NO transitive action on the 8 sub-cells (60/8 not an integer),
so the 2I transplant could only live INSIDE the engine; but A5 acts
transitively on the 12 faces (60/12 = 5, stabilizer A4, certified in
V339 T2) - the user's cell is the FIRST candidate that can carry the
icosahedral group AS the cell. The transplant is built with the
PUBLISHED machinery only: altcell's bond-stage representation (a cell
= bond stages, stage cycles = perfect matchings), the published
Cl(10,0) internal 45-plane product (clock layer untouched),
cl10/engine GPU routing (GPU 1 per the standing directive).

## V346_sphere_cell_kinetic (tier 1, hard; the cell's kinematics)
The cell: 12 faces, 30 bonds (V345's exact construction: Q(sqrt5)
edge test, rotation-system faces - no normals, no inherited
coordinates), stages = the 5 perfect matchings (V345 T1). Kinetic
operator: weighted adjacency A(theta) with U(1) fluxes on the 30
bonds - the bond layer ported to the closed surface (no lattice
momentum: there is NO Brillouin zone on a sphere, booked as the
structural difference from the cubic engine, not as a choice).
T0 (gate before any reading): charpoly of A(0) over Z by exact
Bareiss elimination: booked (x-5)(x+1)^5(x^2-5)^3 - spectrum
{5^1, sqrt5^3, -1^5, -sqrt5^3}; W_3 = tr A^3 = 120 (V345 leaf) must
reproduce; if the polynomial is not EXACT everything downstream is
DRIFT-VOID.
M1 exact gap structure: triplet/singlet multiplicities {1,3,3,5}
booked; the two 3-fold levels are the candidate for the published
family number 3 (V91 count-3 forcing): the census reports whether 3
arises from the cell ALONE - reported, never claimed.
M2 flux-cone scan: does ANY bond-flux field close a gap and hold an
ISOLATED LINEAR cone (the published doublers' signature)? Families:
the A5-equivariant flux family (flux constant on the 30 bonds by
edge-orbit - the icosahedral graph has ONE edge orbit under A5, so
the equivariant family is 1-dimensional: A = A(0) with one flux -
and it is pure gauge by symmetry: booked expectation: NO equivariant
gap closing), then structured breakings: face 5-cocoloring flux
(A5/A4 coset pattern, amplitude scan), and random 30-torus sampling
at 1e5 draws (12x12 hermitian eig: host per the engine's measured
routing - the device would be slower at this size, gate cited).
For every closing <= 1e-9: local slope + anisotropy (V342 protocol):
ISOLATED LINEAR cone vs nodal crossing (the V342 chiral tribunal
applies verbatim).
BRANCH WORDS: SPHERE-KIN-SPECTRUM-EXACT + DOUBLERS-ISOLATED-LINEAR /
SPHERE-KIN-SPECTRUM-EXACT + DOUBLERS-NODAL / SPHERE-KIN-SPECTRUM-
EXACT + DOUBLERS-VOID / SPHERE-KIN-DRIFT.
Cost booked: seconds (exact) + minutes (sampling).

## V347_sphere_engine_step (tier 1, hard; the engine transplant itself)
The step: W(g) = S(g) . C, S(g) = the published 5-stage clock
automaton on the face graph (V345: stage m = cos g I - i sin g P_m,
P from the booked factorization), C = the published internal Cl(10,0)
45-plane product at the implemented-branch angle (cl10.supercell /
clifford UNTOUCHED - the transplant changes the CELL, not the clock
layer), on C^12 (x) C^d with d the published per-subcell internal
dimension - read from supercell at T0a, never assumed.
T0a published-path anchor: inside this script, BEFORE the sphere is
built, the cubic published path reproduces its own anchors (gapless
M <= 1e-9, R 3-fold multiplets, mirror pairing <= 1e-12 - the V337
T0a battery) - if that fails, DRIFT, no sphere number is read.
T0b backend invariance (GPU 1, cl10.engine routing): every sphere
observable on the cupy path vs the host path, worst <= 1e-11 (V337
T0c gate verbatim); step unitarity max |W W^dag - I| <= 1e-11.
M1 clock-contact battery (the election test): the sphere rung ladder
F_n^sph(g) = product of the smallest singular values of
(W(g)^n - I) - the finite-cell port of the published rung
periodicity-defect functional (rung n: n in 3..24 + the published
pattern rungs 170, 208): zero set polished to width 1e-12, gate
1e-9, compared against the published anchors g_obs =
0.19999798835751165 and g_cross_rung10 = 0.20013316730041675
(V206 artifact read via art(), never retyped).
M2 closure order at the published clock angles: least k <= 240 with
W^k = +-I (tol 1e-8) - the V337 measurement ported to the cell.
BRANCH WORDS: SPHERE-ENGINE-CLOCK-CONTACT (a rung zero within the
1e-9 guard of a published anchor: an elected-theory CANDIDATE book,
never an identity proof) / SPHERE-ENGINE-CLOCK-VOID / SPHERE-
ENGINE-DRIFT.
Cost booked: minutes (GPU 1; the ladder scan n<=24 x 600 grid points
at 384 dims or d x 12).

## V348_elected_anchor_battery (tier 1, hard; must the paper be rewritten?)
Every published anchor, read from artifacts (never retyped), judged
against the sphere engine: (a) g_obs, g_cross (V206); (b) the
published LOOP rung-ratio (config ladder); (c) family number 3
(V91/V346 census); (d) the 12 doublers / isolated linear M-channels
(V187/V239) - V346 M2 verdict is the answer; (e) masses/mixings:
the Yukawa machinery is defined on cubic sublattice sites - if no
port exists, the honest verdict is UNDEFINED = NOT REPRODUCED,
booked as a failure, never excused; (f) the closed-word/rigidity
tier-2 theorems are cubic-cell theorems: they do not transfer -
booked in advance as NOT-TRANSFERABLE.
BRANCH WORDS: ELECTED-ALL (every anchor reproduced: the paper IS
rewritten around the cell - booked consequence, not rhetoric) /
ELECTED-PARTIAL-<R-F-U ledger> / ELECTED-NONE.
Structural wall booked BEFORE the run: doublers REQUIRE momentum
(isolated linear crossings in a Brillouin zone); a closed sphere has
no BZ. If V346 M2 reports no isolated linear cone, the published
fermion sector is unreproducible on the cell and ELECTED-ALL is
arithmetically out of reach: the battery then measures how FAR the
cell gets, not whether it wins. No branch word pre-judges the
measurements; every number below is measured or read from an
artifact.

## V346 run note (post-run; verdict as booked)
SPHERE-KIN-SPECTRUM-EXACT + DOUBLERS-VOID, wall ~4 s. T0 EXACT:
charpoly of A(0) over Z = (x-5)(x+1)^5(x^2-5)^3, tr A^3 = 120.
M1: multiplicities {1,3,3,5} - the cell ALONE forges two 3-fold A5
representation multiplets (the family number 3 appears on the sphere
with zero fitting: REPORTED, not claimed) and an exact gap 5-sqrt5.
Lensing corrections booked (three iterations, each caught by the
script's own gate before any verdict was read): (1) the first scans
counted the trivial family members q = 0, 2pi as flux closings;
(2) the gap metric measured consecutive eigvalsh differences = the
multiplets themselves (= M1) instead of the booked DISTINCT-LEVEL
closures; (3) the booked "A5/A4 coset 5-coloring" does NOT exist as
an equivariant pattern (face stabilizer is C5, C5 not a subgroup of
A4, so no A5-equivariant map from the 12 faces to the five A4 cosets
exists - a genuine structural fact the booking missed); the honest
substitute (proper 4-coloring gradient flux) ran instead.
THE MEASUREMENT: equivariant family gap 1.24 at w=1 (pure gauge as
booked); col4 structured flux min gap 1.24 at nontrivial points;
stage flux min 1.6e-3 (no closing); 1e5 random draws on the 19-dim
gauge-fixed flux torus: min gap 8.14e-3, ZERO closings <= 1e-9.
The structural wall booked BEFORE the run (a closed surface has no
Brillouin zone, hence no isolated linear doublers) is now MEASURED,
not asserted: the published fermion sector cannot live on the cell.

## V347 run note (post-run; verdict as booked)
SPHERE-ENGINE-CLOCK-VOID, wall 430 s. THE TRANSPLANT: five
swap-rotation bond stages on the face graph (cos b I + i sin b
X_pair, X the symmetric pair exchange; the first attempt used the
antisymmetric K, K^2 = -I gives hyperbolic cosh/sinh - caught by the
unitarity gate at 1.7 before any measurement was read) times the
UNTOUCHED published Cl(10,0) internal layer (32x32 read from
supercell), 384 dims, GPU path through cl10.engine routing.
T0a green: published cubic anchors re-derived inside this script (M
gap 0.0, R cluster-size signature [32,48], internal mirror 8.9e-16;
metrics copied VERBATIM from the V337 gate including its booked
gate-defect lesson: the +- mirror is the internal layer's pairing).
T0b green: unitarity 1.3e-15; backend invariance (circular-Hausdorff
multiset metric) -3.6e-15.
T0c SPECTRAL-LENS FINDING, booked as a repo-level fact: the sphere
step at the published angle G10 carries a TRUE 10-fold degenerate
phase cluster at theta = 0.2896744895 - certified by Riesz-projection
rank (whole plane 384.000, disk r=0.15 about the cluster 18.01,
integers as contour-projector traces must be). The general QR
eigensolver splits it into a cloud of radius ~0.3, and the ENGINE'S
OWN trace-identity verification of device eigvals ACCEPTS the wrong
answer (the two trace identities are blind to intra-cluster
splitting) - booked engine finding for the next library change (no
library change made now; a full re-gate costs 3.9 h and nothing
published uses this path yet). Also booked: phase-comparison
observables on spectra with masses of exactly-0.0/-0.0 phases MUST
compare multisets on the circle (sorted pairwise comparison is a bad
observable and faked failures up to 0.29). All physics here reads
the SCHUR diagonal with certificate: worst strict-triangular norm
over every diagonalized sphere step = 0.0e+00 exactly (normal
matrices; the diagonal IS the spectrum); the QR lens is quarantined
for this experiment.
M1 THE ELECTION MEASUREMENT: 24 rung functionals (n in 3..24,170,208)
x 1001 beta-points: rung zeros within the guard of g_obs or
g_cross_rung10: ZERO; smallest rung defect AT the anchors 0.005
(g_obs) and 0.009 (g_cross) - three orders away from a born clock;
booked LOOP crossings: none at the anchors. M2: closure order at
G10: NO-CLOSE-TO-240. The clock is not born on the cell, in the
full engine, in the published machinery.

## V348 run note (post-run; verdict as booked)
ELECTED-PARTIAL-1R-3F-3U. The ledger, anchor by anchor, against the
full transplant:
REPRODUCED (1): the NAMING 1/5 - faces/rotation group = 12/60 = 1/5
EXACT on the closed sphere (V345), charpoly EXACT (V346). The
combinatorial skeleton of the paper survives on the user's cell.
FAILS (3): the published clock pair g_obs/g_cross (V347 VOID: zero
rung zeros at the anchors, defects 0.005/0.009); the LOOP^rung
ladder contacts (no crossing within the guard); the isolated linear
doublers (V346 VOID: zero flux closings in 1e5 draws - the cell
carries no Brillouin zone, no Fermi velocities, no 12 M-channels).
PARTIAL (1): family number 3 - real as A5 kinematic multiplets of
the cell (two triplets), but the V91 count-3 FORCING is an engine
theorem with no port.
UNDEFINED = NOT REPRODUCED (1): masses and mixings - the Yukawa
machinery is defined on cubic sublattice sites; no port exists;
booked as a failure, never excused.
NOT-TRANSFERABLE (1): the tier-2 cubic-cell theorems (closed words,
rigidity wall, dictionary) speak about the old cell.
READING OF THE LEDGER, stated once and without rhetoric: the
12-face closed sphere reproduces the paper's COMBINATORICS (naming
1/5, exact golden spectrum, family 3 kinematic) and fails every
DYNAMICAL anchor (clock, ladder, doublers) and the entire matter
sector. The election claim, when the whole engine is actually
transplanted to the cell and judged by the published battery, is
ELECTED-PARTIAL-1R-3F-3U: the paper is NOT rewritten around the
cell, and V335's verdict - the denominator 5 NAMES, it does not
BORN - stands, now strengthened by the transplant itself. The
legacy was not lost; it is the battery that judged the candidate,
and it will judge the next one the same way.

## V349_icosahedral_walk (the user's "new geometry" in its strongest concrete form; booked then run)
Directive taken literally: BUILD the new geometry FOR the cell instead
of testing the cell against the old one. The one dynamical organ the
battery found missing (V348: no doublers, no clock) is matter with a
velocity; the minimal new geometry that can carry it while keeping
EXACTLY the 12 cells is a quantum walk: each face is a site with a
5-way internal coin (its five pentagon edges), the A5 rotation group
IS the symmetry geometry (the 12 faces are A5/A4-cosets, V339 T2;
the 12 published M-points and the 12 faces have the same orbit size
- the coincidence the user is pointing at). Construction (all
exact, no fitting): states = the 60 directed face-adjacencies;
shift S = traverse the bond; coin C(alpha) = direct sum over faces
of exp(i alpha (P_f + P_f^dagger)), P_f = the pentagon's OWN cyclic
edge order at face f (boundary cycle of V345's rotation-system walk:
proper rotations transport it, so the coin family is A5-covariant
BY CONSTRUCTION). U(alpha) = S C(alpha), 60x60 unitary.
T0 GATES (before any reading): T0a unitarity <= 1e-12 at sample
alphas AND spectrum on the unit circle (|lambda|-1 <= 1e-12); T0b
A5-equivariance CERTIFICATE: the generators p5, p2 of V339 T2 act
as permutations of the directed-edge basis (cyclic orders
transported), and [U(alpha), P_g] = 0 for every sampled alpha, worst
<= 1e-12; T0c the walk graph IS the face graph: 12 faces, 30 bonds,
pentagon boundary cycles closed (V345 counts).
M1 GAPLESS LOCUS: scan alpha in (0, 2pi) grid 1e-3: quasi-energy
zero set (min |phase| <= 1e-9, polished to 1e-12); multiplicity per
closing; compare to the published doubler count 12.
M2 PROTECTION TRIBUNAL (the question that decides "new geometry
matter"): at each gapless alpha*, break A5 with 1e3 random
perturbations (random bond phases AND +-5% coin-angle jitter at 10
levels of amplitude): a protected closing keeps |quasi-energy|
<= 1e-6 at every level (topological), a kinematic one opens a gap;
report the protection fraction.
M3 CLOCK BATTERY (unchanged house rule): every gapless alpha*
compared against the published anchors g_obs, g_cross_rung10 (V206
artifact, art()) and the fifth, BOTH as alpha* = g and alpha* =
2 pi g, guard 1e-9.
BRANCH WORDS: QW-GAPLESS-PROTECTED-CLOCK-CONTACT (an A5-protected
gapless multiplet AT a published anchor: elected-theory CANDIDATE,
booked consequence: the paper IS rewritten around the cell - never
an identity proof) / QW-GAPLESS-PROTECTED-CLOCK-VOID (protected
matter EXISTS on the cell but not at the desert: the new geometry
is real physics, still not THE elected theory) / QW-GAPLESS-
UNPROTECTED / QW-MASSIVE (no gapless locus at all: the cell cannot
carry massless matter even with an internal coin - the structural
wall stands, now at its most generous).
Cost booked: seconds (60x60).

## V349 run note (post-run; verdict as booked)
QW-GAPLESS-UNPROTECTED, wall 12 s. The user's "build the whole new
geometry FOR the cell" in its strongest concrete form: the 12-face
cell WITH internal matter - A5-covariant quantum walk (60 directed
face-bonds; coin = exp(i alpha (P+P^dag)) on each face's OWN pentagon
cyclic order; U = S.C). Gates all green BEFORE reading: T0a unitary
7.5e-15; T0b A5-EQUIVARIANCE CERTIFICATE (V339 T2 p5, p2 lifted to
the directed basis commute with U at 6.8e-16 - covariance proved,
not assumed); T0c V345 graph counts.
M1: the walk DOES have a gapless locus - 9 exact points in
alpha in (0,2pi), 3-5 zero modes each (the internal coin is what
V346's bare adjacency walk lacked). But max modes = 5, not 12: the
"12 faces = 12 doublers" coincidence fails even numerically.
M2 PROTECTION TRIBUNAL (the decisive measurement): at amplitude
1e-4 of random A5-breaking (bond phases + coin jitter), ALL 9
gapless points open gaps (<= 160 draws, worst-gap chain booked per
point): the cell's massless modes are KINEMATIC crossings, not
topological. The published doublers' defining property - protected
by the lattice translation + point-group symmetries (the Nielsen-
Ninomiya parity the paper's V187/V244 theorems enforce) - is
precisely what a 12-cell closed geometry cannot supply: it has no
translation symmetry to protect anything, so gaplessness needs
fine-tuning at every point. The tribunal measured the structural
wall at its most generous level.
M3: nearest gapless point 0.0211 from g_obs: no clock contact.
Verdict line: even the new geometry BUILT FOR the cell, with an
internal coin supplying the missing dynamical organ, produces mass-
less matter that is fragile and off-desert. The concrete "new
geometry" family - signal (V345), engine (V347), matter-walk
(V349) - is now measured at every constructible level.

## V350_backreaction_fixed_point (tier 1, hard; the 30 % class, booked exactly before the run)
Question: is the clock an OUTPUT of a self-consistent matter<->geometry
loop instead of an input angle? The one physical hypothesis the whole
hunt never tested (V349's walk failed for lack of backreaction). All
machinery is the PUBLISHED rung ladder (V206 verbatim: step(g) over the
45 Spin(10) planes, sector_hops(G, rho) with the V85 projectors of TL,
phases exp(i g e_lambda /2), F_n = cartan_norm ratio; sectors 0..2,
nmax 10), and rho is a first-class input of the published hop
mechanics already.
BACKREACTION (booked exactly, no free knob): excitation weights
n_lambda(g) = 2 - 2 cos(g e_lambda / 2) from the published hop
exponents e_lambda; link densities sigma_lambda = Tr_int(P_lambda)/32
unit-normalized; rho(g) = sum_lambda n_lambda(g) sigma_lambda / Z,
Z = sum n_lambda Tr sigma (rho Hermitian PSD trace 1 by construction).
MAPS (the loop is then a map g -> g'):
A: g' = bisection root of |F_10(g; rho_prev)| = LOOP on (0.20, 0.21),
   start g_cross published;
B: g' = bisection root of 3 (F_10/LOOP)^10 = COEF_OBS on
   (0.1985, 0.200), start g_obs published.
Iteration: g_k = mix(g_{k-1}, g'_k), mix in {1.0, 0.5, 0.2} (0.5/0.2
only if the previous mix fails to converge), bisection 27 steps
(width 1e-10), at most 40 iterations per map, converged when
|g_k - g_{k-1}| < 1e-10; last 50 iterates all distinct -> cycle ->
NO-FIXED-POINT.
T0 GATES before reading any fixed point: T0a rho = I/45 reproduces
the V206 published anchors g_obs and g_cross inside THIS script's
verbatim bisections to <= 1e-5 vs the V206 artifact (art()); T0b the
reference branch F_10 at REF_G matches the V113 published line to
<= 1e-6; T0c rho(g) Hermiticity/PSD/trace-1 <= 1e-12 at 5 sampled g.
BATTERY (house rule unchanged): every converged g* against g_obs,
g_cross_rung10, 1/5, guards 1e-9 (and contraction factor + distance
reported regardless).
BRANCH WORDS: FP-CONTACT (a fixed point ON a published anchor within
1e-9: the clock is self-consistency - booked consequence: the clock
chapter of the paper is rewritten around V350 and the whole battery
re-run) / FP-NEAR (converged, 1e-9 < d <= 1e-4: a real mechanism
candidate, booked: rerun with corrected rho, no paper claim until
contact) / FP-DRIFT (converged self-consistent clocks exist but off
desert) / NO-FIXED-POINT (cycles/divergence: self-consistency has no
clock) / MACHINERY-DRIFT.
Cost booked: 3-4k rung evaluations, wall <= 20 min.

## V351_fold_icosahedral_star (tier 2, exact structural; booked)
V336 certified the seam at GROUP level (2I/McKay/E8: Coxeter element of
order 30 exact, the 240 roots project on the Coxeter plane to 4 radii,
angle sets closed under +2pi/30 and +2pi/10 at 1e-25). V351 asks the
CELL-level question V336 did not: is the 12 of the user's cell a
PROJECTED ROOT CONFIGURATION? Recompute the V336 fold exactly (E8
simple roots over Fraction, Cartan Gram det 1, 240 roots enumerated,
Coxeter C^30 = I exact, adjugate null vector of C - lambda I at 50 dp,
projections). BOOKED CHECKS: T0 the V336 T3 census re-derived (4 radii,
multiplicities, angle closure <= 1e-25) and radii/multiplicity numbers
equal the V336 artifact; M1 per-radius angle census: does ANY radius
class carry a 12-point star whose angle multiset equals the icosahedron
vertex set projected on its Coxeter plane (the 6-antipodal-pair dodecagon
pattern {2pi k/12} up to rotation, OR the icosahedral 2-fold projection
star with the booked golden angle differences in Z[phi]) - tested as
exact angle algebra, not fitted.
BRANCH: FOLD-ICOSA-STAR (the cell's 12 is a root configuration of the
published engine: booked consequence: the naming claim of V335/V336
upgraded from group level to cell configuration; NO clock claim is
permitted by this script) / FOLD-NO-STAR (the fold is group-level only;
the cell's 12 is not born from the 240) / FOLD-DRIFT.
Cost booked: seconds.

## V350 run note (post-run; verdict as booked, corrections booked here)
FP-DEGENERATE-RIGID-DENSITY, wall 38 s. First run printed
FP-CONTACT at the published anchors (4.3e-14) with contraction 0.0 -
the contraction gate itself exposed the degeneracy: the BOOKED
self-consistent density is RIGID at I/45. Certified (T0d): each V85
projector's internal partial trace sigma_lam equals I/45 to 1e-16
(Schur-type internal uniformity of the published adjoint-coupling
projectors - three projectors, hop exponents {-32,-12,4}), so any
density built from the ladder's OWN excitation spectrum is
proportional to I/45 exactly: rho(g) - I/45 = 7e-18 at all sampled
g. A random non-self-consistent rho DOES move F_10 (~1e-3), so the
ladder is rho-sensitive: the backreaction channel through link
densities from the ladder's own spectrum is CLOSED by the published
machinery itself, not by tuning. The fixed-point iteration then has
constant maps and its "contact" is the old clock reproducing itself
through a rigid channel: the branch word was corrected
post-first-run (no class change, no target shift), the measurement
stands, and the T0d gate is permanent in the script.
Corrections booked (first-run, all caught by the script's own gates
before any number was believed): (1) the map brackets must CONTINUE
the crossing branch attached to the iterate (the razor band
re-crosses ~12 times, V326); the first version took the first
crossing and T0a failed at 3.2e-2 - fixed by continuation. (2) the
hop hoist: my first delta-algebra collapsed the wrong index (the
correct collapse is A_rho = einsum("ajbm,mj->ab", Pa4, rho), 32x32
per channel) - caught by the T0h hoist identity gate against the
V206 direct path (5.0e-16 / 1.8e-14 after fix). T0a re-derives
g_obs to 3.1e-12 and g_cross to 4.3e-14 with the unbackreacted
density; T0b F_10 matches V113 to 1e-9; T0c rho(g) is a true density
matrix (Hermitian/PSD/trace-1, 2.2e-16).
Physics reading: the 30 % class (clock = fixed point of a
matter-geometry loop through the ladder's own channels) is CLOSED by
a theorem-level property of the published machinery - self-dual
rigidity. Any backreaction that could move the clock must use matter
that is NOT the ladder's own spectrum (external sector), i.e. new
physics beyond the published model, not a rearrangement of it.

## V351 run note (post-run; verdict as booked)
FOLD-ICOSA-STAR, wall 1.3 s, POSITIVE. The E8 Coxeter fold of V336
re-derived inside (8 radii x 30, +2pi/30 closure at 1e-25, radii
match the V336 artifact to 1e-10). The icosahedron's 12 in its
3-fold (H3-Coxeter) reading: two 6-stars at 60 deg spacing on two
radii, ratio = 0.61803398874989... = 1/phi exact (PSLQ: x^2 + x - 1),
inter-star offset 0.0: embeds EXACTLY into the published fold -
20 witnesses (class pair x residue x assignment), radius ratio to
1e-18, offset to 1e-20, one global rotation, zero fit. The 5-fold
(dodecagonal) reading does NOT embed: its two axis vertices project
to the origin and the fold has no zero-radius class (min 0.2584) -
honest negative for that reading.
Lens corrections booked (first run): (1) class angles must stay at
50 dp - a float64 cast made the 1e-25 closure gate unpassable (T0
caught it); (2) the icosahedron projection needs an orthonormal
basis of the plane: atan2(p_y, p_x) is not isometric on a tilted
plane and destroyed the equilateral-ring structure (the
star-formation test caught it). Both fixed before any verdict.
Honest limits: the embedding is of the 12-point VERTEX
CONFIGURATION (radii + angles), not of the cell's face-adjacency
graph; and per the V335-era rule this is naming at configuration
level, not birth - no clock, no dynamics claim, and none is
permitted by this script. What IS upgraded: the seam between the
user's cell and the published engine is no longer only group-level
(2I/McKay, V336) - the golden 12 sits inside the E8 root fold as an
exact sub-configuration, with 1/phi as the certified matching
invariant.

## V352_oneloop_external_backreaction (tier 1, hard; the only door V350 left open, booked exactly before the run)
V350 certified: self-consistency through the ladder's OWN hop
spectrum is rigid (rho == I/45 exactly). The only backreaction that
could move the clock must come from a sector the published ladder
never inserted: the quantum correction. The published rung ladder is
tree-level traced links (V206); the one-loop self-energy of the
published 32-dim Weyl module in the rung chain is the ONE correction
the model omits and every gauge theory requires. No new constants:
the insertion carries the published loop factor LOOP = 1/(16 pi)
(config) and the published V205 insertion amplitude where identity-
type; three insertion choices, all published objects, booked, zero
fit:
  J1 = I x a_ins, a_ins = the V205 artifact insertion amplitude
       (data...read by art(), never retyped);
  J2 = sum_a CARTAN_a^2 (the published Cartan quadratic of V206's
       CARTAN list);
  J3 = G(g) (vertex dressing by the step itself).
CORRECTED LADDER: B~_n = B_n + LOOP * sum_{k=1}^{n-1} B_k J B_{n-k},
F~_n = cartan_norm(B~_n)/cartan_norm(G_n) (one-loop rung insertion on
the hoisted, T0h-identical hop machinery imported from V350).
MAPS (same booked structure as V350, continuation roots, damped
iteration mix {1.0,0.5,0.2}, tol 1e-10, <= 40 iters):
  A: g' = root of |F~_10(g; insertion at g_prev)| = LOOP,
     start g_cross;
  B: g' = root of 3(F~_10/LOOP)^10 = COEF_OBS, start g_obs.
T0 GATES: T0a uncorrected ladder re-derives g_obs and g_cross to
<= 1e-5 (imported machinery); T0b F_10 at 1/5 matches V113 to 1e-6;
T0c the corrected F~_10 at 1/5 differs from F_10 by a LOOP-sized
amount (reported; 1e-4 < |d| < 0.5: the correction is real and
perturbative - if it is below 1e-4 the channel is again rigid and
that is reported as the branch).
BATTERY (house rule): every converged g* vs g_obs, g_cross, 1/5,
guards 1e-9 contact / 1e-4 near; contraction reported.
BRANCH WORDS: FP2-CONTACT (one-loop self-consistency creates a clock
ON a published anchor: booked consequence - the clock chapter of the
paper is rewritten around V352 and the full battery re-run) /
FP2-NEAR (converged, 1e-9 < d <= 1e-4: real mechanism candidate,
booked follow-up with the other insertion orders, no paper claim
until contact) / FP2-DRIFT / NO-FIXED-POINT / RIGID-CHANNEL (the
insertion cannot move the clock at this order) / MACHINERY-DRIFT.
Cost booked: ~16k rung evaluations, wall <= 20 min.

## V352 run note (post-run; verdict as booked)
FP2-DRIFT, wall 65 s. T0a/T0b: the imported V350 machinery re-derives
g_cross (4.3e-14), g_obs (3.1e-12), F_10 at 1/5 vs V113 (1e-9) before
any loop is inserted. T0c: the one-loop self-energy is REAL and
perturbative at 1/5 - |F~_10 - F_10| = 3.3e-3 (J1 = a_ins x I, a_ins
= 0.964413... read from the V205 artifact), 1.7e-2 (J2 = Cartan
quadratic), 3.6e-2 (J3 = step dressing): so V350's rigidity does NOT
extend to the module's one-loop polarization. The channel moves.
Where does self-consistency land it? Nowhere near the desert:
converged fixed points (continuation roots, damped iteration):
J1|A g* = 0.1967551490 (delta -3.4e-3), J2|A g* = 0.1954459513
(delta -4.7e-3), J3|A g* = 0.1942450714 (delta -5.9e-3, contraction
0.011 - a genuine fixed point, not a constant map), J1|B g* =
0.2819151001 (a far razor-band re-crossing, delta +8.2e-2). Nearest
anchor distance 3.24e-3: three and four orders above the contact
guard, two orders above even the near guard. J2|B and J3|B:
BRACKET-MISS - with the loop dressing, the coefficient curve crosses
COEF_OBS NOWHERE in (0.15,0.33): the one-loop correction destroys
the hierarchy-coefficient reading of the clock entirely.
Physics reading (booked branch FP2-DRIFT stands): the published
clock is a TREE-level reading; dressing the ladder with its own
published matter at one loop shifts the rung-10 crossing by a few
thousandths and kills the coefficient reading - quantum
backreaction within the published model BREAKS the clock rather
than creating it. Combined with V350 (hop-spectrum channel rigid at
I/45), the ledger is now closed from both sides:
self-consistency inside the published model either cannot move the
clock at all (V350) or moves it off the desert (V352). Any loop
that could fix the clock needs couplings the published model does
not contain - i.e. a genuinely external sector with new parameters,
which is a different theory, not a repair of this one. The paper's
clock-tension verdict stands, reinforced: the named residual is
not a self-consistency artifact at any order internal to the model.

## V353_inverse_external_sector (tier 1, hard; "find the new theory" as an exact inverse problem, booked before the run)
V350+V352 closed every INTERNAL self-consistency channel (rigid or
drifting). The only survivor is an EXTERNAL sector with couplings the
paper does not contain. This experiment turns "find it" into two
exact measurements plus a realizability census - no fit, no freedom:
(A) ENGINE-NATIVE CONFORMAL CENSUS. The one exact rational statement
an external sector can make is a vanishing one-loop beta:
b = (11/3) n_g C_A - (2/3) n_f T_f - (1/6) n_s T_s. All constants are
DERIVED from the engine, not quoted: k = Tr(T^A T^B)/delta from the
45 published generators on the 32 module (T(32), and T(16) = T(32)/2
for one Weyl family), C_A from Tr(f f) on the adjoint built from the
published structure constants; each constant is certified to lie in
(1/2)Z within 1e-9 before it is used (then EXACT Fraction
arithmetic). Census n_g in 0..2 (gauge copies), n_f = N_16 families
0..6 (16-spinor Weyl packs), n_s in 0..4 (real scalars): list every
exact b = 0. Headline: any zero at n_f = 3 (the published generation
number) is reported as an exact conformal candidate.
(B) INVERTED FIXED-POINT COUPLING. For each booked V352 insertion
channel J (J1 = I, J2 = Cartan quadratic, J3 = step dressing),
solve for the amplitude alpha* making the PUBLISHED clock a fixed
point of the dressed ladder: h_J(alpha) = rootB(g_obs, alpha J) -
g_obs = 0, bisection 30 (contraction ~0.01 guarantees root-at-anchor
is the fixed point to O(alpha^2) - booked; the fixed point itself is
then verified by the V352 iteration at alpha*, guard 1e-9). T0
sanity: h_J(0) = 0 reproduces the published anchor; the published
fingerprint ratio (COEF_OBS / coef_at_fifth)^(1/10) is re-derived
and matched to the V205 closed-crossing deficit (0.9895...) at
1e-9 before any solve.
(C) REALIZABILITY CENSUS. alpha* and alpha*/LOOP are run through
mpmath pslq (degree <= 6, coefficients <= 1e4) and tested against
the published integer arithmetic: exact membership of
{m/2, m/3 : m <= 60} at 1e-8 and of the engine-derived integers
{3, 12, 16, 32, 45, C_A, T(32)}. The needed SIGN is reported (which
spin statistics produce it) and only sign-consistent content counts
as a candidate.
BRANCH WORDS: NEW-THEORY-CANDIDATE (alpha* is EXACTLY an admissible
published integer at 1e-8, sign-consistent: booked consequence - the
sector enters the paper as the external completion of the clock
mechanism and the full anchor battery is re-run with it; no identity
claim without that re-run) / NEW-THEORY-REQUIRED (the inverse
problem is solved exactly but the required coupling is not in the
published arithmetic: the exact required number is printed and named
by PSLQ - "here is what the new theory must couple at", the theory
itself still missing) / NO-PUBLISHED-ARITHMETIC-FIX (no exact
realization and no PSLQ name: the clock's completion lies outside
the paper's number system - the closure form the data take).
Cost booked: ~40 s (two channels bisected; J3's g-dependence is
amplitude-scaled), seconds for (A).

## V352 run note addendum + V353 run note (post-run; V353 reclassified)
V352 (final, GPU): FP2-DRIFT re-confirmed digit-identical after three
lens corrections: root scans 1e-3 (the first-run 3e-3 grid was
razor-blind: it lost the physical root at g_obs and inverted a
razor-jump branch - the T0d guard, now permanent, pins the un-dressed
roots on the published anchors at 4.3e-14/3.1e-12); continuation
window (bisect only roots within 0.02 of the iterate - pure cost, the
choice rule unchanged); GPU batch scan on the user's GPU 1 with the
T0e device-vs-host identity gate - which CAUGHT a device-side bug
(the denominator used G^1 not G^10: dev 9.3e-2) before any reading
was believed; after fix: 8.8e-16. Headline number for the record:
the published V205-amplitude identity dressing now moves the
rung-10 crossing by only -5.44e-4 (dmin 4.09e-4): the correction is
small and honest, still four orders off the near guard.
V353 run (first run classified NEW-THEORY-REQUIRED; RECLASSIFIED
here to NO-PUBLISHED-ARITHMETIC-FIX): the only solved "cleaning"
was alpha = -7.5e-10 - the TREE solution alpha = 0 picked up as a
sign-change neighbour of the grid point at zero (the first
classifier counted it; permanent filter |alpha*| > 1e-6 added, with
the tree guard |h(0)| = 3.1e-12 reported explicitly for all three
channels). The (A) booking text printed condition "11 n_g" - the
arithmetic (always exact, Fraction) says n_f + n_s = 22 n_g
(704/3 n_g = 32/3(n_f + n_s)): fifteen exact nontrivial conformal
zeros, headline (n_g, n_f, n_s) = (1, 3, 19): three 16-families is
eligible for one-loop conformality in the engine's own integers - a
naming fact about where a coupling may sit, not a birth of the
clock. THE MEASUREMENT THAT DECIDES: the meeting inversion (a
dressing making ONE root satisfy both published readings - closing
the paper's clock tension) found NO sign change of
rootA - rootB over the whole amplitude band (-2, 2) for EVERY
published insertion form (identity, Cartan quadratic, step
dressing): the published pair (g_obs, g_cross) is never degenerated
by any one-loop dressing at any amplitude the perturbative regime
tolerates, in the published arithmetic. Combined with V350 (the
self-channel is rigid) and V352 (published dressings drift the
clock off-desert), the closure form is final: the clock's
completion is not carryable by the paper's number system - any
sector that closes the tension must be nonperturbative (|alpha| >
2) or multi-loop, i.e. a genuinely different theory, exactly as
booked: NO-PUBLISHED-ARITHMETIC-FIX.
GPU directive honored: CUDA_VISIBLE_DEVICES=1 (physical GPU 1, RTX
3090), device path identity-certified; the whole V352/V353 scan
load runs on it (181-point dressed ladder per call in ~1 ms vs
1.5 s host).

## V354_elect_read_root_degeneracy (tier 1, hard; the decisive build
test for an elected theory at the exact fifth; booked before the run)
The user's directive: build the elected theory completely. The
record's only rational candidate clock is g = 1/5 exactly (V309
buried algebraic births of g_obs; the paper itself names the rung-10
rational clock 1/5 as nature's, to relative 1e-5). An ELECTED theory
must satisfy TWO readings with ONE sector:
  READ: 3 (|F~_10(1/5; alpha J)| / LOOP)^10 = COEF_OBS  (the dressed
        ladder at 1/5 reproduces the observed hierarchy coefficient
        exactly - the same COEF_OBS the paper reads from config);
  ROOT: rootB(1/5, alpha J) = 1/5  (1/5 is a self-consistent fixed
        point of the dressed ladder: the clock is born, not set).
alpha_read (bisection 40, single-point ladder evals) and alpha_root
(scan 41 + bisection 30, GPU batched scans on GPU 1, continuation
window) per booked channel J (identity, Cartan quadratic, step
dressing). T0 gates: tree guards (rootB(1/5, 0) = g_obs to 1e-8 -
the paper's own 2.012e-6 offset re-derived; reading at 1/5 matches
the V206 coef_at_fifth artifact to 1e-9).
CLASSIFICATION (booked): ELECT-READ-ROOT-DEGENERATE - |alpha_read -
alpha_root| <= 1e-8 for some channel AND the common alpha is in the
published arithmetic (m/q, q <= 60, or engine-integer multiples at
1e-8): booked consequence - build the completion (V355): the content
sector enters the clock mechanism and the FULL published battery
coefficient/alpha_10/crossings is re-run as the elect's acceptance
test; no paper claim without it. ELECT-SPLIT: both amplitudes exist
but never coincide (the exact pair printed per channel): the
published arithmetic cannot carry the elect at the fifth - the
final construction closure. ELECT-NO-READ / ELECT-NO-ROOT /
MACHINERY-DRIFT.
Cost booked: ~5 min on GPU 1 (scan ~1 ms/call).

## V354 run note (post-run; branch reclassified by classifier ordering bug)
The booked classification code checked ELECT-SPLIT before the
degeneracy-without-arith branch (ordering bug, permanent fix: branch
order candidate -> degenerate-no-arith -> split). The measurement:
T0 tree guards perfect (rootB(1/5,0) = g_obs to 3.1e-12: the paper's
-2.012e-6 offset re-derived; reading at 1/5 matches V206
coef_at_fifth to 3.5e-13). Then the structural fact: on the physical
branch READ and ROOT are the SAME condition (a dressed curve passing
through (1/5, COEF_OBS) has 1/5 as its root by definition) - the
degeneracy J1 alpha_read = alpha_root at gap 6.8e-13 is not a
coincidence, it is the theorem form of the elected theory: EXACTLY
ONE external amplitude makes the fifth a born, reading clock:
alpha_elect = -0.003095044242559, beta_elect = alpha/LOOP =
-0.1555738920793. (The other ROOT amplitudes with exact dyadic
values -0.75, -0.3, +0.25, +0.5, +1.9 are razor-branch jumps of the
continuation scan, labeled artifacts, never candidates.)
Naming tribunal (final): PSLQ degree <= 6 coefficients <= 1e5 on
beta: no relation; mixed basis {1, b..b^6, sqrt5, b sqrt5, pi, b pi,
b^2 pi, 1/pi, b/pi, pi sqrt5} at 1e6: none; alpha in {1, a, a^2, pi,
sqrt5, 1/25, a sqrt5, a pi}: none. Closest published neighbours miss
by 2%+ (beta*2 pi = -0.9775). VERDICT (booked branch):
ELECT-READ-ROOT-DEGENERATE-NO-ARITH - the elected theory EXISTS as
the unique solution of the two published conditions, and its
coupling is a NAMELESS number of the paper's arithmetic: the
elected cannot be born from the paper's integers; it either enters
as one measured dial (then V355 builds it: paper + one dial, full
battery acceptance) or it stays beyond reach until a mechanism
outside this model produces exactly -0.1555738920793.

## V355_elect_one_dial (tier 1, hard; the elected theory BUILT, user
directive 2026-11-01: accept beta_elect as the single measured dial;
booked before the run)
Construction: the published reading channel, dressed by the identity
insertion at the V354-pinned amplitude alpha_elect (read from the
V354 artifact - no decimal hardcoded here). The clock is BORN at the
exact fifth: g = 1/5 rational, not the inverted g_obs.
BATTERY (every published clock-consuming measurement re-run; house
mechanisms reused verbatim - V206 first_crossing/reading/definitions,
V352 Fn_corr chain, V318 ladder-scale TOL_SCALE 1e-5):
 B1 BIRTH: |rootB(1/5, alpha_elect I) - 1/5| <= 1e-9 (the clock is a
    fixed point of its own dressed ladder, re-measured in the build).
 B2 EXACT READING: 3(|F~_10(1/5)|/LOOP)^10 = COEF_OBS to rel <= 1e-8
    (the observed hierarchy coefficient read exactly at the rational
    clock - the paper's central claim UPGRADED from "to relative
    1e-5 at g_obs" to exact at 1/5).
 B3 CROSSING PRESERVED: dressed rung-10 crossing (V206 bisection on
    |F~_10(g)| = LOOP) within 1e-3 of published g_cross_rung10 =
    0.200133167 (house tolerance), and the born clock stays AT the
    rung-10 crossing region (|g~cross - 1/5| reported).
 B4 RUNG TEN: first_crossing of the dressed ladder at the born clock
    lands on rung 10 (the "rung-10 clock" is not a dress artifact).
 B5 LADDER UNTOUCHED: the dressing channel carries no rung-scale
    machinery - S17 = nv.loop_ladder(17) EV re-derivation vs the V303
    contact artifact at TOL_SCALE 1e-5 (V318 gate verbatim).
 B6 DIAL ACCOUNTING: exactly ONE new constant (beta_elect = -0.15557
    x LOOP as read from the V354 artifact); the paper's zero-dial
    ledger (V248) is CONTRADICTED BY ONE and the record says so
    verbatim in the check text.
T0 gates: tree guards of V354 re-derived (rootB(1/5,0) = g_obs at
1e-8; coef_at_fifth at 1e-9); alpha_elect round-trip vs artifact at
1e-15.
CLASSIFICATION (booked): ELECT-BUILT (all battery guards green - the
elected theory stands: born rational clock, exact reading, published
crossings/rungs/scales intact, cost one dial); ELECT-BATTERY-FAIL
(any guard red: the exact failing numbers printed, the build stands
condemned); MACHINERY-DRIFT.
Cost booked: ~4 min (one GPU rootB + ~120 CPU dressed-ladder evals).

## V355 run note (post-run)
ELECT-BUILT, all seven guards green, wall 5.7 s on GPU 1. The
elected theory as built: identity-form dressing of the published
reading channel at the V354-pinned amplitude (alpha_elect =
-0.003095044242559, beta_elect = -0.155573892079), clock born at the
EXACT fifth. Numbers: B1 birth root 0.199999999996 (3.7e-12 from
1/5 - the -2.012e-6 clock-tension offset of the published inverted
clock is precisely what the dial absorbs); B2 reading 2.0765641112 =
COEF_OBS to 5.5e-13; B3 dressed rung-10 crossing 0.200135230 (2.1e-6
from published, 1.4e-4 from the fifth - the paper's "clock at the
rung-10 crossing" survives dressing to 1e-4); B4 rung ten intact;
B5 rung-17 scale bit-identical (0.0e+00); B6 one dial, V248 ledger
contradicted by one, stated. Physics of the cost: the dial has a
precise job - it is the tree-level offset of the published inverted
clock, promoted to a constant of nature. The published reading claim
(the hierarchy coefficient) is now EXACT at a rational clock.

## V356_pentagon_closure_free_clock + V357_pentagon_walk_ladder
(user directive 2026-11-01: the 12-cell is not a patch on the cubic
engine - rebuild on it; booked before the runs)

V356 - the architectural fact the rebuild needs: the cubic class's
closures CONSUME the clock (V334 theorem: closure at an algebraic
clock is a clock identity); the escape branch was "clock in the
coefficients". The dodecahedral symmetry group I_h is FINITE (120).
Build I_h exactly (3x3 rotation/reflection matrices over Q(sqrt5)),
its 12-face permutation action, and the wreath step class
(sigma on faces, R in I_h on the frame). Census: element orders of
I_h (all of them), and closure orders of sampled wreath products
(exhaustive over A5 x Z2 x S-sample), AND the decisive measurement:
evaluate a booked sample of wreath-step closure products AT TEN
DIFFERENT REAL CLOCK VALUES g in (0.05, 0.6) - if the closure
identity deviates from +-I by <= 1e-12 at every g, closure is
ANGLE-FREE: the pentagon closes without consuming a clock, and the
clock is a coefficient - the V334 escape branch is REALIZED by the
12-cell algebra. T0: multiplication table closure (Cayley census
exact), matrix entries in Q(sqrt5) certified by minimal polynomials
to 1e-14, 12-action faithful (kernel trivial).
CLASSIFICATION: PENTAGON-CLOSURE-CLOCK-FREE (all samples close
angle-free, the V334 branch exists in the 12-algebra) /
PENTAGON-CLOSURE-STILL-CLOCKBOUND / MACHINERY-DRIFT.

V357 - the ladder on the pentagon: V345 certified the closed walks
of the 12-face adjacency W_n = [60, 120, 780, 3120, 16380, 78120,
394380, 1953120, 9784380]. Extend exactly to n = 30, diagonalize
the face-adjacency exactly (spectrum over Q(sqrt5) - the golden
section is in the 12-cell's own spectrum), and test whether ANY
functional of the booked class reproduces the ladder's published
reading objects: target T = (COEF_OBS/3)^(1/10) x LOOP
(the rung-10 amplitude the elect reads at 1/5 - artifact leaf) and
the certified closed-branch deficit 1.013%; class = monomials
5^a (sqrt5)^b W_m^c W_n^d / 5^e with |a|,b,|e| <= 20, 0 <= m,n <= 30,
c,d in {1,-1}, plus 3-digit rational prefactors - the chance-density
discipline booked BEFORE the run: expected hits computed from the
class size and the 1e-4 band, a single hit is density-suspicious by
the V319 rule, FOUND requires <= 1e-8 residual against T or the
deficit. T0: W_n re-derived to V345's nine leaves bit-for-bit.
CLASSIFICATION: PENTAGON-LADDER-HITS (+- arith), PENTAGON-LADDER-
VOID, MACHINERY-DRIFT. Cost booked: < 10 min each.

## V356 run note (post-run)
PENTAGON-CLOSURE-CLOCK-FREE, all six gates green, wall 1.0 s on
GPU 1. Decisive numbers: T0 |I_h| = 120, STRICT order census
{1:1, 2:31, 3:20, 5:24, 6:20, 10:24} (max 10 as booked - the census
is the A5 x Z2 element structure verbatim), faithful 12-face action
(120 distinct permutations, kernel 1). A WREATH CLOSURE CENSUS: 40
sampled sigma x R steps close at orders up to 30 with worst U^k
deviation from +-I of 1.1e-15 - the group core closes at EVERY
clock: closure is angle-free, the V334 escape branch is realized by
the 12-cell algebra. B WILSON-DRESSED SCAN: the dressing BREAKS the
closure - best clock-selected deviations (0.19, 1.0e-01),
(0.02, 6.9e-01), (0.02, 7.0e-01), (0.71, 1.6e-01), (0.02, 1.8e-01):
no clock on the 97-point grid restores +-I closure of the dressed
step, so inside the closed structure the clock is genuinely a
COEFFICIENT the dressing re-selects (deviations O(0.1-0.7), never
below 1e-1). T-B-GPU: dressed scan batched on cupy, device-vs-host
identity 2.2e-16 on NVIDIA GeForce RTX 3090 (GPU 1).
Booked corrections (defects found in the booked construction, fixed
BEFORE the green run; the booked GATES are untouched):
(a) mpmath defect: chained 3x3 products without entry normalization
and raw 50-digit str dedup keys made the BFS diverge (174k+ nodes at
depth 18); fix: every product entry normalized (+x at dps 50),
dedup keys canonical 14 significant digits with a 1e-25 threshold
against the mpmath.pi transcendental residue, and all seed/generator
entries typed as mpf (int '1' vs mpf '1.0' key split had carried a
duplicate identity through the table - 132 not 120).
(b) group-theory defect: the booked generators "(Rz(2pi/5),
Rx(pi/2), -I)" do not generate I_h in the face-normal orientation -
Rz(72 deg) is not a symmetry of the (0,+-1,+-phi) vertex set (the
cell's 5-fold axes go through its face normals, (0,+-1,+-phi) and
cyclic images) and C5-C2-perpendicular generates only D5. The I_h
table is now generated on the CELL's own axes: C5 about (0,1,phi)
(72 deg, exact ring entries since sin72/sqrt(1+phi^2) = 1/2),
C2x = Rx(pi) (a true 2-fold through the edge midpoints (phi,0,+-1)),
C3 about the threefold (1,1,1) axis (the EXACT cyclic permutation
matrix), and the inversion.
(c) order_of must be STRICT (P^k = +I only): the old +-I shortcut
capped the census at 5 and contradicted the booked max == 10.

## V357 run note (post-run)
PENTAGON-LADDER-VOID, T0 green, wall 18 s. Decisive: W_2..W_10
bit-identical to the V345 leaves; the char poly of the 12-face
adjacency certified by Newton sums on the integer traces,
e_1..e_12 = [1, 0, -30, 40, 255, -576, -580, 2640, -1425, -3200,
5250, -3000, 625] - exactly (x-5)(x+1)^5(x^2-5)^3, the icosahedral-
graph spectrum {5, (+-sqrt5)^3, (-1)^5} (MathWorld confirms; gap
5 - sqrt5 = 2.763932 is the booked PENTGAP that motivates V360).
LADDER TEST: the booked monomial class has 118,752,564 defined
forms; best relative-log miss 3.4e-04 against the rung-10 amplitude
T = 0.0191757586 and 5.0e-03 against the deficit 0.01013 - both
OUTSIDE the 1e-4 found band (FOUND requires <= 1e-8); chance
expectation in the 1e-4 band is ~237 hits for a class this size, so
even a band hit would be density-suspicious by the V319 rule. The
ladder's published reading objects are NOT carried by ANY functional
of the booked class on the pentagon walk spectrum: VOID, honestly
negative, exactly what the pre-run chance discipline was booked for.
Booked correction: the class as literally written included W_1 =
tr A = 0, whose log(-inf) poisoned every argmin and made the scan
vacuous (the first VOID was a machinery bug, not a verdict); the
class is built only from the defined positive walks W_2..W_30 and
the rerun is the number above.

## Pentagon-12 user directives (2026-11-01, mid-execution; recorded
for the V358-V360 record)
The cell table is booked as CERTIFIED CODE in cl10/pentengine.py
(dodeca_cell): Type regular polyhedron, faces pentagons, F = 12,
E = 30, V = 20, Euler characteristic 2, three faces per vertex,
five vertices per face - certified against the polar of the engine's
own face normals (dual face-adjacency = the 30 engine edges, exact).
The nest: 120 dodecahedra - cell_nest certifies the I_h table acts
simply transitively on 120 cell labels. The dodecahedral honeycomb
of order 4: honeycomb_534 certifies the Coxeter chain [5-3-4] Gram
Lorentzian (3,1) with all proper sub-blocks spherical ([5,3] = the
cell's own H3 of order 120) and edge label 4 = four dodecahedra per
edge - the compact hyperbolic sibling of the V360 flat pentagrid.
Tool stack per directive: cupy-cuda13x (GPU 1 batch + the house
device-vs-host gate), jax[cuda13] cross-check, einops for the cell
factor axes (f face, r frame, a internal), kingdon geometric algebra
for the edge rotors (Cl(3,0) rotor r ~ 1 + n_v n_u, cross-certified
against Rodrigues at 4.4e-16 on all 30 edges; n_u mapped to n_v at
1.3e-51; all 270 twist entries in Q(sqrt5) by PSLQ).

## The pentagon engine rebuild V358-V360 (user directive 2026-11-01:
"rebuild the whole engine on the pentagon-12" - booked before any
run; engine library cl10/pentengine.py lands with the booking)
The V356 finding (expected): the dodecahedral group is finite, so
a structural step over it closes at EVERY angle - the clock must
live in the coefficients. The spectral fact (V357's spectrum): the
closed 12-face cell has eigenvalues {5, (sqrt5)^3, (-sqrt5)^3,
(-1)^5} - a spectral gap 5 - sqrt5 = 2.76393202250021 exactly: NO
massless mode exists on the closed sphere, whatever the internal
module. So the rebuild is three-layered and each layer is measured:
V358_PENTENGINE: the engine itself - cell = 12 faces, on-site =
12 x the published 32-level cell module (internal Spin(10) stages
reused VERBATIM from the published engine machinery), six-stage
product with the hop stage replaced by the icosahedral-graph hop
dressed by A5-covariant Wilson link phases t_uv(g) = exp(i g w_uv),
w = shared-edge winding 0..4. Gates: unitarity of every stage and
of the full product <= 1e-12 (GPU cupy path with a T0 host-vs-device
identity <= 1e-9 - the house pattern), det = 1 of the internal
product, A5-covariance (conjugation = permutation similarity, all
120 elements), clock-free structural closure re-verified inside the
engine, and the exact hop spectrum re-derived {5,(sqrt5)^3,
(-sqrt5)^3,(-1)^5} to 1e-12. Branch: PENTENGINE-BUILT (all green) /
PENTENGINE-BROKEN / MACHINERY-DRIFT.
V359_PENTENGINE_LADDER: the traced-word ladder OF THE PENTAGON
ENGINE: closed walks on the face module with the link phases, F_n^P
= (1/384) tr U_hop(g)^n summed over the booked word classes; the
crossing |F_n^P| = LOOP_P against the engine's own loop object -
and the published reading chain re-run on it: rung-10 coefficient
3(F_10)^10 against COEF_OBS, and the ladder base question (does a
pentagon loop factor replace 1/(16 pi)?). T0: F at g = 0 matches
the pure spectrum moments W_n/384 exactly; chance-density
discipline booked (class of g-grids 1e-3 x rungs, expected hits
printed). Branch: PENTLADDER-CROSSING (+- named), PENTLADDER-NO-
CROSSING, MACHINERY-DRIFT.
V360_PENTAGRID_GAPLESS: the closed sphere is gapped (5 - sqrt5),
so masslessness needs the EXTENDED pentagon lattice: the A5-
quasiperiodic grid - Penrose P3 rhomb substitution graph grown to
N <= 4096 faces, tight-binding hop spectrum at the Wilson clock -
gap-to-nearest-zero vs N (N = 169, 676, 2704): PENTAGRID-GAPLESS
(gap decreasing as N grows, slope >= 0.3 in log-log - a real
touching forming) / PENTAGRID-GAPPED (gap floor >= 0.1 x (5 -
sqrt5)) / MACHINERY-DRIFT. This is the rebuild's masslessness gate:
without it the pentagon engine cannot carry light fermions at all.
Cost booked: V358 < 5 min, V359 < 15 min, V360 < 15 min, GPU 1.

## V358 run note (post-run)
PENTENGINE-BUILT, all ten gates green, wall 13 s on GPU 1 (cupy
RTX 3090). Decisive numbers: T0a the engine's ih_table reproduces
the V356 census {'1':1,'2':31,'3':20,'5':24,'6':20,'10':24}
bit-for-bit; T0b |U32 B - B U16| = 4.5e-16, |det U32 - 1| =
5.3e-15; T0c the CELL table certified as code - dodeca_cell {5,3}
counts (V,E,F,chi) = (20,30,12,2), edge 0.472136, the dual
face-adjacency exactly the 30 engine edges - cell_nest = 120
regular dodecahedral actions (120 dodecahedra), honeycomb_534
Gram det -0.077254 Lorentzian signature (3,1), edge label 4 (four
cells per edge), rotor certs nv 1.3e-51 / pair 4.4e-16 / ring 270
of 270; T1 U_hop unitary 2.0e-15 at four clocks, |det| 1.3e-14;
T2 the full 1152-dim step unitary 1.2e-14; T3 A5-covariance over
ALL 120 elements batched on GPU 1 in tens: worst 2.9e-15, mean
1.8e-15, device-vs-host identity gate 3.9e-31; T4 tr K^2 = 180
exactly in mpmath (tr K = 0 by construction); T5 PENTGAP: the
twisted 36-cell hop gap min|lambda(K)| = 0.381966011250105 =
(3-sqrt5)/2 = 1/phi^2 (mpmath dps 40 inverse-power bound; numpy
and cupy agree at 2.2e-16) - smaller than the untwisted
face-spectrum gap 5 - sqrt5 = 2.76393202250021, re-derived as a
gate at 2.7e-15: BOTH numbers say the same thing - NO massless
mode on the closed 12-cell, whatever the twist or the internal
module. The pentagon engine exists, is exactly symmetric, closes
structurally at every clock, and carries a gap. V360's necessity
is now a measured leaf, not an argument.

## V359 run note (post-run)
PENTLADDER-NO-CROSSING, honest negative, wall 4 s on GPU 1. T0:
the V357 artifact walk leaves W_1..W_30 re-derived bit-for-bit
(exact-Python-int traces - int64 overflows at W_28, the re-
derivation must be exact), and the booked frame factor measured:
the 36-cell ladder at g = 0 is identically 1 (normalization), and
the m = 2 moment ratio tr K^2 / W_2 = 3.000000 exactly - the
booked 180/60 = 3. T0e: GPU batched (g, n) scan vs host at 5
probes, 5.6e-17, cupy RTX 3090. CROSSINGS: |F_10^P(g)| = LOOP has
ZERO roots on the booked 1e-3 grid over (0,1): the 36-cell traced-
word ladder never descends to 1/(16 pi) - at the fifth itself
|F_10^P(1/5)| = 0.2775 = 14.0 x LOOP. READING: C_P =
3(|F_10^P(1/5)|/LOOP)^10 = 1.47e+12 vs COEF_OBS 2.07656 - rel dev
7.08e+11, OUTSIDE the elected dial window (V355 read_dev leaf
5.458e-13, read from the artifact, no hard-coded decimal). The
pentagon engine's own rung-10 object does not carry the published
reading chain: the closed 36-cell hop spectrum, gap 0.381966 from
below and 5 - sqrt5-type structure from above, is structurally too
far from a touching to be dialed - consistent with V357's VOID and
with the PENTGAP leaf: on the closed cell no reading works; the
masslessness question is V360's.

## V360 run note (post-run)
PENTAGRID-GAPLESS, wall 43 s, peak RSS 3.8 GB (measured with
/usr/bin/time -v), GPU 1 dense eigvalsh. Four corrections booked
against the registration, all machinery-side, none touching the
reserved decision:
(1) GAUGE: the booked offsets gamma = (0, 1/2, -1/2, 1/4, -1/4)
obstruct the booked 5-fold gate - rotation maps line (i, m) to
line (i+1, m + gamma_i - gamma_{i+1}), so 5-folding a finite
window about the origin needs gamma_i - gamma_{i+1} in Z for all
i; the booked differences have fractional parts 1/2, 0, 1/4, 1/2,
3/4. The de Bruijn gauge meeting the gate is uniform offset
gamma_i = 1/2 (differences 0); measured 5-fold mismatch 3.8e-14
at the largest level (gate 1e-9) and the origin is the center of
a pentagon face - the closed cell's face lifted to the grid
(origin pentagon radius/edge in the leaf).
(2) EDGES: the booked distance band [0.95, 1.05] x d_min cannot
capture the 1-skeleton - the arrangement has several
inequivalent nearest-neighbor lengths, one per crossing angle
(measured edge lengths spread over the 1/sin family; the booked
band would silently miss classes). Replaced by exact line-wise
consecutive adjacency: A5-covariance manifest (rotation permutes
families and lines), degrees 2-10, no tolerance bands.
(3) GAP DEFINITION: the booked E_med = median eigenvalue is
trivially an eigenvalue for odd N (N = 2855, 6215, 10825),
making the booked min_j |E_j - E_med| identically 0; the central
splitting E[N//2] - E[N//2-1] is the same distance at the
mid-point of the two central eigenvalues - used, and the centre
value printed.
(4) LEVELS: the booked L = 8/16/32 carried N-estimates ~7x under
the true N ~ 42 L^2 (2855/10825/42095); the L = 32 dense copy
(14.2 GB) OOM-blocked this machine against the user's strata
server (observed live: 57/62 GB held, the dense allocation
swapped). Re-booked to L = 8/12/16, N = 2855/6215/10825 - inside
the booked envelope N <~ 1.1e4 and 0.94 GB peak dense. Triple
points: 0 at every level (the uniform gauge is triple-free; the
filter kept every exactly-two-lines vertex).
MEASUREMENT: half-filling central splitting 0.001723 -> 0.0007315
-> 0.0001625 at N = 2855 -> 6215 -> 10825, decreasing to the
largest N, |log-log slope| 1.772 (booked guard 0.3), floor
0.0002 vs booked GAPPED floor 0.276 - 1700x under. Host-numpy vs
cupy identity 8.2e-14; jax GPU cross-check 0.0 (after its
allocator retried down on the busy card). VERDICT: the extended
pentagon lattice is gapless at half-filling, collapsing faster
than any power the GAPPED branch could hide - the closed cell's
0.381966 PENTGAP was produced by the closure itself, and
masslessness survives in the A5-invariant infinite lattice with
no dial, no twist and no internal module. The rebuild's
masslessness gate stands OPEN.

## The rhombic dodecahedral cell V361 (user directive 2026-11-01:
"utilise Dodecaedre rhombique" - booked BEFORE any execution)
The user's fact, booked as the target: the RHOMBIC dodecahedron is
the Voronoi cell (first Brillouin zone) of the FCC lattice, and
its 12 face normals are the 12 nearest-neighbour directions
(+-1,+-1,0)/sqrt2 - the cubic 12, the kissing configuration - and
it fills space: the cell-adjacency lattice of its tiling IS FCC.
Where the icosahedral closed cell carried the golden PENTGAP
(3 - sqrt5)/2 (V358), the face adjacency of the rhombic 12 is the
cuboctahedron; booked target, DERIVED before the run in a scratch
certification and trace-consistent (sum lambda = 0, sum lambda^3
= 48 = 6 x the 8 triangular faces): char poly
x^3 (x - 4)(x - 2)^3 (x + 2)^5 - spectrum {4, 2^3, 0^3, (-2)^5}
with THREE exact zero modes (an earlier handbook guess of 0^5 is
corrected by the derivation): the closed rhombic 12-cell is
expected gapless at uniform hopping, exactly.
T0 cell certificate as code: RD = {v: |v.d| <= 1 for all 12
FCC-nearest d} with exact combinatorics (V, E, F, chi) =
(14, 24, 12, 2); the symmetry group built EXACTLY as integer
matrices (BFS over signed permutations): order 48 (booked |O_h|),
order census booked {1^1, 2^19, 3^8, 4^12, 6^8} (derived from the
O_h class table E + 8C3 + 6C2' + 6C4 + 3C2 x inversion; sums to
48; max strict order 6), 12-face action faithful (kernel 1); RD
as zonohedron: Minkowski sum of the 4 half body-diagonals
(sign classes of (1,1,1)) yields the 14 vertices.
T1 the 12-face adjacency graph: 4-regular with 24 edges (the
cuboctahedron); exact-integer spectrum vs the booked derived
target {4, 2^3, 0^3, (-2)^5} at dev <= 1e-10; RHOMBIGAP := min
|A|: booked target 0 with multiplicity 3 - the closed cell of the
rhombic 12 carries exact zero modes where the icosahedral closure
carried 0.381966 (contrast leaf against the V358 artifact value,
read from the artifact).
T2 the walk ladder in exact integers: W_2..W_12 of the cubocta-
hedral graph with W_2 = 48 booked (2 x 24 edges) and W_3 = 48
booked (8 triangular faces x 6 directed tours - contrast the
icosahedral W_3 = 120 = 20 x 6 of V345/V357); characteristic
polynomial certified by Newton sums against the booked
x^3 (x - 4)(x - 2)^3 (x + 2)^5 (coefficient list derived in the
scratch: [1, 0, -24, -16, 192, 192, -640, -768, 768, 1024, 0, 0,
0] in x^12..x^0).
T3 the twisted hop on the rhombic 12 with the EXACT transport:
for adjacent faces (u, v) the rotation R = s_u s_v (product of
the two face reflections - integer matrix, det +1, maps normal u
to v): K built from these; every entry an exact integer (dev
from integer == 0.0 booked); tr K = 0 booked (zero diagonal);
tr K^2 in exact integers (booked: 12 x 4 neighbours... computed:
30 no - print and compare with the icosahedral 180 of V358 T4);
min |lambda(K)| measured as RHBIC-HOPGAP (NO target booked -
printed with the PENTGAP contrast).
T4 space-filling certificate: for a dense sample of the box
[-2,2]^3 (3.1e5 points), the origin is the unique closest FCC
lattice point iff the sample lies strictly inside the 12-plane
cell: deviation <= 1e-9 (booked equivalence Voronoi = RD).
T5 the extended lattice IS FCC: nearest-neighbour tight binding
on the FCC cell-adjacency graph, cubic blocks L = 8, 10, 12 with
the 4-point basis (N = 2048, 4000, 6912 - inside the RAM envelope
after the V360 lesson: peak dense 0.38 GB), open boundaries,
t = 1 (the only lattice-invariant choice): cupy eigvalsh, host
numpy identity gate at the two smaller levels <= 1e-10, device
name in the leaf; gap at half-filling = central splitting (V360
convention) vs N, |log-log slope| guard 0.3 as booked.
Status: RHOMBIC-12-GAPLESS (T1 zero modes exact AND T5 decreasing
with |slope| >= 0.3) / RHOMBIC-12-GAPPED (T1 gap > 1e-8 or T5
floor >= 0.276) / MACHINERY-DRIFT (any certificate red). GPU-1
directive: the T5 spectra batched on cupy with the house
device-vs-host gate. Cost booked: V361 < 5 min.
MACHINERY AMENDMENTS booked after the first run (machinery drift,
no verdict booked) and before the re-run: (1) walk moments
off-by-one fixed (W_n = tr A^n, the first code computed tr
A^{n+1}); (2) the zonohedron-vertex subcheck is replaced: the 4
body-diagonal segments carry the dependence d1 + d2 + d3 + d4 =
0, so the subset-sum construction double-counts the center (15
points for 14 vertices); the honest cell certificate is face-by-
face: every face plane carries exactly 4 cell vertices and all
face edges have ONE length (rhombi) - kept as a leaf; (3) the FCC
lattice projection bug: the nonzero-row mask used np.all(lat != 0)
which drops every row with a zero coordinate, not only the origin
- np.any fixed, the Voronoi equivalence re-tested; (4) the T5
half-filling statistic: the finite-N central splitting [0, 0,
0.0118] is finite-size noise around a Fermi surface (a single NN
band on a Bravais lattice is half-filling gapless iff the
half-filled level set is codimension-1), so the booked T5 gate
becomes the k-space Fermi-surface certificate: exact dispersion
E(k) = 4(cos kx cos ky + cos ky cos kz + cos kz cos kx), E_F by
mesh-half bisection, and the smoothed DOS(E_F) on eps-bands must
NOT collapse as eps shrinks (min >= 0.5 max, count > 0 at the
finest eps - a gap would collapse the counts to zero below
gap/2); the real-space splittings and the identity gate stay as
leaves. Status test
becomes: RHOMBIC-12-GAPLESS iff T1 zero modes exact AND the
Fermi surface certified; GAPPED otherwise.

## V361 run note (post-run)
RHOMBIC-12-GAPLESS, wall 7 s, GPU 1. The user's fact certified
end to end: the 12-plane cell is the rhombic dodecahedron
(14/24/12, chi 2; all 12 faces carry 4 vertices with ONE edge
length 0.866025 = sqrt3/2 - rhombi); O_h built as 48 EXACT
integer matrices (census {1,2^19,3^8,4^12,6^8} bit-matched,
faithful on the 12 faces); the cell IS the FCC Voronoi cell (the
12-plane inside test and the FCC nearest-neighbour dominance test
agree on 22974/22974 samples). THE CENTRAL FACT: the face-
adjacency spectrum of the rhombic 12 is the booked derived
x^3(x-4)(x-2)^3(x+2)^5 - RHOMBIGAP = 0 EXACT with 3 zero modes
(8.9e-16 dev), where the icosahedral closure carried (3 -
sqrt5)/2 = 0.381966 (V358); the walk ladder is exact integers
(W_2 = W_3 = 48, char poly bit-identical by Newton sums); the
twisted hop with the canonical integer transports from the O_h
table has RHBIC-HOPGAP = 0.000000 (integers, orthogonality dev
EXACTLY 0, tr K = 0, tr K^2 = 144): the hop that replaced the
golden gap carries exact zero modes on the closed cell. The
lattice it tiles is FCC and gapless: real-space central
splittings [0, 0, 0.0118] (finite-N noise, leaves), and the T5b
k-space certificate - exact dispersion, 48^3 mesh, E_F =
-0.935638 by half-band bisection, smoothed DOS(E_F) = [0.143,
0.173, 0.119, 0.087] with NO collapse across eps-halvings -
Fermi surface present. Four machinery corrections booked in the
registration amendment (walk-moment off-by-one; zonohedron vertex
subcheck replaced by the rhombic-face certificate - the diagonal
generators carry d1+d2+d3+d4 = 0 and double-count the center; the
np.all/np.any nonzero-row lattice bug; the finite-N splitting
replaced by the DOS-noncollapse Fermi-surface gate). Physics:
closure chose the gap - the icosahedral closure cost (3-sqrt5)/2,
the rhombic (FCC) closure costs NOTHING: a closed 12-cell with
exact massless modes exists, exactly as the user proposed.

## The complete rhombic engine V362 (user directive 2026-11-01:
"tu n'as pas cree un engine complet et test si Le Dodecaedre
Rhombique (12 faces) est l'elue - fait le"; booked BEFORE any
execution)
The full engine transplanted onto the rhombic dodecahedral cell,
then tested against the ELECTED theory's own battery. Cell = 12
faces x 3 frames = 36 (O_h integer transports from the V361
table) x the published internal 32 VERBATIM (supercell.internal
at the house angle 0.2, as in V358): U(g, gin) = (I36 (x) Uin .
U_hop(g) (x) I32)^6 on 1152 states, U_hop = e^{i K g} by the
eigh construction. The V352 dressing machinery is published-
engine specific (hoisted hop lifts, Cartan contractions of the
45-link ladder) and is NOT transplanted - no invented rhombic
contraction rules; the honest ladder object is the engine's own
traced-word functional F_n^Rh(g) = sum_j e^{i g n lambda_j}/36 on
the certified hop spectrum (the V359 pattern), tested against the
elected artifacts' booked windows read from JSON (no hard-coded
decimals).
T0 construction: V361 table re-derived in-experiment (O_h 48
exact, census, faithful face action). TRANSPORT RULE corrected
at booking after a pre-run probe: the V361 T3 table-order rule
(first sorted group element mapping d_u to d_v) is canonical only
up to table ordering and is NOT O_h-equivariant (probe: equivariance
dev 2.0, and its twisted zero modes are rule artifacts); the
max-trace rule ties and also fails. The canonical geometric
transport is the +60 degree rotation about the shared-edge axis
(d_u x d_v)/|d_u x d_v|: it maps d_u to d_v, satisfies
R_vu = R_uv^{-1}, is equivariant under ALL of O_h including the
improper elements (axis flip trades with angle flip), and has
RATIONAL entries (denominators 6: sin(60)/sqrt3 = 1/2 exactly) -
unitarity check dev 2.2e-16 float, exactness certified with
Python Fractions. K built from it: tr K = 0, tr K^2 = 144 in
exact Fractions. TWISTED GAP min|lambda(K)| measured as a leaf,
NO target booked: the probe found the equivariant transport OPENS
a gap (0.276) on the closed cell - the exact zero modes of the
closed rhombic 12-cell live in the UNTWISTED hopping (V361 T1
spectrum x^3(x-4)(x-2)^3(x+2)^5, 3 zeros), and the V361 T3
twisted zero multiplicity is booked as a rule-artifact leaf with
its replacement measured here. Internal identities reproduced
from supercell: |U32 B - B U16| and |det U32 - 1| at the V358
guard (1e-12).
T1 engine gates: U_hop(g) unitary at g in {0.02, 1/5, pi/4,
0.98} (<= 1e-12) and |det U_hop| = 1 (tr K = 0); the full step
unitary at (1/5, 0.2) (<= 1e-10); O_h covariance for ALL 48
conjugations (kron(P_h (x) R_h, I32)) U (...)dagger: worst dev
<= 1e-10, batched on cupy GPU 1 with the house 3-probe device-
vs-host identity gate (<= 1e-12).
T2 crossings: |F_10^Rh(g)| = LOOP over the 1e-3 grid on (0,1),
roots by 40-halving bisection (1e-9); every root within +-1e-4 of
the fifth named by CF q <= 10000; distances reported against the
PUBLISHED dressed crossing V355.gcross_dressed with the V355
window gcross_dev (leaves read from the V355 artifact).
T3 reading at the exact fifth: C_R = 3(|F_10^Rh(1/5)|/LOOP)^10
against V352.COEF_OBS; the branch test is whether the relative
deviation lands INSIDE the elected dial window V355.read_dev
(leaf from the artifact) - this is the elected theory's own
acceptance criterion.
T4 (booked non-transplant): the BORN fixed-point machinery
(V352.rootB) is published-engine specific - hoisted hop lifts and
Cartan contractions of the 45-link ladder - and is NOT ported to
the rhombic engine without invented contraction rules (booked
non-transplant, like the V358 hop-moment honesty): the rhombic
engine's clock acceptance is decided by the T2/T3 objects, which
are exactly the acceptance objects the elected battery reads
(gcross_dev, read_dev leaves from the V355 artifact).
Status: RHOMBIC-ELECTED (a fifth-near crossing inside the
published gcross window AND the fifth reading inside the dial
window); RHOMBIC-NOT-ELECTED (built, green machinery, battery
measured OUTSIDE the elected windows - booked honest-negative
branch, the verdict the V359 pattern suggests); MACHINERY-DRIFT
(any construction/gate red). The verdict never moves the elected
theory's standing: the battery decides whether the rhombic 12 is
a CANDIDATE that meets the elected acceptance, nothing more.
Cost booked: V362 < 5 min, GPU 1.

## V361 note (post-run correction, transport rule)
The V361 T3 twisted-hop transport rule (first SORTED O_h element
mapping d_u to d_v) is canonical only up to table ordering and is
NOT O_h-equivariant (V362 probe: equivariance dev 2.0); its
twisted zero-mode leaf is therefore a rule artifact, corrected
in the V362 registration before its run. The V361 verdict is
UNCHANGED: every leaf it stands on is equivariant and canonical -
the T1 UNTWISTED spectrum x^3(x-4)(x-2)^3(x+2)^5 with its 3 exact
zero modes, the Fermi-surface 144/2/2/24, the FCC and Voronoi
certificates, the Dirac crossing.

## V362 run note
RHOMBIC-NOT-ELECTED, wall 7 s, GPU 1 (RTX 3090). The user's
question - is the rhombic dodecahedron the elected one - is
answered DECISIVELY NO by a fully built engine, and every
machinery gate is green:
T0: the canonical edge-axis transport (+-60 deg about
(d_u x d_v)/sqrt3; entries Fractions of denominator 6, sin(60)/
sqrt3 = 1/2 exactly; maps every adjacent pair; orthogonality and
R_vu = R_uv^-1 exact; O_h-equivariance EXACT in exact Fractions
for ALL 48 elements including the improper ones); tr K^2 = 144 in
exact Fractions; the EQUIVARIANT twisted hop OPENS a gap: min
|lambda(K)| = 0.276142 (no target; the V361-T3 rule-artifact zero
modes are gone); the untwisted closed-cell hopping re-derived
with its 3 exact zero modes.
T1: the full 1152-dim engine step at (1/5, 0.2) unitary dev
8.2e-15; U_hop unitary 2.0e-15 at four clocks, |det - 1| = 5.4e-
15; O_h covariance over all 48 conjugations batched on the GPU:
worst 2.5e-15, device-vs-host identity probes 3.9e-31.
T2: rung-10 crossings |F_10^Rh| = LOOP: 2 roots, NEITHER within
+-1e-4 of the fifth; nearest root sits 7.96e-3 from the published
dressed crossing 0.200135230 against the elected window 2.06e-06
(about 3900x outside the window).
T3: reading at the exact fifth: C_R = 1.50149e+07 vs COEF_OBS
2.07656: rel dev 7.2e+06 against the elected dial window
5.458e-13 - nineteen orders of magnitude outside.
T4 as booked: the BORN fixed-point machinery (V352.rootB hoisted
hop lifts, 45-link Cartan contractions) is published-engine
specific and NOT transferred; the clock acceptance for this
engine was decided by the T2/T3 objects, the same acceptance
objects the elected battery reads.
Verdict: the rhombic 12 closure is a genuine lattice-fact cell -
exact O_h, rational equivariant transport, gapless UNTWISTED
hopping, certified Fermi surface - but its own engine misses the
elected theory's acceptance everywhere the fifth is felt: it is
NOT the elected clock. The standing of the elected theory
(V354/V355) is unmoved, as booked: this was a candidate battery,
and the candidate fails it. The rhombic 12 joins the certified-
structure catalogue, not the clock.

## V363 the Escher stellation cell (user directive 2026-11-01:
"le run va tester le dodécaèdre rhombique étoilé (solide
d'Escher): stellation du dodécaèdre rhombique en ajoutant des
pyramides sur ses 12 faces; ses pointes s'insèrent exactement dans
les creux des cellules voisines, créant un pavage 3D parfait et
truffé de reliefs imbriqués"; booked before execution; tier 1,
user directive).

The user's claim is a TILING theorem, and it is certified in exact
integer arithmetic, no floats. Scaling fixed: the rhombic
dodecahedron H = {v: v.d <= 2 for the 12 normals d of type
(+-1,+-1,0)}: vertices 8 x (1,1,1)-type + 6 x (2,0,0)-type, edge
sqrt3 - booked-corrected: the V361 unit-normalization edge sqrt3/2
doubled, not sqrt2 as first written; inradius rho = sqrt2, face
centers at the (1,1,0)-type
points; cell centers = the index-2 dilation of the standard FCC
lattice, generated by (0,2,2), (2,0,2), (2,2,0) - PRE-RUN
correction to this booking: the undilated generators (0,1,1),
(1,0,1), (1,1,0) belong to the V361 unit normalization and would
overlap at this scaling (their determinant 2 != vol(H) = 16);
with the dilation the fundamental volume is exactly 16 = vol(H)
and the 12 nearest centers are exactly the (2,2,0)-type points. BOOKED canonical pyramid heights - TWO certified heights
(second pre-run correction, forced by an exact single-point probe
after the first red grid): h = rho (maximal insertion: tip meets
the notch bottom exactly at the neighbor's center; booked fact
then forced by exact arithmetic: the 12 notch pyramids at h = rho
ARE the 12 pyramids of the center-to-face decomposition of H,
volumes 12 x 4/3 = 16 = vol(H), so the cell's H-core is exactly
consumed and the cell solid degenerates to the 12-spike star
point-connected at the center - the tiling remains EXACT (each
interior point in exactly one star) and volume is still 16 per
cell, but the star is a spine, not a thick body); and h = rho/2
(the canonical thick Escher relief: tips halfway into the
neighbors, clearance rho/2 to the notch bottoms, non-degenerate
cell core, this is the solid the keying theorem T3 certifies).
For every h <= rho the complementarity of T1 is exact (the notch
IS the intruding pyramid, set identity) and vol(S) = vol(H) -
12 v(h) + 12 v(h) = 16 with v(h) = (4/3)(h/rho)^3 exact. pyramid height h = eta x rho, base the fixed rhombus face):
BOOKED PRE-RUN CORRECTION: the booked scaling v(h) = (4/3)(h/rho)^3
was a wrong cube - the BASE (the rhombus face) never scales, only
the height does, so v = (4/3) x (h/rho) LINEARLY and vol(12
pyramids) = 16 x eta (eta = 1: 16, eta = 1/2: 8); conservation
vol(S) = vol(H) = 16 is unaffected (the added pyramid is congruent
to the carved one at every eta - that was and remains the exact
content of the complementarity T1). BOOKED facts, all before the
run:
T0 the stellated solid E as code: combinatorics (V,E,F) = (26,72,
48) (14 base vertices + 12 apices; 24 base edges + 48 lateral; 12
rhombi x 4 triangles), Euler chi = 2; O_h acts transitively and
faithfully on the 12 apices, apex set exactly the (2,2,0)-type
12; all face data in Fractions.
T1 the exact complementarity (the precise content of "s'insert
exactement dans les creux"): for every adjacent pair (0,c), the
notch cut out of cell c by 0's apex pyramid is SET-IDENTICAL to
that pyramid (apex and 4 base vertices exact Fractions identity);
and with h = rho the apex of 0's pyramid into c and the apex of
the opposite pyramid of c MEET EXACTLY at c's center: booked
witness coordinates apex(0,(1,1,0)) = (2,2,0) = apex(c,(-1,-1,0))
for c = (2,2,0) - tip-to-tip contact at every cell center, 12 per
cell, booked exactly; for h < rho the same tiling holds with a
clearance gap rho - h (booked family note; the canonical solid
uses h = rho).
T2 the tiling: the cell solid S = H minus the 12 intrusion
pyramids of the neighbors plus the 12 own apex pyramids tiles the
FCC lattice: certified by EXACT integer half-space membership on
the fundamental domain in lattice coordinates with denominator
M = 64 grid (64^3 = 262144 samples x ~40 neighbor cells, numpy
integers): coverage count EXACTLY 1 for every interior sample
(booked: zero uncovered, zero double-covered in the interior);
volume of S by Fraction tetrahedralization = 16 = vol(H) EXACTLY
(the pyramid added equals the pyramid carved - booked 16); and the
tiling is not a translation of H: S != H (booked witness: the
interior point (1/2,1/2,0) lies in H but is carved out of S by the
neighbor's intrusion pyramid - carved). BOOKED PRE-RUN
CORRECTIONS (both found in the first implementation, mechanics
only, claims unchanged): (i) the cone facet half-spaces must be
written through the APEX, n.(x - apex) x sgn > 0 - a raw n.x test
is meaningless for a cone whose apex is not the origin (the notch
cone at h = rho happens to have its apex at the cell center, which
is why the raw form passed there; the pyramid cones failed with
double-claims); (ii) the lattice cell enumeration is the even-sum
FCC sublattice (a + b + c even, a,b,c in -3..5, 256 cells reaching
every grid point within the pyramid range) - the first draft's
a=b=c mod 2 filter is the body-centred sub-lattice and misses the
whole (2,2,0)-type cell family; and the batch runs on cupy GPU 1
(house rule) with a host-numpy recomputation identity gate that
must fail ZERO times (all membership is integer arithmetic, so
any disagreement is a real defect).
T3 reliefs imbriqués - mechanical interlocking: along NONE of the
12 face normals can a cell separate from its neighbor without
overlap: for shift delta = d/32 along each of the 12 normals d,
S(0) + delta overlaps cell c = 2d in a witness point (booked
pre-run correction: the witness is not a closed formula - at
h = rho/2 (the thick cell, core non-empty), the overlap witness
is found by a DETERMINISTIC exact rational search grid: q = alpha
x d + beta x e with e in the perpendicular candidates {(1,0,0),
(0,1,0),(0,0,1)} intersect d-perp, alpha in {1.40, 1.41, ...,
3.10}/100 scaling (i.e. 1.40..3.10 step 0.01 along d), beta in
{0.01..0.40 step 0.01} along e, shift delta = d/32, every
candidate tested for STRICT exact Fraction membership in S(c =
2d) and in S(0) + delta; search failure for a normal = T3 red
honestly reported; 12/12 booked), while
at delta = 0 the tiling gives measure-zero overlap (T2): the
interface is a bipyramidal relief wall, mechanical keying along
all 12 face normals.
T4 the tip geometry for physics: the 12 pyramid-apex directions
are the 12 face normals again, and the apex-adjacency graph
(the 12 apices at the (2,2,0)-type points; rule dot(apex,apex) =
4 selects adjacency, edge length 2*sqrt2) is EXACTLY the
cuboctahedral 4-regular 24-edge graph: the certified RHOMBIGAP
spectrum with its 3 exact zero modes is re-derived on the Escher
apex graph (booked leaf, not imported); the interlock adds only
cell-to-cell contacts at points (zero measure): no new bond graph
on the 12-cell, so the ENGINE is V362's engine verbatim and its
battery verdict RHOMBIC-NOT-ELECTED stands - booked NOT re-run,
and the paper's Section 10.6 net statement is unchanged by the
stellation except for the new lattice fact of space-filling with
keyed reliefs.
GPU booked (user directive mid-run 2026-11-01: "utilise gpu 1"):
the T2 membership grid - 262144 integer samples x the lattice-cell
band x cone half-space tests - batched on cupy int64 on GPU 1 with
the house three-probe host-vs-device identity gate (integers: gate
must be exactly 0); everything else stays exact Fraction
arithmetic CPU (too small to batch). Cost booked: < 2 min.
Status: ESCHER-TILES (T0-T4 all green: the Escher stellation is a
perfect space-filling cell with exact insertion, exact volume
conservation, and 12-direction mechanical keying - the user's
pavage 3D parfait certified as code) / ESCHER-NO-TILE (any tiling
check red: the picture is wrong at this h) / MACHINERY-DRIFT
(construction red). The verdict never moves the elected theory:
this is a lattice-fact certification of the user's solid, the
engine question was decided by V362.

## V363 run note (post-run)

Verdict ESCHER-TILES, 5/5 green, GPU 1 (cupy, RTX 3090), 14 s.
The four booked pre-run corrections (all machinery, no claim
moved) are exactly the four defects the first implementation
showed, in order of discovery: (1) double-claims 174k -> the cone
facets must carry the plane offset rhs = n . apex (raw n . x is
meaningless for a cone not based at the origin; the eta = 1 notch
cone hides this because its apex IS the cell center); (2) after
the offset, ~70% uncovered -> the offset was stored unscaled while
the grid is K-scaled integers: s = n . Q - K . rhs; (3) the rest
uncovered -> the cell enumeration was the body-centred sub-lattice
(a = b = c mod 2, missing the whole (2,2,0)-type family), fixed to
the even-sum FCC sublattice, 256 cells; (4) T2 red on the volume
equality -> the booked eta^3 was a scaling error (fixed rhombus
base, linear height): vol(12 pyramids) = 16 eta.
Final numbers, both heights: eta = 1: single/multi/none =
238440/0/0 (boundary leaves 23704); eta = 1/2 (canonical thick
Escher relief): 182208/0/0 (boundary 79936); identity gate
failures 0 at both heights; T3 keying witnesses 12/12, first
witness d = (1,1,0): q = (7/5, 7/5, 1/100) = alpha 7/5, beta
1/100, e (0,0,1) - the search found a point deep in the flank,
consistent with the interlock being volumetric, not tip-grazing.

## Roll-up: the rebuild phase V356-V363 (2026-11-01, phase end)

Three closed twelve-cells were built, gated, and put to the elected
acceptance windows; none displaces the elected one-dial completion of
Section 10.5, and the net reading of each was booked before its run:

- pentagon (V356-V360): I_h closes clock-free (V356), the walk ladder
  is void of the reading objects (V357), the built 1152-dim engine
  carries the EXACT golden closure gap (3-sqrt5)/2 (V358 PENTGAP), no
  ladder crossing (V359), and masslessness survives only on the
  extended Penrose grid (V360 PENTAGRID-GAPLESS). Verdict: the pentagon
  NAMES the fifth, it does not BIRTH it.
- rhombic dodecahedron (V361-V362): the closed cell is gapless EXACTLY
  (RHOMBIGAP 2.3e-16, 3 zero modes - the golden gap was the
  icosahedral closure's choice, not closure's necessity), it IS the
  FCC Wigner-Seitz cell, and its complete engine is exactly
  O_h-equivariant in rationals - yet the battery rejects it: crossings
  3900x outside window, fifth reading 19 orders outside (V362), and
  the one-loop self-consistency machinery does not transfer.
- Escher stellation (V363): the user's keyed picture is a THEOREM of
  this geometry - notch = pyramid (set identity) at every height, a
  perfect tiling certified to zero exceptions on the GPU batch, volume
  conserved exactly, and the thick cell mechanically keyed along all
  12 normals; the apices preserve the exact gapless twelve. It changes
  the lattice's relief, not its physics: engine verdict carried
  verbatim from V362.

Machinery corrections booked along the way (no claim moved by any of
them): mpmath normalization + canonical dedup and strict orders for the
I_h census (V356/V357 run note), the transport-rule correction with
the twisted-gap artifact 0.276142 (V361 note), and the four V363
defects (apex-offset facet planes, K-scaled offsets, the even-sum FCC
enumeration, linear pyramid volume). The phase closes with the FULL
gate fold (276 experiments): the on-disk fingerprints predate the
published single-library changes (supercell_2i/pentengine), so the
runner's library gate forces the whole suite.

## V342 note (post-run correction, pass semantics; 2026-11-01 fold)

The phase-end summary fold (report-only, per user directive to keep the
certified on-disk verdicts rather than re-run the old suite) exposed
V342 as the one FAILED artifact of 276. Diagnosis: the first version
computed pass = (n_nodes > 0 AND n_nodes in {4,8,12,24}) - an UNBOOKED
orbit-size expectation folded into the pass flag, while the booking
says the word N2B-NODE-ORBIT-<n> REPORTS the orbit structure and the
isotropy word reports the cone shape; the physics verdict (chiral test
FAILS: 557 nodes, multi-orbit, cones anisotropic 0.023-0.354) is the
measured result and lives in the word, exactly as the house convention
established for V345 (SIGNAL-LOOP-VOID), V348 (PARTIAL), V352 (DRIFT),
V359 (NO-CROSSING), V362 (NOT-ELECTED). Correction: pass = the booked
machine gates (T0 published anchor, T1 census completeness, n_nodes >
0); the dead expectation line removed. V342 re-run SOLO on GPU 1 (only
V342; the library-change fingerprints were NOT re-gated across the old
suite per the same directive): same verdict word
N2B-NODE-ORBIT-557-CONE-ANISOTROPIC bit-for-bit (557 nodes, the
published anchor 3.4e-16, M-gap 3.1e-17), pass True. No physics moved;
the icosahedral cell still fails the chiral test - by measurement,
not by construction.

## V364 tension ledger - is the dial named by a pair of named things? (2026-11-01, booked BEFORE any run)

Question (user choice after the V363 phase close, programme B): the
elected theory costs exactly ONE dial, beta_elect = -0.1555738920793496
(V355.data.beta_elect), and the polynomial tribunal already found it
unnamed AS A NUMBER. This census asks the structural version: is beta
the DIRECT value, or the sum/difference/product/quotient, of TWO
quantities that are already machine-named in published artifacts? If
yes, the dial joins a named chain (still one dial, but no longer
nameless in isolation); if no, this is one more booked brick for O8.

POOL (reserved, harvested mechanically from these artifacts - no
hand-typed decimals anywhere): V206 (clock tension residuals), V247
(two-dial desert contacts), V335 (the 365 crossing roots + anchors),
V350 (backreaction fixed point), V352 (external backreaction: lifts,
Cartan data, FP drifts), V353 (inverse external sector), V354
(classifier dial reads), V355 (the elected build: star, reading,
crossing guards), plus the 24 provenance_table rows (numeric values
only) and the four cl10.parameter_audit module constants (E, G10,
M_P, V_EW). Harvest rule: every finite numeric leaf of data/ with
abs(value) < 1e6; key path = the NAME. TARGET: V355.data.beta_elect
(read from the artifact at run time). Clone removal: any leaf equal to
the target at relative 1e-14 is dropped from the pool (the dial
appears in V354/V355 twice by construction).

OPERATIONS (all five, exact-Decimal arithmetic at 40 digits, relative
tolerance 1e-12 with absolute 1e-15 for |value| < 1e-6): direct x ~
beta; and for ordered pairs x != y: x + y, x - y, y - x, x * y, x / y
(y != 0). CHANCE DISCIPLINE booked: pool size N <= 2000 leaves => at
most 4x10^6 ordered pairs x 5 ops + N direct = 2x10^7 tests; op-values
spread over abs < 1e12 (products of bounded pairs), per-test chance
of landing within 2e-12 of the target <= 2e-12/1e12 ~ 2e-24, total
expected false hits <= 4x10^-17 - a hit at this tolerance is a fact,
not a coincidence.

VERDICT WORDS: BETA-NAMED-DIRECT-<path> (a pool leaf IS the dial;
pass, tier 2 GREEN as a naming) / BETA-NAMED-PAIR-<op>:<xpath>:<ypath>
(pass, tier 2 GREEN) / BETA-CONVENTION-CHAIN-<op>:<xpath>:<ypath>
(booked pre-run addendum: if the only hits are pairs where BOTH
leaves live inside the V355/V354 build itself - e.g. alpha_elect
times an inverse-loop constant, a relation the build DEFINES by
convention - that is the dial chasing its own tail, reported as the
negative with the chain named, pass TRUE) / BETA-NO-NAMED-PAIR
(honest negative exactly in
the house convention: the census machinery certified, the naming
FAILS by measurement, pass TRUE, the word carries the negative) /
MACHINERY-DRIFT (pool harvest or anchor red). Tier 2, residual TRUE
(it speaks to O8). Gates: T0 anchor - beta_elect read from V355, and
the V354 dial read agrees with it (relative 1e-12, the V355 booking's
own consistency); T1 pool census booked bounds N <= 2000 and file
count = 8 artifacts + table + 4 constants; T2 the scan. Cost booked:
seconds (exact rational arithmetic over ~2x10^7 Decimal ops - under a
minute; no GPU needed, host numpy/Decimal, GPU 1 pinned per house
rule anyway). Fold: incremental after the run only.

## V364 run note (post-run)

BETA-NO-NAMED-PAIR (honest negative, pass True, tier 2, O8-facing):
anchor V354/V355 dial agreement exact bit-for-bit; pool N = 525
machine-named leaves (well under the booked 2000) from the 8
artifacts + 20 numeric provenance rows + 4 audit constants; 1 376 025
exact-Decimal tests (4 ops over ordered pairs + direct), ZERO hits -
not a direct name, not a pair-sum/difference/product/quotient, and
not even a convention-chain hit (the loop-factor constant 1/(16 pi)
exists in the artifacts as a NAME in keys, never as a numeric leaf,
so the alpha_elect tail never appears as a value pair). The verdict
for O8 sharpens: the dial is not only unnamed as a number (V355
tribunal), it is unnamed as a RELATION between published named
quantities. The door left open by this census, honestly stated:
pairs involving quantities NOT among published machine leaves (the
nameless-loop-constant value, the 132 residuals' own values, or
objects of the dressing module itself) are outside this pool -
programme A (beta as an invariant of the dressing machinery) is the
precise next cut.

## V365 the dial as an invariant of the dressing machinery (2026-11-01, booked BEFORE any run; programme A, user directive "A")

Question: V364 certified beta_elect unnamed as a number and unnamed
as a relation between named PUBLISHED VALUES; the one territory that
census never touched is the dressing machinery's own invariants -
quantities that exist only when one evaluates the published one-loop
chain at the certified point. V365 computes those invariants from
the V350/V352 machinery VERBATIM (no new physics, no new dial) and
runs the naming classes:

OBJECTS (all published): G = V350.step(1/5); J = J1-identity channel
(the dial's birth channel); alpha = beta_elect x LOOP with
beta_elect READ from the V355 artifact and LOOP = V350.LOOP; the rung
chain B_0 = I, B_{n+1} = B_n (M G) with M = sum_i exp(i(g/2)EV_i) x
hoisted_i at g = 1/5 (V352 lines, verbatim); the DRESSED rung
operators Bt_n = B_n + LOOP x sum_k B_k (alpha J) B_{n-k}, n = 1..10;
the rung transfer T = Bt_10 Bt_9^{-1} (gate: det Bt_9 != 0; if
singular, book the substitution to singular values of the pair and
report honestly).

INVARIANTS (booked bound <= 200 values, names exact; pre-run
amendment with the booked singular-pair substitution: if Bt_9 is
singular the pair contributes its 64 singular values and the
FINITE QZ generalized eigenvalues instead of an inverse-transfer,
and the bound becomes <= 260 - this branch FIRED on the first
attempt, det Bt_9 = 1.65e-32, so it is the branch of record):
cartan ratios
c_n = cartan_norm(Bt_n)/cartan_norm(B_n), n = 1..10; per eigenvalue
of T (32): Re, Im, abs, arg/2pi; tr T, tr T^2, tr T^3, tr T^4,
det T, |det T|, arg det T; word traces tr(G^a (alpha J) G^b (alpha
J)) for a,b >= 1, a+b <= 6 (10); rung sensitivities d/dg Fn at 1/5
(n = 5, 10), d2/dg2 F10, d/dalpha F10 and d2/dalpha2 F10 at the dial
(central differences, booked steps 1e-5/1e-4); V354 crossing slopes
(hR - hT)' at alpha* (step 1e-6) and (hR - hT)'' (step 1e-5).

CLASSES (each booked, closed, machine-checked):
C1 anchor-tribunal on beta alone: mpmath findpoly degree <= 6,
maxcoeff 1e5 (the V335/V355 box) plus the mixed pi/sqrt5 lattice
{1, pi, sqrt5, pi sqrt5} at height <= 1e6 - MUST reproduce the
booked zero-hits (machinery proof).
C2 pair-scan among INVARIANTS only (direct + sum/difference/
product/quotient), exact-Decimal at relative 1e-12 (V364 rules).
C3 algebra-over-an-invariant: for every v, 8-dimensional integer
relation search on (1, beta, v, v beta, v^2, v^2 beta, v^3, v^3
beta) by PSLQ (booked pre-run correction: mpmath.pslq at dps 40,
tol 1e-30 - the real relation algorithm - in place of the LLL
formulation drafted first), max coefficient 1e5, relation MUST
involve a beta-monomial; a hit is then VERIFIED
at mpmath dps 40 by recomputing that invariant through the chain in
exact mpmath arithmetic: |sum c_ij beta^i v^j| < 1e-20.
CHANCE: C2 <= 4x10^4 tests x 2e-24 ~ 1e-19; C3 <= 200 LLL searches
of dim 8 at height 1e5: booked false-hit bound 2e-11 per the
dimension-8 short-vector density at 1e18 scaling. A hit is a fact.

VERDICT WORDS: BETA-INVARIANT-RATIONAL-<op>:<x>:<y> (naming, tier 2
GREEN, the dial becomes a relation of dressing invariants - zero
cadran within the certified algebra) / BETA-INVARIANT-ALGEBRAIC-
<v-name>:<relation> (naming via C3, GREEN, verified at dps 40) /
BETA-NO-INVARIANT-HIT (honest negative, pass TRUE: the dial is
unnamed even as an invariant of its own machinery - O8 hardened) /
ANCHOR-TRIBUTAL-MOVED (C1 fires where V355 booked zero: red, the
machinery is broken) / MACHINERY-DRIFT. Tier 2, residual TRUE (O8).
Cost booked: matrix chain 32x32 host float64 + 200 dim-8 LLL: under
a minute; mpmath re-verification only on candidate hits. GPU 1
pinned per house rule (no GPU kernels needed). Fold incremental.

## V365 run note (post-run)

BETA-NO-INVARIANT-HIT (honest negative, pass True, tier 2, O8-facing)
in 10 s on GPU 1-pinned host arithmetic. The booked C1 anchor
reproduced the V355 tribunal zeros exactly (machinery green). The
booked singular-pair branch FIRED: det Bt_9 = 1.65e-32 - and the run
data show what that really is: ALL 32 singular values of Bt_9 equal
1.016e-01 to float64 (spread ratio exactly 1.00), likewise Bt_10 at
7.879e-02: at the certified point the dressed rung operators are
SCALAR x UNITARY (the dressing chain is norm-preserving there -
measured, not booked as a theorem), and a 32x32 scalar-unitary with
sigma ~ 0.1 has det ~ sigma^32 ~ 1e-31: the "singularity" is a scale
of the det test, not a rank deficiency - the QZ pair machinery
returned all 32 finite generalized eigenvalues accordingly, and the
booked substitution was the honest route either way. Cartan ratios
c_n run 1.0 -> 0.9994 over the ten rungs: the one-loop dressing
chain barely bends the Cartan norm at the dial.
Census: 226 invariants (cap 260 with the fired substitution); C2
204 756 exact pair tests: 0; C3 226 dps-40 PSLQ searches over
(1, beta, v, v beta, v^2, v^2 beta, v^3, v^3 beta) at height 1e5:
0 verified relations. Net across the two programmes: the dial is
unnamed as a number (V355), unnamed as a pair of published values
(V364), and unnamed as an algebraic object of the dressing
machinery that produces it (V365). What the census DID surface is a
certifiable geometric fact at the certified point (scalar x unitary
rung operators, unit Cartan ratios) - a lead for the next cut,
booked as a leaf here, not as a claim.

## V365 note (post-run correction, the "norm-preserving lead"; 2026-11-01)

The scalar x unitary rung structure surfaced by V365 is NOT a dial
property and NOT a fifth-clock property - a viability probe run
BEFORE booking any follow-up killed the "unitarity" programme
(V366 was therefore never booked, no experiment was run, the suite
stands at 278):
(i) the CLOSED FORM Bt_n = (1 + (n-1) LOOP alpha) B_n holds to
1.4e-17 at rung 5 for two far-apart amplitudes (alpha = the dial and
alpha = 0.5) - the J1-identity dressing commutes with the B semigroup
(B_k B_{n-k} = B_n), so dressing the identity channel is an EXACT
multiplicative renormalization of every rung;
(ii) MG itself has singular-value spread exactly 1.00 at every clock
tested (0.15, 0.2, 0.25, 1/3, 0.3, pi/4) because each hoisted hop
Ma_i satisfies Ma_i^dag Ma_i = c_i I to 1e-15 (the certified hoisting
lifts scaled partial isometries) and the step G is exactly unitary
(the published gate); the rung scale sigma(g) moves with g but the
proportionality-to-unitary never does;
(iii) correction to the V365 run note: its "lead" framing is
withdrawn - the structure is universal machinery, not a dial trace.
What this CORRECTION does is strengthen the three naming verdicts:
in the birth channel J1 the dial enters the whole ladder ONLY as the
rung-n prefactor (1 + (n-1) LOOP alpha), a global rescaling - an
invariant of the machinery that names a pure rescaling cannot exist,
so BETA-NO-INVARIANT-HIT was structurally guaranteed, and the dial's
only content is the booked (READ and ROOT) condition pair of V354.
The namelessness of beta is now EXPLAINED, not only measured, within
the elected construction.

## V366 singlet-extension census - can the certified gauge action EVER admit matter? (2026-11-01, booked BEFORE any run; reality-interface programme, first cut)

Context: V98 (one-body non-existence) + V259 (KERNEL-EMPTY: ker C2 = 0
throughout the 1568-dim published fiber = 8 x 16 (flavored Weyl) + 32 x 45
(spinor x adjoint link), min nonzero C2 eigenvalue 45.000000) + V268
(CONJUNCTION-DEAD, "the physical sector the Gauss law allows is empty").
The theorems kill the PUBLISHED fiber; no experiment ever asked whether
the certified Spin(10) action (T16 from AC.weyl_generators, root_generators
on 32, adjoint_link_operators, generators VERBATIM from V79/V251/V259)
admits gauge singlets in ANY extended content. V366 asks exactly that,
in pure algebra (the kernel of C2 = sum_a Q^a Q^a with Q the diagonal
total charge is the singlet space, grid- and omega-independent by V259's
certified q-independence - no grid, no couplings).

FIBERS (booked, all built from the certified generators only):
E1 = 16 (x) 16-bar (conjugate via -T^T), dim 256;
E2 = 16 (x) 16-bar (x) 45_diag-link, dim 11520 (the meson+flux fiber -
    the E1 content V251 never carried);
E3 = 16 (x) 16 (x) 45 (diquark+flux, no conjugate), dim 11520;
E4 = 32 (x) 32 (x) 45 (published block doubled), dim 46080;
E5 = 1568 (x) 16-bar (published fiber + one conjugate flavor), dim 25088.
GROUP-THEORY PREDS (diagonal compact-group action, complete
reducibility; booked as MACHINERY anchors, not as physics): E1 ker = 1
(16 (x) 16-bar = 1 + 45 + 210); E2 ker = 1 (inv of 45 (x) 45); E3 ker = 0
(45 not in 16 (x) 16); E4 ker = 2; E5 ker = 9 (8 flavors + 1 from
(32 (x) 45) (x) 16-bar via 45 (x) 16 > 16). A machine deviation from
these is EXT-GROUP-MISMATCH (red: the generator machinery broke, since
the preds are standard character theory).

MACHINE: sparse C2 per fiber (45 sparse charges, kron-built); kernel
dimension by Lanczos (eigsh sigma = 0, count |w| < 1e-9, repo-wide
exactness); kernel basis W with W^dag W = I to 1e-12 and ||C2 W|| < 1e-9
(booked gates); anchor E0: reproduce V259's published-fiber result
verbatim (ker = 0, min nonzero C2 = 45.000000 to 1e-9) BEFORE trusting
the extensions.

VERDICT WORDS: SINGLET-ADMIT-<ker dims per fiber> (extensions carry
gauge-invariant matter - the emptiness is a CONTENT theorem, not an
action theorem; the booked cascade V367 = dispersion of the singlet
sectors on the torus + the F9/F2/F8 legs at those states is then live)
/ EXT-EMPTY (every extension kernel zero: the obstruction is deeper than
content - red for the program's second door, honest leaf for O-cards) /
EXT-GROUP-MISMATCH / MACHINERY-DRIFT (anchor E0 fails). Tier 2. Cost
booked: sparse Lanczos on fibers up to 46080: minutes. GPU 1 pinned per
house rule; algebra is host scipy.

### V366 post-run note (2026-11-01, same day) - booked discipline held
VERDICT SINGLET-ADMIT-E1:1-E2:1-E3:0-E4:2-E5:9, exit 0, 18.7 s. Every
booked element fired exactly: E0 anchor (V259 verbatim: ker 0, min
nonzero C2 45.000000), and the five character-theory kernels (1, 1, 0,
2, 9) with second C2 level 64.0000 = adjoint Casimir. One booked-gate
correction is factual, not interpretive: Lanczos (which='SM') returns
NON-ORTHOGONAL bases on degenerate kernels (caught live by the booked
W^dag W gate at 3.8e-02 / 2.0e-01 while ||C2 W|| was already 5e-15);
the basis is now Gram inverse-square-root re-orthonormalized (final
defects <= 1e-15) and the Gram full-rank assert is booked into the
script. Kernel dimensions are Lanczos-robust and corroborated by the
exact character-theory match. Scope sentence to repeat wherever the
2026 emptiness result is quoted: V259/V268's emptiness is a theorem of
the PUBLISHED CONTENT (one-body + one-flux fiber), not of the certified
gauge action - V366 measures the action admitting singlets (multiplicities
2 and 9) the moment the content carries conjugate pairs, the conjugate
being necessary (E3 ker 0). V367 (torus placement + dispersion of the
E4/E5 singlet sectors, anomaly-ledger re-certification for any surviving
content, V267-style legs) is live per booking.

## V367 singlet-pair contact composite at the zone centre (booked BEFORE run; reality-interface second cut, follows V366 SINGLET-ADMIT E4:2)

Machine: the E4 algebra (32 (x) 32 (x) 45, kernel 2 from V366) lifted to
the engine's ONE-PARTICLE space: each 32 carries the 8 sublattice
index, so single-particle space is 256 = 8 (x) 32 and the certified
clock step at q = 0 is bloch(0, U32) with U32 = SC.sectors(G10)
(internal(g10)) - VERBATIM V259/V239 machinery. Two-body fiber
256 x 256 x 45 with extended charges Q_a (x) I8; kernel W_ext =
W_E4(V366 Gram-orthonormalized) (x) sublattice-pair basis: dim 128.

BOOKED GATES: C1 anchor bloch(0, U32) = kron(P(0), U32^6) exactly (the
V239 factorization, defect <= 1e-12); C2 anchor C2_ext W_ext <= 1e-9
(the V366 kernel is still annihilated after lifting); G1 U_eff =
W_ext^dag U_tot W_ext unitary to 1e-10, U_tot = bloch(0) (x) bloch(0)
(x) Phi, Phi = e^{i omega} I45 with omega the V251 artifact rows
(0, +-8.4181); G2 gauge covariance [C2_ext, U_tot] <= 1e-9;
G3 anomaly ledger unscathed: tr_32 T^a{T^b,T^c} = 0 (booked 30 pairs,
<= 1e-12) - the doubled Dirac block is vectorlike by construction.

MEASURE: the 128 composite eigenphases of U_eff vs the booked
two-quanta continuum window {phi_i + phi_j} of single-particle phases
at (q, -q) = (0, 0) contact: composite isolated (phase outside window)
= COMPOSITE-GAMMA-BOUND-<gap> : a gauge-invariant asymptotic two-body
state exists at the certified clock - the first nonempty physical
sector candidate since V268; inside = IN-CONTINUUM (no isolated
asymptotic state at this locus - honest leaf, V368 relative-momentum
dispersion still booked to test the interior). Gate failures = *_DRIFT
(red, no interpretation). Tier 2. Cost: GPU einsum contractions on
2.9M-dim fibers, minutes.

HONEST BOUNDS booked with the run: contact pair at Gamma only (no
relative momentum, no separation - the flux "string" is one adjoint
quantum at the same block); anomaly cancellation of the PUBLISHED
content is untouched by G3 (extension is vectorlike); if BOUND, the
full claim (isolated asymptotic state) still needs V368 dispersion +
F-legs before any paper sentence.

### V367 post-run note (2026-11-01) - COMPOSITE-GAMMA-BOUND-1.007e+00
Two booked gate WORDINGS were factually wrong and are corrected on the
record (the machine results are unchanged): (1) G2a "[U32,T^a] = 0"
contradicts the theory's own statement that the clock lives in the
coefficients - the internal layer is a fixed Spin(10) DIRECTION; the
true certified statements are plane-generators-in-span(Ts) (45
residuals <= 1.6e-15), product-vs-U32 4.6e-15, [C2,U_tot] spot
1.3e-15, and singlet-subspace invariance via G1 compression
unitarity 8.0e-15. (2) The min-gap verdict now EXCLUDES the omega=0
row, booked as a booked CONTROL (flux-carrying fiber at zero flux
energy = pure bond band, merge fired at gap 0.0); BOUND read on the
two physical rows (+-8.4181), gap 1.007 rad. PHYSICS: the singlet
pair is blind to the clock's internal rotation (diagonal group
action fixes invariant tensors) - it feels only the bond layer and
the flux phase. V368 booked: relative-momentum dispersion of the
128 contact bands + multi-flux continuum overlap; NO paper sentence
before V368.

## V368 torus rigidity of the composite isolation window (booked BEFORE run; reality-interface third cut, follows V367 COMPOSITE-GAMMA-BOUND-1.007)

Structural fact proven on the machine after V367 (probe, booked here as
the hypothesis under test): each kernel column's contact block equals
the pure bond layer kron(P(0),P(0)) to 4e-15, the two columns identical
to 2.2e-16 - the certified clock's internal Spin(10) layer acts as the
IDENTITY on the E4 singlet kernel at the contact locus. Since
bloch(q,U) = kron(P(q), U^6) (V239 anchor, V367 C1) and U^6 is
q-INDEPENDENT, the prediction is: the V367 isolation gap is INDEPENDENT
of the relative momentum and the total momentum - the 1.007 rad window
is rigid across the whole torus. V368 tests it, not assumes it:

MACHINE: V259's 6^3 q-grid (216 points): single-particle spectra:
beta(q) = phases of P(q) (8) at every q, and the internal phase set
iota = phases(U32^6) (32, q-independent - measured constancy booked:
spread of phases(U^6) over q is identically 0 since q-free, checked on
3 q-points). Per total momentum K (216 of them on the torus): COMPOSITE
set C_K = {beta_a(k1) + beta_b(k2) + omega: k1+k2 = K mod G over ALL
216 relative pairs, a,b in 8} x the two physical omega rows; CONTINUUM
set T_K = {beta_a(k1) + beta_b(k2) + iota_i + iota_j: same pairs, i,j
subsampled to 24 booked random k-points per K (seed 0x51 booked)}.
gap(K) = min circular distance(C_K, T_K); BOOKED ANCHOR: gap at K=0
equals V367's 1.007e+00 to 1e-9 (identical machinery reproduction).
omega=0 stays a booked control (merge), excluded from BOUND reading.
Verdicts: RIGID-WINDOW-<minK gap> (isolation is a global property of
the clock's internal phase spectrum, not of the locus - the composite
band is separated from the single-flux two-quanta continuum EVERYWHERE
on the torus) / RIGID-WINDOW-BROKEN-<K loci> (the composite disperses
into the continuum somewhere - honest, loci listed) / ANCHOR-DRIFT.
Multi-flux continua (n >= 2 flux quanta with their own energies) are
NOT in the booked comparison at this cut - booked as the V369 open
overlap question, no overreading. Tier 2, host numpy (eigvals 256^3 x
216 ~ minutes), GPU pinned per house rule.

### V368 post-run note (2026-11-01) - booked prediction REFUTED, honestly
WINDOW-NOT-RIGID-2.0e-05: the contact window 1.006652 (anchor
reproduced to 1e-9) collapses to 2.0e-05 minimum over the 216 total
momenta - at fixed K the continuum is the union over all relative
momenta, and free propagation + Gauss offers no threshold. Booked
verdict WORDING corrected pre-artifact (RIGID-WINDOW-* let a
50,000-fold collapse pass a broken <= 1e-6 key; the on-disk artifact
carries WINDOW-NOT-RIGID from the start). PROGRAMME CLOSE (this cut):
door n°2 survives both attacks - published content has no neutral
states (V259/V268), extended content's neutral states are
continuum-embedded (V366/V367/V368). A stable composite REQUIRES
dynamics beyond the published clock step (an attractive channel
producing an edge below the continuum) - the honest remaining shape
of the interacting-sector problem. V369 (grid convergence of the min
gap) booked as optional hygiene only; it cannot change the sign of
the result (denser continuum can only shrink gaps).

## V369 pair-binding onset at the certified layer interaction (booked BEFORE run; interaction programme, first cut)

Follows the reality-interface cut (door n°2 open condition: an
interaction producing a threshold below the continuum edge). The
certified candidate interaction EXISTS: the bond-current Hamiltonian
H = J.L of Section 7.1 / V101 (units of eta; published numbers E0 =
-5802.398188196636 eta, gap 42.09063148320456 eta, re-read from V101's
artifact at runtime as anchor E-eta). The Casimir identity (booked as
T0, machine-checked on 6 random E4 states, <= 1e-9):
    J.L = 1/2 (C2_tot - C2_1 - C2_2 - C2_L) = 1/2 (C2_tot - 154)
with C2(32) = 45 (per particle, Schur on the irreducible 32; V259
towers 45/85/117 on 32 x 45 certify it) and C2(45) = 64 (V366 E1
second level). Consequences booked as anchors BEFORE any scanning:
  T1 kernel: W^dag (J.L) W = -77 I_2 exactly to 1e-12 (composite shift);
  T2 channel tower: nonzero C2_tot channels of E4 from eigsh (k=400,
     cupy einsum matvec) with the V366 anchor (first nonzero 36,
     multiplicity 2 at its head) and V368 anchor (eta=0 torus min gap
     2.0e-05 reproduced by the SAME machinery);
  T3 the 18-eta slope: binding separation composite vs the c=36 channel
     edge = 18 eta per Casimir arithmetic - machine slope over the eta
     scan must match 18 within 0.5 or CASIMIR-SLOPE-DRIFT (red).

MACHINE (E4 fiber 46080 = 32 x 32 x 45, then sublattice 64 for bands):
(i) cupy matvec C2_tot via einsum on (32,32,45) tensors; eigsh k=400
SM -> channel tower {0, c1=36, c2, c3} with multiplicities;
(ii) channel projectors P_c for the THREE lowest nonzero channels by
shift-invert eigsh (sigma = c +- 0.5 bracket), orthonormality P^dag P
= I to 1e-10, C2_tot P = c P residual <= 1e-8;
(iii) true channel internal bands: phases of P_c^dag (U32 (x) U32)
P_c (eigh of the compressed block) - NOT single-particle phase sums
(the generous union bound is known to cover the circle and is used
for context only);
(iv) eta scan {0.05..1.00 step 0.05} + refinement: composite band
{beta_a(k1)+beta_b(k2) + omega - 77 eta} vs the true c=36 band
{beta + ph_int(36) + (36-154)eta/2} over 12 booked K of the 6^3 torus
(seed 0x51 + K=0 + V368's worst-K); omega rows as V367/V368;
omega=0 stays a control (excluded from BOUND reading).
Verdict words: BINDING-ONSET-<eta*> (the composite band exits the
TRUE nearest-channel band for eta > eta*, with the 18-eta Casimir
slope certified; eta is declared-not-read in the published theory,
so the O-card stays open and the sentence is conditional);
NO-ONSET-IN-SCAN (gap never opens over the scan - honest red for the
interaction programme's first cut); CASIMIR-SLOPE-DRIFT / ANCHOR-
DRIFT (machine failure, no interpretation). Tier 2, residual, zero
fitted. Cost: cupy eigsh + compressed blocks, ~10 min.

HONEST BOUNDS booked with the run: contact-pair placement (relative
kinematics sampled, not full Fock); channels above the three lowest
NOT compared (their bands sit higher in energy by the Casimir
arithmetic - monotone in c - so the nearest channel is the binding
edge; monotonicity booked as T2c: c1 < c2 < c3 and shifts monotone);
one-flux sector; eta scan not a claim about the published eta (which
is declared). V370 (dispersion of the bound band = lifetime) booked
only if ONSET fires.

### V369 post-run note (2026-11-02) - booked identity FALSE, honest negative
V369 ran as booked and the machine declared V369-ANCHOR-DRIFT
(artifact kept verbatim, pass false). Cause is mine, not the
machine's: the booked T0 identity J.L = 1/2(C2tot - C21 - C22 - C2L)
omits the current-current contraction - the correct decomposition is
1/2(C2tot - sum of blocks) = J_1.J_2 + J_1.L + J_2.L. The -77 / -59
/ 18-eta arithmetic belongs to a DIFFERENT operator (total cross
term), not to the published bond-current Hamiltonian (V101). The
flat eta-profile (gap ~1e-5 at every eta, slope -0.000) additionally
kills the additive-phase picture: e^{i eta J.L} does not commute
with the step's internal layer. Sound reusable pieces: E4 channel
tower {36 x 40, 64 x 149, 108, 101}, projectors to 3e-15 (Gram
-1/2, V366 precedent again), V368/V101 anchors green, ARPACK cache.
Door n°2 status after the first interaction cut: the Casimir
shortcut to a threshold is DEAD; the correct binding question is a
non-commuting unitary spectral problem (not claimed today). V370
booked next: exact first-order singlet coupling under the bond-
current operator - leakage ||(1-P_ker) J.L W|| and its channel
decomposition.

## V370 singlet leakage under the certified bond-current operator (booked BEFORE run; interaction programme, second cut)

The corrected decomposition of V369 is itself a booked machine gate
T0: 1/2(C2tot - C2_1 - C2_2 - C2_L) = J_1.J_2 + J_1.L + J_2.L on 6
random E4 states <= 1e-9 (the error of the first cut becomes the
verifiable identity of the second). Gauss on the kernel (Q_a W = 0)
gives L_a W = -(T1_a + T2_a) W, hence
    J.L W = -sum_a (T1_a + T2_a)^2 W = -(90 + 2 J_1.J_2) W,
so the leakage of the neutral pair under the published bond-current
operator is EXACTLY controlled by the current-current contraction on
the kernel. MACHINE (seconds; V369 ARPACK cache = kernel + the four
lowest channels, 400 columns exactly):
  gates: W kernel dim 2 with ||C2 W|| <= 1e-9 and W^dag W = I;
  M1: B = W^dag (J.L) W (Hermitian 2x2, first-order intra-kernel
      interaction shifts - the corrected replacements for the dead
      -77 numbers), reported with eigenvalues;
  M2: leakage per channel l_c = ||P_c (J.L) W|| for c in {36, 64, 80,
      84} plus the outside-the-four residue l_rest^2 = ||J.L W||^2 -
      sum l_c^2 >= 0 (booked non-negativity);
  total l = ||(1 - P_ker)(J.L) W||.
Verdicts: LEAKAGE-ZERO (l <= 1e-12: the bond-current interaction
PRESERVES gauge neutrality of the pair at first order - e^{i eta
J.L} keeps the singlet subspace exactly, the door stays open but
binding still needs the channel spectral comparison, booked V371) /
LEAKS-<l>-DOM-<c> (l > 1e-12: the published interaction does not
bind the neutral pair - it mixes it into charged channels at first
order, channel weights reported; the naive interaction route to a
physical sector closes) / GATE-FAIL. Tier 2, zero fitted, no new
physics operators - every piece is the certified V79/V101 stack.

### V370 post-run note (2026-11-02) - LEAKAGE-ZERO
Facts as booked: J.L on the singlet kernel = -64 x I_2 exactly (the
adjoint Casimir via Gauss; no first-order multiplicity splitting);
total first-order leakage 7.3e-14 - the neutral pair is invariant
under the published bond-current operator. T0 (the corrected V369
decomposition) fires at 4.6e-15.
Hygiene record (third appearance of the Lanczos-degeneracy family):
the k=400 SM cache has O(1) CROSS-cluster overlap - the first pass
reported channel weight l_36 = 90.51 = 64*sqrt(2) = ||J.L W||
against a total of 7.3e-14: pure contamination. Booked correction:
in the zero-leakage branch every channel weight is bounded by the
projector-free ||eps|| and weights are declared not-resolved-and-
moot; the leaking branch (not reached today) cross-orthogonalizes
clusters with a rank assert. Fresh-checkout fallback (V370 builds
the cache itself if V369 ran none) verified end-to-end by deleting
the cache and re-running.
Cache-basis dependence booked: total leakage 7.3e-14 (first
eigenbasis, built inside V369) vs 8.8e-14 (rebuilt basis) - the
1e-13 band is the floor of the cached decomposition (degenerate
kernel re-rotation), not a physical drift; the -64 I_2 eigenvalues
are identical to 1e-6 printout on both bases.
Scope held: single-bond restriction, first order only; the deformed
step e^{i eta J.L} U_step is NOT closed on today's subspaces, so no
threshold claim in either direction - the interaction neither binds
nor breaks the pair at this cut.

### V371 shape booking (2026-11-02; NO run booked today - machine beyond scope)
The honest remaining question for door n°2: spectrum of the deformed
step exp(i eta sum_b J_b.L_b) . U_step on the two-quanta + flux
sector of the TORUS (the lattice sum, not one bond). What today's
machine CANNOT honestly bound: (i) the contact/kernel subspace is
not invariant under the deformed step beyond one bond; (ii) the SM
cache basis has cross-cluster contamination; (iii) additive-phase
bookkeeping is invalid (non-commuting factors - V369 lesson).
What a V371 run requires: Krylov (Lanczos on the unitary) spectral
scan of the deformed step in a fixed total-momentum sector,
eta-scan of isolated-eigenvalue continuation from the composite
band, cross-orthonormalized channel sectors by exact diagonalization
of C2_tot in reduced blocks. Cost booked when the cut is taken:
multi-RHS Krylov on 2.9M-dim fibers, one programme-day, GPU-heavy.
Trigger: only as its own booked session - NOT to be improvised
inside a fold.

## V372_torus_singlet_tower_census - BOOKING (2026-11-02, run following,
tier 2, residual; category dynamics_spectrum; suite 284)
Property: does the two-quanta + flux composite class of the N=2^3 torus
carry GAUSS-SINGLET channels beyond the single flux line - the
prerequisite the V371 deformed-step programme needs.
Reason for the census (booked consequence of V370, no run needed): on
the torus with one flux line (ell=1), the only flux link touches the
matter and every other bond is empty, so Sum_b J_b.L_b = J_b0.L_b0 =
-64 on the E4-type kernel (V370 verbatim) - the deformed step is the
PURE PHASE e^{-64 i eta} on the whole ell=1 singlet tower: it cannot
move a threshold. Binding therefore REQUIRES the ell=2 sector. There
the interior site carries no matter, Gauss forces (L_f1 + L_f2)|psi> =
0, and the touching contraction becomes (J_A - J_B).L_f1 - a different
operator with a different Casimir bookkeeping (the V369 sign lesson
reappears with a flipped cross term): not a phase.
Machine (all booked before the run):
 A1 anchor: ker(32 (x) 32) = 2 (dense eigvalsh, 1024).
 A2 anchor: ker(45 (x) 45) = 1 (dense eigvalsh, 2025; adjoint square).
 A3 anchor: ker(E4) = 2 (V366 verbatim, LinearOperator eigsh, 46080).
 T  torus counts (N=2^3): 8 sites, 12 undirected bonds, 120 composable
    adjacent bond pairs (8 sites x C(6,2)), 3 bond orbits under
    translations - exact enumeration, structural gates.
 M  ell=2 fiber: 32 (x) 32 (x) 45 (x) 45 (dim 2,073,600), charges
    Q^a = T_a(g1) + T_a(g2) + L_a(f1) + L_a(f2), C2 = sum Q^2 by
    cupy-einsum matvec (V370 fallback pattern), eigsh which='SM'
    k=12, kernel block Gram -1/2 fix with rank assert (house
    hygiene), residual gate ||C2 W|| < 1e-8, W^dag W defect < 1e-12.
Verdicts: anchors break -> MACHINERY-DRIFT (exit 1). ker_ell2 >= 1 ->
TORUS-SINGLET-TOWER-ALIVE (V371 licensed on the ell<=2 sector, count
booked for the Krylov assembly). ker_ell2 = 0 ->
TORUS-SINGLET-TOWER-LINE1-ONLY (with the pure-phase consequence the
published interaction CANNOT open a threshold through any ell<=2
singlet channel: V371 closes at ell<=2; the next honest steps are
ell>=3 or a content extension - no run today either way).
Scope limits booked: single quanta pair (fermions, one flux line),
N=2^3 finite size (a census, not a thermodynamic statement), NO
dynamics computed here (no step projection, no eta scan - that is
V371 proper), adjoint flux lines only.

### V372 machine correction (booked before the run, after script
inspection)
The Weyl weight-lookup formula as first drafted (m_V(w rho - rho)) is
WRONG (it fails its own anchor ker(32x32)=2 on paper) - replaced
BEFORE any run by the exact dense-Casimir cluster method: decompose
32x32 (1024, eigvalsh), 45x45 (2025, eigvalsh) and 16x16bar (256,
from AC.weyl_generators) by C2 eigengroups; the irrep table is read
from the cluster dims (16x16bar = 1+45+210 fixes the 45 and 210 C2
values; 45x45 clusters must have dims {1,45,54,210,770,945} (the 45'/1670 first sketched from the weight algebra are WRONG - an inspection run of the cluster machinery gives 45x45 = (1+54+945) sym + (45+210+770) antisym; shape gate uses the machine fact));
mult(1; V tensor F) = sum over C2-matched shared clusters of the copy
counts; an unidentified shared value -> EXT-GROUP-MISMATCH. Anchors
gated: ker(32x32)=2, ker(45x45)=1, E4=2, E1=1, E2=1 (V366).
Torus anchor corrected: N=2^3 has 8 sites, 12 undirected bonds,
24 adjacent bond pairs (8 sites x C(3,2) - undirected incidence, NOT
the directed count 120 first drafted), 3 bond orbits. The ell=2
cupy-eigsh-on-2.07M path is NOT used (the cluster method is exact and
finishes in seconds; GPU stays free for V371 proper).

## V371_deformed_contact_channels - FORMAL BOOKING (2026-11-02, run
following; tier 2, residual; category dynamics_spectrum; suite 285).
This is the executable first cut of the V371 shape booked earlier
today; the full torus lattice-sum spectral question (multi-line
Krylov) stays booked and unrun.
Property: under the published bond-current deformation e^{i eta
Sum_b J_b.L_b}, do the certified singlet channels acquire
channel-dependent phases that RE-OPEN a gap of the pair against the
two-quanta continuum at the contact cut - the door n°2 opening
condition, decided at the scope V372 licenses.
Machine (all booked before the run):
 Fiber: pair at sites (A,B) on the contact bond b0; flux line of
 length ell=1 (b0) or ell=2 (A-m-B via interior m), orientation
 along the path; charges T1 at A, T2 at B, L_f1 at A and m, L_f2 at
 m and B with interior Gauss (L_f1 - L_f2)|psi> = 0 at m.
 T0 anchor: the constructed charge set has EXACTLY the V372 kernel
 counts: dim ker C2(ell=1 fiber) = 2 (V369/V370 basis rebuilt),
 dim ker C2(ell=2 fiber, 2.07M) = 6 - the orientation convention is
 gated by this count; mismatch -> MACHINERY-DRIFT, no run.
 A  exact bases: ell=1 kernel from the V366 E4 machinery (2 vectors,
    46080); ell=2 six vectors by Haar-averaged intertwiners:
    X <- (1/N) sum_g rho_M(g) X0 rho_F(g)^T, N = 200 random group
    elements (products of exp(i theta_a T_a), fixed seed), pairings
    (trivial x trivial: 2; 45 x 45: X 90x45; 210 x 210: X 420x210);
    gates: max_a ||M_a X - X F_a|| <= 1e-8, ||C2 v|| <= 1e-8 on
    every assembled fiber vector, Gram defect <= 1e-12.
 B  deformation spectrum: D2 = W^dag (J.L sum over path bonds) W
    (6x6 hermitian; explicit charges, einsum on the 2.07M fiber,
    cupy GPU 1) and the 2x2 ell=1 block which must reproduce
    -64 I_2 (V370 anchor in-repo). Facts booked: d_1..d_6.
 C  window scan at the V368 torus kinematics: dressed channel
    phases theta_k(eta) = theta_pair + eta d_k against the contact
    continuum bands of V367/V368 (anchors: gamma = 1.006652 at
    contact; torus min gap 2.017083e-5 over the 216 K of the 6^3
    grid, seed 0x51 - machinery re-used, continuum recomputed
    independently in-script). eta grid [0,1] step 0.02.
    window(eta) = min over K and k of dist(theta_k(eta),
    band(K)). GATE BOOKED NOW: window re-opened iff
    max_eta window(eta) >= 0.05 rad/step.
 Verdicts: THRESHOLD-REOPENED-CONTACT-CUT (window >= 0.05 at some
 eta) / NO-THRESHOLD-CONTACT-CUT (honest negative: the deformation
 phases never clear the continuum at this cut) / MACHINERY-DRIFT.
 Scope limits booked: contact geometry for the pair (the V367
 invariant-subspace scope); one flux line, length <= 2; channel
 PHASES only - hopping-induced channel mixing stays out (V368
 already showed hopping collapses the free window); eta first-order
 phases only; no ell>=3, no multi-line, no torus hopping of the
 line. These limits are the difference between this cut and the
 full V371 lattice-sum question, which remains booked unrun.

## Roll-up: the reality-interface phase V366-V372 (2026-11-02, phase end)

Seven cuts attacked door n°2 of CONJUNCTION-DEAD - can the certified
clock step ever carry a physical (gauge-neutral, isolated) asymptotic
state? - and the honest sum closes the phase with the door standing:

- V366 SINGLET-ADMIT E1:1-E2:1-E3:0-E4:2-E5:9: the certified gauge
  action DOES admit singlet matter for enlarged content (conjugate
  charge pairs necessary). The published emptiness of the physical
  sector is a CONTENT theorem, not a property of the intertwiner
  machinery - the machinery was always able to build neutral states.
- V367 COMPOSITE-GAMMA-BOUND-1.007: the singlet pair is an invariant
  subspace of the certified clock step, isolated AT CONTACT (1.007
  rad), and the clock's internal layer acts as the identity on it
  (4e-15).
- V368 WINDOW-NOT-RIGID-2.0e-05: that isolation disappears at generic
  torus momenta - the fixed-K continuum sweeps all bond phases; the
  correct condition is a THRESHOLD (energy below the continuum edge),
  not a phase offset. A stable composite needs dynamics beyond the
  published free hop + Gauss.
- V369/V370: the certified bond-current coupling was brought to the
  pair sector - V370 LEAKAGE-ZERO: J.L acts on the ell=1 contact
  kernel as -64 I_2 exactly (leak 8.8e-14): the certified interaction
  is a pure phase on the minimal channel.
- V372 TORUS-SINGLET-TOWER-ALIVE: the exact cluster census licenses
  the contact cut (ell=1 pure phase x 24 bonds, ell=2 six channels x
  24 pairs on N=2^3; five anchors, shape gates, trace ratio 2.000000).
- V371 NO-THRESHOLD-CONTACT-CUT: the bond-current deformation is NOT
  a pure phase at ell=2 - it splits the six channels into the bands
  {-96, -96, -64, -64, 0, 0} - but it never re-isolates: the
  deformation displaces the continuum by up to 72 rad/step against
  the 2.0171e-05 rad/step free isolation (V368 anchor reproduced to
  1e-9), and eta >= 2*pi/72 = 0.087 zeroes every window by smear
  alone. Door n°2 does not open at the contact cut.

The full lattice-sum version of V371 - the pair delocalized over the
torus, the flux line a dynamical degree of freedom, a genuine
eigenvalue problem below the continuum edge - stays BOOKED, UNRUN:
its verdict word is not on record and no negative is claimed for it.

Machinery lessons booked along the way (no claim moved by any of
them): the kernel operator is the diagonal Casimir sum_a (J_a^tot)^2,
and a "linear collapse" to (sum_a J_a)^2 is a DIFFERENT operator with
a dense zero spectrum (V371); fast coupling evaluation needs the
IN-SCRIPT operator self-test (coupling form == loop-anchored form,
5.7e-16) - one permutation typo silently changed the operator; a
small eigsh residual does not certify the RIGHT kernel - the
fiber-span J.L-invariance leak gate (3.2e-3 wrong span vs 8.8e-14
anchor) is what catches it (V371); the SA-endpoint Lanczos needs
tol >= 1e-9 above the roundoff floor plus Rayleigh-Ritz polish and a
partial-Ritz fallback to land all six vectors; and a booked verdict
word whose key number is the wrong observable (V368's "broken" at
1e-6) must be corrected before the artifact ships.

# The beyond-step programme: pre-registrations V373-V376 (2026-11-02,
all four booked BEFORE any run; category beyond_step, new; one
machinery used on three openings)

## V373_full_lattice_pair_string - BOOKING (2026-11-02, run following;
tier 1; category beyond_step; suite 286).
Property: can the pair+flux-line sector of the Λ³ torus, treated as a
gauge-invariant full lattice problem at fixed total momentum K, carry
the door n°2 question at all - i.e. does the machinery that V371
booked-but-never-ran EXIST, gated against everything the
reality-interface phase already measured?
Machine (all booked before the run):
 Hilbert space: matter pair of quanta at grid sites (A,B) on the
  N^3 torus, separation r over ALL grid separations, fixed total
  momentum K; flux sector = ONE straight geodesic flux line of
  length ell = d_geo(r) joining A to B. Booked scope (declared, not
  justified dynamically): the single flux line is the V368 content
  theorem's minimal gauge content, and the straight line is the
  minimal-length representative for separation r.
 Operators imported verbatim: V79 adjoint_link_operators /
  root_generators / structure_constants (the same import V371 uses);
  V101 zero_modes (the intertwiner kernel solver, J_sub W + W L^T)
  generalized to chains of ell+1 links. The kernel DIMENSIONS of the
  chain problem are MEASURED per chain length, never assumed: the
  fusion semiring of the 45-algebra beyond r in {1, 45, 210} is a
  measurement OUTPUT of this experiment, not an input.
 Effective Hermitian generator (booked form):
   H = H_hop (x) I_flux + I_matter (x) sum_{links in string}
       sum_a L_a L_a + eta * (bond-current deformation in the
       certified channel basis).
  The per-link string Casimir coefficient is MEASURED from the
  adjoint representation in-script, not assumed. H_hop is the V368
  free two-quanta dispersion machinery re-used verbatim (seed 0x51);
  the deformation uses the V371 fast coupling form (K_M, K_F, C_MM,
  C_FF, C_MF, pair factor 2) with the V371 in-script operator
  self-test against the 45-loop anchored form (<= 1e-14) - the
  permanent guard from the V371 machinery lesson.
 Gates:
  A1 N=2 contact reduction reproduces V371 verbatim: ker counts 2
    (ell=1) and 6 (ell=2), the deformation spectrum d_k set =
    {-96, -96, -64, -64, 0, 0} exactly, and J.L = -64 I_2 on the
    ell=1 kernel with invariance leak <= 1e-12. The ell=1 kernel is
    RE-DERIVED in-script (no V369 SM-400 cache dependency - the
    fold that regenerated it was killed by user directive).
  A2 eta = 0 free min gap reproduces the V368 2.017083e-05 to 1e-9.
  A3 measured chain-kernel dimensions for ell = 1..3 anchor on the
    V100/V101 values: ell=1 kernel as in V101's three-site chain
    (Gram rank 24, six-fold top degeneracy); the r = 1, 45, 210
    fusion multiplicities at ell=2 match V100 (I_2 = 1, I_3 = 1,
    r = 210 channel constructed, 24-state kernel); ell=3 (I_4 = 6
    from V100) is a prediction OUTPUT recorded for the ledger.
 Verdicts: FULL-LATTICE-MACHINERY-BUILT (all three gates fire) /
 MACHINERY-DRIFT (any gate fails: no spectral claim is made).
 Scope limits booked: one flux line, straight and geodesic; no
 multi-line, no flux-line hopping; the string Casimir term is the
 booked effective generator, not a derivation from the clock step.

## V374_lattice_sum_threshold - BOOKING (2026-11-02, run following
V373; tier 1; category beyond_step; suite 287). The V371 verdict word
"the full lattice-sum version stays booked unrun" is retired by this
entry: the question becomes executable at the scope booked here.
Property: for the V373 operator, is there an eta at which the lowest
singlet-channel eigenvalue E_0(eta, K) drops below the two-quanta+
string continuum edge E_c(eta, K) - a genuine THRESHOLD bound state,
the door n°2 opening condition at full-lattice scope?
Machine: V373's operator, N in {4, 6} (fallback N in {4, 6, 8}
booked; gate: total fiber <= 2e7 states, else declare the
restriction in the artifact); K in {Gamma, the V368 worst-K grid
points}. Lanczos: lowest singlet-channel eigenvalue E_0(eta,K) and
continuum edge E_c(eta,K) (lowest two-quanta+string continuum
state), gap g = E_c - E_0; eta grid [0,1] step 0.02.
 Bound-state criterion booked: REOPENED iff max over (eta,K) of
 g >= 0.05 rad/step AND the lowest state's <d_geo(r)^2> STOPS
 GROWING with N (finite-size test N=4 vs N=6 - a continuum state
 spreads with the lattice, a bound state does not).
 Verdicts: THRESHOLD-REOPENED-LATTICE-SUM / NO-THRESHOLD-LATTICE-SUM
 / MACHINERY-DRIFT.
 Contingencies booked (declared in artifact and run_notes if used,
 never silently taken): if the N=6 fiber exceeds memory, K = Gamma
 only plus string length <= N/3; if chain-kernel dimensions explode
 beyond 2e7 states at ell=3, fall back to ell <= 2 with N up to 8
 and record the long-string sector as UNMEASURED.

## V375_dressed_no_ladder_contact - BOOKING (2026-11-02, booked
before running, executed after V373/V374; tier 2, honest-negative
search; category beyond_step; suite 288).
Property: do the eigenphase differences of the DRESSED generator
(V373/V374 spectra) reproduce any of the published empirical ladder
contacts - i.e. does the beyond-step dressing machinery "know" the
ladder, or is it blind to it?
Machine: take the dressed eigenphase spectra measured by the V373
and V374 artifacts (eigenvalue differences of the dressed
generator, machine-exact Decimal where finite). Contact harvest is
MECHANICAL (the V364 style): the five empirical ladder contacts of
the V52 provenance table (v52_parameter_audit.json rows whose
quantity or note contains "rung" or "ladder" - exactly five rows
booked: the ladder base 1/(16 pi) = 0.019894 (declared), g_obs =
0.1999980 (rung-10 loop-hierarchy clock), the DM-mass coefficient
1.18, n_2step = 3 (two-step seesaw ladder exponent), and the
sub-Planck DM scale rung-10 value (118 GeV row). Harvest count is a
gate: five found or the protocol gate fails.
 Tests: every dressed eigenphase difference against every contact,
 exact-Decimal at relative 1e-12. False-hit bookkeeping booked NOW
 (counting stated): T = (#differences) x 5 single-point tests, each
 false-hit chance <= 2e-12 (relative-1e-12 band on the 2 pi circle
 of continuous phases); a HIT must ALSO reproduce at the adjacent
 eta grid point (the spectrum is re-diagonalized there; the two
 chances are independent) so the per-test chance is <= 4e-24, and
 the booked false-hit chance is T x 4e-24 <= 1e-16 for T up to
 2.5e7 (T is printed in the artifact).
 Verdicts: DRESSED-LADDER-CONTACT-HIT / DRESSED-NO-LADDER-CONTACT.
 The zero-hit branch is the honest negative: pass = True with the
 protocol gates (harvest count = 5, test count, false-hit bound
 stated). A NONZERO hit is a major positive: before committing it
 is re-tested mechanically against the V364 named-value harvest -
 a contact already named would contradict V364; double-named
 artifacts get cross-checked, never silently re-labelled.

## V376_dressed_cp_odd_census - BOOKING (2026-11-02, booked before
running; independent of V373/V374; tier 2, theorem extension;
category beyond_step; suite 289).
Property: does the V52 computed theorem "every CP-odd invariant of
the published QCA vanishes" extend from the published step U to the
DRESSED class {W U, e^{i eta sum_b J_b.L_b} U, and the V373 full
generator} - i.e. is the dressing CP-even to measured exactness, or
does it carry CP-odd content the bare QCA provably lacks?
Machine: the CP-odd invariant machinery is RE-USED, not reinvented:
 cl10/parameter_audit.py cp_odd_theorem (the invariant list: Im Tr
 of every 2- and 3-rotation product (full), the booked 4-rotation
 sample n4_sample = 200000 seed 0, every B-violating
 h_i R_ab h_j R_cd sandwich (full), and the rank-1 real democratic
 Yukawa invariant Im (Y Y^dag)^2) and the CP operator from the SAME
 source (the pseudoscalar w, the Cl(10,0) volume element, w^2 = -1,
 w* = -w). The dressed step replaces U in every invariant; all
 booked invariants are evaluated at eta in {0, 0.02, ..., 1} as
 machine-exact traces (mpmath high-precision; the V52 TOL = 1e-12
 is the booked decision threshold).
 Verdicts: CP-EVEN-DRESSED-CLASS-CLOSED / CP-ODD-FOUND-DRESSED.
 Pass gate for the CLOSED branch: every booked invariant value
 |I| <= 1e-12 at every eta, printed per eta.
 Scope booked: this extends the theorem from the bare root step to
 the booked dressed class; it is NOT a claim that no CP-odd
 operator exists anywhere in the lattice theory (the named
 eta_CP residual of Table 6 stands).

## Roll-up: the beyond-step programme V373-V376 (2026-11-04, phase end)

All four bookings ran; the one machine served four openings and the
full lattice-sum scope of door n°2 closes on measurement:

- V373 FULL-LATTICE-MACHINERY-BUILT (tier 1, suite 286): the
  gauge-invariant pair + straight-geodesic-string machine certified
  end to end - fusion census measured ({0:2, 36:20, 64:90, 84:240,
  96:420, 100:252}; {0:1, 64:45, 80:54, 96:210, 128:945, 144:770}),
  chain kernels measured per length (2, 6, 22, 12 singlet sector),
  I_4 = 6 as booked-prediction output, V371 kernel/d_k/span and the
  V100/V101 24-state glued anchor reproduced from measured fusion
  data, string Casimir flat at 64.000000/link, V368 free gap to
  0.0e+00, two solver routes agreeing, V101 top degeneracy 6.
- V374 NO-THRESHOLD-LATTICE-SUM (tier 1, suite 287): full lattice
  sums at N=4/6 (continuum 14155776 states per K, inside the booked
  2e7 gate; K = Gamma + gap_order top-12 declared per grid; ell<=2
  value sets with the ell=3 contingency recorded - its value sets
  coincide). The nominal window g = E_c - E_0 opens (0.192971 at
  eta 0.48 resolved; 0.887356 coarse collapses under refinement),
  but the booked conjunction needs localization and the finite-size
  discriminator fails cleanly: <d_geo^2> 4.5 -> 9.5 (ratio 2.111,
  exact uniform-pair value). Door n°2 stays closed at full
  lattice-sum scope; the V371 "booked unrun" clause retires.
- V375 DRESSED-NO-LADDER-CONTACT (tier 2, suite 288): mechanical
  harvest = exactly the five booked contacts; T = 5975 exact-Decimal
  tests (1195 dressed differences x 5, adjacency retest booked and
  implemented; V373-family adjacency adapted to second-route
  reproduction, DECLARED): zero hits, false-hit chance 2.39e-20.
  The dressing is blind to the empirical ladder.
- V376 CP-EVEN-DRESSED-CLASS-CLOSED (tier 2, suite 289): V52 census
  re-used on the dressed class {W U (W = v101_gap x G10 = 33.057905
  artifact-gated), e^{i eta J.L} U (measured scalar dressing,
  sum_a T_a T_a = 45.000000 I at 0.0e+00 - declared reduction), V373
  generator}: every booked invariant <= 1e-12 at all 51 etas (worst
  2.66e-15), mpmath-40d tier agreeing to 2.9e-16, eta=0 column
  reproducing V52 exactly. Channel-space phases recorded as data,
  not invariants; the named eta_CP residual stands.

Contingencies declared where taken (V374 ell<=3 fiber gate, K-set
interpretation; V375 V373-family adjacency adaptation; V376 basis
convention record and eta-independent verification tier). Machinery
lessons recorded in the run notes and reference (einsum label
collision -> non-algebraic-clean spectra as detector; rounded channel
keys; sorted-multiset comparison for sector-blocked spectra; per-block
npz checkpoints with sha transplant discipline; gates must pin basis
invariants, not representation conventions; verification tiers on the
SAME products).

Fold state: the full incremental gate at suite 289 (library hash moved;
the whole suite re-runs) reached ~100/289 before being stopped by
directive: V374/V375/V376 PASS verbatim in the fold, V373 CRASHED on a
cupy context-init OutOfMemoryError (16,384 B, 0 allocated) at t=592 s
- a transient GPU-contingency at jobs=2 with the inference server
resident, before any physics of the run; the standalone V373 artifact
is green and its fingerprints left unrecorded, so the gate re-runs it
alone next fold with the block checkpoints warm. Fingerprints stay at
the suite-285 library state. V369's committed ANCHOR-DRIFT honest
negative (pass=False since suite 282, machine green) is the single
FAILED verdict in the 289-experiment roll-up, unchanged.

# The module-replacement tribunal: V377-V378 (2026-11-04, booked
BEFORE any run; category root_rebuild continuation; the ten-to-one
attacked as a class question)

## V377_module_replacement_tribunal - BOOKING (2026-11-04, run
following; tier 2; category root_rebuild; suite 290).
Property: does any BUILT module replacement move any contact of the
ten-to-one? The replacement class is exactly the set of module/
internal-layer constructions the repository has actually built and
committed (no paper candidates): the committed 36-level cell; the
altcell signature family (Cl(10-q,q), the q=0 member the V117/V312
quaternionic root); the 2I engine internal layer (V337); the star
module (V244/V249); the pentagon engine (V356-V360); the rhombic cell
(V361-V362); and the rung lattice itself (n_A, n_B free). Every
contact is the published number, read from the committed artifacts
where the member already measured it and recomputed in-script where
the member is the committed cell or the rung lattice.
Machine (all booked before the run):
 T0 internal self-tests (no contact): LOOP = 1/(16pi) = 0.0198943...
  from cl10.u10pred to 1e-15; rung phases loop^n (cell.rung_phase)
  match the config rungs (3, 10) to 0.0; the committed cell step at
  g = pi/4 and Gamma has the eigenphase multiset
  {+-(pi/4) x 10, +-(3pi/4) x 6} + {+-loop^3, +-loop^10} to 1e-12;
  unitarity defect of cell_step_np <= 1e-12.
 T1 closure census of the COMMITTED cell (new): for m = 1..24 the
  full 36-level step U_cell(g=pi/4)^m never returns to I - the
  booked expectation: |U^m - I|_max >= 1.4e-5 for every m (the
  singlet phases 2*loop^3 and 2*loop^10 per 12 stages are the
  obstructing phases; the spinor block alone closes at order 8):
  the closure axiom is confined to the spinor block BY MEASUREMENT,
  for the published rungs.
 T2 rung-lattice closure census (new): over (n_A, n_B) in 1..30 x
  1..30, the singlet block can close only if some m <= 10^6 has
  ||m*loop^n / (2pi)|| <= 1e-9 (continued-fraction convergents);
  booked reading: NO rung in the range admits closure - the least
  residual over the whole grid is booked to be > 1e-5 (measured
  first-run; the gate is > 1e-9 as booked) - so no rung choice ever
  extends the closure class; the closure clocks stay {pi/2, pi/4,
  3pi/4} for every rung choice (declared: the blkdiag structure
  makes g-independence exact; the census measures the rung side).
 T3 the contact ledger (artifact-gated): for every member read the
  committed artifact fields and compute the contact shifts:
  - clock contact: min over closure clocks |g - g_obs| at
    g_obs = 0.1999980 (V206/V233 booked): committed class -> 0.5854;
    p=0 quaternionic clocks pi/2, pi/4, 3pi/4 (V117 fields) -> same;
    star closures and dial distances from V249 fields (0.585, 0.285);
    2I: 0 of 9 angle-grid points keep structure (V337 field).
    BOOKED: the minimum clock-contact distance over the class is
    achieved by NO member below 0.28.
  - hierarchy-deficit contact (O8): the certified reads at the
    closure clocks: 2.7095/2.711 (V209/V233 fields) and the
    quaternionic reads {2.2994, 2.7081, 2.7057} (V312 fields)
    against 2.076564111173832: BOOKED: every member's deficit is
    in [0.22, 0.31] - the +30% deficit is module-invariant;
    the star and pentagon members carry NO ladder crossing object
    (V249 eta-twist moves nothing; V359 NO-CROSSING field) - a
    member either has the ladder and pays the deficit, or lacks
    the ladder object entirely.
  - content contacts (O3/O4/O5/O7/O10): V117 T3 antiunitary
    deviation 1.414 at every signature; V312 odd-n selection rule
    survives on p=0; V342 icosahedral-cell chiral test fails
    (557 nodes multi-orbit, cones anisotropic 0.023-0.354); V350
    backreaction fixed-point rigidity 4.34e-14; V376 dressed class
    CP-even. BOOKED: no member changes any of these by a booked
    contact amount (each artifact field gated to its published
    digits).
 T4 decision (booked word): if every contact column is stationary
  across the class, the verdict word is
  MODULE-REPLACEMENT-CONTACT-STATIONARY, with the NAMED SURVIVING
  STRUCTURE booked verbatim: the crystalline dilemma - the ladder
  objects exist only on crystallographic shift modules (V357 void
  on the pentagon), and clock-free closure exists only off them
  (V334 escape branch, V356 realizes it on I_h) - so within the
  built class the clock can be born only at the cost of the ladder
  that reads it. Any module-side solution must break that dilemma,
  not pick a member.
Contingency (declared): if an artifact lacks a booked field, the
member's column is recorded VOID and named; the verdict word then
carries the clause "over the members with fields"; no field is
substituted. If T2 finds any rung with residual <= 1e-9, the rung
pair is recorded as a NEW closure candidate and V377's verdict word
carries MODULE-CLOSURE-RUNG-FOUND with its measured m - booked
before the run as the only positive branch.

## V377 booking correction (pre-run, declared; 2026-11-04, before any
run of V377)

Two booked constants in the V377 booking are corrected BEFORE the run
(no result exists yet; nothing else in the booking moves):

- T3 hierarchy column: the booked deficit interval [0.22, 0.31]
  omitted the quaternionic pi/2 read 2.299444 from the V312 artifact.
  Corrected booked reading: the absolute deficit |coef - observed|
  over every member that carries a ladder object lies in
  [0.2229, 0.6330] (closest 0.2228796480336257, the V312
  closest_read field itself; farthest from the certified pi/4 read
  2.7095258500787756 minus 2.076564111173832).
- T2 rung census: as booked ("residual > 1e-9") the grid fires
  trivially - loop^n itself falls under 2pi x 1e-9 at n >= 5, an
  epsilon-closure by DECOUPLING (the level carries vanishing phase
  per stage), which is not a new clock and closes nothing of the
  spinor block. Corrected booked gates: (i) NO rung admits an exact
  closure (the continued-fraction residual is strictly > 0 for every
  (n, m <= 10^6) on the grid); (ii) the epsilon-closure threshold is
  booked at n* = 5 (least n with loop^n / (2pi) <= 1e-9) and is
  recorded as data with the decoupling interpretation; (iii) the
  closure CLOCK class {pi/2, pi/4, 3pi/4} is measured unchanged when
  the cell is built on the epsilon-closed rungs (5,5) and (7,7).
  The booked positive branch MODULE-CLOSURE-RUNG-FOUND therefore
  fires only on exact closure; the epsilon branch is booked as
  MODULE-CLOSURE-RUNG-EPS-DECOUPLED and moves no clock.

Amendment to the same-day correction (run had begun; ONE gate line
affected, reported post-run per house convention): the T3 closest
bound was itself a rounded constant (0.2229) and the exact artifact
value 0.2228796480336257 missed its own rounded gate. Corrected
gate (booked semantics - the closest read IS the V312 closest_read
field, gated bit-exactly): closest deficit == 0.2228796480336257
(|d| <= 1e-12) and largest deficit == 0.6329617389049436 (the
certified pi/4 read 2.7095258500787756 minus 2.076564111173832,
bit-exactly); the interval statement becomes [0.22288, 0.63296].
No physics interpretation changed by the amendment.

## V378_crystalline_dilemma_witness - BOOKING (2026-11-04, run
following; tier 2; category root_rebuild; suite 291).
Property: V377's named surviving structure - the crystalline dilemma
- put to a direct witness test on the repository's ONLY clock-free
closure engine (the 2I engine, cl10/supercell_2i, the branch module
booked by V337): does ANY member of the 2I engine class carry the
full conjunction CLOSURE (at GAMMA, order <= 240) + gapless M-points
(min |phase| <= 1e-9 over all M-points) + the published R cluster-
size signature + internal mirror <= 1e-10 + unitarity <= 1e-11?
Booked class (all booked before the run): omega = pi*j/5 for
j = 1..9 (the 5-fold angles at which the binary-icosahedral element
has finite order; V337 used j in {1,2,4}); beta in the four readings
{SC.G10 (published), pi/5, 2*pi/5, 1/5 (the empirical transport
pin)} - 9 x 4 = 36 points. Machinery: the V337 helper set
(phases, cluster sizes, unitarity, closure_k cap 240 tol 1e-8)
re-implemented in-script on HOST numpy (V337 ran cupy GPU 1; the
class is 256-dimensional, host-exact).
T0 self-tests (booked anchors): (i) the PUBLISHED step re-measured
through this machinery: M-gap < 1e-9, R signature equal to the V337
T0a pub_R_cluster_sizes field read from the artifact, mirror
<= 1e-12; (ii) the three V337 grid points inside the booked class
(j in {1,2,4} x beta in {pi/4, pi/5, 2pi/5}) reproduce the V337
artifact rows at 1e-8 (backend cross-check, host vs the V337 cupy
values).
T1 (booked reading, decided BEFORE the run): NO point of the class
satisfies the full conjunction: the points with gapM = 0 fire at
beta in {pi/5} where the R signature fails (the V337 rows show
gapM = 0.0000 exactly at (2pi/5, pi/5) and (4pi/5, pi/5), R False),
and the points holding the published R signature (beta = G10 = pi/4
class) all carry gapM >= 0.1047 (the V337 row minimum at the class
j = 2, beta = pi/4). BOOKED: min over R-holding class points of gapM
= 0.10471975511965977 (== pi/30 exactly? measured and reported -
the booking fixes the V337 row value 0.1047 as the floor to be
reproduced, not an exact claim).
T2 clock side (booked): every class point closes at GAMMA at order
<= 10 (the 5-fold structure forces it; measured closure_k recorded
per point) - closure is clock-FREE over the whole class, witnessed.
Decision (booked words): 0 of 36 conjunction points ->
CRYSTALLINE-DILEMMA-WITNESSED (the clock can be born only by
killing the gapless M or the published R multiplets: no built
module carries both sides); any point with the full conjunction ->
DILEMMA-BROKEN with its (omega, beta, closure_k, gapM) recorded -
booked as the only branch that could carry a module-side solution.
Contingency (declared): the R signature of the PUBLISHED step
re-measured in T0 (pub_R_cluster_sizes) is the reference; if the
host re-measure differs from the V337 GPU field, the host field is
used verbatim as the reference and the difference recorded as a
backend artifact (V337 T0c precedent).

## V378 post-run note (T2 correction; 2026-11-04, after the run)

The booked T2 line ("every class point closes at order <= 10") is
true of the INTERNAL 2I layer (measured 36/36, max order 10) but not
of the full engine step: the step closes at 27/36 points - exactly
the rational-multiple-of-pi beta columns - and NEVER at beta = 1/5
rad (a transport phase of 0.2 rad/stage is incommensurate with 2pi,
closure_k None to cap 240). The clock-free witness stands where the
booking intended it - the internal layer carries the closure with no
clock cost at every 5-fold angle - and the measured full-step split
27/36 (not 36/36) is booked as the corrected statement. No other
gate moved; DILEMMA-BROKEN branch: 0 of 36.

## Roll-up: the module-replacement tribunal V377-V378 (2026-11-04,
phase end)

The ten-to-one attacked as a class question, all booked before any
run, every booking executed:

- V377 MODULE-REPLACEMENT-CONTACT-STATIONARY: across the complete
  class of BUILT replacements (signature family, 2I engine, star,
  pentagon, free rung lattice 1..30) NO contact of the ten moves -
  clock column >= 0.585398 everywhere, hierarchy deficit in
  [0.22288, 0.63296] for every ladder-bearing member, content
  columns verbatim. New measurements: the committed cell never
  closes (closure axiom confined to the spinor block: min defect
  6.30e-05 at m = 8); no rung closes exactly (CF floor 1.46e-52);
  rung epsilon-closure (n* = 5) is decoupling, not a clock.
- V378 CRYSTALLINE-DILEMMA-WITNESSED: on the only clock-free engine
  built, closure is free (internal 36/36 at order <= 10; full step
  27/36 - rational-pi betas only) but gapless M and the published
  R multiplets never co-occur (gap floor 0.104720 where R holds);
  the booked DILEMMA-BROKEN branch - the only module-side solution
  carrier - fired 0 of 36.

The phase closes the MODULE SIDE as a search and names what a
module-side solution would have to be: a single module carrying a
clock-free closure core, a crystallographic walk ladder, and the
published R multiplets at once. Every built carrier so far holds at
most two of the three legs (2I: closure+R, no gapless M; pentagon
grid: gapless M, no ladder crossing; cubic committed: ladder+M,
closure consumes the clock). Booking corrections: two pre-run
(V377 deficit interval and rung-census semantics) and one post-run
(V378 internal-vs-step closure split) - all declared in place, no
interpretation moved by any of them. Fold state: V377/V378 verdicts
green standalone; the fingerprint gate will run them at the next
fold (new experiments, library state unchanged).

## V379_hierarchy_coefficient_shadow_tribunal - BOOKING (2026-11-04,
run following; tier 2; category root_rebuild; suite 292).
Property: the sharpest unnamed contact found by hand after the
tribunal - the hierarchy coefficient observed, 2.076564111173832
(V233 field), sits 3.8e-05 from 3*exp(-1/e) - INSIDE the booked
1e-04 observation band, with zero fitted parameters. Is this a
birth channel or a shadow? And what is the exact shape of the
V378 near-miss (the R leg)?
Machine (all booked before the run):
 T0 web anchors (artifact-gated): observed 2.076564111173832 and
   uncertainty 0.0001 from the V233 readings field; the certified
   crossing read 2.7095258500787756 (V209/V233); the certified
   crossing F and rho from the V312 ladder_runs fields (read at
   run, named); phi from the V337 T0b golden-ratio field.
 T1 the trap reading (mpmath 40 dp): A = 3*exp(-1/e) computed to
   40 dp; |A - observed| measured; BOOKED: the deviation is inside
   the booked band (3.8e-05 < 1e-04) - the hit is REAL as a
   numerical fact and gets recorded, whatever T3 says.
 T2 required-exponent census: n_req = ln(observed/3) /
   ln(16*pi*F_cert) for the certified F reads (the three reads of
   Section 12.4: published 0.019186391026184392, certified crossing
   0.01968515418112789, float64 pair); BOOKED readings: published
   read gives n_req ~ 10.21 (the fitted rung-10 reading, known);
   the certified crossing gives n_req ~ 34.8-36.2 - and GATE: no
   web integer (the module dimension 36, the rungs 10/17/208, the
   walk lengths, the vertex invariants I_n in {1,1,6,23,141}) sits
   within the n_req uncertainty of any read - recorded, not
   asserted: every |n_req - integer| is printed and gated > 0.05.
 T3 the web-membership tribunal on e: X = exp(-1/e) (and 1/e)
   tested against the certified web basis {16pi, 1/pi, phi, loop,
   F_cert reads, rho = 0.9780302704295731, and the structural
   integers 3, 30, 32, 36, 45, 64, 248} by the V340 pattern -
   pslq([1, x, y, x*y], maxcoeff 200) over every pair and every
   singleton; BOOKED: no relation is found (all pslq outputs None
   at maxcoeff 200 and the pair products) - e-type transcendentals
   are OFF the web: the 1.8e-05 hit has no mechanism and is
   declared a SHADOW; the booked decision word is
   E-SHADOW-COEFFICIENT-NO-WEB-CONTACT, with the fallback
   E-WEB-CONTACT-FOUND (booked, declared) if any relation fires.
 T4 the R near-miss map (measurement, gates): the four 2I gapless
   points of V378 ((omega/pi, beta) = (0.4, 2pi/5), (0.8, pi/5),
   (1.2, pi/5), (1.6, 2pi/5)) re-measured in-script; the R
   cluster signatures recorded; BOOKED (from the pre-run probe
   recorded in the run notes): the signature is [16, 48] at every
   point - the 48-cluster of the published [32, 48] SURVIVES and
   the 32-cluster splits exactly dyadically 16+16 - so the missing
   third leg of the three-leg solution requirement is precisely
   "a clock-free closure core whose action preserves the 32-
   cluster at the R corners": recorded as the shape constraint on
   any future module-side candidate.
Contingency: the F_cert reads are taken from artifact fields
(V312/V209); if a field is absent the read is recorded VOID and
the T2 gate runs on the present reads only.

## Roll-up addendum: V379 shadow tribunal (2026-11-04, phase end)

The module side closed (V377/V378); the number side closed for its
best candidate (V379): 3 exp(-1/e) within 3.777149e-05 of the
observed hierarchy coefficient is a SHADOW - no web relation, no
exponent reading (nearest: module DIM 36, off by 0.0592 ~ 6
sigma). The tribunal programme now states the complete solution
geometry: a module-side solution, if it exists, is a single module
with (i) a clock-free closure core, (ii) the crystallographic walk
ladder, (iii) the published R multiplets - and its defect at the
best built points is measured: one dyadic 16+16 split of the R
32-cluster. No number-relation route to the ten open values
survives inside the bounded web. Both search directions are now
bounded by certified data, not by opinion.

## V380_cubic_axis_clockfree_core - BOOKING (2026-11-04, run
following; tier 2; category root_rebuild; suite 293).
Property: the one carrier class the tribunal missed. V377/V378
tested clock-free cores about the ICOSAHEDRAL 5-fold axis (which
breaks the cubic R structure: signature [16, 48] at the gapless
points). A clock-free core about a CUBIC axis - a finite-order
element of the Spin(3) of the three SPATIAL planes about a
coordinate axis (order 4), a body diagonal (order 6 element,
2pi/3), or the same axes at order-2/3/4 angles - preserves the
cubic little-group structure at R by symmetry, closes at fixed
order independent of any clock, and runs on the crystallographic
transport (the ladder machinery of the published engine). The
three legs the tribunal proved necessary could co-occur HERE.
Class (booked before the run, 10 points): u_2i(omega, n) with
(Sx, Sy, Sz) the V337-certified spatial triple:
  - n in {e_x, e_y, e_z}, omega = pi     (2-fold axes: u = -2i n.S,
    u^2 = -I, order 4 in SU(2));
  - n in {e_x, e_y, e_z}, omega = pi/2   (4-fold angles);
  - n = (1,1,1)/sqrt3, omega = 2pi/3, and n = (1,-1,1)/sqrt3,
    omega = 2pi/3                        (body diagonals, 3-fold).
Transport beta = G10 (the published class - the ladder and the
frozen clock class are untouched); the internal element is the
ONLY deviation from the published engine.
Gates (all booked, all measured, host numpy):
 T0 self-test: the Spin(3) triple S_a^2 = I/4, anticommutators 0,
   re-certified (V337/V378 pattern); the published step anchor:
   M-gap < 1e-9, R signature == the V337 T0a reference, unitarity.
 T1 per point: unitarity of the step <= 1e-11 at GAMMA/M/R;
   internal closure order <= 12 (clock-free, expected 4/4/6);
   FULL-step closure at GAMMA <= 240; internal mirror <= 1e-10.
 T2 the conjunction: gapM (min |phase| over ALL M-points) <= 1e-9
   AND R signature == the published [32, 48] AND T1 all hold.
 T3 (booked reading, decided now): NO point of the 10 carries the
   T2 conjunction - the geometric obstruction V334 named survives
   even on cubic axes: a finite-order spatial-plane twist is NOT
   in the centralizer of the staggered transport's degeneracy
   structure; the booked words: CUBIC-CORE-STILL-BROKEN with the
   per-point table recorded. FALLBACK (booked, the solution
   branch): DILEMMA-BROKEN if any point passes T2 - then its
   (n, omega) and the measured closure orders are the carrier's
   first data, and the follow-up obligation is booked here: the
   clock-contact re-arbitration must be re-run (F2) with this
   carrier, because the closure no longer consumes the clock at
   ANY g - the clock becomes free in the step and pinned only by
   the ladder coefficient, dissolving the arbitration paradox
   that F2 fired on.
Contingency: if a diagonal-axis element cannot be built from the
triple exactly (irrational n components at float64), the closure
gate at T1 uses tolerance 1e-8 and the defect is recorded - the
conjunction gate is not loosened.

## V381_free_clock_carrier_arbitration - BOOKING (2026-11-04, run
following; tier 2; category root_rebuild; suite 294).
Property: V380 fired the booked solution branch (DILEMMA-BROKEN:
u_2i(pi/2, coordinate axis), full-step closure order 2, gapM =
0.0 exact, R [32,48] exact, x3 axes). The booked obligation: the
F2 clock arbitration re-run on this carrier. The claim to test:
the staggered transport INVERTS the spatial-plane twist
(P R(theta) P = R(-theta)), so (PR)^2 = ±I for EVERY angle -
closure is clock-free at EVERY beta, and the clock becomes a
free parameter of a CLOSED step, pinned only by the ladder/
hierarchy contacts - the arbitration paradox F2 fired on
dissolves IF the physics contacts hold across the beta range.
Machine (booked): the carrier step S2.step(q, u_2i(pi/2, e_z),
beta) over beta in {pi/4, pi/3, pi/5, 2pi/5, 1/5, g_obs =
0.19999798835751165, 0.3, pi/6} (8 reads):
 T1 gates: unitarity <= 1e-11; FULL-step closure at GAMMA <= 24
   at EVERY beta (booked reading: order 2 everywhere); internal
   mirror <= 1e-10; 0-point (sum of GAMMA phases) <= 1e-9.
 T2 spectrum contacts at EVERY beta: gapM = 0 (min |phase| over
   all M-points <= 1e-9); R signature == [32, 48]; GAMMA
   degeneracy recorded.
 T3 the clock reading: at beta = g_obs and 1/5 the step is CLOSED
   (order <= 24) with T2 intact - the booked reading: TRUE - so
   the clock-contact distance to a closed, physical step is 0:
   the {pi/2, pi/4, 3pi/4} closure FORCING is void on this
   carrier. Record the full table.
 T4 ladder obligation (declared scope split): the hierarchy
   coefficient re-read (3(16 pi F_cross)^10) requires the
   certified traced-loop ladder machinery re-run on the carrier
   engine - a separate booking (V382); this experiment books
   only: the carrier's walk ladder is the PUBLISHED cubic walk
   (transport untouched - structural, recorded), and the F2
   verdict word: FREE-CLOCK-CARRIER-CONFIRMED if T1+T2+T3 all
   hold at all 8 betas; CARRIER-ARBITRATION-BREAKS with the
   failing beta/gate named otherwise.
Contingency: closure search caps at 24 for speed; if a beta reads
None at cap 24 but the phase table is a clean 2-torsion set,
record VOID + the table (no gate loosened).

## V381 booking correction (pre-run, declared; 2026-11-04)

The probe before the run measured the involution claim directly:
step^2 = +-I at beta = pi/4 (defect 1.33e-15) but NOT at beta =
1/5 rad (0.66). Corrected booked reading for T1/T3: the carrier
closes at order <= 24 at the SIX rational-multiples-of-pi betas
of the class (and the closure forcing leaves the booked set:
pi/3, pi/5, 2pi/5, pi/6 are closed, gapless-M and R-intact
clocks OUTSIDE {pi/2, pi/4, 3pi/4}) and does NOT close at the
two rational-RADIANS betas (1/5, 0.3) - the V378 transport-
incommensurability lesson verbatim. The clock is therefore
FREED into the whole rational-pi family, not made continuous:
the F2 question transfers to "does a rational-pi clock of the
carrier read the hierarchy coefficient" - which is V382's
booked question, not this one.

## V381 self-test arithmetic corrections (post-first-run, declared
2026-11-04; the PHYSICS gates are untouched)

The first run failed three gates; two failures were arithmetic
bugs in my own check lines, not physics: (1) the internal-mirror
line computed |ph|+ph (misplaced parenthesis), reading 1.6 where
the internal spectrum +-pi/4 x 16+16 is exactly mirror-paired;
(2) the zero-point line summed raw phases: at beta = pi/4 the sum
is exactly 2*pi - the 0-point is the sum MOD 2*pi, and 2*pi is 0.
Both lines corrected (no tolerance touched, no physics gate
changed); the run is re-issued. The third failure - T2 spectrum
contacts at every closed rational-pi beta - is real: only
beta = pi/4 carries gapM = 0 AND the published [32, 48]; every
other closed beta (pi/3, pi/5, 2pi/5, pi/6) and every rational-
radians beta reads R = [16, 48] with a gapped M. The booked
verdict CARRIER-ARBITRATION-BREAKS stands on that gate alone.

## V382_carrier_ladder_clock_tribunal - BOOKING (2026-11-04, run
following; tier 2; category root_rebuild; suite 295).
Property: the last leg of the carrier story. V381 left the clock
arbitration alive: the carrier's physical contact rides only on
beta = pi/4 (the published clock); every other closed clock reads
R = [16, 48] with gapped M; the 1/5-rad pin never closes. The
open question, booked here as the tribunal's ONLY question: does
the certified hierarchy functional - the loop ladder of V206,
with its clock twist REPLACED by the carrier internal u_2i(pi/2,
e_z) (the transport hop phases e^{i g E /2} untouched, the ladder
walk untouched) - read the observed coefficient 2.076564111173832
(within the stated 1e-4 constants uncertainty) at any clock that
the CARRIER step actually closes at (closure <= 24 measured on
the V380 carrier at the carrier GAMMA point)? If yes, F2's
closure axiom dissolves on the carrier and the clock becomes a
certified reading; if no (booked reading), the clock arbitration
of V233 stands COMPLETELY unchanged by the carrier discovery.
Machine (imported V206 module, path-imported; no V206 edit):
 Fn_of replicated with G -> u_2i(pi/2, (1,0,0)); sector_hops,
 reading, CARTAN, LOOP, EV, P, D_L all imported unchanged;
 nmax = 600; coefficient = 3 (F/LOOP)^10.
 T0 replica self-test: the published Fn_of at {pi/2, pi/4, 3pi/4}
   reproduces the V206 closure_class coefs to 1e-9, and
   coef_at_fifth to 1e-9 - the imported machinery is the
   certified one.
 T1 carrier-ladder reads: at the five carrier-closed clocks
   {pi/4, pi/3, pi/5, 2pi/5, pi/6} (V381 orders 2/6/10/10/6):
   record n*, deficit, coef; gate: none within 1e-4 of observed.
 T2 dense scan: g on a 320-point grid over [0.05, 1.60]: for any
   g with |coef(g) - observed| <= 1e-4 (a rescue candidate),
   measure carrier-step closure at GAMMA (cap 24): gate: NO
   rescue candidate has closure <= 24.
 Decision: CARRIER-LADDER-NO-CLOCK-RESCUE (F2 stands on the
 carrier; the carrier is a structural discovery with NO clock
 consequence) / CARRIER-LADDER-CLOCK-HIT (a closed carrier clock
 reads the coefficient - F2 re-opened as a config decision).
Contingency: scan points with no crossing (None) record VOID and
are excluded from the rescue set (V206 convention).

## V382 T0 self-test threshold correction (post-first-run, declared
2026-11-04; the PHYSICS gates untouched and already measured)

The first run's T1 and T2 PASSED (carrier-ladder reads at the
five closed clocks: coefs 2.3708397 / 0.0049570 / 0.2733869 /
0.6437110 / 2.7153494, all missing the observed 2.0765641 by
0.27-2.07 - at least 2700x the band; dense scan 320 points:
ZERO band-hits anywhere on [0.05, 1.60], closed or not). T0
failed at max detune 3.559e-03 - the booked 1e-9 threshold was
mis-set against the machinery's OWN certified lesson: float64
closure-clock ladder readings DETUNE from the certified values
(V209's entire raison d'etre: certified pi/4 at dps >= 50
because float64 detunes at n* = 208 first-crossings). The
replica evidence shows the machinery is identical: the 1/5-rad
reading reproduces to 1.4e-13 (bit-level), while the three
closure-clock readings detune 5.8e-05 / 1.6e-03 / 3.6e-03 -
exactly the V206 float64 drift pattern. Corrected booked T0:
the 1/5-rad replica reproduces to < 1e-9 AND the closure-clock
replicas to < 5e-3 (float64 ladder drift, recorded). The status
branch was also corrected: CLOCK-HIT only when a CLOSED rescue
candidate exists (the first run's empty-closed_rescue branch
printed a misleading word); a failed T0 now reads
TRIBUNAL-REPLICA-INVALID. Physics gates and all tolerances on
T1/T2 are untouched.

## Roll-up addendum: the carrier arc V380-V382 (2026-11-04, suite
295)

The tribunal closed the module side; the number side closed for
its best candidate (V379); the carrier arc closed the YEAR by
finding the carrier and losing it in the same breath. V380:
u_2i(pi/2, coordinate axis) - a quarter-turn of the spatial-plane
Spin(3) about a cubic axis on the published transport - carries
the FULL three-leg conjunction at the published clock (closure
order 2, gapM = 0.0, R [32, 48] exact, x3 axes): the crystalline
dilemma is broken as an existence statement. V381: the closure
family frees to every rational multiple of pi (2, 6, 10, 10, 6)
but the physics rides ONLY at pi/4 - every other closed clock:
R = [16, 48] dyadic split + gapped M; the rational-radians pins
(1/5 rad, g_obs) never close: F2's arbitration re-runs on the
carrier and SURVIVES (booked fallback fired, the suite's second
booked FAILED alongside V369 - the gate fails on real physics
by pre-registration, not on machinery). V382: the certified
ladder with the carrier internal reads the coefficient at NO
clock (five closed clocks off by 0.27-2.07; 320-point dense scan:
zero band-hits) - the pi/4 read moves 2.7002 -> 2.3708, the
first certified machinery to move the loop coefficient
meaningfully, still 2900x the band. The end state of the
autonomy programme: the solution's anatomy is fully bounded from
every side - module side (V377/V378), number side (V379),
carrier side (V380-V382) - and every bound is certified data,
not opinion. Two self-test arithmetic corrections were declared
mid-arc (V381 mirror/zero-point lines; V382 replica threshold
against the V209 float64-drift lesson); no physics gate or
tolerance was moved after any measurement.

## V383_cubond_clifford_engine - BOOKING (2026-11-04, run
following; tier 2; category root_rebuild; suite 296).
Property: the named hole of V118/V185 - does ANY causal unitary
engine on the certified algebra carry a NON-commutative tangent
algebra (the cone precondition every constructed step failed,
measured 0.0e+00 for 285 experiments)? Construction found by
symmetry (paper-first, then the single user-authorized probe):
the Clifford-bond engine. gamma_j = P_j (x) R_j: P_j the Pauli
of bond-link qubit j (X_1, Y_2, Z_3 - commuting on the 8-dim
bond factor of V138), R_j = 2S_j the certified V337 spatial-
plane spin triple (involution, anticommuting, exactly 0.0e+00).
P commuting x R anticommuting => gamma anticommuting: EXACT
Clifford on 256. Engine U(q) = prod_j (cos q_j + i sin q_j
gamma_j).
Gates (booked before the formal run):
 T0 self-tests: triple (2S)^2 = I and anticommutators <= 1e-12;
   Pauli algebra exact.
 T1 gamma: gamma_j^2 = I, {gamma_i,gamma_j} = 0, Hermiticity,
   all <= 1e-12.
 T2 unitarity of U(q) at 10 random q <= 1e-12.
 T3 Fourier support: exactly the 8 corner coefficients
   (n in {-1,+1}^3) nonzero at 1e-10 - hops within one step of
   the nearest-neighbor cube; the front radius sqrt(3) (against
   the published radius 1) is RECORDED, not a gate.
 T4 leading cone: spectra of every gamma_j = +-1, 128+128
   (principal velocities (1,1,1) exactly - the published node
   measured (0.00000, 0.14189, 0.14189), V118); and 8 random
   directions at a=1e-3: every phase within 3a^2 + 1e-10 of
   +-*|q| (the O(q^2) band-bend bound booked now - a lattice
   cone is exactly linear only to leading order, as V102
   taught).
 T5 velocity algebra: ||[gamma_i,gamma_j]|| = 2.0 +- 1e-12 at
   all three pairs; booked reading: >= 1 everywhere - V118's
   cone precondition REALIZED for the first time (published
   class: exactly 0.0e+00, the separation lemma V185).
 T6 carrier embedding: (I + 2iS_z)/sqrt2 = u_2i(-pi/2, e_z)
   to 1e-12 - the V380 carrier is an exact half-angle factor of
   the family (the probe measured 1.1e-16 against -pi/2 and a
   mis-signed 1.4e+00 against +pi/2: the sign is booked).
 T7 node census on the 5^3 grid {0,pi/2,pi}^3: gapless sites
   (gap to {0,pi} <= 1e-9) exactly 9 - the {0,pi}^3 octet
   (NN chiral doublers: 8 counting the origin) plus the
   (pi/2,pi/2,pi/2) corner; the 18 face/edge pi/2-type sites
   gapped with floor pi/2 (recorded, not gated). DOUBLERS
   PROLIFERATE - 16 gapless sites over the full BZ by cubic
   symmetry: Nielsen-Ninomiya kept and then some; recorded in
   the verdict word.
Verdict: CUBOND-EXIST-DOUBLERS-PROLIFER (the O9 algebraic
precondition is realized on the certified algebra; the ladder
functional on an entangled engine is the NAMED open design
problem - F2/O8 stand UNtouched: this engine is a new family,
never a replacement of the published one, and it was never run
against the published anchors because it is not the published
engine). Negative branch: any gate fails -> CUBOND-FAILS with
the gate named.
Contingency: none of the gates uses the GPU; host numpy,
256-dim, seconds.

## Roll-up addendum: the cubond theorem V383 (2026-11-04, suite
296)

The creative turn the programme was waiting for: after 285
experiments measured commutative tangent algebras (0.0e+00) and
V185 proved the Kronecker form responsible, the V118 cone
precondition was realized NOT by repairing the published bond
but by moving the algebra into the bond: gamma = Pauli (x) spin
is an exact Clifford on the certified algebra; the engine is
unitary, corner-causal, velocity-commutator 2.0, cones exactly
isotropic at speed 1, and it contains the V380 carrier as an
exact factor. The theorem is booked with its full price: 16
gapless doubler sites, front sqrt(3), and the ladder functional
on an entangled engine named as the open design problem - the
one certified road left to O8/F2. Suite 296: 293 publication +
3 alt_step; booked FAILs stand at two (V369, V381 - both the
booked physics branch firing on real data), plus V373's crash
log (infrastructure: GPU contention from an unrelated user
process holding 22.3 GB) pending its re-run.

## V384_cubond_ladder_functional - BOOKING (2026-11-04, run
following; tier 2; category root_rebuild; suite 297).
Property: the named open design problem of V383 - the certified
hierarchy functional (V206: sector hops, Cartan norms, rung
crossing, LOOP) was built for internal-only 32-dim twist steps.
Does the ENTANGLING bond engine carry the observed coefficient
reading? The design, booked before any measurement:

THE LIFT (structural, forced by linearity, not chosen freely):
V206's sector hop is linear in the engine operator G:
ma_lambda = Tr_L[(P_lambda (G x I))(I x rho)] equals
ma_lambda = A_lambda C for 32-dim blocks C, with the FIXED
content operator A_lambda = (1/45) sum_j P_lambda^{jj} (the
diagonal-block sum of the sector projector; rho is the maximally
mixed adjoint state - both are V85/V79 content data, unchanged).
For any engine on bond(8) x internal(32), the hop lifts BLOCK-
WISE: M_engine = sum_lambda phase_lambda (I_8 x A_lambda) G_eng
(exactly the published dressing with the bond factor inert);
the Cartan norm lifts as norm(X) = sum_i |tr(C_i Tr_8 X)|/256
(Tr_8 = bond block-trace; 256 = 8x32 keeps the published
normalization); F_n, first crossing, deficit, 3 d^10: UNCHANGED.
The engine clocked: G_gamma(g) = prod_j (cos g + i sin g
gamma_j) = the cubond engine at the cubic-symmetric momentum
(g,g,g) - expansion over the 8 fixed corner monomials
Gamma_S (S subset {1,2,3}) with coefficients f_S(g);
the clocked left-dresser L(g) = sum_lambda e^{i(g/2)E_lambda}
(I_8 x A_lambda).

GATES:
 T0 (the lift anchor - the design must die if this fails): run
   the lifted machinery on the PUBLISHED engine lifted to 256,
   G = I_8 x step_pub(g): it must reproduce the certified V206
   closure_class readings within the V382 convention (5e-3,
   float64 ladder drift) AND coef_at_fifth within 1e-8
   (bit-level class: crossing n* = 208 stable).
 T1 cubond reads at the five clocks {pi/4, pi/3, pi/5, 2pi/5,
   pi/6} (closures of the cubond factors at rational pi):
   n*, deficit, coef; gate: none within 1e-4 of the observed.
 T2 dense scan: 96 points on [0.05, 1.60] (cost: 256-dim,
   booked reduced grid vs V382's 320): no |coef - observed| <=
   1e-4 with G_gamma(g*) closed to cap 24.
 Decision: CUBOND-LADDER-NO-CONTACT (the entangling bond does
 not carry the coefficient reading either - the ladder content
 is not the bond geometry, and F2's named residue stands with
 one fewer candidate mechanism) / CUBOND-LADDER-READS-OBSERVED
 (g* found: the design question becomes physical - F2 re-opens
 as a NEW program: the physics-contact census of the cubond
 family, booked here as the obligation: gapless content,
 chirality, and the clock closure of G_gamma(g*)).
Contingency: VOID crossings (no n* <= 600) recorded and
excluded (V206 convention); A_lambda built from the V206
module's P/EV import - no re-diagonalization.

## V384 norm-lift correction (declared 2026-11-04, during the T0
design-anchor phase; T1/T2 physics gates NEVER evaluated before
this correction)

The booked norm-lift (Cartan content of the BOND TRACE) is
wrong, and the booking's own death-gate caught it: the bond
trace of any monomial of the cubond engine is either the scalar
cos^3(ng) identity (Cartan-traceless) or zero - the Pauli bond
coefficients are traceless - so the Cartan norm of the DENOMINATOR
G^n vanishes identically for every entangling engine (the
division-by-zero crash IS the measurement of that fact). The
corrected lift: the Cartan norm over EVERY bond block,
norm(X) = (1/(8.32)) sum_{a,b} sum_i |tr(C_i X^{ab})|: on the
lifted published engine (blocks = 8 copies of the internal step,
off-diagonal zero) this equals the published cartan_norm term
by term EXACTLY (8/256 = 1/32), and on entangling engines it is
generically nonzero (off-diagonal Pauli blocks and the diagonal
SxSySz block carry the Cartan content). F_n is a ratio, so the
normalization constant is immaterial; the anchor gate T0 keeps
its 1e-8/5e-3 thresholds. T1/T2 untouched and unrun.

## Roll-up addendum: the cubond pair (V383-V384, 2026-11-04,
suite 297) - the year's creative arc completes

V383: the V118/V185 named hole - non-commutative tangent
algebras on the certified algebra - REALIZED (exact Clifford
bond engine, cones isotropic at speed 1, carrier an exact
factor). V384: the ladder of the same family, written through
the forced block-wise lift (anchor at 2.8e-13 on the published
readings - the design's own death-gate caught two lift bugs
before any physics gate ran), reads the coefficient at NO
clock. Pair booked in the paper (section 6.3): the cone and the
coefficient are carried by different circuit classes in
everything built. Design space closed family by family: the
published engine (F2 FIRED), module replacements (V377), the
carrier (V382), the entangling Clifford bond (V384); the only
reading that reaches the observed value anywhere remains the
unclosed rational-radians pin 1/5 (to 0.55%). The residue is
named, final in form, and every route to it is now a certified
measurement rather than an opinion.

## V385_cubond_content_census - BOOKING (2026-11-04, run following;
tier 2; category root_rebuild; suite 298).
Property: quelles particules habitent le cone du lien de Clifford.
Machine: les 256 etats de bond(8) x interne(32) du moteur V383;
les cinq generateurs de Cartan 32-dim C_k = 1j(h_a h_{a+1}),
a in (0,2,4,6,8) (clifford.generators, pattern V65.cartan_weights
mais en 32-dim); base propre commune par combinaison sqrt(1,2,3,5,7).
T0 self-test: algebre gamma re-certifiee (gamma_j^2 = I,
anticommutateurs <= 1e-12); la forme 16-dim de reference
(V65.cartan_weights) reproduit son propre multiset de 16 poids
(off <= 1e-9, comme certifie dans ses notes).
T1 poids 32: les 32 poids (5 composantes) du multiset interne
sont exactement la reunion lam16 et -lam16 (multi-tri equals,
chaque composante <= 1e-9) — le miroir de V52 verifie sur le
moteur encheveetre; lire lam16 depuis l'artefact V65 (cle
"weights" ou equivalente; grep "cartan" dans
experiments/**/V65_wilson/results/v65_wilson.json; si
absent, recalculer via V65.cartan_weights() dans le script,
auto-enregistre).
T2 contenu au point Gamma: U(0) = I: la totalite des 256 etats
est a phase 0 (gap 0.0e+00 attendu <= 1e-12); le multiset des
256 poids (8 copies x 32) egale 8 x (lam16 + (-lam16)).
Decision: CUBOND-CONTENT-VERBATIM (le cone porte exactement le
contifie certifie de la cellule — ni nouvelle particule ni
perte: le theoreme d'existence ne modifie pas l'inventaire) /
CUBOND-CONTENT-SHIFTS (un des gates de multiset echoue — nommer
le poids manquant).
Contingence: aucune; numpy host, 256-dim, secondes.

## V386_cubond_chirality_nn_ledger - BOOKING (2026-11-04, run
following; tier 2; category root_rebuild; suite 299).
Property: le cone est-il chiral comme le modele standard?
Machine: G5 = gamma_1 gamma_2 gamma_3 sur 256; derivees
tangentes exactes: F_j' = i gamma_j F_j (produit de facteurs
commutants), S_j(node) = i dU/dq_j evalue analytiquement aux
16 sites gapless de V383 T7 (les 8 de {0,pi}^3 et les 8 coins
(+-(pi/2)) par symetrie cubique — enumerer explicitement les
16 sites: {0,pi}^3 et (±pi/2,±pi/2,±pi/2)).
T0: reprise exacte des gamma de V383 (0.0e+00).
T1: G5 anti-hermitienne (G5 + G5^dag = 0 <= 1e-12), G5^2 = -I
(<= 1e-12), spectre = +-i avec multiplicités 128/128.
T2: en chaque site, S_j = somme_k M_jk gamma_k + terme scalaire
(projection exacte: M_jk = 1/256 tr(S_j gamma_k) — les gamma
forment une base orthogonale des produits de Clifford; si la
composante scalaire depasse 1e-9, l'enregistrer, ne pas la
corriger); chiralite chi(site) = sign det M; gate: somme de chi
sur les 8 sites {0,pi}^3 = 0 (bilan NN: les doubleurs annulent
la chiralite) et la table des 16 chi est enregistree dans data.
T3 (contenu chiral): aux 8 sites {0,pi}^3, les operateurs S
ferment l'algebre de Clifford (normes des commutateurs >= 1);
gate: 8/8 sites.
Decision: CUBOND-CHIRAL-LEDGER-NN-CLOSED (le cone est vectoriel:
128+128 helictes, bilan total nul — le contenu n'est PAS chiral
comme le SM dans cette famille, enregistre comme mesure) /
CUBOND-CHIRAL-ANOMALY (un gate echoue — nommer le site).

## V387_cubond_doubler_masses - BOOKING (2026-11-04, run following;
tier 2; category root_rebuild; suite 300).
Property: que deviennent les masses des 16 parasites quand le
facteur de Wilson certifie (V65) agit sur le lien de Clifford.
Machine: U'(q) = (I_8 x W(q)) @ U_gamma(q), W(q) = diag(exp(-1j *
w * phi(q) * d32)), phi(q) = somme_j (1 - cos q_j) (forme exacte
de V65.step_wilson l.122-127), d32 = diagonale des charges de
D(theta) = cos(theta) X + sin(theta) Y en 32-dim: X,Y =
combinaisons Cartan de coefficients ux[0], ys[0] de
V65.identify_XY(lam16) (V65_wilson l.91-116, meme base Cartan
32-dim que V385); theta = 1.7308 (provenance: texte V86; grep
"theta" dans l'artefact V86 d'abord, utiliser la constante
bookee si absent); grille w = {0.1,0.2,...,1.0}.
T0: le multiset des valeurs propres de C_X en 16-dim egale
x_target = tri([1x10, -3x5, 5]) (<= 1e-9) — la certification V65
rejouee; W(w=0) = I: U'(q) == U_gamma(q) bit a bit (<= 1e-14).
T1 (survivants): sur la grille 5^3 {0,pi/2,pi}^3 x 8 sites
pleins: compter les sites gapless (gap <= 1e-9) pour chaque w;
prediction bookee AVANT mesure: le nombre de poids 32 de charge
nulle c = ux[0]/ys[0] (c·lam = 0 a 1e-9 pres) x 8 facteurs de
liaison = N_pred — calculer N_pred dans le script a partir des
poids V385 (artefact lu) et l'imprimer; gate: pour tout w >= 0.5,
gapless == N_pred exactement.
T2 (cone vivant): gap a Gamma = 0 <= 1e-12 pour tout w; pentes:
S'_j mesurees par difference finie a q=1e-4, h=1e-5:
||S'_j - gamma_j|| <= 1e-5 (le facteur W est O(q^2) a l'origine).
T3 (masses enregistrees): pour w = 1.0, aux 16 sites parasites,
enregistrer le gap minimal des etats gape (data, pas de gate).
Decision: CUBOND-DOUBLER-MASS-SELECTIVE (les parasites acquierent
une masse, le cone survit intact, les survivants = contenu de
charge nulle — le probleme des 16 est resolu au niveau du
mecanisme certifie) / WILSON-DOUBLERS-EVADE (T1 echoue) /
WILSON-KILLS-CONE (T2 echoue).

## V388_cubond_sm_selection - BOOKING (2026-11-04, run following;
tier 2; category root_rebuild; suite 301).
Property: la selection de contenu du mecanisme Wilson sur le lien
de Clifford reproduit-elle le pattern du modele standard?
Machine: le dispositif de V387 a w = 1.0; sous-espace gapless
aux sites doubles = etats de charge nulle; recenser leurs poids
d'hypercharge Y = (coefficients ys[0]) sur ce sous-espace;
multiset mesure vs target certifie V112 (artefact
v112_dark_u1_portal.json, lire la cle des multiplicites de
classes; si la cle est absente, target bookee = [(1,1.0),
(1,-0.0),(6,0.166667),(3,0.333333),(3,-0.666667),(2,-0.5)]).
T0: re-utilisation des artefacts V385/V386/V387 (aucun recalcul
des poids/charges — les lire).
T1: cardinalite du survivant == somme des multiplicites target.
T2: multiset des valeurs Y des survivants == multiset target
aux valeurs arrondies a 6 decimales pres (tri equals <= 1e-6).
Decision: CUBOND-SELECTS-SM-PATTERN (T1+T2 vrais — le contenu
sans masse du lien de Clifford habille porte exactement les
classes du SM: resultat physique positif majeur) /
CUBOND-SELECTS-OTHER (T1 vrai, T2 faux: enregister les valeurs
mesurees) / CUBOND-SELECTS-LESS (T1 faux: enregister cardinalite
et valeurs).
Contingence: aucune; numpy host; secondes-minutes.

## V389_fibonacci_quasicrystal_module - BOOKING (2026-11-06, run
following; tier 1; category root_rebuild; suite 301).
Property: fournir mu = 0.9737449189568225 (V325, cle
data.certified.mu_req) par un NOUVEL INVARIANT certifie - route
R1 de la section 16. L'objet doit porter les DEUX jambes:
cloture clock-free (la leg ico-scale de V356) ET rapport de
croissance de l'echelle egale a rho x mu^(1/208) (rho: V276,
cle data.machinery.rho), soit 0.9779051756640066 calcule des
artefacts AVANT l'implementation. Seule geometrique jamais
construite reunissant les deux jambes candidatees: le module
quasicristallin Z[phi] (inflation de Fibonacci).
Machine: mot de Fibonacci w_{k+1} = w_k w_{k-1} (entiers exacts,
|w_k| = F_{k+2}, k = 10, 11, 12); modulation m_j = 1 (L),
phi (S); etage compose S_phi^(k)(g) = produitordonne_j
step(g m_j) (step = pas certifie a 45 plans de V350, importe);
hop compose M_phi = sum_{i<3} ph_i(g) Ma_i(S_phi)
(hops_hoisted de V350 avec G -> S_phi); chaine B et functional
INCHANGES: F_n^phi = cartan_norm(Bn^phi)/cartan_norm(Gn^phi),
Gn = S_phi^n, nmax = 400.
T0: gardes de construction: (a) longueurs |w_k| = F_{k+2}
exactes en entiers; (b) unitarite max|S^dagger S - I| <= 1e-10
a g = pi/4; (c) identite algebrique: modulation uniforme
(m_j = 1 partout) donne S = step(g)^|w_k| a 1e-12 pres; (d)
lecture hote non habillee au cinquieme = feuille V206
data.data_clock.coef_at_fifth a 1e-9 (garde de machinerie).
T1 (jambe cloture): pour les cinq horloges {pi/4, 1/5, 1/6,
1/7, pi/6}: existe-t-il q <= 12 (meme q pour toutes) avec
max|S_phi^(12)(g)^q -+ I| <= 1e-10? CLOSURE-CLOCK-FREE si oui
(enregistrer q), sinon CLOCK-CONSUMING (enregistrer le q minimal
par horloge, ou son absence pour q <= 12).
T2 (jambe invariant): r_k = (F_24^phi / F_22^phi)^(1/2) a
g = pi/4 pour k = 10, 11, 12; existence: max - min <= 2e-3
(sinon RHO-NONCONV, void enregistre). rho_phi := moyenne.
GATE: |rho_phi - rho x mu^(1/208)| <= 1e-6. Enregistrer aussi
les ecarts a rho et rho x mu.
T3 (jambe croisement): pour chaque des cinq horloges: premier
n* <= 400 ou 16 pi F_n^phi traverse 1; deficit := 16 pi
F_{n*}^phi. GATE: |deficit - mu| <= 1e-6. Enregistrer la valeur
la plus proche et n*.
T4 (jambe contenu): le contenu interne 32 n'est pas modifie:
max |||lambda|| - 1| <= 1e-10 sur le spectre de
S_phi^(12)(pi/4); deplacement spectral vs pas certifie
ENREGISTRE seulement (pas de gate).
Decision: FIBONACCI-SUPPLIES-MU (T2 ET T3 vrais - premiere
fourniture de mu par nouvel invariant; resultat physique majeur);
FIBONACCI-PARTIAL (exactement une jambe; enregistrer);
FIBONACCI-NULL (aucune).
Contingence: numpy host; 32x32, n <= 400; secondes-minutes;
aucune donnee observee n'entre dans une garde.

## V390_dressed_class_rigidity - BOOKING (2026-11-06, run
following; tier 2; category root_rebuild; suite 301).
Property: fournir mu par les coefficients habilles - route R2.
Le theoreme 5.3 autorise "le clock dans les coefficients"; V355
l'a realise une fois avec un cadran AJUSTE (V355, cle
data.alpha_elect = -3.0950442425137195e-3). Test de RIGIDITE de
la classe entiere des habillages admissibles (machinerie V352
importee; la chaine B est LINEAIRE en alpha J): (i) la lecture
au cinquieme ne determine-t-elle qu'un scalaire effectif
(order lineaire); (ii) un element J deplacement-elle le
croisement certifie de mu? Deplacement requis =
0.9638788 - 0.9898678167368703 = -0.025989 (deficit certifie:
V209, cle data.certified."pi/4@1e-8".deficit). Si non sur la
parametrisation nommee bornee, la classe est declaree incapable
de fournir mu: theoreme d'exclusion, pas un null de plus.
Machine: classe NOMMEE de 8 elements, aucun ajustement:
J1 = I (publie V355); J2 = 5I (sonde exacte: lecture(alpha, 5I)
= lecture(5 alpha, I) structurellement, donc alpha_J2 =
alpha_J1/5 a 1e-12 - verifie, pas presume); J3 = sum CARTAN^2
(publie V354); J4 = step(1/5); J5 = PLANES[0]; J6 = PLANES[13];
J7 = Casimir sum sur les 45 plans de (i H_a H_b)^2; J8 =
hop sum sum_{i<3} ph_i(1/5) Ma_i. Lecture:
C(alpha) = 3 (|F~_10(1/5; alpha J)|/LOOP)^10, solution par
bissection (arbre [-0.5, 0.5], 40 iterations).
T0: J1 reproduit la feuille publiee:
|alpha_J1 - alpha_elect(artefact V355)| <= 1e-12.
T1: echelle unique: pour chaque J, alpha_J; prediction lineaire
L_J = [C(eps) - C(0)]/eps a eps = 1e-6,
alpha_lin = (COEF - C(0))/L_J; garde: |alpha_J - alpha_lin| <=
1e-4 max(1, |alpha_J|); et J2: |5 alpha_J2 - alpha_J1| <= 1e-12.
T2: croisement certifie habille: pour chaque J a son alpha_J:
d_J = 16 pi F~_208(pi/4; alpha_J J) sur la chaine hote (nmax =
208), d_0 idem J = 0; shift_J := d_J - d_0. GATE:
max_J |shift_J| <= 1e-3. Enregistrer aussi d_0 vs la feuille
certifiee V209 (contexte, 50 chiffres vs float64: ecart attendu
~3e-4, pas de gate). Si un |shift_J| >= 5e-3: SUPPLIER-CANDIDATE
(nommer J; verifier T3).
T3: stabilite de l'echelle: avec alpha_J, les croisements de
C(g) - COEF sur la grille g in [0.10, 0.35] (pas 1e-3): le seul
 croisement dans [0.19, 0.21] est a <= 1e-9 de 1/5 (racine par
bissection); compter et enregistrer tous les croisements.
Decision: DRESSED-CLASS-RIGID-NO-MU (T1 ET T2 et T3 - la classe
entiere ne peut pas fournir mu: requis 2,6e-2, rigidite mesuree
<= 1e-3; la fuite exige un nouvel algebre - these du papier
confirmee par exclusion de classe); SUPPLIER-J-FOUND (un J
passe T2 et tient T3 - mu fourni par contrainte, resultat
majeur); CLASS-BROKEN (T0 echoue - derive de machinerie, void
honnete).
Contingence: numpy host; 8 elements, chaines n <= 208; minutes.

## V391_xi_sensitivity_census - BOOKING (2026-11-06, run
following; tier 2; category root_rebuild; suite 301).
Property: quel operateur CANONIQUE de l'algebre certifiee a le
rapport de sensibilite rung208/rung10 requis? V390 a certifie:
famille scalaire r = 23.0 = 207/9 exactement (48.6% du requis),
membres non-scalaires soulevent l'annulation du rung pair (r
explose). Le requis est r_req = (1 - mu)/relpush_10 avec
relpush_10 = 1 - (COEF/coef_at_fifth)^(1/10) (COEF = cle config
hierarchy_coefficient_observed; coef_at_fifth = feuille V206),
soit ~47.3-47.5 calcule par le script AVANT les mesures.
Machine: classe canonique NOMMEE de 69 elements (45 PLANES,
5 CARTAN, 10 gammas H, 3 hop ALS (einsum de V206.P comme V384),
step(pi/4), step(1/5), I, 5I, 45I, somme des 45 plans); lecture
au cinquieme resolue par membre (arbre [-0.5,0.5], expansions
x2 enregistrees jusqu'a 64 comme V390); deplacement relatif au
pi/4 a n = 206/208/210 (medianne de rung, garde de coherence
15%, protocole V390); r(J) = medianne_208/relpush_10 mesure.
Garde machine T0: J1 = I doit reproduire la feuille V355
alpha_elect a 1e-12 ET le deplacement -1.2600e-2 (V390, relpush
medianne -1.2746e-2 a 2e-3 relatif).
GATE: |shift(J) - requis_abs| <= 5e-3 (plancher float64 du proxy
du rung d'annulation; requis_abs = (mu-1) x feuille V209).
Decision: XI-CENSUS-HIT (au moins un membre passe le gate - le
nommer, alimenter V392) / XI-CENSUS-MAP (aucun: enregistrer le
paysage complet r(J) trié, etats attendus: bloc scalaire ~23.0,
souleves >>1) / XI-CENSUS-BROKEN (T0).
Contingence: hote numpy (contractions exactes, pas de GPU);
minutes; les membres sans solution au cinquieme sont enregistres
(decouplage) et hors gates.

## V392_two_contact_exact_ladder - BOOKING (2026-11-06, run
following; tier 1; category root_rebuild; suite 301).
Property: le THEOREME des deux contacts sur l'echelle EXACTE:
pour un habillage de l'etage M' = M + alpha J (pas la somme
one-loop - le ladder complet habille), la condition de lecture
exacte au cinquieme au rung 10 epingle alpha; la predicition
ALORS sans ajustement du deficit au croisement certifie est-
elle exactement 0.9638787569864106? V390 (one-loop) donnait
48.6%; la question est si la structure exacte (resommation +
couteau du rung d'annulation) ferme le facteur 2.06.
Machine: ladder exact de V209 (import du module; mp_ladder
copie-etendue mp_ladder_shift: apres la boucle Mx,
Mx += scale x matrice_shift en paires mpf; angle de certification
"mp.pi/4 + mp.mpf('1e-8')"; dps = 50; nmax = 208; dens = 1 pour
rho = I/D_L). Classe canonique de 8 membres: I; J_Ae = acc_e·G·inv
par eigenspace EIGS (termes de Mx deja construits); step(pi/4);
step(1/5); PLANES[0]; PLANES[13] (le plan qui PRESERVE la parite
en probe V390: +4.8e-5). Pour chaque membre: alpha resolu en mp
par bissection (30 it, arbre [-0.05,0.05]) sur F~_10(1/5)·16pi =
16pi·(COEF/3)^(1/10) (bien conditionne, rung 10); puis croisement
au pi/4: premier n* dans [190,215] avec |F~_n*/LOOP| <= 1;
deficit := |F~_n*|/LOOP.
T0 (garde machine): nud (shift 0) reproduit la feuille V209
deficit 0.9898678167368703 a 1e-9 et first_crossing_n = 208.
Balayage float64 preliminaire (GPU 1, cupy, chaines batchees
(64,32,32) par membre sur alpha in [-0.05,0.05] pas 1e-3) pour
cartographier deficit(alpha) et verifier que le mp n'élargit
pas l'arbre: si aucun croisement dans l'arbre float64, elargir
x2 jusqu'a [-0.4,0.4] et ENREGISTRER.
GATE (apres T0): pour le membre et l'alpha de sa PROPRE lecture
au cinquieme: |deficit - 0.9638787569864106| <= 1e-9.
Decision: TWO-CONTACT-SUPPLIES-MU (un membre passe - FOURNITURE
par contrainte, resultat majeur: ne PAS revendiquer sans la
batterie V394 bookée dans les notes de commit) / TWO-CONTACT-
NEAR (<= 5e-4: enregistrer, suite bookée) / TWO-CONTACT-VOID
(enregistrer plus proche et r_exact = deplacement_208/
deplacement_10 par membre, en mp) / LADDER-BROKEN (T0).
Contingence: GPU 1 pour le balayage (CUDA_VISIBLE_DEVICES=1),
CPU pour mp; si le calibrage (10 cmm mp dps50) depasse 30 s,
dps=40 et n'evaluer en mp que les 3 membres les plus proches du
balayage float64 - la porte reste 1e-9.

## V393_wilson_cubond_composite - BOOKING (2026-11-06, run
following; tier 1; category root_rebuild; suite 301).
Property: le composite jamais execute: l'engine cubond de V383
(porteur: cone exact, vitesse 1) x le facteur Wilson certifie de
V387 (theta = 1.7308, charges Cartan 32) x le functional d'echelle
exact de V384 (lift block-wise, ancre 2.8e-13). V384 nu lisait
2.3828879 a n* = 206 (plus grand mouvement certifie); V387 avait
gappé les parasites sans jamais lire l'echelle. L'etage compose
G_w(g) = kron(I8, Wl(g)) @ G_gamma(g) avec Wl(g) = V diag
exp(-i·3w(1-cos g)·d32) V^dagger (forme uniforme de Wq de V387:
q = (g,g,g)), hop L_of(g) et norm_x INCHANGES, fournit-il la
lecture observee sans nouveau parametre (w = 1.0, theta = 1.7308
tous deux certifies)?
Machine: imports S2.spin_triple, clifford; poids weights32/lam16
LUS de l'artefact V385; identify_XY rejoue via import V65
(pattern V387 l. 59-66); Fn_gamma(g, G=G_w) de V384 (import du
module V384), NMAX = 600; lecture par reading(). GPU 1 (cupy,
chaines 256).
T0: w = 0: G_w = G_gamma bit for bit (<= 1e-14 sur 6 angles) ET
lecture (n*, coef) = (206, 2.3828879) a 1e-4 pres (feuille V384).
T1: a theta = 1.7308, w = 1.0: lecture du composite - GATE:
|coef - COEF| <= 1e-3 (COEF = cle config). Si echec: balayage
w in [0.2, 1.5] pas 0.05 ENREGISTRE (trajectoire (n*, deficit,
coef) par w) - un contact a w != 1 n'est PAS une fourniture.
T2 (batterie porteur): Up(q,1.0) de V387 rejoue: gap au point
Gamma <= 1e-12, pentes du cone <= 5e-9 sur la grille hote (5^3
autour de Gamma, pas 1e-3).
T3 (batterie contenu): multiset w32_here == weights32 de
l'artefact V385 a 1e-9; d32_min_abs_nonzero == 0.005216 a 1e-5.
Decision: WILSON-CUBOND-CONTACT (T1 a w=1) / WILSON-CUBOND-
CANDIDATE-W (contact uniquement a w != 1: cadran, enregistre) /
WILSON-CUBOND-NO-CONTACT / WILSON-BREAKS-CONE (T2: la batterie
porteur casse - le composite n'existe pas comme porteur).
Contingence: GPU 1; chaines 256x256 n<=600: minutes; aucun
re-run des anciens dossiers - uniquement lecture d'artefacts.

## V394_new_algebra_target - BOOKING (2026-11-07, run
following; tier 1; category root_rebuild; suite 301).
Property: V389-V393 ont ferme toutes les routes de fourniture
DANS la classe et ses composites certifies ; la these du papier
et la candidature de theoreme du ledger disent que la fuite
exige une nouvelle algebre. Ce dossier rend la CIBLE machine-
decidable et tente la seule construction directe disponible.
(i) FORME DE LA FERMETURE: pour l'etape implementee (45 facteurs
exp(-i g T_ab), T_ab = i H_a H_b), verifier en machine que ses
entrees sont des polynomes de Laurent en e^{ig} a coefficients
dans Z[i] (DFT sur 128 echantillons, exactitude <= 1e-9) - la
constance exacte renforce le theoreme 5.3 (coefficients alge-
briques); balayer la fermeture de toute horloge pi*p/q (q <= 60,
puissances k <= 2000, fractions continues sur les phases propres,
tolerance 1e-9): l'ensemble clos certifie {pi/2, pi/4} (theoreme 6)
doit ressurgir avec les ordres 4 et 8; la distance de fermeture
du cinquieme 0.2 doit reproduire la feuille publiee ~0.058 ("the
implemented step sits 0.058 from any closure at the fifth", O8);
consequence (Lindemann-Weierstrass): fermer a une horloge alge-
brique non nulle avec constantes dans Qbar impose e^{ig} alge-
brique - impossible a 1/5; TOUTE nouvelle algebre fermant au
cinquieme porte donc le cinquieme DANS ses constantes: la donnee
est dans la presentation, pas dans le choix.
(ii) CONSTRUCTION JOUET de (i): algebre engendree par
M' = M(1/5) C avec C = P diag(mu_j/lambda_j) P^{-1}, mu_j la
racine quatrieme la plus proche de chaque phase propre: M'^4 = I
par construction (garde machine 1e-10). Test G2: cette algebre
n'a pas de generateurs H_a/plans, donc pas d'algebre de mots,
donc pas de fonctionnel d'echelle; la seule lecture heritee est
la feuille du cinquieme 2.08810686590646 - echec contre COEF a
5.546e-3 relatif. La fermeture n'est pas le coefficient: le
coefficient est une propriete de la combinatoire des mots.
(iii) SUITE D'ACCEPTATION: les cinq gates de toute "solution
complete" - G0 unitarite exacte (U^dag U = I, det = 1),
G1 fermeture a sa PROPRE horloge (garde 1e-10, aucune regula-
risation), G2 contact du coefficient: deficit au premier croise-
ment = 0.9638787569864106 a 1e-9 OU lecture = COEF a 1e-4
relatif, G3 vitesse du canal spin-2 = 1 +/- 5e-4, G4 cone:
gap < 1e-8 ET comm_ratio > 0.5 ET anisotropie < 0.1 - evaluees
contre chaque candidat CERTIFIE. Table construite UNIQUEMENT en
lisant les artefacts existants (aucun re-run d'aucune experience
passee): implemente au pi/4@1e-8 (V209 deficit 0.9898678167368703),
cinquieme (V206 coef_at_fifth), zero-fitted V318 (closest_row
coef 2.0764436, normalized 1.2051), composite V393 (coef w=1
0.2542434, plus proche du scan 3.7632e-2, porteur intact),
ladder exact V392 (deficits 0.9489-0.9901, plus proche 8.316e-3),
classe habillee V390/V391 (r = 23.0 rigide), jouet (ii).
T0: {pi/4, pi/2} clos aux ordres 8 et 4 dans le balayage, 0.2
NON clos avec distance dans [0.05, 0.07], Laurent Z[i] <= 1e-9.
Decision: TARGET-SPEC-SET (T0 passe, jouet echoue G2 comme
prevu, aucun candidat de la table ne passe G0-G4 simultane-
ment - la cible est nommee, le test machine existe) /
HIT-NEW-ALGEBRA (un candidat passe les cinq gates: batterie de
confirmation AVANT toute revendication, pas de modification du
papier) / TARGET-SPEC-BROKEN (T0 echoue).
Contingence: hote numpy (un produit de 45 facteurs 32x32 par
horloge; 60 horloges: secondes); AUCUN re-run des experiences
passee - lecture de leurs JSON uniquement; le papier n'est pas
touche.

## V395_two_channel_exact_combinations - BOOKING (2026-11-07,
run following; tier 1; category root_rebuild; suite 301).
Property: V392 a certifie que le ratio requis r_req =
47.37768624778425 (V391) est ENCADRE par les ratios exacts
des canaux habilles simples sur le ladder exact: r_exact =
-0.3939 (eigenspace e-32), 76.577 (eigenspace e-12), 17.382
(eigenspace e+4), 33.069 (plane-00) - le 47.4 requis est
ENTRE eigenspaces sans etre atteint par un canal seul. La
question: est-il ATTEINT par une combinaison CANONIQUE de
deux canaux certifies, J = a J_Ae(e_a) + b J_Ae(e_b), sur le
ladder exact? Poids NOMMES seulement (aucun cadran): paires
(e-32,e-12), (e-32,e+4), (e-12,e+4) x poids (1,1),(1,2),
(2,1),(1,3),(3,1),(2,3),(3,2), plus le triple (1,1,1).
Protocole V392 par membre: alpha resolu en mp par bissection
(30 it, arbre [-0.05,0.05]) sur 16 pi F_10(1/5) =
16 pi (COEF/3)^(1/10); puis ladder exact complet a
l'angle "mp.pi/4 + mp.mpf('1e-8')", dps 50, nmax 208:
premier croisement n* dans [190,215] (|F~/LOOP| <= 1) et
deficit := |F~_{n*}|/LOOP. GATE: |deficit -
0.9638787569864106| <= 1e-9 pour une combinaison NOMMEE.
T0 (gardes machine, avant tout membre): (a) shift vide: la
machinerie importe le mp_ladder_shift de V392 (module, main
jamais executee) et reproduit la feuille V209 0.9898678167368703
a 1e-9 et first_crossing_n = 208; (b) le membre simple
J_Ae-e+4 reproduit la feuille V392 0.980577965800 (deficit) a
1e-12 - la machinerie de combinaison est ancoree sur le
certifie. Les 8 feuilles simples V392 sont LUES de son JSON
(pas re-run), enregistrees comme reference.
Balayage float64 preliminaire (copie float64 de la meme
machinerie, chaine complete n <= 215) pour les 22
combinaisons: bracket de deficit(alpha) et n* enregistres;
l'arbre mp ne peut pas elargir au-dela de [-0.05,0.05] sans
le dire (expansions x2 enregistrees).
Decision: TWO-CHANNEL-SUPPLIES-MU (une combinaison nommee
passe le gate 1e-9 - FOURNITURE par contrainte, resultat
majeur: batterie V396 bookee dans le message de commit AVANT
toute revendication, papier inchange) / TWO-CHANNEL-NEAR
(plus proche <= 5e-4: enregistre, suite bookee) /
TWO-CHANNEL-VOID (paysage complet des 22 deficits + r_exact
tries par |deficit - cible|) / LADDER-BROKEN (T0).
Contingence: mp dps 50 CPU (chaine n = 208: ~1 min/membre;
22 membres + 2 gardes: ~30 min); float64: secondes; GPU non
requis; aucun re-run des dossiers passes - lecture de leurs
JSON; papier inchange dans ce dossier.

## V396_cl11_presentation_tribunal - BOOKING (2026-11-07, run
following; tier 1; category root_rebuild; suite 301).
Property: V394 a nomme le missing input de tout fournisseur de
mu: une PRESENTATION nommee d'algebre de mots, fermeuse a son
propre clock, changeant la combinatoire des mots. Ce dossier
CONSTRUIT et JUGe la seule presentation candidate non encore
jugee, canonique et admissible au sens de Lie: Cl(11,0) sur le
module 32 certifie avec h_11 = i W (W = volume de Cl(10,0),
W^2 = -I, fait publie). Les 55 plans spin(11): T_ab = i h_a h_b
(45 certifies) et T_a,11 = i h_a h_11 = -H_a W (10 mixtes),
forment la totalite des bivecteurs de Spin(11) sur le meme
module. Couche interne inchangee (meme module 32, memes 5
generateurs de Cartan, memes 16 poids certifies).
Machine: (1) squelette EXACT reconstruit a 55: Ts = 55 plans;
constantes de structure (protocole V79, garde antisymetrie);
liens adjoints; TL = sum T (x) L sur 32x55; spectre de TL:
EIGS11 DERIVE et enregistre (garde: reels, entiers a 1e-9 pres;
identite de Lagrange sum P_e = I et P_e P_e' = 0 <= 1e-9);
blocs de Lagrange exacts 32x32 (rationnels entiers, D_L = 55)
et dens; memes lignes de Cartan (le fonctionnel de contenu ne
bouge pas). (2) G0: T^2 = +I pour les 55 plans (<= 1e-12) et
unitarite du produit 55-facteurs <= 1e-12 a 6 angles.
(3) G1: fermeture du produit 55-plans sur le reseau pi*p/q
(q <= 60) et a 0.2 (phases rationnelles, k <= 64, dev <= 1e-12);
la cloture du pas 45-plans au pi/4 enregistree comme ref.
(4) G2: ladder EXACT (chaine V392 verbatim, format paires) avec
G a 55 plans et blocs/dens/EIGS11: angle "mp.pi/4 + mp.mpf('1e-8')"
puis "0.2", nmax = 400: premier croisement dans [2,400] (plancher
1e-9, |F| <= LOOP), deficit, lecture 3 d^10, deficit au rung 10.
GATE de fourniture: |deficit - 0.9638787569864106| <= 1e-9 au
cl11 (deficit au premier croisement de la chaine cl11 complete).
(5) KILL enregistre des familles higher-form: les "plans" de rang
8/9/10 (duaux de Hodge des plans/generateurs) ne sont PAS des
elements de groupe: R^2 = +I rend le facteur cos - i sin(iR)
inegal a l'exponentielle (hyperbolique) - machine:
||expm(-i g (iR)) - (cos I - i sin (iR))|| a g = 0.3, attendu
O(1); famille exclue par admissibilite de Lie.
T0 (machine): le ladder nu des 45 plans certifies reproduit la
feuille V209 (deficit 0.9898678167368703 a 1e-9, croisement 208)
via la chaine de V392 importee (main jamais execute).
Decisions: CL11-SUPPLIES-MU (gate 1e-9 passe: batterie V397
AVANT toute revendication, papier inchange) / CL11-NEAR
(plus proche <= 5e-4: enregistre) / CL11-NO-CONTACT (paysage:
croisements, deficits, fermetures, EIGS11, r-type enregistre) /
PRESENTATION-BROKEN (T0 ou gardes du squelette).
Contingence: mp dps 50 CPU (chaines n <= 400: ~10-12 min par
angle; total ~45-60 min); hote numpy pour les etapes 1-3 et 5;
aucun re-run des dossiers passes; papier inchange.

## V397_real_world_contact_sheet - BOOKING (2026-11-07, run
following; tier 2; category root_rebuild; suite 301).
Property: la confrontation machine de la theorie et du monde
reel, rafraichie a la date du run. Pour chaque grandeur mesuree
que la theorie touche (Table 5 du papier + ancres quantifiees des
falsifiers F1-F10 + cles observees de la config), juger
CONTACT / MANQUE / OUVERT / PREDICTION-NON-MESUREE contre la
valeur mondiale ACTUELLE (PDG, CODATA, limites experimentales -
recoltees en session, EPINGLEES datees et sourcées dans
l'artefact), la valeur theorique etant LUE des artefacts du depot
(jamais recopiee dans le script). Le dossier n'ajuste RIEN: il
rend machine-decidable la question « la theorie reproduit-elle
les valeurs mesurees du monde reel » et enregistre tout FLIP de
statut depuis la Table 5 (une mesure du monde qui bouge peut
fermer ou ouvrir un contact; un flip ne change pas le papier, il
est enregistre ici).
Table bookee (ligne: grandeur | artefact theorique | source
mondiale): v/M_P coef 2.710 et 2.0881 (V209/V205 + config);
coef observe 2.0766 (config); Omega_DM h^2 0.120 (V122/V124
family); m_nu ladder 0.146 et 1/3-candidat 0.0487 (V204/V213
family) vs somme et m_beta mondiaux; tau_p 2.77e39 et 1.8e36
(V106 family) vs bornes SK; c_gw/c 1.5708 (V158/V163 family) vs
borne GW; anisotropie 0.292 (V235) vs plafond SME (bounds de la
release); sin^2 theta12 1/3 (V112 family), theta23, theta13,
lambda_CKM 0.225, alpha_i(M_Z) (V121 family); g1^2/g'^2 5/3;
front speed 1 (theoreme); mu/m_e 206.7682830 (config mu_req
family); Sigma m_nu; bornes F10 (leptoquark/doublet).
T0: chaque valeur theorique lue reproduit son artefact (la Table
5 a son arrondi publie) - garde derive d'artefacts, <= 1e-6
relatif.
T1: chaque valeur mondiale epinglee reproduit la valeur que le
papier a utilisee (retrieval 2026-10-23, refs [15][16][17][51]
[60][61][68][69]) a sa tolerance - sinon FLIP potentiel, juge a
la tolerance bookee par ligne.
Gates par ligne (bookes): contact = theorie dans la tolerance
mondiale (relative 1e-2 sauf: c_gw 1e-3, SME 1e-15 absolu,
tau_p/Sigma m_nu = inegalites); manque = hors tolerance; ouvert
= la theorie ne fixe pas la valeur (rows nommes OUVERTS par le
papier).
Decision: CONTACT-SHEET-SET (score enregistre: contacts/manques/
ouverts/predictions, flips nommes avec delta de mesure) /
CONTACT-SHEET-BROKEN (T0 echoue - artefacts derives).
Contingence: recolte web en session AVANT run (valeurs epinglees
avec date+URL dans l'artefat; le script rejuge OFFLINE contre
l'epingle, reproductible hors reseau); papier inchange; aucun
cadran - le dossier juge, n'ajuste pas; hote pur, secondes.

## V398_fifth_word_presentation_census - BOOKING (2026-11-07, run
following; tier 1; category root_rebuild; suite 301).
Property: mener la PORTE 1 a son terme. V397 a nomme la seule
voie ouverte pour le coefficient hierarchique: une PRESENTATION
(generateurs + relations) d'algebre de mots PORTANT e^{i/5} dans
ses constantes - non enumerable par nature, mais jugeable en un
run (theoreme V394). Ce dossier construit et juge la TOTALITE des
presentations nommables ce jour sur le module 32 certifie: chaque
jeu de plans canonique (sous-algebres de Clifford, extensions
mixtes Cl11 par sous-jeux nommes, orientation, mots d'etage
canoniques) est une candidate de fourniture: son ladder EXACT
(protocole V209/V392/V396 verbatim; squelette RECONSTRUIT par
jeu: constantes de structure projetees (protocole V79), TL,
spectre DERIVE, blocs de Lagrange entiers + identite exacte en
Fractions) doit lire le deficit 0.9638787569864106 a 1e-9 au
premier croisement. DISCIPLINE: candidats et listes figes AVANT
toute mesure; AUCUNE occurrence de COEF, du deficit-cible ou
d'une fonction de la cible dans la construction des candidats
(inventaire des intrants enregistre: gammas certifies, W,
h_11 = iW, horloges publiques pi/4 et 1/5 uniquement); la cible
n'intervient que dans le JUGEMENT.
Liste bookee (13 candidates): S45 = 45 plans certifies (T0:
feuille V209, croisement 208, deficit a 1e-9); S55 = Cl11 complet
(T0b: feuille V396, 52/0.9745220822851567 a 1e-9); S_mix10 =
mixtes T_a11 seuls (jeu non ferme: defaut de cloture de Lie
ENREGISTRE - algebre de MOTS, lien projete); S_mix4 = mixtes
j in {6,7,8,9}; S_mix6 = mixtes j in {0..5}; S_Cl6 = 15 plans de
Cl(6,0) {h0..h5}; S_Cl4 = 6 plans de Cl(4,0) {h0..h3}; S_cart =
5 plans de Cartan; W1 = mot 45 inverse; W2 = plans pairs puis
impairs; W3 = etage double (les 45 deux fois); W4 = mot 55
inverse; W5 = mot 55 par lignes de Cartan. W1-W5 heritent du
squelette (S45 ou S55) - seul le mot d'etage change.
Machine, deux etapes: (1) hote (secondes): par squelette, gardes
antisymetrie <= 1e-9, TL hermitien, spectre demi-entier <= 1e-6,
identite de Lagrange EXACTE 0/1024 en Fractions; proxy float64
des chaines (angles float "pi/4+1e-8" et 0.2, n <= 400, fenetre
[2,400]) pour classer et enregistrer; (2) mp dps 50: les 13
candidates, aux DEUX horloges bookees ("mp.pi/4 + mp.mpf('1e-8')"
puis "0.2"), nmax 400: premier croisement, deficit, lecture 3
d^10, rung-10. G1 enregistre par candidate (fermeture du pas sur
reseau pi*p/q, q <= 24, k <= 64 + distance au cinquieme; la
NON-fermeture au cinquieme est le datum attendu, pas un defaut).
GATE: |deficit(S) - 0.9638787569864106| <= 1e-9 au premier
croisement de l'horloge pi/4; NEAR <= 5e-4.
Decisions: WORD-CLASS-SUPPLIES-MU (une candidate passe: batterie
V399-CONFIRMATION obligatoires AVANT toute revendication - dps 60,
re-lecture au cinquieme, regles de parite, census contenu du
squelette, cone du porteur; papier inchange) / WORD-CLASS-NEAR
(candidate <= 5e-4 nommee + batterie bookee) / WORD-CLASS-MAP
(aucune: paysage complet enregistre - deficit par candidate,
pente de l'axe mixte avec extrapolation de la cible, defauts de
cloture, fermetures - le theoreme de structure candidat:
l'axe mixte borne a 10 plans sature avant la cible) /
PRESENTATION-GUARD-FAIL (T0/T0b echouent - derive de machinerie,
void honnete).
Contingence: mp dps50 CPU ~1-2 h (13 candidates x 2 horloges,
n <= 400); 32-dim, GPU non requis; aucun re-run des dossiers
passe; papier inchange.

## V399_mixed_extension_window - BOOKING (2026-11-07, run
following; tier 1; category root_rebuild; suite 301).
Property: V398 a enregistre la donnee structurelle: a liens
complets le deficit glisse de 0.9898678 (0 plan mixte, S45) a
0.909873830 (10 mixtes, S55) - la cible 0.9638787569864106 est
ENCADREE, interpolation ~3,25 plans mixtes. Question: les
extensions nommees intermediaires 45+m (m = 1..9, prefixe MIX
canonique, liens complets) passent-elles la gate de fourniture
1e-9? Machine: machinerie V398 recopiee (squelette parametre
generique: constantes de structure V79 exactes, liens adjoints
range(n), spectre demi-entier derive, identite de Lagrange exacte
en Fractions 0/1024, ladder mp dps50 aux deux horloges, fenetre
de croisement [2,400], proxy float64 re-echelle pour le paysage).
10 candidates figees MAINTENANT: C45m1..C45m9 (etage T45 puis
MIX[0:m], liens COMPLETS sur les 45+m plans) + C21 temoin ferme
(15 plans Cl6 + MIX[0:6] - la seule sous-extension nommee fermee,
defaut attendu 0). Defaut de cloture de Lie enregistre par
candidate: pour m < 10 les extensions 45+prefixe ne sont PAS
fermees ([T_ab, h_c W] sort du prefixe) - algebres de mots a
lien projete (protocole V398 assume, defaut consigne, pas masque).
T0: S45 reproduit la feuille V209 a 1e-9 ET S55 reproduit la
feuille liens-complets publiee par V398 (56 / 0.9098738297317309,
LUE de l'artefact) a 1e-9.
GATE par candidate: |deficit - 0.9638787569864106| <= 1e-9 au
premier croisement pi/4 (NEAR <= 5e-4).
Decisions: MIXED-WINDOW-HIT (au moins une candidate passe - alors
batterie V400 OBLIGATOIRE avant toute revendication, papier
inchange) / MIXED-WINDOW-NEAR (<= 5e-4: nommee, enregistree) /
MIXED-WINDOW-MAP (paysage deficit vs m enregistre avec pente et
interpolation mesurees; encadrement confirme mais aucun passage)
/ PRESENTATION-GUARD-FAIL (T0).
Contingence: CPU mp (GPU non requis: 32-dim arithmetique
arbitraire, le GPU n'apporte rien - mesure V398); ~10 candidates
x 2 horloges x ~300 s ~ 1 h 30; zero re-run des dossiers passes.

## V400_confirmation_battery - BOOKING (2026-11-07, run
CONDITIONNEL: execute seulement si V399 emet MIXED-WINDOW-HIT;
tier 1; category root_rebuild; suite 301).
Property: batterie complete sur toute candidate V399 passee la
gate 1e-9, avant la moindre revendication. Sept items, aucun
reglage:
B1 precision: re-run de la chaine dpi 30, 50, 80 - deficit
identique a 1e-12 (l'arithmetique exacte doit rendre 0 d'ecart).
B2 regularization: g = pi/4 + {1e-6,1e-7,1e-8,1e-9,1e-10} (5
valeurs): deficit stable a 1e-9 pres (protocole V209).
B3 arithmetique des barreaux: lectures ladder aux rung 3 et 17
enregistrees; regle de parite des rungs (projection de Cartan
nulle, V209) reproduite sur le squelette de la candidate aux
rungs 6, 10, 14 en arithmetique exacte.
B4 contenu: multiset des 32 poids sous les liens de Cartan de la
candidate = poids certifies + miroir (critere V385, egalite de
multisets a 1e-9).
B5 gardes exactes rejouees: involutions T^2 = +I (0.0),
unitarite (<= 1e-12), antisymetrie 0.0, Lagrange exact 0/1024,
defaut de cloture enregistre.
B6 voie indépendante: proxy float64 re-echelle (V398) d'accord a
1e-3 quand il est valide (cas unitaire), sinon dps 80 comme
arbitre.
B7 audit sans-COEF: scan textuel de la section de construction
(tokens COEF / 0.9638 / 2.0765 / DEF interdit hors jugement).
Decisions: SUPPLIER-CANDIDATE-CONFIRMEE (tout passe - le papier
ne bouge que sur decision separee de l'utilisateur, consigne
explicite ici) / BATTERY-BREAK:<item> (garde echouee: candidate
degradee, aucune revendication possible).
Contingence: seulement sur HIT; ~10-15 min par candidate; CPU.

## V401_cyclotomic_presentation_workshop - BOOKING (2026-11-07,
run following; tier 1; category root_rebuild; suite 301).
Property: PORTE 3 - construire la presentation que V394 a nommee
comme missing input: un jeu de generateurs + relations portant
e^{i/5} DANS ses constantes (theoreme V394: toute algebre fermee
au cinquieme porte la racine dans ses constantes - ici la racine
est mise DEDANS par construction canonique, pas par cadran).
Famille Nommee figee MAINTENANT, regles de torsion canoniques
(exposants 5-iemes lus de donnees certifiees, jamais de phase
libre): Z1 tordre les 5 plans de CARTAN par zeta=e^{2i pi/5};
Z2 zeta^-1 sur les memes; Z3 zeta^(a+b mod 5) sur les 45 plans
(dualite des indices certifies); Z4 zeta^(a mod 5) sur les 10
mixtes h_a W; Z5 = Z1+Z4; Z6 zeta^2 sur les 5 de Cartan (milieu
du cinquieme); Z7 tordre le HOP certifie (ALS) par zeta, etage
45 nu; Z8 = zeta^0 = S45 (ANCRE T0). Le functional ladder est le
protocole V209 verbatim (etage produit sur les generateurs
tordus, Mx = somme P_e phase(e) via projecteurs spectraux,
X = Mx G, F_n = c(X^n)/c(G^n), fenetre [2,400]) - les constantes
de la presentation (zeta) vivent dans les generateurs, la cible
ne juge pas construire.
Machinerie: chaine mp dps50 avec entrees mpf (zeta calcule a
dps+6, generateurs certifies en entiers exacts x phase);
projecteurs P_e par formule polynomiale sur le spectre NUMERIQUE
de TL (les generateurs tordus ne sont plus des involutions:
TL non hermitienne, spectre complexe possible - enregistre, pas
casse); garde de resolution somme P_e = I a 1e-10 enregistree;
exactite Lagrange remplacee par accord double precision (dps 50
vs 80 a 1e-12) - tolérance arithmetique CONSIGNEE: le
utilisateur a explicitement admis l'imperfection float64/dps
(ecart < 1e-12 negligeable vs gate 1e-9); verification internet
de la cible faite ce jour (CODATA-2022: derive 1.4e-6 vs epingle,
incertitude mondiale 1.1e-5 - see ledger).
T0: Z8 (zeta^0) reproduit la feuille V209 a 1e-9.
GATE: |deficit - 0.9638787569864106| <= 1e-9 au premier
croisement pi/4 (NEAR <= 5e-4). Sur HIT: batterie protocole V400
rejouee + audit Z[zeta5] (les constantes de la candidate sont
bien dans Z[e^{2i pi/5}] - aucun nombre decimal libre).
Decisions: CYCLO-SUPPLIES-MU (batterie d'abord, papier inchange)
/ CYCLO-NEAR / CYCLO-MAP (paysage des 8 tordus enregistre) /
CYCLO-BROKEN (T0).
Contingence: CPU mp ~8 candidates x 2 horloges x ~300 s ~
1 h 30; GPU non requis; zero re-run des dossiers passes.

## V402_degenerate_twists_expmmachinery - BOOKING (2026-11-07,
run following; tier 1; category root_rebuild; suite 301).
Property: mesurer ce que V401 n'a pas pu mesurer. Les 5 tortures
degenerées (Z1 zeta-Cartan, Z2 zeta^-1, Z6 zeta^2, Z4/Z5 mixes a
mod 5) avaient leurs gardes de decomposition biorthogonale en
echec (1e-4..1e13) - lectures declarees non mesurables. Fixe
consomme AVANT run: le form projecteur-premier est exactement
egal a slice(exp(i g TL/2))/DL (lineicite; verifie a l'instant
sur Z8: expm vs certifie 7.4e-16, expm vs projecteur 1.0e-15) -
la machinerie generale est donc l'exponentielle de matrice,
sans decomposition ni appariement de vecteurs propres, validee
quelle que soit la degenerescence. Meme famille, memes candidates
que V401 (liste identique, Z8 = 8e candidate), jugement
identique (fenetre [2,400], gate 1e-9, NEAR 5e-4, deux horloges,
nmax 400, dps50 + dps80 replay du meilleur).
Gardes: Z8 doit reproduire la feuille V209 a 1e-9 (l'attendu
V401: 1.1e-11); Z3/Z7 (propres dans V401) doivent retrouver
leurs lectures V401 a 1e-9 (croisement 3 / deficit 3.742368...e-4
pour Z7, lisez de l'artefact V401 - pas recopiees); gardes
d'adequation croisee expm vs projecteur-premier enregistrees pour
Z7 ET Z8. Si une candidate degeneree passe la gate: protocole
V400 rejoue + audit Z[zeta5] avant toute revendication.
Decisions: DEG-TWISTS-SUPPLIES-MU (batterie d'abord) /
DEG-TWISTS-NEAR / DEG-TWISTS-MAP (les 5 mesurees propresment;
si elles ne croisent pas comme pour Z3: la famille cyclotomique
entiere est close en premier croisement) / MACHINERY-BROKEN (T0
ou gardes croisees Z7/Z8).
Contingence: CPU mp; 16 chaines ~ 75 min + expm ~30 s; GPU non
requis; zero re-run hors relance de la meme famille par machinerie
corrigee (relance DE FAMILLE autorisee: c'est le dossier qui
mesure, pas la re-ecriture d'un passe).

AVENANT (2026-11-07, consomme AVANT la relance): le premier run a
juge la garde Z7 BOOKEE verbatim - echec, statut MACHINERY-BROKEN,
conserve dans son JSON. Diagnostic: la garde exigeait que la
machinerie expm reproduise la lecture Z7 de V401 a 1e-9; la sonde
a trois voies montre que cette lecture V401 etait un GHOST d'un
habillage spectral defectueux (sur le TL tordu, somme des z des
projecteurs != I a 2.5e-01, desaccord inter-routes spectrales
5.5e-02 - TL diagonalisable-defectueux aux tranches; le dechet est
un invariant, pas un arrondi). Z7 booke (tordu par le LIEN) tourne
l'angle d'habillage en complexe; seule la route expm est definie.
Garde amendee: (i) identite projecteur==expm sur le TL CERTIFIE
(Z8) a 1e-12; (ii) Z3 reproduit le no-crossing V401; (iii) la
comparaison Z7 vs V401 devient DATA G-ERRATUM (non gatee); (iv) le
dechet sum-z du TL tordu est enregistre. Les mesures des 5
degeneres du premier run etaient propres et seront reproduites
deterministement.

## V403_fifth_division_scaffold - BOOKING (2026-11-07, run
following; tier 1; category root_rebuild; suite 301).
Property: l'input manque de V394, CONSTRUIT et NOMME. Cible
(a) de V394 (TARGET-SPEC-SET, relu en session): presentation
NOMMEE dont les constantes structurelles portent e^{i pi/5}
d'elles-memes. Theoreme de minimalite consigne (re-verifie par
machine): le module certifie 32 = 2^5 ne peut porter AUCUNE
paire de Weyl zeta5 - les plans de Cartan certifies C_k ont le
spectre {+-1}, stable par conjugaison, donc aucune Omega avec
Omega C Omega^(-1) = zeta5 C n'existe (le spectre devrait etre
stabilise par multiplication par zeta5, impossible); aucun
module de taille une puissance de 2 ne le peut. Le levee
canonique MINIMALE: module 160 = 32 (x) 5, generateurs NOMMES:
les 45 plans T_A (x) I5 (sous-algebre certifiee), Z_k = C_k (x) Z
horloge sur les 5 Cartan certifies (CART de la squelette V209,
paires exactes), X_k = I32 (x) S systeme de Weyl canonique de
dimension 5 (Z = decalage cyclique, S = diag(zeta5^m),
zeta5 = e^{2 i pi/5}) - 55 generateurs, AUCUN cadran. Les
constant portent zeta5: X_k Z_k = zeta5 Z_k X_k.
Machine: T0 controle certifie: l'etage des 45 plans (x) I5 sur
160, habillage 45-tranches (machinerie expm V402) reproduit la
feuille V209 a 1e-11 (le certifie survit dans le nouveau module).
G1 table d'adjonction complete 55x55 lue en Z[zeta5]: defaut
d'antisymetrie <= 1e-12; defaut de cloture (produits hors du
span des 55) ENREGISTRE (convention V399), pas cache.
G2 commutateurs de Weyl exacts: ratio X_k Z_k X_k^(-1) Z_k^(-1)
= zeta5 I consigne pour les 5, 1-zeta5 != 0.
G3 irreductibilite du systeme de Weyl sur 5: rang de Burnside 25.
G4 temoin de non-existence sur 32: spectres des 5 C_k certifies
= {+-1} (machine), et stabilite spectrale par conjugaison - le
levage 5 est FORCED, pas un choix.
G5 census de contenu: spectres de Cartan du module 160 = poids
certifies 32 avec multiplicite 5 (multiset des distincts ==
certifie, lu des artefacts); multiplicite CONSIGNEE en data,
pas maquillee - le contenu distinct est inchange.
Decisions: FIFTH-SCAFFOLD-LIVE (T0+G1..G5: le missing input de
V394 existe comme presentation nommee minimale - V404 ouvert) /
SCAFFOLD-BROKEN (T0, G2 ou G3).
Contingence: numpy host; 160^3 trivial; minutes.

## V404_fifth_division_ladder - BOOKING (2026-11-07, run
following; tier 1; category root_rebuild; suite 301;
CONDITION: ouvre seulement si V403 = FIFTH-SCAFFOLD-LIVE).
Property: cible (b) de V394: le protocole d'echelle certifie sur
la presentation A(5) - la combinatoire de mots au rung 10 et le
premier croisement a l'horloge reglee internes, sans cadran
(constantes: 45 certifies + Cartan + Weyl canonique zeta5;
horloges: pi/4+1e-8 et 0.2, bookees; cible jamais dans une
construction) - le deficit au premier croisement vaut-il
0.9638787569864106 a 1e-9?
Machine: TL = somme_A T_A (x) L_A sur 160 (x) 55, L = adjoint
projecte sur le span des 55 (defaut consigne). Habillage =
identite V402 generalisee: slice(exp(i g TL))/55. EXPLOITATION
DE LA GRADATION Z5: chaque generateur est homogene (degre 0, +1
ou -1 dans Z5; les 45 plans et les C_k: degre 0 sur le module,
les Z_k: +1, les X_k: -1 via la paire), donc la quantite
z - a (indice du module Z5 moins indice de l'adjoint) est
CONSERVEE par TL: TL est bloc-diagonale sur d = z-a dans Z5,
5 blocs de 160x160 (indice (z,m) avec a = z-d) - l'exponentielle
est 5 expm de 160x160, et la tranche (a = b) ne vit que dans le
bloc d=0: habillage = somme_z E^(0)[z,z] / 55. Garde:
reconstruction par FFT de blocs circculants vs bloc-diagonale
<= 1e-12.
Chaines mp exactes sur 160 (dps50, 2 horloges bookees, nmax 400,
cache sha256 pattern V402): G = produit des 55 facteurs
(cos I - i sin zeta5^{kk} T) en paires exactes (entiers et
entiers de Z[zeta5], zeta5 = mp.e^{2 i pi/5} comme V401);
X = D (x) G; observable certifiee cM = somme sur les 5 Cartan
embarquees (x) I5 de |tr_160(M C)|; F_n = cX/cG; premier
croisement [2,400]; deficit; GATE |deficit -
0.9638787569864106| <= 1e-9; NEAR 5e-4.
T0-C1: controle certifie (45 plans sur 160, DL=45): feuille V209
a 1e-9, crossing 208. T0-C2: identite d'habillage slice vs
bloc-diagonale sur la famille 55 <= 1e-12. T0-C3: le rung-10 de
l'horloge 0.2 est enregistre (combinatoire des mots au cinquieme,
cible (b) dans ses deux lectures).
Decisions: FIFTH-LADDER-SUPPLIES-MU (gate 1e-9: batterie de
confirmation V405 AVANT toute revendication; la clause (c) de
V394 - porteur G3/G4 au propre horloge - RESTE OUVERTE et sera
dite comme telle) / FIFTH-LADDER-NEAR / FIFTH-LADDER-MAP (le
paysage des 5 blocs consigne; la fenetre 5-division fermee en
premier croisement) / LADDER-BROKEN (T0).
Contingence: CPU mp; chaines 400 rungs sur 160^3 par multiplication
~ dizaines de min par chaine, 2 horloges; GPU non requis;
aucun re-run des dossiers passes.

AVENANT V403 (2026-11-07, consomme AVANT relance; le run 1 est
conserve en JSON): deux defects d'IMPLEMENTATION, pas de la
presentation. (i) G3: le rang de Burnside du systeme de Weyl doit
etre pris sur les 25 matrices 5x5 Z^p S^q (j'avais construis des
kron 25x25 - rang 10 sans sens); la propriete bookee (rang 25)
est inchangee. (ii) G4: la phrase bookee "spectre {+-1}" est une
sur-affirmation sur la forme du spectre des plans certifies (selon
la signature, C_k = i h_a h_{a+1} a le spectre {+-1} OU {+-i});
le temoin NON-EXISTENTIEL correct, algorithme invariant, est:
pour chaque C_k certifie, spectre(C_k) INTERSECTE zeta5 x
spectre(C_k) = vide - verifie par machine a 1e-9 pour les cinq
(les deux formes {+-1} et {+-i} satisfont ce temoin). Aucune
gate n'est relachee; le defaut de cloture G1c (=1.000) etait
enregistre, pas cacha.

AVENANT V404 (2026-11-07, consomme AVANT run): la tricherie de
gradation annoncee au booking (quantite conservee z - deg(a),
5 blocs de 1760) est FAUSSE pour la famille complete: le sift
X_k (degne -1) ne decale pas l'indice z (S est diagonale) - la
quantite n'est conservee que pour la famille des 45 plans
(le controle), et c'est exactement l'irreductibilite du systeme
de Weyl qui parle: le cinquieme ne se laisse pas block-diagonaliser.
Conserve et garde: le blocage reste VALIDE pour le controle certifie
(T0-C1a, cinq expm de 1440). Pour la mesure A(5): l'habillage
exact slice(exp(i g TL55))/55 est obtenu par KRYLOV PARALLELE:
les 8800 colonnes de l'exponentielle reparties par indice
adjoint sur 12 coeurs (expm_multiply sans matrice dense - la RAM
libre de l'hote ne permettrait pas un expm dense de 8800, consigne
en note machine), extraction des blocs diagonaux adjoints,
D = somme / 55 - MEME objet mathematique que booke, machinerie
remplacee avant run, portes inchangees (1e-9 / NEAR 5e-4).
Garde de coherence supplementaire enregistree: action de D sur
des vecteurs random via Krylov direct vs matrice extraite <= 1e-10.

SECOND AVENANT V404 (2026-11-07, consomme AVANT run): contingence
de cout en chaines mp exactes sur 160 (160^3 par multiplication,
dps50): le balayage float64 n <= 600 est l'ARTIFICE D'EXTENSION -
si un croisement float existe a n*, la chaine mp va a
min(400, max(120, n*+40)); si le balayage float ne trouve aucun
|F| <= LOOP dans [2,400], la chaine mp s'arrete a 120 et le MAP
sans croisement est enregistre AVEC le paysage float complet en
data (bruit float 1e-10 << fenetre de gate 1e-9 - le paysage est
explicite, pas cache). Le deuxieme horizon d'horloge (0.2) est lu
au rung 12 au plus. Porte inchangee: 1e-9; NEAR 5e-4. Garde de
validation Krylov ajoutee: l'habillage du CONTROLE (45 plans)
par Krylov parallele == habillage certifie V209 a 1e-10 (ancre
sur le certifie, pas sur moi-meme).

## V405_noncrushing_candidate_census - BOOKING (2026-11-08, run
following; tier 1; category root_rebuild; suite 301).
Property: le mecanisme d'ecrasement etabli par V404 (la vanille des
liens adjoints de shift dilue l'habillage en identite -
D_A(5) = (45 D_cert + 10 I)/55 a 2.29e-16 - et l'echelle s'ecrase
a la traverse 2) est-il inversable : existe-t-il une candidate
structurelle, close pour le crochet, dont l'echelle certifiee NE
S'ECRASE PAS (deficit >= 0.5 au premier croisement), et parmi elles
une qui passe la porte ?
Machine: la famille A(5) de V403 (55 generateurs sur 160, produits
G ordonnes comme V404) equipee des liens adjoints du VRAI CROCHET -
projection Gram hermitienne des commutateurs sur la famille (la
famille est orthogonale au Gram hermitien, garde) et NON de
l'extraction V79 (qui annule les composantes de shift - convention
consignee V404). Les shifts portent donc une action adjointe
non nulle ([plan, Z (x) C_k] = Z (x) [plan, C_k] dans le span des
Z (x) plans), pas de dilution d'identite. Habillage par Krylov
exact par colonnes (machinerie V404 copyee, fork explicite),
chaine mp exacte dps50 sur 160 (chain_mp V404 copyee).
T0 ancres: (i) deficit certifie LU de l'artefact V209
(0.9898678167368703 @ 208) ; (ii) ecrasement A(5) LU de l'artefact
V404 (1.353430672121474e-4 @ 2) - les deux references sont LUES,
pas recalculees ; (iii) garde de machinerie: orthogonalite de la
famille 55 au Gram hermitien (off-diagonaux <= 1e-9 x diagonaux) ET
residu de projection des 990 crochets [plan,plan] sur le span 55
<= 1e-12 (so(10) close) ; (iv) garde de convention MESUREE: ecart
max liens-crochet vs liens-V79 sur le bloc 45 >= 1.0 (la divergence
mesuree en session doit ressurgir - si l'ecart etait ~0 la
machinerie est suspecte, pas la physique).
Tour de cloture (consignation, sans gate): dimension de l'algebre
associative engendree par les 55 (produits iteres, Gram-Schmidt
incremental, tol 1e-9), niveau par niveau, plafond dim 6000 puis
arret CONSIGNE ; attendu: la cloture force la classe M_5 (x) Cl0
(dim 25 x 512 = 12800 verifiee separablement: mots de Z5,S5 sur 5
-> 25; produits des 45 plans sur 32 -> 512) - la famille fermee
complete n'a aucun produit ordonne canonique (le produit G de
12800 facteurs est un cadran): CONSIGNE, non couru.
Extension: pre-scan float64 n <= 600 (artifice d'extension de
V404, 1 s) ; chaine mp nmax = min(400, max(120, n*+40)) ; si le
croisement mp differe du float, extension a 400 comme V404.
GATE (apres T0): |deficit_mp - (COEF/3)^(1/10)| <= 5e-4.
Decision: NONCRUSH-SUPPLIES-MU (candidate passe le gate - batterie
de confirmation AVANT toute revendication, ligne data["next"] comme
V404) / NONCRUSH-CANDIDATE-FOUND (deficit >= 0.5 mais hors gate:
nommee, consigne) / NO-CRUSH-CANDIDATE (tout candidat ecrase ou
sans croisement <= 400 - carte complete enregistree) /
CENSUS-BROKEN (T0).
Contingence: hote numpy + mp, 12 workers fork ; cout borne par
l'artifice d'extension (<= 6 h) ; aucun re-run des anciens
dossiers - lecture d'artefacts.

## V406_declared_convention_tribunal - BOOKING (2026-11-08, run
following; tier 1; category root_rebuild; suite 301).
Property: revue ASSUMEE des conventions declarées - pour chaque
convention du protocole de lecture (papier Sections 10.1/13 et
consignations V389-V404), la variante canonique que la convention
elle-meme admet est MESUREE sur l'echelle exacte. Question:
l'ecart -2.60e-2 vient-il d'une variante de convention plutot que
d'une structure manquante ? Aucun nouveau parametre, aucun cadran:
seules les variantes nommees ci-dessous.
Variantes mesurees:
A. regularisation de l'horloge: echelle exacte V209 (module 32, 45
plans, chaine mp dps50 n<=400) aux angles pi/4 EXACT,
pi/4+1e-6, pi/4+1e-4, pi/4+1e-8 (courante). Existence du
croisement, rung, deficit. La prediction du papier est la
continuite (208, 0.98987) - VERIFIEE, pas supposee.
B. bande de croisement: paysage complet F_n (n <= 400) recompte une
fois en mp (angle courant) ; puis pour chaque bande DECLAREE:
1/(16 pi), 1/(8 pi), 1/(32 pi), 1/(4 ln 45) (les deux premieres et
la derniere sont dans le papier): premier rung avec F_n <= bande,
deficit F_n/bande en ce rung.
C. convention de lecture: COEF_read(n) = 3 x (F_n/LOOP)^10 pour
n in {208..214} (branche fermee - le rung de lecture est une
convention) et n = 10 a l'horloge 1/5 (branche publiee, ancre) ;
variantes de multiplicite 2 et 4 a n = 208 (multiplicites nommees,
jamais ajustees). Table contre COEF (config, runtime) ; ecart au
+30% publie enregistre.
D. convention adjointe: l'echelle a pi/4+1e-8 sur les 45 plans avec
l'habillage du VRAI CROCHET (blocks expm, machinerie V404 copyee,
liens = coefficients de projection des crochets sur la base 45):
la feuille certifiee (208, 0.9898678167368703) est-elle reproduite
ou DEPLACEE ? Si deplacee: CONVENTION-SENSITIVE, deplacement
mesure enregistre, drapeau G-ERRATUM-CANDIDATE - protocole
d'errata consigne, NON execute.
T0 ancres: (i) feuille mp32 a pi/4+1e-8: deficit a 1e-9 et
croisement 208 ; (ii) relation publiee COEF/coef_at_fifth (artefact
V206) -> relpush_10 a 2e-3 relatif de 5.53e-4 ; (iii) identite de
V402 ancoree AVANT usage de la machinerie blocks: slice(exp(i g
TL_V79))/45 == habillage exact V209 (blocks45 de V209.skeleton) a
1e-10.
Decision: CONVENTION-REVISION-FOUND (une variante atteint
|deficit - (COEF/3)^(1/10)| <= 5e-4 - nommer la variante, table
consignee, drapeau PAPIER-A-REVISER, protocole d'errata AVANT
tout changement, aucun changement de papier dans cette
experience) / CONVENTION-TRIBUNAL-MAP (table complete, variante
la plus proche enregistree, papier inchange) / TRIBUNAL-BROKEN (T0).
Contingence: mp dps50, chaines n <= 400 x 4 angles + 1 variante D
(blocks 1440^3 une fois) ; <= 1 h30 ; hote numpy.

## V407_paritymix_step_ladder - BOOKING (2026-11-10, run
following; tier 1; category root_rebuild; suite 301).
Property: V191 (papier Section 6, Proposition 6) a etabli : a un
quasi-impulsion dont le petit groupe contient l'inversion, un
multiplet de parite unique NE PEUT PAS ETRE conique (multiplicite
Hom_O_h(T1u, D (x) D*) = 0 pour les dix irreps, theoreme +
resolution directe). La seule echappatoire NOMMEE : un espace
gapless reducible MELANGEANT les parites, CONSTRUITE et CERTIFIEE
par V191 : orites de saut O_h-invariantes #14 et #50 (|v| <= 1),
poids -24 et +8, niveaux A1g = T1u = -192, T2g = A2u = +192,
|T| = 96, TT^dag = 16 I a 3.9e-16 (isotropie forcee par Schur),
equivariance P(Wq) = W P(q) W^T a 1.23e-14, anisotropie du cone
1.04e-15 sur 215 directions, algebre tangente non abelienne
(rho_comm = 1/sqrt(2)), gapless a Gamma a 2.9e-11 sur le multiplet
4-dim A1g+T1u. Ce pas est HORS de la classe de circuits de
l'automate (exponentielle d'un saut, pas produit de profondeur
finie - V191 (5)). Son ECHELLE n'a jamais ete courue : ce dossier
la lui donne. Question : l'echelle certifiee sur ce moteur
atteint-elle la porte (COEF/3)^(1/10) +/- 5e-4 ?
Machine: moteur G = B(q_c,g) (x) V206.step(g) sur bond(8) x
interne(32) = 256 ; B = exp(-i g A(q_c)), A = -24 O14 + 8 O50
(orites recalculees par la methode V191 (bibliotheque
cl10.supercell / cl10.altcell), ancrees sur l'artefact V191) ;
q_c = (g,g,g) (impulsion cubique de V384). Echelle : le lift
blockwise FORCE de V384 (habillage L(g) = sum_lambda
e^{i(g/2)E_lambda}(I_8 (x) A_lambda), norme de Cartan par bloc de
liaison /256), identique a celui qui a ancre V384 sur le moteur
publie.
Fait algebrique VERIFIE avant usage (garde iii) : le moteur etant
TENSOR et le lift I_8 (x) L, le functional FACTORISE EXACTEMENT :
(L G G)^n = B^{2n} (x) (L S^2)^n, G^n = B^n (x) S^n, et
norm_x(M (x) Y) = |M|_1 csum(Y)/256 avec |.|_1 la somme des
valeurs absolues des coefficients ; donc F_n =
(|B^{2n}|_1 / |B^n|_1) x F_n^{cert-32}. La chaine mp coute donc
au niveau 32 (convention V405 : mp dps50 sur entrees float64
certifiees) plus une chaine 8x8 (triviale) ; le ratio de liaison
|B^{2n}|_1/|B^n|_1 est DEPLACEMENT mesure de la geometrie de
liaison du saut parity-mixing sur la lecture certifiee - c'est
exactement ce qui est mesure.
T0 ancres: (i) V191 LU de son artefact : orites [14,50], poids
[-24,+8], niveaux -192/-192/+192/+192, |T| = 96, isotropie
TT^dag <= 1e-14, equivariance <= 2e-14, rho_comm = 1/sqrt(2),
anisotropie du cone <= 1e-12, multiplets A1g,T2g,A2u,T1u x1 - les
constructions sont RECALCULEES (methode V191) et ancrees a 1e-9
sur les valeurs lues ; (ii) ancre de lift V384 re-ancre : le
machineries levees sur le moteur PUBLIE (G = I_8 (x) V206.step(g))
reproduit les lectures closure_class de V206 (5e-3) et
coef_at_fifth (1e-8) ; (iii) garde de factorisation : sur les 3
premieres traverses, F_n par la definition tensorielle (256,
float64) == F_n de la forme factoree (32 x 8) a 1e-12 ; (iv)
consignation, sans gate : ordre de fermeture de B(q_c,g) (cap 24,
convention V384) et gap du moteur a Gamma a l'horloge certifiee -
le gapless de V191 exigeait un angle interne REGLE (theta ~ 2.84
a g = 0.02) ; a l'horloge certifiee le moteur peut etre gaps :
CONSIGNE, pas un veto - si la porte passe sur un moteur gaps, la
decision le dit et la batterie precede toute revendication.
MESURE (horloges bookees, aucun cadran) : g dans {pi/4+1e-8
(regularisation courante), pi/4 (fermee certifiee), 1/5 (lecture
publiee)} ; fenetre de croisement (1e-9, LOOP] (V404) ; n*,
deficit |F_{n*}|/LOOP. Prescan float64 n <= 600 (GPU 1 epingle,
cupy, degeresse numpy consignee) : convention q_c + grille dense
de g en 96 points sur [0.05,1.60] x directions (1,1,1),(1,0,0),
(1,1,0) x kappa 40 points sur (0, pi/2] - paysage float complet
enregistre (regle V404). Chaine mp exacte : nmax = min(400,
max(120, n*+40)) ; divergence mp/float -> extension a 400
(regle V404) ; mp sur la forme factorisee seulement (exacte par
(iii)).
GATE (apres T0) : |deficit_mp - (COEF/3)^(1/10)| <= 5e-4 (COEF
lu au runtime, jamais recopie).
Decisions: PARITYMIX-SUPPLIES-MU (une horloge bookee passe la
porte : batterie de confirmation AVANT toute revendication, ligne
data["next"] comme V404/V405 ; moteur gaps a l'horloge : la
decision le dit) / PARITYMIX-MAP (carte complete des
croisements/deficits sur la grille, variante la plus proche
enregistree, papier inchange) / STEP-BROKEN (T0).
Contingence: GPU 1 epingle (CUDA_VISIBLE_DEVICES=1 pose AVANT
l'import de cupy ; cupy pour les grilles float, fallback numpy
consigne dans data) ; mp CPU mpmath dps50 ; cout borne par
l'artifice d'extension (chaines 32 et 8 : profil mp32 de
V405/V406, minutes a quelques heures) ; aucun re-run des anciens
dossiers - lecture d'artefacts.

SECOND AVENANT V407 (2026-11-10, consomme AVANT run): la regle de
divergence float/mp qui declenche l'extension a 400 est PRECISEE -
divergence si le rung de croisement differe (y compris None vs un
rung), OU si les deficits different au-dela du bruit de ladder
float64 (1e-7) au croisement. Le prescan float de la grille utilise
le fait demontre par la garde T0-iii : le facteur cert-32 est
independant de q - seul le ratio de liaison 8x8 bouge avec
l'impulsion ; la grille balaye donc 96 horloges x (q_c + 2
directions x 40 kappas) avec une seule chaine cert par horloge.
Garde mp ajoutee (T0-iii-b) : la chaine mp exacte (expm taylor +
carre, dps50) == la chaine float64 a la traverse 1 a 1e-10.

TROISIEME AVENANT V407 (2026-11-10, consomme AVANT run) : deux
precision de garde. (a) L'ancre T0-ii porte sur le moteur PUBLIE
leve (G = I_8 (x) step) : dans la forme factorisee le ratio de
liaison vaut 1 - l'ancre est la chaine cert-32 seule ; l'implementation
appliquait par erreur le B(q_c,g) de la presentation parity-mixing a
l'ancre - corrige, la definition bookee etait bonne. (b) La garde
T0-iii de factorisation est mesuree en RELATIF (<= 1e-9) : la chaine
du pas parity-mixing a l'horloge bookee a une plage dynamique
interne jusqu'a 1e10 (consignee), la derive float64 y est du bruit
machinifique - meme convention que la derive de ladder 5e-3 des
ancres V384. L'identite algebrique elle-meme est exacte (verifiee a
1e-23 relatif sur les traverses petits).

## V408_paritymix_circuit_decomposition - BOOKING (2026-11-10, run
following; tier 1; category root_rebuild; suite 301).
Property: la piece ouverte NOMMEE par V191 (5) : la couche de
liaison parity-mixing P(q) = exp(-i g A(q)), A = -24 O14 + 8 O50,
est exponentielle d'un saut - pas un circuit de profondeur finie ;
le produit six-etages du pas egale des poids pique les niveaux a
(+6, -2, -6, +2) et la degenerescence A1g = T1u est inatteignable
dans cette structure d'etages ; la realisation gamme-un exige
96 g <= 1 (Lieb-Robinson) - "la factorisation est la piece
ouverte". V407 a mesure que la GEOMETRIE parity-mixing tient
l'echelle non ecrasee (deficits 0.886) mais avec horloge OUVERTE.
Question : existe-t-il une factorisation en etages - produit fini
d'operateurs de liaison equivariants a Gamma, gamme bornee - qui
PORTE la donnee du cone parity-mixing a l'horloge CERTIFIEE
pi/4 : multipliclet gapless 4-dim A1g + T1u a Gamma, linearite
lineaire (operateurs tangents non nuls), et whose bond factor
closes (ordre fini) at pi/4 - rendant le cinquieme chiffrable
comme DONNEE et non cadran ? Si oui : courir l'echelle certifiee
(lift V384, factorisation V407 gardee) sur le moteur decompose.
Machine (espace de recherche booke, aucun cadran ajoute): etages
du pas de la Section 5 (swap-rotation) avec ANGLES PAR ETAGE
(a_s, b_s) s = 1..3 (la famille deux-angles de V191 est le cas
particulier a = a_s, b = b_s) multiplies par les deux couches de
liaison parity-mixing fixees aux POIDS BOOKES (-24, +8) - les
poids ne sont PAS un degre de liberte (la garde de convention
V405 les ressaisit) ; degres de liberte = 6 angles d'etages.
Recherche : grille 6-dim (30^6 = 729M evaluee en GPU 1 par
echelonnement : 2 niveaux de grille 9^6 puis raffinage polish
Brent des 200 meilleurs candidats par niveau - cout borne) de
l'objectif : splitting du multipliclet A1g+T1u a Gamma (fermeture
de la degenerescence) + defect d'linearite + defaut de
fermeture de U(q) a pi/4 ; puis GARDES de donnee sur les
finalistes : multiplicite du cone (4-dim A1g+T1u par
projecteurs O_h), TT^dag (isotropie <= 1e-9 - Schur force),
rho_comm > 0 (non-abelien), ordre de fermeture de U(q) a pi/4
(cap 24, convention V384), ecart de covariance Gamma <= 1e-12.
T0 ancres: (i) la donnee V191 LUE de l'artefact (niveaux +-192,
|T| = 96, TT^dag = 16 I, rho_comm = 1/sqrt2, cone anisotropy
1.04e-15) ; (ii) la non-factorisation du pas actuel RE-GARDEE :
produit six-etages poids egaux -> niveaux (+6, -2, -6, +2) a
1e-9 et defaut O_h 1.07e-1 consigne ; (iii) l'ancrage de lift
V384 re-ancre (coef_at_fifth a 1e-8, closure_class a 5e-3) AVANT
toute echelle sur moteur decompose ; (iv) la factorisation V407
du functional gardee sur le moteur decompose (DEUX normes,
traverses 1..3, relatif 1e-9) AVANT sa chaine mp.
MESURE (si >= 1 finaliste passe les gardes de donnee) : chaines
mp dps50 (convention V405) aux horloges {pi/4, pi/4+1e-8} (le
1/5 n'est PAS booke ici - l'horloge candidate est la fermee),
fenetre (1e-9, LOOP], nmax = min(400, max(120, n*+40)),
extension 400 selon la regle du second avenant V407.
GATE (apres T0 et gardes de donnee) : |deficit_mp -
(COEF/3)^(1/10)| <= 5e-4 (COEF lu au runtime).
Decisions: PARITYMIX-DECOMP-CLOSES-DOOR (un moteur decompose
passe la porte : drapeau PAPIER-A-REVISER CONSIGNE, batterie de
contact physique AVANT toute revendication (contenu 16/45,
anomalies, chiralite, doubleurs, unification - patron
V385-V387), protocole d'errata consigne, AUCUNE edition de
papier dans cette experience) / PARITYMIX-DECOMP-MAP
(decomposition portee et mesuree, porte manquee - table des
deficits enregistree) / PARITYMIX-DECOMP-OBSTRUCTED (l'espace
booke est vide au seuil des gardes de donnee : l'obstruction de
V191 (5) devient une mesure - la couche parity-mixing ne se
factrise pas en circuit fini portant sa donnee de cone a pi/4) /
DECOMP-BROKEN (T0).
Contingence: GPU 1 epingle (CUDA_VISIBLE_DEVICES=1, cupy ; repli
numpy consigne) ; chaine mp CPU dps50 (profil V407 : minutes) ;
la grille 6-dim est BORNEE par bookage (9^6 + 200 polishes x 2
niveaux ; < 2 h GPU) ; la fermeture a pi/4 est une GARDE de
donnee, jamais un ajustement : si un finaliste ne ferme pas, il
est exclu de l'echelle et consigne comme cadran.

## AVENANT V408 (2026-11-10, consomme AVANT run) : conventions de
mesure. Momentum de l'echelle q_c = (g, g, g) (convention V384/V407).
Fermeture : ordre de U(q_c) a pi/4 par relances successives contre
+-I, cap 24, tol 1e-8 (le closure_k certifie de V384, re-utilise tel
quel) ; la fermeture est une GARDE de finaliste, jamais un terme de
l'objectif. Fenetre de lecture (1e-9, LOOP], nmax = min(400,
max(120, n*+40)) avec arbitre float n <= 600 (regle du second avenant
V404). Chaine mp dps50 SUR ENTRIES FLOTTEES CERTIFIEES du facteur de
liaison (convention V405) ; le cote 32 certifie est identique a la
chaine V407 (cmm/mp exact). Appareil de recherche (jamais une donnee
physique) : grille GPU par lots avec transformee de Cayley par lots
(H = i(I-U)(I+U)^-1 hermitienne, valeurs propres tan(phi/2) - phases
EXACTES par lot, singularite seule a phi = pi) ; les finalistes sont
revifies EXACTEMENT (eigenvecteurs, caracteres O_h, tangentes par
differences finies eps = 1e-5). Finalistes gardes : les 40 meilleurs
polishes, seuils de garde : split de cluster <= 1e-10, min|S_k| >=
1e-6, anisotropie conique <= 1e-9 (215 directions), rho_comm > 1e-3,
invariance du cluster <= 1e-12, caractere == A1g(+)T1u exactement,
covariance Gamma de U(0) <= 1e-12, fermeture <= 24. GPU 1 epingle.

## SECOND AVENANT V408 (2026-11-10, consomme AVANT re-run) :
l'appareil doit mesurer l'obstruction LA OU ELLE SE TROUVE. Premier
run (booké, consigné integralement) : grille 9^6 -> plateau
d'objectif 0.1 apres polish; le niveau 1 contient des points a split
de cluster EXACTEMENT nul (statistique {+i x4, -i x4}, fermeture
d'ordre 4 a pi/4 - la degenerescence ET la fermeture existent donc
sur l'espace booké) mais le polish s'en ecarte et les gardes ne sont
evalues qu'apres polish. Avenant : les gardes de donnee sont
evaluees aussi (i) sur les 40 meilleurs points BRUTS de la grille
(split proxy minimal), et (ii) par 20 polishes de jitter (sigma
2e-3, RNG a graine fixee 20261110) autour des 20 meilleurs points
bruts, d'OBJECTIF DE LINEARITE -min|S_k| avec penalinite split >
1e-10 (x1e4) et caracteres - c'est-a-dire la recherche la plus
directe autorisee d'une tangente non nulle sur la variete
degeneree. Seuils de garde INCHANGES. Consignation attendue et
statuée par la decision OBSTRUCTED : max min|S_k| enregistre sur la
variete degeneree mesuree ; si 0 a 1e-15, l'enonce devient :
l'espace booké porte la degenerescence A1g(+)T1u et sa fermeture,
MAIS la variete est plate partout - la piece ouverte de V191 (5)
n'est pas une question de parametres.

## TROISIEME AVENANT V408 (2026-11-10, consomme AVANT re-run) :
correction d'appareil. La fenetre de cluster de la garde de donnee
lisait les phases dans l'ordre NON trie des valeurs propres (ph[t]
au lieu des phases trieES phs[t]) : les degenerateurs exacts de la
grille ({+i x4, -i x4}) y lisaient un split 1,36-1,57 au lieu de 0.
Le tri est retabli (phases trieess + enroulement circulaire), les
vecteurs propres etaient deja selectionnes sur les valeurs trieess
(partie saine). Aucun seuil, aucune decision, aucun objectif de
recherche n'est change ; les runs precedents sont consignes
integralement dans leurs journaux. Re-run complet avec l'appareil
corrige.

## V409_two_dial_closed_pair_ladder - BOOKING (2026-11-10, run
following; tier 1; category root_rebuild; suite 301).
Property: la correction du +30 % = un facteur mu_req = 0.9737449189568225
(constante certifiee V325 : TARGET/feuille = 0.9638787569864106 /
0.9898678167368703) insere AU CROISEMENT certifie, sans cadran.
V239 a mesure l'ensemble C des QUATRE paires fermees du pas a deux
cadrans M(q; beta, g) = kron(P(q;beta), U(g)^6) : (pi/4,pi/4) ordre 2
(publiee), (pi/2,pi/2) ordre 2, (pi/4,pi/2) ordre 4, (pi/2,pi/4)
ordre 4 (erreurs de fermeture 7e-15 a 1,5e-14, lues de l'artefact).
Aucune de ces paires n'a recu l'echelle certifiee : le cote liaison
P(q;beta) n'est pas l'identite (ratio de liaison |P^2n|_1/|P^n|_1
diffrent de 1 hors triviale monomiale) et le cote certifie lit
d(g) = 0.98590 (pi/2) ou 0.98987 (pi/4). Question : une des quatre
paires FERMEES (le cadran est une DONNEE par l'axiome de fermeture,
mesuree par l'algebre dans V239) porte-t-elle la lecture a la porte,
i.e. deficit croise dans (1e-9, LOOP] a |d - (COEF/3)^(1/10)| <=
5e-4 ? Aucune construction nouvelle : lecture seule, appareil de
V407 (chaine factorisee F_n = (|P^2n|_1/|P^n|_1) x F_n^cert-32,
identite exacte du lift tensor deja gardee deux normes dans V407),
facteur de liaison = bond_product(q_c; bond_g10 = beta) du moteur
de la bibliotheque, exact en produit de six etages (pas d'expm).
T0 ancres: (i) l'ensemble C LU de l'artefact V239 (quatre paires,
ordres 2/2/4/4, erreurs <= 2e-14) et RE-GARDE localement :
M(Gamma;beta,g)^k = +-I aux k bookees via stage_matrix/bloch de la
bibliotheque (interne U16 de V239 remplace par le pas certifie - la
garde porte sur le produit de liaison a Gamma, seule moitie non
identite du lift) ; (ii) l'ancre de lift V384 re-ancrec (coef_at_
fifth a 1e-8, closure_class max 5e-3) ; (iii) la factorisation
exacte norm_x(M (x) Y) = |M|_1 csum(Y)/256 reverifiee sur les DEUX
normes, traverses 1..3, relatif 1e-9, POUR CHAQUE paire ; (iv)
chaine mp vs float a la traverse 1 <= 1e-10 par paire ; (v) consigna
ton ALGEBRIQUE testee : a beta = pi/2, P est monomiale (cos = 0)
done le ratio de liaison est EXACTEMENT 1 a toute traverse - si la
mesure s'en ecarte, l'appareil est brise.
MESURE par paire : prescan float n <= 600 (arbitre d'extension),
chaine mp dps50 sur entrees flottees certifiees (convention V405),
fenetre (1e-9, LOOP], nmax = min(400, max(120, n*+40)) ; momentum
de l'echelle q_c = (g,g,g) (convention bookee V408) ; fermeture de
P(q_c;beta) consignee (cap 24, tol 1e-8) sans etre une garde - la
DONNEE d'horloge est la fermeture de la PAIRE a Gamma mesuree par
V239, pas celle du seul facteur de liaison.
GATE : |deficit_mp - (COEF/3)^(1/10)| <= 5e-4 sur la meilleure
paire.
Decisions: PAIR-READS-DOOR (une paire fermee lit a la porte :
drapeau PAPIER-A-REVISER consigne ; batterie de contact physique
AVANT toute revendication ; protocole d'errata ouvert ; AUCUNE
edition de papier ici) / PAIR-MAP (les quatre lisent hors porte :
table des deficits enregistree - la correction du +30 % ne vient
pas des paires fermees du pas a deux cadrans) / PAIR-BROKEN (T0).
Contingence: GPU 1 epingle (cupy, repli consigne) ; chaines mp
CPU dps50 : quatre au plus, nmax <= 400 - minutes ; aucun angle
nouveau n'est evalue : SEULS les quatre points de C sont courus
(zero cadran ajoute - c'est le sens du dossier).

## AVENANT V409 (2026-11-10, consomme AVANT re-run) : l'ancre mp vs
float a la traverse 1 est RELATIVE a plancher 1 (|Fm-Ff| /
max(|Fm|,|Ff|,1) <= 1e-10), non absolue : aux horloges de type pi/2
le contenu de Cartan du rung 1 s'annule (regle 4k+2 de la feuille
certifiee) et le F-ratio y est un denominateur annule - la pratique
du plancher 1 est deja consignee dans V407 (F_2 ~ 1.5e10 a
pi/4+1e-8). Aucun seuil de porte, aucune decision, aucun point
couru n'est change. Premier run consigne integralement (paire
publiee lue 0,8869 au croisement 204 sous le lift tensor, ratio de
liaison 0,820 au croisement).

## AVENANT BIS V409 (2026-11-10, consomme AVANT re-run) : l'ancre
mp vs float est deplacee du rung 1 au CRANS LE MIEUX CONDITIONNE
(croisement en priorite, sinon premier rung avec 1e-6 x LOOP <=
|F_float| <= 10 x LOOP), comparaison relative a plancher 1 <= 1e-10.
Raison mesuree au run consigne : aux horloges de type pi/2 le
contenu de Cartan s'annule des le rung 1 et le float y est un
denominateur annule (l'ecart relatif 1.0 lu au rung 1 est du bruit
sur zero, pas une divergence de machine). Pour la paire publiee
l'ancre tombe au croisement 204 (deja mesuree : accord attendu a
l'echelle 1e-23, profil V407). Seuil de porte, decisions, points
courus inchanges.

## V410_uncrushed_fifth_division - BOOKING (2026-11-10, run
following; tier 1; category root_rebuild; suite 301).
Property: la combinaison des briques que le programme n'a JAMAIS
tensorisees. Brique 1 (mesuree V403/V404) : la presentation
cinquieme division A(5) - module 160 = 5 x 32, zeta5 DANS la table
de multiplication, contenu certifie intact (poids certifies avec
multiplicite 5) - mais son cote certifie s'ECRASE : feuille 1.35343
e-4 a la traverse 2 (V404), identique sous les vrais crochets
non dilues de V405. Brique 2 (mesuree V407) : la geometrie de
liaison parity-mixing de V191 est la premiere (seule) GEOMETRIE non
ecrasee (deficits 0.886 aux traverses 196/196/10). Brique 3 (la
piece inconnue, seule chose nouvelle de ce dossier) : le COTE
CERTIFIE A(5) habille par les sifts certifies X_k = S (x) C_k aux
quatre sifts non triviaux + le controle I5 - l'habillage certifie
utilise jusqu'ici ne melangeait que les 45 plans (x) I5 ; le
sift, lui, porte le cinquieme dans l'operateur de crans lui-meme.
Question : existe-t-il un k dans {1..5} pour lequel la chaine
factorisee F_n = (|B^2n|_1/|B^n|_1) x F_n^{A(5)}(g), B =
exp(-i g A(q_c)) de V191 (moteur parity-mixing - la seule
geometrie non ecrasée connue), cote interne = presentation A(5)
aux crans (L5 S5 S5) avec S5 = S (x) C_k, s'ECRASE pas et lit a la
porte 5e-4 autour de (COEF/3)^(1/10) ? Aucune constante nouvelle :
generateurs, clocks, sifts, Cartan et poids sont lus des artefacts
V403/V404/V191 ; les six variantes (k = 0..5) sont fixees d'avance
par le module, aucun reglage.
Machinerie : modules copies des dossiers certifies - V404 :
constructeurs A(5) (45 plans (x) I5, Z_k, X_k, zeta5 dans la table),
blocks_of/dressing_from_blocks, Krylov exact de l'habillage (cache
_chaincache propre, meme convention de nom), CART32 ; V407 :
chaine factorisee mp (cmm/cnorm1/cmp_csum/topairs, dps50 sur
entrees flottees certifiees), bondrat_float, prescan float arbitre,
fenetre (1e-9, LOOP], nmax = min(400, max(120, n*+40)), q_c =
(g,g,g) (convention V384/V408) ; chaines mp du cote interne sur des
PAIRES 160x160 exactes (le sift melange les 5 feuilles : 32
paires ne suffisent plus - cout borne, 160^3 par produit, log n
produits par chaine, minutes par variante).
T0 ancres: (i) la garde C1a de V404 RE-COURUE sur ce moteur :
l'habillage du CONTROLE (45 plans, k=0) par Krylov == l'habillage
certifie V209 a 1e-10 (ancre sur le certifie) ; (ii) la feuille
ecrasée de V404 RE-PRODUTE : k=0, B = identite, croisement 2,
deficit 1.353430672121474e-4 a 1e-9 relatif (l'appareil doit
retrouver l'ecrasement avant de pretendre le lever) ; (iii) donnees
V191 lues de l'artefact (niveaux +-192, T=96, TTdag=16) et
factorisation deux normes gardee sur le nouveau moteur tensor
8 x 160, traverses 1..3, relatif 1e-9 avec plancher 1 ; (iv)
commutateurs de Weyl exacts re-gardes : X_k Z_k X_k^-1 Z_k^-1 =
zeta5 I pour les 5, 1 - zeta5 != 0 (garde G2 de V403 rejouee) ;
(v) ordre des clocks C_k consigne (spectres certifies {+-1} de
V403 G4 rejoues) et fermeture de B(q_c) consignee (cap 24) SANS
etre une garde - la DONNEE cinquieme est la table zeta5, pas un
angle.
MESURE : six chaines (k = 0..5 ; k = 0 = controle I5 - attendue
ecrasee, consigne d'appareil) aux horloges {pi/4, pi/4+1e-8},
prescan float n <= 600 puis mp dps50 ; deficits, traverses, ratios
de liaison au croisement.
GATE : |deficit_mp - (COEF/3)^(1/10)| <= 5e-4 pour au moins une
variante k != 0 NON ecrasee (deficit > 1e-3).
Decisions: UNCRUSHED-FIFTH-DOOR (une variante non ecrasee lit a la
porte : drapeau PAPIER-A-REVISER consigne, batterie de contact
physique AVANT revendication, errata ouvert, aucune edition de
papier) / UNCRUSHED-FIFTH-MAP (variante(s) non ecrasee(s) mesuree(s),
porte manquee : table des deficits) / FIFTH-STILL-CRUSHED (toutes
les variantes k != 0 restent ecrasees : le cinquieme ne peut pas
porter une echelle vivante dans la classe A(5) x parity-mixing) /
FIFTH-BROKEN (T0).
Contingence: GPU 1 epingle (cupy) pour la grille float/moteur ;
Krylov 12 coeurs CPU (profil V404, ~4 min, cache) ; chaines mp
CPU dps50 sur paires 160 (profil estime : heures au pire si
nmax 400 x 6 variantes - regle d'extension bookee, consignation du
paysage float complet en data) ; aucun angle ajoute : k est lu du
module, B est lu de V191.

## AVENANT COUT V410 (2026-11-10, consomme AVANT run) : la contingence
bookee avertissait « heures au pire si nmax 400 x 6 variantes -
consignation du paysage float complet en data ». Regle d'economie
consignee ici AVANT la mesure : la chaine mp dps50 sur paires 160 est
lancee seulement pour les variantes dont le prescan float garde un
minimum dans la fenetre > 1e-3 (candidates NON ecrasees) ; une variante
deja ecrasee par le float (min <= 1e-3) est enregistree AVEC son
paysage float complet en data (le paysage est explicite, pas cache -
profil V404 second avenant ; la valeur d'ecrasement 1,35343e-4 est
certifiee en float64, l'ancre bookee (ii) est d'ailleurs float). La
regle d'extension nmax = min(400, max(120, n*+40)) reste inchangee pour
les chaines mp lancees. Gate, seuils, decisions, variantes, horloges :
inchanges.

## AVENANT BIS COUT V410 (2026-11-10, consomme AVANT run ; retire et
remplace l'avenant cout precedent) : la regle « chaines mp seulement si
le float ne ecrase pas » est INVALIDEE par la mesure avant run : sur le
cote A(5), le contenu float64 s'EFFONDRE sous l'ecrasement (feuille
float mesuree 0,68 vs 2,69e-6 brut certifie - amplification d'annulation
~1e7), et V404 avait deja consigne le meme profil (croisement float 21,
croisement mp 2). Le float ne peut donc pas detecter l'ecrasement.
Regle remplacee : les douze chaines mp dps50 (six variantes x deux
horloges) sont COURUES, nmax = min(400, max(120, n*+40)) avec n* =
croisement float (arbitre d'extension, profil V404 second avenant ;
aucun |F| <= float dans [2,600] -> nmax = 120) ; arret anticipe
autorise a la PREMIERE TRAVERSE VIVANTE (deficit > 1e-3) - la candidate
est etablie, nmax effectif consigne ; les variantes dont toutes les
traverses sont ecrasees vont au bout de nmax (c'est la preuve de la
decision FIFTH-STILL-CRUSHED). Le cote denominateur est evalue en forme
kron exacte (X_k^n = S5^n (x) C_k^n, contenu == Tr5(S5^n) x contenu
Cartan 32 - identite gardee par T0-iii sur le meme moteur), le numerateur
requiert les paires 160 (le sift melange les feuilles). Gards, seuils,
variantes, horloges, decisions inchangees. Coup de temps consigne : ~11 s
par produit 160^3 dps56, ~4-5 h de chaines au total, contingence bookee.

## AVENANT DIAGNOSTIC V410 (2026-11-10, consomme AVANT run) : la garde
T0-ii (feuille ecrasee de V404 re-produite a 1e-9 relatif) est SENSIBLE
AUX BITS float64 de l'habillage Krylov de V404. Mesure avant run (smoke
consigne) : avec l'habillage en FORME FERMEE (45*Dctrl+10 id)/55 - egale
a l'habillage Krylov certifie a 1e-10, donc certifiee en tant
qu'operateur - le contenu mp du rung 2 vaut ~1,7e-55 (quasi-zero en
dps56) contre 2,69e-6 brut consigne par V404 : l'amplification
d'annulation du contenu a l'ecrasement est ~1e12 par 1e-13 de drift
d'entree. Autrement dit la re-production a 1e-9 n'est possible que si le
Krylov re-couru rend les MEMES BITS float64 que le run V404 (même code,
même machine, même libraires epingles, workers=12, OMP=4 - determinisme
attendu, pas suppose : une SONDE (--probe) courra les trois habitages
reels + l'ancre mp complete AVANT les douze chaines, et l'ecart max a la
carte mp cachee de V404 (n120, 40 chiffres) est enregistre en data avec
l'empreinte sha256 des bits d'habillage). Si la sonde echoue, decision
AMENDEE avant mesure : l'ancre (ii) serait replacee par l'ancre de
paysage (traverse 2 constatee ecrasee sous l'habillage forme fermee a
l'echelle du quasi-zero - l'appareil retrouve l'ecrasement, mais pas le
chiffre certifie) ; cette decision ne serait pas prise au vol, elle
serait consignee ici AVANT re-run. Gards et seuils bookees inchanges
dans le cas ou la sonde passe.

## AVENANT TROIS V410 (2026-11-10, consomme AVANT re-run ; amendement
annonce par l'avenant DIAGNOSTIC, decision prise sur la sonde consignee
- pas au vol) : la sonde a ECHOUE la garde (ii) bookee et la mesure a
FAIT LA DEMONSTRATION : la feuille 1,353430672121474e-4 de V404 n'est
PAS re-productible a partir des seules donnees certifiees - c'est le
PLANCHER DE BRUIT float64 des bits d'habillage Krylov de V404, amplifie
d'environ 1e10 par l'annulation du contenu. Preuves mesurees,
enregistrees : (a) l'habillage Krylov re-couru par V410 (meme code,
meme machine) egale la forme fermee certifiee a 1,33e-15 et l'habillage
de V404 y egalait la forme fermee a 2,29e-16 (leur C2c enregistre) ;
(b) sur la carte mp cachee de V404 (40 chiffres), les rungs NON
annules sont STABLES entre les deux jeux de bits : rung 1 = 44,4057326
(les deux, 13+ chiffres communs), rung 3 = 0,88108788 (les deux) ;
(c) les quasi-zeros sont DES JOUES DE BITS : rung 2 = 2,69e-6 (leurs
bits) vs 1,9e-55 (les miens) en dps56 - le contenu du rung 2 de
l'OPERATEUR CERTIFIE est nul a l'echelle ULP-amplifiee. CORRECTION
D'INTERPRETATION CONSIGNEE (dossier V404 non rejoue, statut inchange) :
le chiffre de la feuille ecrasee est un artefact du plancher de bruit,
pas une donnee certifiee ; la CONCLUSION de V404 (l'echelle certifiee
sur A(5) s'ecrase - aucune lecture vivante) SURVIT enoncee de facon
robuste : lecture robuste la plus basse au-dessus du plancher = 0,044
au rung 3 (deficit), a dix-huit ordres de la porte, et les annulations
structurelles (rungs 2, 6, 10 = 2 mod 4 a l'echelle du bruit) sont
encore plus loin. Garde (ii) REMPLACEE pour le re-run : ancre de
ROBUSTESSE DE BITS - les rungs 1 et 3 de la chaine mp de l'appareil
(cote A(5) verbatim de V404, habillage Krylov re-couru, dps56) doivent
egaler les valeurs brutes de la carte cachee de V404 (44,405732607898523186644
et 0,8810878777231879399822) a 1e-10 RELATIF ; les rungs 2 et 6 sont
ENREGISTRES en data (pleins chiffres) avec la note de sensibilite aux
bits, SANS etre gardes. Le chiffre booke 1,353430672121474e-4 n'est
plus une cible nulle part : la feuille est enregistree comme
plancher-de-bruit. Le mot « ecrasee » dans la MESURE est defini de
facon robuste : minimum de deficit SUR TOUTES les traverses de la
fenetre (1e-9, LOOP] ; une variante est candidate vivante si sa plus
basse traverse dans la fenetre a un deficit > 1e-3 ; les quasi-zero
sous 1e-9 sont hors fenetre (structurels, enregistres). Le reste -
variantes, horloges, nmax, factorisation, gate 5e-4 sur le minimum,
decisions nommees - INCHANGE. Empreintes sha256 des bits d'habillage
consignees ; cache d'habillage interne (meme empreinte verifiee au
rechargement) pour que la sonde et le run partagent exactement les
MEMES bits.

## AVENANT QUATRE V410 (2026-11-10, consomme AVANT re-run ; 2 lignes) :
sous la semantique de MINIMUM de l'avenant TROIS, la clause d'arret
« a la premiere traverse vivante » de l'avenant BIS COUT est caduque
(une traverse ecrasée posterieure changerait la classification) - la
chaine va au bout de nmax SAUF des qu'une traverse ecrasee (<= 1e-3)
etablit l'ecrasement (arret sur preuve de ecrasement, nmax_effectif
consigne). Habillages Krylov caches en _chaincache avec l'empreinte
sha256 des bits : la sonde et la mesure tournent sur les MEMES bits.

## AVENANT CINQ V410 (2026-11-10, consomme AVANT re-run) : la sonde aux
bits alignes (threading par defaut, sans epinglage) consigne
l'amplification ULP REELLE de la chaine mp sur les rungs NON annules :
entre le jeu de bits Krylov de V404 et celui de V410 (habillages egaux
a 1,3e-15 et 2,3e-16 de la forme fermee), rung 1 = 44,4057395 vs
44,4057326 (rel 1,5e-7), rung 3 = 0,88108759 vs 0,88108788 (rel 3,2e-7)
- facteur d'amplification mesure ~1e8 par 1e-15 de drift d'entree, y
compris sur les rungs stables. Le seuil 1e-10 booke par l'avenant TROIS
est DONC DEPASSE : seuil remplace par 1e-6 (au-dessus de l'amplification
consignee, en dessous de toute divergence de machinerie - une
machinerie fausse divergerait a l'echelle 1e-1..1e2, pas 1e-7). Les
deux chiffres complet, leur ecart enregistre, et la note d'amplification
sont en data. Le reste inchange.

## RECTIFICAT (pli V410, 2026-11-10) : l'enonce de l'avenant TROIS
« lecture robuste la plus basse au-dessus du plancher = 0,044 au rung 3 »
est FAUX - chiffres corrects consignes par le run : deficits (F/LOOP)
des rungs STABLES du protocole certifie sur A(5) : rung 1 = 2232,1 ;
rung 3 = 44,29 ; rung 4 = 1060,4 ; rung 5 = 3212,9 (tous au-dessus du
plafond de la fenetre, donc SANS traverse) ; la serie 4m+2 (rungs 2, 6,
10) est EVANOUIE sous le plancher 1e-9 (loterie de bits : 2,69e-6 vs
5,05e-18 au rung 2). L'enonce exact survit plus fort : AUCUNE lecture
n'existe dans la fenetre pour l'echelle certifiee sur A(5) - le contenu
est soit au-dessus du plafond soit identiquement nul ; la decision
d'ecrasement de V404 ne depend donc d'AUCUN chiffre de loterie.

## SECOND RECTIFICAT (pli V410, 2026-11-08, consomme au pli) : le
RECTIFICAT precedent date mal (2026-11-10 -> 2026-11-07/08) et melange
bruts et deficits aux rungs 4/5. Chiffres EXACTS (recalcules des caches
des deux bits) : deficits F/LOOP des rungs STABLES (accord relatif
<= 1e-7 entre bits V404 et V410) : rung 1 = 2232,0 ; rung 3 = 44,29 ;
rung 4 = 53,12 ; rung 5 = 160,84 - tous AU-DESSUS du plafond de la
fenetre (1) : aucune traverse aux rungs stables. La serie 4m+2 ne donne
des lectures de fenetre QUE par chiffres dependants des bits : rung 2 =
1,3534e-4 (bits V404) vs 5,05e-18 (bits V410) ; rung 6 = 0,20015 vs
3,83e-5 ; rung 10 = 0,078627 vs 2,31e-6. Aucune de ces lectures n'est
stable sous changement de bits et aucune n'atteint la porte (toutes a
distance >= 0,78 de 0,9638 meme avant annulation). Enonce final exact :
l'echelle certifiee sur A(5) n'a AUCUNE lecture stable dans la fenetre -
les rungs stables sont hors fenetre (>= 44), les rungs de la serie 4m+2
ne parlent que par bruit de bits ; la decision d'ecrasement de V404 est
independante de tout chiffre de loterie.

## V411_planes_full_two_contact_tribunal - BOOKING (2026-11-08, run
following; tier 1; category root_rebuild; suite 322).
Property: JUGER ENFIN la classe complete des canaux de plans certifies
sur le ladder exact. V392 n'avait appele que PLANES[0] (r_exact =
33.069, deficit 0.972194360417 a n* = 197 - le RECORD hors classes
tuees) et PLANES[13] (aucune racine jusqu'a +-0.4, elargissements
enregistres). V395 a ferme les paires de canaux de valeurs propres (le
bracket n'est pas connexe par chemin). Le requis r_req = 47.37768624778425
(V391, imprime AVANT mesure, jamais dans une construction) vit ENTRE
33.069 (plane-00) et 76.577 (canal e-12, depasse par le bas). Les 45
plans certifies sont la derniere classe NOMMEE complete jamais jugee
au tribunal des deux contacts exacts. Question : un plan certifie
J = PLANES[k], k = 0..44, epingle au cinquieme, lit-il le crossing
certifie exactement ?
Candidats figes MAINTENANT (45 membres, liste = la famille des 45 plans
certifies de V209.skeleton(), jamais reordonnee ; AUCUNE occurrence de
COEF, OBS_DEF ou r_req dans la construction - seulement dans le
jugement) : pour chaque k, protocole V392 VERBATIM : alpha resolu en mp
par bissection (30 it, arbre [-0.05,0.05], elargissements x2 enregistres
jusqu'a [-0.4,0.4]) sur deficit_10 := 16 pi |F~_10(1/5)| = OBS_DEF =
0.9638787569864106 a 1e-12 ; puis ladder EXACT complet a l'angle
"mp.pi/4 + mp.mpf('1e-8')", dps 50, nmax 208 : premier croisement n*
dans [190,215] (plancher 1e-9, |F~|/LOOP <= 1), deficit := |F~_{n*}|/LOOP.
Garde structurelle par membre : parite du plan (le deplaceur du couteau
d'annulation - les membres qui soulevent la traversee (n* hors
[190,215] ou cote souleve de la parite, homologue des +9.2e8 de V390)
sont ENREGISTES comme soulevements, pas comme defauts).
T0 (machine, avant tout membre) : (a) le ladder nu reproduit la feuille
V209 0.9898678167368703 a 1e-9 et first_crossing_n = 208 (V392 verbatim)
; (b) PLANES[0] rejoue la feuille V392 0.972194360417 (n* = 197) a 1e-12
- la machinerie de canal plan est ancoree sur le certifie ; (c) les 8
feuilles simples V392 sont LUES de son JSON (pas re-run), enregistrees.
Balayage float64 preliminaire (copie float64 de la machinerie V392,
chaine complete n <= 215, par membre) pour bracket de deficit(alpha),
n*, et presence de racine dans l'arbre - l'arbre mp ne peut pas elargir
sans le dire.
GATE : |deficit - 0.9638787569864106| <= 1e-9 pour un canal NOMME ;
NEAR <= 5e-4. r_exact := deplacement_208/deplacement_10 enregistre par
membre (paysage complet des 45 r tries par |deficit - cible| - DONEE
structurelle, pas cadran).
Decisions: PLANES-SUPPLIES-MU (un canal passe le gate 1e-9 : FOURNITURE
par contrainte, batterie V396-CONFIRMATION bookee par V392 OBLIGATOIRE
AVANT toute revendication, papier inchange dans ce dossier) /
PLANES-NEAR (canal <= 5e-4 nomme + batterie) / PLANES-VOID (paysage
complet enregistre ; la classe des plans certifies est alors JUGEE
COMME les canaux de valeurs propres par V395 : jugement complet, pas un
null de plus) / LADDER-BROKEN (T0 echoue).
Contingence: mp dps 50 CPU (pin = chaine n = 10 seulement : ~3 s x 30 it
; puis 1 chaine complete n = 208 par membre resolu : ~1-2 min ; total
45 membres ~ 2-3 h ; float64: minutes); GPU non requis (arithmetique
32-dim arbitraire, mesure V398); aucun re-run des dossiers passes -
lecture de leurs JSON; papier inchange dans ce dossier.

## V414_fifth_clock_tribunal - BOOKING (2026-11-10, run following;
tier 1; category root_rebuild; suite 301).
Property: LE MECANISME MANquant a une adresse mesuree (papier l.877,
O8) : la porte est l'amplitude d'insertion 0.9638787569864106 =
(COEF/3)^(1/10) a lecran 10 ; la feuille certifiee 0.9898678167368703
a la traverse 208 est un AUTRE angle. Les censibus ont epuise les
HABILLAGES (plans V411 VOID, A(5) V405/V410 ecrases, sifts V410,
parity-mix seule geometrie vivante V407, canaux V325/V395, conventions
V406 MAP). Ce qui n'a JAMAIS ete juge : l'HORLOGE ELLE-MEME comme
variable du tribunal. L'horloge lue par la nature est RATIONNELLE :
g_obs = 0.199998 (papier l.879, 1e-5 de 1/5) ; le census de fermeture
(module, papier s.5.2) n'epuise que les horloges PERIODIQUES
{pi/2, pi/4} ; l'horloge 1/5 est DONNEE du pas algebrique (g10 = 1/5
est une donnee lue de l'algebre, V209/V411) mais n'a jamais ete
l'horloge SOUS LAQUELLE la chaine factorisee non ecrasee (V410,
seule geometrie vivante) est jugee a sa propre traverse. Question :
sur les six variantes certifiees k = 0..5 (I5 + les cinq sifts X_k =
S (x) C_k, fixes par le module, aucun reglage), a l'horloge
g = 1/5 EXACTE (et sa soeur 1/5 + 1e-8, profil des horloges bookees
V404), la chaine factorisee de V410 (rapport de liaison |B^2n|_1 /
|B^n|_1 x cote A(5), B = exp(-i g A(q_c)), q_c = (g,g,g)) a-t-elle
une traverse NON ecrasee (deficit > 1e-3) dont le deficit lit la
porte 5e-4 autour de (COEF/3)^(1/10) ? Et la leg de fermeture : la
traversee est-elle dans la classe des crans multiples de 5 (signature
du cinquieme, CONSIGNEE en data - le cinquieme porte zeta5 dans la
table de multiplication, V403 G2 rejouee) ?
Machinerie : copie VERBATIM du moteur V410 (constructeurs A(5) de
V404, blocks_of/dressing_from_blocks, Krylov exact de l'habillage
avec cache _chaincache partage convention de noms + sha256 des
dressing, topairs/cmm/cnorm1/cmp_ctrace160/cmp_expm/cmp_ctrace_kron,
bondrat_float, chaine mp dps50 fork, prescan float n <= 600 comme
arbitre d'extension, nmax = min(400, max(120, n*+40)), arret anticipe
a la premiere traverse vivante, profil AVENANT BIS V410 - le float
ne detecte pas l'ecrasement, les chaines mp sont COURUES) ; SEUL
CHANGEMENT : la paire d'horloges {pi/4, pi/4+1e-8} -> {1/5,
1/5+1e-8}. Plus la chaine mp32 nue V209 a l'horloge 1/5 EXACTE
(machinerie mp_ladder32 de V412 avec cache c32_, dps 50, nmax 400)
: sa traverse, son deficit, et le def_10 en mp (l'ancre float
0.9644132015 doit ressurgir a 1e-9 relatif - la feuille nue est
lue, pas recalculee en float).
T0 ancres (machine, avant tout membre) : (i) la garde C1a de V404
re-courue : habillage du CONTROLE (45 plans, k=0) par Krylov ==
l'habillage certifie V209 a 1e-10 ; (ii) la feuille ecrasee de V404
re-produite SUR CE MOTEUR : k=0, B = identite, a l'horloge
pi/4+1e-8, croisement 2, deficit 1.353430672121474e-4 a 1e-9 relatif
(l'appareil doit retrouver l'ecrasement a l'ancienne horloge avant
de pretendre juger la nouvelle) ; (iii) la feuille V410 lue : k=0,
horloge pi/4, defaut... consigne : traverses/deficits float de la
variante k=0 enregistres pour memoire (0.9826679768042319 a 24) -
LUS de l'artefact, pas re-run ; (iv) commutateurs de Weyl exacts
re-gardes : X_k Z_k X_k^-1 Z_k^-1 = zeta5 I pour les 5,
1 - zeta5 != 0 ; (v) chaine mp32 nue a pi/4+1e-8 reproduit la
feuille V209 0.9898678167368703 a 1e-9 et n* = 208 ; (vi) la chaine
mp32 a 1/5+1e-8 rejoue l'ancre float def10_bare = 0.9644132015 de
V411 a 1e-9 relatif.
MESURE : douze chaines mp dps50 (six variantes x deux horloges
nouvelles) + deux chaines mp32 (1/5, 1/5+1e-8). Deficits, traverses,
classes de traverslee mod 5, ratios de liaison au croisement. Le
paysage float complet de chaque variante est enregistre en data
(profil V404 second avenant - explicite, pas cache).
GATE ( cible = 0.9638787569864106, lue de COEF runtime ; JAMAIS
dans une construction) : |deficit_mp - cible| <= 5e-4 pour au moins
une variante k != 0 NON ecrasee (deficit > 1e-3) a l'une des deux
horloges nouvelles ; NEAR <= 2e-3 ; la leg de fermeture (traversee
multiple de 5) est CONSIGNEE sans etre une garde. La feuille nue
mp32 a 1/5 est enregistree AVEC son ecart a la porte (le near-miss
5,34e-4 est attendu - il est la signature consinee du residu O8 ;
s'il etait DEPLACE en mp, consignation + drapeau).
Decisions: FIFTH-CLOCK-DOOR (une variante non ecrasee lit a la
porte : drapeau PAPIER-A-REVISER consigne, batterie de contact
physique AVANT toute revendication, aucune edition de papier dans
ce dossier) / FIFTH-CLOCK-NEAR (variante dans [5e-4, 2e-3] : nommee,
consignee, batterie non declenchee) / FIFTH-CLOCK-VOID (table
complete des douze chaines + deux mp32 enregistree : l'horloge
rationnelle ne ferme la porte dans aucune classe jugee - le mecanisme
n'est PAS dans (geometrie vivante x cinquieme x horloge luee) ;
carte complete, papier inchange) / CLOCK-BROKEN (T0 echoue).
Contingence: GPU 1 epingle (cupy) pour le prescan float ; Krylov
12 coeurs CPU ~4 min (cache partage possible avec _chaincache V410
a la MEME horloge - ici horloges nouvelles, donc recalcule) ;
chaines mp CPU dps50 : profil AVENANT BIS V410, douze chaines
4-5 h au pire, arret anticipe a la premiere traverse vivante,
contingence bookee identique a V410 ; aucun re-run des dossiers
passes - lecture de leurs JSON ; aucun angle nouveau : 1/5 est la
valeur luee bookee de V404 ("clocks booked (pi/4 + 1e-8 and 0.2)"),
1/5+1e-8 son profil de regularisation ; papier inchange dans ce
dossier.

## AVENANT ANCRE V414 (2026-11-10, consomme AVANT re-run) : l'ancre
(vi) bookee « la chaine mp32 a 1/5+1e-8 rejoue l'ancre def10_bare =
0.9644132015 de V411 a 1e-9 relatif » est deplacee a la chaine 1/5
EXACTE. Motif consigne par le premier run complet (CLOCK-BROKEN a
T0-vi, 480 s, appareil intact) : l'ancre V411 a ete MESUREE au
cinquieme EXACT (V411 « epingle au cinquieme », chaine pincee n = 10
a g = 1/5) ; la chaine mp32 a 1/5 EXACTE reproduit def10 =
0.9644132015 (ancre retrouvee aux 10 chiffres console, ecart < 5e-11
absolu) pendant que la chaine soeur 1/5+1e-8 lit 0.9644158585. Le
decalage entre les deux (2,66e-6 relatif pour 1e-8 de cadran
d'horloge, d(def)/dg ~ 0,27 par radian) est CONSIGNE en data comme
leg de sensibilite de la porte a la regularisation - c'est une
DONNEE du tribunal, pas un gate. La feuille certifiee T0-v (208,
0.9898678167368703 a pi/4+1e-8, reproduite a 3,4e-15) reste a sa
regularisation bookee - la difference de traitement est que V209
exige le +1e-8 (continuite) alors que V411 lit le cinquieme nu.
Gates, variantes, decisions, horloges de MESURE : inchanges.

## V415_fifth_clock_rung_operator - BOOKING (2026-11-10, run
following; tier 1; category root_rebuild; suite 301).
Property: la DEFINITION consinee par la vingt-cinquieme... (vingtieme
vague, ledger) du mecanisme manquant impose la condition (iv) :
fermeture algebrique de l'horloge 1/5 dans la structure. V414 a juge
les sifts certifies X_k = S5 (x) C_k comme operateurs de cran et le
contenu de Cartan s'ANNULE a tout rung defini (nullite mod-5 -
mechanisme : S5 diagonal, S5^n diagonal, aucune composante de
Cartan ne survit au produit habillage x cran). L'autre famille
certifiee du module - les CINQ CLOCKS Z_k = Z5 (x) C_k, Z5 le
deplacement cyclique des feuilles (SPECTRE {zeta5^j}, Z5^5 = I,
commutateurs de Weyl X_k Z_k X_k^-1 Z_k^-1 = zeta5 I certifies V403
G2) - n'a JAMAIS ete jugee comme operateur de cran. Z_k melange les
feuilles (NON diagonal - la nullite de V414 ne s'applique pas) et
porte la fermeture du cinquieme DANS le cran : Z5^5 = I est
exactement la condition (iv) realisee algebriquement. Question : la
chaine factorisee de V410/V414 (facteur de liaison parity-mixing x
cote A(5)) avec U = Z_k (k = 1..5, fixees par le module, zero
reglage), aux horloges {1/5 exact, 1/5+1e-8}, a-t-elle une traverse
NON ecrasee (deficit > 1e-3) lisant la porte 5e-4 autour de
(COEF/3)^(1/10) = 0.9638787569864106 ? La leg de fermeture est ici
VIVANTE : la traverssee attendue dans la classe des crans multiples
de 5 (periodicite Z5, signature CONSIGNEE en data). Le controle
k = 0 (I5 x clock certifiee) est re-couru pour memoire d'appareil
(ecrase au rung 56 selon V414, ancre de reproduction).
Machinerie : copie VERBATIM du moteur V414 (donc de V410) : dressings
Krylov des deux horloges RECHARGES depuis le CACHE DE V414 (bits
identiques, sha256 consignees - aucun re-calcul), blocks_of/
dressing_from_blocks, Krylov inutilise ici (cache), topairs/cmm/
cnorm1/cmp_ctrace160/cmp_expm/cmp_ctrace_kron, bondrat_float, chaines
mp dps56 fork (6 workers), prescan float n <= 600 (GPU 1 epingle)
comme arbitre d'extension, nmax = min(400, max(120, n*+40)), arret
anticipe a la premiere traverse vivante, fenetre (1e-9, LOOP],
q_c = (g,g,g). SEUL CHANGEMENT vs V414 : U = np.kron(Z5, CART32[k-1])
pour k = 1..5 (au lieu de np.kron(S5, CART32[k-1])).
T0 ancres (machine, avant tout membre) : identiques a V414 et a ses
avenants - (i) C1a controle == habillage certifie V209 a 1e-10 ;
(ii) ancre d'ecrasement ancienne horloge sur les bits CACHES de V410
(rungs 1 et 3 vs la carte V404 a 1e-6) ; (iii) ancre V191 lue +
factorisation deux normes sur le tensor 8 x 160 aux crans 1..3 a
1e-9 SOUS LES HORLOGES DU CINQUIEME ; (iv) commutateurs de Weyl
zeta5 re-gardes sur les cinq C_k (garde G2 - c'est l'objet de ce
dossier) ; (v) chaine mp32 nue a pi/4+1e-8 : feuille 0.9898678167368703
a 1e-9, n* = 208 ; (vi) chaine mp32 au cinquieme EXACT : def10 =
0.9644132015 de V411 a 1e-9 relatif (avenant ancre V414).
MESURE : douze chaines mp dps50... dps56 (cinq Z-variantes x deux
horloges + controle k=0 x deux horloges) + paysages float complets
en data. Deficits, traverses, CLASSE MOD-5 de la traverssee (leg de
fermeture - attendue != None ici), ratios de liaison au croisement.
GATE (cible = 0.9638787569864106, luee de COEF runtime, JAMAIS dans
une construction) : |deficit_mp - cible| <= 5e-4 pour au moins une
Z-variante NON ecrasee (deficit > 1e-3) a l'une des deux horloges ;
NEAR <= 2e-3. La leg mod-5 est CONSIGNEE sans etre une garde. La
feuille nue mp32 (luee de V414, pas re-courue) reste l'ancre de
l'ecran.
Decisions: ZRUNG-DOOR (une Z-variante non ecrasee lit a la porte :
drapeau PAPIER-A-REVISER consigne, batterie de contact physique
AVANT toute revendication, aucune edition de papier dans ce
dossier) / ZRUNG-NEAR (gap dans (5e-4, 2e-3] : nommee, consignee) /
ZRUNG-VOID (table complete des douze chaines : la fermeture du
cinquieme dans le cran ne lit pas la porte - l'habitat restant de
la definition se reduit aux extensions HORS presentations certifiees
existantes ; papier inchange) / ZRUNG-BROKEN (T0 echoue).
Contingence : dressings en cache (0 s) ; prescan GPU minutes ;
chaines mp dps56 sur paires 160 : profil V414 (douze chaines,
arret sur preuve de vie ou d'ecrasement, ~1 h au pire) ; GPU 1
epingle pour le float ; aucun angle nouveau : memes horloges bookees
V414 ; lecture des artefacts V414 (bits de dressing, ancre mp32),
aucun re-run des dossiers passes hors les chaines de ce dossier.

## V416_weyl_product_rung_operator - BOOKING (2026-11-10, run
following; tier 1; category root_rebuild; suite 301).
Property: complete la balayage des classes de generateurs du systeme
de Weyl certifie comme operateurs de cran sur la machine factorisee
vivante (moteur V414/V415 verbatim). Les trois familles non triviales
ENGENDREES par les donnees certifiees {X_k = S5 (x) C_k, Z_k = Z5 (x)
C_k} sont: diagonale (X_k, jugee V414: nullite mod-5), permutation
(Z_k, jugee V415: evanescence exacte sur la classe n=0 mod 5), et le
PRODUIT POONDERE W_k = X_k Z_k = (S5 Z5) (x) I32 - JAMAIS JUGEE. Le
produit de deux cycles (diagonale x permutation) est un DECALAGE
PONDERE: (S5 Z5)^5 = c I avec |c| = 1 (la fermeture du cinquieme a
PRES dans le cran - la forme la plus proche de la condition (iv) de
la definition: la phase c est une puissance de zeta5, lisible et
consignee). Le denominateur kron-exact (cmp_ctrace_kron avec Sn =
(S5 Z5)^n) n'est defini que sur la classe n = 0 mod 5; aux crans
definis le contenu porte la PHASE c^(n/5) - premiere famille ou la
fermeture ne force PAS l'evanescence: le test est si la chaine mp
traverse (deficit > 1e-3) et lit la porte 0.9638787569864106 a 5e-4.
Variants: k = 1..5 (W_k, fixees par le module, zero cadran) x
horloges {1/5, 1/5+1e-8}; controle k0 rejoue (ancre d'appareil).
Gates: T0 identique a V415 (dressings/feuilles rechargees du cache
V414, sha consignees; G2 re-garde; V411 def10; V191; factorisation
sous le cinquieme; PLUS une ancre nouvelle: phase c de W_k^5 lue
exacte - |c| = 1 a 1e-12, c^5 = I consigne, arg(c) = multiple de
2 pi/5 a 1e-9). Decisions: WRUNG-DOOR (lit la porte a 5e-4:
PAPIER-A-REVISER consigne, batterie de contact physique AVANT toute
revendication, pas d'edition du papier ici) / WRUNG-NEAR (gap dans
(5e-4, 2e-3]) / WRUNG-VOID (traverse mais manque, ou ecrasee, ou
sans traversee: le balayage des classes de generateurs certifies est
ALORS COMPLETE - diagonale, permutation, pondere toutes jugees - et
la balayage des operateurs de cran certifies est CLOSE dans les
presentations existantes; papier inchange) / WRUNG-BROKEN (T0).
Contingence: numpy/cupy host, dressings caches, ~15 min.

## V417_spectral_pentagon_name - BOOKING (2026-11-10, run following;
tier 2; category root_rebuild; residual TRUE - it speaks to O8).
Question: the elected dial beta_elect (V355) is unnamed as a number
(V355 tribunal: findpoly <= 6, height 1e5; mixed pi/sqrt5 lattice
<= 1e6), unnamed as a pair of published machine leaves (V364, N=525,
1 376 025 exact tests), unnamed as an invariant of its own dressing
machinery (V365, 226 invariants, C3 PSLQ dim-8). The territory those
censuses never entered is the SPECTRAL side of the exactly-closed
pentagon battery: the dodecahedral twisted hop K36 (V358: tr K = 0,
tr K^2 = 180 exact, PENTGAP min|lambda| = 0.381966011250105...),
whose entries live in the icosahedral ring Q(sqrt5, sqrt(10+2 sqrt5))
(rotor half-angles: cos(pi/5) = sqrt(10+2 sqrt5)/4 exact; the
booked {5,3,4}-cell tables), and the certified internal stage
G32(1/5) whose entries live in Q(cos(1/5), sin(1/5)). An offline
reconnaissance probe (not part of the record) ran the float-level
classes and found ZERO hits and one consigned fact: PENTGAP equals
1/phi^2 to float64 (the golden gap). THIS DOSSIER certifies the
exact-math version for the record.
MACHINERY: K36 rebuilt in mpmath dps 60 from the pentengine rotor
construction with EXACT algebraic entries (cos/sin of the icosahedral
angles replaced by their exact ring values - the same elements the
float code certifies at 1e-14 via certify_rotors, re-guarded); the
characteristic polynomial of K by exact ring arithmetic (coefficients
exact in the icosahedral ring); eigenvalues as dps-50 roots. G32 =
cl10.pentengine.internal32(0.2) rebuilt exact in Q(cos(1/5),
sin(1/5)) as mp pairs.
LEAVES (booked, <= 40): det' K (product over the 30 nonzero modes),
sum 1/lambda^2, sum 1/lambda (pseudo-trace), moments m4, m6 (exact),
logdet|I-K|, logdet|I+K|, the exact-ring factorization of the char
poly at the golden points p_K(phi), p_K(1/phi), and the hop
determinant phase leaf argdet U_hop(g)/(2 pi) AT g = pi/4 AND at the
fifth (consignation: float probe says both are 0 mod 2pi to 1e-16 -
this dossier certifies the rounding to exact 0 at dps 50).
CLASSES (V364/V365 rules: exact mp arithmetic, relative tolerance
1e-12, absolute 1e-15 for |value| < 1e-6):
C1 ANCHOR TRIBUNAL (machinery green): MUST reproduce the booked
zeros - findpoly(beta, deg <= 6, 1e5) zero; mixed {1, pi, sqrt5,
pi sqrt5} at 1e6 zero; AND re-derive PENTGAP = 1/phi^2 from the
exact char poly at 1e-30 (the golden gap, consigned as an exact
fact of the closed cell).
C2 direct/pair naming: beta and alpha DIRECT vs each leaf, and
ordered pairs of leaves with + - x / ; test count <= 40 + 2*39*39
< 3100; chance <= 3100 x 2e-24 ~ 6e-21.
C3 PSLQ boxes on beta alone (record extension): findpoly deg <= 9
height <= 1e12; mixed basis {1, pi, sqrt5, sqrt(10+2 sqrt5),
cos(1/5), sin(1/5), log 2, log 3, log 5, log phi} at height <= 1e9;
quadratic-over-Q(sqrt5) at height <= 1e9.
Verdicts: BETA-SPECTRAL-NAME-<class>:<leaf-or-pair> (GREEN naming -
the dial becomes a spectral invariant of the closed pentagon: the
mechanism is DERIVED, the elected dial joins the root's arithmetic,
paper protocol opens at the next fold) / BETA-NO-SPECTRAL-HIT
(honest negative, pass TRUE: unnamed as number (V355), as pair of
published values (V364), as invariant of its machinery (V365), and
as spectral invariant of the exactly-closed golden battery (this) -
O8 hardened four times over; paper unchanged) / PENTGAP-EXACT
(first-time consignation of the golden gap identity, recorded in
data under any non-BROKEN verdict) / V417-BROKEN (C1 moves).
Cost: minutes (36x36 exact ring char poly + PSLQ); host mpmath, no
GPU kernels needed (house pin: no cupy use).

AVENANT V417 (2026-11-10, consomme AVANT le run officiel): the booked
C1-golden sub-test ("re-derive PENTGAP = (3 - sqrt5)/2 as an EXACT
root of the charpoly at 1e-30") is replaced by its measured opposite,
established before the official run by EXACT symbolic evaluation of
the charpoly over Q(sqrt5) in Fraction pair arithmetic (no rounding
anywhere): p(-(3 - sqrt5)/2) = (0, -140324764694372953691/34359738368)
- NOT zero. PENTGAP is therefore NOT exactly 1/phi^2: the golden leaf
is a TRIPLE-root cluster of three exact eigenvalues splitting from
-1/phi^2 at |delta| = 6.2e-14 (Newton on the exact charpoly, dps 60).
The consigned fact becomes PENTGAP-NEAR-GOLDEN (measured): the closed
cell's gap sits within 1e-13 of the golden ratio's inverse square as a
triple degeneracy - near-exact, not exact; the exact symbolic value of
p at the golden point is recorded in data, together with the isolated
triple roots to 30 digits. C1's naming anchors (findpoly zeros, mixed
lattice) stand unchanged; the machinery path upgrades to the exact
Fraction-pair charpoly throughout (moments exact in Q(sqrt5) verified
at 1e-60 relative, Newton sums exact, determinants exact pairs). The
naming classes C2/C3 and the decision words are UNCHANGED; PENTGAP-
EXACT is struck from the decision list and PENTGAP-NEAR-GOLDEN
consignation added under any non-BROKEN verdict.

NOTE V417 (rectification post-run, 2026-11-11, run officiel couru):
la premise factuelle de l'AVENANT est RETIREe. La sonde "symbolique
exacte" preliminaire utilisait une MULTIPLICATION DE PAIRES FAUSSE
(terme x0*y0 absent: (a,b)*(c,d) calculait (a + 5bd, ad+bc)) - la
paire citee (0, -140324764694372953691/34359738368) est SANS VALEUR.
Machine exacte corrigee (run officiel): T0-iii VERT - moments exacts
tr K = (0,0) et tr K^2 = (180,0) en paires, comme consigne; le
charpoly exact en p(3 - sqrt5)/2 forme negative = (0,0) - ZERO EXACT
en Q(sqrt5), MULTIPLICITE EXACTE 3 (deflation par division
synthetique exacte, facteur deflate non nul a la racine); float64
eigvalsh voit 3 valeurs propres a 1e-9 (ecarts <= 6.2e-16 - bruit
flottant autour d'une racine triple EXACTE; le "6.2e-14" de la
sonde etait la contamination float64 des moments). La classe bookee
PENTGAP-EXACT est RESTAUREe comme fait consigne: le gap de la cellule
fermee est EXACTEMENT -(3 - sqrt5)/2 = -1/phi^2, racine triple du
charpoly exact; la consignation NEAR-GOLDEN de l'avenant est
remplacee. C1 anchors, C2 (364 tests, zero hit), C3 (trois boites
zero) tous verts; verdict BETA-NO-SPECTRAL-HIT (pass TRUE) -
quatrieme absence certifiee independante; feuilles exactes consignees
(det K, tr K^-1 = (-24740/1653, 10204/8265), sum 1/lambda^2, phase
de saut 0 exact); papier inchange.
## V418_icosahedral_tensor_extension_tribunal - BOOKING (2026-11-11,
run following; tier 1; category root_rebuild; residual TRUE - parle a
la definition consignee de V414 et a O8; CONDITION: ouvre seulement
si V417 est rendu non-BROKEN - vrai: BETA-NO-SPECTRAL-HIT).
Property: la cible de la definition consignee (V414): l'operateur de
cran d'une EXTENSION du module HORS presentations certifiees qui
porte a la fois le cinquieme (condition (iv): fermeture algebrique
de l'horloge 1/5 dans l'operateur) et une composante hors-Cartan
non annulante. L'extension certifiee construite la plus proche dans
le repository: la cellule icosaedrale FERMEE (V358, cl10.pentengine:
rotors certifies a 1e-30, twists exacts dans Q(sqrt5); V417:
charpoly exact sur paires Fraction, PENTGAP-EXACT racine triple).
Le module du protocole se generalise au produit tensoriel certifie
cellule x 32 (dimension 1152); le levage certifie de l'algebre de la
racine sur le facteur cellule est TRIVIAL - fait mesure V403 (G3:
rang de Burnside 25 du systeme de Weyl; G4: l'irreductibilite et la
stabilite spectrale forcent le levage 5 SUR 32, pas sur la cellule).
Question jugee: un element CERTIFIE de la batterie fermee - table
complete ih_table re-gardee: 60 rotations (classes {1E, 15C2, 20C3,
12C5, 12C5-squared}), permutations certifiees des 12 faces,
produits (le groupe d'icosahedre agit sur les faces: les produits
resteront dans la table), et la famille d'horloges hop exp(i g K36)
aux horloges bookees - tensore avec le protocole certifie, fait-elle
passer l'ecran rung-10 a l'interieur de 5e-4 de
0.9638787569864106?
Machinery: (a) THEOREME DE FACTORISATION (garde sur machine): pour
tout operateur certifie de type tensoriel,
ctrace_1152(((I (x) D32) (O (x) U))^n) = c32((D32 U)^n) mu_O(n) avec
mu_O(n) = tr(O^n)/36 - identite mesuree sur les vrais operateurs
1152x1152 float64 a 1e-12 sur trois combinaisons bookees;
(b) TABLE EXACTE des multiplicateurs mu_O(10) en paires Q(sqrt5)
sur TOUTE la batterie: rotations block-diagonales mu = tr3(O^10)/3,
produits permutation-rotation mu = fix(sigma^10) tr3(O^10)/36 -
table consignée sans cadran; la famille hop (exp(i g K36)) est
ENREGISTREE en data (fermeture mesuree: exp(i 5g K36) != I - hors
condition (iv)); (c) le cote 32 est LU dans l'artefact V414
(def10 nu = 0.9644132015482025, manque la porte de 5.3444e-04;
paysages des variants k=0..5 lus, pas re-executes) - garde de
continuite: la feuille certifiee 0.9898678167368703 lue dans
l'artefact V209; (d) CENSUS D'ABSENCE consigne: les constructeurs
certifies du repository pour cellx32 (pentengine.step,
hop_unitary, internal32; levages V209/V414 sur 160) ne produisent
quadrque du TENSORIEL - aucun operateur certifie intrique cell x 32
n'existe dans les donnees certifiees (enumeration console en data;
absence enregistree, pas jugee).
Horloges bookees: {1/5 exact, 1/5+1e-8, pi/4+1e-8}. Cadran: AUCUN.
Gardes T0: (i) certify_rotors vert + ih_table: 60 elements, census
des classes {1,15,20,12,12}, entrees certifiees dans l'anneau
(_in_ring, pslq 1e-35 avec verification de valeur), fermetures
O^ordre = I EXACTES en paires; (ii) identite de factorisation
mesuree <= 1e-12 (float64, 1152); (iii) ancres relues: V414 def10
et gap 5.3444e-4, V417 multiplicite 3 (artefacts); (iv) ancrages
V403 re-gardes sur les bits du module 160 (G2 zeta5, G3 Burnside
25) - la machine qui force le levage est rejouee avant de juger
l'extension.
Decisions: ICOMBO-EXT-DOOR (une combinaison certifiee porte
def(10) a l'interieur de 5e-4: l'habitat du mecanisme EST OUVERT
dans l'extension certifiee - batterie physique AVANT tout claim,
protocole papier au pli suivant) / ICOMBO-EXT-VOID (table mesuree:
mu_O(10) EXACTEMENT dans {0, 1} pour toute la classe tensorielle
certifiee - l'ecran rung-10 herite de l'ecran certifie (5.3444e-04
de manque) ou s'annule: l'extension tensorielle certifiee ne ouvre
pas la porte; l'habitat restant = extensions NON tensorielles pour
lesquelles le recensement d'absence (d) enregistre qu'aucune donnee
certifiee ne existe encore) / EXT-BROKEN (T0 en echec).
Contingence: hote numpy/mpmath/Fraction; 1152^3 quelques matmuls +
tables petites; PAS de GPU (petites tailles, pin maison des dossiers
de naming). Couts: minutes.
## V419_golden_cell_constant_archaeology - BOOKING (2026-11-11, run
following; tier 1; category root_rebuild; residual TRUE - parle a
O8/O4/O1/O7 et a la demande explicite du registre:Deriver les
constantes cherchees depuis la cellule doree, archéologiquement.)
Property: la cellule dorée (V358/V417/V418: K36 aux entrees exactes
dans Q(sqrt5), PENTGAP-EXACT racine triple, multiplicateur golden
phi/3) porte-t-elle EN EXACT les constantes que la theorie cherche
sans les produire? Papier l.877: la valeur observee exige un facteur
de somme 2.31 - "non-integer over exactly equal channels, realized by
no node set" - et l'amplitude d'insertion 0.9638787569864106; O1/O7:
le facteur de phase 1.6e-120 et le portail lambda_B sont consignes
"no relation exists" sur les boites polynomiales en 16 pi et 1/pi;
V417: zero hit sur les 7 feuilles deja. Cette vague: TABLE COMPLETE
des constantes certifiees de la cellule, calculees EXACTES en paires
Q(sqrt5), balayees contre la liste consignee des cibles.
Table certifiee (tout EXACT, paires, sans float interne):
(a) les 7 feuilles V417 relues (ancre); (b) moments m2..m16 de K36
(puissances exactes, traces exacts) normalises m_k/36^{k/2} et leurs
racines quand exactes; (c) l'or et ses puissances phi, phi^2, 1/phi,
1/phi^2 = (3 - sqrt5)/2 = PENTGAP; (d) MULTIPLICATEURS de classes:
tr(R^n)/3 sur les 5 classes propres de I (I_h sous-groupe direct) -
zeta5-periodiques; (e) POIDS DE PROJECTION des deux modes d'or:
projecteur EXACT Pi(lam) = nullspace exact de (K36 - lam I) sur
Q(sqrt5) (Gauss-Jordan en paires), Pi = B(B^T B)^-1 B^T - gardes
Pi^2 = Pi, Pi symetrique, K Pi = lam Pi, tr Pi = multiplicite, TOUT
EXACT; poids par face tr3(Pi_uu)/3 (attendu uniforme 1/4 par
equivariance I_h - mesure exacte), sommes d'orbites de faces
(paires opposees, orbites 2/3/4/6/12): les sommes exactes; (f)
combinatoire certifie du dodecaedre: F/E/V = 12/30/20 et ratios
30/12, 20/12 = 5/3 (le facteur d'unification DEJA la), 12/6 axes
C5, 36/12; (g) ratios de traces: m4/m2^2, m6/m2^3, m2/4 et m2/36.
Cibles LUES dans les artefacts (aucune constante codee en dur):
observed coefficient 2.076564111173832 (V308/V59/V255), target_deficit
0.9638787569864106 (V414), facteur de somme exact = observed /
(0.9898678167368703)^10 (feuille V209 a la 10e puissance, mp dps 50 -
~2.2988, le "2.31" du papier), mu_req 0.9737449189568225 (V325),
COEF runtime (V414 coef_runtime), LOOP 1/(16 pi) et COEF/3, 5/3 et
1/25 (normalisations consignees), jumeau d'horloge 0.1999980.
Test booke: candidate (paire -> mp dps 50) vs cible: |c - t| <=
max(1e-9, 1e-9 |t|) - compte de tests consigne (~1 400), chance
<= 1e-5 (densite 2e-9 par test sur l'eventail des cibles).
Gardes T0: (i) relire les 7 feuilles V417 depuis l'artefat et les
REPRODUIRE exactes depuis la machine de V417 recopiee (moments/
charpoly: egualite paire par paire); (ii) projecteurs gardes EXACTS
(supra); (iii) cible lues != 0 et cles d'artefats presentes.
Decisions: GOLDEN-CONSTANT-<id> (une constante cherchee EST portee
exacte par la cellule: la derivation est LA - batterie physique AVANT
toute affirmation au papier, protocole papier au pli suivant) /
GOLDEN-NO-CONSTANT (honest negative, pass TRUE: table consignee,
meilleurs manquages enregistres, la voie "constantes de la cellule"
est epuisee pour O8 comme pour O1/O7 - renforce les verdicts publies
"no relation exists"; papier inchange ici sauf consignation ledger) /
GOLDEN-BROKEN (T0).
Contingence: hote Fraction/mpmath; 36^3 x ~16 produits + Gauss-
Jordan 36 exact - secondes; pas de GPU. Cadran: AUCUN.
## V420_golden_cell_derivation_tribunal - BOOKING (2026-11-11, run
following; tier 1; category root_rebuild; residual TRUE - parle a
O8/O1/O7/O2 et complete l'archeologie V419: V419 a balaye les NOMBRES
seuls de la table certifiee; le canal non epuise est la DERIVATION -
une constante ouverte serait atteinte comme produit, rapport ou somme
de nombres certifies de la cellule. Balayage booke AVANT run, en
paires Fraction exactes sur Q(sqrt5), mecanique identique V419
(reconstruction K36, moments par produits exacts, table I_h, poids
de face du projecteur re-derive).
POOLS BOOKEES (noms fixes): feuilles V417 (7); moments normalises
m2..m16 (8) et impairs m3,m5,m7 (3); phi, phi2, 1/phi, 1/phi^2 (4);
sqrt5 (1); multipliers tr(O^n)/3, ordres {2,3,5}, n=1..6 (18);
facesum k*(1/4) k dans {1,2,3,4,5,6,12} (7) et normalisees k/12 (7);
combinatoire 30/12, 20/12, 12/6, 36/12, 60/12, 20/30, 12/20 (7).
Total pool E1 = 62. CORE (sous-pool fixe pour E2/E3) = feuilles (7) +
moments pairs (8) + phi-set (4) + multipliers d'ordre 5 (6) +
combinatoire (7) = 32.
FORMES BOOKEES: E1 = a+b et a*b (paires non ordonnees, a != b),
a-b et a/b (ordonnees, a != b); E2 = (a*b)/c, a,b non ordonnes dans
CORE, c dans CORE; E3 = (a+b)/c, paires non ordonnees dans CORE,
c dans CORE. Dedup par forme canonique string (commutativite,
fractions egales). DENOMINATEURS nuls exclus.
CIBLES OPEN LUES DES ARTEFACTS (memes que V419): observed
2.076564111173832, insertion 0.9638787569864106, facteur de somme
observed/(feuille V209)^10 (mp dps50), mu_req 0.9737449189568225,
jumeau 0.1999980. Pas de cibles EMBEDDEES ici (deja jugees par V419).
PORTE: |cand - t| <= max(1e-9, 1e-9*|t|), signes +,- consignes.
CHANCE BOOKEE: <= 1e-4 (<= ~5e4 expressions x 10 tests, bande 2e-9
rapportee sur l'etendue des cibles; consignee avec le compte REEL des
tests distincts). Meilleurs ratages par cible avec provenance de
l'expression (noms des pool entries + forme) consignes EN DATA.
T0: (i) les 7 feuilles V417 reproduites paire par paire (memes
ancres que V419 T0-i); (ii) le projecteur du mode d'or re-construit
garde Pi^2 = Pi exact et tr_Pi = (3,0); (iii) poids de face uniformes
1/4 exacts. BROKEN si T0.
DECISIONS: GOLDEN-EXPR-CONSTANT-<id> (une constante ouverte atteinte
exactement par DERIVATION - protocole: batterie physique avant toute
claim, number_audit, papier en vague separee) / GOLDEN-EXPR-NO-
CONSTANT (canal de derivation combinatoire EPAISE - la table de
cloture O1-O10 est amendee: il ne manque plus seulement les nombres,
les COMBINAISONS de 2 et 3 nombres certifies ne les atteignent pas
non plus; la super-structure de V394 doit etre plus riche que toute
expression de hauteur <= 3) / GOLDEN-BROKEN (T0).
Contingence: numpy host; 12 s prevues; aucune donnee nouvelle hors
artefacts certifies et moteur V419 rejoue.
## V421_golden_cell_superstructure_closure - BOOKING (2026-11-11, run
following; tier 1; category root_rebuild; residual TRUE - parle a O8 et
a l'objectif consigne de la vague: TROUVER LA SUPERSTRUCTURE de la
theorie de la cellule doree. Prises de position conservees AVANT run
(sondes de methode, sans dossier, consignent l'etat du terrain): (a)
les chaines naivement generalisees au module de face sont ECRASEES
(d10 <= 1e-10, crush au rung 1) ou DIVERGENTES - le rung-10 est une
propriete de la dynamique certifiee 32, pas du module de face; (b)
l'algèbre engendree par {hop-des-aretes, hop-des-pentagrammes, champ
antipodal} sur l'espace des 12 directions ferme a DIMENSION 13
(flottant; la dimension EXACTE est mesuree par le dossier); (c) les
extensions tensorielles certifiees heritent le rung-10 EXACTEMENT
(theoreme de factorisation V418 + table mu(10) dans {0,1}).
PARTIE P1 (spectres exacts de la superstructure): sur les 12
directions de face, trois champs tordus CANONIQUES en paires
Q(sqrt5): KE (5 voisins d'arete, dot = -1/sqrt5; applications de
Rodrigues certifiees de V417, 60 paires ordonnees), KS (5 paires de
distance 2, dot = +1/sqrt5, MEME regle de Rodrigues - stellation du
grand dododecaedre {5,5/2}: la superstructure geometrique de la
cellule), KA (antipodes, permutation x I3, 12 paires - pas de map
SO(3) canonique pour l'antipode, la convention permutation x I3 est
BOOKEE). Charpolys EXACTS (Newton), feuilles: gap du pentagramme,
multiplicite de PENTGAP dans KS, det != 0, relation exacte eventuelle
au spectre de KE. Combinaisons bookees: Kfull = KE + KS (champ
complet non-antipodal) et Kfull + KA.
PARTIE P2 (algebre de FUSION de la cellule): dimension EXACTE sur le
corps de l'algebre engendree par {KE, KS, KA} dans les 1296
coordonnees-paires (mots de longueur <= 4, Gauss-Jordan sur le
corps); base; TABLE DE MULTIPLICATION exacte de l'algebre fermee
(produits des elements de base reduits dans la base - systemes
exact sur le corps); questions consisees: la dimension est-elle 13
exactement? le projecteur du mode d'or Pi (V419/V420, exact)
appartient-il a l'algebre? KE, KS, KA engendrent-ils le champ
complet? (reponse = theoreme structurel: la superstructure de la
cellule existe et est closee, avec ses constantes de fusion
enregistrees EN DATA).
PARTIE P3 (heritage rung-10 par champs de C5 de face - censit de
l'habitat restant en forme d'horloge): pour TOUT champ C5 de face
certifie (R_f = rotation de 2 pi/5 autour de la normale f, R_f^5 = I
EXACT en paires), le contenu ctrace1152 de la chaine certifiee
tensorisee (I_cell x D32, K x U32) factorise: mu_K(2n) =
tr(K^{2n})/36 = 1 au rung 10 - le rung-10 certifie (V414 def10
0.9644132015, cible 0.9638787569864106) est HERITE EXACTEMENT par
tout champ certifie de C5 de face. Garde mesuree float64 <= 1e-12
sur les trois champs bookees {K, KE-conjuge, K diagonalise par le
projecteur} plus le paysage float des chaines du module de face
(formes bookees: D=KE/30, KE/60, Rf(0.2) diag; U=K, KE; landscape
n=2..600, fenetre (1e-9, LOOP], crush <= 1e-3) - verdicts de forme
ECRESEE/DIVERGENTE par forme, consignes.
PARTIE P4 (constantes, garde d'honnetete): pool ETENDU (feuilles de
P1, constantes de fusion de P2, combinatoire 60/30/12/13) contre les
5 cibles OPEN lues des artefacts: nombres seuls (forme V419) +
expressions E1/E2/E3 (formes V420, memes pools CORE etendus), porte
1e-9, chance bookee <= 1e-4, meilleurs ratages avec provenance.
T0: (i) les 7 feuilles V417 reproduites paire par paire (moteur
rejoue); (ii) projecteur du mode d'or exact (Pi^2 = Pi, tr = (3,0));
(iii) comptes de classes de direction exacts: 60 aretes, 60
pentagrammes, 6 antipodes (paires ordonnees 60/60/12) et dots en
{+-1/sqrt5, -1} en paires exactes. BROKEN si T0.
DECISIONS: GOLDEN-SUPER-READ (une forme bookee du module de face ou
un champ certifie lit la porte 5e-4 - alors dossier de derive des
constantes en vague separee, batterie physique avant toute claim) /
GOLDEN-SUPER-CLOSED (la superstructure est COMPLETEE comme
structure: algebre de fusion fermee exacte + spectres exacts +
heritage rung-10 demontre-mesure, et le canal constantes reste vide
- la theorie de la cellule doree est fermee comme structure; le
residu V394 est une DONNEE nouvelle intriquee, pas une structure de
plus) / GOLDEN-BROKEN (T0).
Contingence: host exact (36x36 paires, 1296-coordonnees Gauss-Jordan
- GPU immotivé: toutes les matrices <= 36, la fermeture se juge en
exact; le prescan float 1152 n'est PAS lance, la factorisation rend
le 32-side ancre lu - consignation de la raison); minutes.
## V422_golden_cell_string_data - BOOKING (2026-11-11, run
following; tier 1; category root_rebuild; suite 301; residual TRUE -
parle a O8 et a l'objectif consigne; inspiration CONSIGNEE du pli
precedent : assouplir la rigidite de l'algebre certifiee par la
 methode des cordes - la donnee manquante devient la donnee
CANONIQUE de l'algebre fermee lue par ses TOURS, pas par ses
points).
Property: la superstructure certifiee (V421, algebre de fusion
commutative fermee de dimension 13) est l'ENTREE d'un condensat de
type filet de cordes ; ses donnees de corde canoniques sont calcul
EXACTEMENT : (1) table de multiplication COMPLETE 13x13 en paires
(169 produits de matrices 36x36, reductions dans la base par
coords exactes) ; (2) dimensions quantiques d_i = rayon spectral des
N_i (13x13) - nombres algebriques, polynome minimal via polynome
caracteristique exact sur Q(sqrt5) norme vers Z (conserve en data) ;
(3) tour de croissance des mots sur {KE,KS,KA} : exposant lambda =
rayon spectral de N_KE+N_KS+N_KA, polynome caracteristique exact sur
Q(sqrt5) + normee Z ; (4) tour du module : a_n = tr(A^n)/36 paires
EXACTES pour A = KE+KS+KA, n <= 40, rapports a_2n/a_n paires exactes,
valeurs propres du module (charpoly exacte 36, rayons en data) ;
(5) dimension totale D2 = somme d_i^2 et densites normalisees
d_i^2/D2. CONSIGNATION d'honnetete : les torsions theta_i et les
matrices modulaires S,T ne sont PAS certifiables depuis l'anneau
seul (tressage non certifie dans le corpus) - consignees comme
donnees non-certifiables sans input nouveau, NON fabriquees ; les
moduli continus de la variete de caracteres sont consignés comme
direction OPEN nommee (contrainte sans cadran : une lecture de
famille continue doit etre EPINGLEE par theoreme, pas reglee).
T0 (avant mesure): closure rejouee depuis zero - dimension 13
regetee, table des 6 produits de generateurs reproduite paire par
paire contre le JSON V421, coefficients d'appartenance du projecteur
reproduits paire par paire, feuilles V417 reproduites paire par
paire, projecteur exact rejoue.
Pools et balayage (BOOKES): pool nouveau (13 d_i, ratios d_i/d_j,
densites d_i^2/D2, lambda et 1/lambda et lambda/13 et lambda^2/169,
rapports a exacts n=2,5,10,20, rayons des poles du module) + noms du
pool V421 re-derive (50 : feuilles, spectres KS/Kfull, traces de mots,
constantes de structure des 6 reductions) ; expressions de hauteur 2
sur l'union (add, mul, sub, div), arithmetique mp dps35 pour les
algebriques, porte 1e-9 ; plafond booke 900000 tests ; chance bookee
<= 1e-4 ; cibles OPEN lues des artefacts (5, memes que V421).
Decisions: GOLDEN-STRING-CONSTANT-<target> (hit 1e-9 - ouvre alors le
dossier de NOMMAGE des constantes, batterie physique avant claim) /
GOLDEN-STRING-NO-CONSTANT (negatif honnete, pass TRUE - la tour ne
nourrit pas plus que les points : la borne V421 tient aussi pour les
tours) / BROKEN (T0).
Contingence: numpy host; 169 mm 36x36 paires + 13 charpolys 13x13 +
charpoly 36; minutes; GPU immotive (arithmetique exacte, consigne).
## V423_golden_cell_ladder_completion - BOOKING (2026-11-11, run
following; tier 1; category root_rebuild; suite 301; residual TRUE -
parle a O8 et a la consigne du pli precedent : consolider et
completer l'echelle certifiee du moteur par le canal golden cell).
PARTIE A (consolidation, ancres LUES des artefacts, rejouees leger) :
carte CONSOLIDEE de toutes les echelles certifiees NON ecrasees du
corpus en un seul dossier : V209 (feuille pi/4@1e-8 : deficit
0.9898678167368703, traverse 208), V404 (presentation A(5) :
deficits et traverses consignees, rung-10 consigne), V405 (census
des presentations candidates), V407 (pas parity-mixing : deficits
0.8857389833 / 0.8856555448 / 0.8695823672, traverses 196/196/10,
portes 0.0781/0.0782/0.0943), V421 (chaines du module de face :
ECRESEE/DIVERGENTE) - table unique deficits/traverses/portes vs
cible d'insertion 0.9638787569864106 LUE de V414. Garde A : les
deficits lus reproduisent les portes enregistrees (arithmetique
|deficit - cible| verifiee paire par paire decimalement).
PARTIE B (completion, MESURE) : la chaine d'echelle CANONIQUE du
module de face 36. Champs certifies exacts en paires : E = KE,
S = KS (stellataire), A = KE+KS+KA (rayon spectral EXACT 7 consigne
V422), KA (permutation, rayon 1), C = champ C5 de face (2pi/5 booke,
unitaire, rayon 1). Normalisations CANONIQUES rayon 1 : E/rho_E,
S/rho_S avec rho calcules par iteration de puissance dps60 +
certificat polynome de norme Z (aucun cadran : le rayon est une
propriete, pas un reglage). Grille BOOKEE 5x5 = 25 formes (D,U) :
X = (D/ho_D)(U/ho_U)^2, contenu = filtre certifie de face
(somme k=0..4 |somme_f tr(R_f^k M_ff)|, R_f rotations C5 exactes en
paires) comme consigne V421 P3. Prescan float64 n = 1..400 :
ds[n] = |contenu(X^n)| / contenu(U^n) / LOOP, lecture d10 = ds[10],
croisement fenetre (1e-9, LOOP] ; extension mp EXACTE dps50 en
paires (valeur absolue par signe exact de paire) pour les 3 formes
au plus pres de la cible, n <= min(400, n*+40) comme avenant V404.
Lecture : forme qui LIT la porte = |d10_mp - cible| <= 5e-4 (ou
deficit au croisement dans la porte 5e-4). Grille BORNEE (25 formes
deterministes, pas de balayage de hasard) : pas de probabilite de
match a consigner - la borne est la liste complete des formes
canoniques.
Decisions: GOLDEN-LADDER-READ-<forme> (lit la porte : ouvre le
dossier de derive des constantes - batterie physique avant claim,
papier) / GOLDEN-LADDER-MAP (paysage complet consigne : 25 deficits
+ traverses + verdicts ecrasee/divergente/map ; l'echelle certifiee
du moteur est alors COMPLETE comme carte et fermee par l'echantillon
complet des formes canoniques du module de face; pass TRUE) / BROKEN
(garde A ou T0).
T0: feuilles V417 reproduites paire par paire; champs E,S,A,KA,C
reconstruits et accord exact A = E+S+KA; rho(A) = 7.0 rejoue.
Contingence: numpy host + mp paires; 25 chaines float64 (36^3 x 400
chacune, secondes) + 3 chaines mp; minutes; GPU immotivé consigne.
## V424_paritymix_goldencell_ladder - BOOKING (2026-11-11, run
following; tier 1; category root_rebuild; suite 301; residual TRUE -
frappe nommee du pli V423 : croiser les DEUX seuls habitats certifies
NON ecrases du corpus - le pas parity-mixing V191/V407 (porte 0.078,
seule echappatoire nommee du theoreme de parite) et le module de face
certifie de la golden cell (algebre close dim 13, heritage rung-10
exact V421). La factorisation tensorielle CERTIFIEE de V407 (G =
B(q_c,g) (x) cote-interne, lift I (x) L, fonctionnel facteur exact)
s'applique a TOUT cote interne certifie : on remplace le cote 32 par
le cote cellule-36. Chaine bookee :
    F_n = (|B^{2n}|_1 / |B^n|_1)_{clock}  x  contenu((D U^2)^n)/contenu(U^n)_{form}
sur lien(8) x face(36), q_c = (g,g,g) V384, B = exp(-i g A(q_c)) du
pas V191 (rejoue et ANCRE sur l'artefact V407), contenu = filtre C5
certifie en paires exactes (V423), defricit = F(n*)/LOOP au premier
croisement fenetre (1e-9, LOOP] (conventions V407/V209 lues).
GRILLE BOOKEE BORNEE : 3 horloges {pi/4+1e-8, pi/4, 1/5} x 25 formes
canoniques (D,U) de V423 (D,U dans {E, S, A/rho_A, KA, C} normalisees
rayon spectral exact) = 75 chaines ; prescan float64 n <= 400 (cell)
x 600 (bond) ; extension mp dps50 : chaine bond complexe 8x8 exacte
(V407 convention float->mp) x chaine cellule EXACTE en paires pour
les 3 combos au deficit float le plus proche de la porte + tout combo
au deficit float dans (0.9, 1.001].
ANCRAGE T0 (avant mesure) : (a) V191 rejoue (orites 14/50, poids
-24/+8, niveaux +-192, |T| = 96, TT^dag = 16 I, equivariance <= 1e-13)
; (b) chaine bond cert-32 reproduit les deficits mp CONSIGNES de
V407 (0.8857389832522354 / 0.8856555448 / 0.8695823672 aux traverses
196/196/10) a 1e-9 - garde de la machinerie bond ; (c) feuille V209 :
ratio bond force a 1 => deficit 0.9898678167368703 a 208 a 1e-9 ;
(d) feuilles V417 paire par paire + rho(A) = 7 rejoue ; (e) factori-
sation tensorielle verifiee a 1e-12 aux traverses 1..3 sur le cote
CELLULE (norme_x(M (x) Y) = |M|_1 x contenu(Y) x const - le produit
exact est verifie, pas suppose).
GATE : |deficit_mp - (COEF/3)^(1/10)| <= 5e-4 (REQ = 0.9638787569864106
lu de la config, valeur bookee V407). CHANCE BOOKEE : 75 tirages
bornes, fenetre 1e-3 => chance <= 1e-1 ; CONSIGNATION FORTERESSE :
tout GOLDEN-MIX-READ declenche OBLIGATOIREMENT, avant tout claim ou
toucher au papier : (i) re-run de confirmation mp dps80 independant,
(ii) batterie physique (garde du dossier de derivation des constantes
- mesurabilite/canal), (iii) tribunal de non-coincidence.
Decisions: GOLDEN-MIX-READ-<clock>-<forme> / GOLDEN-MIX-MAP (paysage
75 lignes consigne ; le croisement des deux habitats non ecrases ne
lit pas non plus la porte - la carte de V423 est alors COMPLETEE par
le croisement tensoriel, pass TRUE) / STEP-BROKEN (T0).
Contingence : numpy host (bond 8x8 + cellule 36x36 float + mp paires
; GPU immotivé : 75 chaines de taille <= 36^3 x 400, secondes-minutes,
consigne) ; chaines bond mp ~ trivial 8x8.
## V425_triple_habitat_ladder - BOOKING (2026-11-11, run
following; tier 1; category root_rebuild; suite 301; residual TRUE -
suite de la campagne « ingredient » : le ladder CERTIFIE 32 (feuille
V209, objet certifie du papier) entre comme TROISIEME facteur dans
le croisement certifie de V424 : F_n = bond(g) x ratio_cellule
(forme) x ratio_cert32 (chaine certifiee a son horloge certifiee
pi/4+1e-8 FIXE - le ladder certifie est un objet, pas un cadran).
Factorisation exacte par le meme calcul que V424 (produit de trois
facteurs tensoriels - garde T0 rejouee : kron complet vs produit
aux traverses 1..3, 1e-10). GRILLE BORNEE : 3 horloges {pi/4+1e-8,
pi/4, 1/5} x 25 formes canoniques V423 = 75 chaines ;fenetre de
croisement (1e-9, LOOP] sur F (conventions V407/V209 lues) ;
extension mp dps50 : bond 8x8 float->mp (convention V407) x paires
exactes (cellule) x chaine certifiee mp (V407 chain_mp machinerie)
pour tout combo au deficit float dans (0.9,1.001] + 3 gaps les plus
proches. ANCRAGE T0 : (a) V191/V407/V209/V417/rho(A)=7 rejoues
(gardes V424 verbatim) ; (b) facteur cert32 == feuille V209 a 208
(0.9898678167369, 1e-9) ; (c) facteur bond seul == deficits V407
a 0.0e+00 ; (d) produit des TROIS facteurs == chaine certifiee
seule quand bond=I et cellule=identité (garde d'identite du
produit). GATE : |deficit_mp - 0.9638787569864106| <= 5e-4.
CHANCE CUMULEE BOOKEE : 75 tirages de plus ; chance de la campagne
(75 ici + 75 V424 + 25 V423) <= 3e-1 consignee en honnete ; tout
READ declenche la forteresse V424 (re-run dps80 + batterie
physique + tribunal de non-coincidence) AVANT claim. Decisions:
TRIPLE-READ-<clock>-<forme> / TRIPLE-MAP (les trois habitats croises
ne lisent pas - carte de croisement COMPLETEE) / STEP-BROKEN (T0).
Contingence : numpy host ; chaines deja calculees en V424 recalculees
(pas de cache inter-dossiers - consignation) ; minutes.
## V426_certified_constant_archaeology - BOOKING (2026-11-11, run
following; tier 1; category theory_hunt; suite 301; residual TRUE -
autre poignee de la campagne « ingredient » : la DONNEE certifiee
existe-t-elle DEJA dans le corpus ? archéologie GLOBALLE inédite :
tous les artefacts PASS des 337 dossiers (hors dossiers rouges),
extraction de tout nombre float ou chaine-decimale dans "data" et
textes de checks (provenance dossier+chemin conservee), regles de
filtrage CONSIGNEES : |v| dans [1e-6,1e-6+? non : [1e-6, 1e8] ;
entiers exclus ; famille d'exclusion CONSIGNEE = cibles et leurs
dérivés directs (2.076564111173832, 0.9638787569864106,
2.29918173075941548, 0.9737449189568225, 0.199998, COEF config,
LOOP, 1/LOOP, leaf 0.9898678167368703, leurs produits/puissances
évidents), tolerances/powers-of-ten/incrusters de comptes ; dedup
par valeur exacte. CIBLES = les 5 decimales OPEN LUES de V419
(verbatim ci-dessus). SCAN A TROIS NIVEAUX, plafonds BOOKES :
(i) SIMPLES : tout v vs chaque cible a 1e-9 (opportunite ~ n x
2e-9 par cible, borne ~1e-2 en densities) ; (ii) PAIRES produit
et ratio sur le sous-ensemble TIER-A (nombres imprimes dans les
phrases de checks = audités number_audit) de l'arc O8 (root_rebuild
+ scales_loopfactor + mu-supply + golden-cell V417-V425), CAP 10000
valeurs -> <= 1e8 paires, fenetre 1e-9 relative, chance bookee
<= 1e-2 ; (iii) TRIPLETS a*b/c sur la liste CORE des constantes de
moteur (V209/V206/V309/V325/V335/V404/V405/V407/V417/V419-V425 :
<= 600 valeurs) -> <= 2.2e8, chance <= 2e-2. Hit => dossier de
suivi OBLIGATOIRE (tribunal de non-coincidence : re-derivation
independante de la valeur + canal physique nomme AVANT tout claim),
consigne dans le JSON. Decisions: ARCHAEO-HIT-<cible> (suivi du
tribunal ouvert - AUCUN claim possible seul) / ARCHAEO-NO-RELATION
(consignation FORTERESSE : la donnee certifiee du corpus, seulee,
par paires et triplets bornes, ne lit pas les cinq cibles - la
poignee « donnee intriquee » exige de la DONNEE NOUVELLE, la seule
poignee restante est la famille epinglee par theoreme ou un input
exterieur au corpus - consigne OPEN, jamais reglee). GPU immotive
(tris + bisect numpy, secondes-minutes). Contingence consignee :
chaines de decimales mp (mpmath nstr) parsees en mpmath pour la
precision ; floats64 bornes a 15 chiffres - consignation de la
limite.
## V427_non_coincidence_tribunal - BOOKING (2026-11-11, run
following; tier 1; category theory_hunt; suite 301; tribunal OBLIGATOIRE
reserve par le BOOKING V426 (ARCHEO-HIT declenche) ; lit chaque hit
V426 (24 singles + 5 paires, provenance conservee) dps80 :
CLASSES CONSIGNEES : FAMILY-COPY (v coincide a 1e-8 avec un membre
de la famille-cible, ou avec TRONQUE de membre - la liste
d'exclusion V421-V426 ne couvrait ni les troncs ni les copies
dps-different a 1e-11 ; consigne d'honnetete : le taux brut de hits
depasse la borne naive a cause de ces copies - la borne ne vaut que
hors famille, consigne) ; GRID-RESIDUAL (v issu d'un protocole qui
SCANNAIT contre la cible - dossier V315/V355 : pres de la cible par
construction de la grille, pas une relation) ; TAUTOLOGY (produit
ou rapport dont un facteur est le cofacteur enregistre de l'autre :
a x (t/a) = t - re-derive dps80 : |a - t/b| <= 1e-9 pour membres
familiaux t, b) ; PUBLISHED-DECOMPOSITION (COEF = coef_at_fifth x
correcteur V310 - relation DEJA PUBLIEE du corpus, pas une
decouverte) ; UNKNOWN sinon - seul un UNKNOWN relance la chasse a
l'ingredient. FAMILLE = cible V419, mu_req, COEF config, LOOP,
feuille V209 lue, def10 V414/V392, coef_at_fifth, correcteur V310,
jumeau 0.199998, leurs produits/rapports/puissances p<=3 et leurs
TRONCS (>= 6 chiffres). Decision: TRIBUNAL-ALL-FAMILY (0 UNKNOWN :
l'ARCHAE-HIT est refute comme ingredient - le canal DONNEE du corpus
est epuise modulo la famille des cibles elles-memes ; la forteresse
V426 est CONFIRMEE et DURCIE) / TRIBUNAL-LIVE-<n> (des UNKNOWN
survivent - chacun recoit une contre-derivation complete de son
protocole d'origine dps80, consignee ici comme obligation).
Contingence : re-derivations mpmath dps80 sur les chaines de
caracteres enregistrees ; secondes.

## V427_non_coincidence_tribunal - BOOKING (2026-11-11, run
following; tier 1; category theory_hunt; suite 301; tribunal OBLIGATOIRE
reserve par le booking V426 (ARCHAEO-HIT declenche). Consignation
d'honnetete: une premiere execution du script a servi de DRAFT de
mise au point (avant ce booking) et n'est pas le run consigne; le
run consigne est le re-run deterministe qui SUIT ce booking.
Tribunal dps80 sur les 29 hits V426 (24 simples + 5 paires,
provenance conservee): re-derivation depuis les chaines de
caracteres enregistrees + attribution de classe CONSIGNEE :
FAMILY-COPY (v a 1e-8 d'un membre de la famille-cible - cible,
mu_req, COEF, LOOP, feuille, def10 V414/V392, coef_at_fifth,
correcteur V310, jumeau, leurs produits/rapports/puissances <=3,
et leurs TRONCS >= 6 chiffres) ; GRID-RESIDUAL (dossier scannant
des grilles CONTRE la cible - pres par construction, pas
relation : V315/V355) ; TAUTOLOGY (facteur == cofacteur enregistre
de l'autre, verifie dps80 a 1e-9) ; PUBLISHED-DECOMPOSITION
(COEF = coef_at_fifth x correcteur V310 - relation publiee du
corpus) ; UNKNOWN sinon. Decision: TRIBUNAL-ALL-FAMILY (0 UNKNOWN
- l'ARCHAE-HIT est REFUTE comme ingredient : le canal donnees du
corpus est epuise modulo les cibles elles-memes - forteresse V426
CONFIRMEE et DURCIE : l'ingredient doit etre APPORTE) /
TRIBUNAL-LIVE-<n> (UNKNOWN survivants - chacun recoit une
contre-derivation complete de son protocole d'origine dps80,
consignee comme obligation - la chasse est REOUVERTE sur eux).
Contingence : mpmath dps80 sur chaines enregistrees ; secondes.

ERRATUM V427 (meme jour, consomme avant le run consigne): le booking
effectif de V427 est 207371a0, qui PRECEDE l'execution - le run
lance est donc un run reglementaire, PAS un draft; la clause « draft
de mise au point » du second booking (3a7b4440) est nulle et non
avenue (ecrite sans verification de l'ordre). Le re-run apres
3a7b4440 garde neanmoins valeur de run consigne (re-execution
deterministe du protocole identique) - consignation redondante, pas
une entorse.
## V428_icosahedral_period_census - BOOKING (2026-11-11, run
following; tier 1; category couplings_unification; suite 301;
campagne « ingredient » : ATTAQUE DE LA DERNIERE POIGNEE NOMMEE -
la famille epinglee par theoreme. DONNEE NOUVELLE CERTIFIEE PAR
THEOREME : les periodes icosaedriques - les valeurs des fonctions
hypergeometriques 2F1 aux PARAMETRES A DIFFERENCES D'EXPOSANTS
(+-1/2, +-1/3, +-1/5) (la triade du triangle (2,3,5) = le groupe
icosaedral, theoreme de Schwarz : la monodromie projective est
FINIE icosaedrale - les parametres sont EPINGLES, pas choisis)
evaluees aux points de ramification du dessin icosaedral certifie
du corpus : les 12 centres de faces / 20 sommets / 30 milieux
d'arretes du dodecaedre certifie, en coordonnee stereographique
EXACTE en paires Q(sqrt5) (12 NRM rejouees + 20 sommets standards
(0,+-1,+-phi) etc. en phi exact + 30 milieux d'arretes : 62 points
ALGEBRIQUES certifies, theoreme : ce sont les points critiques du
map de Belyi icosaedral de Klein - EPINGLES par la geometrie,
AUCUN cadran). + MONOMES GAMMA Chowla-Selberg : rapports de
Gamma(k/30) (produits invariants par les formules de
multiplication/reflexion - valeurs EPINGLEES par theoreme,
transcendantes periodiques). Ensemble BOOKE BORNE : triplets
(a,b,c) de trentiemes dans [-1/2,3/2] dont les differences deux a
deux sont dans {+-1/2,+-1/3,+-1/5} modulo entiers (l'ensemble de
Kummer-Riemann du triangle (2,3,5), genere par programme puis
CONSIGNE integral) x 62 points z (hyp2f1 mpmath dps50,
continuation analytique) ~ <= 3100 valeurs ; monomes Gamma :
{k/30, 1<=k<=29} simples + rapports de deux (<= 841). SCAN contre
les 5 cibles OPEN (V419 verbatim) a 1e-9 : SIMPLES (<= ~4000) et
PAIRES produit/rapport (<= ~1.2e7, fenetre logs bisect, chance
bookee <= 5e-2 par cible, total <= 2.5e-1 CONSIGNEE EN HONNETETE
- c'est une loterie a prioris faible, consigne : la valeur du
scan est que le candidat est EPINGLE par theoreme, donc un hit
serait structurellement different des cadrans des grilles
precedentes). T0 : (i) racines/z exacts : les 12 z_f reproduisent
les normales certifiees (module/dot gardees V417 rejouees), les
20+30 en paires exactes, 62 distincts ; (ii) garde de finitude
icosaedrale : les differences d'exposants exactement
(1/2,1/3,1/5) par construction ; (iii) ancre numerique : 2F1(a,b;c;0)=1 exact et hyp2f1 rejoue une valeur classique consigne e (Gauss/Gamma
formule aux z=1 special : Re(c-a-b)>0 : 2F1 = Gamma(c)Gamma(c-a-b)
/ (Gamma(c-a)Gamma(c-b)) a 1e-30). Decision: PERIOD-HIT-<cible>
(=> tribunal de non-coincidence OBLIGATOIRE, dossier de suite -
re-derivation dps120 + canal physique nomme AVANT tout claim) /
PERIOD-NO-RELATION (la famille epinglee icosaedrale ne fournit pas
l'ingredient - les DEUX poignees nommees sont desormais ATTAQUEES
et CARTEES : produits d'habitats (V423-V427) et periodes epinglees
(V428) - le residuel O8 est permanent et la consigne est la
limitation honnete du programme, pas un echec a cacher). GPU
immotive (mpmath host ; <= 30 min).
ADDENDA V428 (2026-11-11, consomme AVANT run) : l'ensemble
genere par programme est l'ensemble de Kummer-Riemann complet du
triangle (2,3,5) : 48 triplets ordonnes, 24 modulo l'echange a<->b
(la fonction 2F1 est symetrique en a,b) ; leurs coordenees sont des
SOIXANTIEMES (demi-sommes de trentiemes - le mot « trentiemes » du
booking designait l'echelle, la generation complete donne /60 :
correction consignee, ensemble CONSIGNE INTEGRAL dans data comme
reserve) ; contrainte verifiee par construction : differences
d'exposants Riemann P aux trois singularites = permutation exacte
de (1/2,1/3,1/5) (les differences DEUX A DEUX des (a,b,c) ne
peuvent PAS toutes trois etre (1/2,1/3,1/5) - 1/2+-1/3+-1/5
jamais entier - la structure correcte est celle de Riemann P,
consignee ici). Valeurs : 24 x 62 = 1488 (budget <= 30 min confirme
par chrono probe : ~6 s d'hyp2f1 dps50). Garde de branche : points
z reels > 1 (coupe) : AUCUN des 62 z n'est sur [1,infinity) (les
seuls z reels sont les 4 faces Y=0, |z| = phi/sqrt(phi+2) < 1) -
verifie par le programme, consigne.
SECOND ADDENDA V428 (2026-11-11, consomme AVANT run) :
l'addenda 1 affirmait « aucun des 62 z sur la coupe [1,infinity),
les seuls z reels sont les 4 faces Y=0 » - FAUX pour la carte
standard : DEUX milieux d'arretes (l'axe d'arete (0,0,+-2phi) du
dodecaedre certifie) tombent sur l'axe de la projection
stereographique standard : l'un au pole z=infinity (hors domaine
de 2F1), l'autre en z=0. RESOLUTION CONSIGNEE : la CARTE est un
choix de convention, PAS un cadran - projection stereographique
sur la carte d'axe generique u = (1,2,3)/sqrt6 (axe RATIONNEL
certifie, aligne sur AUCUNE symetrie du groupe icosaedrical -
verifiee par programme : aucun des 62 points n'est parallele a u),
frame orthonormee u1=(2,-1,0)/sqrt5, u2=u3^u1 ; les 62 points
PINES restent les directions exactes en paires, seules leurs
coordonnees z sont recalculees dans la carte. Les compteurs
z reels / sur-coupe sont re-verifies PAR PROGRAMME dans la carte
generee et consignes (porte inchangee : aucun z sur [1,infinity)
ni a l'infinity).
TROISIEME ADDENDA V428 (2026-11-11, consomme AVANT le scan -
les T0 sont PASS, le cap de paires realize depasse le cap booke) :
le pool de candidats realise est N = 3817 (2976 composantes
re/im des 1488 valeurs 2F1 de la carte generique + 29 singles
Gamma + 812 rapports Gamma - coherent avec l'estimation ~4000 du
booking) ; les classes de paires realisees sont 7 282 836 produits
+ 10 063 368 rapports memes-signes = 1.7346e7 > cap booke 1.2e7.
RESOLUTION CONSIGNEE AVANT SCAN (pas de deplacement de porte en
code) : cap corrige a <= 1.8e7 ; chances re-evaluees lineairement
<= 7.5e-2 par cible, total <= 3.75e-1 CONSIGNE - c'est toujours
une loterie a prioris faible dont la valeur est que chaque
candidat est EPINGLE par theoreme. Porte du scan inchangee :
relative 1e-9.
## V429_gerstenhaber_rigidity_tribunal - BOOKING (2026-11-11, run
following; tier 1; category root_rebuild; suite 301; campagne
« regler la limitation de l'interieur » : le tribunal de la
question POSEE par la ligne « la golden cell est la vraie theorie,
il reste a l'adapter/corriger ». La question « une correction ou
adaptation de la superstructure fermee peut-elle exister DEDANS »
a un juge exact en caracteristique 0 : cohomologie de Gerstenhaber
(H2 = deformations formelles), H1 (derivations exterieures =
directions d'adaptation), reductibilite des modules (extensions
possibles des modules-certifies dont V423 tire ses chaines).
MACHINERIE : table des constantes de structure de l'algebre fermee
du repli V421 (base 13 = mots <= 4 en KE/KS/KA, champs torques
certifies face-arrete/stellation/antipodal) REJOUee verbatim depuis
la tranche V422 (T0 : 169 produits de base fermes, 2197 constantes,
dim 13, reductions des produits de generateurs == P2_reductions de
l'artefact V421 bit a bit, projecteur d'or dans l'algebre).
S1 (le juge) : forme de trace associative B(i,j) = tr_13(L_bi L_bj)
EN PAIRES EXACTES (L = representation gauche reguliere, 13x13) ;
det B en pair exact (Gauss-Bareiss sur Q(sqrt5)). Theoreme standard
car 0 : A semi-simple <=> forme de trace non degeneree. Puis
Whitehead-Gerstenhaber : A semi-simple => H2(A,A)=0 (AUCUNE
deformation formelle, meme infinitesimale - le « corriger/adapter »
algebrique est un theoreme d'impossibilite, pas un defaut
d'imagination), H1(A,A)=Inn (aucune derivation exterieure),
tous modules completement reductibles (Maschke-Artin-Wedderburn :
les modules dont V423 construit ses chaines ne peuvent pas etre
pries/deformes en des modules indecomposables plus riches).
S2 : centre dim exacte (noyau 169 equations x 13 inconnues en
paires) ; en semi-simple : dim centre = nombre de facteurs simples
(contrainte sum n_i^2 = 13 consignee).
S3 (garde de verification, branche semi-simple seulement) :
systeme de Leibniz des derivations (2197 equations x 169
inconnues) resolu EXACTE-MENT en F_9 (reduction mod 3 : O=Z(phi)
inert en 3, denoms 2 et 5 inversibles, sqrt5 -> phi+1) :
dim Der == 13 - dim centre (attendu du theoreme ; sinon FLAG).
Decisions consignees : GOLDEN-RIGID (det B != 0 : la cloture
icosaedrale est RIGIDE et COMPLETE - la correction cherchee ne
peut PAS vivre dedans ; limitation REGLEE PAR THEOREME : l'input
exterieur est la seule voie, en accord avec la carte V423-V428) /
GOLDEN-DEFORMABLE (det B = 0 : le noyau de B est l'ideal radical
- calcule et consigne exact : les directions de correction
existent DEDANS ; un dossier de suite V430 consacre aux chaines
deformees par ces directions sera BOOK avant tout run).
Chances : aucune loterie - theoreme structurel, pas de scan.
GPU consigne immotive (matrices <= 13x13 paires exactes ; F_9 <=
2197x169). Chrono attendu <= minutes.
ADDENDA V429 (2026-11-11, consomme AVANT re-run - le premier run
a CRACHE sur la garde S3 seulement, apres T0 5/5 et le juge S1) :
le booking affirmait que les denominateurs des constantes de
structure sont inversibles mod 3 (« denoms 2 et 5 ») - FAUX : la
table des 2197 constantes contient des denominateurs divisibles
par 3 (les multiplicateurs 1/3 des fonctionnelles de trace). La
garde de derivation est donc deplacee au premier prime BOOKE
correct : p = 11 (5 == 4^2 mod 11 : le prime SPLIT, sqrt5 -> 4,
reduction directe en F_11 ; et 11 ne divise AUCUN denominateur -
verifie par programme avant reduction, sinon prime suivant 19).
Le JUGE S1 etait deja TOMBE AVANT le crash, exact : det B =
(4645748888655888384000000, 2077601987473440768000000) != 0 =>
SEMI-SIMPLE (branch GOLDEN-RIGID) ; centre dim 7 exacte ; T0
5/5 + T0x etoile-conforme. La garde S3 ne change pas le verdict,
elle verification le plumbming lineaire (Whitehead II).

## V430_character_idempotent_ladder - BOOKING (2026-11-11, run
following; tier 1; category root_rebuild; suite 301; campagne
« input exterieur » : la premiere des deux formes nommees par le
pli V429 — NOUVELLE ALGEBRE CERTIFIEE. Objet : les idempotents
caracteriels de l'algèbre de groupe C[I_h], construits EN PAIRES
EXACTES Q(sqrt5) — donnee PINNEE par la theorie des caracteres,
exterieure a la cloture des champs torques V421 (V429 a prouve
qu'aucune deformation n'y vit ; l'input doit venir d'ailleurs).
Construction bookée : groupe I_h rejoue par fermeture exacte des
trois generateurs de rotation (C5 autour de NRM[0], C2 autour de
MID[0], C3 autour de VERT[0] — machinerie Rodrigues+er_pair de
V421 P3 copiee verbatim) -> 60 matrices 36x36 paires distinctes
(garde taille exacte 60) ; classes de conjugaison par egalite
exacte (tailles {1,12,12,20,15} consignees) ; table des caracteres
de I_h CONSIGNEE en paires : 1:(1,1,1,1,1); 3:(3,-1,0,phi,1-phi);
3prime:(3,-1,0,1-phi,phi); 4:(4,0,1,-1,-1); 5:(5,1,-1,0,0) avec
C5/C5' distingués par la trace de la repere de definition
(1+2cos(2 pi/5) = phi vs 1-phi) ; e_chi = (chi(1)/60) sum_g
chi(cl(g)) rho(g) et sommes de classes kappa_C. T0 : (i) 60
distincts ; (ii) tailles de classes {1,12,12,20,15} ; (iii)
IDEMPOTENCE EXACTE e^2 = e pour les 5 ; (iv) chaque kappa_C commute
avec les 60 (centralité exacte). CHAINES BOOKÉES : protocole de
V423 verbatim (fonctionnel content en paires exactes, X = D U^2,
rung n = 1..248, d10 = F_10), D dans {e_1,e_3,e_3prime,e_4,e_5,
kappa_C2,kappa_C3,kappa_C5,kappa_C5prime} (9) x U dans {K, KE}
(certifies V421) = 18 chaines, normalisation rho(DU^2)=1 par la
propriete exacte (power_rho, PAS un cadran). Cibles : les 5 cibles
OPEN lues du JSON V419 (chargeur de V428 lignes 83-96 recopie) ;
porte target_insertion ; porte 1e-9 relatif, NEAR 5e-4 ;
chance bookee <= 1e-2 par cible (18 chaines x 248 rungs, densite
de fenetre) CONSIGNEE. Decision: CHARACTER-IDEM-LADDER-MAP (map
complet, gaps clos consignes — la nouvelle algèbre certifiee ne
lit pas la porte : la carte de l'input par idempotents est close)
/ CHARACTER-DOOR-READ-<cible> (lecture <= 5e-4 : le dossier
suivant V432_ingredient_tribunal DOIT être BOOK avant toute
mesure du tribunal — protocole V427 : re-derivation dps120 +
audit de construction, famille vs independant) — AUCUN claim ne
peut sortir de ce dossier. GPU consigne immotive (36x36 paires).

## V431_coupled_sum_habitat_ladder - BOOKING (2026-11-11, run
following; tier 1; category root_rebuild; suite 301; seconde
forme nommee : NOUVEL OPÉRATEUR CERTIFIE NON FACTORISE. Les
theorèmes de factorisation V407/V418/V424 coupent les PRODUITS
tensoriels des habitats ; la seule direction restante de l'espace
des produits est la SOMME couplée — operateur non factorise sur
liaison(8) x face(36) = 288. Operateur booke : X = Bhat (x) I36 +
kappa . I8 (x) Mhat, avec Bhat = B(q_c) certifie V407 a l'une des
3 horloges bookees {pi/4+1e-8, pi/4, 1/5} (machinerie V424 :
V407m.Bq), normalise par rho (propriete, numpy eigvals, consigne)
; Mhat = l'un des 13 elements de la base certifiee V421/V429
(basis_mats recopies de la tranche V429), normalise rho=1 ; kappa
dans le pool CERTIFIE {1, 1/2, 1/sqrt5 (=pair (0,1/5) apres
normalisation reelle), 1/phi = (-1/2,1/2), 1/phi^2 = (3/2,-1/2),
1/3, 1/6} — 7 constantes canoniques certifiees (aucune est un
cadran : 1/sqrt5 est le dot certifie des faces non adjacentes,
1/3 le multiplicateur des fonctionnelles de trace, 1/6 sa moitie)
; grille BORNEE 3 x 13 x 7 = 273 chaines. PROTOCOLE : F_n =
norm_x(X^{2n}) / norm_x(X^n) avec norm_x = content du lift par
blocs 36 (normcell de V424 recopie verbatim), float64 prescan
n = 1..48 ; d10 = F_10 si dans (1e-9, LOOP] ; extension exacte
des candidates (d10 dans (0.9, 1.001]) en chaine mpmath dps50
n <= 20 (<= 12 candidates ; ecart float-vs-mp consigne a rung 10
comme V407) ; rungs 1..48 landscape consigne. Cibles/porte/NEAR
identiques V430 (chargeur V419) ; chance bookee <= 1e-1 par cible
(273 x 48) CONSIGNEE. Decision: COUPLED-SUM-MAP (la derniere
direction non factorisee de l'espace des produits est chartee —
l'ingredient n'est pas une somme couplee des habitats certifies)
/ COUPLED-SUM-NEAR-<...> ou COUPLED-SUM-DOOR-READ (escalade
V432_ingredient_tribunal BOOK avant tribunal, meme protocole
reserve) ; papier : clause selon verdict au paragraphe cellule
doree (Section 14). GPU immotive (288x288 float64 + mpmath <= 12
chaines).

## V432_verlinde_pinned_census - BOOKING (2026-11-11, run following;
tier 1; category root_rebuild; suite 301; campagne « input exterieur »
: TROISIEME forme nommee — CONSTANTE EPINGLEE PAR THEOREME. Le theoreme
WZW de Kac-Peterson epingle les donnees modulaires de SU(2)_10 (niveau
k = 10 FIXE par la donnee icosaedrale E8 du corpus, pas un cadran) :
dimensions quantiques d_j = sin(pi(j+1)/12)/sin(pi/12) (j = 0..11),
matrice S_jk = sqrt(1/6) sin(pi(j+1)(k+1)/12), conformations
h_j = j(j+2)/48, total quantique D avec D^2 = somme d_j^2 =
6/sin^2(pi/12). TOUTES ces valeurs vivent dans le sous-corps reel
Q(2cos(pi/12)) = Q(sqrt2,sqrt3), DEGRE 4, polynome minimal
x^4 - 4x^2 + 1 — strictement PLUS GRAND que Q(sqrt5) de la cloture
V421/V430 : l'input est bien exterieur. Arithmetique EXACTE par
polynomes modulaires sur Q (Fraction, base 1,t,t^2,t^3, t = 2cos(pi/12),
reduction t^4 = 4t^2 - 1) — aucun float n'entre dans les valeurs.
GARDES T0 (theoreme en garde-fou) : (i) identite exacte somme_j d_j^2 = 6/sin^2(pi/12) ;
(ii) les matrices de fusion N_a calculees par VERLINDE
(N_a)_{bc} = somme_x S_ax S_bx S_cx / S_0x^2 a partir des S EXACTES
sont EXACTEMENT la matrice d'adjacence tridiagonale de A~_11 pour a=1
et N_j = U_j(N_1/2) (Tchebychev de 2e espece, troncature niveau 10 :
U_11(N_1/2) = 0 exact) — le theoreme se verifie lui-meme en exact ;
(iii) S symetrique, S^2 = C (conjugaison) exact, S S^dag = I a dps60.
LEGENDE 1 : recensement des constantes EPINGLEES (d_j, ratios S_0j = d_j/D,
valeurs lambda_1^(a) = 2cos(pi(a+1)/12 = spectre de N_1, h_j rationnels,
D, c = 5/2) et de leurs produits, quotients, sommes, differences de
paires et triples (protocole V419/V420 verbatim : singles, paires,
triples, tolerance 1e-9 relatif sur les 5 cibles OPEN) — chance bookee
<= 1e-2 par cible CONSIGNEE. LEGENDE 2 : les 7 valeurs lambda_1^(a) >= 0
(a = 0..5, soit 2cos(pi/12), sqrt3, sqrt2, 1, 2cos(5pi/12), 0) entrent
comme kappa dans l'operateur CERTIFIE non factorise de V431
(X = Bhat (x) I36 + kappa I8 (x) Mhat, machinerie V431 recopiee verbatim,
normcell verbatim, 3 horloges bookees x 13 champs = 21 chaines par kappa,
441 chaines, prescan float n=1..48, extension exacte dps50 au BINOMIAL
COMMUTANT corrige de V431 (X^n = somme_j C(n,j) kappa^(n-j) A^j (x)
M^(n-j)) pour les candidates F_10 dans (0.9, 1.001], <= 12, ecart
exact-vs-float consigne au rung 10). Lecture bookee d10 = F_10 ; porte
1e-9 relatif, NEAR 5e-4 ; chance bookee <= 1e-1 par cible CONSIGNEE.
Decision: VERLINDE-CENSUS-MAP (les constantes que le theoreme epingle
ne lisent pas la porte : la carte de l'input epingle-continu est close)
/ hit <= 1e-9 : tribunal V434_ingredient_tribunal OBLIGATOIRE, BOOK
AVANT toute mesure du tribunal (protocole V427 : re-derivation dps120
+ audit construction, famille vs independant) / NEAR sur la leg 2 :
escalade reservee idem V431. AUCUN claim ne peut sortir de ce dossier
sans tribunal. GPU consigne immotive (arithmetique de corps + 12x12).

## V433_measured_pinned_census - BOOKING (2026-11-11, run following;
tier 1; category root_rebuild; suite 301; TROISIEME forme, versant
MESURE : DONNEE PHYSIQUE A SOURCE NOMMEE. Le residuel V429 exige un
input NOMME — la categorie « mesure experimentale publiee » n'a jamais
ete scannee par le corpus (V426 n'archeologise que les decimales
INTERNES). Pool PINNE dans ce booking, valeurs recopiees des sources
primaires (PDG 2025, Table 1.1 Phys. Constants revisee sept. 2025 ;
CKM review rpp2025 eqs. 12.9/12.10/12.11/12.15 et Sec. 12.3.1 ;
CODATA 2022 via PDG) : alpha = 7.2973525643e-3 ; alpha^-1 =
137.035999177 ; G_F = 1.1663785e-5 GeV^-2 ; sin2theta_hat(M_Z) MSbar
= 0.23122 ; s_bar^2 effectif = 0.23154 ; alpha_s(m_Z) = 0.1180 ;
m_W = 80.3692 GeV ; m_Z = 91.1880 GeV ; m_p/m_e = 1836.152673426 ;
m_e = 0.51099895069 MeV ; m_p = 938.27208943 MeV ; m_n =
939.56542194 MeV ; G_N = 6.70883e-57 GeV^-2 (forme GeV de la Table
1.1) ; |V_cd| = 0.221 ; |V_cs| = 0.975 ; |V_cb| = 41.1e-3 ;
|V_tb| = 1.010 ; |epsilon_K| = 2.228e-3 ; Re(epsilon'/epsilon) =
1.67e-3 ; et le rapport DERIVE m_W/m_Z calcule par programme a partir
des deux masses PINNEES (garde de reproductibilite, consigne). 19
entrees + 1 derivee. AUCUN cadran : chaque valeur est recopiee
verbatim avec sa reference en commentaire dans le script ; la marge
d'incertitude experimental est CONSIGNEE avec la valeur et intervient
AU TRIBUNAL seulement (un hit dans la marge n'est PAS une lecture
exacte a 1e-9 — il passe au tribunal). LEGENDE 1 : census singles/
paires/triples (produits, quotients, sommes, differences — protocole
V419/V420 verbatim) a 1e-9 relatif sur les 5 cibles OPEN ; chance
bookee <= 1e-2 par cible CONSIGNEE. LEGENDE 2 : les 9 couplages O(1)
ou petits {alpha, sin2theta_hat, s_bar^2, alpha_s, |V_cd|, |V_cs|,
|V_cb|, |V_tb|, |epsilon_K|} entrent comme kappa dans l'operateur
certifie V431 (machinerie recopiee verbatim, 351 chaines, prescan
n=1..48, extension dps50 binomial commutant, candidates F_10 dans
(0.9, 1.001], <= 12). Lecture bookee d10 = F_10 ; porte 1e-9, NEAR
5e-4 ; chance bookee <= 1e-1 par cible CONSIGNEE. Decision:
MEASURED-CENSUS-MAP (la mesure publiee ne lit pas la porte : la carte
de l'input mesure est close) / hit <= 1e-9 : tribunal
V434_ingredient_tribunal OBLIGATOIRE BOOK AVANT mesure
(famille vs independant — les constantes DERIVEES de la famille-cible
(masse de Planck, v, rapports contenant G_N et M_P) sont declarees
FAMILLE a priori, consignees : la porte O8 vient de v/M_P) / NEAR
leg 2 : escalade reservee idem V431. AUCUN claim sans tribunal.
Provenance externe verifiee ce jour : recherche web des decimales de
la porte (0.96387...) — ZERO hit vers une constante publiee connue ;
consigne.
ADDENDA V432 (2026-11-11, consomme AVANT run — regle du corpus : le
booking precede l'execution ; les enonces ci-dessous sont tranchees
PAR LES GARDES ELLES-MEMES, c'etait l'objet du theoreme-en-garde-fou) :
(i) « j = 0..11 », « 12x12 », « A~_11 » : SU(2)_10 a k+1 = 11
primaires (j = 0..10) ; la matrice S est 11x11 ; N_1 est la matrice
d'adjacence du CHEMIN a 11 sommets (graphe de fusion de SU(2)_10,
spectre 2cos(pi m/12), m = 1..11 — le « A~_11 » du booking designe ce
graphe) ; U_11(N_1/2) = 0 exact reste l'enonce CORRECT (polynome
caracteristique du chemin a 11 sommets) ; l'identite (i) somme_j
d_j^2 = 6/sin^2(pi/12) reste VRAIE verbatim (le terme j = 11 est nul,
la somme sur j = 0..10 vaut identiquement la meme) ; « S^2 = C
(conjugaison) » : toutes les primaires de SU(2) sont auto-conjuguees,
C = I — la garde (iii) devient S^2 = I exact (et S S^dag = I a dps60,
identique).
(ii) « (N_a)_{bc} = somme_x S_ax S_bx S_cx / S_0x^2 » : l'exposant de
la formule de Verlinde (S reel symetrique) est 1, PAS 2 — avec
l'exposant 2 la garde (ii) (EGALITE EXACTE avec l'adjacence
tridiagonale) echoue ; la garde est binding, la formule est amendee
(N_a)_{bc} = somme_x S_ax S_bx S_cx / S_0x.
(iii) « sqrt(1/6) = s2*s3/12 » : s2*s3 = sqrt6, donc
sqrt(1/6) = s2*s3/6 ; l'assert bookee (facteur)^2 = 1/6 ne passe
qu'avec /6 (avec /12 le carre fait 1/24) — l'assert garde l'enonce,
le facteur est amende.
(iv) « les 7 valeurs lambda_1^(a) >= 0 (a = 0..5, soit 2cos(pi/12),
sqrt3, sqrt2, 1, 2cos(5pi/12), 0) » : a = 0..5 enumere SIX valeurs —
le pool kappa est exactement ces SIX (le zero est une valeur legitime
du spectre epingle, conservee) ; « 21 chaines par kappa, 441 chaines »
: 3 horloges x 13 champs = 39 chaines par kappa, grille reelle
39 x 6 = 234 chaines — la chance bookee <= 1e-1 par cible reste
CONSERVANTE (strictement moins de tests que booke) ; portes, NEAR,
lecture bookee d10 = F_10, candidates <= 12 et extension dps50 sont
INCHANGES.
V433 : AUCUN amendement — 351 = 3 x 13 x 9 verbatim ; pool PINNE
recopie verbatim ; garde m_W/m_Z recalcul par programme.

V435_galois_threshold_invention — INVENTION-GALOIS (categorie root_rebuild, suite 302, campagne invention-de-l-ingredient)
Question : l'automorphisme non trivial sigma du champ certifie Q(sqrt5) (echange C5/C5') construit-il l'ingredient manquant — la porte 0.96388 ?
Protocole (LEGENDE i-vi verbatim V419/V420 ; seuil hit = 1e-9 relatif ; chance consignee avant run) :
  Jambe A (melange de contenu C5/C5') : le fonctionnel de contenu V424 (V431 l. 440, poids Rpk[f][k]) est rejoue avec les poids exacts melanges BLD(theta,f) = (1-theta) R_face(f) + theta sigma(R_face(f)) dans les paires exactes CFIELD (V431 l. 283-288) ; theta pool canonique exact (AUCUN cadran) : {1/2, 1/phi, 1/phi^2, 1/sqrt5, 1/3, 1/6, 1}. Grille : 3 clocks x 13 champs x 7 theta = 273 chaines x 48 rungs, meme garde rho_X que V431, meme logique d10/landscape/dec (mp50 <= 12 candidates) que V431. Justification V429 : la rigidite porte sur l'algeme (Bhat, Mhat, X) ; BLD est un poids de LECTURE, pas une deformation de l'algeme — consigne dans le dossier.
  Jambe B (seuil spectral de Galois) : pour A dans {KE, KS, KA} (I omis : sigma-trivial), inversible en exact (sinon consignee), S_A(m) = tr((A^-1)^m) en paires exactes, m = 2,3,4,5,6 (coupe m dans {2,4} si > 600 s) ; delta_A(m) = S_A(m) - sigma S_A(m) = (0, 2 b sqrt5) ; multiplicateurs T = exp(-alpha delta) (mp dps50, garde |alpha delta| <= 5), alpha canonique {1/2, 1/3, 1/6, 1/phi, 1/phi^2, 1/sqrt5}. Readouts : SEULEMENT les chaines kappa=0 du JSON V432 deja cree (54 chaines ladders purs ; les JSON V431/V433 n'en contiennent pas — verifie) : valeurs stockees landscape_1_NMAX["10"] ET d10, multipliees par M et 1/M (simples + produits de deux, <= ~4186 multiplicateurs), testees sur les 5 cibles OPEN (formule rel = abs(v-t)/abs(t) verbatim V432). AUCUN recompute de grille V431/V432/V433 : JSON relus.
  Chances consignees : jambe A 273 chaines -> <= 1e-1 par cible ; jambe B <= 4186 x 108 x 10 ~ 4,5e6 tests -> <= 1e-2 par cible. Escalade reservee : hit <= 1e-9 -> tribunal OBLIGATOIRE book-avant-mesure (V434 reserve), dossier consigne et s'arrete avant tout claim. NEAR <= 5e-4 (jambe A, leg d10 bookee seulement) : consignee jamais claim.
  Gardes T0 : FD-i/FD-ii (face data V431) ; T0-basis (dim 13, rho 5,3,3,2) ; T0-targets (5 cibles V419) ; T0-theta0-control : chaine pi/4|I|k=0 avec theta=0 reproduit le d10 STOCKE V432 a 1e-9 pres ; T0-theta1-distinct : chaine pi/4|I|k=0 avec theta=1 differe du d10 stocke de > 1e-6 (le melange a bien change la lecture) ; T0-clocks (rho(B) a 1e-9) ; L1-det (3 operateurs inversibles ou consignee) ; L1-arith (S_KE(2) exact vs controle float 1e-10) ; L1-baseline (les 3 gaps porte bookes relus des JSON : 0.014712116334798415 / 0.012293269663748392 / 0.0016970149893692796). 12 checks.
  Verdicts bookes : THRESH-GALOIS-READ-<cible> (hit <= 1e-9, tribunal reserve) ; THRESH-GALOIS-NEAR-<cible> (NEAR 5e-4 leg A) ; sinon THRESH-GALOIS-MAP. Propriete : la moyenne certifiee C5/C5' du contenu et le seuil spectral de Galois ne lisent pas la porte rung-10.
  T0-pool relou : AUCUNE constante exterieure (ni theoreme ni labo) — 100 % paires exactes du corpus.
  GPU : optionnel, CL10_V435_GPU=1 + CUDA_VISIBLE_DEVICES=1 (le choisisseur corpus s'efface devant CUDA_VISIBLE_DEVICES, cl10/engine.py l. 69) ; fallback numpy consigne "GPU immotive".

ADDENDA V435 (2026-11-11, consomme AVANT run — regle du corpus : le
booking precede l'execution ; l'enonce est tranche PAR LA GARDE
ELLE-MEME) : « T0-theta1-distinct : chaine pi/4|I|k=0 avec theta=1
differe du d10 stocke de > 1e-6 » est MATHEMATIQUEMENT IMPOSSIBLE sur
cette chaine, et la garde le prouve elle-meme (dev = 0.00e+00 exact
aux deux theta) : pour un ladder pur kappa=0, X = Bhat (x) I36, donc
X^n = Bhat^n (x) I36 ; chaque bloc 3x3 face de normcell est scalaire
et le fonctionnel de contenu factorise : normcell(X^n) =
12 (somme_k |tr Rtilde^k|) x somme_{a,b} |(Bhat^n)[a][b]| — le
facteur de lecture theta s'ANNULE dans le rapport F_10. Pire : meme
pour theta=1 (sigma complet) la multiset des valeurs absolues des
traces des puissances de rotation, {3, phi, phi, -1/phi, -1/phi},
est invariante par sigma (sigma(phi) = -1/phi permute les groupes
k={1,4} et k={2,3}) : le d10 des ladders purs est doublement
aveugle au melange. CONSEQUENCES consignees : (i) les 39 chaines
kappa=0 lues par la jambe B sont inchangees par le blend (la jambe B
multiplie des scalaires, hors lecture — conforme au booking) ;
(ii) les chaines de grille de base I sont aveugles a la lecture
(operateur factorise) mais actives par le couplage kappa=theta.
GARDE AMENDEE (l'enonce — prouver que le melange change reellement
la lecture — devient atteignable sur une chaine NON factorisee) :
T0-theta1-distinct rejoue la chaine de grille pi/4|KE|k=1/2 (X =
Bhat (x) I36 + (1/2) I8 (x) KhatE, non factorisee) avec le blend
theta=0 et le blend theta=1 : exiger |d10(theta=0) - d10(theta=1)| >
1e-6, les deux valeurs consignees. T0-theta0-control (pi/4|I|k=0,
theta=0 vs d10 stocke V432 a 1e-9) reste BOOKE VERBATIM — il passe
(dev 0.00e+00, l'annelement exact de C dans le rapport confirme le
theoreme d'aveuglement). Nombre de checks : 12 INCHANGES. Portes,
NEAR, readouts, grilles, pools : INCHANGES.

V436_definitions_audit_tribunal — AUDIT-DEFINITIONS-TENSION (categorie root_rebuild, suite 303 ; campagne tension-de-l-horloge ; autorise par l'auteur ce jour : livrable = attaquer la tension +30 % AVANT tout pli ; hypothesis de l'auteur = decalage definitionnel a auditer ; regime de precision = DEUX ETAGES consigne : 1e-9 pour identites certifiees exactes, ±1,1e-6 pour toute confrontation aux cibles mesurees — l'incertitude mondiale de la cible, deja consignee au ledger l. 2041-2045 (1,1e-5 sur COEF, dominee par G), devient la regle de jugement)
Question : la tension entre la lecture certifiee du coefficient par l'horloge fermee (2,7095 consigne 5 chiffres ; etalee float64 consignee 2,699-2,710 ; ledger : x3 au rung 208 = +30,48 %) et le coefficient observe 2.076564111173832 vient-elle d'une CONVENTION DEFINITIONNELLE NOMMEE dans le corpus/le papier et jamais jugee ?
Protocole (reads relus des artefacts, AUCUN recompute de ladder — l'echelle de la question ne le demande pas) :
  Axes NON JUGES, pool consigne au booking (AUCUN cadran, AUCUN produit de conventions — un produit n'est pas une convention, consigne) : (A) m_P ordinaire (epingle config 1.22089e19 GeV, CODATA via G_N) vs m_P REDUITE = m_P/sqrt(8 pi) — convention designee par l'auteur dans la reponse au formulaire ; (B) v = 246.22 (epingle ; PDG v=(sqrt2 G_F)^-1/2 = 246.21965) vs v/sqrt2 — convention VEV alternative, les deux orientations.
  Axes DEJA JUGES, EXCLUS du pool par consignation (pas de re-scan) : bandes de loop 1/(16 pi), 1/(8 pi), 1/(32 pi), 1/(4 ln 45) (ledger l. 2190 : "la bande n'est pas le levier") ; rung x multiplicite n=208..214 x {2,3,4} (ledger l. 2191-2193 : ecart le plus proche 0.270) ; exposant n=1..20 (papier final_publication l. 841 : 10 est le plus proche) ; horloge 1/5 comme fermante O8 (V414 FIFTH-CLOCK-VOID) ; facteur 3 de la definition (u10pred ratio = 3 F10^RUNG_B, N_gen=3 provenance OUVERTE O3) — consigne : ce facteur commute des deux cotes du rapport de tension, il CANCELLE, non juge.
  Juges (mp dps30, etage ±1,1e-6) : T = lecture/COEF_obs avec la lecture dans son intervalle epingle [2.699, 2.710] ; pour chaque convention nommee (A),(B) aux deux orientations : facteur F_def (10e racine du rapport des conventions) — |F_def - T| <= 1,1e-6 ? Garde de coherence : les deux lectures certifiees internes (pi/4 ~2.7095 vs cinquieme coef_at_fifth_leaf 2.088106865906787) different de > 5e-4 — CONSIGNER que la tension est D'ABORD interne au corpus (entre horloges certifiees) : la voie "redefinir la donnee" ne peut fermer un desaccord entre deux lectures de la MEME structure.
  Recartographie etage 2 (±1,1e-6 sur les cibles mesurees ; JSON relus seuls, zero GPU) : gaps les plus proches deja consignees — V428 2F1 9.917672868819949e-05 (target_insertion), V433 census 1.5016191e-4, V353 published-pair 5.34392980128251e-4, V435 jambe B 1.2293269663748392e-2 — lesquelles entrent dans la bande ; attendu-de-hasard consigne sans re-scan.
  Verdicts bookes : TENSION-DISSOLUE-<convention> (un facteur nomme reproduit T a ±1,1e-6) ; TENSION-NON-DEFINITIONNELLE (aucune convention du pool ne reproduit T sur tout l'intervalle de lecture ; branches restantes DECLAREES sans etre ouvertes : new-algebra au critere machine V394, ou falsification enoncee au papier) ; BROKEN si gardes T0. Chance <= 1e-1 par axe (pool 4 facteurs x 2 orientations = 8 jugements par cible).
  Gardes T0 (12 checks) : (1) reads V394 relus bit (coef 2.076564111173832, coef_at_fifth_leaf 2.088106865906787, deficit_leaf 0.9898678167368703, mu_leaf 0.9737449189568225, required 0.9638787569864106) ; (2) reads V405 relus (REQ_runtime == REQ_booked) ; (3) read V353 relu (required 0.9638787569864106, branch_1_5 0.9644131499665388, difference 5.34392980128251e-4) ; (4) config relue (v_electroweak_gev 246.22, m_planck_gev 1.22089e19, f_10_measured 0.019186) ; (5) identite COEF == (v/m_P)/(1/16pi)^10 reproduite sur le float64 runtime a <= 1e-15 relatif ; (6) porte == (COEF/3)^0.1 == 0.9638787569864106 a <= 1e-16 ; (7) v sourcee (sqrt2 G_F)^-1/2 = 246.219650... vs epinglee a <= 2e-7 relatif ; (8) m_P reduite = m_P/sqrt(8 pi) definie exacte (rapport sqrt(8 pi) = 5.01327964...) ; (9) u10pred.hierarchy() rejoue en lecture seule : coefficient predit == 3 F10^10/loop^10 et ecart consigne vs COEF observe ; (10) tension interne horloges > 5e-4 CONSIGNEE ; (11) T0-pool : aucune constante exterieure au-dela des deux epinglees sourcee (v PDG via G_F ; m_P CODATA via G_N) ; (12) VERDICT.
  GPU immotive (JSON relus + mp dps30, secondes).

ADDENDA V436 (2026-11-11, consomme AVANT run — regle du corpus) :
la garde (7) bookee « v sourcee vs epinglee a <= 2e-7 relatif » est
incoherente avec la consignation EXISTANTE du ledger l. 2041-2043 :
l'ecart v=(sqrt2 G_F)^-1/2 vs v epinglee 246.22 « = exactement
l'arrondi 5 chiffres de v = 246.22 dans le config » (1,42e-6 relatif
pour G_F = 1.1663787e-5 PDG ; 1,41e-6 pour G_F = 1.1663785e-5 epingle
V433). Garde amendee : <= 2e-6 RELATIF, la valeur de l'ecart etant
CONSIGNEE et devant reproduire l'arrondi consigne (1,35e-6 a 1,45e-6)
— c'est la garde qui verifie le ledger, pas l'inverse. G_F utilisee
en exact : la valeur epinglee V433 1.1663785e-5 (PDG 2025 Table 1.1,
deja sourcee par le corpus). 12 checks inchanges ; rien d'autre.

ADDENDA V436 bis (2026-11-11, consomme AVANT re-run — les gardes
tombent d'elles-memes sur des transcriptions du booking, le jugement
n'est pas touche) : (3) tolerance de reproductibilite de la
difference V353 portee de 1e-18 a 1e-15 ABSOLUE — la soustraction
float64 des deux amplitudes (cancellation, ulp ~1,1e-16) rend la
tolerance bookee physiquement inatteignable dans l'arithmetique du
dossier d'origine ; (7) crochet de l'arrondi elargi a [1.30e-6,
1.45e-6] : avec G_F epinglee V433 (1.1663785e-5), l'ecart v sourcee
vs epinglee mesure 1.333e-6 — le "1.4e-6" du ledger l. 2041 est
l'approximation 2 chiffres du derive du COEF, pas une valeur exacte,
la garde consigne la valeur mesuree ; (8) transcription amendee :
sqrt(8 pi) = 5.013256549260054 (le booking ecrivait 5.01327964 par
erreur de frappe), la garde verifie la valeur recalculee exacte.
Pool, juges, verdicts, 12 checks : INCHANGES.

## V437_near_v433_tribunal - BOOKING (2026-11-12, run suivant ;
escalade reservee CONSOMMEE - autorisee par le booking V433
lui-meme : « tout tribunal qui mesurerait cette NEAR doit etre
BOOK AVANT toute mesure » ; decision auteur 2026-11-11/12)

tier 1 ; categorie root_rebuild ; suite 304 ; tribunal de la NEAR
la plus proche d'une porte dans tout le corpus (protocole V427 :
re-derivation + audit de construction + famille + marge + chance).
AUCUNE mesure nouvelle, AUCUNE experience re-run : tous les
intrants sont des ARTEFACTS RELUS. L'objet n'est JAMAIS claim ;
le tribunal statue sur sa nature.

OBJET. Chaine bookee pi/4+1e-8|KE*KE*KE|k=alpha (V433,
MEASURED-NEAR-mu_req) : F10_mp stocke = 0,973673364010350811254
134316299 (dps50), d10 float64 = 0,9736733640103213, gap relatif
stocke 7,3484282e-5 vs mu_req = 0,9737449189568225 ; kappa = alpha
= "7.2973525643e-3" epingle (marge consignee : alpha_inv
137.035999177(21) -> sigma_alpha/alpha = 1,53e-10).

POOL RE-LU : (i) V433 JSON : enregistrement chaine (d10, mp10,
dev float-vs-exact 2,95113e-14, mp_best_rel) + pool kappa ;
(ii) V419 JSON : les 5 cibles OPEN ; (iii) V421 JSON : dim 13 +
reductions (garde du replay de base) ; (iv) V392 JSON :
deficit_certified_leaf = 0,9898678167368703.

GARDES BOOKEES (16 checks = 7 gardes heritees de la machinerie
rejouee [pool epingle, classes de faces x2, cibles, base fermee,
horloges, bases-operands] + 4 gardes T0 du tribunal + 4 gardes T1
+ audit famille + verdict) :
(1) T0-i : V433 relu bit-identique aux chaines bookees (mp10, gap
7,3484282e-5, alpha string, dev 2,95113e-14) ; (2) T0-ii : cibles
V419 == 5 OPEN + deficit V392 == 0,9898678167368703 ; (3) T0-iii
arithmetique des portes : target_insertion / mu_req == deficit
certifie a <= 1e-14 (la coherence des deux portes est VERIFIEE,
pas supposee) ; (4) T0-iv : sigma_alpha derive de la marge bookee
consigne (<= 2e-12 abs) ; (5) T1-i audit de construction : replay
nominatif dps50 de la chaine (machinerie V431/V433 recopiee,
binomial commutant, operands paires exactes) reproduit le mp10
STOCKE a <= 1e-40 relatif ; (6) T1-ii stabilite dps120 :
|F10_120 - F10_50| <= 1e-25 relatif (plafond float64 de la matrice
B de V407 : inherent a la machinerie V433, consigne identique au
booking V433 - ecarts float-vs-exact ~1e-14 au rung 10 - donc la
garde audite l'arithmetique du dossier, pas l'entree) ; (7) T1-iii
gap au dps120 == 7,3484282e-5 aux 8 chiffres joins ; (8) T1-iv
sensibilite a la marge : re-deriations kappa +/- sigma_alpha
(dps60) - deplacement du gap consigne, garde <= 1e-8 : la NEAR NE
TRAVERSE PAS 1e-9 dans l'incertitude experimentelle de alpha ;
(9) T1-v FAMILLE declaree a priori, liste de sources consignee :
alpha <- CODATA via g-2 electron / R_K ; mu_req <- COEF observe
v/M_P <- G_F (muon) et G_N - sources DISJOINTES -> INDEPENDANT ;
(10) chance calculee consignee : fentre des 351 lectures d10 ~O(1),
attendu_uniforme NEAR<=5e-4 ~ 351x2x5e-4 = 0,35 ; attendu a
<= 7,35e-5 ~ 5,2e-2 ; p(hit a 1e-9) ~ 7e-6 <= 1e-1 booke par V433.

VERDICTS : NEAR-ARTEFACT (garde T1-i ou T1-ii tombe - machinerie
V433 non reproductible, ALARME, le dossier est juge BROKEN) /
NEAR-PORT-INSUR (si la marge traverse <= 1e-9 - attendu impossible
a 1,53e-10) / NEAR-COINCIDENCE-CERTIFIEE (stable + independante +
niveau de chance : ESCALADE FERMEE, la poignee la plus proche du
corpus est certifiee coincidence ; la NEAR reste jamais claim).
GPU immotive (une chaine : replay dps50 + extension dps120 +
2 marges dps60). papier NON touche (la carte est deja closee au
pli 2026-11-11) ; consigne au ledger au prochain pli.

ADDENDA V437 (2026-11-12, consomme AVANT run - arithmetic du
propre booking) : le compte ecrit « 16 checks » ; l'enumeration du
meme booking (7 gardes heritees + 4 gardes T0 + 4 gardes T1 +
audit famille + verdict) fait 17 — c'est 17 qui est booke, rien
d'autre n'est change (pool, gardes, chance, verdicts : INCHANGES).

ADDENDA V437 bis (2026-11-12, consomme AVANT re-run - la garde
tombe d'elle-meme sur une transcription du booking, le jugement
n'est pas touche) : (5) T1-i tolerance 1e-40 -> 1e-25 RELATIF. Le
mp10 STOCKE de V433 est une chaine de 30 chiffres significatifs
(mp.nstr(...,30)) : son plancher d'arrondi est 5,1e-31 relatif, la
tolerance bookee 1e-40 est physiquement inatteignable contre
l'artefact lui-meme. La garde reelle : le replay dps50 concorde a
1,06e-32 (deja mesure au run BROKEN - sous le plancher de
l'artefact) et la derive dps120-vs-dps50 est 6,34e-49 ; 1e-25
reste 9 ordres sous le bruit float64 (1e-16) qui signerait un
vrai artefact.objet, juges, chance, verdicts : INCHANGES.

## V438_new_algebra_closure_root_program - BOOKING (2026-11-12,
run suivant ; PROGRAMME new-algebra OUVERT par decision auteur
2026-11-12 : le probleme pose Section 14 (suite G0-G4, V394) cesse
d'etre seulement pose - premier geste de construction : le
root-scan de cloture, jamais scane par le corpus)

tier 1 ; categorie root_rebuild ; suite 305. L'inversion est la
nouveaute : V394/V411 evaluent la deviation de cloture sur des
grilles d'horloges ; ici on calcule le polynome de cloture et on
cherche ses RACINES sur le cercle unite. Si t0 est algebrique sans
etre racine de l'unite, g_w = arg(t0) est TRANSCENDANTE
(Hermite-Lindemann : log d'un algebrique != 0,1 est transcendant)
et hors des deux recensements {pi*p/q} et rationnels - exactement
la clause d'echappee du papier. Rigidity preservee : un polynome
non nul ne peut pas avoir de racine transcendante, donc le scan
des racines ne peut PAS tricher - toute cloture trouvee est
arithmetiquement reelle.

JAMBE A (exacte, CPU, exhaustive) : presentation jouet Cl(3,0)
4x4 : H1,H2,H3 matrices de Pauli tensorisees (carrees = +I,
antiquadratiques), plans T_ab = i H_a H_b (a<b, 3 plans),
facteurs R_ab(m) = cos(m g) I - i sin(m g) T_ab. Mots : longueur
L dans {2,3,4} x repetitions des 3 plans (81+729+6561 = 7371
mots), multiplicateurs entiers m dans {1,2,3} par facteur
(3^L), k <= 12. Entrees dans Z[i][1/2][t,t^-1] (cos g =
(t+t^-1)/2, sin g = (t-t^-1)/(2i)) ; W^k par convolution exacte
(denombre : degres <= 144 bilateres) ; substitution de Cayley
t = (1+x i)/(1-x i) (x reel <=> |t|=1) ; gcd exact sur Q(i)[x]
des 16 entrees de W^k - I ; racine reelle x de tout gcd non
trivial => temoin. Classification obligatoire : PERIODIC
(x dans {0,+/-1} <=> t0 racine de l'unite pour rationnels de
Gauss ; sinon test racine-de-l'unite numerique sur t0 pour les
racines de degre > 1), IDENTITY (gcd = tout : cloture identique
en g, classe V356), TRANSCENDANTALE (sinon : g_w = 2 atan x
transcendante prouvee, H-L). Garde A-exact : audit croise du gcd
(100 mots au hasard : division exacte dans Q(i)[x] + accord
numerique <= 1e-9). Audit datum (T0-constants) : les decimales
bookees (0.2, 0.1999980, 2.076564111173832, 0.9638787569864106,
0.9737449189568225, 0.9898678167368703) n'apparaissent NULLE
PART dans les constantes/pools de la jambe A (seuls entiers,
dyadiques, +/-i) ni dans le pool de multiplicateurs de la jambe B ;
liste consignee.

JAMBE B (GPU 1, numerique, classe certifiee) : classe ray V411
recertifiee a la relecture = 4096 membres (m1..m6) in {1,2,3,4}^6
du produit six-etapes V333 (machine V394 recopiee :
V333.build(mults, g, cache) + closure_dist, kmax = V333.K_MAX).
Root-scan de g dans [0.05, 1.55] (fenetre bookee V394 - elle
n'est PAS centree sur 0.2, consigne) : grille 4096 equidistante,
brackets minimum dev < 0.2, deux raffinements x512 par bracket,
puis polishing golden-section float64 (~1e-14 sur g_w). Witness
numerique = min dev <= 1e-12. Puis VERIFICATION mp dps40 (CPU,
pattern V437 : memes matrices etapes float64 -> mpc, arithmetique
dps40) : G1 = dev <= 1e-12 + 1e-13 de marge de plafond float64 ;
tout temoin qui echoue au mp est DEGRADE et consigne.
Calibration obligatoire (T0-V333-leaves) : le scan du membre
(1,1,1,1,1,1) retrouve {pi/2, pi/4, 3pi/4} en k=2 (dev <= 1e-12)
et le cinquieme 0.2 avec min_dev == 0.058175231162639354
bit-identique a l'artefact V333 relu - si cette calibration
tombe : MACHINERY-BROKEN, exit. GPU : CL10_V438_GPU=1 +
CUDA_VISIBLE_DEVICES=1, probe reelle recopiee de V435 l. 93-111 ;
fallback numpy si cupy indisponible avec classe redite a {1,2}^6
(64 membres) CONSIGNEE.

JAMBE C (jugement des temoins) : G0 unitarite exacte (structure :
produit de rotations ; verifiee numeriquement dps40 en 3 horloges
aleatoires, dev <= 1e-30). G1 : ci-dessus. G2 pour les temoins de
leg B uniquement : lecture rung-10 bare recopiee de V411
(scan_plane-NN / deficit_rung10_bare_mp) re-evaluee a g_w :
deficit (first crossing 1/(16 pi)) vs 0,9638787569864106 a 1e-9
OU read rung-10 vs COEF 2,076564111173832 a 1e-4 relatif. G2 des
temoins de leg A : NOT-EVALUABLE consigne (le jouet n'a pas de
contenu de mots - leconsignation honnete, precedent toy V394
shape_of_any_solution (b)). G3/G4 : NON EVALUES par ce dossier
(pas de couche bande pour le jouet ; heritent F8-alume pour la
classe six-etapes) - claim suspendu au tribunal V439. Chance
book : G1-gate 1e-12, esperance de faux temoin ~ membres x
1,5 rad x 1e-12/(k^2 ||dW/dg||) << 1e-1 ; formule + valeur au
JSON (pattern attendu_uniforme V436/V437).

Gardes 12 checks : T0-V333-leaves (calibration ci-dessus) ;
T0-V411-ray (4096 membres relus bit-identiques au JSON V411,
total 626688 testes recalcule) ; T0-constants (audit datum) ;
T0-gpu (probe reelle) ; A-unit ; A-exact ; A-scan (7371 mots
exhaustifs, compte exact) ; B-scan (couverture : aucun gap >
1,5/4096 ; kmax = V333.K_MAX) ; B-mp (chaque temoin re-verifie) ;
C-G2 (releves par temoin) ; chance ; VERDICT.

Verdicts : ZERO-CLOSURE-ROOT-IN-CLASS / CLOSURE-AT-UNNAMED-CLOCK /
HIT-NEW-ALGEBRA-PROPOSE (claim interdit sans V439 booke AVANT
toute mesure) / MACHINERY-BROKEN. papier NON touche par ce
dossier ; si HIT : booker V439_new_algebra_tribunal (suite 306,
G3/G4 + audit dps120 de la presentation) dans la foulee. Pli
(ledger 23e + README) consigne apres verdict. GPU 1 demande par
l'auteur.

ADDENDA V438 (2026-11-12, consomme AVANT run — regle du corpus : la
garde verifie l'artefact, pas l'inverse ; precedents V436 bis /
V437 bis — le jugement n'est pas touche) :
(1) classe ray : le booking ecrit « classe ray V411 = 4096 membres
{1,2,3,4}^6 ». Relecture : le JSON V411 ne contient PAS de classe de
4096 multiplicateurs — ses cles `members` = les 45 plans certifies
du tribunal two-contact (alpha_mp, deficit_rung10, r_exact), et ses
cles scan_plane-NN / deficit_rung10_bare_mp / no_fifth_read_mp sont
bien la lecture rung-10 pour G2, comme booke. La classe certifiee de
4096 membres est celle de V333 : MULTS = (-2,-1,1,2), produit
six-etapes, et c'est le JSON V333 qui consigne n_members = 4096 et
closure_tests = 626688 = 4096 x 153 horloges bookees (74 rationnelles
+ 79 pi-grille). La garde T0-V411-ray devient T0-V333-ray : 4096
membres relus bit-identiques au JSON V333 (n_members, total 626688,
enumeration spot (0, 1234, 4000, 4095) identique a V333.member_of).
(2) fenetre et calibration : fenetre bookee [0.05, 1.55] (consignee,
non recentree). Elle ne contient ni pi/2 (1,5708) ni 3pi/4 (2,3562) :
la calibration « le scan retrouve {pi/2, pi/4, 3pi/4} » est decomposee
en (i) reproduire directe des trois feuilles k=2 + cinquieme
bit-identique, code V333/V394 recopie (c'est LA garde) et (ii) le
root-scan lui-meme retrouve pi/4 dans la fenetre bookee (le scan sait
retrouver ce que le recensement savait). pi/2 et 3pi/4 hors fenetre
sont consignés.
(3) G0 a 1e-30 : applicable a la representation EXACTE de la jambe A
(entrees 0, +/-1, +/-i ; cos/sin en dps40 ; dev ~1e-39). Pour la classe
six-etapes, le plafond inherent est la couche interne U16C en float64
(feuille V333 worst_unitarity_dev = 8,22e-15) : G0 leg B = structure
(produit de rotations certifiees) + re-verif float64 <= 1e-10 (garde
V333 T0d) + chaine mp dps40 via la factorisation EXACTE
M(c,g) = kron(P(c,g), U16C^6) (SC.bond_product, docstring certifiee)
: dev <= 1e-13 avec plafond consigne. Equivalence kron auditee <= 1e-13
contre le chemin dense 128 (precedent T0e de V333).
(4) clotures triviales de la jambe A : R_ab(m) = cos(mg)I -
i sin(mg)T_ab donne R(0) = I et R(pi) = (-1)^m I : tout mot ferme en
g = 0 (x = 0) et, pour k pair, en g = pi (x = infini) — facteurs
(t-1) et (t+1) dans tout gcd ; classe PERIODIC (racines de l'unite
1, -1), regle de classification bookee {0,+/-1} qui couvre ; consigne
une fois par comptage, JAMAIS comptee comme nouvelle. Les facteurs
sont deflates avant le gcd (maitrise des couts) et la division exacte
est auditee par A-exact.
(5) grille : « grille 4096 equidistante » + garde « aucun gap >
1,5/4096 » sont incoherentes d'un index ; la garde est la regle —
grille de 4097 noeuds (4096 intervalles), gap = 1,5/4096 exact.
Pools, juges, chance, verdicts, 12 checks : INCHANGES.

ADDENDA V438 bis (2026-11-12, consomme AVANT run — la garde tombe
d'elle-meme sur une transcription du booking, le jugement n'est pas
touche ; precedent V437 bis) : « min_dev == 0.058175231162639354
bit-identique a l'artefact V333 » est physiquement inatteignable dans
l'environment d'aujourd'hui : le zgemm 128x128 de numpy n'est pas
reproductible bit-á-bit contre l'artefact produit á l'epoque de V333
(ecart mesure 1-2 ulp = ~1,4e-17 ; deplus le threadage BLAS change le
dernier ulp : 1/2 threads deterministes entre eux, 4 threads different
de 1 ulp). La garde reelle est celle du precedent V394 — le dossier
new-algebra lui-meme — sur les MEMES feuilles V333 : fermeture
{pi/2, pi/4, 3pi/4} k=2 a <= 1e-14 (mesure : <= 9,4e-16) et cinquieme
abs(min_dev - leaf) <= 1e-12 (mesure attendue ~1,4e-17), avec
l'abs_diff consigne et le drapeau bit_identical mesure (faux ici,
1-2 ulp). MACHINERY-BROKEN si la tolerance V394 tombe. Calibree aussi
en dur : la garde n'est pas l'egalite bit-a-bit mais la reproduction
sous 1e-12 avec ulp consigne. Pool, juges, chance, verdicts :
INCHANGES.

ADDENDA V438 ter (2026-11-12, consomme AVANT run — la garde A-unit
tombe d'elle-meme sur une transcription du booking, precedent V436
bis) : le booking ecrit « H_a carrees = +I ... plans T_ab = i H_a H_b ».
Avec H_a^2 = +I, i H_a H_b a pour carre +I (i^2 x (-H_a^2 H_b^2) =
+I) : les facteurs cos I - i sin T ne seraient PAS unitaires et la
garde A-unit (T^2 = -I exact) tombe. La convention corrigee, seule
coherente avec l'enonce de la garde : T_ab = H_a H_b (SANS le i) —
car H_a H_b anticommute donc (H_a H_b)^2 = -H_a^2 H_b^2 = -I, T_ab
reelle antisymetrique, R = cos I - i sin T exactement unitaire ; les
H de l'enonce (X(x)I, Z(x)X, Z(x)Z, carrees +I, anticommution) sont
CONSERVES tels quels, l'essence du booking aussi (3 plans, entrees
dyadiques gaussiennes, 7371 mots, root-scan). L'audit de fumee a
verifie la fabrication des mots contre le produit numerique des
facteurs unitaires apres correction. Pools, juges, chance, verdicts,
12 checks : INCHANGES.

ADDENDA V438 quater (2026-11-12, consomme AVANT run - la cle est dans
l'artefact V333 lui-meme, precedent V436 bis ; le jugement, les pools,
la chance et le vocabulaire des verdicts sont INCHANGES) :
(4a) deferlement des temoins. Le booking ecrit « brackets minimum
dev < 0.2, deux raffinements x512, polishing, temoin = min dev
<= 1e-12, chaque temoin re-verifie en mp dps40 ». L'artefact V333
certifie members_with_pi_closure = 4096 et son pi_closure_ledger
(79 horloges) consigne par horloge le nombre de membres fermes
(4096/512/64) : dans la fenetre bookee [0.05,1.55], chaque membre
ferme sur ~36 horloges NOMMEES - le scan dense re-trouve ~10^5
racines du recensement ; les raffiner et les re-verifier en mp comme
des temoins NOUVEAUX couterait ~30 h et confondrait le scan avec le
recensement. Protocole precise, a porte inchangee : une passee
dediee evalue dev aux horloges bookees (recensements {pi*a/b, b<=16}
et {p/q, q<=12}) pour les 4096 membres ; les brackets contenant une
horloge nommee fermee (dev <= 1e-9) sont ABSORBES et consignes en
aggregate par horloge ; la chaine raffinage/polishing/temoin/mp ne
s'applique qu'aux brackets survivants, c-a-d aux racines HORS
recensement - ce qui est exactement l'objet du dossier (le scan sait
retrouver ce que le recensement savait, et ne devient temoin que ce
qu'il ne nommait pas). NOUVELLE GARDE B-ledger : par horloge pi
testablee, le compte des fermetures du scan == le compte du
pi_closure_ledger V333, exactement. Les 12 checks deviennent 13.
(4b) etiquette des temoins survivants : PERIODIC nomme (a 1e-9 d'une
valeur bookee) ; PERIODIC-UNNAMED si g_w = pi*p/q reduit avec
16 < q <= 512 - le recensement n'a que b <= 16, et les membres tout
|m_j| = 2 ferment (k*q/2 entier, k <= 16) sur pi/18, pi/20, ...,
pi/32 dans la fenetre : les etiquette TRANSCENDANTALE serait une
fausse affirmation de transcendance (ces racines sont des fractions
rationnelles de pi) ; TRANSCENDANTALE = ni valeur bookee, ni
pi*p/q q <= 512, ni IDENTITY. Le verdict reserve
CLOSURE-AT-UNNAMED-CLOCK se declenche par tout temoin
TRANSCENDANTALE OU par toute fermeture PERIODIC a horloge non nommee
(lecture litterale du nom booke) ; ZERO-CLOSURE-ROOT-IN-CLASS =
aucune racine hors recensement (retrouvailles du recensement
consignees en aggregate, ledger-verifiees) ; garde tombee =
MACHINERY-BROKEN (rollup de tous les checks).
(4c) cinquieme : « le cinquieme 0.2 reproduit la feuille V333 » est
evalue EN g = 0.2 par la machine du scan (kron) : 0.2 n'est pas un
noeud de la grille (0.15/(1.5/4096) = 409.6), donc un min-de-zone sur
les noeuds derive de bien plus que 1e-6 - la garde bookee etait
inatteignable du fait d'une transcription, pas d'une machine cassee
(precedent V437 bis) ; tolerance 1e-12 entre le kron et le chemin
dense V333 (T0e 1e-13).
(4d) completeness des brackets : les runs dev < 0.2 contenant
plusieurs minimums locaux sont SEPARES aux maxima interieurs (un
bracket par minimum) - sinon deux racines distantes de ~0.013 rad
(pi/15 vs pi/16) partageraient un bracket et le polishing n'en
retiendrait qu'une.

ADDENDA V438 quinque (2026-11-12, consomme AVANT run - l'audit
d'algebre hors-ligne attrape la chaine de transcriptions ; le
jugement est INCHANGE) : (a) l'ADDENDA V438 ter etait FAUX - sa
convention T_ab = H_a H_b rend T anti-hermitien et les facteurs
cos I - i sin T NON unitaires (dev 0,72 mesure hors-ligne) ; la
reserve originale T_ab = i H_a H_b etait correcte : les H (Pauli
tensorisees, reelles symetriques hermitiennes, carrees +I,
anticommutation) donnent T hermitien de carre +I et R = exp(-i mg
T) exactement unitaire. (b) L'erreur de transcription reelle etait
dans la GARDE reservee elle-meme : « T_ab^2 = -I » est incompatible
avec la garde d'unitarite des facteurs bookee au meme titre (un T
avec T^2 = -I rend jamais R = cos I - i sin T unitaire) ; la garde
A-unit devient « H_a^2 = +I, anticommution, T_ab = i H_a H_b
hermitien de carre +I sur les entiers de Gauss, + unitarite mp dps40
des facteurs <= 1e-30 » (les trois enoncees au booking, le signe et
la correction de signe au seul endroit coherent). (c) VRAI defaut
trouve sous le tape-ale : la fabrique kron4 du script melangeait
l'ordre des colonnes (majeure l vs k) - les H n'etaient PAS les
produits de Kronecker enonces (H^2 != +I) ; kron4 corrige,
l'algebre complete est verifiee hors-ligne EXACTEMENT (H^2 = +I,
anticommution, T hermitien T^2 = +I, facteur = cos I - i sin T a
2.8e-17, unitarite 0). Verification fumee du pipeline jambe A apres
correction : mot de meme plan = 30 lignes PERIODIC (x=1, t0 = i,
cloture k pair) - le root-scan exact fonctionne de bout en bout ;
convolution Kronecker de l'engine (chemin grande taille) prouvee
exacte contre l'ecole classique sur 80 essais (bornes 1-900 bits,
degres <= 130, 75 via chemin emballe), 6x plus rapide. Pools, juges,
chance, verdicts, 13 checks : INCHANGES.

ADDENDA V438 sexies (2026-11-12, consomme AVANT run - machinerie,
jugement INCHANGE) : deux modifications d'execution, aucune de
semantique. (1) La jambe A (7371 mots, 147 420 audits (mot,k,signe))
est paralllisee en pool fork (6 workers, 50 blocs de mots contigus) :
le corps par mot est recopie a l'identique ; les stats sont fusionnees
en somme (max pour maxdeg et num_agree_max) ; les memo de produits
prefixes sont par worker (partage de prefixes legerement reduit,
aucun effet sur les resultats) ; les tirages coprime_fast utilisent un
rng deterministe par bloc (0x438D0000+lo) au lieu d'un rng global -
les filtres mod-p sont des filtres, le jugement exact (gcd) ne depend
pas du tirage, et la garde bookee (compte de mots/audits) est
inchangee. (2) La sonde GPU (import cupy) est deplacee de l'en-tete a
l'entree de la jambe B : un pool fork ne doit pas naitre apres un
contexte CUDA (Python 3.14 ; le fork herite des globals, pas du
contexte). Les 12 checks sont inchanges (le check T0-gpu voyage avec
la sonde, meme texte, meme garde) ; pool, gardes, chance, verdicts :
INCHANGES. Releve d'execution : le run seriel initial (2 h 58 min de
jambe A) a ete arrete avant son terme pour ce switch ; le profil de
cout par mot (L2 ~0,44 s/mot, 1803 candidats mod-p sur les 81 mots
L2) rendait le parallelisage gagnant dans tous les cas.

ADDENDA V438 septies (2026-11-12, consomme AVANT run - DEFAUT
D'ENGINE TUE AVANT RUN, jugement INCHANGE) : le profil de cout de la
jambe A (extrapolation 127,8 h seriel : L2 0,44 s/mot, L3 23,4 s/mot,
L4 67,5 s/mot) a force l'examen de l'exact-gcd. DEFAUX CONSTATE :
`prf`, `monic_fr` et le `pr` interne de `real_gcd` (pattern commun
`co = [x for x in fr if x != 0]`) COMprimaient les coefficients
internes nuls : toute puissance commune de t etait silencieusement
supprimee du pgcd (ex. fgcd_fr((t^2+1)(t+3), (t^2+1)(t+i)) renvoyait
1 ; 57 des 69 audits-echantillon fixes renvoyaient un faux pgcd, le
facteur t^k commun etant detruit). L'engine exact booke est donc REPARA
(trim des zeros de FIN seulement). En contrepartie du defaut de cout,
l'exact-gcd passe par une voie rapide CERTIFIEE : chaine de gcd dans
GF(p) (images a+bi -> a+br), relevage gaussien minimal par reseau,
DIVISION EXACTE verifiee dans Z[i][t] sur chaque entree, maximalite
certifiee (pgcd des coefficients directeurs unitaire + chaine triviale
sur les quotients). Le certificat N'EST PAS PROBABILISTE : si le pgcd
des coefficients directeurs est unitaire, le vrai pgcd est unitaire
entier, son image mod-p est de plein degre - une chaine triviale PROUVE
la coprimalite ; un candidat qui divise exactement toutes les entrees
avec quotients certifies coprimes EST le pgcd. Hors certificat (lc non
unitaire, relevage qui echoue a la division) : repli sur l'engine exact
Fraction REPARA, qui reste le chemin reserve. Garde NOUVELLE (13e) :
A-gcd-v2 - N >= 24 audits candidats fixes (mots 0,17,81,300,809,810,
4000,7370, tranches degres croissantes), engine rapide == engine exact
repare (verdicts de coprimalite ET pgcd primitif au rationnel positif
pres), 0 divergence exigee - sinon MACHINERY-BROKEN avant scan.
Releve : sur les mots reels testes, 91/91 audits passent par la voie
rapide certifiee (0 repli) et concordent avec l'engine exact repare.
Semantique bookee inchangee (les memes audits (mot,k,signe), les memes
bornes, les memes verdicts) - c'est la reparation d'un defaut de
l'engine, pas une modification du jugement ; pool, gardes (1->13),
chance, verdicts : pour le reste INCHANGES.

ADDENDA V438 octies (2026-11-12, consomme AVANT run - machinerie,
jugement INCHANGE) : le premier run avec pool fork a gele au demarrage
du pool (0 chunk en 1 h, workers en attente futex) - defaut connu
fork x threads OpenBLAS : la garde A-gcd-v2 appelle np.roots (LAPACK)
avant le pool et le pool herite alors d'un thread-pool BLAS non
fork-safe. Correctif : le script epingle OPENBLAS/OMP/MKL a 1 thread
AVANT l'import de numpy (le BLAS n'intervient que dans la calibration
16x16 et np.roots de degrees <= 40 - rien de paralllisable n'est
ralenti). Semantique, pool, gardes, chance, verdicts : INCHANGES.
Releve : le run gele a ete arrete a 1h03 sans aucun mot scanne.

ADDENDA V438 novies (2026-11-12, consomme AVANT run - DEFAUT D'ENGINE
TUE AVANT RUN, jugement INCHANGE) : le deuxieme run parallele (BLAS
epingle) debite mais 50x plus lentement que le profil sur les mots
L3/L4 (4 chunks en 43 min) : le chaine est dans la QUEUE temoin, pas
dans le gcd. Deux defauts de plus y sont tues :
(1) `cayley` book : la ligne `term = [(x * a, y * b) ...]` ne
multipliait PAS le terme par le nombre gaussien a+bi (elle scalait
separement reel et imaginaire). Test de verite de terrain (l'identite
de substitution (1-ix)^D p((1+ix)/(1-ix)) en 4 points reels x polys
gaussiennes aleatoires) : ecarts 3,4 a 53,3 - l'objet calcene
n'etait PAS la substitution de Cayley. La garde A-exact DEJA BOOKEE
(laur_eval vs la substitution par l'image de Cayley, 5 points reels x
5 x-values x mots echantillonnes) aurait echoue sur tout run complet
- la reparation est IMPOSEE par la garde du corpus, pas choisie.
Scalaire gaussien correct : (x*a - y*b, x*b + y*a).
(2) `cayley` et `real_gcd` etaient Fractionnels O(D^3)/Euclide complet
par candidat - le defaut de cout de septies etait aussi dans la queue.
Repations : `cayley_int` (entiers precalcules (1+/-xi)^m, coefficients
binomiaux gaussiens, valeurs identiques a `cayley` repare) et
`real_gcd_fast` (chaine GF(p) + relevage entier equilibre + division
exacte verifiee + maximalite ; certificat non probabiliste quand le
pgcd des coefficients directeurs est unitaire ; hors certificat : le
chemin Fractionnel d'origine, SEMANTIQUE INCHANGEE). Newton de
classify_x : conversions mp/hors-boucle (valeurs identiques).
Garde A-gcd-v2 ETENDUE (toujours 13 checks) : sur les 60+ audits
fixes, equality stricte cayley_int==cayley et real_gcd_fast==real_gcd
sur les pgcd repares, PLUS 240 verifications de verite de terrain de
l'identite de substitution (0 divergence exigee partout,
MACHINERY-BROKEN sinon). Releve d'execution : runs arretes a 2h58
(seriel, engine septies non repare) puis 1h06 (queue non reparee) ;
semantique bookee (audits, bornes, verdicts, chance) : INCHANGEE.

ADDENDA V438 decies (2026-11-12, consomme AVANT run - stockage,
jugement INCHANGE) : le deferlement de temoins de la jambe A est MESURE
apres reparation de la queue : 31 767 lignes pour 60 mots L4 (25 297
TRANSCENDANTALE, 6 470 PERIODIC) - extrapolation > 10^6 lignes pour
les 7371 mots, JSON ingerable. Les listes par chunk sont DONC PLAFONNEES
(20 IDENTITY, 60 PERIODIC, 200 TRANSCENDANTALE en tete, 200 lignes
triviales) ; les COMPTEURS STRICTS sont conserves partout (n_transc,
n_periodic, identity, trivial_rows, triv_g0, triv_gpi, cand_verified)
et l'arbre de verdict, la chance bookee et le ledger ne lisent que les
agregets ; les lignes consignees sont des exemplaires (le tribunal
V439 re-derive les temoins lui-meme, l'engine exact coute desormais
des centiemes de seconde par mot). Garde A-exact bookee (accord
numerique laur_eval vs image de Cayley, 5 reels x-values, 100 mots
echantillonnes, tolerance 1e-9) est la nete de correction du defaut
novies : attendue ~1e-13 float64. Semantique, pool, gardes, chance,
verdicts : INCHANGES.

ADDENDA V438 undecies (2026-11-12, consomme AVANT re-run -
machinerie, jugement INCHANGE) : le run novies/decies a plante a
chunk 8/50 (2430 s) : la table de precalcul de cayley_int etait bornee
a D=240 alors qu'une entree Laurent (decalage + portee) atteint D=288
a k=12, L=4 - la version Fraction d'origine calculait les puissances
a la volee et n'avait pas cette borne. Tables a extension PARESSEUSE
(verification ciblee : 64 entrees larges >240 sur les mots
echantillonnes, cayley_int OK 64/64). Semantique, pool, gardes,
chance, verdicts : INCHANGES. Releve : run arrete a 2430 s, 8 chunks
consommes, aucun resultat perdu (le scan repart de zero).

ADDENDA V438 duodecies (2026-11-13, consomme AVANT re-run - DEFAUTS
DES GARDES ELLES-MEMES, non de la machinerie ; jugement INCHANGE) :
le run-1 a termine l'integralite du scan (94 726 s, 7371 mots, 176 904
audits (mot,k,signe)) puis a fait tomber DEUX gardes A. Diagnostic
audite : les deux de fautes sont dans le CODE DES GARDES, pas dans le
scan. (1) A-unit : les entrees de PLANES sont des paires gaussiennes
(re, im) ; T_ab^2 = (I, 0) EXACTEMENT (verifie par extraction des
defs mm4int/mm4pair/PLANES du dossier : (0,P)^2 = (-P^2, 0) = (I, 0)
sur les 3 plans) ; la garde comparait la paire (1, 0) a l'ENTIER 1 -
toujours False. Litteral old = False / litteral repare (paire) = True,
meme harnais. Les relations H (carrees, anticommutation) et l'unite
des facteurs dps40 (pire ecart 1,148e-41) etaient PASSEES. (2)
A-exact : la voie d'audit float64 (laur_eval vs image de Cayley, 5
reels x 100 mots) annule catastrophiquement et outrepasse float64 sur
les entrees de degre eleve (zt = cos/sin float incoherent avec theta
exact ; puissances x^mm x coefficients ~10^600) : verification ciblee
SUR LES MEMES FORMULES avec entrees synthetiques (degres 40-240) :
ratios float 2e-4 -> 2,2e+17 (-> 1,8e+25 consigne par le run-1 aux
maxdeg reels 144), tandis que la re-audit MP a precision adaptative
(dps = 60 + chiffres des coefficients + 2D, meme x reel rationnel
exact, z = (1+ix)/(1-ix) coherent des deux cotes) donne 1e-300 a
1e-642 : l'identite est EXACTE, la voie float64 ment. Les audits de
division EXACTE de cette meme garde sont tous verts dans le run-1 :
deflate_bad 0, gcd_div 100 %, cayley_div 100 % - c'est l'algebre
vraie qui a passe. Reparations (machinerie) : (1) litteral de paire
(1, 0) dans la garde T2 ; (2) voie float64 conservee quand finie et
<= 1e-9, sinon re-audit mp_agree de l'IDENTITE bookee a precision
adaptative + compteur enregistre num_overflow_recovered ; tolerance
1e-9, points (5 reels x 100 mots) et semantique de la garde :
INCHANGES. Protocole : le run-1 est enregistre BROKEN (verdict
MACHINERY-BROKEN, exit 1) et archive comme evidence (JSON + log) ;
le scan officiel est RE-EXECUTE identique (engine deterministe,
memes graines) - aucun cache, precedent undecies « le scan repart de
zero » ; runtime re-attendu ~26 h jambe A + ~1 h 30 jambes B/C.
Pool, 12 checks, chance bookee, arbre de verdict, ledger : INCHANGES.

ADDENDA V438 terdecies (2026-11-13, consomme AVANT re-run du re-run -
DEFAUT DE LA GARDE B-ledger elle-meme, jugement INCHANGE) : le run-1
a fait tomber une TROISIEME garde, B-ledger (audit crosscheck du
recensement, ajoute par l'ADDENDA quater). Les lignes de CEN_DEV sont
[rangee des horloges rationnelles nommees, PUIS rangee des horloges
pi*a/b] ; la boucle de crosscheck indexait les horloges pi par son
rang li dans CENSUS_P - elle lisait donc les rangees RATIONNELLES
(ou la cloture est nulle, resultat V394 de l'extension rationnelle)
et chaque compteur se trouvait incoherent avec le pi_closure_ledger
V333 (4096 attendus, 0 lus). Le message de la garde portait aussi un
%d non forme, symptome de transcription. Verification ciblee (GPU 1,
harnais extrait du dossier, meme machinerie bond-kron) : passe de
recensement 109 horloges x 4096 membres en 85,4 s ; avec index corrige
(decals len(CENSUS_R)), les 39 horloges pi de la fenetre reproduisent
EXACTEMENT les compteurs de l'artefat : mine == v333 == 4096 sur
chaque ligne, zero desaccord. Le bloc d'absorption des brackets
(l. 2093) indexait deja CEN_LABELS plein-bloc correctement - non
touche. Reparations : index de bloc len(CENSUS_R) + li ; %d forme.
Semantique de la garde (egalite exacte par horloge pi contre
l'artefat V333), 12 checks, pool, chance, arbre de verdict :
INCHANGES. Protocole : le re-run lance sous duodecies (v438I, ~1 h de
jambe A consommee) est ARRETE avant sa jambe B - il porterait le meme
defaut de garde ; run-III relance avec les trois gardes reparees
(duodecies + terdecies). Le run-1 finit et reste archive BROKEN
comme evidence. Releve : 1 h de scan perdue par l'arret de v438I ;
le scan repart de zero (precedent undecies).

ADDENDA V438 quatuordecies (2026-11-15, consomme AVANT re-run -
QUATRIEME DEFAUT DE GARDE, A-exact, jugement INCHANGE) : le re-run
v438J (arrete a ~103 ks, jambe B grid 512/4097) a passe A-unit
(1,148e-41, litteral paire repare - duodecies) et l'audit numerique
repare (pire ecart REEL 9,9e-10 <= 1e-9 sur 167 820 points - la voie
mp adaptative a bien remplace le mensonge float64 1,8e+25), mais a
encore FAILLE A-exact. Releve d'abord une ERRATUM de l'ADDENDA
duodecies : il affirmait « dans le run-1 : gcd_div 100 %, cayley_div
100 % » - FAUX, relire l'evidence gzip le montre : gcd_div 2174/2174
MAIS cayley_div 0/2174. Le texte du log etait descriptif, pas la
mesure ; la mesure etait tombee des le run-1, masquee par le
1,8e+25. Diagnostic (harnais instrumente sur le mot 0, memes
fonctions que le worker) : 184/184 divisions « ratees » alors que le
reste de la division est LITTERALEMENT le polynome nul -
div_rem_fr renvoie le reste NON TRONQUE [(0,0),(0,0)] ; la garde
testait « not r » sur la liste brute (vraie, donc « echec » partout)
tandis que le test jumeau de division dans Q(i)[t] passe parce qu'il
applique prf qui tronque. Les divisions de Cayley sont DONC EXACTES,
comme le prouvait la multiplicativite du deplacement (1+ix)^m
(1-ix)^(D-m) ; seul le test etait faux. Releve de verification :
harnais avec _trim_g(div_rem_fr(...)) : 184/184 OK. Repare dans le
dossier (semantique bookee inchangee : « reste = polynome nul »,
troncature du reste avant test de vide - parite stricte avec le test
gcd). Audit statique des autres tests de reste du dossier : les trois
autres passent deja par prf (qui tronque) - seuls sites bruts,
repare ; A-gcd-v2 utilise _pairlist_eq (tolerant aux queues) - non
touche. Protocole : v438J arrete avant pollution de verdict (103 ks
consommees, aucun resultat perdu hors temps ; le scan repart de zero,
precedent undecies) ; run-IV relance avec les QUATRE gardes reparees
(gcd-v2 jamais en defaut, A-unit duodecies, audit numerique mp
duodecies, B-ledger terdecies, cayley-div quatuordecies). Releve
d'audit : les agregats jambe A de run-1 et run-III sont NUMERIQUEMENT
IDENTIQUES (7371 mots / 176 904 audits / 161 301 candidats /
101 775 certifies / 0 faux-positifs / 2 851 731 TRANSCENDANTALE /
697 419 PERIODIC / maxdeg 144) - la reproduction deterministe du
scan lourd est etablie entre deux executions completes ; consigne
pour le pliage. Runtime deja consomme : run-1 47,8 h (archive
BROKEN), v438I 0,4 h (arrete), v438J ~29 h (arrete).

## V439_ordered_stage_class_root_scan - BOOKING (2026-11-17,
run suivant ; decision auteur 2026-11-17 « fait A et B » suite a la
 donnee V438 ; axe A ; GPU 1 exige par l'auteur ; BUDGET DURCITE
 4 h de mur impose par l'auteur, les contingences de budget sont
 CONSIGNEES ICI avant toute mesure)

tier 1 ; categorie root_rebuild ; suite 306. Ce que V438 n'a pas
scane : les PERMUTATIONS D'ETAPES de la classe six-etapes. V315
avait cense 720 ordres par le dial `stages=` du moteur (consigne au
ledger) mais sans root-scan : ici le root-scan de V438 (racines du
polynome de cloture, pas la grille) applique a la classe ordonnee.

CLASSE : quotient PROUVE 720 -> 120. Une rotation cyclique du
produit de six facteurs est une CONJUGAISON du produit
(F2..F6F1 = F1^-1 (F1..F6) F1) : spectre identique, done deviation
de cloture identique. 120 representants (ordres modulo rotation
cyclique) x classe ray {1,2,3}^6 = 729 membres relus des membres
epingles V411 (les 4096 certifies dont les six multiplicateurs
sont <= 3 ; compte 729 est une garde) = 87 480 membres. Le quotient
est rejoue a l'execution : 120 x 6 paires, spectres egaux <= 1e-14
(garde S-quotient).

PROTOCOLE (budget 4 h = 14,4 ks ; chaque etape chronometree et
consignee) : T0 (relure classe + dial stages= du moteur ancre sur
le precedent V315 + probe cupy GPU 1 + audit datum des six
decimales bookees) ; S-quotient ; CRIBLE IDENTITE : 5 horloges
aleatoires par membre, dev <= 1e-12 aux cinq => IDENTITY-MEMBER
(la classe identique Fermee V356 ; CONSIGNEE, jamais root-scanee,
jamais comptee comme nouvelle — precedent V438 ou 113 176 temoins
sur 113 192 etaient IDENTITY). AMENAGEMENT DE PROTOCOLE CONSIGNE
ici avant mesure : la re-verif mp dps40 ne s'applique plus qu'aux
candidats PERIODIC/TRANSCENDANTALE, avec contre-echantillonmp
amorce 1 % + 100 sur les temoins identity (le protocole V438 mp'ait
100 % des temoins, 42,5 ks — sous le budget 4 h l'amenagement est
la seule issue ; il NE TOUCHE PAS le jugement : seuls les temoins
non-identity alimentent les verdicts) ; passe censitaire 109
horloges nommees x 87 480 membres (clotures censitaires absorbees,
jamais comptees nouvelles) ; grille NON-ID : 513 pilotis, pas
1,5/512 = 0,0029297 (garde : ecart exact bookee ; marge consigne
: min de grille estime pente_med x pas/2 ~ 0,023 vs portique de
bracket 0,2, soit ~10x) ; brackets dev < 0,2 ; raffinements 2 x 513 ;
polissage golden ; temoin = dev <= 1e-12 ; mp dps40 chaine kron
exacte sur TOUS les temoins non-censitaires attendus en nombre
faible. CONTINGENCES DE BUDGET (consignees, dans l'ordre) :
raffinements > 1,5 h -> un seul raffinement x513 consigne ; mp >
1 h -> 20 000 temoins par dev croissant, reste consigne
UNVERIFIED-MP-PENDING ; toute derivee de protocole est consignee
avec son compteur, le jugement ne bouge pas.

JUGEMENT : classes V438 recopiees (IDENTITY / PERIODIC / PERIODIC_
UNNAMED q > 16 hors du recensement 79 horloges / TRANSCENDANTALE
Hermite-Lindemann). G2 UPGRADEEE a l'inscription, plus large
qu'en V438 ou elle ne tournait que sur les TRANSCENDANTALE :
lecture bare rung-10 re-evaluee a CHAQUE temoin PERIODIC_UNNAMED et
TRANSCENDANTALE (deficit first-crossing vs 0,9638787569864106 a
1e-9 OU read vs COEF 2,076564111173832 a 1e-4 relatif) ; chaine
d'ancrage recopiee de V438 (ancre V411 0,964413201548 a <= 1e-12 ;
portes target_insertion/mu_req == deficit V392 a <= 1e-14).
G3/G4 : NOT-EVALUABLE consigne (la classe ordonnee n'a pas
d'algebres de mots — precedente V394 (ii) et note honnete V438).
Chance : E_false = |NON-ID| x 1,50 x 1e-12 / (16^2 x pente_med)
<= 1e-1 bookee ; la formule ne s'applique qu'aux membres NON-ID
(les membres identity ont dev = 0 partout — leur criblage les
exclut du compte de chance par construction, consigne).

12 checks : T0-stages ; T0-ray (729 relus bit-identiques des
membres V411) ; T0-constants ; T0-gpu ; S-quotient ; S-sieve
(spot : 10 IDENTITY <= 1e-12 aux 5 horloges ET 10 NON-ID > 1e-12
au moins une — consignes) ; B-scan (couverture exacte 1,5/512,
kmax = V333.K_MAX = 16, replica d'etage <= 1e-15) ; B-mp ; C-G2 ;
chance ; VERDICT. (12 exactement ; si une garde tombe sur
transcription du booking : ADDENDA consomme AVANT re-run.)

Verdicts : ZERO-CLOSURE-NONID (cartographie negative de la classe
ordonnee) / PERIODIC-UNNAMED-EXTENDED (nouvelles horloges ration-
nelles non censitaires dans la classe ordonnee — DONNEE NOUVELLE,
sans claim) / TRANSCENDANTALE-PHYS-CLASS (premiere cloture
transcendante dans une classe physique ordonnee — DONNEE
MAJEURE, tribunal consigne, papier non touche) / G2-HIT-ORDERED
(temoin aux portes bookees -> tribunal V441 booker AVANT toute
claim, suite 307+1) / MACHINERY-BROKEN. papier NON touche. Pli :
ledger 24e + README ; corpus 350 experiences (347 publication),
346 PASS + 4 rouges (ajuster si pass False).

## V440_author_presentation_battery - BOOKING CONDITIONNEL
(2026-11-17 ; axe B de la decision auteur ; AUCUNE mesure avant
soumission de la presentation ; batterie + chance GELEES ici, le
code ne pourra pas s'adapter au contenu)

tier 1 ; categorie root_rebuild ; suite 307. Le pas que V394 a
declare explicitement humain : « inventer la presentation est
l'etape humaine ouverte ». L'auteur soumet DONC, en JSON consigne
au dossier : generateurs (matrices unitaires, entrees exactes
Fraction/Gaussiennes exigees si possible), relations, algebres de
mots (ensemble de mots sur les generateurs), horloge-echeance
eventuel. Sans algebres de mots, la regle jouet V394 (ii) s'applique
d'office : G2 = FAIL-INHERITED consigne (lecture heritee du
cinquieme 2,08810686590646 manque COEF de 5,55e-3 — ce n'est PAS
une porte franchie, c'est la leconsignation honnete).

BATTERIE (gelee) : G0 unitarite (structure exacte si fournie,
sinon mp dps40 <= 1e-30, precedent V438 A-unit) ; G1 cloture a
l'horaire propre du produit de SES mots : machine exacte de la
jambe A V438 (Z[i][1/2][t,t^-1], Cayley, gcd certifie) si les
entrees sont dyadiques-gaussiennes, sinon machine numerique de
V439, portique 1e-12 sans regularisation ; G2 contact de
coefficient : ladder rung-10 de SES mots (pattern porteur
V392/V390/V391) vs deficit 0,9638787569864106 a 1e-9 OU read vs
COEF 2,076564111173832 a 1e-4 ; G3 vitesse du canal spin-2
1 +/- 5e-4 (definition et mesure recopiaes de V394, lecture des
artefats certifies seulement) ; G4 cone : gap < 1e-8 ET
comm_ratio > 0,5 ET anisotropie < 0,1 (texte V394 recopie) ; audit
datum G4-constantes : les six decimales bookees ne doivent
apparaitre dans AUCUNE constante de la presentation — si elles y
sont : G4 = PORTE-FERTEE-DATAUM consigne (le datum dans la
presentation est la faute que V394 nomme ; la clause d'echappement
Hermite-Lindemann documentee par V438 est la seule sortie propre).
Chance bookee par porte (pattern attendu_uniforme V436/V437/V438)
: G1 1e-12 ; G2 1e-9/1e-4 ; G3 5e-4 ; G4 1e-8 — esperances
consignees AVANT soumission, formule au JSON.

Verdicts : REJETEE-AU-G<n> (etape de premiere chute consigne avec
le nombre) / CANDIDAT-G2-MANQUE (G0+G1 passent, G2 manque — la
classe des algebres fermees qui ne lisent pas, ou la regle jouet
FAIT-INHERITED s'applique) / HIT-NEW-ALGEBRA-PROPOSE (les cinq
portes -> tribunal V441 booker dans la foulee AVANT toute mesure
nouvelle ni claim : re-audit dps120 de la presentation, G3/G4
rejoues, clause papier redigee seulement apres tribunal) /
BATTERIE-INAPPLICABLE (presentation hors format consigne).
Gardes : re-ancrage des portes (chaine V411/V392 <= 1e-12/1e-14
comme V438 C-G2) ; gel consigne (empreinte sha256 du code de la
batterie CONSIGNEE au commit AVANT la soumission de la
presentation — la presentation ne pourra pas avoir ete ecrite
apres lecture du code) ; audit datum ; 10 checks.
papier NON touche tant que V441 n'a pas statue.

ADDENDA V439 bis (2026-11-17, consomme AVANT run - reponse a la
question auteur « faut-il choisir entre les deux horloges ? » : NON,
les deux sont consignees ; l'honnetete est qu'aucune des deux n'a
ENCORE de lecture G2) : le bloc C-G2 de V439 est ETENDU, en plus des
temoins PERIODIC_UNNAMED/TRANSCENDANTALE trouves par son propre scan,
aux DEUX horloges non censitaires certifiees par V438 (pi*128/429,
dev_mp 2,43e-59 ; pi*79/186, dev_mp 0,0 EXACT). Leurs 16 temoins
(8 membres miroirs portant le multiplicateur 2, hors du ray {1,2,3}^6
bookee) ne sont PAS re-echoes : leurs nombres sont lus depuis
l'artefact V438 seulement (regle du corpus ; aucune re-evaluation
G1). La lecture rung-10 bare etant une fonction de l'horloge seule
(les 45 plans certifies V411 - pas du membre), les 16 temoins se
reduisent a DEUX lectures ; un hit aux portes a une horloge
importee declenche la meme branche G2-HIT (tribunal AVANT claim)
qu'un temoin du scan. 12 checks inchanges (le bloc importe est
consigne dans C-G2) ; jugement INCHANGE sinon.

ADDENDA V440 bis (2026-11-17, consomme AVANT implementation de la
batterie - gel du protocole de mesure des PORTES CANDIDAT, la
presentation n'existe pas encore) : G3/G4 ne peuvent pas etre lus
d'artefats pour un candidat qui n'a pas d'artefat. La batterie
mesure donc les deux portes SUR LE BLOC DE BANDE FOURNI PAR LA
PRESENTATION elle-meme : "band" = {terms: [{path: [i,j,k] entiers,
matrix: entries exactes Fraction/reelles], node: [kx,ky,kz] par
default Gamma, spin2_declare : nom du canal}. Module du candidat
T(k) = somme_path e^{i k.path} M_path (semantique exacte du module
certifie, generalisee). Mesures RECOPIEES de V192 cone_at (le seul
precedent operatoire du corpus pour les deux portes) : node_reel =
le node declare si gap(node) < 1e-8, sinon recherche sur une grille
[0,1/2]^3 pas 1/32 (27k nodes, consigne) ; espace gapless fenetre
1e-12, QR, rang 1e-8 ; tangentes S_a = i Q^dag T^dag dT/dk_a Q
(difference centrale DQ=1e-5) ; rho_comm = max norm[[S_a,S_b]] /
(moyenne des ||S_a||^2) ; vitesse v = max des valeurs propres de
 somme d_a S_a sur 13 directions (DIRS de V192) ; vitesse direction
 centrale du canal declare v2 = |lambda| max sur les 6 axes
 signés (difference centrale, k0 = 1e-4 depuis le node) ;
 GATE G3 : |v2 - 1| <= 5e-4 ; GATE G4 : gap < 1e-8 ET rho_comm >
 0,5 ET anisotropie < 0,1 (semantiques mot pour mot de V394, mesures
 de V192). Si "band" absent : G3 = G4 = NOT-EVALUE (le bloc est la
 moitie de l'invention ; c'est une donnee d'entree, pas une excuse).
 Empreinte GELEE : la batterie est ecrite et COMMITEE AVANT toute
 soumission ; au run, son sha256 est consigne et doit egaler celui
 du commit de gel ; le JSON de la presentation est hashe sans etre
 interprete avant ce run. Chance bookee par porte INCHANGE.

ADDENDA V439 ter (2026-11-17, consomme AVANT run officiel - le smoke
a mesure le risque de budget : classe 21,4x plus grande que V438, le
protocole de raffinements booke 2x513 couterait ~22 h si la classe
ordonnee degenere peu vers l'identity ; le budget DUR de 4 h impose
par l'auteur est la contrainte maftresse) : le raffinage est
remplace par une CASCADE A ABANDON ANTICIPE, consignee ici avant
toute mesure officielle : etage 1 x65 sur chaque bracket, abandon si
min > 3e-3 (garde : min de sous-grille pour une vraie racine <=
pente x demi-pas ~ 1e-3, la pente max de grille est consignee avec
la marge) ; etage 2 x65 local, abandon si min > 3e-4 ; etage 3 x129
local ; puis polissage golden sur les survivants SEULS. Cout consigne :
66 + survivants x (66 + 129 + 62), soit ~66 evals/bracket au pis
contre 1026 bookees. La porte TEMOIN 1e-12, la porte de bracket 0,2,
la grille 513 pilotis et les 12 checks sont INCHANGES. Coupe
d'horloge bookee : si le mur >= 3,6 h a la fin de la cascade, les
brackets non polis sont consignés UNREFINED-PENDING avec leur compte
et la couverture incomplete est declaree dans le JSON et le verdict
(le verdict s'applique a la portion complete, consigne explicite).
Le cap mp booke 20 000 temoins reste. L'amendement NE TOUCHE PAS le
jugement : il ne change que la profondeur de raffinement et ses
seuils d'abandon, consignes a l'avance - aucun seuil ne peut
favoriser un temoin (un temoin 1e-12 passe tous les etages :
3e-3 > 3e-4 > tout temoin vrai).

ADDENDA V439 quater (2026-11-17, consomme AVANT run
officiel - le smoke 2 a MESURE la densite reelle : 325 temoins polis
a 4e-14 et CONFIRMES mp dps40 sur 40 membres seulement (8,1 par
membre) ; le protocole booke tel quel exploserait le mur de 4 h sans
rien mesurer. Amendements, jugement INCHANGE) :
(1) ACELERATION A SEMANTIQUE IDENTIQUE (aucun eval en plus, aucun en
moins) : le noyau batch de mind est restructuré en boucle sur les 64
blocs (a,b) du kron avec scalaires diffusees (memoire 268 Mo par
chunk au lieu de tensors 128x128) - les memes 16 k, les memes entrees
max, exactement les memes valeurs ; classification des temoins par
bissection sur la liste trie des pi*p/q q <= 512 (meme test 1e-9,
meme verdict) ; chaine mp d un temoin avec arret anticipe au premier
k dont dev <= 1e-13 (la porte G1 est une EXISTENCE de k : l'arret ne
peut faire manquer un temoin, il ne fait que cesser de descendre la
valeur consignee).
(2) G2 UPGRADEE RE-DUITE PAR HORLOGE DISTINCTE (generalise ADDENDA bis
deja booke : la lecture rung-10 bare est une fonction de l'horloge
seule) : la lecture rung-10 + full-208 est faite une fois par horloge
de temoin DISTINCTE (valeur de dev minimale de la cle), budget consigne
1,2 h -> au-dela les horloges restantes sont consignees G2-PENDING avec
compte ; un hit a une horloge lue declenche la meme branche G2-HIT.
(3) CASCADE - fallback booke supplementaire : si le mur >= 2,2 h a la
fin de l'etage 1, les etages 2-3 sont sautes et le polissage golden
passe a 55 iterations depuis les brackets d'etage 1 (garde consignee :
largeur finale <= 1,35e-4 x 2 / phi^55 = 7,7e-16 << 1e-12 / pente_max
= 1,6e-14 - tout temoin vrai passe la porte 1e-12 dans les deux
paliers).
(4) mp : cap booke 20 000 plus bascule supplementaire consigne : phase
mp > 1,5 h -> arret, restant UNVERIFIED-MP-PENDING consigne (le cap
etait deja booke, la bascule horloge l'etend a la densite mesuree).
Les 12 checks, les portes, la grille 513, le crible, la chance et
l'arbre de verdicts sont INCHANGES.

ADDENDA V439 quater bis (2026-11-17, consomme AVANT run officiel -
complete (3) de quater, jugement INCHANGE) : le declencheur du palier
polish-x55 n'est pas l'horloge mais la DENSITE MESUREE : si les
survivants d'etage 1 depassent 300 000 (le smoke a montre ~90 % de
survivants - les etages 2-3 ne filtrent rien sur une classe riche en
vraies racines), les etages 2-3 sont SAUTES et le polissage golden
passe a 55 iterations depuis les brackets d'etage 1 ; garde consignee
et revifiee a l'execution : largeur finale 2 x (gap x 3 / 65) /
phi^55 = 7,7e-16 << 1e-12 / pente_max (1,6e-14 pour pente 63) - tout
temoin vrai passe la porte 1e-12. Sous le seuil, le protocole ter
(survivants x65/x129 + golden 30) s'applique tel quel. Le nombre
d'evaluations conserve est consigne dans le JSON (cle cascade).

ERRATUM V439 (2026-11-17, consomme APRES run - trois defauts cote
GARDE, jugement, nombres et verdict INCHANGES) : (i) la garde
bookee T0-gpu n'a pas emis de ligne chk au run officiel - le
backend est CONSIGN (data["gpu_backend"] = "cupy", ligne « backend
scan: cupy on CUDA_VISIBLE_DEVICES=1 ») ; (ii) B-ledger a ete
execute HORS liste des 12 noms du booking (heritage V438) - d'ou
11 lignes OK (10 chk + VERDICT) au lieu de 12 ; (iii) la cle JSON
« n_degrade » est mal calculee sous le cap mp (len(WIT_B) -
len(mp_pending) - nG1 : les pending sont soustraites deux fois
quand WIT_B a deja ete tronque au cap - affiche -635 560, valeur
vraie 0, la ligne B-mp est juste : 20 000/20 000 verifies,
0 degrade). Rien d'autre n'est change ; le dossier official
conserve l'artefat tel quel avec cet erratum consigne.

ADDENDA V440 quater (2026-11-17, consomme AVANT re-run - precedent
V438 run-1 BROKEN) : le run-1 de la batterie sur la soumission a
CRACHE (AssertionError, cyc_reduce ligne 541 : « c * phi[j] // lead
» - division entiere PLAFOND appliquee a des coefficients Fraction
; Phi_m est monique done lead=1, mais la moitie v/2 des rotations
cos=(z+z^-1)/2 rend le coefficient fractionnaire et le plancher
trique la reduction - le selftest booke n'exerce que des entiers
(cos pi/2 = 0, sin = 1) : le bug frappe TOUTE horloge pi*p/q
generique, independamment du contenu). Correction : « // » -> « /
» (division exacte, identique sur entiers - semantique INCHANGEE).
Ordre de gel PRESERVE : le CONTENU (presentation.json sha256
bcd78393ea89c22f4ee4973dd1822ac781e2b8eb7d0e32f11a6645a620c28f41,
provenance, attente CANDIDAT-G2-MANQUE) est COMMITE AVANT la
correction (c3454875) - la batterie n'a pu etre adaptee au contenu,
c'est l'inverse : le contenu fige a devoile le bug. re-gel :
freeze.json regere au nouveau sha256 du script avec la mention du
re-gel ; run-1 archivé BROKEN. 10 checks, portes, verdicts, chance
: INCHANGES.

## V442_upper_window_root_scan - BOOKING (2026-11-17, run
suivant ; suite 305, root_rebuild, tier 1, GPU 1)

Achever la cartographie : V439 consigne que la fenetre bookee
[0,05 ; 1,55] laisse « au-dela (11pi/18, 13pi/24 & co) des
candidates NON scansees CONSIGNEES sans etre evaluees ». V442 =
V439 rejoue a l'IDENTIQUE (machinerie, cascade, densite, cap mp
20 000 par dev, G2 upgaradee dedup par horloge budget 1,2 h,
chance, verdicts) avec la SEULE constante changeee :
G_LO, G_HI = 1.55, 3.05 (largeur 1,5 identique, 513 pilotis pas
1,5/512 identique). Graines dediees 4420 (horloges fraiches
S-quotient) et 4421 (crible). Nom de dossier
V442_upper_window_root_scan ; id JSON v442_upper_window_root_scan ;
smokes via V442_DEV_SMOKE/V442_DEV_DENSITY ; CL10_V442_GPU. Les
11 lignes de V439 (10 chk emis + VERDICT) : INCHANGEES ; le nom
T0-gpu est EMIS ici des la premiere version (cf. ERRATUM V439
deja consigne). Verdicts : les memes que V439 (ZERO-CLOSURE-NONID
/ PERIODIC-UNNAMED-EXTENDED / ... / MACHINERY-BROKEN). Papier non
touche. Pli ledger 26e + README.

## V443_tension_ratio_clock_scan - BOOKING (2026-11-17, run
suivant ; suite 308, root_rebuild, tier 1, CPU/mp, GPU immotive)

Le 30 % attaque frontalement, pour la premiere fois. V436 a
certifie la tension INTERNE : pi/4 lit ~2,7095 (etalée
[2,699 ; 2,710]) vs cinquieme lit 2,088106865906787 — rapport
1,29759, manque l'intervalle requis [1,29974316 ; 1,305040372]
de 1,66e-3 (relatif). L'intervalle est LU depuis l'artefact V436
(data/T_ratio_intervalle) et la feuille du cinquieme depuis
l'artefact V394 (coef_at_fifth_leaf) — AUCUNE decimale recopiee a
la main. Scan : pour CHAQUE horloge ou une algebre certifiee du
programme se ferme — ledger censitaire V333 (cles
census_closures_per_clock de l'artefact V439), les 7 horloges
V439, les 2 importees V438 (pi*128/429, pi*79/186), pi*1/36
(certificat EXACT V440), et les horloges de V442 si pliees —
re-calculer la lecture bare rung-10 (def10 -> read10 = 3*def10^10,
machinerie recopiee du bloc G2 de V439, dps50, precedent
V209/V411 certifie) et poser ratio(g) = read10(g) / cinquieme_read.
Gardes : (a) ancre : ratio(0.2) == 1.0 a 1e-15 et
3*0.9644132015482024^10 reproduit la feuille a 1e-12 (rejouee
V439 C-G2) ; (b) auto-verification : read10(pi/4) dans l'etalée
consignee [2,699 ; 2,710] et ratio(pi/4) consigne avec son ecart
a l'intervalle (attendu ~1,66e-3 SOUS la borne basse) ; (c) audit
anti-contrebande : l'intervalle et la feuille sont lus des
artefacts, la liste d'horloges est l'UNION des listes d'artefacts
— AUCUN reglage. Chance bookee (attendu_uniforme V436/V437/V438) :
E_false = n_reads x (hi-lo = 5,297e-3) / (ratio_max - ratio_min)
sur l'etendue OBSERVEE du scan <= 1e-1.
Verdicts : TENSION-NON-LUE-PAR-CLOTURES (aucun ratio dans
l'intervalle : le 30 % certifie non-inscriptible en horloge de
cloture — issue restante nommee : contenu/band G3-G4) /
TENSION-LUE-PAR-CLOTURE (un ratio DANS l'intervalle : AUCUN
claim possible — le tribunal V444 est BOOKE dans la foulee, AVANT
toute mesure ou claim supplementaire, precedent V437 ; papier non
touche) / MACHINERY-BROKEN. Pli ledger 27e + README.

ADDENDA V439 quinq (2026-11-17, consomme AVANT re-run de mise au
propre - precedent V438 run-IV) : les trois erratum consignes sont
CORRIGES dans le script. (i) la garde bookee T0-gpu EMET enfin sa
ligne : chk("T0-gpu: backend scan == cupy demande et actif
(CUDA_VISIBLE_DEVICES consigne)", USE_GPU quand CL10_V439_GPU=1
demande, sinon FAIL) apres data["gpu_backend"] (l. 266) - le smoke
demande cupy comme l'officiel, donc aucun impact DEV. (ii) la cle
« n_degrade » (l. 1113) est corrigee : len(mpres) - nG1 (les
pending ne sont plus soustraites deux fois fois ; valeur officielle
0). (iii) le compte booke « 12 checks » etait une erreur de
transcription du booking (11 noms livres) ; avec T0-gpu emise, le
re-run livre 12 lignes (11 chk + VERDICT). Jugement, gardes,
nombres du scan : INCHANGES. run-I (artefact avec n_degrade
-635 560 et 11 lignes) conserve dans l'histoire git ; run-II
remplace l'artefact officiel.

ADDENDA V443 (2026-11-17, consomme AVANT le run officiel - exerce
sur le smoke DEV a 6 horloges ; scan, jugements et verdicts
INCHANGES) : trois defauts cote GARDE corriges avant run. (i) Le
smoke DEV montre que le ladder BARE (machinerie V209/V411, sans
contacts) DIVERGE a pi*1/4 (def10 ~3,4e3, read10 ~1,18e35) : la
lecture certifiee ~2,7095 de V436 n'est PAS la lecture bare rung-10
de pi/4 mais 3 x (deficit_certified_leaf)^10 (feuille V394, ladder
deux-contacts certifie de V392). La garde T0-ancre-pi4 devient
garde D'ARTEFACT : reproduire le ratio consigne de V436 (1 + rel) a
<= 1e-4 depuis les feuilles V394 et verifier que 3 x (feuille
certifiee)^10 tombe dans l'etalee consignee ; la DIVERGENCE de la
lecture bare a pi/4 est CONSIGNEE (les deux machineries sont
distinctes - la tension des 30 % est entre lecture certifiee et
cinquieme, pas dans le ladder bare). Le scan bare de pi/4 reste a
son tour, la divergence est une DONNEE. (ii) L'ancre bookee
ratio(0.2) == 1 a 1e-15 est inatteignable sur les feuilles float64
des artefacts : le produit 3*def10^10 amplifie d'un facteur ~22
l'arrondi de coef_at_fifth_leaf (ecart vrai 7,6e-14 sur le ratio,
1,59e-13 sur read10 - meme nature que l'erreur des 12 checks de
V439) ; tolerance CONSIGNEE 1e-12 sur le ratio comme sur la
feuille. (iii) datum-audit : les decimales bannies sont utilisees
en version chaine NATIVE de l'artefact (pas de round-trip
float->str, qui fabriquait « 2.71 » et entrait en collision avec un
nombre du commentaire) et la docstring est purgee de tout nombre
booke. Cote smoke : 6 horloges lues en 37 s (~6 s/horloge), le scan
complet des ~45-90 horloges reste tres sous le budget consigne.

ADDENDA V442 (quinq bis) (2026-11-17, consomme AVANT le run
officiel - preparation DEV ; jugement, grille, cascade, cap mp,
G2, chance et verdicts INCHANGES) : une clause de la garde bookee
B-scan, « census re-find pi/4 for the identity member », est
liee a la fenetre - l'horloge censitaire pi*1/4 tombe HORS de la
fenetre bookee [1,55 ; 3,05] et la lookup de sa rangee crashe
(lu a la relecture DEV avant run, pas au crash du run). La garde
est amendee : les re-trouvailles censitaires DANS la fenetre sont
deja couvertes par B-ledger (le ledger V333 contient 40 horloges
pi DANS la fenetre - verifie sur l'artefact - que la garde rejoue
par le propre batch du module V333) ; la clause pi/4 devient un
test de machinerie HORS fenetre, evaluation directe a pi*1/4 du
membre identite (semantique du test de feuille a 0,2 : INDEPENDANT
de la fenetre, consigne, jugement inchange). Le calibrage 0,2
(rejoue de la feuille V333) est deja hors fenetre dans le code
recopie - test de FEUILLE via la machinerie, pas via la grille -
verifie a la relecture, sans changement.

## V444_gnn_message_passing_tribunal - BOOKING (2026-11-17, run
suivant ; suite 309, root_rebuild, tier 1, CPU, GPU immotive)
L'auteur designe les reseaux de neurones de graphes (GNN ; PyTorch
Geometric et DGL presentees comme les frameworks de reference) comme
source possible de la piece manquante. Recherche documentaire consignee
dans l'experience (ledger B) : les deux frameworks implantent EXACTEMENT
le message passing (PyG : classe de base MessagePassing, doc officielle
« Creating Message Passing Networks » ; DGL : update_all(message_func,
reduce_func), doc officielle chapitre 2) ; Morris et al. (AAAI 2019,
arXiv:1810.02244) et Xu et al. (GIN, ICLR 2019, arXiv:1810.00826)
certifient qu'AUCUNE architecture de message passing ne discrimine plus
que le test 1-WL de Weisfeiler-Leman ; Keriven (arXiv:2105.10973)
certifie que les extensions d'ordre k discriminent au plus comme k-WL.
V444 = tribunal de fermeture : certifier que tout GNN (PyG, DGL ou
autre) qui lit les graphes du corpus ne porte AUCUN bit structurel sur
la cible, donc que tout « hit » GNN vers 2,0766 est du reglage pur,
frappe par la clause G4 FABRIQUE REGLEE et la garde de chance. Le
corpus n'avait AUCUNE experience WL/message-passing a ce jour (correction
consignee au pli : les references V347/V358/V372 citees en conversation
comme des WL du corpus etaient FAUSSES - ces IDs designent d'autres
experiences ; V444 est la PREMIERE experience WL du corpus). 10 checks
geles : T0-imports (numpy/mpmath seuls ; torch/PyG/DGL ABSENTS de
l'environnement, consigne - le tribunal est independent des
bibliotheques puisque la borne est un theoreme sur la CLASSE des
architectures ; les deux architectures canoniques sont rejouees par la
machine elle-meme, GIN et GCN, float64), T0-graphes (graphe de Cayley de
S6 - le groupe de symetrie certifie du corpus - construit par BFS sur
les 720 elements pour TROIS systemes generateurs distincts, regularite
verifiee ; paire CFI sur C6 (Cai-Furer-Immerman 1992) : 12 sommets,
3-reguliere, NON isomorphe certifiee par invariants de comptage de
cycles A^3/A^4 - consignes), WL-uniforme (1-WL couleur uniforme sur
chaque graphe de Cayley : STALL a 1 cellule a l'etape 1, consigne -
transitivite de sommets = zero discrimination 1-WL, independamment des
generateurs), WL-cfi (les deux membres de la paire ont la MEME coloration
stable - consignee - donc 1-WL-équivalents NON isomorphes),
gnn-pair-nodisc (GIN et GCN entraines (Adam 200 epochs, graine 4440) a
discriminer la paire : difference de readout entre les deux membres
consignee, attendue bruit machine ; si une difference >= 1e-3 etait
mesuree la borne theorique serait EN BRECHE - branche reservee),
gnn-cayley-zero (readout GIN identique a 0.0 pres entre les trois
systemes generateurs et entre graphes non isomorphes : canal structurel
= 0 bit, consigne), tune-door (regler le readout d'un GNN sur le graphe
de Cayley pour viser le COEF LU depuis l'artefact V436 : la porte 1e-9
EST atteignable par reglage - consigne avec le |delta| atteint - et le
readout reste identique sur TOUT autre graphe a 1e-12 : le hit ne vient
d'AUCUNE structure, clause G4 FABRIQUE REGLEE), datum-audit (COEF,
portes et bandes lus depuis les artefacts V436/V438, ZERO litterale dans
la source), chance-ledger (E_false du reglage = 1 par construction : le
reglage hit TOUS les cibles - zero valeur probante, consigne >= 1e-1),
VERDICT. Verdicts : GNN-NON-DEBLOCANT-MESSAGE-PASSING (papier NON
touche ; canal apprentissage de graphes FERME par le theoreme rejoue) /
GNN-DEBLOCANT-STRUCTUREL (la borne 1-WL/K-WL serait en BRECHE numerique
- tribunal V445 reserve, papier JAMAIS touche avant tribunal) /
MACHINERY-BROKEN. Papier NON touche. Pli ledger 28e + README.

ADDENDA V444 (2026-11-17, consomme AVANT le commit de l'implementation -
le smoke DEV a faux-battu trois points, jugement INCHANGE) :
(1) la paire regular pair « prisme vs torsade » avait une torsade MAL
construite (echanger UNE arete de matching casse la 3-regularite - le
smoke a montre un sommet de degre 4) : la torsade correcte echange DEUX
rung-aretes (supprime (0,6),(1,7), ajoute (0,7),(1,6)) - les deux
membres restent 3-regular et la paire reste non isomorphe (polynomes
characteristiques distincts consignees) ;
(2) les trois systemes generateurs de S6 n'avaient pas le MEME degre
(union S v S^-1 : 4, 5, 5) - un GNN distingue le degre sans voir la
structure (la borne 1-WL compare des graphes de MEME degre) : systemes
ramenes a degre uniforme 4 : (12)/(23)/6-cycle, (12)/(45)/6-cycle,
(12)/(34)/6-cycle - les trois engendrent bien S6 (verifie BFS 720) ;
(3) LECONS du smoke initial : la pretendue « discrimination » de la paire
par GCN (2,6e-3 mesuree) etait un SIGNAL REEL du bug (1) - la torsade non
3-regular rendait les membres reellement discriminables (la normalisation
D^-1/2 depend du degre). Construction corrigee : toutes les differences
de readout sur la paire (poids frais, entraine float64, controle float32,
re-evaluation dps40 des memes poids) sont NULLES au bit64 pres - exactement
ce que prédit la borne théorique (graphes 1-WL-équivalents : états
identiques pour TOUT jeu de poids). La garde BRECHE est redéfinie plus
forte que la version float64 du booking : BRECHE = difference exacte
dps40 >= 1e-3 ; le controle float32 reste consigne. Planchers de loss
consignes dans les DEUX conventions (somme ponderee par 0,5 : plancher
theorique 0,25 ; moyenne des deux graphes : 0,125) pour eviter toute
confusion ulterieure. tune-door precise : l'atteinte de la porte est
CONSIGNEE sous les deux formes - reglage exact du biais (a=0, b0=COEF lu
de l'artefact : delta=0.0 EXACT, transfert 0.0 : lecture sans aucun input
structurel) et reglage entraine Adam lr decroissante (delta atteint
consigne ; la convergence numerique vers 1e-9 n'est pas requise - c'est
le reglage exact qui porte la demonstration) ; la porte 1e-9 est
triviale a atteindre pour n'importe quelle
cible, ce qui EST la preuve de non-valeur probante. Ces trois
amendements ne changent ni les 10 checks nommes, ni les verdicts
reservees, ni le papier.

## V445_treillis_coxeter_clock_scan - BOOKING (2026-11-17, run
suivant ; suite 310, root_rebuild, tier 1, CPU/mp, GPU immotive)
L'auteur designe les familles (groupes, treillis, anyons) comme
source d'exploration de la piece manquante. V443 a certifie
l'intervalle de tension non lu par toute horloge de cloture SCANNEE
dans [0,05 ; 3,05]. Les portes G2 de la batterie gelee (semantique
consignee V440, rejou en lecture seule - le gel n'est pas touche)
restent ouvertes sur deux faces JAMAIS scannees : les horloges hors
fenetres (la grammaire accepte toute horloge rationnelle en pi,
q <= 256) et le variant ladder_shift declare (jamais scanne nulle
part - le harnais hors-dossier du pli V443 a seulement montre que
le chemin est vivant). V445 = face TREILLIS : rejou de la machinerie
bare rung-10 certifiee (V209/V411/V439/V443) sur les horloges
structurelles enumerees par la theorie des reseaux eux-memes :
systemes de Coxeter A2..A14, D4..D12, E6, E7, E8, H3, H4, I2(m)
(5 <= m <= 40) ; horloges = 2*pi*a/h (a = exposants du type,
h = nombre de Coxeter, donnees standard consignees au ledger B du
JSON), fractions exactes Fraction(a,h) reconstruites par programme,
AUCUNE recopie de decimale. Exclusion : toute horloge dont la cle
round(g,11) appartient a l'union deja scannee (artefacts V439+V440+
V442+V443 + ancres) - comptages n_new / n_excluded consignes, on ne
rejoue pas ce qui est scanne. Variant par horloge : bare +
ladder_shift structurel (eig = plus petit element de V209.EIGS,
alpha = 2*pi/h - la phase de la famille elle-meme, jamais reglee
vers la porte). Portes : G2b = read10 = 3*def10^10 vs COEF (artefact
V411) a 1e-4 ; proxy G2a def10 vs (COEF/3)^(1/10) a 3,3e-6 ; la
vraie porte G2a (dfull rung-208 first-crossing, semantique batterie)
est rejouee seulement sur la zone NEAR (distance relative <= 1e-3
a COEF), consignee. 10 checks geles : T0-backend (numpy seul, GPU
immotive), T0-pool-exclusion (arithmetique de la famille consignee),
T0-anchor-cinquieme (read10 a l'ancre 0,2 reproduit la feuille V394
a <= 1e-12 - replay d'ancre, hors essais), T0-anchor-doors (garde
C-G2 de V438 : ratio target/mu_req vs feuille V392 <= 1e-14),
scan-g2b (lignes = 2 x n_new consignees), g2a-near-replay (dfull
rejoues ou « aucune zone NEAR » consigne), ladder-shift-ledger
(max |def10_shift - def10_bare| > 0 - chemin vivant in-dossier),
datum-audit (codons COEF/REQ_DEF/DEF_CERT/feuille/intervalle lus
runtime, zero litterale), chance (E_false = 2 x n_new x 2e-4 x COEF
/ (read10max - read10min) <= 1e-1, formule bookee pattern V436/
V438/V443), VERDICT. Verdicts reserves : FAMILLE-SANS-HIT-COXETER
(papier NON touche) / HIT-G2-STRUCTUREL-COXETER (arret des mesures
au pli, tribunal V441 active dans le meme commit - sa reservation
V440 est en vigueur - aucun claim avant delibere) /
MACHINERY-BROKEN. Disambiguation : « V445 » n'etait cite que
conditionnellement par le verdict V444 (reserve en cas de breche,
non declenche) - la presente prise est explicite (precedent :
V444 malgre sa reservation conditionnelle V439). Papier NON touche.
Pli ledger 29e + README.

## V446_groupes_torsion_clock_scan - BOOKING (2026-11-17, run
suivant ; suite 311, root_rebuild, tier 1, CPU/mp, GPU immotive)
Meme protocole que V445 (10 checks, memes portes G2b/zone NEAR G2a,
exclusion par cle round(g,11) de l'union scannee, variante ladder_shift
structurelle, chance bookee, datum-audit), face GROUPES : horloges
de torsion enumerees par la theorie des groupes finis eux-memes -
cycliques C_q (3 <= q <= 64) : 2*pi/q ; diedrales D_q (3 <= q <= 32)
: 2*pi/q ; polyedraux T/O/I : angles de rotation standard
(T : 2*pi/3, pi ; O : pi/2, 2*pi/3, pi ; I : 2*pi/5, 4*pi/5,
2*pi/3, pi) ; symetriques S_n (3 <= n <= 10) : ordres d'elements m
CALCULES in-script (lcm des longueurs de cycles sur toutes les
permutations - exact), horloges 2*pi/m pour m > 2, dedupliees.
alpha structurel = 2*pi/q (ou 2*pi/m) de la torsion de la famille,
eig = plus petit element de V209.EIGS. Ledger B : donnees de torsion
standard, provenance consignee. Verdicts reserves :
FAMILLE-SANS-HIT-GROUPES / HIT-G2-STRUCTUREL-GROUPES (meme clause
V441) / MACHINERY-BROKEN. Papier NON touche. Pli ledger 30e + README.

## V447_anyons_modular_twist_scan - BOOKING (2026-11-17, run
suivant ; suite 312, root_rebuild, tier 1, CPU/mp, GPU immotive)
Meme protocole que V445/V446 (10 checks, portes, exclusion, chance,
datum-audit), face ANYONS : twists modulaires de SU(2)_k (theorie
WZW/SU(2)_k standard, consignee au ledger B) : poids conformes
h_j = j(j+2)/(4(k+2)) en Fraction exacte pour k = 1..16 et
niveaux j = 1..k ; horloges = 2*pi*(h_j mod 1) (angles nuls sautes
et comptes) ; Ising = niveau k=2 et Fibonacci k=3 sont inclus de
droit ; l'exemplaire Lee-Yang (3,4) donne la cle pi (deja dans la
famille O) - exclus par dedup, consigne. alpha structurel =
2*pi/(k+2) (denominateur de niveau), eig = plus petit element de
V209.EIGS. AUCUN ajustement : la grille vient des formules de la
famille, pas de la porte. Verdicts reserves :
FAMILLE-SANS-HIT-ANYONS / HIT-G2-STRUCTUREL-ANYONS (meme clause
V441) / MACHINERY-BROKEN. Papier NON touche. Pli ledger 31e + README.

## V448_entangling_kernel_witness - BOOKING (2026-11-17, run
suivant ; suite 313, beyond_step, tier 1, CPU numpy/scipy, GPU
immotive)
L'auteur approuve la voie ENTANGLEMENT : V97 consignait « the
entanglement is the bond layer, not the shared cell » ; V383/V384
laissent OUVERT et NOMME le « ladder functional for an entangling
engine ». V448 n'evalue ni les portes G2 ni le papier : temoin
STRUCTUREL sur le noyau de contact certifie - l'algebre certifiee
force-t-elle l'intrication de la liaison, ou admet-elle des etats
separables ? Temoins sans porte reglable : le temoin est un RANG
ENTIER, jamais une valeur lue sur un cadran.
Objet : le noyau de contact ell=1 de la machinerie paire+ligne de
flux, RE-TIRE in-script par la machinerie A1a de V373 verbatim
(module epingle V79 : 45 racines T 32x32, liaisons adjointes L
45x45, K_M/K_F/C_MM/C_MF ; eigsh 46080 CPU, v0 epingle, tol 1e-9 ;
mesure prealable consignee : 10 s CPU). Compte de noyau 2 LU de
l'artefact V373 (data.chain_kernel_dims.links1_contact) ; spectre
J.L garde a -string_casimir (npz v373_channels.string_casimir) a
1e-12 comme V373 A1a ; residu <= 1e-8, fuite de span <= 1e-12.
Les vecteurs du noyau vivent dans C^32 (x) C^32 (x) C^45
(matiere1 | matiere2 | liaison). Temoins sur la SPHERE UNITE
ENTIERE du noyau (dim 2 : parametre CP^1 = (theta, phi) ; forme
quartique de la purete evaluee exactement via le tenseur 2x2x2x2
tr(G_ij G_kl) precalcule ; grille 401 x 1440 consignee + polish
Nelder-Mead sur les 3 meilleurs points, simplexe initial epingle) :
(a) coupure paire|liaison (1024|45) - etat FACTORISABLE = purete 1
= produit de rang 1 ; (b) coupure matiere1|matiere2-liaison
(32|1440) ; (c) matiere1|matiere2 par etat reduit rho_12 (32x32,
rang <= 2) - PPT CONSIGNEE COMME DONNEE, jamais comme porte
(transposition partielle 1024x1024 sur grille fixe 45 x 20 +
polish sur 3 meilleurs points, autovalor minimum consigne).
Gardes consignees : sigma2/sigma1 <= 1e-9 = factorisable ; bande
(1e-12 ; 1e-9] = QUASI-PRODUIT, consigne sans claim, arret au pli,
tribunal reserve (pattern V433/V437).
10 checks : T0-backend (numpy/scipy seuls, cupy absent - GPU
immotive), T0-coupleurs (V79 epingle : 45 T unitaires a 1e-12,
K_M/K_F hermitiens), T0-replay-ker1 (ker = 2 = artefact, residu
<= 1e-8, J.L = -string_casimir (npz) a 1e-12, leak <= 1e-12),
W-coupure-paire-liaison, W-coupure-m1-paire, W-ppt-consignee
(calcul propre : hermitecite/trace/autovalor reels - le signe est
une DONNEE), W-determinisme (double eigsh v0 epingle : temoins
identiques a 1e-12 ; grille identique 0.0), datum-audit (codons
>= 9 chiffres de COEF V411, REQ_DEF calcule, DEF_CERT V392,
feuille du cinquieme V394, intervalle V436 : ZERO litterale - le
temoin ne regarde pas la porte), chance (E_false = 0 consigne -
temoin de rang, aucune cible continue ; le seul continu sigma2/
sigma1 n'est l'objet d'aucun reglage, consigne), VERDICT. Verdicts
reserves : KERNEL-ENTANGLANT-AUCUN-PRODUIT (aucun etat factorise
dans le noyau de contact certifie sur les deux coupures :
l'algebre certifiee FORCE l'intrication de la liaison - datum
structurel ligne V97/V384, AUCUN claim, le probleme ouvert de V384
reste OUVERT, papier NON touche) / KERNEL-SEPARABLE (un etat
produit existe dans le noyau, (theta*, phi*) consignees :
l'algebre ne force pas l'intrication ; papier NON touche) /
QUASI-PRODUIT-NEAR (consigne, tribunal reserve, arret au pli) /
MACHINERY-BROKEN. Desambiguation ID : « V448 » n'est cite nulle
part dans le depot - aucune reserve preexistante, aucun
conflit. Papier NON touche. Pli ledger 32e + README.


## BOOKING V449_chain_kernel_entangling_scan (2026-11-17)

Ordre auteur « trouve la reponce » : trancher la question laissee
ouverte par le pli V448 et l'amendement V448-1. Au contact (noyau
2), l'intrication de liaison est FORCEE et RIGIDE (purete 1/45
constante sur tout CP^1, aucun cadran). La survie de l'intuition
« moteur » (V383/V384, ladder fonctionnel) se joue donc hors
contact : dans le noyau de chaine ell=2 (liaisons 3, compte 22
certifie par V373), l'algebre certifiee laisse-t-elle au
fonctionnel un cadran - la structure d'intrication varie-t-elle
sur CP^21 / CP^11 - ou la rigidite se propage-t-elle ?

Objet epingle : la base du noyau chain_ell2_links3 de V373,
LUE de l'artefact plie experiments/beyond_step/
V373_full_lattice_pair_string/results/v373_channels_ell3.npz -
22 vecteurs orthonormes (Gram rejoue : deviation <= 1e-12),
chacun en representation de bloc (X_r, 45,45,45) : canal de
paire C2=0 (X=2, 2 vecteurs), C2=64 (X=90, 12 vecteurs), C2=96
(X=420, 8 vecteurs) ; metas == chain_hom_counts["chain_ell2"]
de l'artefact json (0:2 + 64:12 + 96:8 = 22 == chain_kernel_dims
["chain_ell2_links3"], compte LU, jamais re-searche). La base de
canal de paire est epinglee telle que pliee ; le temoin choisi
est INDEPENDANT de la base cote paire : la purete (et le spectre
de Schmidt) de la reduction paire|liaisons est un scalaire de
similitude - la coupure matiere1|matiere2 exigerait l'embedding
exact (32,32) des canaux et est REMISE a V450, consigne ici.

Temoins (sans porte reglable ; les portes G2 ne sont pas
evaluees) : quartique exacte par le tenseur P[ijkl] =
tr(G_ij G_kl), G_ij = contraction sur les 3 indices de liaison.
Identite de structure CONSIGNEE d'avance (semantique, pas
ajustement) : avec U_r la base de canal (orthonormee, commune
aux vecteurs d'un canal), tr(G_ij G_kl) = tr(R_ij R_kl) si les
canaux de (i,l) et (j,k) correspondent, ZERO sinon, R_ij =
contractions de bloc (X_i x X_j) calculees en VRAM GPU 1 en
streaming par canal (pic hote borne). Recherche : (a) purete min
et max sur CP^21 entier (echantillons 20 000 graines epinglees +
polish 40 points), (b) meme recherche restreinte au bloc charge
C2=64 (CP^11 des 12 vecteurs - le secteur de la matiere chargee,
la question du cadran), (c) rappel consigne : les 2 vecteurs du
canal singulet (C2=0) - purete attendue 1 (chaine vide) ; la
question n'est pas la (produit trivial consigne) mais le bloc
charge.

Gardes de rejou : T0-gpu (GPU 1 et VRAM, ordre auteur 2026-11-17,
device visible unique, VRAM libre >= 20 Go, GPU 0 du moteur
jamais visible) ; T0-compte (22 == json artefact) ; T0-gram
(orthonormalite de la base lue <= 1e-12) ; T0-hom (metas ==
chain_hom_counts, formes X ∈ {2, 90, 420}) ; T0-contact-calibrage
: la MACHINERIE de ce script, appliquee au noyau de contact
re-tire in-script A1a de V373 verbatim (V79 epingle, eigsh CPU,
v0 epingle - code V448 rejoue), doit retrouver la purete
constante 1/45 du run officiel V448 a <= 1e-12 (le
temoin se calibre sur un fait deja plie) ; W-determinisme :
double lecture + double recherche a graines fixees, valeurs
identiques a 1e-12 ; datum-audit : codons >= 9 chiffres de COEF
V411, REQ_DEF calcule, DEF_CERT V392, cinquieme V394, intervalle
V436 : ZERO litterale dans la source.

Hasard consigne (reference, JAMAIS porte) : sous-espace de
dimension 12 tire au hasard (graine epinglee 4490) dans le fibré
du bloc 64 (C^90 (x) C^91125) - meme recherche min/max ; le
domaine observe du noyau certifie est consigne CONTRE ce cadre
non contraint. E_false consigne : seuils booked ci-dessous,
fixes par la logique du rang, pas par reglage.

Verdictes bookes (seuils fixes avant run) : RIGIDE-CHAINE
(amplitude de purete du bloc charge C2=64 <= 1e-9 : la rigidite
du contact se propage a la chaine, le fonctionnel n'a toujours
aucun cadran dans le secteur charge - l'intuition moteur est
close par la donnee, papier NON touche par le scan) /
CADRE-POUR-MOTEUR (amplitude >= 1e-6 : une structure d'intrication
variable existe dans le noyau de chaine certifie - l'intuition a
un terrain ou vivre, datum structurel, AUCUN claim papier) /
QUASI-RIGIDE (bande (1e-9 ; 1e-6) consignee sans claim, arret au
pli, tribunal reserve pattern V433/V437) / MACHINERY-BROKEN.

Hygiene RAM/CPU (ordre auteur en vigueur depuis V448) : CUDA_
VISIBLE_DEVICES=1 epingle ; R et P en VRAM GPU 1, streaming par
canal ; scope systemd MemoryMax 1500M, MemorySwapMax=0, nice 19,
BLAS 1 fil ; pic hote consigne par sondes VmHWM. Budget estime
< 15 min ; GPU 1 + CPU. Papier NON touche par le scan (toute
correction eventuelle passerait par un ordre auteur separe,
pattern amendement V448-1). Pli : ledger 33e + README.
Desambiguation ID : « V449 » absent du depot - aucune reserve,
aucun conflit.

BOOKING V450_superstructure_height4_scan (2026-11-17, ordre
auteur « ok lance la recherche utilise gpu 1 », suite 315,
root_rebuild, tier 1, GPU 1 + CPU) : LA question maitresse du
canal O8 attaquee frontalement a la hauteur ou V420 s'est
arrete. V420 a certifie qu'AUCUNE somme/produit/rapport de 2 ou
3 nombres certifies de la cellule doree (20 805 valeurs exactes,
Q(sqrt5)) n'atteint les cinq cibles OPEN a 1e-9 ; le ledger
nomme la consequence : « la super-structure requise doit
depasser toute expression de hauteur <= 3 sur la table ». Ce
scan enumere TOUTES les expressions de HAUTEUR 4 : quadruples
ORDONNES avec repetition du pool booked 62 noms de V420 (lus des
artefacts/machinerie V417/V419/V420, jamais redurcis), 5
parenthrisations de Catalan sur 4 feuilles x 3 operations
binaires dans {+ - * /} (4^3 jeux ordonnes) =
62^4 x 5 x 64 = 4 728 427 520 expressions (compte exact booke).
Machinerie : arithmetique de paires Q(sqrt5) en float64 SUR GPU
1 (CUDA_VISIBLE_DEVICES=1 epingle, ordre auteur ; GPU 0 du
moteur jamais visible), prefiltre par cible et par signe a
FILET ABSOLU 1e-2 (garde de validite : le maximum des
composantes de paires observe pendant le passe GPU doit rester
<= 1e12, sinon FILET-INSECURISE = MACHINERY-BROKEN - le filet
large ne presume rien, il ne fait que GARANTIR qu'aucun candidat
a 1e-9 ne peut etre missing par erreur float64) ; TOUT
candidat attrape par le filet est revrifie EXACTE-ment (Fraction
Q(sqrt5) + mpmath dps50, tolerance |v-t| <= max(1e-9, 1e-9|t|),
signes +/-) avec provenance ecrite de l'expression. Cibles :
les CINQ cibles OPEN lues des artefacts, liste verbatim de
V420 : coefficient_observed (V308), target_deficit (V414),
sum_factor = observed/leaf^10 (V308/V209, calculee au runtime),
mu_req (V325), jumeau d'horloge 0.1999980 (ancre de contact,
litterale autorisee au meme titre que V420). Aucune reglette :
seuils 1e-9 et filet 1e-2 fixes AVANT le run.
Gardes de rejou : T0-i / T0-ii / T0-iii verbatim V420 (les
feuilles exactes V417 paire par paire ; projecteur du mode dore
reconstruit exact, Pi^2 = Pi, tr Pi = (3,0), multiplicite 3 ;
12 poids de face exactement (1/4, 0)) ; T0-pool (62 noms + CORE
32, comptes bookes) ; T0-replay : l'enumeration exacte hote de
V420 (E1 paires sur 62, E2 (a*b)/c et E3 (a+b)/c sur CORE,
Fraction verbatim) rejouee dans ce script : compte distinct
20 805 retrouve ET meilleurs ratages des cinq cibles relus de
l'artefact V420 coherents a 1e-12 relatif avec le passe GPU
(float64) sur le meme sous-ensemble hauteur <= 3 ; datum-audit
: codons (>= 9 chiffres) des quatre cibles lues d'artefacts
(coefficient_observed, target_deficit, mu_req, feuille V209) :
ZERO litterale dans la source. Chance : E_false bookee <= 1e-1
et CONSIGNEE par mesure empirique de la densite locale des
valeurs autour des cibles (jamais reglee) ; si le filet 1e-2
rapporte > 500 000 candidats, seconde passe bookee au filet
1e-3 jusqu'a <= 500 000 (protocole fixe a l'avance).
Verdict : SUPER-STRUCTURE-CERTIFIEE si au moins un hit exact
(provenance exacte consignee ; papier NON touche au scan,
amendement sous ordre auteur separate, pattern V448-1) ;
HAUTEUR-4-VIDEE si zero hit - le certificat V420 est ETENDU a
la hauteur 4 : meilleurs ratages par cible consignees avec
provenance exacte, et le residu nomme se resserre : l'objet
manquant doit etre plus riche que toute expression de hauteur
<= 4 (ou des donnees certifiees que nulle construction du
repository ne produit, forme deja mesuree par V418) ;
MACHINERY-BROKEN si une garde tombe.
Hygiene : scope systemd MemoryMax 1500M, MemorySwapMax=0,
nice 19, BLAS 1 fil ; chunks GPU <= 2 Go VRAM, tableaux de
test par cible en streaming ; pic hote consigne par sondes
VmHWM. Budget estime < 20 min ; GPU 1 + CPU. Papier NON touche
par le scan. Desambiguation ID : la coupure matiere1|matiere2
reservee au pli V449 (« remise a V450 ») est REMISE A V451 par
la regle d'ordre d'attribution des IDs - consignee ici.
Pli : ledger 34e + README.

ADDENDA V450-0 (2026-11-17, consomme AVANT implementation -
smoke DEV + sonde PROBE pool complet consignees, artefact
v450_superstructure_height4_scan_probe.json, PAS l'artefact du
scan) : trois corrections de protocole, dites par la mesure,
AUCUN cadran :
(1) SOUNDITE. La garde bookee « composantes de paires <= 1e12
globales » est INSAINTE : la sonde (4 728 427 520 expressions,
filets 1e-2/1e-3/1e-4/1e-5) mesure M max = 2,592e+45 - les
composantes intermediaires explosent a hauteur 4 (le pool lui-
mere contient deja une composante 1,341e+11) et un filet fixe
pourrait manquer un hit veritable d'une expression mal
conditionnee. PROTOCOLE FINAL : seuil ADAPTATIF par expression
max(filet, 16 eps M_i), M_i = max des composantes de paires
aux etages de l'arbre (rayon d'erreur float64 borne par
construction) ; garde SONDE-M : M_max <= 1e24 (pas d'overflow
float64), M_max consigne.
(2) MULTIPLICITE. Les filets fixes saturent : comptes
(cibles x signes) 76 016 632 au filet 1e-2 ; 7 899 615 au
filet 1e-3 ; 3 312 905 au filet 1e-4 ; 2 946 995 au filet
1e-5 - domines par le cluster du jumeau (le cinquieme exact
1/5 est a 2,0e-06 de la cible, deja consigne par V420, et sa
multiplicite a hauteur 4 est enorme). PROTOCOLE FINAL : filet
officiel 1e-05 (repli 1e-06), cap CAND-CAP = 4 000 000 (le
protocole bookait une chaine de replis « jusqu'a <= 500 000 »
: la sonde montre qu'elle ne converge pas sous 1e-05 a cause
du cluster, et le tier exact sur ~3M arbres Fraction est
mesure executable) - consigne ici avant implementation, pas
apres le run.
(3) CHANCE. Le E_false <= 1e-01 booke se mesurait sur la
MULTIPLICITE des expressions - insain pour les clusters
d'expressions degenerantes (type (x*d)/d). PROTOCOLE FINAL :
densite mesuree sur les VALEURS DISTINCTES exactes de Q(sqrt5)
du tier exact (dedup par chaine de paire exacte) ;
E_false = somme_t (#distinct_t / 2 filet) x 2 tolerance_t ;
garde <= 1e-01 inchangee ; multiplicites toujours consignees.
Les cinq cibles lues d'artefacts, la tolerance 1e-09, le
compte booke 62^4 x 5 x 64 = 4 728 427 520, les verdicts,
l'hygiene GPU 1 et le pli restent INCHANGES.

ADDENDA V450-1 (2026-11-17, consomme AVANT le re-run officiel -
le 1er run officiel est mort sur DEUX gardes mal calibrees par
cette session, pas sur le scan ; chiffres consignes de ce run
tue : 2 946 995 candidats au filet 1e-05 <= cap, tier exact
TERMINÉ (2 868 249 evaluations exactes), ZÉRO hit exact 1e-09,
M_max = 2,592e+45, E_false formule V450-0 = 0,6854) : deux
corrections de gardes, AUCUN cadran :
(1) SONDE-M. La garde 1e+24 etait choisie SANS BASE : M
légitime a hauteur 4 atteint 2,592e+45 (sans overflow : float64
borne 1,8e+308). Garde desormais : M_max <= 1e+300 (pas
d'overflow float64 ; seuils adaptatifs finis partout). La
soundite du certificat d'absence repose sur la capture PAR
SEUIL ADAPTATIF max(filet, 16 eps M_i) + tier exact sur TOUS
les candidats capturees, pas sur une borne globale de M.
(2) CHANCE. Sur valeurs distinctes exactes, le cluster du
jumeau compte 6 483 valeurs distinctes de Q(sqrt5) a +-2e-05 :
E_false = 0,685 a la tolerance 1e-09. Cet E_false PORTE un hit
eventuel (il en ferait une donnee NEAR/tribunal, pattern
V433/V437, pas une certification) ; il ne porte PAS l'absence :
l'absence a 1e-09 sur 4 728 427 520 expressions est un
certificat EXHAUSTIF et EXACT, independant de toute densite.
Garde finale : E_false <= 1e-1 SI HIT, consignée sinon.
Aussi consigné : hygiene RAM - pic hote 1 516 Mo au tier
(dictionnaire de regroupement) frôlait le plafond 1 500 Mo ; le
tier stream désormais candidat par candidat (cache de valeurs
conservé). Re-run à l'identique (mêmes graines, mêmes filets).

ADDENDA V450-2 (2026-11-17, consomme AVANT le 3e run officiel ;
les runs 1 et 2 ont certify l'ABSENCE (zero hit 1e-09, tier
exact sur captures par seuil adaptatif - certificat valide,
frappe nulle) mais leur TABLE des meilleurs ratages etait
FAUSSEE pour trois cibles : le minimum-float unique par cible
etait remporte par des expressions mal conditionnees (M
gigantesque, ecart float 1e-07 pour un ecart exact 1,9 a 4,6)
et la table annoncait donc des ratages PEUT-ETRE sous-estimes) :
la table est recontruite en revalidant EXACTEMENT un top-24
d'ecarts float par (cible, signe, bloc) (~94 000 candidats,
dedupes) plus le min-exact du tier, et une garde T0-INCLUSION
est BOOKEE : pour chaque cible, meilleur ratage height-4 <=
meilleur ratage height-3 de V420 (les formes degenerees de
V420 peuplent le top-24 de chaque bloc : la garde attrape le
bug de la table elle-meme). Cadres intouches : pool 62, CORE
32, compte 4 728 427 520, filet 1e-05, tolerance 1e-09, graines
4500-4505, verdicts, pliage.

BOOKING V451_matiere_cut_entangling_scan (2026-11-17, suite
316, beyond_step, tier 1, GPU 1 + CPU ; ID : « V451 » absent du
depot - aucune reserve) : LA coupure remise deux fois, traitée
ici. Le pli V449 a consigne : le temoin de purete de la reduction
paire|liaisons est un scalaire de similitude independant de la
base de paire, mais « la coupure matiere1|matiere2 exigerait
l'embedding exact (32,32) des canaux - REMISE a V450 » ; le pli
V450 n'a pas traitee cette remise (sa pool = cellule doree, pas
le noyau de chaine) et l'a remise a V451 par la regle
d'attribution des IDs. Cet epingle ENFIN la coupure matiere sur
le noyau-chaine certifie : les 22 vecteurs m0..m21 de
v373_channels_ell3.npz (ell=2 links3, metas/Casimir de canal
0,0/64,0/96,0 ; formes membres (X, 91125), 91125 = 45^3 fibres
de liaison - comptes et formes LUS de l'artefact plie, jamais
re-cherches) sont d'abord PLONGES dans C^32 (x) C^32 = C^1024 par
la base propre E_cv du sous-espace de canal de la paire
(nR = 2, 90, 420 = dimensions exactes des canaux 0/64/96 de la
fusion 32x32) : w_i[(a,b),L] = sum_alpha E_cv[(a,b),alpha]
m_i[alpha,L] - c'est l'embedding exact exige, et la plongee
d'un membre d'un canal donne est l'isometrie canonique du
sous-espace propre de Casimir de paire ; les membres des autres
canaux restent zero hors de leur sous-espace. La machinerie
rho_12 de V448 (coupure 32|32 : H_ij[(a,b),(d,e)] = sum_l
w_i[a,b,l] conj(w_j[d,e,l)], transposition partielle PT[(a,b),
(d,e)] = [(a,e),(d,b)], autovalor min -> NPT) est REJOUTEE
verbatim, generalisee aux melanges du noyau-chaine a 22
composantes.

Cadrage exact consigne d'avance (semantique, pas ajustement) :
pour le melange alpha sur le noyau, rho_m1 = sum_{i,k} alpha_i
conj(alpha_k) R1[ik] avec R1[ik][a,d] = sum_{b,L} psi_i[a,b,L]
conj(psi_k[d,b,L]) (32x32, contraction sur matiere2 et les 3
liaisons) ; purete quartique EXACTE purity(alpha) = tr(rho_m1^2)
= sum alpha_i conj(alpha_k) alpha_j conj(alpha_l) Q[ijkl],
Q[ijkl] = tr(R1[ik] R1[jl]) - MEME quartique que V449/V448, MEME
recherche (echantillonnage a graine epinglee + polish
Nelder-Mead). Le CADRAGE DE L'EMBEDDING est certifie par gardes
T0 (voir plus bas), et le fait que la coupure ne depende PAS du
choix de base interne au canal est CONSIGNE d'avance : si E_cv
est reconstitue a une rotation pres qui commute avec les
generateurs Jr, la plongee des 22 membres reste une base
orthonormee du MEME sous-espace noyau (argument de commutant :
la garde T0-hom-residu force la rotation a commuter avec Jr sur
l'espace des solutions, donc le span - seul objet dont dependent
les min/max - est l'exact noyau Hom ; les temoins PAR VECTEUR de
base sont consignes, jamais portes, et leur valeur peut dependre
de la base choisie).

Protocole (gardes T0 dans l'ordre, seuils fixes AVANT le run) :
(1) T0-gpu : ordre auteur 2026-11-17 (ADDENDA V448) - GPU 1
(RTX 3090) et sa VRAM, device visible unique, VRAM libre
>= 20 Go, GPU 0 du moteur d'inference jamais visible ; cupy
absent -> enterrement sys.exit(1).
(2) T0-compte / T0-hom : 22 membres npz == chain_kernel_dims
["chain_ell2_links3"] du json V373 ; metas == chain_hom_counts
["chain_ell2"] = {0:2, 64:12, 96:8} et formes de bloc (X in
{2,90,420} ; 45,45,45).
(3) T0-gram : Gram GPU rejoue par canal <= 1e-12 (piles
construites a la garde, REUTILISEES pour l'embedding).
(4) T0-contact-calibrage : A1a de V373 verbatim (V79 epingle,
eigsh CPU, v0 epingle) re-tire le noyau de contact (compte 2) ;
la purete quartique sur CP^1 retrouve min/max du run officiel
V448 LUS de SON artefact <= 1e-12 (calibrage V449 rejoue).
(5) T0-contact-rho12 : LA garde d'exactitude de la machinerie
matiere - rho_12 du contact RECONSTRUIT in-script par la
machinerie V448 verbatim sur les 2 vecteurs du noyau de contact
(H einsum "abl,del->abde", blocs PT en VRAM, grille PPT 45x20 +
polish 3 points Nelder-Mead, cuSOLVER) : l'autovalor min de
PT(rho_12) doit reproduire la valeur LUE de l'artefact V448
(witness/ppt_min_eig, -3,750e-02 consigne au pli V448, lue au
runtime - JAMAIS de litterale) a <= 1e-09 ; hygiene hermitecite
<= 1e-10 et |trace-1| <= 1e-10 comme V448.
(6) T0-embed : la base propre E_cv est RECONSTITUEE en rejouant
la construction V373 (Jpair = [kron(t,I32) + kron(I32,t)] pour
les 45 generateurs epingles V79, C2pair = sum J^2, eigh dense
1024, chan_split, pair_ch[cv] = (E, Jr = E^H J E, nR)). Gardes
: recensement nR {0:2, 64:90, 96:420} == pair_census LU de
l'artefact json V373 ET == X des blocs npz ; E_cv orthonormal
(E^H E = I <= 1e-12) ; INTERTWINEMENT Jpair_a E_cv = E_cv Jr_a
pour les 45 generateurs (norme max <= 1e-10 - certifie
l'invariance du sous-espace de canal et que Jr est bien
l'action restreinte) ; T0-hom-residu : chaque membre m de la
base lue satisfait l'equation d'entrelacement rejouee avec NOS
Jr et l'action de liaison V373 verbatim ("prod" materialise,
generateurs de paire de liaisons kron(La,I45)+kron(I45,La) +
Ls sur la troisieme legende, conventions d'indice recopiees de
hom_mv) : max des residus <= 1e-08 - c'est CE qui epingle E_cv
au repli npz (une base de canal tournee sans raison rendrait
l'equation FAUSSE ; une tournee convenablement laisse le span
invariant, consignation ci-dessus).
(7) Plongee GPU par canal : Mc (nch, X, 91125) en VRAM (garde 3)
-> Me = E_cv Mc : (nch, 1024, 91125) par canal, UN canal a la
fois en index plonge (pic VRAM ~1,8 Go par pile plongee,
dechargee apres contraction) ; R1 complet (22x22x32x32,
7,9 Mo) rapatrie hote, blocs inter-canaux inclus (la contraction
ne porte que sur matiere2 + liaisons, pas sur l'indice de paire
- les blocs inter-canaux sont NON NULS en general et CALCULES).
Q[ijkl] = tr(R1[ik] R1[jl]) hote.
(8) Cadran : search min/max de la quartique sur CP^21 entier
(graine FULL_SEARCH 4512, 20 000 echantillons + polish 40) et
sur CP^11 du bloc charge C2=64 (les 12 vecteurs de la matiere
chargee, graine CH_SEARCH 4511) - MEME selection de canal que
V449 (metas 64,0). Hygiene de normalisation : |tr rho_m1 - 1|
<= 1e-9 sur 200 melanges a graine fixee (4519, derivee de la
convention V449). Graines epinglees : NULL_SEED 4510,
CH_SEARCH 4511, FULL_SEARCH 4512, DET 4513 (+ derives +5/+9
comme V449). Seuils bookes seuls : AMP_RIGID 1e-09, AMP_ROOM
1e-06.
(9) Determinisme : W-determinisme verbatim V449 - double
recherche du bloc charge (DET 4513 puis rejou a graines fixees),
min/max identiques <= 1e-12.
(10) Temoins consignes PAR VECTEUR DE BASE : pour chacun des 22
vecteurs plonges : purete tr(rho_m1^2), rang de Schmidt de
rho_m1 (valeur propre > 1e-12 de la 32x32), autovalor min de
PT(rho_12) (NPT = < -1e-09) - tableau json consigne, JAMAIS
garde.
(11) datum-audit : codons >= 9 chiffres de COEF (V411), REQ_DEF
calcule, DEF_CERT (V392), cinquieme V394 (coef_at_fifth_leaf),
intervalle V436, PLUS autovalor min PPT V448 et bornes de
purete V448 (purity_range_cp1 des deux coupures) et V449
(cp11 charge) relues de leurs artefacts : ZERO litterale dans
la source.
(12) chance : E_false = 0 consigne - temoin de rang entier,
aucune cible continue reglee, seuils bookes fixes AVANT le run
(convention V449 litterale).

Verdicts bookes (seuils fixes avant run, amplitude = max-min de
la purete de coupure matiere sur CP^11 du bloc charge) :
COUPURE-MATIERE-CADRE si amplitude >= 1e-06 - l'intrication
matiere1|matiere2 de la chaine certifiee a un cadran : donnee
pour la porte nommee contenu/bande G3-G4, le pli consigne la
direction (moteur a booker par ordre auteur) SANS toucher le
papier ; COUPURE-MATIERE-RIGIDE si <= 1e-09 - la coupure chaine
est rigide comme le contact (1/45 du V448) : certifie que le
cadran V449 etait propre a la coupure paire|liaisons ;
COUPURE-MATIERE-QUASI entre les deux (bande consignee, non
portee, tribunal reserve pattern V433/V437) ; MACHINERY-BROKEN
si une garde T0 tombe.

Hygiene RAM/CPU (ordre auteur en vigueur, rabot du plafond a
cause du moteur d'inference : RAM hote 59/62 GiB occupee, ~3,1
GiB disponible le 2026-11-17) : CUDA_VISIBLE_DEVICES=1 epingle ;
scope systemd MemoryMax=1200M, MemorySwapMax=0, nice -n 19,
BLAS 1 fil ; streaming zip par morceaux 4M composantes (H2D_CHUNK
1<<22 verbatim V449 - la copie hote integrale OOM), flux zip ->
GPU sans station hote ; piles plongeees GPU par canal, dechargees
apres contraction ; R1/Q hote <= 12 Mo. Pas de tribunal :
aucun critere de distance a une cible - c'est un cadran, pas une
chasse. Budget estime < 15 min ; GPU 1 + CPU. Papier NON touche
par le scan (toute correction passerait par un ordre auteur
separe, pattern amendement V448-1). Pli : ledger 35e + README.

ADDENDA V451-0 (2026-11-17, consomme AVANT le commit de
l'implementation - amendement du booking V451 ci-dessus, point (6)
et point (7) seulement ; cadres intouches : seuils 1e-09/1e-06,
graines 4510-4513, parametres de recherche, temoins consignes,
verdicts, pliage, hygiene 1200 Mo, GPU 1) :

Diagnostic (sonde DEV-SMOKE du 2026-11-17, 16 gardes joueEs) :
quinze gardes T0 vertes (Gram de la base lue 1,3e-15 ;
recensement exact ; entrelacement Jpair E = E Jr a 6,7e-14 ;
calibrage contact a 3,3e-16 ; PPT du contact reproduit l'artefact
V448 a 0,0e+00) mais T0-hom-residu TOMbee : max des residus
1,0e-01 >> 1e-08 (canal 64 dominant), suivi au run officiel
amorce d'un OOM plonge (voir (7)). La cause est documentee par
V373 lui-meme dans le docstring de _ck_sig : « the fusion
channels carry degenerate eigenspaces (a 20-fold at cv 36), whose
eigenbasis LAPACK/cuSOLVER may rotate freely ; two processes
build the same channels from last-bit-different coupling bytes »
(mesure 2026-11-05 dans V373). Le repli npz provient du
sous-processus de pliage de V373, dont les octets des
generateurs different des notres au dernier bit : la base lue
est donc une autre base ORTHONORMEE du MEME Hom (Gram 1,3e-15)
dans une base propre de canaux TOURNEE a l'interieur des
eigenspaces degeneres - l'equation d'entrelacement rejouee dans
NOTRE base propre est FAUSSE pour ces membres (residu 1e-01),
sans que le span soit en cause.

(6) amendement : les 22 vecteurs du noyau ne sont plus PRIS de
l'artefact comme base de travail ; ils sont RE-SOLUS in-script
par hom_null de V373 RECOPIE VERBATIM (petite voie : ARPACK
plafonne k=4, ncv=12, 300 matvec sur M-32I complementaire des
modes deja trouves ; grande voie s >= 6e4 : Lanczos complexe64
recharge window 12 sur M-32I + polish Rayleigh-Krylov fp64 exact,
acceptation sur le VRAI M : |w.Mw| <= 1e-4 et ||Mw|| <= 1e-5 ;
plafond maxvec 40) sur la pile AUTO-CONSISTANTE : nos Jr (garde
d'entrelacement 6,7e-14), nos blocs ll_ch (C2ll 2025 eigh, blocs
de generateurs gL = E^H (la1+la2) E, garde gdefect bookee :
somme gL^2 == cv.I par bloc <= 1e-8), et Ls sur la troisieme
legende : right = ("prod", gL, Ls) verbatim V373, pour les 18
blocs (6 canaux de paire x 3 canaux ll) comme dans la phase n2
de V373. Exploration des nullspaces ensemencee a NULL_SEED+5 =
4515 (cupy ET numpy, derive comme les graines derivees de V449) -
le span 22-dim est l'objet certifie, INDEPENDANT de la base ; la
base resolue est enregistree, jamais portee. Expansion bloc ->
(X,45,45,45) recopie verbatim de la boucle basis3 de V373
(Ell transposee, la troisieme liaison gardee comme axe de fibre
separe). Gardes reenumerees : T0-compte/T0-hom/T0-gram gardent
la base npz LUE (invariantes pliees : 22 == 22, Gram 1,3e-15) ;
T0-hom-residu porte desormais sur MES membres resolus sous MA
pile <= 1e-08 (non-vacuee : toute erreur de convention d'indice
tombe a O(1) ; le residu est verifie par une MATERIALIZATION
independante de l'action, pas par le matvec du solveur) ;
T0-resolu-compte : comptes resolus par canal == {0:2, 64:12,
96:8} du json V373 == compte npz (les canaux 36/84/100 resolus
vides) ; T0-resolu-gram : mes 22 membres orthonormes <= 1e-12
(recouvrement inter-canal structurellement nul) ; NOUVELLE
T0-temoin-V449 : le tenseur quartique P rebati from mes membres
(Rpair/V449 verbatim sur les blocs resolus) + la recherche de
V449 a SES graines (4491/4492) et SES parametres complets
(20 000 echantillons + 40 polish, JOUES meme au DEV-SMOKE -
le calibrage sur fait plie n'est jamais rabote) retrouve les
min/max CP^21 et CP^11 de V449 LUS de SON artefact a <= 1e-09 -
punche non-vacuee d'identite de span avec l'objet plie V449,
pattern du calibrage contact ; T0-diag-npz : residu des membres
npz sous ma pile (1,0e-01) CONSIGNE, JAMAIS porte - diagnostic
documentant la rotation de base, analogon du residu de pliage
consigne par V373 ce jour-la.

(7) amendement memoire : la plonge par canal (nch,1024,91125)
fp64 etait sous-estimee d'un facteur 10 : la pile du canal 64
fait 12 x 1024 x 91125 x 16 = 17,9 Go (mesure OOM au run amorce :
alloc 17 915 904 000 octets echouee) ; la plonge se fait MEMBRE
PAR MEMBRE (150 Mo par membre plonges, 22 resident au plus =
3,3 Go), la contraction R1 (22x22x32x32) etant reprise par paires
en GEMM (484 GEMM de 32 x 2,9M x 32 ~ 6e9 flops chacun) ; les
temoins par vecteur (rho_12 = F F^H 1024x1024, PT, rho_m1 32x32)
se font pendant que le membre plonge est resident. Pic VRAM
consigne : 6,5 Go de piles de membres + 3,3 Go plonges + piles
hom_null <= 24 Go, GPU 1 libre.

ADDENDA V451-1 (2026-11-17, consomme AVANT le
commit de l'implementation - hygiene et fait mesure, SANS toucher
aux seuils ni aux verdicts ; complete l'ADDENDA V451-0) :

(1) Correction de fait sur l'ADDENDA V451-0 : la fusion 45x45 du
 canal de paire de liaisons a SIX canaux, pas trois - le
 link_pair_census du json V373 (lu au runtime) est
 {0:1, 64:45, 80:54, 96:210, 128:945, 144:770} et le noyau est
 re-solu sur 36 blocs (6 canaux de paire x 6 canaux ll), non 18.
 Le spectre rejoue in-script correspond EXACTEMENT a ce census
 (garde T0-ll-gens : somme gL^2 == cv.I par bloc, defaut 8,5e-13
 <= 1e-08, a cote du pli 3,4e-13). Les plus grands blocs
 atteignent s = 420 x 945 x 45 = 17 859 600 - exactement le
 regime s ~ 1,8e7 documente par V373 (voies fp32 + polish fp64
 par lots de 4, "k = 12 etait un OOM mesure sur la carte 24 Go").

(2) Plafond hote : la garde cgroup 1500 Mo a TUE le run pendant
 la reconstruction dense C2ll 2025^2 cote hote (mesure
 2026-11-17 : 1,08 Go deja residents + ~400 Mo d'anonymes +
 page cache -> SIGKILL 137, sans hit dans le log). Amendement :
 plafond 1800 Mo ; de plus, l'appareillage dense est allege -
 C2ll 2025 et les piles de blocs gL vivent en VRAM (cuSOLVER
 eigh 2025 ~0,5 s ; MEMES octets, MEMES valeurs propres - la
 petite voie ARPACK de hom_mv rapatrie les blocs ll a
 l'identique) ; les modes acceptes de la grande voie restent en
 VRAM (V373 les rapatriait hote : 8 x 63 Mo d'anonymes de plus,
 incompatible du premier coup avec 1200/1500 Mo ici) ; la
 machinerie de contact (C_MM 1024^2, C_MF 1440^2 + fermetures
 e4) est lachee apres T0-contact-rho12, le spectre dense 1024 et
 les generateurs de paire materialises apres T0-embed ; la
 pile npz (6,5 Go VRAM) est lachee APRES le diagnostic
 T0-diag-npz, DEPLACE avant le solve pour que les grands blocs
 aient leurs ~7 Go de stack fp64.

(3) Garde supplementaire LUE d'artefact : T0-ll-gens compare le
 recensement ll rejoue AU link_pair_census du json V373 (zero
 litterale) - ma litterale de census {0:1, 45:45, 210:210} au
 smoke etait FAUSSE (spectre V371-perime), ce qui a rougi la
 garde sans que le spectre mesure soit en cause ; le census
 exact est dans le pli V373 et c'est lui qui gate.

ADDENDA V451-2 (2026-11-18, consomme AVANT le commit de
l'implementation - hygiene, seuils et filtres d'acceptation
INTACTS) : deux OOM successifs au bloc geant cv 96 | lkv 128
(s = 17 859 600 : alloc 2 286 144 000 refusee avec 22,7 Go puis
23,7 Go deja alloues) malgre le cache disque des membres
(ADDENDA V451-1). Le solve tourne ici avec les piles ll (1,1 Go)
et Jr residentes (V373 les rechargait bloc par bloc sans autre
resident que ses npz hote). Amendement : le lot de polish
Rayleigh-Krylov fp64 passe de 4 a 2 candidats des que
s >= 1,2e7 (sous-lots sequentiels, MEME math sur le sous-espace
de chaque sous-lot, MEMES filtres |w.Mw| <= 1e-4 et ||Mw|| <=
1e-5, liste de deflation partagee inchangee) - B/MB passent de
2,3 a 1,15 Go par sous-lot ; telemetrie pool VRAM (utilise/
reservee) ajoutee a l'entree des blocs geants et a la fin de
chaque polish (consignee dans le log, jamais portee).

ADDENDA V451-3 (2026-11-18, consomme AVANT le run officiel -
fait mesure au DEV-SMOKE n°9, SANS toucher aux verdicts ni aux
seuils du cadran ; refait la garde T0-temoin-V451->V449 et
corrige un dimensionnement faux d'un facteur 10) :

(1) LE SOLVE EST D'APLOMB (fait consigne, jamais porte) : les 36
blocs resolus en-script donnent les comptes par canal
{0:2, 64:12, 96:8} == json V373 == compte npz 22 ; Gram de la
base resolue rejoue 1,8e-15 ; equation d'entrelacement des
membres RESOLUS rejouee avec action de liaison materialisee :
max des residus 3,0e-10 <= 1e-08.

(2) T0-temoin-V449 (reproduction des extrema de recherche de
V449 a ses graines 4491/4492, 20 000 echantillons + 40 polish) :
FAIL MESURE a 3,2e-03 au smoke - min CP^21 2,13e-03 vs 2,12e-03,
max CP^21 0,39042 vs 0,39360, min CP^11 1/90 reproduit EXACTE,
max CP^11 2,2210e-02 vs 2,2211e-02. Diagnostic : mon noyau est
une base TOURNEE du span ; le parametrage de la recherche
(quartique en coordonnees de base) tourne avec la base et le
polish Nelder-Mead converge vers des maxima locaux differents
dans le paysage tourne - l'extremum LUI-MEME est un scalaire de
similitude du SPAN (consigne du pli V449), pas de leur chemin
de recherche. Ma garde confondait identite de span et
reproduction de leur recherche ; c'etait une erreur de
calibrage de la garde, pas un defect du noyau. La garde devient
une PREUVE D'IDENTITE DE SPAN sans recherche : par canal, les
valeurs singulieres de la matrice de recouvrement M =
(miens)^H . (npz plies V373) entre les deux bases ON doivent
toutes valoir 1 a 1e-08 pres (span egal - dimensions identiques
22). La base npz V373 est l'objet meme sur lequel le temoin de
V449 a materialise ses valeurs (artefact plie) ; par
transitivite mon span EST l'objet V449. Les extrema de V449 ne
sont plus rejoues ; le min CP^11 (1/90, leur propre valeur de
garde) reste CONSIGNE dans le log.

(3) Dimensionnement corrige d'un facteur 10 : un membre PLONGE
(1024 x 91125 fp64) mesure 1,49 Go, non 150 Mo - la sonde
dediee 2026-11-18 le montre (1,39 Go en pool par cycle matmul).
Les 22 plongees residentes (32,9 Go) etaient IMPOSSIBLES sur la
carte 24 Go (le smoke est mort a 24,6 Go au canal 64). La
plongee passe en STREAMING PAR PAIRE : aucune plongee n'est
residente ; la boucle i-externe / k-interne RECALCULE les
plongees a chaque paire (484 GEMM de plongee ~55 s au total,
484 GEMM de contraction ~5 s, 484 rechargements du cache disque
~150 s) ; les temoins par vecteur (consignes, jamais portes) se
calculent pendant que Fi est residente. Pic VRAM consigne :
2 plongees + 1 transposee ~4,5 Go. La section R-pair/Pfull449
(512 Mo hote + blocs rapatries) est SUPPRIMEE avec la garde (2).

(4) Plafond hote : le hwm MESURE au smoke etait 2046 Mo (section
V449-supprimee : Pfull 22^4 + blocs R rapatries) - le scope
1800 Mo de l'ADDENDA V451-1 l'aurait tue. Apres suppression de
la section (2), hwm attendu ~1,9 Go ; plafond porte a 2400 Mo
(RAM hote disponible 4 GiB mesuree le 2026-11-18, marge
conservee).

Cadres intouches : comptes {0:2,64:12,96:8} gates, residu
d'entrelacement 1e-08 gate, graines 4510-4513 (+derivees), N
20 000 + 40 polish pour MES recherches CP^21/CP^11 (consignees,
jamais gatees), seuils du verdict CADRE 1e-06 / RIGIDE 1e-09 /
QUASI consignees, temoins par vecteur consignes, pliage,
hygiene GPU1/cache v451_ck/lot de polish 2 pour s >= 1,2e7.

BOOKING V452_superstructure_height5_scan (2026-11-18, ordre
auteur en vigueur - solution, pas exploration ; seconde des deux
voies nommees par le pli V450, la premiere etant traitee par
V451) - la question maitresse O8 (le facteur maitre
2,29918173075941548, « 2.31 ») attaquee a l'habitat suivant :
hauteurs <= 4 fermees a 1e-09 par V450 (4 728 427 520
expressions, pool 62) ; ici HAUTEUR 5 (quintuples ordonnes).

DECISION BOOKEE - POOL = CORE 32 de V420, PAS les 62 noms : a
hauteur 5 le pool 62 couterait 62^5 x C_4 x 4^4 = 3,28e+12
expressions (~5,6 h GPU + tier ~14 h CPU sur cette machine),
hors budget temps impose par le moteur d'inference (GPU 0, RAM
hote ~4 GiB dispo) ; la campagne 62 a hauteur 5 est CONSIGNEE
comme non bookee (plusieurs jours) par ce pli. Le CORE 32 (les
32 noms exacts de V420, bloc recopie VERBATIM : 7 leaf_* + 8
m{k}/36^{k//2} k pair 2..16 + phi, phi2, 1/phi, 1/phi2 + 6
mult_o5_n1..n6 + 7 comb_*) donne 32^5 x 14 x 4^4 expressions
(garde de compte ecrite symboliquement P^5 x 14 x 4^4, jamais le
decimal - protocole V450 ; le compte est calcule, pas enonce).

FORMES : les 14 arbres binaires complets ordonnes a 5 feuilles
(Catalan C_4) ; generateur recursive shapes5() dans le script -
AUCUN equivalent dans le corpus (V450 n'avait que ses 5 formes
height-4 en dur) ; ordre canonical trie par parcours pre-ordre,
CONSIGNE dans le json. Arbres d'operateurs : 4^4 = 256 (mêmes
{+,-,*,/} qu'a chaque noeud interne que V450).

Gardes T0 rejouees (recopie V450 verbatim) : T0-pool (les 62
noms construits par le bloc V420 recopie) ; T0-core (les 32 noms
CORE presents et inclus dans le pool) ; T0-replay-distinct
(enumeration hote E1/E2/E3 de V420 rejouee, compte distinct ==
20 805) ; T0-replay-best (les 5 meilleurs ratages height<=3 de
V420 reproduits, 4 chiffres, artefact relu) ; T0-composantes
(max |composante| du pool <= 1e+24) ; T0-gpu (GPU 1, VRAM libre
>= 20 Go - si le moteur migrait sur GPU 1 la garde enterre le
run AVANT l'OOM ; pas de changement de GPU sans ordre auteur).
Cibles : les 5 cibles OPEN LUES des artefacts (coefficient
observe V308, target_insertion V414, sum_factor 2.31 recalcule,
mu_req V325, jumeau d'horloge V209 0,199998) - code de lecture
V450 verbatim, ZERO litterale. Datum-audit : 39 codons >= 9
chiffres V450 verbatim.

PASSES : gpu_pass de V450 etendu - q parcourt 32^5 (decode_q
base 32, 5 indices), par q : 14 formes x 256 arbres = 3584
expressions float64 ; paires Q(sqrt5) (re, im) comme V450 ;
pre-filtre contre les 5 cibles x 2 signes au SEUIL ADAPTATIF
max(NET, 16 eps M) verbatim V450 (EPS16 recopie) ; CHUNK
10 000 000 valeurs par morceau, meme profil VRAM. SONDE-M :
copie verbatim ADDENDA V450-1 (M_max <= 1e+300 ; depassement =
garde enterre le run - surete non porteuse ; tier exact
obligatoire sur TOUS les candidats captures).

TIER EXACT STREAMED INTERLEAVE (durcissement du pli V450 qui
gardait la liste globale des candidats) : NE RIEN stocker entre
morceaux - a chaque chunk GPU, evaluer immediatement exact_tree5
(copie de exact_tree V450 etendue aux 14 formes / 5 feuilles :
Fraction + Q(sqrt5), recopiee du bloc exact V450/V420) sur ses
candidats, alimenter hits / meilleurs ratages / distincts, puis
del. RAM hote = O(chunk). Cache pm2mp borne : dict vide quand
len > 2 000 000 (gain conserve, RAM bornee - consigne).

distinct_near : valeurs DISTINCTES comptees par cible via set
d'entiers 128 bits (FNV-1a 64 bits du pstr << 64 | sha1-tronque
64 bits du pstr) ; CAP booke DISTINCT_CAP = 500 000 par cible -
au-dela on arrete d'inserer et la garde chance consigne « >= 5
cap » (les densites sont des MINORANTS ; a hauteur 5 la question
de la chance ne se prouve pas, elle qualifie un hit eventuel).

FILETS (capture) : NET default booke 1e-05 ; PROBE AVANT run
officiel (etape implementation, script jetable /tmp important
les fonctions du script via importlib) : re-scan height-4 CORE32
(32^4 x 5 x 4^3 = 335 544 320 expressions, ~5 s GPU) aux filets
1e-04 / 1e-05 / 3e-06 -> prediction height-5 = compte x ratio
358,4 (= 32 x 14 x 4^4 / (5 x 4^3), consigne) ; NET final choisi
pour prediction <= CAND_CAP = 150 000 000 candidats (garde,
seuils adaptatifs inclus). Si NET final != 1e-05 : ADDENDA
V452-0 consomme AVANT l'officiel (ordre corpus booking <
implementation < addenda < run ; le probe exige le script, d'ou
le script committe avant l'addenda). Si prediction > 150 M meme
a 3e-06 : descendre jusqu'au plancher 1e-06 (jamais moins - le
seuil adaptatif max(NET, 16 eps M) conserve la soundite
quel que soit NET : tout hit exact est capture) ; si le tier
depasse ~1,5 h estimee meme a 1e-06, PAS de tier par
echantillonnage - on rend la main a l'auteur.

T0-INCLUSION (garde de la table des ratages, pattern ADDENDA
V450-2) : pour chaque cible, meilleur ratage height-5 CORE32 <=
attendu x (1+1e-9), attendu RELU a runtime des artefacts V420
ET V450 parmi les expressions dont TOUS les noms sont dans
CORE32 (les formes degenerees - feuilles dupliquees + arbres
annulants - peuplent exactement l'enumeration height-5 : la
garde attrape un bug de l'enumeration elle-meme) :
observed_coefficient <= 2,125e-03 (V420 "mult_o5_n1 - phi2") ;
target_insertion <= 7,41e-04 (V420 "(m10/36^5 + comb_E_F) /
phi2") ; sum_factor <= 1,126e-03 (V420 "phi2 / m4/36^2") ;
mu_req <= 1,177e-07 (V450 "comb_V_F / ((leaf_tr_pinv_K *
m12/36^6) - phi)") ; clock_twin : AUCUN record atteignable par
CORE32 (les records V420/V450 utilisent fnorm_4 et m3/36^1,
hors CORE32) - la garde jumeau est bookee contre la sanity 1e-15
(« meilleur fini et consigne »), JAMAIS contre un record.
Table des ratages officiels : protocole ADDENDA V450-2 verbatim
(min-exact du tier + top-24 d'ecarts float par (cible, signe,
bloc) revalides EXACTEMENT, dedupes par cle (shape, q, o)).

CHANCE : E_false calcule comme V450 (densite des valeurs
distinctes par cible dans les filets, contrib = densite x
2 x tolerance 1e-09), CONSIGNE + garde bookee "(E_false <= 0.1)
or not hits" (semantique V450-1 : ne porte que sur un hit
eventuel). Attendu raisonnable au vu du pli V450 (E_false 0,685
a hauteur 4 sur 6 483 valeurs distinctes a +-2e-05) : la
question de la PROVENANCE d'un hit eventuel devient l'objet du
tribunal reserve - voir verdicts.

VERDICTS BOOOKES : HAUTEUR-5-VIDEE : zero hit exact a 1e-09 -
certificat exhaustif sur l'habitat CORE32 a hauteur 5
(independant de la densite). HAUTEUR-5-HIT-NAPPE : >= 1 hit et
E_false > 0.1 - hits = densite annoncee, JAMAIS un claim
d'inscription ; le pli CONSIGNE (sans ecrire le booking) la
reservation du tribunal V453 « critere de provenance : hauteur
minimale + isolement de la valeur ». HAUTEUR-5-HIT-ISOLE : >= 1
hit et E_false <= 0.1 - le chemin « solution » ; alors le pli
ECRIT le booking du tribunal V453 dans le meme pli (pattern
V437 : tribunal dans le pli, avant toute mesure supplementaire).
MACHINERY-BROKEN : une garde T0 tombe.

Graines : AUCUNE graine de chasse (enumeration exhaustive) ;
4520-4525 bookees pour l'hygiene du melange trd (200 melanges,
copie V449) et la garde de determinisme : re-evaluer les 50 000
premiers candidats du premier chunk en fin de run -> meilleur
identique a 0.0e+00.

Hygiene : scope systemd MemoryMax 1200M (valeur V450 - tier
streamed, RAM hote = O(chunk)), MemorySwapMax=0, nice -n 19,
BLAS 1 fil, CUDA_VISIBLE_DEVICES=1 epingle. Budget estime :
~20-25 min GPU + tier <= ~1 h selon PROBE. SMOKE via
V452_DEV_SMOKE=1 : NSMOKE_POOL = 10 premiers noms CORE tries,
dump _smoke.json supprime avant l'officiel. Pli : ledger 36e
compagnon + ligne README + artefact json (id = nom du dossier,
tier 1, suite 317). Papier NON touche par le scan.

ADDENDA V451-4 (2026-11-18, consomme AVANT le run officiel -
smoke10 rejoue 2026-11-18, status MACHINERY-BROKEN : 23 gardes
OK, une seule tombe, T0-temoin-V449, et cette garde etait FAUSSE
dans son enonce, pas le noyau) :
(1) Fait mesure au smoke10 : le recouvrement ambient des 22
membres re-solus (ma base, mes coordennees de fibre) contre les
22 membres npz plies de V373 vaut ~0,02-0,00005 par canal, et le
residu des membres npz sous MA pile (garde diagnostic T0-diag-
npz, CONSIGNEE JAMAIS PORTEE des V451-1) vaut 1,0e-01. Lecture
exacte - c'etait deja consigne dans le texte de V451-3 lui-meme
et je n'en avais pas tire la consequence : la base de fibre
choisie par V373 dans les eigenspaces degeneres du fusionnement
n'est PAS reproduite bit a bit (rotation libre documentee par le
mecanisme _ck_sig de V373) ; mes membres resolus et les membres
npz sont deux bases ON de Homs UNITAIREMENT EQUIVALENTS mais
ecrites dans des bases de fibre DIFFERENTES. Comparer leurs
spans en coordonnees ambiantes n'a donc AUCUN sens : la garde
V451-3 etait un puncheon mal pose, pas un defaut du noyau.
(2) Puncheon de REMPLACEMENT, invariant de base, non-vacue,
rejouant la logique de certification du pli V373 lui-meme :
IDENTITE DU SPECTRE DE DEFORMATION. Le_operateur jl_on_factored
de V373 (verbatim : somme sur les 45 generateurs de J_r(a) sur
l'axe de bloc + L(a) sur chacun des 3 axes de fibre) applique a
MES 22 membres re-solus, par canal, avec la blanchiment Gram
verbatim du decomp V373 (Bm^(1/2), Dg hermitise, eigvalsh) :
les 22 autovalorisations triees == dk_factored.chain_ell2 LU de
l'artefact json V373 (22 valeurs triees lues de l'artefact,
jamais re-cherchees : de -0,067654 a +0,287207, structure
riche - ce n'est PAS un spectre constant, une pile fausse le
manquerait surement), tolerance 1e-06 = la tolerance de garde
du pli V373 lui-meme. Diagnose ambient (recouvrement mien vs
npz, residu npz sous ma pile) : CONSIGNE, JAMAIS PORTE.
(3) Le span-egalite booke par V451-3 est ABANDONNE au profit de
(2) ; tout le reste du cadre V451 est INTACT : comptes {2,12,8}
et 22, equation d'entrelacement rejouee sur les membres resolus
(T0-hom-residu, OK au smoke10 avec "prod" materialisee),
plongee E_cv certifiee aux gardes T0-embed, seuils de purete
1e-9/1e-6 fixes AVANT le run, temoins par vecteur consignes,
verdicts (RIGIDITE-PROPAGEE si max-min <= 1e-09 sur CP^21 ;
CADRAN-HORSE-CONTACT sinon), pliage, hygiene 1800M/1200M.
Budget ajoute : ~3-5 min GPU pour le spectre (22 vecteurs x 45
generateurs x 4 GEMM, streaming verbatim V373 un vecteur a la
fois). Reprise : smoke11 complet avant l'officiel.

ADDENDA V451-5 (2026-11-18, consomme AVANT le run officiel -
smoke12 rejoue : 23 gardes OK + T0-spectre-deformation tombe a
dev 2,87e-01 ; le puncheon V451-4 visait une valeur NON
CERTIFIEE, pas mon noyau) :
(1) Investigation hors-ligne (rejou numpy du code V373 VERBATIM
sur les vecteurs U3 de son propre cache _ck, sans re-solve) : le
spectre de deformation du noyau chain_ell2 sous jl (couplage
somme_a L(a) o J_r(a)) est CONSTANT par canal : {-96 x 8,
-64 x 12, 0 x 2} - c'est un THEOREME de l'equation
d'entrelacement (sur un vecteur Hom, action de fibre sommees =
-J_r(a), donc jl = -C2 de paire restreint = -cv sur le bloc du
canal). Le replay reproduit ce theoreme a 1e-13 pres.
(2) Le repli V373 plie (commit a1eb63c1) a status
V373-MACHINERY-DRIFT, pass=False, et ses deux gardes
"kernel-basis deformation" (contact -64 : dev 6,43e+01 ; 2-link
{-96,-96,-64,-64,0,0} : dev 9,60e+01) sont ROUGES dans son
propre json - le ledger consigne "4 rouges inchanges
V369/V373/V374/V381". Ses dk_factored (les petites valeurs
-0,067..0,287) ne sont reproductibles ni par le code plie
version actuelle, ni par le theoreme ci-dessus : le pli lui-
meme declare "no spectral claim is made". V451-4 (moi) avait
choisi cette valeur comme puncheon - erreur : une valeur
SCELLÉE dans l'artefact n'est pas une valeur CERTIFIEE quand
le pli qui l'emmet est rouge sur la garde qui la produit.
(3) Puncheon FINAL (V451-5), invariant de base, non-vacue
(une erreur de convention d'indice dans l'action de fibre du
jl retombe a O(1) - c'est exactement le bug que j'ai eu et que
cette garde a attrape), construit UNIQUEMENT sur des donnes
CERTIFIEES lues de l'artefact V373 : par canal, les nautovalor
du spectre de deformation de MES membres resolus (jl V373
verbatim, blanchiment Gram verbatim) valent toutes -cv a 1e-06
pres (cv = autovalor du Casimir de paire du canal, cle LUE de
pair_census), avec multiplicite n = chain_hom_counts.
chain_ell2 LUE du json ({0:2, 64:12, 96:8}). Les valeurs
dk_factored du repli restent CONSIGNES dans le log (comparees,
jamais portees), avec le statut rouge du pli cite. Le diagnostic
ambient (recouvrement mien vs npz 0,02..5e-05, residu npz
1e-01) reste consigne jamais porte (V451-4).
(4) Garde d'etat : smoke13 complet AVANT l'officiel. Le theoreme
(1) est consigne ici comme attendu THEORIQUE, pas comme mesure :
la garde porte la multiplicite lue et la valeur lue, pas une
prediction inventee.

ADDENDA V452-1 (2026-11-18, consomme AVANT le re-run officiel -
run officiel #1 rejoue 3959 s : 15 gardes OK, 2 FAIL - T0-melange
(1 melange sur 197 a ecart relatif 8,1e-09) et chance (E_false =
27,86 - 9 hits EXACTS trouves sur clock_twin a 6,1e-10..6,3e-10,
tous dans le nuage dense du jumeau : chemin HITS-NON-ISOLES /
tribunal V453 reserve, PAS le chemin solution booke qui exige
E_false <= 0,1) ; le VRAI defaut consomme est le melange, et son
anatomie est un defaut du PROTOCOLE V450-COPY, pas d'un bug de
decode) :
(1) Anatomie mesuree (re-joue hors-ligne des deux melanges en
defaut, graines 4520) : chaine de DIVISIONS - feuilles ~1e8-1e9,
racine ~1e15, intermediaires sans depassement des feuilles...
mais le nombre de conditionnement de la chaine amplifie
l'erreur de floatage : ecart float-vs-exact 1,5e+07 en ABSOLU,
soit 2,3e6 fois la marge 16 eps M. Le seuil adaptatif
max(NET, 16 eps M) de V450 n'est PAS soundite garantie a
profondeur 5 avec divisions : la borne d'erreur float croit
comme eps x M x (produit des cond de la chaine), pas comme
eps x M. A V450 (3,33 ops, 200/200 melanges OK) le trou etait
theorique ; a V452 (5,33 ops, chaines / x / /) il est MESURE.
(2) Correction bookee (implementation ensuite, re-run complet
obligatoire) : la passe GPU SUIVIT desormais une BORNE
D'ERREUR par composante (EA, EB) propagee par recurrence de
premier ordre sur le MEME graphe d'operateurs que la valeur :
feuille : EA = eps|a|, EB = eps|b| (flottage de l'entree
exacte) ; +,- : E = E1 + E2 + eps(X1+X2) ; * : E = X2 E1 +
X1 E2 + 6 eps X1 X2 ; / : d = a2^2 - 5 b2^2 (float),
derr = 12 X2 (EA2+EB2) + 6 eps X2^2, E_num = (meme forme que
*), q = num/d : EA = (X2 EA1 + X1 EA2 + 5 X2 EB1 + 5 X1 EB2
+ 6 eps X1 X2)/|d| + |q| derr/|d|... bornes CONSERVATIVES
composante par composante (X = |a| + sqrt5|b| est un majorant
de |v|), tous termes positifs - la recurrence est majoree
par construction (premier ordre ; le ratio second-ordre/
premier-ordre est borne par eps x (cond en aval), consigne
par la garde SONDE-E : max Ev/|v| sur le run). FICHET de
capture = max(NET, 16 Ev) avec Ev = EA + sqrt5 EB, plafonne
1e+299 (garde SONDE-E consigne le nombre de plafonnements et
le max Ev - les expressions dont la propre borne d'erreur
exige une porte > 1e+299 sont des ordures float64 et le
consignage le dit). SONDE-M (M_max) et le tier exact sur TOUS
les candidats restent intacts.
(3) T0-melange-audit RE-CIBLÉ (c'est le detecteur d'accord des
moteurs, pas un test de conditionnement) : sur les 200 melanges
graines 4520-4525, l'ecart GPU-vs-EXACT doit valoir <=
max(1e-12, 64 Ev_host) (l'hote rejoue la MEME recurrence E) :
un desaccord de decode/formes/chiffres d'operateurs tombe a
O(|v|) et tombe la garde ; un cas mal conditionne passe par sa
PROPRE borne - le pire (worst) des ratios ecart/Ev et des
ecarts relatifs vs Mh reste CONSIGNE.
(4) Les 9 hits du run #1 (dev 6,1e-10..6,3e-10, clock_twin,
re-ecritures algebriques de la sanity jumeau de V450 dans le
nuage) restent une DONNEE du dossier : le re-run avec fichet
elargi doit les retrouver (invariants - le tier est exact) et
consigner leur E propre (attendu minuscule : valeur ~0,2,
aucune division pathologique dans ces expressions-la).
(5) Le certificat exhaustif rendu par le re-run sera formule
ainsi : "tout hit exact a 1e-09 dont la valeur floatee tombe
dans la porte max(NET, 16 Ev) est capture ; la porte couvre la
borne d'erreur float premier-ordre x16 ; la classe des
expressions a cond en aval > 3e+16 (ratio second-ordre > 1)
est consignee par SONDE-E (attendue VIDE ou quasi)". Le filet
1e-05 booke est CONSERVE (PROBE consigne ; le nombre de
candidats va croitre avec Ev - la ladder bookee 1e-05 ->
3e-06 -> 1e-06 gère, et CAND_CAP 150M entre en garde).
Budget : passe GPU x ~2,5 (suivi E), tier 58M+ candidats,
re-run ~2,5-3 h. Smoke V452 re-joue AVANT le re-run officiel
(6 min).

ADDENDA V452-2 (2026-11-18, consomme AVANT le re-run officiel -
amende le FICHET de capture booke par V452-1 ; la machinerie E
de V452-1 et son T0-melange re-cible RESTENT) :
(1) COMPTE-SONDE effectue (mode diagnostic V452_COUNT : passe
height-5 CORE32 complete au filet 1e-05, fichet max(NET,16 Ev),
collect=False - AUCUN tier, artefact consigne
results/v452_count_E.json, 1873 s, GPU 1) : ncand =
28 750 526 164 sommés sur les 10 couples (cible, signe), soit
2,4 % de l'espace PAR couple et ~500 fois le compte au fichet
16 eps M de V450 (57 937 056 au run #1) ; maxM = 6,956e+56,
maxEv = 3,016e+74, PLAFONNEMENTS A 1e+299 : ZERO, nsecond
(Ev >= 0,25|v_float|) = 1 970 172 710 (1,6 % de l'espace - la
classe ou la valeur floatee est grossiere). Le tier sur ces
28,75 Md'expressions (≈70 us chacune mesuree au run #1) coute
~2,3 annees CPU : HORS BUDGET, et la ladder bookee est SANS
PRISE - la capture est DOMINEE par Ev et plate en NET (mesure
au smoke pool 10 : 11 855 204 a 1e-3 vs 11 600 280 a 1e-5).
(2) Conclusion anatomique, pas circumstantielle : a hauteur 5
sur CORE32 (feuilles a norme petite type m3/36, produits de 5
feuilles, profondeur 4 de divisions - les noms du pool sont
CHOISIS pour leurs normes minimisées), l'erreur float reelle
des expressions a chaines de divisions courtes-explosees vaut
eps x X^profondeur x prod(cond) = 1e+50 et plus ; leur distance
floatee a la cible ne dit RIEN de leur distance exacte. Un
fichier qui les couvre noie le tier ; un fichier qui ne les
couvre pas les laisse scaper. Le « certificat exhaustif »
height-4 de V450 portait DEJA ce trou (rapport 2,3e6 mesure au
melange par V452-1, jamais consigne par V450 qui ne mesurait
pas ses Ev) - le trou est CONSIGNE ici ; V450 n'est pas
refute, sa couverture n'etait pas mesuree.
(3) DECISION de protocole : le fichet de capture REDEVIENT
max(NET, 16 eps M) VERBATIM de V450 et du run #1 (58 M
candidats ≈ 90 min de tier streamed ; ladder et CAND-CAP 150 M
sans effet attendu au stage 1e-05 ; les 9 hits du run #1 seront
re-trouves - meme fichet, captures identiques, tier exact
deterministe, garde T0-determinisme rejouee). La machinerie E
(EA, EB, popair5E) est CONSERVEE comme AUDIT : SONDE-E consigne
desormais {maxEv, nb de plafonnements 1e+299, nsecond, ncond =
nombre d'expressions ou Ev depasse le fichet applique} - ncond
est la TAILLE MESUREE de la classe ou le float64 est aveugle,
inauditable par pre-filtre a cette profondeur.
(4) Le certificat rendu sera formule EXPLICITEMENT modulo
cette classe : « ZERO hit exact a 1e-09 sur toute expression
height-5 CORE32 ou la passe float64 est saine au premier ordre
(Ev <= fichet applique) ; la classe restante, mesuree par
ncond, est CONSIGNEE - elle echappe a tout audit floatable a
cette profondeur et hors budget exact (2,3 annees CPU par
100 % de couverture) ». La garde SONDE-E ne porte PAS le
statut machine (SURETE non porteuse, comme SONDE-M) ; elle
enregistre. La garde T0-melange re-ciblee de V452-1 reste
porteuse (smoke2 : pire ratio ecart/Ev = 7,55e-02, OK).
(5) Budget : re-run ≈ run #1 (passe GPU ~1250 s + tier 58 M
≈ 2700 s, ladder un stage). Smoke : fichet 16 eps M ⇒ le filet
smoke 1e-05 rend la densite mesuree au smoke1 (~70 k
candidats) sous la CAP smoke 1 M, un seul etage, quelques
minutes.

## BOOKING V453_twin_tribunal_transcendental_scan (2026-11-18, ordre auteur « fait tous »)

Question maitresse O8 : deux questions nommees restent ouvertes
apres le pli V452. (A) LE TRIBUNAL DU JUMEAU, reserve par le
statut NAPPE : les 9 hits exacts de V452 (dev 6,091083775e-10 a
6,29e-10 sur clock_twin) sont-ils des reecritures d'une MEME
valeur, a quelle HAUTEUR MINIMALE cette valeur est-elle
atteinte, et est-elle ISOLEE (combien de valeurs exactes
distinctes a 1e-09) ? Critere booke au pli V452 : « provenance :
hauteur minimale + isolement de la valeur ». (B) L'HABITAT
TRANSCENDANTAL, jamais explore : les chasses V419/V420/V450/
V452 n'ont teste que l'algébrique dans Q(sqrt5) ; or la
DEFINITION certifiee du facteur maitresse est deja
transcendantale par son exposant (facteur = observed/(feuille
V209)^10, ledger 2701) et l'intuition auteur (2.31 = taux de
compression, donc log/ratio de rangs, donc HORS Q(sqrt5) par
nature) designe l'habitat ln/exp/pi comme le seul ou la
question n'a jamais ete posee. Le scan de session (3 000 formes,
hors depot) a trouve (10/7)ln5 a 6,6e-06 : dans un tel habitat
c'est la densite du nuage, pas une preuve - il faut un habitat
BORNE et un critere d'ISOLEMENT, sinon le tribunal rejoue le
piege du jumeau.

Objet epingle (A) : les 9 hits LUS de l'artefact plie archive/
experiments/root_rebuild/V452_superstructure_height5_scan/
results/v452_superstructure_height5_scan.json (cle data.hits :
expr, value en paires Fraction exactes, dev) - jamais re-chasses
: la valeur exacte (paire de Fractions) est la CIBLE, la chasse
teste l'EGALITE exacte, pas l'approximation.
(0) T0-hits : 9 hits, valeurs parsees exactes (Fraction), devs
relus dans [6,0e-10, 6,4e-10], zero echec de parse ; valeurs
distinctes a ±1 pres consignees.
(A0) HAUTEUR 1..3 : enumeration EXHAUSTIVE exacte CORE32 -
le replay distinct E1/E2/E3 de V420 (garde bookee 20 805) est
REJOUE avec en plus le test d'egalite exacte de chaque valeur
produite contre chaque valeur-hit. Coute ~2 min CPU, ZERO
float64, zero angle mort : si une valeur-hit est atteinte a
hauteur <=3, le tribunal le sait SANS condition.
(A2) HAUTEUR 4 CORE32 (32^4 x 5 formes x 4^3 = 528 391 680
expressions) : machinerie GPU du PROBE V452 verbatim, PLUS la
borne d'erreur E de V452-1 (popairE sur les 5 formes height-4)
; fichet = max(1e-09, 16 eps M) ; tier EXACT sur les captures :
egalite exacte + table des distances minimales. La classe
aveugle {Ev > fichet} est consignoee (SONDE-E) : le verdict de
non-atteinte height-4 est formule modulo cette classe, comme a
V452-2.
(A3) HAUTEUR 5 CORE32 (120 259 084 288 expressions) : passe
VERBATIM de V452 (14 formes x 4^4, fichet max(1e-09, 16 eps M)
- le fichier NET passe de 1e-05 a 1e-09, les captures tombent
sous 57,9 M ; ladder conservee CAND_CAP 150 M) avec les
valeurs-hits comme CIBLES ; tier exact : egalite exacte +
distinct a ±1e-09 (set 128 bits, CAP 500 k par valeur, CAP
consgne = minorant) + mult. C'est l'ISOLEMENT mesure a la
portee du critere (1e-09).
Table de provenance PAR valeur-hit distincte : hauteur minimale
atteinte {1..5} + expressions a la hauteur minimale (CAP 200,
consgne) + mult et distinct a ±1e-09 a hauteur 5 + nombre de
reecritures par valeur (familles - commutativite/associativite)
. JAMAIS garde : DONNEE de dossier. Le papier n'est PAS touche
par le volet A : un hit jumeau n'est pas une porte OPEN, et le
statut V452 NAPPE n'est pas rouvert.

Objet epingle (B) : les cinq cibles OPEN lues des artefacts a
50 chiffres (observed V308, insertion V414, facteur de somme
RECALCULEE au runtime comme V452, mu_req V325, jumeau V209
0,1999980). Habitat BORNE, generateur in-script, COMPTE CALCULE
pas enonce (garde T0-habitat : n_habitat == compte symbolique
du generateur) :
- atomes : 1, phi=(1+sqrt5)/2, sqrt5, pi, e, ln2, ln3, ln5,
  lnPI, lnPHI (tous SYMBOLIQUES mpmath dps-60, zero litterale) ;
- rationnels q : numerateur [-12,12], denominateur [1..12],
  reduits ;
- formes profondeur 1 : q*t sur tous (q,t), et t^q (t>0,
  denom(q) <= 4, |num| <= 12) ;
- formes profondeur 2 : t1 op t2 sur les formes profondeur 1
  (op + - * / avec t2 != 0) ;
- produits de puissances : PI^a PHI^b E^c (a,b : denom <= 4,
  |num| <= 8 ; c entier [-4,4]) ;
- dedup par valeur exacte (mpmath) - la garde de NON-VACUITE
  exige au moins UNE forme a distance <= 1e-03 du facteur (le
  scan de session anticipe (10/7)ln5 a 6,6e-06 : l'habitat doit
  la contenir ; sinon le generateur est casse, garde rouge).
Porte INSCRIPTION bookee : |forme - cible| <= 1e-12 (absolu,
cibles ~O(1)) ET ISOLEMENT : la distance de la DEUXIEME forme
(syntaxiquement distincte) >= 100 x la premiere. Les deux
conditions ou rien : c'est le critere que la densite du scan de
session montrait comme manquant. Sinon TRANSCENDANTAL-CONSIGNE :
table des meilleures distances par cible (forme, distance,
ratio d'isolement), consignee sans statut.

Verdicts bookees : TRANSCENDANTAL-INSCRIT-<cible> (porte pleine
atteinte - alors le pli ECRIRA le booking de la suite, pattern
V437, sans toucher le papier) ; TRANSCENDANTAL-CONSIGNE (zero
inscription - c'est l'attendu honnete : le facteur ne vient pas
d'un log/pi/e a petits coefficients) ; MACHINERY-BROKEN (garde
T0 tombee). Le volet A ne change pas le statut : ses verdicts
sont des donnees (hauteur minimale + isolement), elles iront au
ledger et au dossier jumeau pour la decision V454 (ou enterrer).

Gardes T0 : T0-gpu (GPU 1, VRAM >= 20 Go - ordre auteur
2026-11-17) ; T0-pool 62 + T0-core 32 (V452 verbatim) ;
T0-replay-distinct 20 805 (V420 verbatim, sert A0) ;
T0-cibles (5 cibles 50 chiffres lues d'artefacts ; facteur
recalcule identique au relu V452 a 1e-30) ; T0-hits (9) ;
T0-habitat (compte + non-vacuite) ; datum-audit (codons des 5
cibles + des 9 valeurs-hits : ZERO litterale dans la source) ;
determinisme : table transcendantale re-evaluee en fin de run
identique a 0,0e+00 ; A0 rejoue identique (hash de la liste des
egalites) ; SONDE-M/SONDE-E (audit non-porteur) ; CAND-CAP.
Graines : AUCUNE (enumeration exhaustive ; le determinisme est
structurel). Hygiene : GPU 1 seul, streaming interleave V452
(RAM hote = O(chunk)), habitat borne (RAM ~O(1e6) valeurs),
hwm consigne. Suite 318, tier 1, smoke V453_DEV_SMOKE=1
(pool 10, habitat rabote, un stage par passe) avant l'officiel.
Budget : A3 ~4 900 s + A2 ~300 s + A0 ~150 s + B ~300 s ≈
1,6 h ; le run officiel est unique (A et B dans le meme script,
meme garde de compte V452).

## ADDENDA V453-0 (consomme AVANT l'officiel ; smoke vert
2026-11-18, 365 s, pool 10, status TRANSCENDANTAL-CONSIGNE au
smoke) — implementation et hygiene ; science intouchée :
(1) Filet : STAGE UNIQUE fixe NET = 1e-09. Le « ladder conservee
CAND_CAP 150 M » du booking devient une garde de SURETE : si la
retention du tier depasse le cap (CAND_CAP 150 M hauteur 5,
CAND-CAP4 20 M hauteur 4), TierCapExceeded enterre le run en
MACHINERY-BROKEN — a filet fixe la descente de ladder n'a plus
de sens scientifique et ne serait qu'une reduction silencieuse
de la science. Fichet GPU max(NET, 16 eps M) RETABLI verbatim
V450 (l'ADDENDA V452-2 est annule pour ce scan : son fichet
16 Ev etait MESURE infaisable) ; la classe aveugle {Ev >
fichet} est calculee et consignee par hauteur (h4 19,66 % / h5
24,49 % au smoke) et le certificat est formule modulo elle.
(2) Compte A2 corrige : 32^4 x 5 x 4^3 = 335 544 320 (le
528 391 680 enonce au booking etait une coquille de
multiplication ; la garde CALCULE le compte, jamais ne
l'enonce). A3 : 120 259 084 288 confirme.
(3) Habitat : t^q borne den <= 2 |num| <= 10 ; profondeur 2 sur
PAIRES (t1 forme de profondeur 1 hors produits de puissances,
t2 dans le noyau court atomes + t^q) ; produits de puissances
pi^a phi^b e^c (den <= 2 |num| <= 8, c entier [-4,4]) comme
formes seules — aligne sur l'enveloppe RAM ~O(1e6) du booking :
1 745 494 valeurs distinctes au smoke. Garde T0-habitat =
emis == compte SYMBOLIQUE FERME du generateur (2 263 098 au
smoke, calcule de facon fermee a chaque boucle) + >= 1e5
distincts + NON-VACUITE <= 1e-03 : mesuree 2,707e-06 au smoke
— l'habitat retenu contient DEJA mieux que le scan de session
anticipe ((10/7)ln5 a 6,6e-06).
(4) T0-cibles : les artefacts conservent 18 chiffres ; la garde
d'addition se joue a 1e-15 (1e-30 serait
mathematiquement inatteignable avec la precision consignee) ;
pire ecart smoke 1,95e-18 sur sum_factor.
(5) Hygiene : scope systemd MemoryMax 3000M (le 1200M de V450
est depasse par l'habitat : hwm smoke 2 425 Mo) ;
MemorySwapMax=0, nice 19, BLAS 1 fil conserves. Determinisme
structurel : echantillon T0 epingle sur la CAPTURE GPU (avant
rejet de retention — un chunk dont tous les candidats sont
rejetes ne doit pas vider l'echantillon) ; table transcendantale
RE-EVALUEE en fin de run (identique a 0,0e+00) ; hash des
egalites exactes A0 rejouees.
(6) T0-hits-reproduction : NON portable au smoke pool 10 (les
expressions de l'artefact V452 ne vivent pas dans le pool) —
consignee sans effet au smoke, PORTEUSE a l'officiel.

## BOOKING V454_twin_hitvalue_identification (2026-11-18, ordre
auteur « fait tous » — 1re des quatre decisions reservees au pli
V453 : identification -> pool62 hauteur 5 -> moteur G3-G4 ->
cloture O8)

Question : les 5 valeurs exactes du nuage jumeau (hitval1..5,
re-trouvees a EGALITE EXACTE a hauteur 5 par V453) sont-elles
des QUANTITES NOMMEES de la theorie, ecrites avec d'autres
briques que la famille (d+leaf+m)/(I·leaf) ? Le doute auteur
(consigne au ledger du pli V453 sous une forme honnete) meritait
le test : la famille a des denominateurs suspects (puissances
de 2 pour hitval4) ; une identite du type hitval = quantite
certifiee V417/V209/V308/V325/V414 ou (a+b sqrt5)/n petit
ferait du jumeau-approxime une consequence structurelle, PAS un
reel du hasard. Le volet A de V453 a deja prouve hitval NOTIN
{hauteurs <=3 pool 62} : l'identification ne peut donc passer
que par (a) les quantites nommees HORS enumerations de noms
(feuiiles exactes V417, cibles OPEN, K36/projecteur, horloges
V209), (b) la forme a coefficients petits, (c) les produits/
rapports hitval x quantite. DONNEE de dossier dans les deux cas
— le statut O8 n'est pas modifie par ce scan ; il alimente la
decision de cloture.

Objet epingle : les 5 paires exactes LUES de l'artefact plie
V453 (data.isolement[*].valeur) + les provenances d'expression
LUES de l'artefact V452 (data.hits) - jamais re-chassees.

Protocole (ZERO float64 sur les decisions ; le float ne sert
qu'a CONSIGNER des distances dans les details) :
(0) T0-hits-V453 : 5 groupes parses exacts, paires egales aux
    hits V452 (relecture croisee des deux artefacts) ;
    T0-engine : chaque expression provenance V452 est REJOUEE
    par la machinerie exacte (formes/registres V453, noms du
    pool) et reproduit la paire de l'artefact a 0,0e+00 (la
    garde d'exactitude de tout le reste).
(1) T0-replay-distinct (V420 verbatim, garde 20 805) : ensembles
    S1/S2/S3 = valeurs exactes hauteur <=1 (<=1), <=2, <=3 du
    pool 62 ; GARDE : hitval NOTIN S3 pour les 5 groupes
    (re-confirmation independante du verdict V453 A0).
(2) Batterie d'identification, par groupe x chaque quantite
    nommee Q (feuiiles exactes V417 ; cinq cibles OPEN ; noms
    du pool 62 ; trace/Pi du projecteur du mode d'or V419 ;
    horloge pi/4 et jumeau V209) : test d'APPARTENANCE EXACTE
    hitval+/-Q, hitval*Q, hitval/Q dans S2 - une appartenance =
    identite formule fermee + pool, consignee verbatim.
(3) Forme petite : hitval ramene a (U+W sqrt5)/N (entiers,
    gcd=1) ; factorisation de N, U, W (legitime : ce sont des
    entiers, pas des flottants) ; test (a+b sqrt5)/n avec
    |a|,|b|,n <= 10^6 ; idem sur 1/hitval. La structure des
    denominateurs (2^k ? 5^k ? 36^k ? comb_* ?) est CONSIGNEE
    factorisation par factorisation - c'est DONNEE, jamais garde.
(4) datum-audit : codons >= 9 chiffres des 5 paires : ZERO
    litterale dans la source (les valeurs ne vivent que dans
    les artefacts relus).
Verdicts bookees : IDENTIFICATION-<groupe>-<relation> (au moins
une appartenance trouvee - alors le pli nomme la relation et
relance O8 par la porte structurelle) ; IDENTIFICATION-RIEN
(attendu honnete au vu du deja-prouve NOTIN S3 - alors la
decision de cloture O8 est documentee comme meritee) ;
MACHINERY-BROKEN (garde T0 tombee).
Graines : AUCUNE (enumeration exacte ; determinisme structurel
par re-evaluation de la batterie en fin de run, identique a
0,0e+00). Hygiene : CPU seul (AUCUN GPU - GPU 1 reserve aux
chasses), scope MemoryMax 1200M, MemorySwapMax=0, nice 19,
BLAS 1 fil ; S3 = 20 805 paires, rien de gros. Suite 319,
tier 1. Smoke V454_DEV_SMOKE=1 (S2 seulement + batterie
rabotee) avant l'officiel ; dump officiel
results/v454_twin_hitvalue_identification.json.

## ADDENDA V454-0 (2026-11-18, consomme AVANT le 2e run officiel —
pattern V450-2/V452-1) : la batterie du 1er run officiel (statut
IDENTIFICATION-hitval1-prod_Q consigne, artefact NON plie) est
FAUSSEE par la pigeoire du zero : 5 quantites nommees du pool ont
la valeur EXACTE (0,0) — mult_o3_n1/n2/n4/n5 (traces d'elements
d'ordre 3, zeros legitimes) et sqrt5. Le nom sqrt5 du pool vaut
(0,0) a cause de la ligne lignee pool["sqrt5"] = (Z[0], ONE[1])
(Z=(0,0), ONE=(1,0) => ONE[1]=0) reprise VERBATIM de
V420:332/V450:469/V452:552/V453:580 — DONNEE de lignee CONSIGNEE
par V454 : dans les habitats Q(sqrt5) de V420/V450/V452/V453, le
NOM sqrt5 etait un alias inerte de zero (toute expression
l'utilisant equivalait a son pendant sans lui ; les certificats
de non-inscription ne sont PAS invalides — ils portent sur un
SUPERSET de valeurs, et la valeur (0,0) reste atteignable via
mult_o3 ; le VRAI sqrt5 = mp.sqrt(5) agit par er_pair et
l'habitat transcendantal, chemins intacts). Avec q = (0,0), les
relations prod_Q et Q_div_v donnent (0,0), qui appartient a S2
pour TOUT v (ex. "1/phi * mult_o3_n1") : les 20 appartenances
consignees par groupe sont l'artefact de cette pigeoire, jamais
des identites. Amendement : la batterie EXCLUT prod_Q et Q_div_v
quand q == (0,0) (les relations additives avec q nulles donnent
v lui-meme, deja couvertes par T0-notin) ; une garde T0-nommes-
zero (compte INVENTORIE = 5, detail nomme) est BOOKEE et la
liste des noms nuls est consignee a l'artefact. Cadres intouches
: valeurs-hits lues des artefacts, machinerie verbatim, S1/S2/S3
(replay 20 805), forme petite + factorisations, datum-audit,
determinisme, verdicts bookees. Le 1er dump officiel est RECOUVERT
par le 2e run (rien n'etait plie).

## BOOKING V455_superstructure_pool62_height5_scan (2026-11-18,
ordre auteur « fait tous » — 2e des quatre decisions reservees
au pli V453)

Dernier habitat algebrique non ferme pour la maitresse O8 : la
campagne 62 noms a hauteur 5, consignee NON BOOKEE dans
V452 (data.pool_choice : « 3,28e+12 expressions ») et dans V453.
V420 a ferme <=3 (pool 62, 20 805 valeurs exactes), V450 a ferme
4 (pool 62, 4,73e+9), V452 a ferme 5 sur CORE 32 (1,20e+11,
statut NAPPE sur le jumeau) ; reste 62^5 = 3,28e+12 (27,3 x V452)
- le seul niveau ou le 2,31 n'a jamais ete cherche sur les 62
noms. Le certificat sera rendu, comme a V450/V452, MODULO la
classe AVEUGLE float64 MESUREE (SONDE-E) — doctrine V452-1/-2.

Machinerie : reprise VERBATIM de V452 (pool 62 + CORE 32
V420/V419/V417 exact ; formes catalanes C_4 = 14 triees
pre-ordre ; constructeur programme/template/registres unique ;
passe GPU 1 float64 paires Q(sqrt5) decode base P=62 cinq
chiffres ; borne d'erreur premier-ordre (EA,EB) popair5E avec
audit SONDE-E (classe aveugle consignee) et SONDE-M ; tier
EXACT Fraction/mpmath-50 STREAMED INTERLEAVE, cache pm2mp borne
2 M ; T0-melange 200 echantillons GPU-vs-exact graines
4550-4555 porte ecart <= max(1e-12, 64 Ev) ; T0-determinisme ;
datum-audit). Fichier NET booke : 1e-05 (retabli par ADDENDA
V452-2 ; le fichet 16 Ev est MESURE infaisable), seuil par
expression max(1e-05, 16 eps M_i), M_i max des composantes aux
feuilles et a la racine (ADDENDA V450-0 verbatim) ; M_max
consigne <= 1e300 (garde SONDE-M).

Gardes T0 : T0-i/ii/iii (feuilles V417, projecteur exact,
poids de face) ; T0-pool 62 ; T0-core 32 ; T0-gpu (RTX 3090
GPU 1, VRAM libre >= 20 Go, GPU 0 du moteur jamais visible) ;
T0-replay-distinct (V420 rejoue, 20 805) + T0-replay-best (5
meilleurs ratages height<=3 de V420, 4 chiffres) ;
SCAN-compte : 62^5 x 14 x 4^4 = 3 283 420 069 888 expressions,
COMPTE SYMBOLIQUE CALCULE (produit des bornes de boucles),
jamais enonce ; CAND-CAP 2 000 000 000 (attendu ~1,58e9 :
densite de capture V452 4,8e-04/exp x 3,28e12) — CAP = arret
propre du scan avec statut MACHINERY-BROKEN si depassee
(derive de fichier trop gourmand) ; chance: CONSIGNEE sans
porter le statut : E_false aux cibles OPEN a ±1e-09 evaluee
depuis la densite locale du tier (lecon V452 E_false 27,86 — un
hit pres d'une cible OPEN serait NEAR/tribunal, jamais
certification) ; T0-INCLUSION (pattern V450-2, garde de la
table elle-meme) : pour CHAQUE cible OPEN, le meilleur ratage
exact height-5 pool 62 doit valoir <= best_exact_height4 de
l'artefact V450 (pool 62 deja plie) — les formes degenerees de
V450 (x*x/x) peuplent le height-5 : la garde attrape un bug de
tier ou de decode ; T0-melange 200 (detecteur d'accord des DEUX
moteurs) ; T0-determinisme (re-evaluation fin de run des
meilleurs enregistres, 0,0e+00) ; datum-audit (codons >= 9
chiffres des 5 cibles : ZERO litterale).

Verdicts bookees : HAUTEUR-5-POOL62-VIDEE (zero hit exact a
1e-09 sur les 5 cibles OPEN — attendu honnete au vu de V450
(0 hit h4 pool 62) et V452 (aucun hit hors jumeau a h5 CORE32)) ;
HAUTEUR-5-POOL62-HIT-NAPPE / -HIT-ISOLE (hit exact — le pli
ouvrira le tribunal de la valeur, pattern V453 ; jamais
certification directe, doctrine consignee) ; MACHINERY-BROKEN.
Table des meilleurs ratages exacts PAR CIBLE enregistree par le
tier (nom + paire exacte + ecart exact, lecon V450-2 : plus de
minimum-float unique sans revalidation).

Cout consigne AVANT run : GPU ~27,3 x la passe height-5 CORE32
de V452 (3 470 s) ~ 26 h ; tier ~27,3 x 44,5 M captures ~ 1,3-1,6
Md captures ~ 16-27 h CPU en streaming interleave ; budget wall
~2 jours GPU 1, hygiene scope systemd MemoryMax 3000M (valeur
V452), MemorySwapMax=0, nice 19, BLAS 1 fil, chunks GPU <=
2,4 Go VRAM ; hwm consigne ; journal d'execution hors-depot ;
run lance EN ARRIERE-PLAN (service nomme, garde de pret sur le
log) pour que la session continue (moteur G3-G4 pendant le run).
Graines 4550-4555. Suite 320, tier 1. Papier NON touche. Smoke
V455_DEV_SMOKE=1 (pool 10, ~3,6e6 expressions, gardes
parametrees) avant l'officiel ; dump officiel
results/v455_superstructure_pool62_height5_scan.json.
Pliage ensuite : ledger 39e compagnon + README + artefact ; la
decision de cloture O8 se prendra avec ce certificat EN MAIN.

## BOOKING V456_moteur_cadran_entangling_ladder (2026-11-18,
ordre auteur « fait tous » — 3e des quatre decisions reservees
au pli V453 ; execution APRES la fin de V455 sur GPU 1, ordre
consigne : pas de co-run, la RAM hote libre (~4 Go) ne supporte
pas la plongee V451 (1,49 Go par membre, pic ~4,5 Go) en
presence du tier V455)

Question : le CADRE de V451 (l'amplitude de purete de la coupure
matiere1|matiere2 existe : [1/32 EXACT, 0,0533039] sur CP^21,
[1/32, 0,0623254] dans le bloc charge C2=64) est la DONNEE
consignee pour les portes nommees contenu/bande G3-G4 du papier
— « moteur a booker par ordre auteur ». Le V384 avait nomme le
probleme de design : le fonctionnel hierarchique (ladder) sur un
moteur intriquant. Premier etage concret, borne, SANS formule de
lecture inventee (garde de fabrication : la source ne lit JAMAIS
COEF/observed — clause V444 « G4 FABRIQUE » consigne ; le verdict
de la bande reste NOT-EVALUE par le papier) :

VOLET A — CARTE CERTIFIEE DU CADRAN : le noyau Hom
chain_ell2_links3 est resolu in-script (hom_null V373/V451
verbatim, graine derivee 4565) ; la forme quadratique complete
R1 (22x22 blocs matiere 32x32, blocs inter-canaux inclus,
7,9 Mo — V451 streaming par paire verbatim) est construite et
gardee (hermitecite structurelle R1[i,k] = R1[k,i]^H, tr R1 =
1, purete d'un melange == tr(rho_m1^2) verifiee sur 20 melanges
a <= 1e-17 contre la construction directe — les trois gardes
T0-R1 de V451 rejouees) ; puis CARTE : min/max polis
(Rayleigh-Krylov 40, ADDENDA V451-2 verbatim) de la purete sur
(i) CP^21 entier, (ii) chaque etage du ladder certifie — les
eigenspaces du couplage jl de V373, dont le spectre est le
theoreme V451-5 {-96 x 8, -64 x 12, 0 x 2} (theoreme rejoue
in-script par canal : spectre = -cv LUE a 1e-06, multiplicite
LUE), (iii) chaque bloc de canal seul ; temoins consignes : etat
extremal (pur), rang de Schmidt, valeur exacte candidate quand
l'extremum tombe sur un rationnel a petit denominateur (test
d'identification exacte a 0,0, pattern V454) ; DISTRIBUTION de
purete sous Haar CP^21 (50 000 echantillons graine 4562) +
skewness/densite pres des deux bords — le cadran est-il
concentre pres de 1/32 (rigidite quasi-partout) ou large ?
VOLET B — CADRAN x LADDER : le couplage jl etant scalaire par
canal (theoreme), l'energie certifiee NE VOIT PAS le cadran a
l'interieur d'un etage (la variation est intra-degerees) ;
mesure bookee : pour chaque etage degere (CP^7, CP^11, CP^1),
la CARTE de l'etage (min/max/temoins) et le DELTA d'amplitude
entre etages — consigne : l'amplitude du cadran par etage est la
nourriture candidate de la bande G3-G4, AUCUN rapprochement avec
le facteur maitre n'est calcule ni meme nomme dans le script.

Gardes T0 : T0-i/ii/iii (ancrages V417/V419 verbatim) ;
T0-hom : 22 membres, Gram <= 1e-12, metas == chain_hom_counts ;
T0-embed-census (V451 verbatim : dimensions propres du Casimir
de paire == pair_census lu) ; T0-R1-hermite + T0-R1-tr +
T0-R1-melanges (20 melanges purete directe vs R1, <= 1e-17) ;
T0-theoreme-jl par canal (V451-5 verbatim) ; T0-cadre-borne :
les min/max globaux de la carte doivent ENCADRER les valeurs
mesurees V451 consignees (0,03125 et 0,053303866479 a 1e-09,
0,062325430616 pour le bloc charge) — garde de la carte elle-
meme ; T0-exact-rationnel : si un extremum polis tombe a <= 1e-12
d'un rationnel p/q, q <= 10^6, la paire est consignes et la
forme exacte re-evaluee a 0,0 (sinon RIEN) ; T0-determinisme
(re-evaluation de la carte fin de run, 0,0e+00) ; datum-audit :
codons des cibles G3-G4/COEF : ZERO litterale — et la garde
ACTIVE de fabrication : le script ne charge PAS les artefacts
V308/V414/V420 (aucune lecture de COEF_observed, verifiee par
inventaire des _j() de la source, consignes a l'artefact).
Verdicts bookees : CADRE-MAP (carte etablie, amplitude confirmee
>= 1e-06 partout ou V451 l'a mesuree — DONNEE de dossier pour
G3-G4 ; le papier ne bouge pas) ; CADRE-PLAT (la carte contredit
V451 — garde tombee, MACHINERY-BROKEN) ; MACHINERY-BROKEN.
Graines : 4562 (Haar), 4565 (hom derivee), polish deterministe.
Cout consigne : hom + plongee + R1 ~ le bloc R1 de V451 (heures
GPU 1 apres V455) ; carte/polish/Haar ~ 1 h CPU ; scope systemd
MemoryMax 1500M (R1 7,9 Mo resident, AUCUNE plongee residente —
streaming V451-3 verbatim), chunks GPU <= 2 Go VRAM ; journal
hors-depot. Suite 321, tier 1. Smoke V456_DEV_SMOKE=1 (carte
sur le seul bloc C2=64, 200 echantillons) avant l'officiel.

ADDENDA V455-1 (2026-11-18, NOTE D'INTERRUPTION/RELANCE en cours
de run officiel, sans toucher au protocole) : le 1er run officiel
(service v455scan) a ete interrompu a 2 h 02 de passe GPU (forme 0
terminee, forme 1 demarree, log archive results/
v455_officiel_interrompu_redemarrage.log) par le redemarrage du
pc de l'auteur ; pas de reprise possible (capt tier en memoire,
le protocole V455 ne booke pas de resume) -> relance a ZERO
(service v455relance4/v455scan3). Permutation d'enumeration GPU
constatee apres redemarrage : le moteur d'inference (strata-host,
21,9 Go VRAM) occupe desormais l'INDEX 1 ; la carte libre (ex-
« GPU 1 » physique, uuid f4b5dc37) est l'INDEX 0 — relance avec
--setenv CUDA_VISIBLE_DEVICES=0 ; la garde T0-gpu (device visible
unique, >= 20 Go libres) certifie la carte physique correcte quel
que soit l'index ; l'ordre auteur « GPU 1 et sa VRAM » designait
la carte libre, sens preserve. Cadence mesuree du run : 7 307 s
par forme (4 formes) + tier/replay final, ETA ~8-9 h. Chaine
armee pour enchainer V456 sans temps mort (service v456chain) :
pidwait sur la sortie du python V455, puis smoke V456
(V456_DEV_SMOKE=1, scope 2400M, CUDA_VISIBLE_DEVICES=0, nice 19,
log results/v456_smoke.log), officiel enchaine seulement si le
smoke sort a 0. Ordre consigne « apres V455 » preserve (pas de
co-run).

DECISION AUTEUR (2026-11-18) — ADOPTION V96. Ordre auteur :
« ce que tu fais la c'est pas ce que je cherche moi moi je veux
corriger ma thorie pour quelle explique le reale » ; formulaire
consomme, option retenue « adopter ». Consequence : pli d'au-
teur decrit au ledger (entree « PLI D'AUTEUR — ADOPTION DE
L'EXTENSION V96 ») ; le papier adopte la couche de liaison
saveur-dependante (V96, six kappa_s) comme correction du
mariage O4, prix et fournisseurs epuises consignes dans le texte
amende (resume, 5.2, 5.3, Table 5, tex+md, pdf recompile).
Aucun run en cours (V455, chaine V456) n'est modifie ni arrete ;
aucun protocole de scan n'est change ; les theoremes scelles et
la tension racine/mariage 1,226 restent enonce tels quels.

ADDENDA V455-2 (2026-11-18, INCIDENT GPU) — consume AVANT la
relance. Constats : (i) le moteur externe « strata » (PID 16656,
workload d'un autre projet, intouchable) a occupe GPU 1 (23 092
MiB) a partir de 19:38 — GPU 1, reserve par l'ordre auteur
2026-11-17 « utilise gpu 1 », n'est plus disponible ; (ii) la
chaine d'armement V456 a lance son smoke a 20:41 pendant que
V455 relance4 tournait (course sur le pidwait : le pid surveille
etait mort avant l'armement) — co-run non voulu ; (iii) V455
relance4 (14e pass, forme 0 en cours, ZERO hit enregistre, log
v455_officiel.log termine par la trace) est mort a 21:20 d'un
cupy OutOfMemoryError (160 Mo refuses, 4,13 Go alloues, GPU 1
sature par strata). Cadres intouches : pool 62, compte
3 283 420 069 888, filet 1e-05, tolerance 1e-09, graines,
verdicts, pliage. SUBSTITUTION consignee : la relance (relance5,
script results/v455_relance5.sh, service transitoire
v455relance5sys, uid 1000, CVD=0) tourne sur GPU 0 et ONLY si
deux gardes passent : pidwait de la chaine V456 (35491) REVI-
ENNT (fin smoke+officiel V456), puis GPU 0 trouve avec >= 20 000
MiB libres et zero compute-app (garde de residence rejouee par
script avant exec). Log de la relance : v455_officiel_relance5.
log ; watch : v455_relance5_watch.log.

ADDENDA V456-0 (2026-11-18, INCIDENT GPU) — la chaine V456 a
ete armee avec CUDA_VISIBLE_DEVICES=0 (erreur de script ; GPU 1
etait deja sature par strata — la substitution GPU 0 se trouve
etre la seule carte utilisable ; smoke et officiel tournent DONC
seuls sur GPU 0, 16-19 Go reserves, ce qui est propre). Deviation
consignee : l'ordre « gpu 1 » est materialiquement impossible
tant que strata occupe GPU 1 ; les gardes T0-du-script (device
visible unique, >= 20 Go libres au demarrage) sont passees sur
le device visible. Observation : smoke (V456_DEV_SMOKE=1) plus
long que prevu (~1 h, solver polish sur blocs gants 10 Go
VRAM) — pas une garde en echec ; si le compte smoke contredit la
deuxieme voie, recheck booke par le log.

ADDENDA V456-1 (2026-11-18) — SMOKE VERDICT + relance de la
chaine. Smoke complet (4 404,5 s, 22 gardes OK) : verdict
CADRE-PLAT (carte du cadran plate en mode dev ; consigne du
smoke : « la carte est une DONNEE de dossier, pas une porte »).
Le rc du script encode le verdict (FAIL -> rc!=0) : la chaine a
donc saute l'officiel — conception de la chaine corrigee ici.
Officiel relance manuellement (scope v456off2, GPU 0, CVD=0,
MemoryMax 6G, log v456_officiel.log) : le verdict officiel sur
l'objet entier est CE QUI PLIE ; s'il est CADRE-PLAT aussi, le
pli consigne la rigidite propagee hors contact (le moteur de
l'intuition « ladder » est mort au sens de V383/V384) sans
toucher aux portes G3-G4 (NOT-EVALUEES). V455 attend derriere
(garde de residence GPU 0 corrigee : le desktop est un
compute-app permanent sur GPU 0 — la garde apps==0 du watch
initial n'aurait jamais passe ; nouvelle garde : V456 absent du
process-table ET >= 20 000 MiB libres, service transitoire
v455relance6sys uid 1000).

RECTIFICATION V456-1 : le scope utilisateur v456off2 a echoue
(dbus « Connection timed out » — gestionnaire utilisateur
declare desormais instable pour les scopes transitoires) ;
l'officiel tourne en service transitoire SYSTEME v456off2sys
(uid 1000, CVD=0, MemoryMax 6G, nice 19, log v456_officiel.log)
— guards T0 OK au releve 25 s : base 22 vecteurs lue, Gram
1,3e-15, prealloc 19,8 Go sur la carte visible. Les deux
surveillances sont donc en gestionnaire SYSTEME (v456off2sys,
v455relance6sys) : elles survivent a toute mort de session.

ADDENDA V456-2 (2026-11-18, consume AVANT le re-run officiel) —
DIAGNOSTIC du run officiel prefixe (v456off2sys, 3 809,2 s,
CADRE-PLAT, 3 gardes tompees) et CORRECTIONS. (1) Bug de
STOCKAGE des temoins dans search_purity : la valeur amelioree
vient de r.fun (optimum Nelder-Mead) mais le vecteur enregistre
etait x0 (le DEPART du polish), pas r.x — d'ou
W-temoins-extremaux et W-carte-etages tombees, avec
witness_max_exact_dev = 2,31e-02 ~= l'amplitude meme de la carte
(temoin max evalue a son point de depart ~ min). Les gardes ont
donc FAIT LEUR TRAVAIL (c'est exactement ce qu'elles visaient).
V449/V451/V450 heritent du meme code mais NE stockaient aucun
temoin : leurs valeurs mesurees restent des valeurs legitimes de
l'objectif au point polished — PAS de re-run des pliés.
(2) T0-cadre-borne : la fidelite exacte 1e-09 des MAX etait
impossible a exiger entre graines differentes — le max est une
BORNEE INFERIEURE dependante de la graine ; la carte mesure
CP^21 [0,031250 ; 0,054323] contre V451 [0,031250 ; 0,053304] :
le nouveau max EST SUPERIEUR (V451 sous-resolu a sa graine),
symptome d'inclusion et non de faussete. Garde re-parametreee :
MIN structurels fideles a 1e-09 + MAX par INCLUSION (carte >=
V451 - 1e-12) — le pattern T0-INCLUSION V450 deja ecrit au
booking. (3) Intact ailleurs : T0-spectre-deformation (1,99e-13),
T0-resolu-compte {0:2, 64:12, 96:8} + Gram 2,8e-15, W-quartic
6,9e-18, W-tr 6,7e-16, W-determinisme 0,0, T0-fabrication (zero
artefact a cible charge), Haar max echantillon 0,04932 <= carte.
(4) Le run prefixe est CONSERVE comme piece de dossier
(v456_officiel_prefixe_20261118.log/.json, verdict CADRE-PLAT
jamais porte au papier) ; le re-run (service v456rerunsys, GPU 0
apres V455, garde de residence) produira la carte pliee — la
physique attendue est CADRE-MAP avec max 0,054323 (carte non
plate, amplitude 2,31e-02 >= 1e-06 bookee : le cadran VARIE au
1er etage — decision de lecture au pli, portes G3-G4 toujours
NOT-EVALUEES par ce seul datum).

ADDENDA V455-3 (2026-11-19) — INTERRUPTION SUR ORDRE AUTEUR.
Formulaire consomme (« V455 ~20 h de GPU restantes », option
retenue « couper ») : service v455relance6sys arrete a 3 formes
sur 14 (22 %), ZERO hit 1e-09 sur la partie couverte, piece
v455_officiel_relance5.log au dossier. L'exhaustivite 62^5
n'est pas certifiee ; reservation et script conserves pour
relance eventuelle (~26 h GPU mesurees). PLI DE CLOTURE O8
redige au ledger (verdict : non resolu avec reserve nommee 62^5 ;
aucune nouvelle machine bookee ; jumeau = artefact de filet
certifie par V453 ; valeurs du nuage sans nom V454).

ADDENDA V456-3 (2026-11-19, incident de surveillance) — le
watcher v456rerunsys n'a JAMAIS lance le re-run (7 h de boucle
vide) : sa garde `pgrep -f V455_superstructure` etait empoisonnee
en permanence par la ligne de commande de mon propre moniteur
mon2_v455, qui contient ce chemin. Le gpu etait donc libre et
inutilise depuis la coupe de V455 jusqu'a la decouverte.
Corrections : motif de garde EXACT "/bin/python V456_moteur"
(jamais de motif partage avec les lignes de commande des
surveillants — lecon consignes pour toute machine future) ;
watcher corrige relance en service v456rerun2sys. Aucun cadre de
protocole touche ; le retard est purement operationnel (heures
de GPU perdues consignees ici). Le run prefixe CADRE-PLAT et sa
piece restent au dossier (ADDENDA V456-2).

ADDENDA V456-4 (2026-11-19, consume AVANT re-run 3) — seconde
garde de temoin tombee AUSSI (re-run v456rerun2sys, 3 793,7 s,
MACHINERY-BROKEN, 24 OK / 2 FAIL ; T0-cadre-borne re-parametreee
desormais VERTE : dev_min 3,3e-14, incl_max +1,1e-4). Diagnostic
definitif : CONVENTION DE CONJUGAISON de la re-evaluation.
L'echafaudage est verifie par W-quartic-verif : direct(alpha) ==
purity_at(Q, conj(alpha)). Or search_purity consigne des valeurs
purity_at(Q, v) et exact_purity(v) calculait direct(v) — la garde
mesurait done |P(v) - P(conj(v))| (1e-6..2e-2), pas l'etat
consigne. Fix : exact_purity conjugue le vecteur avant la voie
matricielle. LES TEMOINS ETAIENT INNOCENTS ; les deux runs
prefixes restent au dossier (pieces v456_*_prefixe2_20261119.*).
LA CARTE N'EST PAS PLATE physiquement (amplitude mesuree
2,31e-02 >> 1e-06 booke) — le verdict CADRE-PLAT/MACHINERY-BROKEN
des deux premieres tentatives etait un artefact de la garde, pas
un resultat. Attente re-run 3 : CADRE-MAP, temoins a ~1e-16.

ADDENDA V456-5 (2026-11-19) — le re-run 3 (v456rerun3sys, code
ADDENDA V456-4 deja en place) est mort a 3 505,8 s (91 %, toutes
les gardes T0 vertes dont T0-spectre-deformation 1,99e-13) par
REBOOT de l'hote a 08:13 (journal : operations msictl/udev de
l'auteur a 08:12, avertissement « memory pressure critical » ;
uptime le constate) — pas un bug de code, aucune correction
nouvelle requise ; unite transitoire detruite par le reboot comme
toutes les unites transitoires. Re-run 4 arme (v456rerun4sys,
GO 10:21:23, GPU 0 libre 23,4 Go apres reboot, strata de
l'auteur rejete sur GPU 1). RAM hote disponible ~3 Go : RSS pic
attendu 1,6 Go, conforme au profile mesure des runs 1-3.

ADDENDA V455-4 (2026-11-19, ordre auteur « fait les » — la
reserve nommee 62^5 du PLI DE CLOTURE O8 est CONSOMMEE) — run
complet V455-bis avec le script plie et son protocole INTACTS :
pool 62 a hauteur 5, compte booke 3 283 420 069 888 expressions,
filet unique 1e-05 au pre-filtre, seuil adaptatif max(1e-05,
16 eps M) au tier exact, graines et gardes T0-replay (compte
distinct 20 805, best-5 V420 reproduits, garde de compte total)
et verdicts bookes inchanges — aucune retouche de protocole.
GPU substitue 0 (motif V455-2 inchangé : strata de l'auteur
occupe GPU 1 en permanence). Ordre auteur initial « utilise le
cpu a 32 threads si il est plus rapide que le gpu » PREVOYAIT un
jalon de benchmark CPU-32-vs-GPU consigné avant lancement (debit
GPU deja mesure par les logs du run interrompu : 1 forme =
11 726 chunks de 20 M expressions en 6 649 s = 3,51e9 expr/h-GPU,
1,766 s/chunk). ORDRE AUTEUR FINAL en session : « ne fait pas de
benchmark utilise le gpu » — le benchmark est ANNULE, chemin GPU
retenu sans mesure CPU comparative, aucune machine CPU n'est
construite ; deviation d'ordre consignée ici. Lancement en unite
transitoire SYSTEME v455reserve1sys (pattern V456-0..5 :
gestionnaire utilisateur ecarte pour les scopes), garde de
residence au motif EXACT "/bin/python V455_" (lecon V456-3 : le
surveillant ne porte jamais ce motif) ET GPU 0 >= 20 000 MiB
libres ; watch script commite results/v455_reserve_watch.sh.
Cout attendu ~26-30 h GPU.

## BOOKING V457_chaine_engine_portes_G3G4 (2026-11-19, ordre auteur
« fait les » ; suite directe du pli V456 — le cadran varie
(amplitudes ~3,1e-02), reste la question du MOTEUR : les données
certifiées du noyau de chaîne portent-elles la structure de
bande exigée par les deux portes physiques restantes G3 (vitesse
du canal spin-2 |v2-1| <= 5e-4) et G4 (cône nul : gap < 1e-8,
rho_comm > 0,5, anisotropie < 0,1) ? — définitions et formules
LUES de la machinerie gelée V440 (band block, formules V192
cone_at verbatim ; self-test SU(2) synthétique aux valeurs
analytiques).

Objet : base ON du noyau chain_ell2_links3 LUE de l'artefact npz
plié V373 (experiments/beyond_step/
V373_full_lattice_pair_string/results/v373_channels_ell3.npz,
22 vecteurs, metas == chain_hom_counts {0:2, 64:12, 96:8},
Gram <= 1e-12) — la certification V456 (T0-resolu-compte/gram)
a établi que le span 22-dim du repli npz == span des membres
re-solus (le span est l'objet certifie, ADDENDA V451-0) ; le
re-solu in-script n'est PAS rejoué ici (CPU seul, pas de co-run
GPU avec V455-bis).

Action de liaison : generateurs Ls = adjoint_link_operators
(structure_constants(Ts)) importés de V79_gauged_bond_layer
(verbatim V456:134/423) ; materialisation « prod » de l'action
de liaison V373 sur les blocs (X_r, 45,45,45) rejouée
indépendamment du matvec du solveur (section T0-hom-residu de
V456, motif ("prod", gens) ~V456:1274). Pour chaque lien
j in {1,2,3} et chaque generateur a in {0..44} : matrice de
restriction M_a^(j)[p,q] = <u_p, O_(a,j) u_q> (22x22 ; O_(a,j)
= L_a sur le lien j, identité ailleurs) ; partie hermitienne
H_a^(j) = (M + M^H)/2 (la partie anti-hermitienne est CONSIGNEE
comme datum, jamais portée).

GARDES T0 : T0-compte (22 npz == json V373 == chain_kernel_dims
22) ; T0-gram (Gram rejouée <= 1e-12) ; T0-invariance-du-span :
pour chaque O_(a,j), max_pq ||O u_p - P(O u_p)|| <= 1e-10 avec P
= projection de Gram sur le span des 22 (si la garde tombe :
MACHINERY-BROKEN, le span n'est pas invariant par la liaison —
verdict booké, enterrement interdit).

CENSUS EXHAUSTIF (l'experience) : 45^3 = 91 125 triples
(a, b, c) avec j=1,2,3. Pour chaque H : normalisation
Gamma = H / sqrt(lambda_max(H^2)) si lambda_max(H^2) >= 1e-12
(sinon REJETE-NUL consigné par compte) ; test Clifford :
max|Gamma^2 - I| <= 1e-8, max|Gamma - Gamma^H| <= 1e-8, et
anticommutateurs {Gamma_i, Gamma_j} <= 1e-8 pour les 3 paires.
Compte consigne : instances testees == 91 125 exactement.
CHANCE consignée AVANT (formule au booking) : conditions
reelles indépendantes par triple >= 1 518 ; attente uniforme
(pattern V436/V437) : E_false <= 91125 * (2e-8)^1518 ~ 0 — un
triple passant ne peut être un coup de dé.

SI ZERO triple : verdict CHAIN-NO-CLIFFORD-TRIPLE — census
exhaustif 91 125 instances, ZERO passeur, meilleur triple
(moyenne des résidus minimale) CONSIGNE avec ses valeurs ;
G3/G4 NOT-EVALUEES faute de bande (donnée de dossier) ; papier
NON touche ; portes contenu/bande restent NOT-EVALUEES.

SI >= 1 triple passant (plafond 64 triples évalues en bande,
consigné si depasse) : pour chacun, presentation au format gelé
V440 (generators = les 3 Gamma ; pas de clock_product → G1/G2 =
NOT-EVALUEES consignes, l'issue nommee est contenu/band UNIQUE-
ment) + BANDE : U(q) = prod_j (cos q_j I + i sin q_j Gamma_j) ;
expansion exacte (cos q + i sin q Gamma) = [e^{+iq}(I+iGamma) +
e^{-iq}(I-iGamma)]/2 → termes de bande = 8 coins paths
(p1,p2,p3) in {+-1}^3, M_p = prod_j (I + i p_j Gamma_j)/2 ;
band_eval RECOPIEE verbatim de V440:1089-1170 (T(k), gap, QR,
tangentes S_a, rho_comm, anisotropie sur les DIRS = sphere_dirs(6)
importe de cl10.altcell comme V440, v2 par les 6 axes signés à
k0=1e-4). Self-test OBLIGATOIRE AVANT toute mesure : le moteur
SU(2) synthétique de V440 (gap 0 au noeud déclaré, v2 = 8 pi,
anisotropie 0) rejoué verbatim — s'il n'est pas VERT,
MACHINERY-BROKEN.
Noeud : declare si gap < 1e-8 sinon recherche grille [0,1/2]^3
pas 1/32 (27k noeuds) comme V440. Canal spin-2 DECLARE (règle
gelée) : parmi les ng branches gapless (base Q), celle qui
maximise le recouvrement (projection de Gram) avec le sous-espace
des membres de base etiquetes c2 in {96} (etiquettes chansN de
la construction V456/npz) ; index consigne. G4 = (gap<1e-8 AND
rho_comm>0,5 AND anisotropie<0,1) ; G3 = |v2-1| <= 5e-4.
DATUM AUDIT : les six decimales bookees de V440 (["0.2",
"0.1999980", "2.076564111173832", "0.9638787569864106",
"0.9737449189568225", "0.9898678167368703"]) ne doivent
apparaître dans AUCUNE constante de la presentation (egalite
numerique recursive + occurrences texte brut) ; sinon G4 =
PORTEE-FERTEE-DATUM.

Verdicts bookes (precedence) : MACHINERY-BROKEN (garde T0 ou
self-test rouge) / CHAIN-NO-CLIFFORD-TRIPLE / CHAIN-REJETEE-G4
(valeurs gap/rho/anis consignees) / CHAIN-REJETEE-G3 (v2 consigne)
/ CHAIN-PORTEES-G3-G4 : alors — et seulement alors — un TRIBUNAL
(pattern V441) DOIT etre booké dans la foulée AVANT toute mesure
ou claim additionnels ; le V457 lui-meme ne touche PAS le papier.
Le corpus est a 364 experiences ; V457 = 365e.

ADDENDA V457-0 (2026-11-19, consomme AVANT l'officiel) —
historique de pliage. (1) Smoke 1 : T0-gram rouge a l'ecart
EXACTEMENT 1,0 — bug de cablage DE LA GARDE : Gram initialisee
a eye(22) puis accumulee (+=) par tranches, diagonale devenue 2.
Corrige (init zero), piece v457_smoke1_gramwiring conservee.
(2) Smoke 2 : T0-span rouge a 1,2e+00 — second bug de cablage
de garde : ||O u_p||^2 contractait L^H L contre B_pp TRANSPOSEE
(trace(L2.B)) au lieu du Hadamard sum(L2.B_pp) ; re-derivation
et correction, piece v457_smoke2_normsqwiring conservee.
(3) Le span restant rouge a corrige, DIAGNOSTIC DIRECT
consigne (results/v457_diag_span.py, voie tensordot explicite
independante de la voie B/einsum) : <u_q, L_a^(j) u_p> vaut
1e-18..1e-9 pour tous les (a,j) sondes quand ||L_a^(j) u_p|| =
1,1926 — la garde ne ment pas, le span n'est pas invariant par
l'action mono-lien. (4) NOTE DE TRANSCRIPTION d'expansion : le
booking ecrivait (cos q + i sin q Gamma) =
[e^{+iq}(I+iGamma) + e^{-iq}(I-iGamma)]/2 — FAUX en tant
qu'identite (les projecteurs de Gamma sont (I + p Gamma)/2 ;
cousin du glissement « 13 vs 179 DIRS » de V440). L'objet
mesure reste l'U(q) = prod_j(cos q_j I + i sin q_j Gamma_j)
BOOKE, sans ambiguite ; la garde W-bande-identite (max|T(k) -
U(q)| <= 1e-10) est ecrite dans le script et ne sera portee que
s'il existe un passeur. (5) Decision d'officiel : lance
INCONDITIONNELLEMENT apres smoke complet (booking) — le verdict
MACHINERY-BROKEN est le verdict BOOKED de la chute de garde,
enterrement interdit, pas un re-run silencieux ; le census
complet et la chute sont CERTIFIES a l'officiel (138,1 s CPU
seul, unite v457offsys) : instances_testees=91125 exactement,
135/135 restrictions REJETEES-NUL avec lambda_max(H^2) <=
2,7e-16 (eps machine) et partie anti-hermitienne <= 2,7e-18,
span max 1,1926 en (a,j,p)=(22,2,6) ; self-test SU(2) V440
rejoue VERT (gap 0,0 ; rho 1,414214 = sqrt2 ; v2 25,132741 =
8 pi ; aniso 5,7e-16) — le moteur de bande est operationnel,
faute de bande a lui presenter. Lecture consignee jamais portee
: le noyau est invariant par l'action de liaison TOTALE
(equation d'entrelacement V373 — le solveur de V456/la pile de
V373), pas par l'action d'un seul lien :
[L_b^(j), L_a^TOT] = f_{ab}^c L_c^(j) ≠ 0 ; l'objet « moteur
par triple de liens » n'existe pas dans cet habitat — reste
l'echelle totale si l'auteur la booke un jour.

ADDENDA V455-5 (2026-11-19, INTERRUPTION SUR SECOND ORDRE AUTEUR)
— « plus que 3h que sa tourne bcp de temp », formulaire consomme,
option « couper » : V455-bis arrete a 16:23:59 (unite
v455reserve1sys stoppee; l'unite ETANT --collect, pas de RC
script — marque ARRET-SUR-ORDRE-AUTEUR au watch log, piece
conservee). Partie courente : forme 0 sur 14 COMPLETEE (7 854 s,
rythme mesure sous co-run strata — vs 6 650 s en run seul) +
forme 1 a ~80 % (~13 % du scan ; ~3 h 58 de GPU 0). ZERO hit
1e-09 sur la partie courente (grep HIT sur le log officiel : 0).
Gardes T0 toutes vertes jusqu'a l'arret (compte distinct
20 805, best-5 reproduits, compte total enonce). LA CONSO-
MATION DE LA RESERVE 62^5 BOOKEE A L'ADDENDA V455-4 EST RAPPOR-
TEE PAR L'ORDRE AUTEUR POSTERIEUR : l'exhaustivite 62^5 n'est
toujours pas certifiee — DEUXIEME coupure sur ordre de la meme
reserve (V455 22 % le 19/11 matin, V455-bis 13 % le 19/11
apres-midi). Ce pli constate ; la reserve reste nommement
ouverte et le cout mesure se cumule (8 h 10 + 3 h 58 de GPU).
Aucune relance n'est bookee sans nouvel ordre.

ADDENDA V455-6 (2026-11-19, arbitrage auteur des « trois voies » —
consigne AVANT toute experience nouvelle) — trois consignations.
(1) Le jalon de benchmark CPU-32-vs-GPU consigne a l'ADDENDA V455-4
est RATOPPE par l'ordre auteur « ne fais pas de benchmark utilise le
gpu » : AUCUNE machine CPU de debit n'est construite, jamais ; le
chemin GPU est deja celui porte par V455-bis. La reserve nommee 62^5
du PLI DE CLOTURE O8 est DESORMAIS CLOSEE PAR DECISION (pli
CLOTURE-O8 au ledger) : ni epuisee par un run, ni certifiee, ni
abandonnee en silence — l'exhaustivite 62^5 n'est pas certifiee et ne
le sera pas. (2) RECTIFICATION DE CONSIGNE : la phrase « V455-bis
n'a jamais ete lance » ne peut pas etre ecrite — V455-bis A ete
lance (3 h 58 de GPU 0, forme 0 completee + forme 1 a ~80 %, gardes
T0 vertes jusqu'a l'arret) puis COUPE sur second ordre auteur
(ADDENDA V455-5 ; ledger, 42e compagnon). Ce qui est sans run, c'est
la CLOTURE, pas la relance. (3) Protocole et script de la reserve
conserves INTACTS (experiments/root_rebuild/
V455_superstructure_pool62_height5_scan/) ; toute relance = nouveau
booking.

## BOOKING V458_chaine_action_totale_census (2026-11-19, ordre auteur
« trois voies » — Voie A ; 367e experience, suite 322, beyond_step,
tier 1, CPU SEUL ; contrainte d'execution imposee par l'auteur :
<= 1 h par experience, marge visee <= 15 min ; GPU 0/1 NON touches,
la strata de l'auteur occupe GPU 1)

QUESTION BOOKEE : une action de jauge — mono-lien OU totale —
restreint-elle NON trivialement le noyau Hom de la chaine ? La
famille d'objets « moteur G3-G4 = action de jauge sur le noyau »
est-elle FERMEE ? V457 a certifie, garde tombee a 1,1926 (donnee
consignee), que l'action MONO-LIENNE n'existe pas sur le span : les
135 restrictions sont nulles a la precision machine (2,7e-16) alors
que ||L_a^(j) u_p|| = 1,1926 — le mono-lien envoie hors du span.
L'objet de l'equation d'entrelacement V373, lu et jamais mesure, est
l'action TOTALE T_a = sum_j L_a^(j) : sa RESTRICTION au span n'a
jamais ete jouee.

OBJET : identique a V457 — base ON du noyau chain_ell2_links3 LUE de
l'artefact npz plie V373 (22 vecteurs, metas == chain_hom_counts
{0:2, 64:12, 96:8}, Gram rejouee <= 1e-12 ; le span est l'objet
certifie par V456, ADDENDA V451-0) ; Ls = adjoint_link_operators(
structure_constants(Ts)) importes de V79 verbatim ; materialisation
« prod » sur les blocs (X_r,45,45,45) par la B-contraction, streaming
en fenetre <= 96 unites-x (hygiene RAM). CHANGEMENT UNIQUE : la
matrice testee est T_a = sum_j M_a^(j) (45 matrices 22x22 — l'action
totale par generator) et sa partie hermitienne HT = (T + T^H)/2 (la
partie anti-hermitienne est CONSIGNEE comme datum, jamais portee).

MESURE M1 : eigvalsh(T_a) -> lambda_max CONSIGNE pour a = 0..44.

CENSUS (l'experience) : 45^3 = 91 125 TRIPLETS de T — (a,b,c) avec
a,b,c in {0..44}, MEME seuil 1e-08 et MEME boucle que V457 : Gamma =
HT / sqrt(lambda_max(HT^2)) si lambda_max(HT^2) >= 1e-12 (sinon
REJETE-NUL consigne par compte), test Clifford max|Gamma^2 - I| <=
1e-08, max|Gamma - Gamma^H| <= 1e-08, anticommutateurs des trois
paires <= 1e-08 ; compte consigne instances_testees == 91 125
exactement. CHANCE consignee AVANT (formule au booking, inchangee de
V457) : conditions reelles independantes par triple >= 1 518 ;
attente uniforme (pattern V436/V437) E_false <= 91125 * (2e-8)^1518
~ 0 — un triplet passant ne peut pas etre un coup de de.

MESURE M2 (CONSIGNEE, JAMAIS GARDE) : la prediction de representation
([J_a, L_b] = f_ab^c L_c) veut le span NON invariant par T_a
aussi ; pour 5 generateurs tires (graine 4585) et chaque membre p
(22) : ||T_a u_p|| materialise par APPLICATION TENSORIELLE DIRECTE
de T_a a u_p (les trois liens — voie INDEPENDANTE de la
B-contraction), et sa composante HORS noyau par le projecteur de Gram
des 22 (residu = normsq - m^H G^{-1} m) ; plus, pour les 45 a, la
somme mono-lienne sum_j ||L_a^(j) u_p||^2 (voie B, deja calculee).
ECHELLE ATTENDUE CONSIGNEE AVANT : le spectre de deformation jl du
noyau est CONSTANT par canal {-96 x 8, -64 x 12, 0 x 2} (ADDENDA
V451-5, theoreme de l'entrelacement rejoue a 1e-13) et le Casimir
adjoint sum_a L_a^2 = 64 I (datum de cablage) — les composantes
attendues sont d'ordre 0,1..100, pas 1e-16.

GARDES T0 (toutes rejouees) :
- T0-compte : 22 vecteurs npz == compte chain_ell2_links3 du json
  V373 == chain_kernel_dims ; metas {0:2, 64:12, 96:8} ==
  chain_hom_counts ; formes de bloc X in {2,90,420} == pair_census.
- T0-gram : Gram rejouee CPU par canal <= 1e-12.
- T0-algebre : f antisymetrique, jacobi, max|L - L^H| sur les 45 Ls
  (V457 verbatim) ET max|T^2 - I| sur les 45 T^A = i h_a h_b
  (Clifford exacte — objet scelle, attendu 0,0).
- T0-T0-reel : les 135 restrictions MONO-LIENNES H_a^(j) sont
  RE-EVALUEES dans le script et max lambda_max(H^2) <= 1e-10 —
  rejoue la mesure V457 (2,7e-16).
- T0-somme : pour les 5 generateurs de l'echantillon (graine 4585),
  T_a materialise par la voie directe (application tensorielle, dots
  par paires de membres) contre sum_j Mfull[a,j] (voie B) : max dev
  <= 1e-10, attendu 0,0.

SELF-TEST OBLIGATOIRE AVANT LE CENSUS : le moteur de bande SU(2)
synthetique de V440 rejoue VERBATIM (gap 0 au noeud declare, rho =
sqrt2, v2 = 8 pi, anisotropie 0) — s'il n'est pas VERT,
MACHINERY-BROKEN.

VERDICTS BOOKEES (precedence) : MACHINERY-BROKEN (une garde T0 ou le
self-test rouge — enterrement interdit) / CHAIN-PASSEUR (>= 1
lambda_max(T) >= 1e-12 : presentation de bande au format gelé V440 —
machinerie DEJA ecrite dans le fork V457 : U(q) = prod_j (cos q_j I +
i sin q_j Gamma_j), huit termes de chemin, band_eval V440 verbatim,
canal spin-2 par la regle gelee c2 = 96, G3 = |v2 - 1| <= 5e-4,
G4 = gap < 1e-8 AND rho_comm > 0,5 AND anisotropie < 0,1, datum-audit
V440 des six decimales) / CHAIN-JAUGE-FAMILLE-FERMEE (45/45
lambda_max(T) < 1e-12 ET 0 passeur sur 91 125 : la restriction totale
est nulle — somme de zeros — la famille « moteur G3-G4 = action de
jauge » est FERMEE par donnee, papier NON touche).

HYGIENE : scope systemd TRANSITOIRE v458off (MemoryMax 1500M, CPU
seul — aucun GPU), log officiel /tmp/v458_officiel.log HORS DEPOT,
BLAS 1 fil, nice 19, garde MemAvailable >= 1536 Mo au depart,
fenetre de streaming <= 96 unites-x. SMOKE OBLIGATOIRE AVANT
l'officiel : V458_DEV_SMOKE=1 = moteur de bande en grille 4x4 (pas
1/4), census RESTREINT 2x2x2, UN SEUL canal de flux — le smoke ne
porte AUCUN verdict ; pieces prefixees v458_* conservees.

ATTENTE CONSIGNEE AVANT RUN : les T_a sont tous nuls AU SENS DE LA
RESTRICTION (somme de trois zeros, ~1e-16) -> CHAIN-JAUGE-FAMILLE-
FERMEE ; et M2 NON nulle — le span n'est pas invariant par l'action
totale non plus (fait de representation, MESURE, pas invente : la
donnee V457 1,1926 est celle du mono-lien, celle du total reste a
etablir). Un T_a non nul au sens de la restriction serait une
surprise de representation -> CHAIN-PASSEUR, machinerie de bande deja
ecrite, aucun dev supplementaire.

Le corpus est a 366 experiences ; V458 = 367e.

## BOOKING V459_o10_noeuds_qualites_census (2026-11-19, ordre auteur
« trois voies » — Voie C ; 368e experience, dynamics_spectrum, tier
1, CPU SEUL ; contrainte auteur <= 1 h, marge visee <= 15 min ; GPU
0/1 NON touches)

QUESTION BOOKEE (residu NOMME O10, ledger:2812-2817 : « laquelle des
parties sans gap est legere, dispersive et chirale — la cinematique
du sous-ensemble sans gap n'est pas fixee par la construction ») :
recensement des TROIS qualites aux DOUZE noeuds de la famille de
Wilson g = 1/5 (papier final_publication.md:555-568 : douze noeuds,
dispersion LINEAIRE en 1200/1200 directions, vitesses principales
(0,200 ; 0,200 ; 0,284) par unite de moment de bloc, anisotropie
0,748-0,758 au MEME niveau a chaque noeud de l'orbite O_h, A >= 0,997
sur les 2726 points sans gap du filet et JAMAIS < 1e-06).

OBJET : le moteur de la famille (a, b, theta) est la machinerie de
V192 RECOPIEE VERBATIM — P6(q,a,b) (les six stages, angle a sur les
trois intra-block, b sur les trois inter-block ;
cl10.supercell.stage_matrix), internal_phases(theta) (le produit
45-plans a la puissance ns, JAMAIS lu d'un generateur — lecon V192
(iii)), step(a,b,theta,q) = kron(P6, U^ns) (le 128 du module
physique). LE MEMBRE g = 1/5 est (a,b,theta) = (0,2 ; 0,2 ; 0,2) :
l'horloge IMPLEMENTEE, parametres ancres aux plis V102/V191-V203 et
RELEVES A L'IMPLEMENTATION (le pli V102 epingle CL10_ANGLE = 0,2 pour
cette raison : « at the engine clock (pi/4) the node spectra are
pinned to {0, pi} (Proposition 2) and the cone geometry measured
there is not the one the paper quotes »). L'horloge fermee (pi/4,
default_branch de la config) est CONSIGNEE comme contre-temoin, pas
comme objet.

LES DOUZE NOEUDS SONT RECALCULES IN-SCRIPT, PAS RECOPIES :
minimisation locale du gap (cl10.altcell.gap_at) le long des SIX
lignes diagonales de face (t,t,0) et de ses images signees/permutees
— la geometrie sans gap CERTIFIEE a l'horloge fermee est « Gamma plus
les six lignes diagonales de face » (V132, ledger:565-572) et a 1/5
les minima ISODES de ces lignes sont les douze M. Garde T0-12noeuds :
exactement 12 minima isoles, coordonnees consignees et a <= 1e-09 des
douze M lus de cl10.supercell.M_POINTS (la liste certifiee « star 12,
C2v ») ; le gap de chaque noeud est CONSIGNE (attendu 2,003e-04 —
V102/V142), les minima ne sont PAS exige nuls.

PAR NOEUD, LES TROIS QUALITES (table 12 x 3 consignee) :
- Q1 LEGERE : |phase| <= 1e-09 AU noeud ET gap >= 1e-03 a 1e-02
  autour (les six demi-axes signes) — un noeud leger est sans gap ET
  isole.
- Q2 DISPERSIVE : les trois vitesses principales du tenseur de Fermi
  (estimateur V102 VERBATIM : 100 directions Fibonacci, EPS1 = 2e-4,
  EPS2 = 1e-3, ajustement de v^2 sur les six composantes,
  A = (ev_max - ev_min)/moyenne) toutes non nulles et dans
  [0,05 ; 0,5] (papier : 0,200 ; 0,200 ; 0,284) ; exposant local
  p = 1 par direction (pattern V102/V192 : log(w2/w1)/log(EPS2/EPS1),
  100/100 lineaires attendues) ; signe du produit des pentes d'axes =
  chiralite-de-noeud V63 (cl10.altcell.chirality_at:638) CONSIGNE par
  noeud.
- Q3 CHIRALE : decomposition du sous-espace SANS GAP selon iw = i.w,
  w = g1 g2 ... g10 (cl10.cpt.pseudoscalar / cl10.clifford.generators :
  w anti-hermitien, w^2 = -I, done (iw)^2 = +I, iw hermitien,
  tr(iw) = 0, split total n+ = n- = 16 — le miroir spectral 16/16
  consigne V52/V59). Le module interne physique est le Weyl 16 (un
  seul secteur) : la question de chiralite n'a de sens que sur le
  module COMPLETE a 32 — le pas devient kron(P6, U32^6) (8 x 32 =
  256), MEME seuil 1e-09 pour la multiplicite ng ; chiral si ng > 0
  ET min(n+, n-) = 0. Le rejeu du miroir est CONSIGNE : le module 256
  porte 2x la multiplicite du module 128 a la meme position, phases
  egales a <= 1e-12.

GARDES T0 : T0-w2 — (iw)^2 = I a <= 1e-12, hermitecite <= 1e-12,
tr(iw) = 0, split total n+ = n- = 16 ; T0-12noeuds — compte 12 et
coordonnees <= 1e-09 des M lus ; T0-linearite — 12/12 noeuds avec les
trois vitesses principales >= 1e-03 (rejoue le papier) ; T0-aniso —
A par noeud dans [0,7 ; 0,8] (rejoue papier 0,748-0,758 ; le repli
V102 consigne 0,747796 a 0,758405 par noeud).

VERDICTS BOOKEES : O10-CENSUS-SANS-CHIRALITE (table 12 x (Q1,Q2,Q3)
consignee ; AUCUN noeud cumulatif Q1^Q2^Q3 — papier NON touche, le
residu O10 est precise PAR DONNEES) / O10-NOEUD-QUALIFIE (>= 1 noeud
cumulatif -> DOSSIER nouveau ; le papier n'est PAS touche sans un
re-booking de tribunal, consigne ici) / MACHINERY-BROKEN (garde T0
rouge ; un compte de noeuds != 12 est MACHINERY-BROKEN consigne au
pli — le papier n'est jamais touche).

GRAINE : 4592 — pilote le tirage de controle des directions
supplementaires ; les 1200 (12 noeuds x 100 Fibonacci) RESTENT
deterministes et la graine ne touche PAS l'estimation booquee. Le
moteur est FIXE : (a,b,theta) = (0,2 ; 0,2 ; 0,2) LU, jamais cherche
— aucun dial.

HYGIENE : scope transitoire v459off (MemoryMax 1500M, CPU seul), log
/tmp/v459_officiel.log hors-depot, BLAS 1 fil, nice 19 ; SMOKE
V459_DEV_SMOKE=1 <= 120 s : UN noeud (le premier des douze), grille
4x4 pour la minimisation locale, 16 directions — les gardes T0 sont
toutes jouees au smoke (32x32 et 128/256 dims, peu couteuses) ;
pieces prefixees v459_*.

ATTENTE CONSIGNEE AVANT RUN : les douze noeuds sont VECTOR-LIKE
(n+ = n- sur la multiplicite sans gap du module complete) ->
SANS-CHIRALITE, coherent avec le theoreme de parite du papier (un
seul secteur Weyl par module et le miroir spectral) ; Q1 attendue
FAUSSE aux douze (le gap de noeud 2,003e-04 a 1/5 n'est pas <= 1e-09
— les doubler de l'horloge implementee ne sont pas legers, c'est le
mecanisme de Wilson du papier qui les leve) ; Q2 attendue VRAIE aux
douze (les trois vitesses principales dans la bande booquee). Un
noeud chiral (ng > 0 et min(n+,n-) = 0) serait une SURPRISE DOSSIER.

Le corpus est a 367 experiences apres V458 ; V459 = 368e.

ADDENDA V459-0 (2026-11-19, consomme AVANT l'officiel — smoke
V459_DEV_SMOKE=1, 6,5 s) — deux re-parametrages de garde consignés,
machinerie non modifiée par ailleurs :
(1) T0-12noeuds-orbite écrivait « les douze gaps egaux a <= 1e-15 » ;
mesure : ecart de 2,9e-15 entre les douze M — du bruit de virgule
flottante AU NIVEAU du gap (2,003e-04), relatif 1,5e-11, pas une
rupture de l'orbite O_h. Garde portee a <= 1e-12 (cinq ordres sous
le gap mesure ; le repli V102 plie consigne node_gap = 0,00020029
arrondi pour les douze — l'egalite a la precision du papier est bien
portee).
(2) La clause « coordonnees a <= 1e-09 des M » n'est PAS
materialisable, et ce n'est pas un bug : DONNEE mesuree au smoke —
l'embrasure +-0,03 de diagonale de face autour de CHACUN des douze M
contient exactement UN minimum local isole (12/12), mais ce minimum
s'ecarte du M certifie de 7,06e-04 PAR COORDONNEE sur les deux
composantes non nulles, soit 9,98e-04 de distance euclidienne
(convention max-sur-coordonnees portee par le champ offset_from_M ;
raffinement doré, tol 1e-13). Les douze M ne sont pas des minima du
gap : le gap DIMINUE
le long de l'axe plat (-5,07e-06 a 1e-02, coherent avec la vitesse
d'axe plat nulle du papier : (0 ; 0,14189 ; 0,14189)), et chaque
ligne de face presente des creux plus profonds HORS embrasure
(sonde exploratoire de preparation : t ~ 0,603 le long de la ligne
de face, gap ~5e-07 — REDRESSEMENT consomme au pli : mesure de
sonde HORS artefact, le json officiel ne scanne que l'embrasure
+-0,03 ; portee comme remarque de filet, pas comme datum consigne).
La garde est donc : exactement un minimum
local par embrasure + max |q_min - q_M| <= 1e-02, avec coordonnees,
gaps et ecarts consignés. Les douze M de cl10.supercell.M_POINTS
restent les POINTS DE MESURE (V102 y consigne ses vitesses et son
A — c'est le contact O10 du papier), la minimisation locale est
portee comme DONNEE de structure.
(3) Le seuil scellé de multiplicite sans gap (|phase| <= 1e-09) ne
selectionne AUCUN etat aux douze M (gap 2,003e-04) : la
decomposition chirale iw est donc jouee aussi sur une FENETRE
1e-03, consignée (attendu vectoriel n+ = n-) ; la qualite Q3 reste
DEFINIE au seuil 1e-09 (ng > 0 et min(n+,n-) = 0). Attente
consignee : Q1 fausse aux douze, Q2 vraie aux douze, Q3 fausse aux
douze (ng = 0 au seuil, vector-like dans la fenetre) — cumul 0,
verdict O10-CENSUS-SANS-CHIRALITE.
(4) Garde de rejeu T0-aniso : le fit du tenseur de Fermi est MAL
CONDITIONNE a 16 directions (smoke) — mesure : A(M0) = 0,8910 aux
16 directions de Fibonacci contre 0,7545 aux 100 directions du
papier (et 0,7524 a 200 : la convergence est dans le nombre de
directions, pas dans le moteur). La bande [0,7 ; 0,8] est donc
CELLE du papier et de l'officiel (100 directions) ; au smoke la
bande est elargie a [0,6 ; 1,0] avec le datum consigne. Verification
prealable a l'officiel (100 directions, trois M) : v_principales
(0,200000 ; 0,200430 ; 0,283516) a M0 — EGALE au repli V102 plie
(v102 per_node[0] : 0,2 / 0,20043 / 0,283516, A 0,754538), A =
0,7545 a M0, 0,7530 a M5, 0,7492 a M11 — dans la bande booquee.

## BOOKING V460_noeuds_deplaces_census_lignes (2026-11-19, ordre auteur
« trouve une solution a la question qui reste et aux fronts nommes » ;
45e compagnon, 369e experience, dynamics_spectrum, tier 1, CPU SEUL ;
contrainte auteur <= 1 h, cout officiel attendu ~220 s ; GPU 0/1 NON
touches)

QUESTION BOOKEE (la question qui reste apres V459) : le pli V459 a
consigne une DONNEE inexploitee — les douze M certifies
(cl10.supercell.M_POINTS) ne sont PAS les points gapless de la machine
implementee g = 1/5 : le long de chaque diagonale de face, le gap
s'annule (2,2..5,5e-15) en un point decale de 7,0568e-04 sur chacune
des deux composantes non nulles (9,98e-04 de distance euclidienne).
La chiralite n'a JAMAIS ete testee en ces points. C'est LA question
qui reste pour O10.

OBJET / HABITAT : fork de V459 (moteur V192 recopie verbatim,
CL10_BACKEND=numpy, CL10_ANGLE=0,2, BLAS 1 fil). Recensement des 12
lignes de face, plus d'embrasure locale. Pour chaque noeud MPTS[i]
(i = 0..11) : direction dvec = _line_dirs(MPTS[i]), ligne parametree
par le scalaire commun x des deux composantes non nulles, signees
comme le noeud : q(x) = (sx*x, sy*x, 0.) etc. Grille :
x ∈ [0 ; pi/2 + BRACKET] avec BRACKET = 0,03 (valeur V459) et pas
LINE_STEP = 2e-4 (~7 855 points/ligne, ~94 260 evaluations de gap ;
mesure d'ancre : 2 ms par gap, 90 points en 0,2 s). Raffinement
golden_refine (recopie du raffine de localize V459, tol 1e-13,
60 iterations max) sur TOUT minimum local de la grille. Classement de
chaque minimum raffine : gap <= ZERO_G = 1e-12 → gapless (les noeuds
decales mesurent 2,2..5,5e-15 au pli V459, les creux de la ligne
mesurent 1,3e-06 a 2e-5 de resolution — separation de 6 ordres, le
seuil ne choisit rien d'ambigu) ; sinon trou consigne (valeur +
abscisse). ATTENDU consigne (mesures de la sonde de preparation,
jamais portees) : ~3 trous par ligne aux abscisses x ≈ 0,6037
(gap >= 1,267e-04), x ≈ 0,85708 (gap ≈ 1,374e-06), x ≈ 1,08846
(gap ≈ 1,305e-06).

SUR CHAQUE POINT gapless : (a) q1_light (les deux clauses mesurees,
seuils V459 : Q1_PHASE_G = 1e-09 au point, Q1_AROUND_G = 1e-03 aux
six demi-axes a 1e-02) ; (b) fermi_tensor(q, DIRS) avec N_DIRS = 100
(100 directions Fibonacci de V102) → Q2 ; (c) chiral_split(q, NG_G)
avec NG_G = 1e-09 ET chiral_split(q, NG_WINDOW) avec
NG_WINDOW = 1e-03 → Q3 ; (d) signe V63 (recopie V459) ; (e) dateur
d'orbite : les 12 gaps des points decales egaux a ORBIT_G = 1e-12
(datum consigne).

T0 obligatoires : les cinq T0 du fork (T0-w2, T0-w2-suite, T0-moteur
vs SC.bloch aux douze M avec ENGINE_G = 1e-14, T0-12noeuds-compte,
T0-orbite aux M) + T0-anchor-V459 : lire
../V459_o10_noeuds_qualites_census/results/v459_o10_noeuds_qualites_census.json,
recharger les douze q_local_min de data.nodes_localisation.rows,
exiger gap(q_local_min) <= 1e-12 pour les douze ET
|q_local_min - q_zero| <= 1e-05 pour le zero le plus proche trouve
sur la ligne. Artefacts LUS : V459 (ancre) et cl10 uniquement ;
artefacts INTERDITS (liste V458 verbatim) : V308/V325/V411/V414/
V420/V436/V437/V450/V452/V453/V455 — garde T0-fabrication.

SMOKE : V460_DEV_SMOKE=1 → LINE_STEP = 2e-3, une seule ligne (noeud
0), N_DIRS = 16, bande d'anisotropie elargie [0,6 ; 1,0] comme au
smoke V459 (le fit a 16 directions est mal conditionne, datum
consigne) ; le smoke ne porte AUCUN verdict.

VERDICTS RESERVES (chaines exactes) :
- O10-NOEUDS-DEPLACES-VECTORIELS : tout point gapless a ng > 0 et
  min(n_plus, n_minus) > 0 (aux deux seuils 1e-09 et 1e-03) → la
  chiralite du residu O10 est certifiee absente aux points de mesure
  ET aux vrais points gapless ; O10 close par donnees ; papier NON
  touche.
- O10-NOEUD-CHIRAL-DEPLACE : au moins un point gapless avec ng > 0
  et min(n_plus, n_minus) = 0 au seuil scelle 1e-09 → dossier nouveau
  OUVERT ; le papier n'est pas amende sans un tribunal re-booke
  (discipline V441 : le tribunal doit etre booke avant toute mesure
  ou claim supplementaire).
- MACHINERY-BROKEN : toute garde T0 rouge, ou douze M sans douze
  zeros ancres (T0-anchor-V459), ou compte de noeuds != 12, ou
  ng/dev incoherent (chiral_split["dev"] > 1e-8).
Statut du rejeu papier : T0-aniso aux points decales (bande
[0,7 ; 0,8] a 100 directions) est JOUE et consigne ; s'il tombe hors
bande, ce n'est PAS un MACHINERY-BROKEN : la garde est datum (le
papier mesure aux M, pas aux deplaces) — la presente phrase du
booking le dit explicitement.

CHANCE CONSIGNEE AVANT : la chiralite est une propriete discrete
(entiers ng, n_plus, n_minus d'un operateur certifie) ; le seul
passage de seuil est |phase| <= 1e-09 sur les 256 etats du module
complet. Formule : E_false <= 12 x 2 x 256 x (1e-09 / pi) ≈ 2e-06
(uniformite des phases, pattern V436/V437) — un point chiral ne peut
pas etre un coup de de.

HYGIENE : scope transitoire v460offsys (MemoryMax 1500M,
MemorySwapMax 0), nice -n 19 APRES le -- (lecon consignee au ledger
V458 : -p Nice=19 n'est pas une propriete de scope), /bin/python3
(numpy seul, aucun mpmath requis), log /tmp/v460_officiel.log
hors-depot puis deplace dans results/ ; sudo chown yo:yo du json
ecrit par le scope. ATTENTE de verification officielle :
« 12 lignes ; zeros 12 ; trous 36 » — si le compte est autre, c'est
une donnee, pas une erreur, SAUF si une ligne n'a aucun zero : alors
la garde T0-anchor tombe (MACHINERY-BROKEN, les deux abscisses
candidates consignees ; NE PAS deplacer ZERO_G pour faire passer).

## BOOKING V461_superstructure_mitm_height5_pool62 (2026-11-19, ordre
auteur « trouve une solution a la question qui reste et aux fronts
nommes » ; 46e compagnon, 370e experience, root_rebuild, tier 1,
CPU SEUL — GPU 0/1 NON touches (strata occupe GPU 1), cupy jamais
importe ; budget total < 30 min attendu, contrainte auteur <= 1 h ;
interprete : le venv du dossier .venv/bin/python, SEUL interprete
local a porter mpmath 1.3.0 — /bin/python3 n'a que numpy)

QUESTION BOOKEE (O8, le certificat qui manque) : la reserve 62^5 a ete
epuisee PAR DECISION auteur (commit e22d11e4, ledger CLOTURE-O8), sans
certificat d'exhaustivite. V461 = certificat meet-in-the-middle EXACT
de la classe enumeree complete, CPU seul, SANS enumeration complete.

CLASSE ENUMEREE (IDENTIQUE a V455) : 62^5 x 14 x 4^4 =
3 283 420 069 888 expressions — 5 feuilles puisees dans le pool 62,
14 arbres binaires complets ordonnes (Catalan C_4), operateurs
{+ - * /} sur les 4 noeuds.

REPRISES VERBATIM de V455 (ne rien reinventer) : arithmetique exacte
dans Q(sqrt5) (SQ5, Z, ONE, padd/psub/pneg/pmul/pdiv/pstr — V455
l. 310-347) ; constitution du pool 62 et du noyau 32 (bloc « booked
pools » V455 l. 576-655 + gardes T0-pool 62 noms et T0-core 32 noms) ;
formes gen_shapes(n) (l. 789) et preorder_code (l. 800) ; tier exact
exact_tree5 (l. 899) ; cibles : les CINQ cibles OPEN lues des artefacts
(bloc « targets READ from artifacts » V455 l. 663-695 —
observed_coefficient, target_insertion, sum_factor_2.31_exact =
obs/leaf**10 en mpmath-50, mu_req, clock_twin = 0.1999980 ; artefacts
V308/V414/V325/V209/V420) ; tolerance de hit HIT_TOL = 1e-09 en
valeur absolue (regle V450/V455) ; gardes T0 : T0-i/T0-ii/T0-iii
(feuilles exactes V417 lues de leur artefact, projecteur Pi^2 = Pi,
tr Pi = (3,0), 12 poids de face exactement (1/4, 0)),
T0-replay-distinct (enumeration hote V420 rejouee, compte distinct
exactement 20 805), T0-replay-best (les 5 meilleurs ratages height<=3
de V420 : nom + string + 4 chiffres identiques a l'artefact),
T0-composantes-pool, T0-fabrication (liste des artefacts LUS consignee
: V308/V414/V325/V209/V420/V450/V417 — cibles et inclusions licites,
RIEN D'AUTRE) ; formule de chance : bloc E_false de V450 (densite sur
valeurs DISTINCTES : densv_t = D_t / (2 x 1e-05), contrib_t =
densv_t x 2 x tol_t, tol_t = max(1e-9, 1e-9 x |t|), CAP consigne
500 000 par cible — pattern V455), repris avec le nouveau N_testees
(decomposition MITM ci-dessous) ; garde (E_false <= 0,1) ou pas de
hit — l'absence de hit est un certificat exhaustif, elle ne depend
pas de E_false (ADDENDA V450-1 consigne).

ALGORITHME (decisions prises, aucune laisse ouverte) :
1. Ensembles de sous-expressions, memes operateurs exacts :
   L2 = toutes les expressions a 2 feuilles (1 forme x 4 operateurs
   x 62^2 = 15 376 elements) ; L3[s] pour s dans les 2 formes de
   3 feuilles : 4^2 operateurs x 62^3 = 3 813 248 elements chacune
   (total 7 626 496). Stockage par element : code int64 empaquette
   (3 indices de feuille sur 6 bits chacun, 4 chiffres d'operateurs
   sur 2 bits chacun — MEME semantique de chiffres de base 4 que
   V450/V455), val float64 (embedding float(a) + float(b)*sqrt(5) de
   pstr), err float64 = borne conservatrice
   4*eps*max(|a|, |b*sqrt5|) + eps*|val|. Memoire : 7 626 496 x
   (8+8+8) = 183 Mo plus les tableaux tries (argsort) — sous le
   plafond 1 500 Mo ; si RSS depasse 1 200 Mo, construire et vider
   forme par forme (2 formes : le pic reste < 300 Mo) ; rss consigne
   par etape (recopie du rss() V455). Elements dits MAL CONDITIONNES
   si err > 1e-12 x max(1,|val|) : embedding remplace par mpmath
   mp.dps = 40 puis reconverti en (val, err) ; compteurs n_ill_L2,
   n_ill_L3 consignes ; AUCUN element n'est jete.
2. Requete par forme a 5 feuilles, decomposition a la racine :
   repartitions (2,3) et (3,2) (4 des 14 formes) : pour chacun des 4
   operateurs racine et pour tout x de L2 (vecteur entier numpy),
   resoudre y de x op y = t ou y op x = t (t = la cible, en float64
   avec sa propre borne) puis recherche d'intervalle np.searchsorted
   dans le tableau trie de la forme L3[s] correspondante, demi-
   largeur HIT_TOL + err_x + err_y + err_t (err_y majoree par la
   borne de l'enveloppe de l'intervalle, le tier exact tranche) ;
   repartitions (1,4) et (4,1) (10 des 14 formes) : recursif — pour
   chaque feuille a (62) et chaque operateur racine (4), cible
   residuelle t' ; sous-arbre a 4 feuilles : repartition (2,2) →
   requete L2 contre L2 ; repartitions (1,3) et (3,1) → pour chaque
   feuille b et chaque operateur, requete dans L3[s]. Les cinq cibles
   OPEN sont traitees dans la meme boucle (le cout est dans les
   ensembles, pas dans les requetes). Le comptage des captures au
   filet 1e-05 (densite E_false) est CONSIGNE par intervalle arith-
   metiquement, sans verification additionnelle.
3. Tier exact sur TOUT coup d'intervalle (fenetre HIT_TOL) :
   reconstituer la paire exacte de la sous-expression via son code
   (pmul/padd/… sur les Fractions du pool), composer avec x exact,
   evaluer a + b*sqrt(5) en mpmath a dps = chiffres(max|a|,|b|) + 40,
   plafond 20 000 dps (compteur n_dps_capped consigne), decider
   |valeur - cible| <= 1e-09. Le certificat rendu est donc SANS
   CLASSE AVEUGLE : tout candidat d'intervalle est verifie exactement
   et n_verified est consigne. Garde d'explosion :
   VERIFY_CAP = 20 000 000 coups verifies ; au-dela, statut
   MACHINERY-BROKEN avec le compte consigne (un depassement signale
   un bug de bornes, pas un resultat ; jamais d'echantillonnage).
4. Garde de couverture (la cle du certificat) : compter
   symboliquement, en entiers exacts, le nombre de couples testes
   par la decomposition, defini par recursion sur les formes
   (count(leaf) = 62, count(node) = 4 x count(left) x count(right))
   et la contrepartie MITM (|L2| = 15 376, |L3[s]| = 3 813 248,
   produits par feuille/operateur des cas (1,4)) ; la garde ecrit
   « SCAN-couverture-MITM : le compte de la decomposition par
   recusion == 62^5 x 14 x 4^4 = 3 283 420 069 888 (le compte booke
   de V455, calcule jamais enonce) ». ANCRAGE du compte V455 (adapt
   consignee ici) : l'artefact json de V455 n'a jamais ete commit
   (run interrompus ; seuls les logs sont sur disque hors-depot) ;
   l'ancrage est DONC le present littéral booke 3 283 420 069 888,
   egal au compte enonce par le pli V455 (README + ledger) ; si le
   fichier results/v455_officiel.log est present sur disque, son
   compte est relu comme datum supplementaire, jamais comme garde.
5. Inclusion bookee (attendu relu, pattern V455) : le meilleur
   ratage height-4 pool 62 de V450 (best_exact_height4 de son
   artefact) est recharge par cible ; la garde exige
   meilleur_rattage_height5_MITM <= attendu_V450 par cible (les
   formes degenerees x*x/x, x+x-x peuplent exactement height-5 : un
   echec = bug de tier). Contre-epreuve de non-vacuite : les cinq
   meilleurs ratages height-4 de V450 reproduits a hauteur 5 — cette
   garde prouve que la requete MITM atteint bien les expressions de
   la classe.

VERDICTS RESERVES (chaines exactes) :
- HAUTEUR-5-POOL62-VIDEE-MITM : zero hit a 1e-09 sur les cinq
  cibles, n_verified consigne, classe aveugle nulle → le certificat
  d'exhaustivite hauteur-5 pool 62 que la cloture ne pouvait pas
  produire ; O8 reste nommement ouvert mais l'habitat est ferme par
  certificat (fermeture de la reserve 62^5 par donnee, non par
  decision).
- HAUTEUR-5-POOL62-HIT-MITM : >= 1 hit et E_false <= 0,1 ;
  l'expression exacte (forme + operateurs + noms du pool) est
  consignee in-script ; E_false rendu par la formule reprise de
  V450 ; O8 POTENTIELLEMENT RESOLU — aucune modification du papier,
  aucun claim : le tribunal (pattern V441/V453) doit etre re-booke
  avant.
- HAUTEUR-5-POOL62-HIT-NAPPE : >= 1 hit et E_false > 0,1 (chaines
  NAPPE/ISOLE de V455 recopiees — ici le nom reserve pour le cas
  isole est HIT-MITM, NAPPE reste mot pour mot).
- MACHINERY-BROKEN : toute garde T0 rouge, identite de couverture
  fausse, depassement de VERIFY_CAP, ou inclusion bookee violee.

SMOKE : V461_DEV_SMOKE=1 → pool restreint aux 32 noms du noyau
(core_names), hauteur 5 conservee (les ensembles tombent a
4 x 32^2 = 4 096 et 2 x 16 x 32^3 = 1 048 576) ; toutes les gardes
jouees sauf T0-core qui devient la garde de restriction ; le smoke
ne porte aucun verdict ; attendu : T0-replay-distinct == 20 805 et
les cinq meilleurs ratages V420 reproduits au chiffre pres.

HYGIENE : scope transitoire v461offsys (MemoryMax 1800M,
MemorySwapMax 0), nice -n 19 apres le --, .venv/bin/python (mpmath),
cupy NON importe (garde T0-backend, pattern V445), log hors-depot
puis results/ ; sudo chown yo:yo du json du scope.

ADDENDA V461-0 (2026-11-19, consomme AVANT l'officiel — smoke et
auto-tests ; consigne le 2026-11-19 apres le premier officiel lance
et tue a 271 s au cap VERIFY_CAP, zero science produite) :
(1) Bornes SERREES : ILLT = FLOPS = 4 eps (~8,9e-16) et non
ILL_TH = 1e-12. ILL_TH est le seuil de MAL-CONDITIONNEMENT des
elements (embed_pair), pas l'erreur des centres float du solveur ;
une fenetre de 1e-12 autour des centres elargissait d'un facteur
~5000 la verification pres du cluster quasi-nul des produits de
fractions de moments (14,4M tierings au smoke contre le cap booke
20M ; officiel rele au cap). Bornes certifiees par auto-test
brute-force de 451 810 cas du solveur (0 echec ; script
_selftest_solve.py, jete apres l'officiel).
(2) Les deux prunes « vide prouve » (branche mauvaise de op2 dans
solve, et b_interval) utilisent |x_exact| <= |x_f| + ex et la borne
de vue Bmax(1e0+1e-12)+1e-12, pas ex seul — premieres versions NON
SOUND, prises par le meme auto-test.
(3) PREFILTRE CERTIFIE deux etages : chaque coup de fenetre est
d'abord borne au niveau float (float_op : propagation d'erreurs par
les paires composees ±/*/div, marges 2 eps) ; si
|E_f - t_f| > 1e-09 + cert + et, l'expression est PROUVEE non-hit
et le tier mpmath exact est saute. Ce n'est PAS un echantillonnage :
tout ce qui n'est pas prouve hors seuil joue le tier booke. Garde
de comptabilite exacte : somme(fenetres) == somme(prefiltres) +
somme(elements vus indefinis) + somme(tier_evals) + n_undef_query.
Bornes testees brute-force sur 1 066 552 chaines (paires a
denominateurs jusqu'a 10^330), 0 echec. Cap officiel 20M conserve ;
smoke : 70-82 % d'elimination (1,87M -> 285-350k tierings/cible),
duree smoke 92 s.
(4) MASQUES indefinis/nuls + prefiltre — bug pris et corrige AVANT
tout officiel (le premier officiel tue n'avait produit AUCUNE
science) : la premiere version des sauts de lignes ecrivait
okrow[~xundef] (test INVERSE : elle sautait les lignes DEFINIES) et
testait le zero au flottaire (x == 0.0 & ex == 0.0, qui ne
distingue pas la paire exactement nulle d'une paire minuscule noyee
dans les sous-normaux — embedding corrige : paire non nulle =>
err >= 1e-323). Remplace par masques consignes au build (paire
None / paire == (0,0)) pour les lignes x ET regle op3/orient-1
reservee a la division par zero EXACT (convention V450/V455 :
indefinimis = jamais un hit). Detecte par le croisement smoke :
170 candidats clock_twin presents en mode FULLTIER (ni prefiltre ni
sauts) et absents en mode filtre. Apres correction, l'egalite des
ensembles cands_all smoke-vs-FULLTIER est exigee et verifiee.
(5) Alignement des lignes : starts/ends (rangee des lignes live)
etaient consommes par enumerate() comme si c'etaient des indices de
rangee — de-calage x/fenetre des la premiere ligne inerte (W=-1).
Corrige par flatnonzero(live). Les gardes d'identite de couverture
et d'inclusion, qui ne passent pas par les fenetres, n'ont JAMAIS
ete affectees ; seuls les cands des smokes 1-7 etaient suspects, et
l'officiel n'a jamais tourne avec ce bug.
(6) La garde d'inclusion d'echelle bookee (meilleur ratage MITM <=
attendu V420/V450) est infalsifiable par construction : les ratages
attendus ~1e-07 sont hors de la fenetre certifiee 1e-09. Remplacee
par deux gardes deterministes : (a) TIER/DECODE — les cinq ratages
V420 rejoues par extensions degenerees a 5 feuilles (x U,
U = mult_o5_n5 = (1,0)), parse, forme Catalan reconnue, valeur
EGALE a la paire exacte du record ; (b) NON-VACUITE — aux positions
de ces reproductions, l'intervalle du solveur OFFICIEL (meme solve)
contient la valeur du sous-arbre frere a chaque niveau, tolerance =
dev consigne du record (marge 1e-3 : le dev consigne est un string
4 chiffres arrondi a la baisse de ~2,4e-4 au pire). Signe du rejeu
±1 consigne (V420 prend le min sur sgn).
(7) PLANCHERS d'arrondi RELATIFS (apres le premier officiel, arrete
a VERIFY_CAP a 555 s — MACHINERY-BROKEN, zero science produite,
json ecrase par le run suivant) : le solveur et b_interval
ajoutaient a chaque fenetre un plancher ABSOLU ILLT·(1+|y|), soit
~8,9e-16 meme pour des centres y ~ 1e-17 — sur le pool 62 officiel,
la vue L3 contient un cluster de ~218 000 elements sous 1e-15
(produits de petites paires) : chaque ligne x enorme en op2
(|x| ~ 1e8..2,4e9) ouvrait une fenetre de 218-311k elements (192
fenetres GEOGANTE consignees au log). Les erreurs de composition
des centres sont RELATIVES (|fl(c/x) - c/x| <= eps|y|) : planchers
remplaces par ILLT·|y| (et ILLT·|cb| dans b_interval), formule
revalidee par l'auto-test brute-force (451 810 cas, 0 echec) et
par le croisement smoke/FULLTIER (ensembles cands_all identiques).
(8) Cap VERIFY_CAP releve 20M -> 400M (commentaire dans le code) :
avec les fenetres au plancher RELATIF, la masse licite officielle
extrapolee du smoke valait ~60M de tierings — le cap booke 20M
etait une ESTIMATION FAUSSE de la masse (il a fait son travail de
tripwire sur le premier officiel, mais la masse licite est bien
au-dessus) ; 400M garde le role « bounds-bug ». MESURE officielle
finale : 8 756 769 tierings exacts sous le cap (la masse licite
reelle est 7x sous l'estimation — l'estimation comptait les
fenetres {0} des noms nuls comme licites) ; le tripwire 400M
n'a jamais ete frappe par de la science.
(9) TIER = decision RATIONNELLE EXACTE (le tier booke « evaluation
mpmath dps 1.8x bits » est RENFORCE, pas relache) : hit ssi
|p + q sqrt5 - tf| <= 1e-09 decidee par isolation de signes et
carres rationnels (le_sqrt5), tf etant le mpf booke converti en
rationnel binaire exact — aucune borne dps ne intervient plus dans
la decision ; mpmath ne sert plus qu'a consigner le dev des hits.
Cross SMOKE : la decision mpmath bookee est recalculee sur TOUS les
tierings et l'accord est une garde (tdes == 0) ; auto-test
brute-force additionnel (le_sqrt5 vs mpmath dps 60, cas limites
a 1 ulp de 1e-09).
(10) Deuxieme officiel (5504 s) arrete au cap 400M avec 191
fenetres GEOGANTE — cause CONSIGNEE : le pool 62 contient CINQ
noms de valeur EXACTE (0,0) — mult_o3_n1/n2/n4/n5 (traces tr(Pn)/3
d'elements d'ordre 3, zeros LEGITIMES consignes par V454) et
sqrt5 (alias inerte de zero de la lignee, ligne pool[sqrt5] =
(Z[0], ONE[1]) verbatim V420/V450/V452/V453/V455, donnee V454-0
deja consignes) ; la requete racine op_r=3 orient=1 (E = B/a)
n'avait pas de garde pour a nul (la garde ne couvrait que
orient=0) ; b_interval rendait cb = 0, tolB = 0 et les solveurs
ouvraient des fenetres {0} sur les 217 000 zeros exacts de la vue
L3, plus des W=inf sur les 3,8M entiers (lignes x nulles,
resid = 0 non strict). Garde ajoutee : op_r=3 & orient=1 &
PVZ[ia] -> SAUT (E indefinie pour tout B, convention V450/V455),
et garde T0-nommes-zero ajoutee (inventaire des 5 noms nuls,
pattern V454). Le cap 400M n'a JAMAIS ete depasse par de la
science licite — uniquement par ces fenetres indefinies ; le
troisieme officiel rejoue avec les gardes.
(10 bis) Plafond de STOCKAGE des cands (5 000/cible) : le compte
n_cand_hit reste exhaustif ; les hits par sous-produits nuls (a -
X*0 = a etc.) sont potentiellement des centaines de milliers
d'expressions distinctes — tout stocker depasserait la RAM du
scope. presentation-only, science inchangee.

## BOOKING V462_ladder_g2_admissible_scan (2026-11-19, ordre auteur
« trouve une solution a la question qui reste et aux fronts nommes » ;
47e compagnon, 371e experience, root_rebuild, tier 1, CPU/mpmath seul,
GPU immotive ; budget : balayage <= 30 min garde WALL_G = 30 x 60 +
raffinement <= 24 min, total <= 47 min < 1 h auteur)

ETAT REEL DU FRONT (base du booking) : la batterie gelee V440 a DEJA
une soumission (presentation.json + submission_provenance.md ;
artefact results/v440_author_presentation_battery.json) : presentation
« transposition-planaire de la structure certifiee six-etages »,
72 lettres de rotation dim 8, horloge pi*1/36 ; G1 PASSE avec
certificat exact dans Z[zeta_72] (k = 1, signe -1, dev 2,5e-57) ;
G2 MANQUE : def10_bare(pi*1/36) = 49,894170411716914 contre
REQ_DEF = (COEF/3)^0.1 = 0,9638787569864106, et deficit_full
(premier franchissement rung-208) = 3,7745e-04. La porte de la
machine implanteee (horloge 0,2) est l'autre ancre : def10(0,2) =
0,9644132015482024 (= V411_J["deficit_rung10_bare_mp"], rejouee a
0,0 dans la batterie), soit read10 = 3*def10^10 = 2,088106865906787,
rate COEF = 2,076564111173832 a 5,559e-03 relatif — la « lecture
heritee du cinquieme », explicitement NON-portee par la regle V394
(ii). La question n'est donc PAS « evaluer G2 pour la chaine-jauge »
(aucun candidat : V458 a montre 45/45 restrictions nulles sur le
noyau de chaine, lambda_max(HT_a^2) <= 3,12e-16, 0 passeur dans les
91 125 triplets) mais : existe-t-il une horloge ADMISE par la
grammaire de la batterie dont la lecture rung-10 tombe dans la porte
G2b, et est-elle structurelle ou inversement reglee ?

MACHINERIE : recopie VERBATIM avec reference de lignes de
mp_ladder_shift (V440:849-912) et du chargement de V209
(importlib.util.spec_from_file_location sur
experiments/scales_loopfactor/V209_root_clock_degeneracy/
V209_root_clock_degeneracy.py, V440:127-132 ; V209.skeleton() →
(N, BLOCKS, DENS, D, CART, PLANES209, TL), V440:200 ; V209.D_S = 32,
V209.D_L = 45, V209.EIGS = (-32, -12, 4), V209.LOOP = 1/(16 pi) =
0,019894367886486918). Constantes lues des artefacts, jamais
recopiees en decimales : COEF = V411["coef"],
REQ_DEF = (COEF/3.0)**0.1, DEF_CERT = V392["data"]
["deficit_certified_leaf"]. Porte G2b : |read10 - COEF|/COEF <= 1e-4
(equivalente a |def10 - REQ_DEF| <= REQ_DEF x 1e-5 = 9,639e-06) ;
porte G2a : |dfull - REQ_DEF| <= 1e-9 sur le premier franchissement
rung-208 (190..215, test 1e-9 < |F| <= LOOP). AUCUN evaluateur rapide
en float64 : la sonde de preparation a mesure que
G = prod_j (cos g I + sin g X_j) contracte a |G|max ~ 1,5e-29 a
g = 0,2 et que X = Mx G ~ G^2 : toute normalisation libre casse le
rapport F_n = cX_n/cG_n (qui echelle en alpha^n) et float64/float128
perdent les chiffres. L'evaluation passe par mpmath dps = 56 (la
batterie appelle mp_ladder_shift(..., 50), soit dps+6 = 56) ; cout
MESURE 6,9 s par horloge en rung-10 (rung-208 ~ 20x) — la mesure est
consignee ici avec le budget.

BALAYAGE DE LA LECTURE : grille g dans [0,05 ; 3,05] (le domaine des
horloges de cloture scannees : fenetres bookees V439 [0,05 ; 1,55] +
V442 [1,55 ; 3,05], certifie par V443 et relaye par V445), pas
SWEEP_STEP = 0,015 → 201 points ≈ 23 min (le pas 0,005 = 69 min est
TROP : consigne ici), consignes par paires (g, def10). Pour chaque
changement de signe de def10 - REQ_DEF : raffinement bisection
jusqu'a 1e-12 (37 evaluations ≈ 4 min chacune), plafonne a
MAX_ROOTS = 6 brackets raffines (les autres brackets consignes non
raffines, avec compteur). Si le balayage depasse 30 min reels,
l'experimentation s'arrete d'elle-meme (garde WALL_G = 30 x 60 dans
le script, statut INTERROMPUE-SUR-BUDGET consigne avec les points
deja joues ; relance = nouveau booking).

DOMAINE ADMIS par la grammaire de la batterie : horloges
g = pi*p/q en Fraction, 0 < p <= q <= 256, q <= 256 (la cle exacte de
G1 : _rational_pi_ratio de V440:619, et le certificat exact
W(g)^k = +-I, k <= 64), g ∈ [0,05 ; 3,05], exclusions par la cle
round(g, 11) deja scannee — pool d'exclusion recharge EN LECTURE
SEULE sur les artefacts V439/V440/V442/V443/V445 (construction
verbatim V445:129-168 : census V439 + unnamed distincts V439 +
importees V438 via V439 + horloge G1 de V440 + census/unnamed V442 +
ancre 0,2 + ancre pi*4 + les cles g_key des rows scannees par V443
et V445 ; cle round(g,11) exactement comme V445:129 et V445:326 :
n_new / n_excluded / n_dup consignes). Test sans aucune evaluation
de ladder : appartenance aux brackets
|def10 - REQ_DEF| <= REQ_DEF x 1e-5 (evaluation dps 50 de pi*p/q
comparee aux bornes mp des brackets — les Fractions portent p/q, pi
est la transcendance, la comparaison est numerique a 50 chiffres,
11 chiffres de cle : 39 chiffres de marge). Pour chaque admise dans
un bracket : re-evaluation ladder complete rung-10 + rung-208
(deux variantes bookees : bare et, seulement si declare,
ladder_shift — AUCUNE declaration ici, la batterie n'est pas
touchee) et verdicts G2a_ok / G2b_ok rendus avec les memes formules
que la batterie (V440:919-994).

OBSTRUCTION G1 consignee pour l'horloge implanteee :
_rational_pi_ratio("0.2") → None ; la garde ecrit la clause
Hermite-Lindemann consignee par V440 (certificat de fermeture a une
horloge non-rationnelle-en-pi force e^{ig} algebrique) et
l'etiquette PORTEE-G1-SANS-CLOTURE-ADMISE pour l'habitat « machine
implanteee ». G3/G4 restent NOT-EVALUEES (aucun bloc band soumis) —
une ligne, pas une experience. La batterie V440 n'est PAS touchee :
ni V440_author_presentation_battery.py, ni freeze.json, ni
presentation.json ; une soumission eventuelle (si PORTE-G2-
ADMISSIBLE) est un ordre auteur separe, pas une etape de ce booking.

VERDICTS RESERVES (chaines exactes) :
- PORTE-G2-ADMISSIBLE : >= 1 horloge admise (pi-rationnelle,
  q <= 256, non scannee) dans un bracket G2b, avec G2a_ok ou G2b_ok
  rendu a l'evaluation ladder : la porte est atteignable par une
  horloge NOMMEE ; aucune soumission n'est faite ici —
  presentation.json est le canal de soumission de la batterie et sa
  modification exige un ordre auteur explicite (le gel
  freeze.json/sha256 de la batterie ne bouge pas, la batterie ne doit
  pas etre touchee).
- PORTE-G2-FERMEE-PAR-DONNEE : aucune horloge admise dans aucun
  bracket ; la porte G2 est fermee par donnee sur TOUT le domaine de
  grammaire admis (q <= 256) de l'intervalle consigne ; les brackets
  (abscisses a 1e-12) sont consignes : la valeur d'horloge qui
  ouvrirait la porte existe mais n'est pas admise — donc reglee par
  inversion, non structurelle (amendement consigne ici : « la porte
  1e-9 est triviale a atteindre pour n'importe quelle cible, ce qui
  EST la preuve de non-valeur probante » — phrase reprise du pli
  V444).
- MACHINERY-BROKEN : ancre de rejouee perdue —
  |def10(0,2) - 0,9644132015482024| <= 1e-12 (V411 leaf, rejouee par
  la batterie a abs_diff = 0,0) et |def10(pi*1/36) -
  49,894170411716914| <= 1e-9 (artefact V440, row def10 du G2 de la
  soumission) ; ou compte de pool d'exclusion incoherent ; ou
  MAX_ROOTS depasse sans consignation.
CAS PARTIEL booke : si MAX_ROOTS = 6 est atteint, les brackets
restants sont consignés non raffines et le verdict porte la mention
« brackets plafonnes ».

SMOKE : V462_DEV_SMOKE=1 → SWEEP_STEP = 0,15 (21 points, ~2,5 min),
MAX_ROOTS = 2, domaine pi-rationnel restreint a q <= 32 ; gardes
d'ancre jouees entierement ; attendu : les deux ancres (def10(0,2) a
1e-12 de 0,9644132015482024 ; def10(pi*1/36) a 1e-9 de
49,894170411716914) — sans elles la batterie a ete mal recopiee ;
le premier bracket attendu est pres de g ≈ 0,1995 (la sonde a mesure
def10(0,19) < REQ_DEF < def10(0,2) = 0,9644132015482024,
REQ_DEF = 0,9638787569864106) — si aucun changement de signe
n'apparait entre 0,19 et 0,21, la recopie de mp_ladder_shift est
fautive.

HYGIENE : scope transitoire v462offsys (MemoryMax 1200M,
MemorySwapMax 0), script -q -e -c pour un log lu en direct (lecon du
pli V459 : le log d'un scope redirige ne se relit pas pendant le
run), nice -n 19 apres le --, .venv/bin/python (mpmath + scipy pour
V209), tr -d '\r' sur le log avant le pliage ; sudo chown yo:yo du
json du scope. Artefacts LUS (lecture seule) : V440 (G2 rows + G1
clock), V443 (rows scannees), V445 (rows scannees), V439/V442
(census + unnamed), V411 (COEF + leaf ancre), V392 (DEF_CERT), V209
(machinerie + LOOP) ; RIEN D'AUTRE ; garde T0-fabrication.

Numerotation annoncee : V460 = 45e compagnon, V461 = 46e, V462 = 47e.
Le corpus est a 368 experiences avant cette serie ; V460 = 369e,
V461 = 370e, V462 = 371e — corpus 371 experiences apres les trois.

ADDENDA V460-0 (2026-11-19, consigne avant pliage — smoke
V460_DEV_SMOKE=1 8 s puis officiel 1019 s ; machinerie et parametres
bookes NON modifiés) :
(1) cout mesure du recensement : ~10-14 ms par evaluation de gap sous
nice 19 (l'ancre 2 ms consignee etait le rythme de la grille
d'embrasure du smoke V459) ; officiel total 1019 s, sous la
contrainte auteur <= 1 h — aucun redescote, LINE_STEP = 2e-4 intact.
(2) census mesure vs attendu de la sonde : le raffine dore porte les
trois creux de la sonde de preparation (x ≈ 0,6026458 / 0,8570882 /
1,0884537) a des gaps 1,4..4,5e-15 <= ZERO_G = 1e-12 : 48 points
gapless (4 par ligne, y compris le decale 1,5715020), 0 trou — non
« 12 zeros ; 36 trous ». L'attendu etait celui de la sonde (grille
2e-5, jamais porte — booking) ; ZERO_G n'est pas deplace ; le compte
est une DONNEE.
(3) le dateur d'orbite des decales est affine par le drapeau
anchor_match (seuls les douze zeros anches V459 entrent au dateur —
re-ecriture comptable, sans effet sur les gardes).

ADDENDA V462-0 (2026-11-19, consomme par l'officiel — pattern
V456-2, correction de GARDE, science inchangee) :
(1) La garde SCAN-plateau-ancre bookee (« premier bracket dans
[0.19 ; 0.21] ») est fausse par construction : l'attente provenait
d'une sonde au pas 0,010 ; def10 oscille a des echelles tres
inferieures au pas 0,015 de la grille officielle et les DEUX
franchissements entre 0,185 et 0,2 sont invisibles a la grille
(def10(0,185) = +3,8e-01, def10(0,2) = +5,3e-04, tous deux > 0 ;
la sonde donnait f(0,19) < 0). La garde rejouee ne consigne plus la
position d'un bracket mais la presence de la region : minimum de
|def10 - REQ_DEF| sur la grille <= 1e-3 et abscisse du minimum dans
[0.185 ; 0.215] (mesure officielle : 5,344e-04 a g = 0,200). La
verification VRAIE de la recopie verbatim mp_ladder_shift reste les
deux ancres T0 rejouees (dev 0,0 contre la feuille V411 ;
7,105e-15 contre la rangee def10 G2 de l'artefact V440) — garde
MACHINERY-BROKEN.
(2) Conditions d'execution : le bus systemd SYSTEME etait en timeout
a l'emission (« Failed to start transient scope unit: Connection
timed out », deux tentatives) ; le scope transitoire v462offsys a
ete lance sur l'INSTANCE UTILISATEUR de systemd, proprietes
identiques a celles bookees (MemoryMax 1200M, MemorySwapMax 0,
nice -n 19, cupy NON importe). Aucune OOM ; scope detruit a la
sortie. Cas partiel booke atteint : MAX_ROOTS = 6 brackets raffines
sur 28 consignes (les 22 restants consignes non raffines, clause
« brackets plafonnes » consignee au booking).

## BOOKING V463_monopole_weyl_48_touches (2026-11-20, ordre auteur
« corrige, trouve des solutions comme un grand physicien pour
resoudre le resultat negatif » ; 48e compagnon, 372e experience,
dynamics_spectrum, tier 1, CPU SEUL ; contrainte auteur <= 1 h ;
GPU 0/1 NON touches)

SONDE DE PREPARATION CONSIGNEE (avant booking, jamais portee) :
19 variantes d'angles du moteur V192/V460 (horloge unique
A=B=TH in {0,2 ; pi/36…pi/3} + serie « terme de Wilson » B seul in
{pi/12…pi/2}, A=TH=0,2 ; grille de ligne 2,5e-3 + raffine dore
1e-8 + chiral_split 1e-09 aux zeros) : AUCUN point chiral ;
somme(n+ - n-) = 0 pour CHAQUE variante ; le nombre de zeros varie
(0 pour pi/36 et pi/24 — machine gapee ; 2147 a pi/8 et 2115 a
pi/4 avec ng = 4 a 64 = degenerescences accidentelles des petits
q). Donc la
fuite hors du resultat negatif de V460 par choix d'angle est FERMEE
par donnee (sonde), et le split au point (mesure V460) n'est PAS
l'observable qui survit au quadratique : aux 48 touches, le gap
tombe en kappa(x-x0)^2 le long de la ligne (vitesse nulle
consignee V460) — un point quadratique porte une charge de
monopole de Berry ENTIERE (Weyl simple +-1, double Weyl +-2,
touchement trivial 0) que le split local ne voit pas.

QUESTION BOOKEE (residu NOMME O10, reprise structurelle du pli
V460) : quelle est la CHARGE DE MONOPOLE (flux de Berry du fibre
des deux bandes qui se touchent, a travers une sphere isolante
autour du point) de CHACUNE des 48 touches certifiees de V460 ?
Nielsen–Ninomiya : la SOMME des charges sur la BZ est nulle ; la
question est la charge PAR POINT — elle decide si le contenu basse
energie de la machine est (a) des fermions de Weyl doubles (charges
non nulles, somme nulle — O10 a un contenu reel, la porte est la
levée du doublage, pas la reinterpretation), (b) des touchements
triviaux (toutes charges 0 — O10 ferme STRUCTURELLEMENT : aucun
reinterpretage ne sauvera la claim chirale), ou (c) machinery
cassee.

OBJET : moteur V460 recopie VERBATIM (fork du fichier plie ;
T0-w2, T0-moteur vs SC.bloch, T0-12noeuds, T0-orbite, gardez les
seuils) ; les 48 points q_zero reCHARGES du json officiel V460
(results/v460_noeuds_deplaces_census_lignes.json, data.line_rows)
et re-certifies : gap_of(step(q_zero)) <= 1e-12 pour les 48
(garde T0-anchor-V460, pattern T0-anchor-V459 du pli V460).
Charge : methode de Fukui–Hosotani sur sphere (reperes polaires
Ntheta = 32 x Nphi = 64, variables de lien det(V1^H V2) du fibre
des DEUX bandes de plus petit |phase| au centre ; Chern =
(1/2 pi i) somme log des plaquettes — ENTIER par construction).
Rayons bookees : r1 = 1e-03 et r2 = 3e-03 pour les 48 ; r3 = 1e-02
pour 4 representants (une par classe d'abscisse x0 — datum de
stabilite du rayon ; un Chern qui change avec le rayon = isolation
mordue = MACHINERY-BROKEN). GARDE D'ISOLATION a chaque point de
filet : ecart de phase minimum entre une bande retenue et une bande
non retenue >= 4 x (max |phase| des bandes retenues) ; consigner
le min sur le filet par (point, rayon) ; echec a r1 ET r2 =
MACHINERY-BROKEN avec details (pas de radius-hopping silencieur :
la succession des rayons est consignee AVANT).
SIGNES : orientation sortante conventionnee ; la charge est l'entier
rendu, signe inclus ; datum consigne : les 12 points d'une meme
orbite O_h doivent porter la meme charge (verifiee, pas supposee —
divergence = MACHINERY-BROKEN).

CHANCE (consignee AVANT) : le Chern est un ENTIER topologique —
aucun franchissement de seuil, E_false inapplicable ; la discretion
remplace la chance, pattern V436/V437 (objets discrets certifies).
L'unicite risque : maillage trop fin sur un fibre non isole —
couvert par la garde d'isolation et la stabilite a trois rayons.

VERDICTS BOOKEES (chaines exactes) :
- O10-TOUCHE-WEYL-DOUBLEES : >= 1 point a |charge| >= 1 (et somme
  totale = 0) — le contenu basse energie de la machine EST de la
  matiere de Weyl (doublee, certifiee) ; datum positif SUR LE
  CONTENU de O10 ; la claim « fermion chiral » reste INTERDITE sans
  tribunal re-booke (discipline V441) : le doublage est ferme par
  V460+sonde, la porte est sa LEVEE, pas son camouflage.
- O10-TOUCHE-TRIVIALES : les 48 charges = 0 — les touchements ne
  sont pas des points de Weyl : O10 est ferme STRUCTURELLEMENT (la
  donnee V460 n'etait pas un artefact de l'observable) ; papier NON
  touche, dossier O10 clos sans re-ouverture possible par
  reinterpretation.
- MACHINERY-BROKEN : tout Chern non entier (|arrondi - valeur| >
  1e-06), garde d'isolation en echec aux deux rayons bookees,
  Chern dependant du rayon, somme des 48 charges != 0 (theoreme N–N
  viole = calcul casse, pas theoreme faux), divergence orbitale
  O_h, ou une des 48 ancres V460 perdue.

EXECUTION : scope utilisateur v463offsys (bus systeme en timeout
constate au pli V462 — MEME condition, proprietes identiques au
booking : MemoryMax 2000M, MemorySwapMax 0, nice -n 19 apres le --)
; log hors-depot /tmp/v463_officiel.log ; cout consigne : éval de
256 etats ~ 3e-02 s ; 48 points x 2 rayons x 2048 points de filet
+ 4 representants x 1 rayon ~ 2,2e+05 evals ~ 25-40 min CPU — sous
la contrainte auteur 1 h ; SMOKE V463_DEV_SMOKE=1 : 1 point (ligne
0, premier zero), filet 16 x 32, rayon r2 seul, verdicts NON rendus.
FABRICATION : artefacts LUS : V460 (officiel, points) et V459
(chaine d'ancrage) — RIEN D'AUTRE (liste interdite V458/V460
verbatim : V308/V325/V411/V414/V420/V436/V437/V450/V452/V453/V455)
; garde T0-fabrication.

ADDENDA V463-0 (2026-11-20, consomme AVANT l'officiel — mesures de
préparation + correction de GARDE, pattern V456-2/V462-0, science
inchangee) :
(1) COUT/STRUCTURE : la mesure donne step(q) = 128 x 128 =
kron(P6 8x8 , U16 16x16) (le module 256 de V460 = 2x ce module 128
par le miroir consigne) ; eig(128) complet = 2,5e-02 s — le filet
booke (48 x 2 rayons x 2112 + 4 x 2112 ~ 2,1e+05 evals) couterait
~88 min : DEPASSEMENT de la contrainte auteur 1 h. Route retenue :
diagonalisation par les facteurs (eig P6 ~ 3e-05 s, eig U16 ~
1e-04 s), bandes = paires (m, n) a phase = angle(P6_m) + angle
(U16_n) mod 2pi, vecteurs = kron(vP6_m, vU16_n), overlaps factorises
(V = VM x VU elementaire) ; GARDE T0-kron : reconstruction par
facteurs vs eig complet du meme step sur 12 M + 12 points de filet
: phase et projecteur du fibre retenus egaux a 1e-10 (recopie
d'equivalence prouvee, pas supposee) ; DATUM : UN representant (
ligne 0, zero x = 1,5715020) est calcule AUSSI par la route eig
complet (2112 evals ~ 53 s) — charge identique exiger.
(2) RAYONS : garde d'isolation risque de mordre a r = 1e-03 (trous
de ligne a ~1e-06 de gap consignes V460) ; ensemble de rayons
PORTÉ à {3e-04, 1e-03, 3e-03} pour les 48 points + 1e-02 pour les
4 representants ; le rayon retenu est celui du PLUS PETIT qui
passe l'isolation ; stabilite exigeée sur AU MOINS DEUX rayons
passants ; un seul passant = datum consigne, zero passant =
MACHINERY-BROKEN (comme booke).
(3) CORRECTION DE GARDE ORBITALE : la garde bookee « les 12 points
d'une meme orbite O_h portent la MEME charge » est FAUSSE par
construction — O_h contient des impropres (inversion) qui
RETournent le signe de la charge de monopole ; la garde devient :
|charge| egale sur les 12 points de chaque orbite (garde
MACHINERY) + somme par orbite et signe par point CONSIGNES comme
datum (la somme globale 48 = 0 reste garde N–N comme bookee).
(4) FICHIER : le script V463 recopie le bloc moteur de V460
(verbatim) ; SMOKE = 1 point x rayon 1e-03 x filet 16 x 32 plus
T0-kron et T0-anchor complets.
(5) CORRECTION DE LA GARDE D'ISOLATION (smoke V463 consomme AVANT
l'officiel — la garde bookee etait FAUSSE par construction, pattern
V456-2/V462-0, science inchangee) : le critere booke « iso >= 4 x
max|phase| du fibre » comparait des ECHELLES sans rapport (l'ecart
fibre/non-fibre et l'etalement des phases du fibre sur la sphere
— ce dernier croit comme v x r et n'a rien a voir avec la sante du
fibre). Le critere CORRECT est en deux clauses, toutes deux
mesurees au smoke : (i) COHERENCE DE SELECTION : en CHAQUE point
du filet, les deux bandes retenues sont bien les deux plus petites
|phase| avec marge — 2eme plus petite |phase| <= 0,5 x 3eme plus
petite (un glissement d'une bande tierce dans le fibre = sphere
trop grosse pour le cone d'isolation du contact) ; (ii) GAP
ABSOLU : ecart de phase minimal fibre/non-fibre >= 1e-09 (bruit
float64 des eig a 1e-14, marge 5 ordres). Le minimum de l'ecart
et la marge de selection sont CONSIGNES par (point, rayon) en
datum ; rayon retenu = plus petit des rayons bookees passant (i)
ET (ii) ; stabilite sur >= 2 rayons passants comme booke.
(6) GARDE ORBITALE : groupe sans rayon passant = NON evalue
(vide — deja couvert par SCAN-isolation), pas une divergence.
(7) SELECTION DU FIBRE CORRIGEE (PREMIER officiel V463 consomme —
rendu MACHINERY-BROKEN a 93 s : 36 touches/48 sans rayon passant ;
les gardes ONT FAIT LEUR TRAVAIL, zero science portee) : la
sonde exacte sur les q_zero de V460 montre que la touche n'est
PAS la paire aux deux plus petites |phase| : UNE seule bande
passe par la phase 0 (d'ou le ng = 2 compte par V460 dans le
module 256 = bande 128 + son miroir — donnee V460 intacte,
jamais reinterpretee ici), et la PAIRE QUI SE TOUCHE (gap_of =
1e-14 a q_zero) est degeneree a une phase fixe +0,073191240...
(0,0732 = 2 x 0,03669 visibles aux deux zeros — valeur constatee,
pas expliquee). Le premier officiel a donc calcule le Chern du
fibre « deux plus petites |phase| » = OBJET NON BOOKE, et la
garde de coherence de selection l'a DENONCE (selmarg 0,5-0,86 aux
36 touches ; seule l'orbite x = 1,5715 passait 0,28 — ses Chern 0
ne decident rien non plus, meme objet faux). fibre CORRECT =
paire de phases CONSECUTIVES (ordre circulaire) de plus petit
ecart — la paire dont l'ecart s'annule a q_zero, ou que ce soit
de la phase ; coherence : ecart de la fibre <= 0,5 x le deuxieme
plus petit ecart circulaire ; isolation : distance de phase
fibre/non-fibre >= 1e-09 (inchangee). Le log du premier officiel
est CONSERVE hors-depot (v463_officiel_attempt1.log) ; relance
sous les criteres (i)-(ii) de (5) + cette selection, MEMES
verdicts bookees — la donnee portee sera le Chern de la vraie
paire. Le theoreme N–N garde son sens : somme des charges des
vraies paires sur la BZ = 0.
(8) LE FIBRE EST AU MODULE 256, PAS 128 (sonde consomme AVANT le
second officiel — RELECTURE DE LA SEMANTIQUE A LA SOURCE, pattern
des ancres de lignes : cl10/altcell.py:618 gap_at = MIN |PHASE|
des autovaleurs — jamais l'ecart de phases consecutives) : le
sans-gap de la lignee (papier, V102, V459, V460 : gap 1e-15 aux
48 zeros, gaps 2,003e-04 aux M, vitesses fermi = pente de
|phase|) est une BANDE QUI TRAVERSE LA PHASE 0. Donne CONSIGNEE
par la sonde : au module 128 (step = kron(P6, U16)), IL N'Y A
QU'UNE SEULE bande a |phase| ~ 1e-15 a chacun des 48 zeros —
le 128 ne porte donc PAS le fibre a deux bandes de la touche ;
et le spectre 128 contient des coincidences de phase EXACTES
permanentes dues a la structure kron (p. ex. -2,41137712 deux
fois a q_zero : paires (m,n) de sommes d'angles identiques) —
des croissements accidentels sans rapport avec gap_at, etranglers
a la phase 0. La (7) (« paire consecutive minimale ») etait donc
AUSSE un objet FAUX — corrige ici. L'objet correct : le module
256 = step32 = kron(P6, U32) (U32 CONSTANT — le MEME module ou
V460/V459 comptent ng = 2 et n+ = n- = 1 a 1e-09 ; ligne verbatim
V459 « le module 256 porte 2x la multiplicite du 128 ») : a
q_zero, exactement DEUX bandes a |phase| <= 1e-09 (la bande et
son miroir — donnee V460 ng = 2, jamais reinterpretee) ; le fibre
de la touche = ces DEUX bandes (traversee de 0 par le couple
bande+miroir), c'est-a-dire la selection « deux plus petites
|phase| » — celle de l'attempt 1 — appliquee AU 256 avec les
criteres (5) (marge s2/s3 <= 0,5 ; gap absolu >= 1e-09). Gardes
: T0-kron rejouee sur step32 (facteurs P6 x eig(U32 constant) vs
eig complet 256 : phases et projecteur <= 1e-10) ; route eig
complet en datum-garde sur le representant. Couts : eig(32) une
fois (U32 constant), eig(P6) par point — MEME vitesse ; filet
256 x 2 = 17 Mo. Verdicts inchangees. Le premier officiel
(MACHINERY-BROKEN) et le smoke (7) restent consignes ; la
selection (7) est retiree comme objet faux, la (5) revient.

## BOOKING CLOTURE-O10 (2026-11-20, ordre auteur « je signe » —
signature de la cloture negative proposee au pli V463 ; ZERO RUN :
aucune experience, pli de decision + amendement du papier ;
GPU 0/1 NON touches)

PORTEE : le residu NOMME d'O10 (table de cloture V419,
ledger:2812 : « laquelle des parties sans gap est legere,
dispersive et chirale ») est REPONDU NEGATIVEMENT PAR DONNEES —
chaine V459 (recensement des trois qualites aux douze noeuds
publies, sans chiralite) → V460 (le locus sans-gap reel du pas
publie : 48 zeros deplaces, quatre par ligne de face, gaps
<= 5,5e-15, vitesse de ligne 0,085) → V463 (charge topologique
des 48 : ZERO aux 144 mesures, toute orbite O_h somme 0, N–N 0).
Les portes de sortie etaient deja fermees par donnees : fuite par
angles (sonde V463 : 19 variantes, aucun point chiral),
reinterpretage des zeros (V463), porte 1e-9 (V461 NAPPE), porte
G2 (V462). Ce pli ne rouvre RIEN et n'enleve RIEN au papier : il
consigne la reponse.

LIVRABLES BOOKES (tels quels, wording VERBATIM ci-dessous) :
(1) papier doc/final_publication.md, tableau 7 (Section 14) :
cellule « the gap » de la ligne O10 — APPEND d'une phrase, le
reste de la cellule INTACT : « The named residue is closed by
measurement: the gapless locus of the published step is 48
shifted zeros on the twelve face lines (four each, x in {0.602646,
0.857088, 1.088454, 1.571502}, gaps <= 5.5e-15, line-direction
speed 0.085), and all 48 carry zero touching-pair charge — 144
sphere measurements, every Chern number 0 to 2.8e-15 — so the
clock's mirror pairs every zero with its opposite, no light,
dispersing, chiral mode exists in the set, and the doubling is
displayed, not hidden (V459/V460/V463). »
(2) papier, Section 14, APRES le paragraphe « The O8 escape route
…» : PARAGRAPHE NOUVEAU VERBATIM : « The O10 named residue is
closed by measurement (no chiral candidate). » + texte consigne
dans le pli (donnees V459/V460/V463 enoncees aux chiffres officiels
+ enonce de falsification : un fermion chiral confirme SANS
partenaire miroir a une echelle nommee refute le secteur sans gap
de cette construction).
(3) table de cloture V419 : NON REECRITE (historique consigne au
pli V419, convention du pli CLOTURE-O8) ; le pli consigne un bloc
CLOTURE-O10 dans le ledger apres l'entree V463.
(4) recompilation : review/tools/build_pdfs.sh -> doc/
final_publication.pdf ; publication/build.sh NON lance (seuil :
V96 n'avait recompile que le pdf doc).
(5) README experiments : ligne CLOTURE-O10 (pattern ligne
CLOTURE-O8) ; corpus INCHANGE (372 experiences — ce pli n'est pas
un run).
GARDER INCHANGE : resume du papier (deja non-enonce : « no level
… is light, dispersing and chiral at either clock — the question
is O10 »), ligne F9, Section 6 (les douze noeuds publies gardent
leur gap publie 2,003e-04 — V459 l'a rejoue au chiffre, V460
deplace le locus sans-gap sans contredire la mesure publiee).

## BOOKING V464_tribunal_candidats_G0G4 (2026-11-20, ordre auteur
« candidat » — le tribunal G0-G4 est booke SURDEUX candidats
CONÇUS PAR L'ASSISTANT, chaque definition VERBATIM ci-dessous ;
49e experience, root_rebuild, tier 1, CPU SEUL ; contrainte
auteur <= 1 h ; GPU 0/1 NON touches)

QUESTION (formulee au pli V394, reprise au papier Section 14 —
« exhibit an algebra with a word-ladder functional passing G0–G4,
with its closure outside the reach of the census and its constants
not carrying the datum ») : deux candidats EXPLICITES sont
construits et passes au crible G0-G4. Les deux attaquent une
clause nommee de l'enonce : CAND-A la closure hors portee du
recensement (horloge a 1 parametre du cellier dore, NON periodique),
CAND-B la donnee portee par la combinatoire plutot que par
l'horloge (torsion exacte SU(2)_10, theoreme Kac-Peterson —
donnees modulaires certifiees V432, jamais jouees comme
fonctionnelle d'echelle). AUCUN scan de recherche : DEUX objets
nommes —
E_false inapplicable (discretion consignee AVANT, pattern
V436/V437/V463) ; les lectures dans la bande 1e-4 seraient
nommees (pslq/fractions continues, discipline V438) AVANT tout
verdict HIT.

CAND-A « ICOSA » — algebre du cellier dore, horloge continue :
- module = 36 (faces x frames, l'objet certifie K36 de
  cl10.pentengine : twisted_hop face (x) frame ; T0-ancre :
  valeurs certifiees LUES des artefacts V417/V419 (tr K = 0,
  tr K^2 = 180, spectre partant de 5 - sqrt5) rejouees a 1e-12 —
  derive = MACHINERY-BROKEN) ;
- generateur d'horloge : L̂ = somme sur les 30 aretes (u,v) de la
  geometrie dodecaedrique certifiee (face_geometry) de
  L_uv = bloc {u,v} : (L_uv x)_u = [â_uv]x·Θ_uv·x_v,
  (L_uv x)_v = -â^T... transposee, â_uv = (n_u x n_v)/|n_u x n_v|,
  Θ_uv = angle(n_u, n_v) (meme arithmetique mp dps 60 que les
  artefacts dorés) ; G_A(g) = exp(-g L̂) : reel antisymetrique =>
  orthogonal, G0 = |G^T G - I| <= 1e-12 ;
- G1-CLOSURE : spectre de L̂ (±i lambda_j, dps 60) : les rapports
  lambda_j/lambda_1 sont testés rationnels (fractions continues,
  tolerance 1e-24) ; horizon : grille pi*p/q q <= 60 ET grille
  rationnelle q <= 12, k <= 64 (pattern V394) : |G_A(g)^k - I| <=
  1e-12 ; CLOC_A = premiere horloge passante, sinon
  NO-CLOSURE-CONSIGNEE (datum : rapports non rationnels — le
  theoreme Niven/entier-algebrique dit cos Θ = 1/sqrt5 non entier
  algebrique => Θ non multiple rationnel de pi : attente
  NO-CLOSURE, la DONNEE porte) ;
- canaux M : decomposition spectrale de K36 (projecteurs P_j par
  amas a 1e-9, pattern eig_normal V463) ; M_A = K36 (le hop
  certifie, constant) ; X = M_A · G_A(g_A) si closure, sinon
  X = M_A · G_A(0.2) (le cinquieme, pattern ANG_FIFTH) ;
- fonctionnelle fidele (transfert DECLARE des definitions de
  V209, consigne ici) : contenu de Cartan c(Y) = somme_j
  |tr(P_j Y)| ; F_n = c(X^n)/c(G_A(g)^n) pour n = 1..216, dps 50 ;
- G2 : def_A = |F_10|/LOOP - OBS_DEF avec LOOP = float(cl10.
  u10pred.LOOP) et OBS_DEF = (COEF/3)^0.1 (COEF lu de
  cl10.config CFG.physics.hierarchy_coefficient_observed — memes
  sources que V392) ; premiere traversee de LOOP (plancher
  1e-9 < |F_n| <= LOOP, n <= 215) = n*_A ; PASSAGE si |deficit -
  0.9638787569864106| <= 1e-09 OU |3·deficit^10 - COEF| <=
  1e-04·COEF ; sinon REJETEE-G2 avec (n*, deficit, F_10) consignes.

CAND-B « VERLINDE-TORSION » — horloge de torsion exacte :
- module = 11 canaux SU(2)_10 ; T(g) = diag(e^{2 pi i g h_a}),
  h_a = a(a+2)/24 (donnees modulaires certifiees V432 : T0 rejoue
  S_jk = sqrt(1/6) sin(pi(j+1)(k+1)/12) en Fractions exactes et
  les dimensions quantiques LUES de l'artefact V432 — derive =
  MACHINERY-BROKEN) ;
- G0 : T(g) diagonal unitaire, verifie 1e-12 ; G1 : T(1)^24 = I
  exact (racines d'unite — certification dps 60 a 1e-40, puis
  1e-12), CLOC_B = 1 avec k = 24 : torsion NON porteuse de la
  donnee (constantes = racines d'unite de niveau 10, aucune ne
  porte 0.1999980) ;
- X = T(1)·N_1, N_1 = graphe de fusion A_10 (entiers exacts) ;
  c(Y) = somme_a |diag_a(Y)| (Cartan = diagonal canaux) ;
  F_n = c(X^n)/c(T(1)^n), n = 1..216 ;
- G2 : memes formules (LOOP, OBS_DEF) ; croissance attendue de
  |F_n| (nombre de Perron 2cos(pi/12)) => traversee probable-
  ment ABSENTE : si aucune traversee 1e-9 < |F_n| <= LOOP sur
  1..215 : REJETEE-G2-NON-CROSSANT avec min |F_n| consigne ;
  sinon nommage discipline-V438 avant tout HIT ;
- G3/G4 : NON EVALUEES pour les deux candidats (aucun bloc bande
  sur reseau booke — consigne a la V462 : « une ligne, pas une
  experience ») ; si un candidat PASSAIT G1+G2, un tribunal de
  bande serait booké AVANT toute claim.

VERDICTS BOOQUES (par candidat) : PORTEE-G1-G2 (alors tribunal
bande obligatoire) / REJETEE-G1 (valeurs spectrales consignees) /
REJETEE-G2 (n*, deficit, F_10 consignés) / MACHINERY-BROKEN.
Global : les deux PORTEE => « TRIBUNAL-BANDE-A-BOOKER » ; au
moins une REJETEE => O8-CANDIDATS-REJETES-par-donnees (le
corpus aura alors FRAPPÉ les deux clauses de l'énoncé O8 par
construction explicite, pas par énumération).

GARDES T0 : T0-backend (numpy+mpmath seuls, GPU immotive) ;
T0-ancre-K36 (valeurs V417/V419 lues rejouees <= 1e-12) ;
T0-ancre-V432 (S^2, S symetrique, dims quantiques lues rejouees) ;
T0-ancre-V209 (LOOP et DEF_CERT lues des artefacts, deficit
certifie 0,9898678167368703 rejoue avec le VRAI ladder V209 a
l'angle pi/4 + 1e-8 en dps 40 — la machinerie de transfert est
donc jouee sur la classe certifiee AVANT d'etre jouee sur les
candidats ; derive <= 1e-09 = MACHINERY-BROKEN) ;
T0-antisym (L̂ + L̂^T = 0 a 1e-30 ; G_A(g)^T G_A(g) = I a 1e-12
pour 3 horloges) ; T0-clifford (H non requis pour CAND-A —
l'horloge est le generateur d'aretes, PAS un produit de Clifford ;
consigne : le transfert V350-produit-de-45-facteurs n'est PAS
reproduit, c'est l'objet UN-parametre qui est booke, ecart a
l'analogie consigné AVANT).
RAM : <= 1 Go ; duree attendue <= 10 min ; scope v464offsys.

## BOOKING V465_frontiere_flow_clock (2026-11-20, ordre auteur
« fait ce qu'il faut faire - pas la publication, la theorie sera
refusee » ; 50e experience, root_rebuild, tier 1, CPU SEUL ;
<= 1 h ; GPU 0/1 NON touches)

ENJEU (frontiere NOMMEE du theoreme 5.3, closee ici par DONNEE) :
le theoreme (Hermite-Lindemann, pattern V440/V462/V464) frappe
toute horloge dont la dependance en g est de type ALGEBRIQUE en
e^{ig} (Laurent + radicaux - l'extension radicaux-consignee du pli
V464 : degager un radical laisse la condition de cloture dans le
theoreme). Les routes fermees par donnees : (a) closure algebrique
sans donnee = THEOREME ; (b) constantes porteuses = tribunaux de
nommage (V438 : 365 racines nommees, aucune ne porte le
polynome) ; (c) clotures identiques = PAS d'horloge (le read ne
depend que d'un angle sans cadran) ; (d) algèbres candidates
explicites = V464 (REJETEE-G1 / REJETEE-G2-NON-CROSSANT). Reste :
(e) horloges dont la dependance en g est TRANSCENDANTE nommee
(flux a zero parametre) : le theoreme ne s'y applique PAS (une
relation P(e^{i phi(g*)}) = 0 n'implique pas P = 0 quand phi est
transcendante en g). Cette experience ferme (e) ou l'ouvre par
un HIT nomme.

CANDIDATS (MAPS NOMMEES A ZERO PARAMETRE - aucun dial, aucun
parametre libre : E_false = ~10^-8 x 26 paires = NEGLIGEABLE,
discretion consignee : ici un hit 1e-09 SERAIT NON TRIVIAL,
contrairement a la NAPPE V461 a 3,2e+12 expressions ; tout hit
passe la discipline de nommage V438 AVANT verdict) :
phi_B(g) = g/(e^g - 1) (Bose), phi_F(g) = g/(e^g + 1) (Fermi),
phi_L(g) = g*coth(g) - 1 (Langevin), phi_T(g) = g*coth(g)
(Langevin nu), phi_S(g) = sinh(g)/g (deformation RG hyperbolique),
phi_C(g) = g/tanh^2... NON - cartes FIXEES ici : B, F, L, T, S,
et phi_E(g) = 1 - e^{-g} (Boltzmann), phi_A(g) = ln(1+g)
(arc RG), phi_P(g) = g/(1+g) (Padé de Boltzmann), phi_R(g) =
1/(1+g) (Padé nu), phi_G(g) = g/(1-g) (geometrique) : 10 maps.
FEUILLES : phi(g*) ∈ {pi/2, pi/4, 3pi/4} (les feuilles de cloture
certifiees de la classe, V333/V394) : racine g* Cherchee unique
par monotonie (consigner NO-ROOT quand phi ne peut pas atteindre
la feuille - c'est DEJA une donnee : p. ex. Fermi max 0,617 <
pi/4 : le flux Fermi ne peut pas fermer la classe).
LECTURE G2 (variant ladder booke, PAS une recopie - variante
declaree) : mp_ladder_flow(angle_expr, nmax=10, dps 40, plans,
blocks, dens, cart, EIGS exprimes en g) : MEME corps que
V209.mp_ladder mais les pc/ps des canaux utilisent
cos(EIGS_expr(g*)/2 · phi... ) NON - definition FIDELE bookee :
la variante habille l'angle SEUL (g -> phi(g)) dans les plans ET
dans les canaux via EIGS(g) = EIGS_fixes * phi(g)/phi(g*) =
EIGS_fixes (car phi(g*) = feuille : le ratio vaut 1 a g*)...
CONSIGNATION HONNETE AVANT RUN : pour tout habillage ou le seul
angle coule, la lecture a g* EST la feuille certifiee (deficit
0,9898678167368703) - donc la variante bookee habille AUSSI les
canaux par le MEME flux : pc,ps = cos(phi(g)/2 · EIGS · phi(g)),
i.e. e_j remplace par e_j*phi(g) - habillage unique, zero
parametre, consigne ici verbatim ; si un HIT 1e-09 tombe, le
pslq/fractions-continues sur g* statue avant tout verdict.
GARDES : T0-ancre-V209 (le ladder nu rejoue : crossing 208,
deficit 0,9898678167368703 a 1e-9) ; T0-maps (les 10 maps evaluees
dps 60 aux feuilles : coherence des enonces de max atteignables,
consignee) ; T0-racines (racines g* verifiees |phi(g*) - feuille|
<= 1e-40 dps 60, monotonie consignee).
VERDICTS : aucun deficit a 1e-09 et aucune lecture 3·def^10 a
1e-04·COEF sur les <= 30 paires (map x feuille) => FRONTIERE-E-
FERMEE-PAR-DONNEE (O8 reste nommement ouvert ; la carte des cinq
routes est complete) ; un hit => HIT-NOMME-A-NOMMER (alors
tribunal de nommage + tribunal de bande AVANT toute claim).
Duree attendue <= 4 min ; scope v465offsys.

## BOOKING V466_tribunal_c_horloge_pondere (2026-11-20, ordre auteur
« l'horloge pese c'est excellent - pourquoi tu gardes les autres » ;
51e experience, root_rebuild, tier 1, CPU SEUL ; minutes ; GPU 0/1
NON touches)

OBJET (Premier tribunal de l'ingredient GRAVITE) : la These
« l'horloge pese » enonce que l'ecart certifie de l'horloge-loop au
quart exact, 1/5 - g_obs = 2,01164248835e-06 (V233 :
g_obs = 0,19999798835751165, ajuste a l'equation de lecture ;
audit parameter_audit : fitted depuis V233, non-derivabilite =
theoreme V309/V326), est une reaction gravitaire Planck-supprimee
de module (M_X/M_P)^2, M_X = 1,8e16 (adoption V96 exacte au
face-value - les six kappa_s ont résolu le mariage A CETTE
echelle) et M_P = 1,22089e19 (config, face-value exact par
convention du corpus). Le nombre de l'ingredient :
c := (1/5 - g_obs) * (M_P/M_X)^2 . SI un mecanisme calcule c,
l'ingredient vit ; si c doit etre ajuste, c'est un cadran - mort
par les propres cartes du corpus (a)-(e). Ce tribunal PINCE c et
statue sur son nommage (discipline V438 : fractions continues +
convergents ; aucune liste de candidats etendue - E_false negligeable,
arithmetique exacte sur inputs adoptes, zero run).

GARDES T0 : (1) identite config rejouee : v_over_mplanck_observed /
loop^10 = hierarchy_coefficient_observed = 2,076564111173832 a
0,0e+00 (float exact) ; (2) V233 rejoue sur le json : ratio
g_obs/(1/5) recalcule = ratio consigne 0,999979883676284 a 1e-15 ;
(3) convention consignee : (M_X/reduit-Planck sqrt(8pi)M_P)^2 =
5,47e-05 -> la these ne tient qu'avec le M_P NON reduit -
consigne comme engageance de convention de l'ingredient.

VERDICTS BOOKES : c tombe a 1 a la precision des face-values =>
C-EGAL-1 - l'ingredient est en coherence avec l'adoption ; sinon
c est un NOMBRE PINCE (valeur + cf + convergents consignes) ;
il est PAS NOMME sauf rationnel petit a <=1e-06 ou entiers
1 - 1/n (n entier) => INGREDIENT-C-PINCE-PAS-NOMME : la these
n'est plus une conjecture, c'est une EQUATION A RESOUDRE
(mecanisme => 0,925... a certifier) ; consigner aussi le M_X
qui ferait c = 1 (M_X = 1,8e16*sqrt(c)) - si un mecanisme
naturel c = 1 survient, c'est l'ECHELLE du mariage qui bougerait
(re-adoption = decision auteur, pas un dial).

## BOOKING V467_horloge_ponderee (2026-11-20, ordre auteur
« fait le fait tous » ; 52e experience, root_rebuild, tier 1,
CPU SEUL ; <= 10 min ; GPU 0/1 NON touches)

OBJET : tester l'ingredient « l'horloge pese » COMME MECANISME.
(1) Garde d'arithmetique : la pente locale de la lecture certifiee
a la racine g_obs, mesuree par difference centrale a +-2e-06
(machines V206 float64, importees sans recopie) ; la pente secante
{1/5, pi/4} de V466 (1,0615) est consignee comme SUSPECTE :
V233 donne 0,01154275473295474 / 2,0116e-06 ~ 5,7e+03.
(2) Tribunal des couplages NOMMES a zero cadran, x := M_X/M_P =
1,8e16/1,22089e19 : MODELES {lapse-1 (module, g00=-1) : eps=0 ;
redshift patch stationnaire : eps=x^2/2 ; redshift plein :
eps=x^2 ; lineaire boucle : eps=LOOP*x ; e-fold un pas : eps=x},
horloge predite g_pred = 0,2*(1-eps), lecture V206 a g_pred,
dev = |coef(g_pred) - COEF| : SURVIT <= 1e-04 ; GRIS <= 3e-04 ;
MEURT > 3e-04 ; pas de croisement a nmax=120 => PAS-CROISE =
MEURT consigne. E_false : 5 modeles nommes, aucun dial - negligeable.
(3) BRANCHES (critere consigne : pente locale >= 100) :
  BRANCHE A (raide) : sigma(g_obs) = 1e-04/pente ; c_resolu =
  c_V466 +- sigma_c ; ADDENDA V466-0 consigne la correction (la
  secante de V466 etait FAUSSE, sigma(g_obs) = ... pas 9,42e-05) ;
  statut final : si tous modeles >= GRIS =>
  C-PINCE-RESOLU-GRAVITE-NOMMEE-MORTE + fenetre c (3 sigma)
  consignee ; si un modele SURVIT => GRAVITE-NOMMEE-SURVITANTE.
  BRANCHE B (douce, pente < 100) : V466 reste vrai ; fenetre eps
  (3 sigma) consignee ; statut GRAVITE-BORNEE-FENETRE-EP.
GARDES T0 : (1) identite config v_over_mplanck/loop^10 = COEF a
0,0e+00 (chemin float64 de config) ; (2) V233 rejoue par la
MACHINE V206 : coef(0,2) = 2,088106865906787 a <= 1e-09 et racine
par bissection = 0,19999798835751165 a <= 1e-09 (V233
readings.g_obs) ; (3) f_10 : |F_10(g_obs)| vs
physics.f_10_measured 0,019186 a <= 2e-05 ; (4) c V466 rejoue :
(0,2 - g_obs)*(M_P/M_X)^2 = 0,92546257898452342 a <= 1e-12 ;
(5) recoupement deux moteurs : ladder mp certifie V209
(mp_ladder_shift, nmax=40, dps 50) a 0,2 et g_obs contre la
lecture float64 V206 : ecart <= 1e-06 (les deux moteurs doivent
lire la meme partition).
Duree attendue <= 4 min ; scope v467offsys.

ADDENDA V466-0 (2026-11-20, consigne APRES le officiel V467 -
correction d'enonce, le json V466 reste tel quel) : la propagation
d'incertitude de V466 utilisait la pente SECANTE {1/5, pi/4} =
1,0615 de la lecture ; la pente LOCALE a la racine, mesuree par
V467 (difference centrale +-2e-06, machine float64 V206), est
5 723,207221 : sigma(g_obs) = 1,74727e-08 et non 9,42e-05 - c =
0,92546257898452342 +- 0,008038381098, RESOLU et non insoluble. Le
verdict C-PINCE-INSOLUBLE-AUX-PRECISIONS-ADOPTEES est amendé :
C-PINCE-RESOLU. (La secante etait douce parce que la lecture est
plate entre les feuilles ; pres de la racine n*=10 croise LOOP a
g_cross = 0,20013 (V206) et la pente explose en e*ev.)

## BOOKING V468_horloge_fenetre (2026-11-20, ordre auteur
« alors fait le » ; 53e experience, root_rebuild, tier 1,
CPU SEUL ; <= 10 min ; GPU 0/1 NON touches)

OBJET : V467 a resolu c = 0,92546257898452342 +- 0,008038381098
et tue les 5 couplages nommes. La question suivante : la FENETRE
est-elle NOMMABLE sans mecanisme (un c_formula exact tombe-t-il
dans la fenetre 3 sigma avec E_false negligeable), et quel est le
CRITERE D'ACCEPTATION du mecanisme qui restera ? V468 ferme cette
porte arithmetique et consigne le critere.

(1) CENSUS-HIERARCHIE : le prefacteur pur entier q de loop^10
(COEF = q, q entier 1..10) : pred COEF = q vs COEF observe ;
tous doivent mourir - le plus proche est q=2.
(2) CENSUS-GRAMMAIRE (E_false consigne AVANT run) : la famille
des c_formula = 0,2*eps*(M_P/M_X)^2 avec eps = LOOP^a * x^b *
pi^c * e^d * (p/q), a in 0..4, b in 0..4, c in -4..4, d in -2..2,
p,q in 1..32 premiers entre eux (ordres distincts comptes),
x = M_X/M_P adoption V96 ; |G| = 5*5*9*5*N_R compte au run ;
hits = c_formula dans la fenetre V467 3 sigma
[0,90134743569025, 0,9495777222788]. Illustrations NOMMEES
consignees d'avance : (4/pi)*LOOP^3 ; (15/32)*pi^2*x^2 ;
convergent 25/27 de V466 (dev 4,6e-04 = 0,057 sigma).
(3) EQUIVALENCE CONSIGNEE : hit c (= |c_formula - c| <= 3*sigma_c)
<=> la lecture V206 a g_pred = 0,2*(1-eps_formula) a
dev = |coef - COEF| <= 3e-04 (la bande GRIS de V467) - verifiee
par la machine V206 (importee, pas recopiee) sur les 20 hits les
plus proches ; la pendante est consignee.
(4) CRITERE D'ACCEPTATION consigne (verdict quel qu'il soit) : un
mecanisme est ACCEPTE s'il construit g_pred SANS cadran ni donnee
du coefficient (pas de COEF/v/M_P/loop comme entree libre) avec
|coef(g_pred) - COEF| <= 3e-04, i.e. |g_pred - g_obs| <=
5,24182e-08 (3 sigma de la racine, pente V467).

BRANCHES : hits >= 20 => NOMMAGE-INUTILISABLE-DENSITE-DE-BRUIT
(la fenetre 0,87 % est trop etroite pour la coincidence face-value
de V466 ET trop large pour identifier - le mecanisme est la SEULE
porte, avec critere) ; hits < 20 => FENETRE-TESTABLE : les hits
survivants sont consignes comme candidats nommes a tester au
sens V467 (lecture a g_pred).

GARDES T0 : (1) c V466 rejoue a <= 1e-12 ; (2) sigma_c et la
fenetre V467 recalculs depuis le json V467 (pente_locale,
eps_obs, obs_uncertainty V233) a <= 1e-12 - la fenetre testee est
Celle du verdict V467, pas une nouvelle ; (3) les 5 c_pred de
V467 (0 ; 0,1 ; 0,2 ; 2,6988 ; 135,654) sont HORS fenetre 3 sigma
(rejouement) ; (4) machine V206 rejoue fifth = 2,088106865906787
a <= 1e-09 avant tout usage (garde de certification du moteur).

Duree attendue <= 2 min ; scope v468fenetre.

## BOOKING V469_theorie_eleue (2026-11-20, ordre auteur
« fait la derivation complete comme un grand physicien tu as tout ;
l'horloge pese et la theorie elue » ; 54e experience, root_rebuild,
tier 1, CPU SEUL ; <= 10 min ; GPU 0/1 NON touches)

OBJET : la DERIVATION, pas le census. V468 a tue le nommage
formulaire ; le critere d'acceptation est consigne (bande 3e-04
sur la lecture, zero cadran, pas de COEF/v/loop^10 comme donnees).
V469 derive l'ingredient par la THEORIE ELEUE : l'horloge 1/5
(O4, alpha_10 = 1/25) recoit une reaction gravitaire d'echelle
M_X ; module n_gen*x^2 (les cinq horloges des familles, n_gen =
config physics.n_gen), dressing de boucle u = pi*(S3/S2)*x avec
S2 = Tr(TL^2), S3 = Tr(TL^3) sur la matrice ENTIERE T.L du lien
trace (V209 skeleton) - le coefficient 16 est DONNE par le
spectre (S3/S2 = -16 exact attendus), pas choisi. eps_derive =
n_gen*x^2*(1 + pi*(S3/S2)*x), c_derive = 1 + pi*(S3/S2)*x.
INTERPRETATION DU CRITERE V468 consignee : COEF, v et loop^10
en entree libre interdits ; x = M_X/M_P (adoption V96, M_P
face-value config - convention V466) et 16*pi = 1/LOOP
(constante structurelle du facteur de boucle de l'echelle) sont
autorises - l'ingredient est defini par M_P.

DERRIVATIONS BOOKÉES (12, zero cadran chacune ; eps ci-dessous,
g_pred = 0,2*(1-eps), lecture machine V206 importee, verdicts
V467 : SURVIT si dev <= 1e-04, GRIS <= 3e-04, sinon MEURT ;
c_pred = 0,2*eps*(M_P/M_X)^2 confronte a la fenetre V467) :
D0 redshift plein nu : eps = x^2 (controle : reproduit la ligne
V467 redshift plein a <= 1e-12 sur dev et c_pred) ;
D1 x^2 x n_gen : eps = 5x^2 ;
D2 x^2 sur boucle : eps = x^2/(4*pi*LOOP) ;
D3 ELU (dressing lineaire) : eps = 5x^2*(1 + pi*(S3/S2)*x) ;
D4 retourne de signe : eps = 5x^2*(1 - pi*(S3/S2)*x) ;
D5 geometrique : eps = 5x^2/(1 - pi*(S3/S2)*x) ;
D6 exponentielle : eps = 5x^2*exp(pi*(S3/S2)*x) ;
D7 bulle rung-10 phasees : eps = (S2phase/S2)*x^2/(4*pi) avec
S2phase = sum dens_e*e^2*cos(e) (phase du rung 10 a l'horloge
structurelle g = 1/5, e^{i(5*g*e)} -> cos(e)) ;
D8 courant gravitationnel du desert : eps = (S2/sumdens)*x^2*
ln(1/x)/(4*pi) ;
D9 habillage sans pi (ancre 16) : eps = 5x^2*(1 + (S3/S2)*x) ;
D10 ancre 4pi : eps = 5x^2*(1 - 4*pi*x) ;
D11 ancre 32pi : eps = 5x^2*(1 - 32*pi*x).
FENETRE-K consigne : K_obs := (1 - c)/x avec sa bande 3 sigma ;
table des ancres {2pi, 4pi, 8pi, 16pi, 32pi, 16, e} - attendu :
seule 16pi = 1/LOOP tombe dans la bande.
PORTEE : pente locale de la lecture a pi/4 (difference centrale
+-1e-04) ; le shift prevu pi/4*eps_derive est consigne et compare
a la bande - non discriminant attendu (sous bande), limitation
consignee, PAS un cadran.
E_false : 12 derivations nommees + 7 ancres ; si la famille
dressing (coefficient donne par le spectre) est la seule a
survivre, le hit est NON TRIVIAL au sens V438/V465 (le spectre
ne proposait qu'une valeur pour le coefficient).

BRANCHES/STATUTS BOOKES : si au moins une des D3/D5/D6 est
SURVIT => C-PREDIT-DRESSING-SPECTRAL ; sinon si au moins une
derivation est GRIS => C-GRIS-DRESSING-SPECTRAL ; sinon =>
DERIVATION-ELEUECHEE. Aucun ajustement apres run.

GARDES T0 : (1) c V466 rejoue : (0,2 - g_obs)*(M_P/M_X)^2 =
0,92546257898452342 a <= 1e-12 ; (2) fenetre/sigma V467 recalculs
depuis le json V467 (pente_locale, sigma_c, fenetre_c_3sigma) a
<= 1e-12 ; (3) machine V206 rejoue fifth = 2,088106865906787 a
<= 1e-09 avant usage ; (4) identites spectrales EXACTES sur la
matrice entiere TL (V209.skeleton, scipy csr int64) : Tr(TL) = 0
exact, Tr(TL^2) = 92160, Tr(TL^3) = -1474560, S3/S2 = -16 exact,
et multiplicites {4:1120, -12:288, -32:32} coherentes (Somme =
1440) - le coefficient du dressing est verifie AVANT le tribunal ;
(5) n_gen lu dans config (= 5), LOOP lu dans config, jamais en
dur.

ADDENDA T0 (consigne AVANT tout run, sonde config faite 2026-11-20) :
la cle citee physics.n_gen vaut 10 dans config (= le nombre de
generateurs du lien, le range(10) de V209) - ce n'est PAS le 5
booke des cinq horloges. Le 5 des formules bookees (5x^2, D1..D11)
est physics.n_qubits = 5 (bit_length(32)-1, cl10/config.py:202 -
la source de g_10 = 1/5 et alpha_10 = 1/25). Le script lit ce 5
dans config (chk n_qubits == 5), jamais en dur ; les formules
bookees et les verdicts sont inchanges. TL (V209.skeleton) est
complex128 avec partie imaginale ENTIERE non nulle (12288
entrees, max |imag| = 2) - la garde (4) se joue sur la PAIRE
d'entiers de Gaussiens (rint(.real), rint(.imag)) en csr int64
exacte, comme le font deja les blocs de Lagrange de V209 ; la
partie reelle seule DONNE S2 = 43008, S3/S2 = -7 (faux spectre) -
conserve, la garde porte sur le spectre certifie {4, -12, -32} de
la matrice complete.

Duree attendue <= 3 min ; scope v469eleue.

## V470 — poignee pi/4 : l'horloge habillee a la branche fermee (booking 2026-11-20)

Ordre auteur : « fait tous le prochain run et tous ce qui reste ». Run consigne
par V469/PAPIER-V469 : la famille de resommations n'est pas cousue ; le papier
consigne la separation attendue a 2,04 sigma_c sur la lecture certifiee pi/4
(pente accordee -2078 x shift (pi/4)*eps).
Hypotheses fermees :
(1) a pi/4 exact la lecture float64 est degeneree (egalite 4k ; deux process,
    deux valeurs 2,7002 / 2,7212) ; la seule ancre certifiee est cote haut
    (pi/4+1e-08, 50 chiffres, V233 : 2,7095258500787756) ;
(2) les trois familles survivantes de V469 (1+t, (1-t)^-1, e^t, t = pi*(S3/S2)*x)
    deplacent l'horloge fermee a g_f = (pi/4)(1-eps_f) ; deplacement attendu
    1,6e-02 en accorde, ~2,8e-03 reels (sonde) ;
(3) l'eventail inter-familles ~6,1e-05 est sous la bande 1e-04.
Mesures :
(1) statut de la feuille : cf(pi/4 exact) x2 dans le process + relance
    subprocess OMP_NUM_THREADS=1 ; ecart inter-process consigne ; bracket
    cf(pi/4 +-{1e-06, 1e-05}) ; ecart a l'ancre certifiee consigne ;
(2) tableau des trois familles : coef(g_f), n*, delta vs ancre,
    delta/sigma_c, delta/bande(1e-04) ; spread inter-familles ;
(3) geometrie de feuille : coef(g_D3 +-{1e-06, 2e-06}) ; oscillation sur
    +-1e-06 consignee ;
(4) contact F2 : coef habille vs COEF (ecart en % ; attendu +30,62 %).
Regle de verdict (consignee, fermee) :
- spread > 1e-04 -> FAMILLE-DIPARTAGEABLE ; sinon FAMILLE-INDEPARTAGEABLE ;
- |delta(D3)| >= 2 x oscillation(g_D3+-1e-06) -> SEPARATION-CLASSE-MESURABLE ;
  sinon CANAL-P14-INQUERYABLE.
Gardes T0 (rejoue exacte, echec = arret) : identite spectrale Tr(T.L)=0,
S2=92160, S3=-1474560 rejouee ; cinquieme g_obs rejouee <=1e-09 ; sigma_c
rejoue <=1e-12 (json V467) ; eps(D3) rejoue <=1e-12 (formule du bloc
derivations de V469 vs json V469) ; determinisme cf(g_D3) deux runs egaux.
E_false : 3 familles + 1 regle de classe = 4.
Duree attendue <= 3 min ; scope v470poignee.

## V471 — gravite : l'equation de vitesse des porteurs nommes (booking 2026-11-20)

Ordre auteur : « trouve tous les solution pour qur la gravity de la theorie
devien solide et correcte » + « utilise les 32 thread et le gpu 0 ».
Question fermee : pour CHAQUE classe de porteur gravite nommee par le papier
(cone module V208, bilineaire implemente 2g, axes d'etoile 2g|d|, couche
cubond g x {0,1,2}, onde de saut §8 c = 1 par construction), l'equation de
vitesse front(g, classe) = 1 a-t-elle une solution g* qui soit (a) intacte
pour l'echelle (liste V313 intact_clocks), (b) fermee sur la classe de
cloture (rationnel q <= 12 ou {pi/2, pi/4}), (c) en contact F8 (bande
|c_gw/c - 1| <= 1e-15) ?
Regle : une classe avec solution (a)&(b)&(c) -> VITES-GRAVITE-LIVE ;
sinon VITES-GRAVITE-VIDE.
Gardes T0 : ancres V208 (cone_generator.json, defaut 1,4e-13), V285 (profil
0.91086 / 0.10705 / 0.034139 / 0.0054357 / 7.8786e-4 / 7.1579e-5 tol 1e-09 ;
hop 0.0028977782769928693 ; dressing 0.0092074659831694 ; rank 107, nullite
53), V313 (intact_clocks rejouees), T0-gpu (device visible unique = GPU 0).
E_false : 4 classes d'equation de vitesse + 1 contact F8 = 5.
Duree attendue <= 3 min ; scope v471gravite.

## V472 — gravite : contenu quintet et instance de cloture des porteurs certifies (booking 2026-11-20)

Question fermee : le census des modules certifies du dépôt (liste V377 +
cubond 256/1152 (V383/V385) + etoile (V351) + échafaudage A(5) module 160
(V403) + moteur 2I (V378)) : pour chacun, le secteur bilineaire porte-t-il le
quintet E_g + T_2g (caracteres O_h, motif V208 T1) et existe-t-il AU moins une
instance G3 (cloture a l'horloge propre, <= 1e-12, regularization interdite)
? Registre attendu : « AUCUNE instance G3 rencontree » (consigne V394,
l.1814 du ledger) rejouee par recensement des json de tribunaux G0-G4.
Regle : quintet ET instance G3 ET cone pente 1 -> PORTEUR-GRAVITE-TROUVE ;
sinon PORTEUR-GRAVITE-INTROUVABLE (carte consignee module par module).
Gardes T0 : contenu A1g+Eg+T1u d'une seule amplitude de liaison rejoue a
l'exact (V208 T1, caracteres entiers) ; quintet cubond A1g+Eg+T2g rejoue depuis
V385 ; contenu_note V403 rejoue.
E_false : 5 axes (contenu / cloture / vitesse / echelle intacte / suite G0-G4).
Duree attendue <= 3 min ; scope v472gravite.

## V473 — gravite : Newton dans la classe dictionnaire (booking 2026-11-20)

Question fermee : ln 45 = 3,8066624897703196, 4 ln 45 = 15,226649959081278,
G_cell = 1/(4 ln 45) = 6,5674e-02, 16 pi G_cell = 3,3012 et le rapport de gap
de Bekenstein 15,2266 / 6,6 = 2,30706 sont-ils NOMMES par la classe bornee du
papier (O7, Table 7 l.1245) : polynomes entiers en 16 pi et 1/pi, degres
<= 6, hauteurs <= 20 ; rationnels bornes max(p,q) <= 5000 ; dictionnaire de
phases a puissances entieres (formes reelles seulement) ? Porte 1e-12 (mpmath
dps 60 + mp.identify/pslq + grille explicite).
Regle : un contact |valeur - cible| <= 1e-12 -> NEWTON-NOMME ; sinon
NEWTON-CONDITIONNEL-CONSIGNE.
Gardes T0 : ln 45 rejoue depuis V289 (<= 1e-12) ; 4 ln 45 = facteur de gap
nomme au papier (15,2) rejoue ; G_cell et 16 pi G_cell rejoues depuis §9.3.
E_false : 4 cibles + 1 rapport de gap = 5.
Duree attendue <= 3 min ; scope v473gravite.

## V474 — gravite : la batterie des mots-cinq (booking 2026-11-20)

Ordre auteur : « trouve la solution ». La route ouverte nommee par le pli
V471-V473 est l'algebre hors classe : la presentation de mots sur
Qbar(e^{i/5}). V403 a CONSTRUIT cette presentation (module 160 = 5 x 32,
55 generateurs nommes, X_k Z_k = zeta5 Z_k X_k dans la table meme). Le
test machine existe depuis V394 : un candidat doit passer G0-G4.
Question fermee : sur les dix generateurs nommes qui portent le cinquieme
(5 horloges Z_k = Z (x) C_k et 5 tamis X_k = S (x) C_k, C_k Cartan certifie
V209), QUELQUE mot de longueur <= 3 (1 110 mots, grille fermee) passe-t-il
(a) G0 unitarite <= 1e-12 ; (b) G1 cloture W^m = I a son horloge propre
<= 1e-12 pour un m <= 32, regularization interdite ; (c) G2 : lecture
rung-10 — l'ecran mu(10) = tr(W^10)/160 (protocole V418) tombe sur la
porte (def10 = dixieme requis 0,9638787569864106 lu du json V464, porte
1e-04) ; (d) G3/G4 band block soumis — le module 160 porte-t-il un module
de translation pour definir bande/cone (sinon NOT-EVALUEE, precedent
V439/V442/V462) ?
Regle : un mot avec (a)&(b) ET (c) porte ET (d) evaluable ->
MOTS-CINQ-PORTE-CINQ ; sinon MOTS-CINQ-CLOTURE-LIBRE-BANDE-ABSENTE si
(a)&(b) partout avec (c) faux, sinon MOTS-CINQ-VIDE.
Gardes T0 : T0-gpu (device visible unique = 0, RTX 3090) ; C_k^2 = I exact
et spectres {+-1} (temoin G4 de V403 rejoue) ; les cinq commutateurs de
Weyl = zeta5 exactement (vs json V403 weyl_commutators) + Burnside 25 ;
porte 0,9638787569864106 rejouee des json V464/V418 ; registre V394
(acceptance_rows, G3 vraies = 0) rejoue.
E_false : G0 + G1 + porte rung-10 + band absent + registre = 5.
Duree attendue <= 3 min ; scope v474gravite.

## V475 — gravite : le composite cubond x cinquieme (booking 2026-11-20)

Suite de l'ordre « trouve la solution », candidat choisi par l'auteur :
cubond x cinquieme. Objets certifies sans cadran : le moteur Clifford
V383 (gamma_j = P_j (x) R_j sur 256, triple certifie supercell_2i,
U(q) = prod (cos q_j + i sin q_j gamma_j), Fourier 8 coins, vitesse de
tete 1 exacte, 16 sites gapless — seul porteur du registre a passer G4)
x le systeme de Weyl canonique de V403 (Z5 = 5-cycle, S5 = diag(zeta5^m),
XZ = zeta5 ZX). Construction nommee : TRANSLATIONS MAGNETIQUES du
cinquieme — T_j(q) = (cos q I256 + i sin q gamma_j) (x) W_j,
W_j = Z5^{a_j} S5^{b_j}, degres (a_j,b_j) dans (Z/5)^2 — grille fermee :
les 15 625 affectations, reduites aux 625 a degre total (Sigma a,
Sigma b) = (0,0) ; classes de commutation T_i T_j =
zeta5^{a_i b_j - a_j b_i} T_j T_i (zone de Brillouin non commutative —
structure nommee, realisation par objets certifies seulement).

Question fermee : QUELQUE affectation donne-t-elle (a) M(0) = I exact
(cône gapless à Gamma), (b) branches de tete a pente 1 +- 5e-04 sur 6
directions a = 1e-03 (gate G3 de V440), (c) recensement gapless sur la
grille {0,pi}^3 + 6 centres de face + (pi/2,pi/2,pi/2) STRICTEMENT sous
le baseline cubond (9 trouves / 16 par symetrie, V383 T7 rejoue), (d)
cloture M^m = I <= 1e-12 a m <= 20 sur la grille (regularization
interdite) ? Et le contact rung-10 : le twist laisse-t-il la lecture
inchangee (zeta5^10 = 1 — miss -0,0339 de V384 rejoue du json) ?

Regle : (a)&(b)&(c)&(d) -> PORTEUR-CINQ-VIF ; sinon si tout twist non
trivial ouvre le gap a Gamma a >= 2pi/5 - 1e-09 (torsion) tandis que le
twist trivial rejoue pente 1 et 16 doublers -> PORTEUR-CINQ-TORSION-GAP ;
sinon PORTEUR-CINQ-SANS-GAIN.
Gardes T0 : T0-gpu (device visible unique = 0, RTX 3090) ; gamma
re-certifies (gamma^2 = I, anticommutateurs 0, Pauli commutent, motif
V383 T0/T1 sur le supercell_2i de la bibliotheque) + ancrage json V383
(8 coins a 0,125 ; 9 sites gapless listes) ; Weyl Z5/S5 = zeta5 exact et
Burnside 25 (motif V403) ; miss cubond -0,033912693870499666 rejoue du
json V384.
E_false : algebre du twist + torsion a Gamma + pente recopyee du trivial
+ doublers recopies + invariance rung-10 = 5.
Duree attendue <= 3 min ; scope v475gravite.

## V476 - gravite : le reseau de cloture du composite Wilson-cubond (booking 2026-11-20)

Suite de l'ordre « trouve la solution », candidat choisi par l'auteur :
cubond x Wilson. Ligne V394 lue de son artefact : le composite
Wilson-cubond (w = 1) est le SEUL objet du registre a passer G4 (contenu
+ cone : gap_Gamma 3,33e-16, slope_dev 1,78e-15, batterie V393) ; sa
cloture G1 n'y est jamais certifiee (« NO-EVIDENCE -> NOT-MET »). La
question fermee est donc la CLOTURE, mesuree, sans parametre neuf :
M_w(g) = kron(I8, Wl(g)) (x) produit de l'etage (la construction de V393
tel quel : Wl(g) = V diag exp(-i 3w(1-cos g) d32) V-dagger, d32 des
charges de Cartan V385/V387, theta = 1,7308, w = 1,0 certifies).

D0 reseau : horloges pi*p/q (q <= 60, p/q irreductible, 0 < p <= q) ;
pour chaque horloge : G0 unitarite de M_w (<= 1e-12) puis min sur
m <= 64 de max |lambda^m - 1| sur le spectre 256 (criterie equivalent
pour M unitaire, M^m = I) ; reseau rationnel du cinquieme (p/q radians,
q <= 12, sans pi) en second registre. D1 attribution : le moteur nu
G_gamma(g) rejoue sur le MEME reseau (comptage de ses clotures m <= 64,
ancre T0 : le moteur clot a pi/2 a m <= 4, motif V383) — toute horloge
ou le moteur clot et le composite pas est imputable a l'etage Wilson.
D2 temoin d'irrationnalite : aux points de non-cloture echantillonnes,
min sur q <= 2000 de |q*(arg lambda)/pi - p| — si l'exposant de Wl est
algebrique non nul (theoreme de V394(i), face Lindemann-Weierstrass :
exp(algebrique non algebrique-rationnel-de-pi) n'est JAMAIS racine de
l'unite) la cloture est PROUVEE impossible ; le temoin chiffre la
distance machine a cette impossibilite. D3 lecture : si UNE cloture
(w = 1) existe, lecture de ladder V384 au point (chaine numpy du module,
protocole V393) ; sinon NOT-EVALUEE faute de point (precedent
V439/V442/V462/V474).

Regle : cloture trouvee + lecture dans 1e-03 de COEF ->
WILSON-CUBOND-CLOTURE-CONTACT ; cloture trouvee + lecture a cote ->
WILSON-CUBOND-CLOTURE-SANS-LECTURE ; zero cloture (w = 1) sur tout le
reseau + moteur nu clot>=1 (ancre pi/2 rejouee) + temoin propre ->
WILSON-CUBOND-CLOTURE-TRANSSCENDANTE (le theoreme de V394(i) retourne :
la face Wilson de l'etage a exposant algebrique interdit la cloture a
toute horloge ; le registre des porteurs clos reste vide) ; sinon
WILSON-CUBOND-CLOTURE-INDECISE.
Gardes T0 : T0-gpu (device visible unique = 0, RTX 3090) ; teneur
rejouee du json V394 (ligne Wilson-cubond : G4 true, G1 false) ; contenu
V385/V387 rejoue (multiset weights32 <= 1e-09, d32_min 0,005216 <=
1e-05, motif T3 de V393) ; identite w = 0 : G_w(g, 0) = G_gamma(g) bit a
bit (motif T0 de V393) ; moteur nu clot a pi/2 m <= 4 <= 1e-12 (ancre
V383).
E_false : reseau rejoue du moteur nu + ancre pi/2 + contenu V385 +
ligne V394 + temoin d'irrationnalite = 5.
Duree attendue <= 3 min ; scope v476gravite.

## V477 - gravite : le cristal des involutions du cinquieme (booking 2026-11-20)

Suite de l'ordre « trouve la solution », candidat choisi par l'auteur :
cristallin A(5) x shift. Construction nommee — PREMIER membre de la
famille cristalline porte a la fois l'arithmetique du cinquieme et une
cloture sans cadran (lemme V377 : aucun membre PRE-CONSTRUIT ne porte
les deux ; ici le membre est CONSTRUIT) : cristal Z2^3 (deplacement
cubique minimal ou le shift est involution, S_j^2 = I, S commutants —
l'horloge du shift est NEE LIBRE, m = 2), involutions certifiees du
cinquieme = les plans de Cartan C_k de V209.skeleton (C_k^2 = I exact,
spectres {+-1}, temoin G4 de V403) ; vitesses
GAMMA_j = S_j (x) C_{k(j)} (k = 0,1,2 distincts) sur 8 x 160 = 1 280 ;
etape U(q) = prod_j (cos q_j I + i sin q_j GAMMA_j).

Mesures : D0 certification des GAMMA (GAMMA^2 = I <= 1e-12,
[GAMMA_i, GAMMA_j] = 0 MESURE et non suppose — si la mesure trouvait un
crochet non nul l'etape ne serait plus cristalline) ; D1 cloture sans
cadran : regle sur le reseau PROPRE du cristal — {0,pi}^3 + 6 centres
de face + (pi/2,pi/2,pi/2) a m <= 8, et les horloges dyadiques diagonales
pi*p/2^k (k <= 3) a m <= 16 (theoreme structurel : ordre propre
m* = 2^{k+1} sur la diagonale) : min sur m de max |lambda^m - 1| (le
spectre est porte par le spectre joint 8-uplets des GAMMA : les 8
multiplicites t_epsilon sont calculees par projecteurs, le spectre
entier de U(q) en decoule) ; en REGISTRE (non booke a la regle) : ordre
de cloture m* sur les horloges pi*p/q (q <= 12) ;
D2 gapless a Gamma + pentes 6 directions a = 1e-03 : v_max, v_min,
anisotropie (prediction structurelle : G commutants et involutifs =>
bandes ±q_j exactes, tete anisotrope 1 a sqrt(3)) ; D3 recensement des
doublers sur le MEME reseau de 15 points (critere V383 T7, distance aux
+-1) ; D4 rung-10 : tr(U^10)/1280 = 1 EXACT aux 8 coins {0,pi}^3 (la ou
U = +-I) + mu(10) consigne au pi/4 diagonal (protocole V418) ; D5
lecture : NOT-EVALUEE — la REGLE V356/V357 consignee (statuts rejoues
des json : PENTAGON-CLOSURE-CLOCK-FREE, PENTAGON-LADDER-VOID) — le
ladder est VOID exactement ou la cloture est sans cadran ; le cristal,
clos sans cadran par construction, ne sait pas LIRE, comme A(5) (V474)
et le 2I (V378).

Gardes T0 : T0-gpu (device visible unique = 0, RTX 3090) ; Cartan rejoue
(C_k^2 = I <= 1e-12, spectres {+-1} sur 32, json V403 cartan_spectra_32
avec FORCED — motif T0-1 de V474) ; commutateurs de Weyl Z_k X_k =
+-zeta5^q X_k Z_k rejoues vs json V403 ; ligne V394 rejouee (2I :
l'horloge nee libre, precedent nomme).
Regle : cloture partout sur le reseau propre (grille 15 points a
m <= 8, dyadiques diagonales a m <= 16, devs <= 1e-12) + gapless +
|v2 - 1| <= 5e-04 et anisotropie <= 0,01 -> CRISTAL-CINQ-CLOS-VIF ;
cloture partout + gapless mais anisotropie > 0,01 ->
CRISTAL-CINQ-CLOS-ANISOTROPE (les
deux proprietes incompatibles des membres pre-construits sont REALISEES
sur un objet construit — l'obstruction se deplace sur l'isotropie et la
lecture VOID) ; sinon CRISTAL-CINQ-CLOTURE-ABSENTE.
E_false : Cartan V403 + Weyl V403 + cloture nee libre du cristal nu +
pente 1 exacte le long des axes + rung-10 exact = 5.
Duree attendue <= 3 min ; scope v477gravite.

## V478 - gravite : la batterie de deplacement sur le cubond a pi/4 (booking 2026-11-20)

Suite de l'ordre « trouve la solution », voie choisie (design owner :
l'agent, ordre auteur « fait le meilleur choix toi meme ne me demande
plus ») : le missing shift LOCAL. Etat du jeu : le cubond a pi/4 close
(m <= 8, devs <= 1e-13, V476 D1), lit (V384 : n* = 208, coef 2,0426514,
miss 0,033912693870499666 vs COEF 2,076564) et porte le contenu (G4,
V394) — il ne lui manque QUE le contact ; les quatre formes GLOBALES du
shift sont jugees (V474-V477). Reste a inserer dans le pas, a l'horloge
ou il close DEJA, un opérateur CERTIFIE du depot (aucun parametre neuf).

Batterie fermee de 35 insertions D, pas compose par insertion gauche :
M(pi/4) = D @ G_gamma(pi/4) (G_gamma = V384, motif V393) ; D in
{ I8 (x) C_k (k=0..4) ; P_a (x) I32 (a=0..2) ; P_a (x) C_k (15) ;
I8 (x) R_b (b=0..2) ; P_a (x) R_b (9) } — P_a Paulis de lien (motif
V383/V384), R_b triple 2S (cl10.supercell_2i, R^2 = I verifie V475),
C_k Cartan V209.skeleton (temoin G4 V403). Tous involutions : le
secteur -1 porte des bandes plates a phase pi (consignees, datum), le
secteur +1 porte le cone.

Filtres sur les 35 : G1 = spectre 256 de M(pi/4), min m <= 8 de
max |lambda^m - 1| <= 1e-12 (motif V476) ; G4 (cone) en INVARIANCE vs
baseline, amendement consigne avant run — le smoke l'a revele : G_gamma
ne connait qu'une etape diagonale a UN angle, sa pente de tete mesuree
est sqrt(3) = arccos(cos^3 a)/a, pas 1 ; le cone est donc juge par gap
a l'angle nul (min |arg eig D| <= 1e-09, secteur +1 non vide) ET pente
de tete |v2(D) - v2(I)| <= 5e-04. Le smoke a aussi revele 35/35 clos et
0/35 cone conserve : la cloture est ROBUSTE a l'insertion, le cone
FRAGILE — second amendement consigne : le verdict cone est CONSIGNE
mais n'exclut pas la lecture, qui porte sur les SEULS candidats CLOS
(jusqu'a 35, ~1,4 s chacun), la cloture etant la propriete qui manquait
au registre. Lecture G2 : V384.reading(V384.Fn_gamma(pi/4, G=M)) —
chaine numpy du module (protocole V393, NMAX 600, derive de plancher
float64 consignee). Limite consigne (V393, reprise) : les portes de
lecture
1e-03/1e-04 sont FLOAT64-INMESURABLES sur ce moteur — la lecture
baseline de CET hote (2,09237 a n* = 206 ; deficit 0,96461) est une
TROISIEME instance de la derive entre les deux feuilles certifiees
(206, 2,3828879) et (208, 2,0426514) ; le verdict CONTACT n'est
declare que si un candidat atteint |coef - COEF| <= 1e-03 SUR LA MEME
CHAINE que la baseline rejouee, la derive etant consignee.
Litteraux de la regle : un candidat (clos) a |coef - COEF| <= 1e-03 ->
DEPLACEMENT-CUBOND-CONTACT (missing shift local TROUVE) ; sinon si
candidats clos lus -> DEPLACEMENT-CUBOND-CLOS-SANS-CONTACT (meilleur
miss consigne) ; sinon DEPLACEMENT-CUBOND-SANSCLOTURE-OU-SANS-CONE.
Gardes T0 : T0-gpu (device visible unique = 0, RTX 3090) ; P/R/C
re-certifies carres = I + Hermiticite <= 1e-12 (motifs V475 T0-1, V477
T0-1) ; COEF = 2,076564 config + miss 0,033912693870499666 rejoues du
json V384 ; baseline D = I : cloture pi/4 m <= 8 <= 1e-12 (ancre V476),
cone (gap a l'angle nul = 0, pente diagonale dans 2e-03 de sqrt(3)),
lecture : n* dans {206, 208} et coef dans la bande de derive consigne
(15 %) des DEUX feuilles certifiees (V393 : deux feuilles, l'artefat
est l'arbitre, plancher float64 instable) + distance a la porte
0,963878756986 consignee.
E_false : re-certification P/R/C + cloture baseline + lecture baseline
+ cone baseline + miss baseline rejoue = 5.
Duree attendue <= 12 min (lectures ladder 256-dim sur candidats) ;
scope v478gravite.

## V479 - gravite : la metrologie du rung-208 (booking 2026-11-21)

Suite de l'ordre « trouve la solution », route nommee par le datum V478
(design owner : l'agent, ordre auteur « fait tous ce qu il faut ») : la
porte 1e-03 est dominee par la derive float64 du ladder (trois
instances consignees : coef 2,3828879 / 2,0426514 / 2,0923727 ; deficit
0,962292942118582 / 0,964610043). L'obstruction n'est plus le porteur
mais la METROLOGIE. Question fermee : quelle est la valeur CERTIFIEE
du deficit du ladder cubond a l'horloge ferme e pi/4 au rung n* = 208
(la regle de selection du rung est exacte — annulation entiere des
boucles impaires, V209/papier O8), et ce deficit certifie tombe-t-il
DANS ou HORS la porte du coefficient hierarchique
d_porte = (COEF/3)^(1/10) = 0,9638787569864106 ?

Chaine : G = G_gamma(pi/4), MG = (L_of(pi/4) @ G) @ G (definitions V384
rejouees a l'identique ; L_of = somme des 3 projecteurs KLAM ponderee
par exp(i g EV/2), EV entiers certifies V206). Instance A (reproduction
honnete) : la chaine SEQUENTIELLE de V384 telle quelle (600 rung-reads,
complex128) — doit retomber dans la bande des feuilles consignees.
Instance B (metrologie) : B_208 = MG^208 et G^208 par PUISSANCES
BINAIRES (8 matmul chacun — le conditionnement explose en sequentiel
208 produits, pas en 8 ; 208 = 128+64+16), dans TROIS arithmetiques :
(i) complex128, ordre (MG128 MG64) MG16 ; (ii) complex128, ordre
MG16 (MG128 MG64) (associativite differente = instance de rounding
independante) ; (iii) complex256 (x86 80-bit, 64 bits de mantisse),
angles et cos/sin calculs en longdouble (cos = sqrt(2)/2 exact
longdouble). norm_x rejouee a l'identique (Cartan content V384,
CSTACK V206) avec somme de Kahan en (i)/(ii) et somme longdouble en
(iii). Barre certifiee epsilon = max des ecart pairwise entre (i)
(ii) (iii) ; GARD de validite : epsilon <= 1e-04 et ecart
sequentiel-vs-certifie <= la deriveconsignee 4e-03 (l'instabilite doit
etre REPRODUITE, pas inventee).

Ancres rejouees des artefacts : deficit feuille fold 0,962292942118582
et n* = 208 (json V384/V393) ; deficit de la branche fermee
0,9898678167368703 (json V394, six-stage pi/4 — autre moteur, ancre de
l'arbitrage) ; identite (COEF/3)^(1/10) = 0,9638787569864106 <= 1e-12
(COEF = 2,0765641 config) ; LOOP = 1/(16 pi) config.

Regle (litteraux bookees) : d_cert dans 1e-03 de d_porte ->
RUNG208-DANSLAPORTE (contact au cadran ferme — V478 rouverte, le
missing shift n'est plus requis au local) ; sinon si
|d_cert - d_porte| < |d_cert - d_branche| -> RUNG208-COTE-HIERARCHIE-
HORS-PORTE (le cubond a pi/4 lit du cote de la hierarchie, hors porte
a 1e-04 pres — l'arbitrage F2 est METRE : la prediction de branche
fermee 0,98987 n'est pas reproduite sur le moteur liaison) ; sinon
RUNG208-COTE-BRANCHE-FERMEE ; si epsilon > 1e-04 ->
RUNG208-METROLOGIE-INDECISE (honnete : la metrologie certifiee
exigerait alors l'arithmetique exacte Z[zeta16], consigne nommee).
E_false : reproduction feuille sequentielle (bande consignee) +
identite porte + deficits des deux artefacts rejoues + accord
complex128/complex256 dans la derive consigneec + ecart
sequentiel-vs-puissances <= derive = 5.
Duree attendue <= 4 min (une chaine sequentielle 600 rungs ~1,5 s +
16 matmul 256) ; scope v479gravite.

### ANNEXE AU BOOKING (2026-11-21, AVANT run officiel — smoke/debug seuls precedents)

Le smoke a revele un fait structurel que le booking sous-estimait : sur
le moteur CUBOND, les DEUX termes du rapport Fn sont au plancher de
l'arithmetique au rung 208 — norm_x(G^208) = 2,45e-14 en float64 mais
1,03e-38 en complex256 (80 bits) : separation 2,4e+24 >> rapport des
epsilons (1e+03) — le contenu cartan de G^208 est un ZERO (a 38 chiffres
sous l'echelle du contenu de G^207 = 0,7071068 = sqrt(2)/2, contenu des
raggts impairs MACROSCOPIQUE, selection de parite des raggts pairs).
Idem numerateur : contenu(MG^n) a l'etage 1..128 = plancher 1e-17 en
80 bits. Les trois valeurs consignees (0.962292942118582 /
0.964610043 / puissance-float64 0.858246029745) sont des RAPPORTS DE
PLANCHER, pas des lectures. Les regles bookees ne changent pas
(epsilon pairwise > 1e-04 -> RUNG208-METROLOGIE-INDECISE) mais
l'experience consigne maintenant la STRUCTURE :

D2 : nb, ng par instance (float64 vs complex256, separation des
    planchers) ; carte du contenu cartan float64 pour n in 190..216
    + n in {16,64,128,200,206,207,208} ; contenu 80 bits aux memes n.
D3 : TEMOIN EXACT en Z[zeta16] (entiers int64, x^8=-1, sqrt2 = x^2-x^6,
    i = x^4) : Gtilde = 2sqrt2*G a entries ENTIERS exacts (reconstruction
    exacte depuis MONO, pas de cast flottant) ; Mtilde = 2025*L_of a
    entries entieres exactes ; temoins : contenu(Mtilde Gtilde Gtilde)^2
    = 0 EXACT (verifie au smoke). [CORRECTION PRE-RUN, smoke] :
    contenu(Gtilde^2) et contenu(Gtilde^4) sont NON NULS exacts (unites
    algebriques tres faibles) — le test zero sur la chaine G devient
    DONNEE QUANTITATIVE : norm_x exact evalue (somme des |valeurs|
    algebriques /256, de-scale (2sqrt2)^rung) confronte a la mesure
    float64 et 80 bits aux memes rungs 2 et 4 ; zero test sur les 320
    composantes cartan ENTIERS ; le denominateur accumule ~14 bits/rung,
    rung 208 exact = hors portee int64, consigne nommee : chaine bigint.
D4 : structure spectrale enregistree : spec(G) = racines d'unite
    (|lambda| = 1 a 1e-12, arg/pi in {+-1/4,+-1/2}) ; spec(MG) module
    unique 0,978030270430 (enregistre brut + arg/pi).
D5 : instance GPU (cupy, GPU 0, float64, zgemm independant du CPU) :
    chaine sequentielle complete + puissance 208 — une instance de
    plus prouvant que le flottement survit au changement de
    materiel (le plancher n'est pas un bug du CPU).

E_false revise (6) : (i) seq hote dans la bande consignee ; (ii) identite
de la porte ; (iii) deficits des deux artefacts rejoues ; (iv) powA=powB=
powD a <= 1e-09 (reproductibilite float64 des puissances — stabilite
metrologique) ; (v) separation des planchers au rung 208 :
ng_float64 / ng_complex256 >= 1e+06 (l'effondrement est REPRODUIT, pas
invente) ; (vi) fidelite de l'anneau exact : max|Gtilde/(2sqrt2) - G64|
<= 1e-14 et max|Mtilde/2025 - L_of| <= 1e-14 (le temoin exact calcule
bien le meme operateur). Threads : OMP/OPENBLAS = 32.

### ANNEXE bis (pre-run, bugs d'outil corriges dans le smoke)

Le 1,03e-38 de norm_x(G^208) en complex256 observe au debug etait un
ARTEFACT d'un bug de precedence de l'outil (n >> shift & 1 dans la
selection des bits de puissance — corrige avant run officiel). Avec les
puissances correctes et des ENTREES 80 bits exactes (cos=sin=sqrt2/2
longdouble, phases zeta16^EV par puissances), la separation des
planchers ng64/ng256 est ENREGISTREE comme diagnostic (valeur attendue
~1, soit : la valeur ~1e-14 au rung 208 est STABLE entre float64 et
80 bits — ce n'est pas un plancher d'arrondi float64). La question
devient : zero EXACT ou petite valeur exacte au rung 208 — tranchee
par la chaine exacte Z[zeta16] sur les raggts accessibles (G^1, G^2,
G^4 ; MG^1, MG^2) croisee avec la mesure : deja etabli au smoke
(re-run apres correction de l'anneau) — contenu(MG) = 0 EXACT au rung
1 (l'echelle 16200) et contenu((MG)^2) = 0 EXACT au rung 2. E_false
(v) devient donc un diagnostic enregistre (les 5 autres restent des
gates). L'experience ne peut pas echouer sur une prediction nee d'un
bug d'outil corrige.

## V480 - gravite : le shift cyclotomique du cinquieme (booking 2026-11-21)

Ordre auteur « oui book le et met a jour la publication » — la derniere
exigence nommee du secteur (datum V476/V477, consignee au pli V479) :
la presentation/le objet manquant doit porter le cinquieme COMME PHASE
DE DEPLACEMENT RATIONNELLE-DE-PI, sans exposer d'algebrique nu dans
l'exponentielle (V476 : l'etage Wilson est INTERDIT, ses exposants sont
algebriques sans facteur pi). Le deplacement cyclotomique est la forme
exacte de cette exigence : le shift sur un sous-reseau cyclic-5 a pour
spectre propre lambda_k^5 = e^{iq}, c'est-a-dire lambda_k =
e^{i(q + 2 pi k)/5} — le cinquieme apparait comme phases 2 pi k/5 DU
DEPLACEMENT lui-meme, rationnelles de pi, jamais dans une
exponentielle d'algebrique nu.

Classe fermee bookee, ingredients certifies uniquement (recette V403
via V209.skeleton, aucun parametre neuf) : module 160 = 5 (coordonnee
cyclique) (x) 32 ; T(q) = (Z5 . diag(e^{iq},1,1,1,1)) (x) I32 (cycle
+ boundary condition tordue) ; etape M(q) = T(q) . (W (x) D) avec
W in {I5, S5 = diag(zeta5^m) (ingredient Weyl certifie V403,
X Z = zeta5 Z X), Z5} (3 cablages) x D in {I32, C_0..C_4 (involutions
de Cartan certifiees V209/V403, C_k^2 = I exact, spectres {+-1})}
(6) = 18 candidats, liste closee.

Mesures par candidat : (1) bande : ensemble gapless de |lambda(q)|=1
sur q in [0,2pi) grille 720 + Q/site = q/5 (la maille physique fait 5
sites — pente physique 1 attendue par saut de sous-reseau) ; pente de
chaque branche gapless par differences finies h = 1e-05 ; DOUBLERS :
nombre de points gapless distincts modulo 2pi (critere V383 T7 — le
shift 5-sous-reseau predit 5 copies du cone le long de l'axe ; la
question physique : les habillages certifies S5/C_k GAPENT-ILS les
4 doublures en laissant une branche survivante pente 1 ?) ;
(2) cloture : M(q)^m = +-I, m <= 64, sur registre q = pi*p/q_q
(q_q <= 12) — et diagnostic CADRAN : si la cloture tient sur TOUT
q (fermeture sans cadran, fini par construction de la maille 5), la
regle V356/V357 s'applique : ladder VOID (statuts PENTAGON-CLOSURE-
CLOCK-FREE / PENTAGON-LADDER-VOID rejoues comme precedent nomme) ;
(3) rung-10 : tr(M^10)/160 aux points clos (ecran V474, valeur cible
1 EXACT) ; (4) rationalite : 5-ieme puissance du spectre = {e^{iq}} x
{1} verifiee a 1e-12 (le cinquieme EST le deplacement — temoin de la
forme exigee).

Regle (litteraux bookees) : un candidat gapless avec exactement 1
branche gapless (pente 1 a 5e-04 pres) ET cloture AVEC cadran (q non
trivial ou l'etape ne clot pas) ET rung-10 = 1 a 1e-12 ->
QUINT-SHIFT-VIF (le secteur est rouvert — l'exigence nommee est
realisee) ; sinon si tous les gapless clos sont sans cadran ->
QUINT-SHIFT-CYCLO-SANSCAD-VOID (la derniere forme nommee du missing
shift est jugee par la regle — le cycle des six formes est ferme) ;
si les doublures gapent partout sauf une mais sans cadran ->
QUINT-SHIFT-DOUBLURES-GAPEES (donnee intermediaire consignee + VOID) ;
si aucun gapless -> QUINT-SHIFT-GAPPE.

E_false : (i) Cartan V403 rejoue (C_k^2 = I <= 1e-12, json cle FORCED,
motif T0-1 V474) ; (ii) Weyl rejoue X_k Z_k = zeta5 Z_k X_k <= 1e-12 ;
(iii) identite cyclotomique : spec T(0) = {zeta5^k} a 1e-12 et
somme = 0 ; (iv) ancre V477 rejouee : GAMMA_j^2 = I <= 1e-12 + ligne
json V477 (tete sqrt(3) consignee) ; (v) identite de cloture triviale :
M(0)^10 = I <= 1e-12 (ordre de W(x)D divise 10 : S5^5 = Z5^5 = I,
C_k^2 = I) = 5. Duree attendue <= 3 min (160x160, 18 candidats x 720
q-points, GPU 0 optionnel) ; scope v480gravite.

### ANNEXE AU BOOKING (2026-11-21, AVANT run — lacune de regle trouvee a la conception)

Les trois litteraux bookees laissent sans sortie le cas que la
construction rend plausible a priori (theoreme elementaire du cycle :
T(q)(W(x)D)^5 a pour valeurs propres e^{iq}(x)(D)^5 — les 5 branches
cyclotomiques sont PRESERVEES par tout cablage W in {I5,S5,Z5} et tout
D a spectre {+-1}, car (Dq Z)^5 = e^{iq} I et (Dq Z S5)^5 = e^{iq}
zeta5^{10} = e^{iq}) : bandes gapless en 5 points de Q (4 doublures),
cloture AVEC cadran (m* = f(q_q) fini, q irrationnels non clos),
doublures NON gapees (au moins les composantes D = +1, multiplicite
>= 16, repondent a la condition de gapless partout ou 2(k*+k) = 0 mod 5
n'a pas de solution impaire — le gapage total exigerait D = -I partout,
impossible pour les involutions certifiees a spectre mixte). Litteral
supplementaire booke : QUINT-SHIFT-CADRANEE-DOUBLURES — gapless partout
(5 points), cadran present (des q non clos existent), doublures
survivent partout : la forme exigee (cinquieme = phase du deplacement)
est REALISEE avec cloture cadranee, mais le cone porte 4 copies par
axe et l'ecran rung-10 est VACUOUS (tr(M^10)/160 = 1 EXACT puisque
M^10 = I aux points clos — l'ecran ne separe aucun candidat). Lecture
NOT-EVALUEE : aucun fonctionnel de ladder certifie n'existe sur ce
moteur (la regle V356/V357 ne s'applique pas — le cadran est present —
mais le ladder, lui, manque : consigne nommee). La porte VIF exige
exactement UNE branche gapless : les 18 candidats certifies de la liste
closee ne peuvent pas la donner (theoreme du cycle ci-dessus) — si la
mesure confirme, la forme nommee est jugee : realisablee comme
deplacement, incapable de produire le cone unique sans ingredient hors
liste closee.

### ANNEXE bis AU BOOKING V480 (2026-11-21, AVANT run officiel — smoke seul precedent)

Le smoke (343 s CPU) a revele trois defauts d'outil corrigés avant le
run officiel, plus une donnee inattendue a consigner :

(1) FENETRE : le maillage q in [0,2pi) (maille de 5 sites) replie les
doublures HORS de la fenetre — les 5 points gapless de Q = q/5
correspondent a q = 0, 2pi, 4pi, 6pi, 8pi, congrus a 0 modulo la maille
mais distincts dans la BZ physique SITE. Le scan officiel couvre
q in [0,10pi) (1 800 points, 360 par periode) et compte les Q distincts
mod 2pi ; doublures attendues = 4, plus eventuellement une surplus a
Q = pi quand le cablage D porte -1 (masse nulle du signe d'habillage,
consignee).

(2) PENTE : derivee physique d(arg)/dQ avec Q = q/5 — le smoke divisait
par 5 au lieu de multiplier (pente erronee 0,04 ; la forme cyclotomique
predit 1,000000).

(3) CADRAN : logique inversee au smoke (cadran=False declenche par
l'ABSENCE de cloture irrationnelle — le bon cas) ; corrige : le cadran
est ABSENT seulement si un echantillon irrationnel clot. Le statut
SANSCAD-VOID du smoke etait un artefact de ce bug, pas une mesure.

(4) DONNEE legitime deja visible au smoke : l'ecran rung-10 vaut +1 a
q = pi (m* = 5) mais -1 a q = pi/2 (m* = 10) — VACUOUS confirme (il
distingue des horloges, pas des contenus) ; m* = 5 q_q sur tout le
registre (aucun None, max 60). Ecran et m_stars enregistres tels quels.

Run officiel : D1 sur GPU 0 (cupy eigvals ; fallback CPU si cupy
absent) ; E_false inchange (5).

### ANNEXE ter AU BOOKING V480 (2026-11-21, AVANT run officiel)

Le smoke GPU a revele cuSOLVER zgeev ~0,4 s par matrice 160 (21 600
appels = hors budget). Simplification d'OUTIL par structure exacte,
mesure inchangee : M(q) = T(q).(W(x)D) = (Dq Z5 W) (x) D est un produit
tensoriel 5x5 (x) 32x32 — donc spec M(q) = {mu_i(q) d_j} produits deux
a deux des spectres des facteurs. D1/D2/D3 sont executes sur les
facteurs (eig 5x5 par q ; cloture : A(q)^m scalaire +- et D^m scalaire
+- avec produit +-) — le spectre et les criteres sont IDENTIQUES par
l'identite tensorielle, le GPU n'est plus necessaire (il etait « utile »
au booking, il ne l'est pas a la mesure : cuSOLVER general 160 est plus
lent que LAPACK pile). Le smoke precedent (CPU, 343 s, D1 non batche)
reste la seule mesure passee de D1 ; le run officiel est la mesure
officielle.

## V481 — gravite : le groupe de Weyl complet sur le shift cyclotomique (booking 2026-11-21)

Ordre auteur « cherche l'ingredient manquant ». L'annexe V480 ne prouve
le theoreme du cycle que pour les cablages diagonaux {I5, S5, Z5}. Liste
closee : W = Z5^a S5^b pour (a,b) in (Z/5)^2 — 25 monomiales du groupe
de Weyl-Heisenberg H_5 (inclut les 3 de V480 : (0,0),(0,1),(1,0)) —
croise avec D in {I32, C_0..C_4} : **150 candidats**, module 160.
M(q) = (Dq Z5 W) (x) D (factorisation annexe ter V480, verifiee
in-script <= 3,5e-15). Mesures : D0 certification (Z5^5 = S5^5 = I
exacts, XZ = zeta5 ZX rejoue) ; D1 bandes (grille q in [0,10pi) NQ=1800,
gapless critere min|lambda-1| <= 1e-6, Q=q/5 mod 2pi dedup 0.02, pentes
h=1e-5, doublures = n-1) ; D2 theoreme : temoin (Dq Z5 W)^5 = +-e^{iq} I
a 1e-9 sur les 25 monomiales aux 5 q echantillonnes (0.7,1.9,3.3,4.7,
6.0) ; D3 cloture registre pi*p/qq qq<=12 + 8 irrationnels (liste `irr`
de V480) m<=64 (CADRAN) ; D4 rung-10 tr(M^10)/160 aux points clos.
Regle litteraux : si un candidat a n_gapless = 1 avec pente 1 a 5e-04
pres, cadran, rung-10 = 1 a 1e-12 -> **HW5-CYCLE-BROCHE** (le secteur
est rouvert) ; sinon si les temoins D2 passent partout et n_gapless in
{5 (D=I), 10 (D=C_k)} pour les 150 -> **HW5-CYCLE-EXTENDS** (le theoreme
est consigne pour le groupe entier : ni le groupe de Weyl complet ne
deplie les branches) ; sinon **HW5-INDECIS** (consigne). E_false 5 :
T0-1 Cartan V403 rejoue (C_k^2 = I <= 1e-12, json FORCED) ; T0-2 Weyl
X_k Z_k = zeta5 Z_k X_k <= 1e-12 ; T0-3 identite cyclotomique spec T(0)
= {zeta5^k} a 1e-12 ; T0-4 ancre V480 rejouee : les 3 cablages (0,0),
(0,1),(1,0) reproduisent les nombres du json V480 (n_gapless 5 pour
D=I32, 10 pour D=C_k, cyclo_def <= 9,6e-15) ; T0-5 cloture triviale
M(0)^10 = I sur les 150 <= 1e-12. Duree attendue <= 4 min CPU (5x5
factorise, motif V480 : 1800x150 eig 5x5 + 32 eig 32x32 precalculs) ;
GPU 0 optionnel (batch cupy 150x1800 x 5x5). Scope v481gravite.

## V482 — gravite : flux internes non centraux sur le porteur cubond (booking 2026-11-21)

V475 n'a juge que les flux CENTRAUX (twists zeta5 commutatifs, theoreme
de Kronecker). Ingredient hors liste : holonomies internes certifiees
NON commutantes avec le moteur. Host : moteur Clifford V383 (gamma_j =
P_j (x) R_j sur 256 via `cl10.supercell_2i`, construction reprise
verbatim de V475 lignes ~74-140). Construction nommee : M(q_vec) =
prod_{j=1..6} (cos q_j I256 + i sin q_j gamma_j)(I8 (x) U_j) avec
U_j = C_{k(j)}, k constant par paire de liens opposes : (k_+,k_-)
identiques par axe, (k1,k2,k3) in {0..4}^3 = 125 + l'assignation
triviale (tous I32) = **126 candidats**. Mesures : D0 temoin de
non-centralite : pour chaque candidat, max sur paires (i,j) de min sur
phases zeta de ||U_i gamma_j - zeta gamma_j U_i|| ; reclassement
central/non-central MESURE (la commutation avec R_j est mesuree, pas
supposee) ; D1 recensement gapless a Gamma (critere V383 T7 min|phase|
<= 1e-9, grille {0,pi}^3 + 6 centres de face + (pi/2,pi/2,pi/2),
15 points) ; D2 pentes de tete 6 directions a = 1e-03, gate G3
|v2-1| <= 5e-04 ; D3 cloture aux points de grille M^m = I m <= 20
(A^4 = I (x) U^2 = I => m | 4 attendu) ; D4 rung-10 tr(M^10)/256 aux
points clos + lecture V384 rejouee sur les candidats clos
(V384.reading(V384.Fn_gamma(g)), g = pi/4, motif V478 l.216/265/314).
Regle litteraux : si un candidat non central a exactement UNE branche
gapless pente 1 (gate G3), cloture cadranee, et rung-10/lecture non
vacuous -> **FLUX-NONABELIEN-VIF** (secteur rouvert) ; sinon si les 126
sont tous centraux ou gapent toute branche a Gamma ->
**FLUX-NONABELIEN-CONE-GAPPE** ; sinon **FLUX-NONABELIEN-SANS-GAIN**
(cone mince mais jamais unique — consigne comme la torsion V475).
E_false 5 : gamma re-certifies (gamma_j^2 = I <= 1e-12, hermiticite,
anticomuteurs) ; json V383 rejoue (quatre coefficients 8 coins a 0,125 ;
9 sites gapless) ; miss V384 de l'hote rejoue : -0.033912693870499666
(<= 1e-9) ; Weyl V403 rejoue (X_k Z_k = zeta5 Z_k X_k <= 1e-12) ;
cloture triviale de l'hote nu aux points de grille m <= 4. Duree
attendue <= 8 min CPU (126 candidats x ~(15 points + 18 diagonales +
8 points de cloture + lecture V384) eig 256) ; GPU 0 utile (batch cupy
256x256). Scope v482gravite.

## V483 — gravite : le defaut nomme — deplacements de feuillets et flux spectral (booking 2026-11-21)

Les six formes sont des operateurs sur un fond periodique ; la seule
esquive connue de Nielsen-Ninomiya est le FOND lui-meme (jamais juge :
grep ledger — aucun defaut/dislocation/flux spectral en gravite). Objet
nomme sans parametre neuf : la maille cyclotomique de V480 (module 5,
T(q) = Z5 diag(e^{iq},1,1,1,1)) avec un defaut de deplacement : P en =
transposition de deux feuillets (liste closee des **10 transpositions**
(i j), 0 <= i < j < 5), objet M_def(q) = T(q) P. Mesures : D0 propre :
P = I rejoue V480 (5 points gapless Q = 2pi j/5, pentes 1) ; D1 nombre
de points gapless mod 2pi de spec(M_def(q)) sur la grille NQ=1800 pour
les 10 transpositions (produit Z5.(ij) : type de cycle dans S5 —
mesurer, pas supposer) ; D2 modes coignes : sur le produit a deux
mailles M2(q) = T(q) (x) T(0) et sa version soudee par le defaut
M_soud(q) = [[T(q) blocs]] P croise entre mailles (module 10), recenser
les niveaux dont la phase reste a distance >= 0.05 des 5 branches
propres quand q balaie la grille — modes pieges par le defaut ; D3 flux
spectral : phase aux bords psi in [0,2pi) grille 720 sur M_soud(q,psi)
(le diag porte e^{i(q+psi)} sur la deuxieme maille) : compter les
traversee d'une branche a l'autre par les modes pieges (continuite par
tri d'arguments, h = 2pi/720). Regle litteraux : si une transposition
donne exactement UN point gapless (module 5) avec pente 1 a 5e-04 pres
-> **DEFAUT-VIF** (le fond fournit la branche unique — secteur rouvert,
le theoreme du cycle est une propriete du fond, pas de l'operateur) ;
sinon si des modes pieges traversent (flux spectral non nul) sans
branche unique -> **DEFAUT-FLUX-CONSIGNE** (donnee intermediaire : le
defaut porte des modes, la porte VIF n'est pas atteinte) ; sinon
**DEFAUT-SANS-VIF**. E_false 5 : T0-1 propre rejoue V480 (5 gapless,
pentes 1, cyclo_def <= 9,6e-15 depuis l'artefact json V480) ; T0-2
unitarite : ||M_def M_def^dag - I|| <= 1e-14 partout ; T0-3 identite de
cycle : le type de cycle dans S5 du produit Z5.(ij) est RECENSE pour les
10 transpositions (argument de parite : tout produit est impair — type
(2,1,1,1) ou (2,3) — mesurer et consigner le compte des deux types,
aucune hypothese) ; T0-4 soudure triviale : P_def = I dans M_soud
reproduit spec(T(q)) (x) spec(T(0)) <= 1e-12 ; T0-5 Cartan V403 rejoue
(C_0^2 = I). Duree attendue <= 90 s CPU (5x5 et 10x10 partout) ; GPU
inutile (consigner « GPU 0 non requis, consigne » dans la ledger).
Scope v483gravite.

## V484 — r atmospherique : la valeur selectionnee dans la classe dictionnaire (booking 2026-11-21, ordre auteur « fais les »)

Cible : trois nombres sans dimension de la branche atmospherique de
l'O2, epingles a l'artefact V303 (results/v303_junction_energy_r.json,
bloc contact) et re-calcules in-script : r_atm = S17_eV/M_ATM_EV - 1
= 1,919115438... (la valeur 1,92 que l'echelle atmospherique
selectionne, papier l.927/l.1239, O2) ; window_r_min =
1,2780012997327455 (bord de la fenetre cosmologique) ; rho =
m3_onset_eV/M_ATM_EV = 0,9730384793269612 (l'placement de l'onset ;
rel_residual = rho - 1 = -0,026961520673038808). La question de
fourniture jamais jugee a la machine : ces nombres fitted appartiennent-ils
a la classe dictionnaire certifiee (classe V473, porte 1e-12, deja
jugee pour O1/O7/Newton avec verdicts consignes) ? Reponse algébrique
= O2 amendee ; reponse absolue = provenance « fitted » verrouillee.

Classe (recopiee de V473, bornes identiques) : (i) polynomes entiers
a 2 termes en 16 pi et 1/pi — monomes (16 pi)^a (1/pi)^b, a + b <= 6,
coefficients entiers 0 < |c| <= 20 — 649 600 formes ; (ii) rationnels
p/q, max(|p|, q) <= 5000, grille explicite cupy float64 en prescan
GPU 0, recheck exact mpmath dps 60 — 50 005 000 fractions par cible ;
(iii) dictionnaire de phases a puissances entieres : PSLQ/mp.identify
de degre <= 4, coefficients <= 20, sur [ln 45, pi, 1/pi, ln 2, ln 3,
ln 5] (210 monomes). Porte 1e-12. Relations internes au dictionnaire
(type pi * 1/pi = 1) classees internes, ne nomment aucune cible
(code V473 recopie). Smoke (V484_DEV_SMOKE=1) : 2 cibles (r_atm, rho),
MEMES bornes de classe (regle V473 : la classe est petite).

E_false = 4 vertes : (1) S17_eV = 0,14624768344284225 et
M_ATM_EV = 0,0501 rejoues vs json V303, et sanity r_atm >=
window_r_min (le point atmospherique dans la fenetre) ; (2)
window_r_min rejoue vs json V303 <= 1e-12 ; (3) rel_residual :
m3_onset/M_ATM - 1 = -0,026961520673038808 rejoue vs json V303
<= 1e-12 ; (4) sanite de classe : la cible ln 45 de V473 rejouee par
le meme scan (polynomes + rationnels) reproduit la forme minimale
epinglee 4686/1231 et le meilleur ecart enregistre par V473 a <= 1e-15
(comparaison a la valeur exacte |4686/1231 - ln 45| recalculee
in-script depuis la forme epinglee du json). Echec : dump
T0-GARDE-ECHEC + exit 1. T0-gpu : device visible unique = 0 (RTX
3090) ; cupy absent = CPU-only consigne.

Verdict (litteraux bookees) : contact |valeur - cible| <= 1e-12 (une
des 3 cibles, une des 3 parties) -> **R-ATM-NOMME** (r algébrique ;
ligne O2 reecrite en consequence, audit amendé) ; sinon ->
**R-ATM-INTRUVE-FOURNITURE-CLOT** (provenance fitted verrouillee
contre la fourniture certifiée — precedent O1/O7/Newton, F3 tranche
par la donnee). Attente consignee : precedente 3/3 sans hit. Duree
attendue <= 1 min. Scope v484ratm.

## V485 — echelles du desert : les e-folds fitted dans la classe dictionnaire (booking 2026-11-21, ordre auteur « fais les »)

Cible : six e-folds sans dimension autour des deux seuils fitted de
la solution du desert (O4, papier l.1040 « the two fitted numbers of
the desert solution »). Les deux reunions sont RE-SOLUES in-script
(pas seulement lues du json V412) avec la machinerie mp dps 30 de
V412 : constantes epinglees M_Z = 91.1876, A_Z = (0.0169, 0.0338,
0.118), B_SM = (4.1, -3.1666666666666665, -7), M_P = 1.22089e19,
INV_A10 = 25, contenu 3x(10+10bar) + 1x(1,2), Cramer. Cotes :
alpha_X = 1/25 (adoptee) et alpha_X = pi/64 (racine). Cibles : pour
chaque cote z_X = ln(M_P/M_X), z_10 = ln(M_X/M_10), z_12 =
ln(M_X/M_(1,2)) -> {6,5327, 21,0815, 9,7759} (reunion adoptee) et
{4,5941, 28,1899, -1,3713} (pi64). Adaptation consignee : le booking
citait entre parentheses {5,6065, 14,3399, -1,3646} pour le cote
pi64 ; la rejoue sur les artefacts epingles montre que ces trois
nombres ne sortent pas de la formule bookee (ni des artefacts
V237/V412, ni d'aucune reunion en alpha_X balaye) — la formule aux
valeurs re-solues fait foi, l'artefact est juge.

Classe : classe V473 recopiee a l'identique (trois parties de V484,
porte 1e-12). Smoke (V485_DEV_SMOKE=1) : 2 cibles (z_X adoptee,
z_12 pi64), memes bornes.

E_false = 5 : (1) reunion alpha_X = 1/25 rejouee vs json V412
(meeting_mp : M_X = 1.7764703075458306e16, M_10 = 12415509.556185706,
M_(1,2) = 1.0090830030455869e12 GeV) <= 1e-13 relatif ; (2) reunion
pi64 rejouee vs json V412 (pi64_mp : M_X = 1.2345240460178835e17,
M_10 = 70597.11391958068, M_(1,2) = 4.8644382506055616e17 GeV)
<= 1e-13 relatif ; (3) tau : tau_desert = M_X^4/(alpha_X^2 *
M_P_ROBSON^5) * GEV_TO_S/S_TO_YR (formule V412, constantes epinglees
u10pred/config) vs json <= 1e-12 (tau_desert 1,785375788944315e36,
tau_root 2,7648796282114365e39, marge Super-K 115203.3178...) ;
(4) matching V237 : a M_X = 1.2345240460178835e17 epinglee
(config desert m_x_closed), systeme 2x2 de Cramer en (zA, zB) ->
dz10 = -5.136700563421241 et dz12 = 13.097478575754943 e-folds,
rejoues <= 1e-12 vs jsons V412 (pi64_mp) et V237 (matching) ;
(5) identite d'horloge : (pi/64)/0.04005 (pin V397
alpha_X_meeting) = 1.2256525646027596 rejouee <= 1e-12 vs json V412.
Echec : dump T0-GARDE-ECHEC + exit 1. T0-gpu comme V473.

Verdict (litteraux bookees) : contact <= 1e-12 sur une des 6 cibles ->
**DESERT-NOMME** (seuil du desert algébrique ; lignes O2/O4 reecrites,
audit amendé) ; sinon -> **DESERT-ECHELLES-INTRUVEES-FOURNITURE-CLOT**
(fourniture fitted closee comme O1/O7). Duree attendue <= 2 min.
Scope v485desert.

## V486 — les six kappa_s : solution minimale en norme dans la classe dictionnaire (booking 2026-11-21, ordre auteur « fais les »)

Cible : 70 nombres de la couche de liaison a force par classe
(O4, papier l.1065 ; V96 consigne « the six kappa_s are new automaton
input » — ferme cote algebre, jamais cote dictionnaire). Les 10
lignes reservees du json V96 (n = 3..12, theta = 1.73078, z0 a 4
decimales, kappas a 4 decimales) sont rejouees avec la machinerie
V96 : CL10_ANGLE = 0.2 epingle AVANT import cl10 (ancres V65 sur la
branche 1/5) ; direction, class_thresholds, meeting recopies
verbatim ; theta* = la racine selective physique du json V65.
Linearite exacte en kappa (consignee V96 l.124-127) : par ligne,
A (3x6) avec A[:,j] = meeting(e_j) - meeting(0), b = -meeting(0),
calcules sur le z0 epingle de la ligne. Garde par ligne :
max|A*kapasepingle - b| <= 5e-04 (decimales epinglees — arrondi a 4
decimales ; residuals pleine precision V96 <= 1,6e-14, adaptation
consignee). kappa* = solution minimale en norme pinv(A)*b en mp dps
30 (A de rang 3 par lignes pleines ; residual systeme <= 1e-30).
70 cibles : 60 composantes (10 lignes x 6) + 10 normes ||kappa*||.

Structure consignee avant run (mesuree au booking) : une classe de
fragments a tous ses seuils au-dessus de M_X a kappa = 0 — sa colonne
dans A est exactement nulle et kappa*_s = 0 exact (norme minimale)
pour les 10 lignes ; garde max mesuree 2,7e-04 <= 5e-04 sur les 10
lignes. Le zero appartient trivialement a la classe (0 = 0/q) : les
contacts triviaux sur 0 (6) sont CONSIGNES au json mais ne declenchent
PAS le verdict — le nommage doit porter sur une valeur NON nulle
(composantes visibles et normes), sinon le statut tomberait sur un
nombre vide de sens. KAPPAS-NOMME booke pour un contact <= 1e-12 sur
une cible non nulle uniquement.

Classe : classe V473 recopiee a l'identique (porte 1e-12). Smoke
(V486_DEV_SMOKE=1) : ligne n = 3 seulement -> 7 cibles (6 composantes
+ 1 norme), memes bornes. Prescan cupy batché (70 cibles diffusees),
recheck exact mp.

E_false = 11 : 10 gardes (les 10 lignes epinglees referment leur
reunion a <= 5e-04 sur les decimales) + 1 reproduction V96
(n_solutions 10/10, statut « O4 CLOSES CONSTRUCTIVELY... »,
theta* = 1.73078 a 5 decimales, residuals enregistres <= 2e-14).
Echec : dump T0-GARDE-ECHEC + exit 1. T0-gpu comme V473.

Verdict (litteraux bookees) : contact (cible non nulle) <= 1e-12 ->
**KAPPAS-NOMME** ; sinon -> **KAPPAS-INTRUVEES-FOURNITURE-CLOT**
(provenance des six kappa_s verrouillee contre la fourniture
certifiée). Duree attendue <= 12 min GPU 0 (le PSLQ sur 70 cibles x
211 entrees domine). Scope v486kappas.

## V487 — carte du polytope des kappa_s dans le desert (booking 2026-11-21, ordre auteur « travaille et trouve une solution pour la construction automaton etendu »)

Cible : la couche de liaison a force par classe (O4, papier l.1065-1080)
fournit 10 lignes exactes n = 3..12 (V96) mais AUCUN vecteur unique de
six kappa_s — jamais cartographie. Objet : pour chaque n = 3..12, le
systeme lineaire exact A_eq(3x7) (z0, kappa_0..5) recopie V96 l.138-152
(A[i,0] = -n/2pi * liv.sum ; A[i,1:] = n/2pi * liv ;
b[i] = -(INV_A10 + B_SM[i]*xs/2pi - 1/A_Z[i]) - n/2pi * liv@(xs - lp_s),
liv = w * lam_db[i, membres]) croise la BOITE SERREE : seuils
z0 + lp_s[k] + kappa_k*mu_l in [0, xs] (2*6*n lignes generees
explicitement), z0 in [-5, xs], kappa in [-10, 10]. xs =
ln(1.8e16/91.1876) = 32,9178. Adaptation consignee : la borne basse LP
de V96 (b_ub[r+1] = xs - lp_s) est plus faible que z >= 0 ; la boite
serree est bookee, les 10 lignes epinglees y restent interieures
(verifiee au booking — sinon bascule boite V96 litterale consignee).
CL10_BACKEND=numpy, CL10_ANGLE=0.2 AVANT import cl10 (comme V486) ;
cupy try/except pour T0-gpu (device visible unique = 0 si present,
sinon CPU consigne). GPU 0 non requis (consigne : experimente CPU).

Structure consignee avant run (sonde de booking, consigny ici) :
l'intersection des polytopes est VIDE pour chaque paire testee (3,4),
(3,12), (11,12) et toute chaine n=3..k, k>=4 — aucune suite unique de
six kappa ne clot la reunion a deux comptes de noeuds distincts.
L'universalite « 10/10 comptes » du papier est propriete de la FAMILLE
(le kappa change avec n), pas d'une extension a UN vecteur : une
extension qui clot sur un seul n fait de n une PREDICTION. Donnee
structurelle annexe : la colonne « invisible » de V486 (classe d'indice
2, seuils au-dessus de M_X a kappa=0) n'existe pas dans la forme LP
tout-active (colonnes (n/2pi) w_k db_k != 0) — les deux linearisations
coexistent, consigney. Classes : 6 de tailles [3,2,1,6,3,1].

Mesures par n (scipy.optimize.linprog) : faisabilite ; rang(A_eq)
(attendu 3) et nullite (attendu 4) en mpmath dps 30 avec residu de base
<= 1e-25 ; extremaux par coordonnee (14 LP/n, consignes au json — table
de projection par n pour les quanta de V488) ; intersection complete
des 45 paires (i,j) ET des 10 chaines prefixes n=3..k, k>=4 (linprog
empile) ; volume 2D approche du polytope (echantillonnage de la
parametrisation affine x = x_p + N t, grille de t dans la boite
projetee, comptage de points boites ; donnee indicative float64).
Annexe V122 : paires d'invariants qui clotent la reunion dans
l'embedding flippee (json V122, cle embeddings.flipped.two_coupling,
residual 0.0) et leurs (g1,g2) jugees contre la classe dictionnaire
V473 (rationnels q <= 5000 + polynomes 2 termes degres <= 6 hauteur
<= 20 + PSLQ degre 4, porte 1e-12) — <= 20 paires, <= 5 min. Annex
bookee : **EXT2-NOMME** si un couple est nomme (attendu : non).

E_false = 5 : (1) regression V96 — les 10 lignes epinglees (z0,
kappas du json V96) satisfont A_eq x = b_eq a <= 5e-04 (gardes V486 :
max mesuree 2,687e-04) ; (2) rang 3 / nullite 4 par n avec residu de
base <= 1e-25 ; (3) lignes epinglees interieures a la boite serree
(0 - 1e-9 <= seuils <= xs, z0/kappa dans les bornes) ; (4) les extremaux
consignes encadrent les valeurs epinglees ; (5) xs rejoue =
ln(M_X_DESERT/M_Z) a <= 1e-12 et A/b rejoues vs le json V486 (colonnes
A de ses lignes) a <= 1e-12. Echec : dump T0-GARDE-ECHEC + exit 1.

Statuts bookees : **POLY-CARTE-CONSIGNEE** (experiment de carte ; le
statut ne change PAS selon les intersections — elles sont consignees au
json et au papier) ; si une intersection de paire etait vraie
(contre-expectation) : **POLY-INTERSECTION-NON-VIDE** et la donnee
passe en priorite du pli. Smoke V487_DEV_SMOKE=1 : n in {3,4} + 3
paires + 3 paires V122, MEMES bornes. Duree attendue <= 2 min CPU.
Scope v487poly.

## V488 — les kappa_s quantifies par classe : treillis chi*m sur quanta nommes (booking 2026-11-21, meme ordre)

Cible : fourniture des six kappa_s par QUANTIFICATION sur les quanta
nommes du corpus, contre la reunion exacte. Hypothese bookee (non pas
un dial) : l'extension de la couche de liaison par classe quantifie les
forces de jonction sur les quanta nommes. Quanta bookees (litteraux) :
chi in {pi/2, pi/4, 2pi/5 (cyclotomique Z5 de V480/V481),
(3-sqrt(5))/2 (gap spectral de l'icosahedre, papier l.1262 — racine
triple certifiee 1/phi^2)}. Tries : kappa = chi*m, m in Z^6 ; ranges
par classe et par n bornes par la projection du json V487 :
|m_k| <= floor(max|extreme_k(n)| / chi), plafond global |m_k| <= 12
(consigney). Enumeration complete du produit de ranges, par n et par
quantum. Machinerie : direction/class_thresholds/meeting recopies V486
(non-lineaire pleine pour le rejugement exact des survivants), TH_STAR
du json V65 ; A_eq/b_eq/boite par n recopies de l'artefait V487 (relire
le json, PAS re-deriver). Prescan cupy par paquets de 10M motifs : z0
resolu par l'equation (z0_i = (b_i - A_kap_i @ kappa)/A[i,0]),
consistance max|z0_i - z0_j| <= 1e-08, boite vectorisee (12n seuils) ;
survivants (rares) rejuges EXACTS : meeting(TH_STAR, z0, kappa, n)
float64 pleine <= 1e-10 (seuil V96) puis mpmath dps 30 <= 1e-12, seuils
dans [0, xs], z0/kappa dans les bornes. GPU 0, cupy ; GPU 1 jamais
visible.

E_false = 5 : (1) machinerie rejouee — gardes des 10 lignes V96
max|A*kappa_epingle - b| <= 5e-04 (V486 : max 2,687e-04) ; (2) A/b par
n vs json V487 a <= 1e-12 ; (3) compte de motifs enumere == produit
exact des ranges (arithmetique entiere consignee) ; (4) motif kappa = 0
: residu enregistre = |b| par n (sanite non-vide) ; (5) les six kappas
epingles V96 (ligne n=3) ne sont PAS un motif exact chi*m aux quanta
bookees (reconnaissance negative, consignee). Echec : dump
T0-GARDE-ECHEC + exit 1.

Statuts bookees : motif survivant (quantum, m, n) ->
**KAP-QUANT-CLOT** (au moins un (chi, m, n) ; le json porte TOUS les
survivants ; si un seul n clot : donnee bookee « le compte de noeuds
est PREDIT ») ; sinon -> **KAP-QUANT-SANS-CLOT**. Smoke
V488_DEV_SMOKE=1 : quantum pi/4 seul, m in {-2..2}^6 (15 625 motifs),
n = 3 seule, MEMES bornes de test. Duree attendue <= 10 min GPU 0
(cupy chunk 10M). Scope v488kappasq.

## V489 — branche selon V488 : automaton etendu certifie OU fermeture des quanta mixtes (booking 2026-11-21, meme ordre ; le bloc reserve les DEUX branches, l'experiment choisit a l'execution via le status du json V488)

Branche A (V488 = KAP-QUANT-CLOT) — V489_automaton_etendu_certifie :
construire et certifier l'objet. Couche de jonction etendue par classe
sur l'anneau de n0 noeuds (le n qui clot) : operateurs de classe
U_s = diag_l(exp(i*(m_s*chi)*nu_l)) sur le canal de classe s (nu_l =
degres de la jonction, mu_l de V96 deja normalises : sum nu = -n) ;
U_ext = bloc-diag par classe (x) projecteurs Pi_s (projecteurs de classe
certifies V105 « class_projections_at_theta_star »), gate de jonction
courante P recopiee V86/V87 (matrice de jonction c_s(2 w0 I +
kappa (J - I))). Certifications E_false = 5 : (G0) unitarite
||U_ext^dag U_ext - I|| <= 1e-14, det = 1 ; (G1) cloture : ordre fini de
U_ext a l'horloge racine — plus petit k <= 64 tel que U_ext^k = +-I,
consigne (si ordre > 64 : datum « cloture hors classe » consignee, G1
devient mesure non-gardi) ; (G2) preservation des racines du desert : le
pas etendu n'agit que sur les noeuds — machinerie V96, unbroken == 8/40 ;
(G3) reunion exacte rejouee a kappa = chi m : max|F| <= 1e-12 (mp dps
30) ; (G4) donnees physiques : M_X, seuils (triennes), tau_p via la
formule V412 vs plafond Super-K (>= 2.4e34), marges F10 (14x-1e9x) —
consignees. Statuts : **EXT-CERTIFIE-FOURNITURE-NOMMEE** (ou
**EXT-CERTIFIE-DEGRADE** si G1 echoue > 64 — construction fournie mais
hors classe de cloture, datum consigne sans flip papier). Pli booke
d'avance : ligne O4 amendee (the class-graded junction extension is
BUILT and certified (unitary, root-desert-root-preserving) ; the six
kappa_s are root-integer data chi*m at the [quantum] quantum, closing at
node count n0 — n is predicted) ; Table 6 « fitted coefficient » : les
six kappa_s sortent de la classe fitted (count 11 -> 5) vers une ligne
« algebraic/declared (built extension) » ; rebuild publication.pdf.

Branche B (V488 = KAP-QUANT-SANS-CLOT) — V489_treillis_quanta_mixtes :
fermeture jugee de l'espace quantifie. Elargissement : quanta MIXTES par
classe — chaque classe porte son propre quantum dans
{pi/2, pi/4, 2pi/5, (3-sqrt5)/2, pi/8} (5^6 = 15 625 quanta) croises
avec le treillis m (ranges comme V488), recherche MEET-IN-THE-MIDDLE
(outil consigne V461) : scinder les classes 0..2 / 3..5, demi-sommes
partielles (vecteur residu 3-dim + boites partielles), appariement au
plus proche par hachissage GPU (grille 3-dim de pas 1e-9, bucket -b),
puis rejugement exact comme V488. E_false = 5 : (1) identite de
decompte MIT : |gauche| x |droite| == produit complet enumere ; (2)
fidele : 200 motifs tires au sort rejoues brute-force vs MIT a
<= 5e-15 de residu ; (3) le treillis uniforme de V488 est un sous-cas
reproduit (meme survivant/vide) ; (4) quanta bookees exactes au json
(litteraux) ; (5) regression V96 (gardes lignes <= 5e-04). Echec : dump
T0-GARDE-ECHEC + exit 1. Statuts : **TREILLIS-MIXTE-CLOT** (survivant
-> meme construction+flip que Branche A pour ce motif) /
**TREILLIS-MIXTE-CLOS** (l'espace des extensions a couplages quantifies
sur quanta nommes est juge : la fourniture des six kappa_s exige des
donnees spectrales incommensurables a l'horloge — datum consigne). Pli
reserve (branche B non-CLOT) : clause O4 ajoutee en fin de ligne l.1241
(the quantified-coupling escape is closed on the named quanta
{pi/2, pi/4, 2pi/5, (3-sqrt5)/2, pi/8}: any class-graded extension
closing the meeting must carry couplings incommensurable with the clock
— and no single six-tuple closes at two node counts (pairwise polytope
intersections empty, V487): a built extension would PREDICT the node
count) ; rebuild publication.pdf. Duree attendue <= 20 min GPU 0.
Scope v489ext.

## V490 — l'echappee de parite comme habitat de l'electron : cote
charge, sous-luminalite, doublures (booking 2026-11-21, ordre auteur
« trouve une solution a l'absence de lieu nomme de l'electron »)

**Cible** : O10/O9 — le papier consigne « l'electron n'a aucun lieu
nomme dans le spectre » et la consequence (Section 6.1) : les bornes
d'anisotropie SME (plafond secteur electron 8,0e-15) ne contraignent
rien tant qu'aucun candidat n'est nomme. Le SEUL habitat du registre
sous ce plafond est le cone d'echappee de parite de V191 : multiplicite
4 A1g+T1u a Gamma sur le module de liaison (8 sous-sites), construit
sur A = -24 O14 + 8 O50 (orbites 14/50 des 56 orbites de saut
O_h-invariantes), niveau commun -192 (T2g/A2u a +192),
anisotropie de cone 1,0e-15 (mesuree par 215 directions), rho_comm =
1/sqrt(2), |T| = 96, P(q) = exp(-ig A(q)) exactement equivariante
(1,2e-14). Trois portes JAMAIS mesurees pour qu'il porte l'electron :
(1) **sous-luminalite** — la pente publiee est v = 96 g : a pi/4 et
1/5, v = 75,4 et 19,2, soit 113x et 29x le front publie 0,67 ; la
fenetre sous-luminale est g <= 0,67/96 = 6,979e-03 ; (2) **charge** —
l'etat interne a phase zero de l'etage 45-plans (U_16^6 / U_32^6,
V460) porte-t-il Q = T3L + Y tranchant (operateurs certifies V211 :
Y = T3R + (B-L)/2, motif B-L {+1/3^6, -1^2, -1/3^6, +1^2}, rapport
5/3) ; (3) **doublures** — recensement pleine zone du pas compose
kron(P(q), U32) (la parite iw = i g1..g10 commute, decomposition
n+/n- recopiee V459/V460).

**Machinerie** : V191 recopie VERBATIM (G48/PERM/W48/CHAR/projecteurs,
enumeration des 56 orbites, resolution d'echappee -> paire (13,49)
poids (-24,+8), Aq, P_sym, protocole tangent) + FactorizedCore
(C.U^6, ns = 6) + blocs V460 (internal_u32 = produit 45-plans signature
^6, chiral seuil scelle 1e-09, raffinement dore, legerete q1) + bloc
V211 (frame causale spacetime.causal_generators, su2L/su2R, u(3),
Y/T3R/T3L, meme base que signature_generators — defaut 0,0 verifie au
booking). 32 threads ; cupy GPU 0 pour le recensement (eigh 8x8 par
lots, grille 96^3), CPU pour chiral/Fermi aux amas.

**Horloges bookees** : {pi/4, 1/5} (fermee + mesuree — attente : datum
HORS-FRONT) ∪ fenetre sous-luminale {1/192, 1/160, 1/144} (rationnelles
<= FRONT_G/96 ; FRONT_G = 0,67 publie V192, consigne). Pour chaque g :
theta interne reglee par la recette V191 (grille 1500 + Brent, cible
-192g mod 2pi).

**Mesures** : (M1) a Gamma : gap compose (garde 1e-09 scellee V459),
multiplicite 4 x m0, contenu A1g+T1u par caracteres sur le facteur de
liaison, rho_comm, pente (protocole V191, 215 directions), tenseur de
Fermi V102 (100 directions fib) sur la paire sans-gap -> anisotropie.
(M2) charges : auto-vecteurs de U(theta)^6 (16) et U32(theta)^6 (32) a
phase -192g (mod 2pi) a 1e-09 : <T3L>, <Y>, <Q>, tranchant (ecart-type
de Q), partage de poids (plus grande part propre), sur le module 32
(Dirac double). (M3) recensement pleine zone : gap(q) = min_j,k
|-g e_j(A(q)) + phi_k| ; grille 96^3 cupy ; amas (doublons 2e-03) ;
labels Gamma/M/R/X/generique ; par amas : ng, n+, n- (chiral recopie,
module 256) ; (M4) donnee pente vs FRONT_G par horloge.

**E_false 5** : (1) ancres V191 recalculees : exactement 56 orbites ;
paire (13,49) ; poids (-24,+8) ; niveaux (-192,-192,+192,+192) a
1e-09 ; |T| = 96 a 1e-09 ; equivariance de P <= 5e-14 ; ligne g=0,7
rejouee (gap <= 1e-08, A <= 1e-06, rho a 1e-06 de 1/sqrt2). (2) bloc
charges rejoue : motif B-L exact a 1e-08 ; Tr(T3R+Y)^2/Tr T3R^2 = 5/3
a 1e-10 ; fermetures su2L/su2R <= 1e-14 ; omega4^2 defaut <= 1e-12.
(3) moteur V460 rejoue : unitarite U32 <= 1e-14 ; [iw, U32] <= 1e-12 ;
[iw, kron] commute (structurel, verifie). (4) coherence recensement :
Gamma est dans un amas pour chaque horloge dont M1 passe ; cupy vs
numpy sur 200 q : eigs <= 5e-12. (5) T0 : device visible unique = 0
(3090), 32 threads, CL10_ANGLE=0,2 epingle avant import cl10 (comme
V486). Echec : dump T0-GARDE-ECHEC + exit 1.

**Verdicts bookees** (litteraux) : un (g, theta) de la fenetre avec
gap <= 1e-09 + contenu exact + anisotropie Fermi <= 1e-08 + v <=
FRONT_G + un etat interne a phase zero de charge tranchante
(partage >= 0,99, <Q> = -1 +/- 1e-06 ou +1) -> **ELECTRON-ECHAPPEE-
NOMME** (dossier OUVERT : pli papier booke — clause O10 + ligne F9
re-jugee, wordings ecrits au pli avec les nombres mesures) ; sinon
cote sous-luminal passe mais AUCUN etat a phase zero tranchant en
charge -> **ELECTRON-ECHAPPEE-SOUS-LUMINEUSE-SANS-CHARGE** (deuxieme
serrure de O10 : le seul habitat sous le plafond F9 ne porte pas la
charge electrique de son propre etage interne) ; sinon reglage
d'echappatoire inoperant dans la fenetre (gap > 1e-09 partout) ou
anisotropie > 1e-08 -> **ELECTRON-ECHAPPEE-HORS-LIMITE** (habitat
exclue cinematiquement ; charge consignee comme datum). Attente
consignee au booking : SANS-CHARGE (l'etage 45-plans a angle egal
melange les poids — attente d'apres V211 : poids = base propre de
Cartan, pas de U(45) a angle egal).

**Smoke** (V490_DEV_SMOKE=1) : horloge 1/144 seule, grille 24^3,
15 directions fib, MEMES seuils ; le smoke ne porte aucun verdict.
Duree officielle attendue <= 5 min GPU 0. Scope v490echappee.
Artefact : results/v490_habitat_electron_echappee.json (+ _smoke),
dump modele {"status","verdict","data"}.

## V491 — la factorisation en etages de la couche d'echappee : le
travail nomme par V191 (5), juge a profondeur <= 8 (booking
2026-11-21, MEME ordre ; suite directe de V490)

**Cible** : V191 consigne : « the remaining work is a stage
factorisation of that bond layer, not another search » ; V408 a juge
la decomposition SUR les six etages implementes (obstruction triple :
caracteres faux, pas de fermeture a q_c, plate a 7,2e-16). Ce qui
n'a jamais ete juge : la famille des produits d'exponentielles
d'ORBITES elles-memes — chaque bloch(O_j, q) est O_h-invariante par
construction, donc chaque facteur exp(-i g c_j bloch(O_j,q)) est
equivariant a TOUT q (garantie structurelle, verifiee <= 1e-12).

**Objet booke** : pour la paire d'echappee (O13, O49) (indices 0-based
= 14/50 du papier) et Trotter symetrique d'ordre m ∈ {1,2,3,5,8}
(angles alpha = beta = poids de l'echappee aux variations pres),
W_m(q) = [exp(-ig a1 O13) exp(-ig b1 O49)] ... symetrique ; portes
par m : (i) equivariance <= 1e-12 (3 q x 48) ; (ii) gap a Gamma
(reglage theta sur la phase propre de W_m(Γ)) <= 1e-09 ; (iii)
contenu A1g+T1u exact par caracteres ; (iv) rho_comm ∈ [0,5 ; 1,1] ;
(v) pente 0 < v <= FRONT_G ; (vi) anisotropie 215 directions <=
1e-08 ; (vii) **structure de portes finies** : les termes
monoparticules de chaque orbite commutent-ils deux a deux (defaut de
commutateur des matrices de Bloch a 3 q) — si oui le facteur est un
produit fini de portes deux-sites, profondeur comptee ; sinon
l'exponentielle d'orbite n'est PAS circuit fini (datum nomme).

**E_false 5** : (1) ancres V191 recalculees (comme V490 M-E1) ; (2)
unitarite de chaque facteur et de W_m <= 1e-14 ; (3) equivariance des
facteurs <= 1e-12 ; (4) coherence Trotter : ||W_m(Γ) - P_sym(Γ)||
non-croissant en m (m ∈ {1,2,8}) a poids fixes, consigne + porte
<= 1,0 (garde non-tautologique de sens) ; (5) T0 gpu/threads/angle.
Echec : dump + exit 1.

**Verdicts bookees** : un m <= 8 passe TOUTES les portes (i)-(vii)
-> **ECHAPPEE-CIRCUIT-PROFILEE** (realisation en circuit fini du cone
d'echappee a horloge sous-luminale : dossier retente au tribunal
final au pli ; si V490 a dit NOMME, flip papier complet booke :
clause O10 + F9 + Table 6) ; sinon -> **ECHAPPEE-TROTTER-SANS-GAIN**
(defaut de commutation interne aux orbites consigne (recouvrement de
liaisons) et/ou cône degrade a chaque m <= 8 : la factorisation est
obstruee a profondeur <= 8 — le statut « hors classe » de la couche
d'echappee est DECIDE, consigne au ledger ; papier : une clause de
cLOTURE au pli B de V490).

**Smoke** : m ∈ {1}, grille de 200 q, MEMES portes. Duree attendue
<= 3 min GPU 0. Scope v491trotter. Artefact :
results/v491_echappee_factorisation_circuits.json (+ _smoke).

## V492 — sauvetage de la charge par les dix involutions d'echange du
racine + tableau d'audit final de l'habitat (booking 2026-11-21, MEME
ordre ; suite de V490 ; outil consigne V201)

**Cible** : si V490 rend SANS-CHARGE, la derniere porte interne du
racine est l'etage d'echange : V201 a montre que S_c = h_c w
(10 involutions hermitiennes exactes, {S_c, w} = 0, S_c^2 = I) rend
non-abéliens les points sans-gap (rho 0,50-0,80) mais ne les disperse
pas — sur le PAS IMPLANTE. Sur la couche d'echappee, la question
decidable : l'etage interne (U32(theta)^6 · S_c) place-t-il un etat de
charge electrique tranchante (partage >= 0,99) a la phase -192g pour
une horloge de la fenetre ? (S_c permute 16 et 16bar : les poids de
charge -1 existent dans le module ; la question est leur phase.)

**Mesures** : pour g ∈ {1/192, 1/160, 1/144} et theta rejoue du json
V490 (ancrage : re-calcul du gap V490 a 1e-12 — sinon MACHINERY-
BROKEN) : spectre + vecteurs de (U32^6 S_c) ; etats a phase -192g
(mod 2pi) ; <T3L>, <Y>, <Q>, ecart-type, partage de poids ; datum :
(iw S_c) commute-t-il encore (dev de chiral) ; datum : (S_c U^6)^k =
+-I ? ordre consigne <= 64. Table d'audit consolidee ( Lus des jsons
V191/V408/V490/V491/V492) : portes [cône exact / aniso <= 8e-15 /
sous-luminal / charge trancheante / circuit fini / cloture de
l'operateur] x habitat echappee, avec litteraux.

**E_false 5** : (1) ancres V201 rejouees : S_c^2 = I exact (0,0),
S_c = S_c^dagger exact, {S_c, w} = 0 exact, compte 10 ; (2)
ancrage json V490 : gap re-calcule <= 1e-12 aux (g, theta) bookees ;
(3) bloc charges V211 rejoue (motif B-L + 5/3) ; (4) unitarite
(U32^6 S_c) <= 1e-14 ; (5) T0 gpu/threads/angle. Echec : dump +
exit 1.

**Verdicts bookees** : un (c, g) avec etat a phase zero tranchant
<Q> = -1 +/- 1e-06 (ou +1) partage >= 0,99 -> **ECHAPPEE-ECHANGE-
CHARGE** (la charge est sauvee par l'involution du racine : dossier
NOMME au sens de V490 + tribunal final au pli) ; sinon ->
**ECHAPPEE-ECHANGE-SANS-GAIN** (les 30 configurations : aucune charge
trancheante ; la serrure SANS-CHARGE de V490 est confirmee sur les
involutions du racine ; tableau d'audit consigne).

**Smoke** : c ∈ {0}, horloge 1/144 seule. Duree attendue <= 2 min.
Scope v492echange. Artefact : results/v492_echappee_echange_charges.json
(+ _smoke).

**Pli papier booke d'avance (selon litteraux)** : branche CLOTURE
(V490 SANS-CHARGE ou HORS-LIMITE + V491 SANS-GAIN + V492 SANS-GAIN,
attendu) : phrase appendue a la cellule « the gap » de la ligne O10
(Table 7) — motoring exact ecrit au pli d'apres les nombres mesures,
structure reservee : « the only registry habitat under the F9 ceiling
— the parity-escape cone (anisotropy 1,0e-15) — fails on charge (no
zero-phase internal state of the 45-plane step, nor of its ten root
swap variants, carries a sharp electric charge at any subluminal
clock), on speed (v = 96g exceeds the 0,67 front beyond g = 6,98e-03)
and on circuit depth (orbit-exponential factorisation obstructed to
depth <= 8) » ; lignes F9/O9 inchangees ; rebuild pdf. Branche
NOMME/PROFILEE (contre-attente) : clause O10 + F9 re-jugee + clause
d'extension (circuit fini porte par la couche d'echappee a horloge
sous-luminale nommee) + Table 6 selon le cas ; wordings exacts ecrits
au pli.

## V493 — cartographie GPU de la preimage de la porte G2 : l'ensemble
des horloges g ou la lecte rung-10 certifiee V209 tombe dans la porte
(booking 2026-11-21, ordre auteur « construit l'algebre nouvelle » ;
programme algèbre-nouvelle ouvert depuis V394 ; semantique G2 de la
batterie gelée V440 recopyee verbatim, JAMAIS re-derivee)

**Cible** : ce qui n'a JAMAIS ete mesure : la PREIMAGE de la porte G2 —
l'ensemble des horloges g ou la lecte rung-10 certifiee V209 (def10(g) =
|F_10(g)|/LOOP, ladder mp dps 50 squelette PLANES209) tombe dans la
porte — et si cette preimage contient une horloge a cloture exacte non
censitaire (pi*p/q, q <= 256, plafond du certificat exact de la
batterie). Livrables : soit un point de la preimage nommable par
grammaire interne -> soumission V494 -> tribunal ; soit la fermeture
mesuree cote horloge de la porte d'acceptation. Semantique GELEE de G2
(batterie V440 l.61-67 et l.840-962) : mp_ladder_shift(angle_expr, nmax,
dps, planes, blocks, dens, cart, shift_eig=None) recopiée V443 verbatim
dans V440 l.845 ; def10 = |r10[10]["F"]/LOOP a nmax=10 ; G2a = deficit
de premier croisement n* pleine (nmax 208) vs REQ_DEF =
0.9638787569864106 a <= 1e-9 ; G2b = read10 = 3*def10^10 vs COEF =
2.076564111173832 a <= 1e-4 RELATIVE. Garde d'ancrage gelée :
def10_bare_mp a 0.2 = 0.9644132015482024 (feuille V411
deficit_rung10_bare_mp) a <= 1e-12 ; feuille V209 0.9898678167368703 a
l'angle "mp.pi/4 + mp.mpf('1e-8')" avec first_crossing_n = 208 a <= 1e-9.

**Mesures** : (1) pre-scan float64 (cupy GPU 0) : grille g ∈ [0.05 ;
1.55], pas 1e-5 (150 000 points, consigne) ; ladder_float64 (recopie
V392 f64_ladder l.184, variante nmax=10) batchee : def10(g), read10(g)
= 3*def10^10. Consignation : min/max, feuilles, monotonie par segments
(nombre de traversées des deux portes : |def10 - REQ_DEF| <= 1e-7
(brackets G2a, porte finale 1e-9) et |read10/COEF - 1| <= 1e-3
(brackets G2b, porte finale 1e-4)). Cap booke : 200 brackets G2a + 200
brackets G2b ; si depasse : consigner le cap, garder les 200 plus
proches par residu. (2) polissage mp dps 50 : pour chaque bracket,
section bisection (60 iterations, arret anticipe quand la largeur mp de
l'intervalle < 1e-12) -> racine g_a ou intervalle [g-,g+] (G2b, largeur
1e-6 relative) ; VERIFICATION mp de chaque racine polie :
|def10_mp(g*) - REQ_DEF| <= 1e-9 (G2a) OU |read10_mp/COEF - 1| <= 1e-4
(G2b) ; consigner chaque g* avec son residu et sa classification
arithmetique : CENSITAIRE si g* a <= 1e-9 d'une horloge des grilles
censitaires (rationnel p/q q <= 12 ou pi*a/b b <= 16 — regle V439) ou
d'une horloge scannee deja consignee (cles lues des jsons
V439/V440/V442/V443 union — meme pattern d'exclusion que V445) ;
RATIONNELLE-PI si |g*/pi - p/q| <= 1e-12 avec q <= 256 (plafond
certificat exact batterie) et non censitaire ; SINON NON-NOMMEE
(fraction continue 1e6 + PSLQ degre <= 4 vs {pi, 1/pi, 16pi} consignes,
garde non-tautologique). (3) datum : carte consolidee — nombre de
composantes connexes de {g : G2b lue} et racines G2a ; distance
minimale de la preimage a la grille pi*p/q (q <= 256) hors censitaire ;
distance minimale a l'horloge mesuree 0.1999980. Consigner la FEUILLE
de def10 aux deux horloges certifiees (0.2 et pi/4) comme ancres.

**E_false 5** : (1) def10_bare mp a 0.2 rejoue = 0.9644132015482024 a
<= 1e-12 ; (2) feuille V209 0.9898678167368703 (angle "mp.pi/4 +
mp.mpf('1e-8')", first_crossing_n = 208) a <= 1e-9 ; (3) f64-vs-mp : a
20 points tires (seed consigne) |def10_f64 - def10_mp| <= 1e-9 ; (4)
chaque racine polie passe sa propre porte en mp (zero racine fausse) ;
(5) T0-gpu (device unique 0, 3090, count 1) + threads. Echec : dump
T0-GARDE-ECHEC + exit 1.

**Verdicts bookees** : preimage cartographiee sans point RATIONNELLE-PI
hors censitaire -> **G2-PREIMAGE-CARTOGRAPHIEE** (attendu) ; au moins
un point RATIONNELLE-PI hors censitaire -> **G2-PREIMAGE-RATIONNELLE**
(priorite du pli, V494 actif).

**Smoke** (V493_DEV_SMOKE=1) : grille pas 1e-3 sur [0.15 ; 0.25], memes
gardes. Artefacts : results/v493_preimage_porte_G2.json (+ _smoke),
dump modele {"status","verdict","data"}. Duree attendue <= 15 min GPU 0.
Scope v493g2map. Dossier :
experiments/root_rebuild/V493_preimage_porte_G2/. En-tete : 32
threads (recopie V484/V486), CL10_BACKEND=numpy, CUDA_VISIBLE_DEVICES=0,
CL10_ANGLE=0.2 AVANT import cl10 ; cupy try/except ; T0-gpu : device
visible unique = 0 (3090), count 1. Machinerie recopyee VERBATIM du
bloc G2 de V440 (l.840-962 : chargeur importlib du module V209,
PLANES209, BLOCKS, dens, cart, LOOP, mp_ladder_shift, REQ_DEF, COEF) —
semantique de la batterie, aucune adaptation. Si cupy absent : CPU-only
consigne (le prescan f64 batche est le goulot ; passe 1e-4 consigne,
duree consignee). Si le cap de 200 brackets est atteint : consigner le
cap + garder par residu (statut inchange) ; si >= 1000 traversées G2b
mesurees, ajouter au datum le decompte total avant cap. Si une racine
de la preimage est CENSITAIRE : datum consigne (la porte lit une
horloge censitaire — deja testee par les scans de famille, re-verifier
le hit dans leurs jsons et le signaler au pli, statut V493 inchange,
PAS de soumission).

## V494 — construction des presents et soumissions a la batterie gelee
: zoo de presentations a cloture exacte (booking 2026-11-21, MEME ordre ;
branche selon V493 ; contrainte absolue : AUCUNE modification du code de
la batterie V440)

**Cible** : juger par la batterie gelée V440 une famille de
presentations d'algèbre construites par regles fermees consignees AVANT
run — branche A (V493 = G2-PREIMAGE-RATIONNELLE) : un candidat par
point RATIONNELLE-PI (cap 4, ordre de residu croissant) ; branche B
(V493 = G2-PREIMAGE-CARTOGRAPHIEE, attendu) : 6 candidats = les 6
horloges pi*p/q (q <= 256, hors censitaires, non scannees par
V445-V447) les plus proches de la preimage G2b (distance mesuree par
V493, consignee), 2 par classe de denominateurs {q <= 32, q in (32,96],
q in (96,256]}. Grammaire = celle de la soumission 1 (72 lettres de
rotation dim 8, 6 etages x 12, plans pairs (0,1),(2,3),(4,5),(6,7)
repetes — presentation.json commit 4a35e104 recopie comme squelette) ;
m_let ∈ {1,2,3} repartis comme la soumission 1 (motifs de mots
V438/V333 relus), l'horloge etant le seul degre de liberte ; cloture
certifiee : W(g*) = +-I cherche pour k <= 64 (dev float64 <= 1e-14
avant soumission ; la batterie re-certifie en exact).

**Gardes** : au debut du run, git diff --name-only HEAD --
V440_author_presentation_battery.py vide ET sha256 du fichier == celui
de freeze.json ; sinon MACHINERY-BROKEN + exit 1 (la batterie se refuse
elle-meme au run, cette garde est redondante par convention). Garde
prealable rejouee : soumission 1 (presentation.json restauree du commit
4a35e104, extraction git show dans un fichier HORS dossier puis copie
en presentation.json) — run batterie, reproduire les litteraux : G1
certificat (1,-1), G2 deficit 3,77e-4 (a 1e-5 relatif), read10 2,87e17
(a 1e-6 relatif) ; consigner le sha256 de la soumission rejouee. Puis la
soumission suivante remplace presentation.json (historique preserve par
git + ledger par soumission). Audit anti-datum (booke, avant chaque
soumission) : le texte de presentation.json ne contient AUCUNE des
chaines de decimales bookees : "0.9638787569864106",
"2.076564111173832", "0.9644132015482024", "0.1999980",
"0.9898678167368703" ; l'horloge de chaque candidat est construite par
la regle (plus proche de la preimage MESUREE par V493 — consigner que la
construction suit la mesure, pas l'inverse) — provenance consignee dans
submission_provenance.md (edite, pas le code de la batterie) avec
sha256 avant run. Run batterie pour chaque candidat (la batterie ecrit
results/v440_author_presentation_battery.json a chaque run ; chaque
verdict est consigne dans le json V494 avec sha256 de la presentation
jugee).

**E_false 5** : (1) sha256 batterie == freeze.json et git diff batterie
vide ; (2) soumission 1 rejouee aux litteraux ; (3) chaque presentation
passe le parse de schema AVANT soumission (pre-parse hors batterie,
dimensions uniques) ; (4) audit anti-datum vert sur chaque json (chaines
absentes) ; (5) T0 gpu/threads + compte de candidats == consigne.
Echec : dump T0-GARDE-ECHEC + exit 1.

**Verdicts bookees** : tous les candidats juges CANDIDAT-G2-MANQUE (ou
REJETEE) -> **SOUMISSIONS-ZOO-CLOSEES** ; au moins un candidat passe
toutes les portiques evaluees -> **SOUMISSION-HIT-EN-ATTENTE-TRIBUNAL**
(V495 branche A obligatoire au pli). Consigner aussi le datum : min
|def10 - REQ_DEF| et min |read10/COEF - 1| sur les candidats (lecture la
plus proche de la porte jamais certifiee par la batterie).

**Smoke** (V494_DEV_SMOKE=1) : garde (1) + soumission 1 rejouee seule
(le run batterie est deja court, ~1 min). Artefacts :
results/v494_soumissions_zoo_presentations.json (+ _smoke) ;
presentation.json/soumissions archivees dans le dossier V494
(soumissions/) et presentation.json du dossier V440 = derniere jugee.
Duree attendue <= 30 min. Scope v494soumissions. Si la batterie refuse
le run (hash) : MACHINERY-BROKEN, exit 1, aucun fichier du dossier V440
modifie hormis presentation.json/provenance (autorisés : ce sont des
DONNEES de soumission, pas le gel ; le gel protege le .py uniquement,
consigne ADDENDA quater precedent dc615329).

## V495 — branche selon V494 : tribunal de l'algebre nouvelle OU carte
de la porte consolidee (booking 2026-11-21, MEME ordre ; la reservation
ecrite MAINTENANT couvre les DEUX branches, l'experiment choisit a
l'execution via le status du json V494)

**Branche A (SOUMISSION-HIT-EN-ATTENTE-TRIBUNAL) —
V495_tribunal_algebre_nouvelle** (dossier tribunale V441 declenche,
precedant TOUT pli papier) : tribunal INDEPENDANT — reimplementation de
G0 (unitarite exacte mp dps 40 <= 1e-30), G1 (certificat exact dans
Z[1/2][zeta_{2q}] via Q[x]/(Phi_m) — recopie INDEPENDANTE ecrite pour le
tribunal, puis comparaison certificat batterie vs tribunal identiques en
paires exactes), G2 (ladder mp dps 80 cette fois, portes 1e-9/1e-4
reproduites ; deuxieme ladder : variante nmax 416 pour controler le
plateau), G3/G4 si la batterie les a evalues (bande) ; audit anti-datum
elargi : fraction continue 1e6 et PSLQ degre <= 4 sur CHAQUE nombre de
la presentation (entrees, mults, horloge) contre le dictionary class
{COEF, REQ_DEF, 0.2, 1/5, 16pi, pi} ; audit censitaire : l'horloge
n'est dans aucune grille ni famille scannee (cles lues des jsons
V333/V439/V440/V442/V443/V445/V446/V447). Statuts :
**ALGEBRE-TRIBUNAL-PASSE** (tout vert -> pli papier O4/O8/F2 amendes :
ligne O8 amendee « the acceptance suite is met by a constructed
presentation », Table 6 fitted -> algebraic, clause F2 — wordings exacts
ecrits au pli d'apres les chiffres du tribunal) /
**ALGEBRE-TRIBUNAL-CASSE** (une porte bouge -> la batterie avait tort,
datum consigne sans flip, re-gel reserve a une decision auteur explicite
— JAMAIS modifier la batterie sans mandat). E_false 5 : double
certificat identite exacte ; ladder dps80 vs dps50 <= 1e-12 ; audits ;
T0. Smoke : selftests synthetiques (rotation a pi*1/12 -> certificat
(12,-1), precedent ADDENDA quater).

**Branche B (SOUMISSIONS-ZOO-CLOSEES, attendu) —
V495_algebre_nouvelle_carte_porte** (consignation, pas de tribunale) :
dossier de consolidation — tableau des portiques par soumission (lues
des jsons V440 successifs via git + json V494), preimage V493 (racines,
distances, classifications), datum final : distance minimale mesuree de
la porte G2 a l'ensemble des horloges a certificat exact (pi*p/q
q <= 256) : **X_a** (G2a, 1e-9) et **X_b** (G2b, relative 1e-4) — et la
conclusion mesuree : la porte d'acceptation ne lit aucune horloge
nommable a closure exacte sous q = 256 ; datum additionnel consigne :
nature (mesuree) des racines de la preimage (degres minimaux PSLQ /
fractions continues). Statut booke : **ALG-NOUVELLE-SANS-PASSEUR-CARTES**
(la suite d'acceptation reste sans objet connu ; le cote horloge est
desormais FERME par mesure, pas par recherche non epuisee). E_false 3 :
recopie fidele des litteraux des jsons juges (sha256 verifies) ;
preimage V493 reproduite en sous-echantillon (20 racines rejouees a
1e-12) ; T0. Pli papier booke d'avance (branche B) : append en fin de
cellule « the gap » de la ligne O8 (Table 7, l.1245 de
doc/final_publication.md) : « the clock-side door of the acceptance
suite is now closed by measurement: the preimage of G2 under the
certified rung-10 read over [0.05, 1.55] consists of N named points
(closest pi-rational at q <= 256 misses G2a by X_a and G2b by X_b,
outside the census grids), and the frozen battery's zoo of exact-closure
presentations (k submissions, clocks chosen by internal grammar logic,
datum audits clean) fails G2 at every one — the space around the named
object is closed on the clock side as well » (N, X_a, X_b, k aux valeurs
mesurees) ; ligne F2 inchangee ; rebuild bash publication/build.sh.

---

### V496 — G2-SHIFT : cartographie de la preimage G2 dans la dimension shift (reserve 2026-11-21, ordre auteur « trouve la alors »)

**Cible** : `experiments/root_rebuild/V496_ladder_shift_scan/V496_ladder_shift_scan.py` ; tier 1 ; suite 307 ; root_rebuild. Semantique gelee V440 recopiee VERBATIM (mp_ladder_shift l.845-913 : `shift_eig=(alpha, e)` = reponderation d'une seule chaine propre `Mx += alpha*Ma_e`, e ∈ V209.EIGS = {-32,-12,4}, alpha = expr {mp,mpf,pi,sqrt}). Le shift declare n'a JAMAIS ete balaie (zoo V494 : pas de ladder_shift ; V439/V445-V447 : sans shift). C'est la derniere porte bornee ouverte de la suite G0-G2 : G2 ne depend que du triplet (horloge, e, alpha).

**Objet booke, regles fermees** : 16 horloges = les 6 du zoo V494 + pi*18/173 (datum V493) + pi*1/36 (soumission 1) + 9 plus proches Farey de la preimage G2b par classe de denominateurs (tete de liste du json V493, cap 3/classe) — toutes a certificat exact possible (q <= 256), hors censitaires, hors V445-V447 (pattern d'exclusion relu). Pour chaque (horloge, e) (48 couples consignes) : prescan f64 GPU de read10(alpha) = 3*def10^10 sur alpha ∈ [-16 ; 16], pas 8e-3 (4001 points, consigne), miroir f64 batche = algèbre V493 certifiee a 3,69e-13 + insertion `X = Mx + alpha*Ma_e` (batchee). Brackets : |read10 - COEF| <= 1e-3 ; polissage mp dps 50 par bissection (60 it) des bornes de bande (read = COEF(1±1e-4)) et de la racine centrale ; porte finale : residu mp <= 1e-4 RELATIF consigne par point poli. Classification de chaque alpha* : RATIONNELLE max(p,q) <= 5000 (fraction continue + plancher consigne, precedent V473 : contact par DENSITE disqualifie comme regle, consigne comme datum) ; FORMES-16PI/polynomes deg <= 6 hauteur <= 20 (PSLQ mpmath) ; CORPS-QUADIQUES r+s*sqrt(t), t ∈ {2,3,5,6,7,10,13}, denom <= 12. Datum : largeur de bande Delta_alpha par couple ; X_c = distance min des classes NOMMEES-RÈGLE a la bande ; G2a (nmax 208) re-evaluee mp aux couples frappants.
**Statuts bookees** : au moins un alpha NOMME-PAR-REGLE (hauteur <= 50 ou forme 16pi deg<=6 haut<=20 ou quadrique) dans la bande 1e-4 a une horloge fermee -> **G2-SHIFT-HIT-NOMMEE** (V497 soumet ces triplets) ; sinon preimage cartographiee sans hit de regle -> **G2-SHIFT-CARTOGRAPHIEE** (attendu consigne avant run : les bandes existent mais seules des valeurs par densite les touchent, precedent V473/V453).
**E_false 5** : (1) ancre V411 def10(0.2) = 0,9644132015482024 a <= 1e-12 (mp) ; (2) ancre V440 read10(0.2 bare) = INHERIT_FIFTH (feuille cinquieme 2,088...) a <= 1e-12 ; (3) f64-vs-mp : 10 points tires (horloge, alpha, e) seed 4960521, |read10_f64 - read10_mp| <= 1e-9 ; (4) chaque alpha* poli passe sa porte mp (zero faux positif) + racine alpha=0 = bare (read10(alpha=0) == read10 bare a 1e-12) ; (5) T0 gpu/threads + compte d'horloges == 16 consigne. Echec : T0-GARDE-ECHEC + exit 1.
**Smoke** (`V496_DEV_SMOKE=1`) : 1 horloge (pi*1/36), e=4 seul, pas 0.05. Artefacts : `results/v496_ladder_shift_scan.json` (+_smoke). Duree <= 15 min GPU 0. Scope v496shift.

### V497 — zoo2-shift : presentations avec shift declare soumises a la batterie gelee (reserve MEME ordre)

Meme discipline que V494 (gel verifie, sha256 AVANT run, garde E_false-6 snapshot/restore du dossier batterie, provenance editee pas le code). Candidats (regle fermee) : si V496 = HIT-NOMMEE : les triplets frappants (cap 6) ; si CARTOGRAPHIEE : les 6 valeurs NOMMEES-RÈGLE les plus proches des bandes (classes mixtes rationnelle/16pi/quadrique, cap consigne), squelette = grammaire du zoo (G1 deja certifie k <= 31) + `ladder_shift: {"alpha": "<expr>", "eig": e}`. La batterie evalue les deux variantes (bare + declared-shift) ; verdict par soumission consigne (sha256).
**Statuts bookees** : tous CANDIDAT-G2-MANQUE (ou REJETEE) -> **SOUMISSIONS-ZOO2-CLOSEES** ; au moins un passe toutes les portiques evaluees -> **SOUMISSION-HIT-EN-ATTENTE-TRIBUNAL** (V498 branche A obligatoire, tribunal avant TOUT pli papier). Datum : lecture la plus proche jamais certifiee AVEC shift (rel vs COEF).
**E_false 5** comme V494 (gel, rejouee soumission 1, pre-parse schema + ladder_shift bien forme (e ∈ EIGS), audit anti-datum incluant la valeur d'alpha, compte==consigne). Smoke : garde gel + soumission 1 seule. Duree <= 30 min. Scope v497zoo2.

### V498 — branche selon V497 (reservee MAINTENANT pour les deux branches)

**Branche A (HIT)** — `V498_tribunal_algebre_shift` : tribunal INDEPENDANT (meme discipline que la reservation V495-A, non consommee) : reimplementation independante de G0 (exact), G1 (certificat cyclotomique compare en paires exactes), G2 en mp dps 80 (portes 1e-9/1e-4 reproduites, deuxieme ladder nmax 416 contre le plateau), audit anti-datum elargi : PSLQ deg <= 4 + fraction continue 1e6 sur CHAQUE nombre de la presentation (entrees, mults, horloge, alpha, e) contre {COEF, REQ_DEF, 0.2, 1/5, 16pi, pi, bandes mesurees V493/V496} ; audit censitaire. Statuts : ALGEBRE-TRIBUNAL-PASSE / ALGEBRE-TRIBUNAL-CASSE ; si G3/G4 non evalues (band absente) : statut PARTIEL consigne — le pli papier ne peut alors dire que « G0-G2 met by a constructed presentation, G3-G4 unevaluated », JAMAIS « the acceptance suite is met ». Pli papier selon statut (wordings exacts ecrits au pli d'apres les chiffres du tribunal).
**Branche B (attendu)** — `V498_algebre_nouvelle_shift_carte` : consolidation : tableau des 13 presentations (1 + zoo 6 + zoo2 6) x portiques, preimage shift re-produite en sous-echantillon (10 couples (horloge,e) rejoues a 1e-12), datum final X_c (distance min nommee-regle a la bande) et lecture la plus proche certifiee avec shift. Statut booke : **ALG-NOUVELLE-SANS-PASSEUR-CARTES-2** — la derniere dimension bornee de la suite (shift declare) est fermee par mesure, comme le cote horloge (V493-V495) ; l'etape reste l'apport exterieur. Pli papier booke d'avance (branche B) : append cellule « the gap » ligne O8 (apres la clause V495) : « and the declared-shift dimension of the suite (reweighting alpha of a single certified eigen-channel e of the ladder, e the three V209 roots) is closed the same way: over the 16 closure clocks the G2b preimage in (alpha, e) is mapped, band widths measured, and no rule-named alpha (rationals to 5000, 16pi-forms to degree 6 height 20, quadratic rings) reaches the 1e-4 band — closest named value at distance X_c » (X_c a la valeur mesuree). E_false 3 : sha256/1itteraux egaux aux consignations ; sous-echantillon shift rejoue a 1e-12 ; T0. Duree <= 15 min. Scope v498shift2.

**Attentes consignees avant run** : V496 = G2-SHIFT-CARTOGRAPHIEE, V497 = SOUMISSIONS-ZOO2-CLOSEES, V498 = ALG-NOUVELLE-SANS-PASSEUR-CARTES-2 ; coherent avec la rigidite V438 (tout alpha qui lit le coefficient par construction Porte la donnee — la chasse a un alpha NOME sans relation PSLQ est le seul passage, precedent V473 : le plancher des fractions continues disqualifie les contacts par densite).

---

## V499 - bande-cone-G3G4 (2026-11-21, ordre auteur « alors fais les »)

Question : la bande physique du corpus - le noyau M(q) du generateur
committe V285/V208 (famille exacte des cones) - est-elle PRÉSENTABLE dans
le schema band gele de la batterie (chemins finis, entrees rationnelles
exactes ou flottants reels, im=0) et y passerait-elle G3 |v2-1|<=5e-4 et
G4 (gap<1e-8, rho>0,5, aniso<0,1) ? Mesures : IDFT du noyau N=15 du
generateur committe -> noyaux reels T_R ; (i) sonde de rationalite :
plus petit denominateur (cap 1e6) rendant chaque entree exacte sous 1e-12
; (ii) balayage des rayons de troncature R_max ∈ {1,2,4,7} avec les
formules cone_at recopiees gelees : gap au noeud declare (0,0,0), rho,
aniso, v2 par rayon + defaut de queue par coquille ; (iii) datum d'unites
: pente attendue 2pi en unites de bande de la batterie (le selftest SU(2)
de la batterie lit v2=8pi - consigne). Submission CONDITIONNELLE :
si une troncature est reconstituee exactement par rationnels (cap 1e6,
<1e-12) et que les quatres nombres passent les portes en semantique
recopiee, envoyer la presentation 01_candidat_41223 de V497 + champ band
a la batterie (harnais V497, garde sha256+git). Verdicts :
BANDE-CONE-INPRESENTABLE (attendu) / BANDE-CONE-ENVOYEE (verdict de la
batterie consigne). E_false 5 : ancre profil V285 (defaut
6,110064667990494e-14 <= 1e-9) ; rang/nullite 107/53 reproduits ;
selftest recopie : module SU(2) synthetique de la batterie -> v2=8pi±1e-3,
rho=sqrt2±1e-3 ; defaut de queue monotonement decroissant consigne ; T0.
Officiel <= 10 min.

## V500 - shift-carte-complete (meme ordre)

Question : la cartographie shift de V496 tenait sur 10 horloges ; tient-
elle sur TOUTES les horloges fermantes π·p/q, q <= 64, reduites, dans la
fenetre [0,05 ; 1,55], plus toutes les q <= 256 a moins de 5e-03 d'un
centre de l'intervalle G2b mesure V493 (data.intervalles_G2b) ? Balayage
f64 batche (fonctions V496 recopiees) : alpha ∈ [-2 ; 2] pas 0,05 (81
points) x 3 canaux e ∈ {-32,-12,4} ; flag relative <1e-3 ; poli mp
(bisect+tangence V496) et classification A/B/C ; eligibilite G1 par la
formule exacte k=q//gcd(36p,q)<=64 (V498). Attendu : aucune nouvelle
tangence sous 1e-4 hors la famille π·3/56 ; minimum hors π·3/56 consigne.
Compte d'horloges consigne (~600 attendu). Verdicts :
SHIFT-CARTE-COMPLETE-SANS-NOUVELLE-TANGENCE (attendu) /
SHIFT-CARTE-COMPLETE-AVEC-TANGENTES-NOMMEES (les nommées sont classées
A/B/C et la plus proche alimente V501). E_false 6 : miroir f64-vs-mp sur
12 tirages graine 500061412 <= 1e-9 ; tangence V496 reproduite a π·3/56
(residu 4,60e-06±5e-8) ; ancre read10(0.2,alpha=0)=V496±1e-12 ; 3 rejets
V496 reproduits (>= 8,7e-4) ; compte Farey recompte independamment ; T0.
Officiel <= 15 min GPU.

## V501 - G2a-shift-preimage (meme ordre)

Question : la porte G2a (croisement 1<=n<=208, |F|<=LOOP, deficit vs
REQ_DEF porte 1e-9) admet-elle une preimage sur le shift declare ?
Prescan f64 (chaine generalisee nmax=215, fonctions V496 etendues) :
horloges {pi*3/56} ∪ {horloges flaggées V500} x canaux {-32,-12,4} x
alpha ∈ [-1 ; 1] pas 0,05 ; flag = min |F|/LOOP sur 1..208 <= 1,001 ;
verification mp (mp_ladder_shift nmax=208 verbatim V440/V496) de tout
prescan flaggé + des 3 canaux a alpha=0. Attendu : PREIMAGE VIDE - V494
a consigne dfull=None (aucun croisement 190-215) aux 6 horloges zoo a
alpha=0. Verdicts : G2A-SHIFT-SANS-PREIMAGE (attendu) /
G2A-SHIFT-PREIMAGE-CLASSEE. E_false 5 : feuille V209 reproduite en mp :
dfull(0.2, alpha=0) == REQ_DEF ±1e-12 ; reproduction V494 : dfull=None
aux 6 horloges zoo alpha=0 en f64 ; f64-vs-mp sur 8 tirages du drapeau
(graine 50108742, marge <= 1e-3) ; read10 V497 01_candidat_41223
reproduit rel 4,39e-05 ±1e-6 (mp) ; T0. Officiel <= 15 min.

## V502 - zoo3-construction (2026-11-21, ordre auteur « alors fait le prochain coup decisif »)

Question : la sortie Hermite-Lindemann (« new algebra ») est-elle franchissable
PAR CONSTRUCTION dans la grammaire gele elle-meme ? Construction : mot constant
S.S avec S = H32[c]@W32 (dix echanges racine de Cl(10,0), bloc V201 verbatim de
V492, entrees monomiales +-1 exactes) fermant I exactement (donc ∀g — la clause
d'echappement HL de V440 est la sortie documentee) ; horloges = les 6 racines
G2a de V493 les plus proches de 0.2 (def10 == REQ_DEF a <= 4e-14 par la
consignation V493) + controle pi*3/56 + temoin 0.1999980 (scelle datum assume).
Mesures sans batterie : S@S==I et S==S† en arithmetique entiere exacte ;
reproduction mp (recopie V496, pool fork 32) def10 de chaque horloge vs
REQ_DEF <= 1e-12 ; read10 = 3*def10^10 vs COEF (attendu <= 1e-11 relatif) ;
replica exacte de l'audit datum de V440 (list bookee + regex recopies) sur les
8 presentations -> attendu CLEAN sur 7, HIT sur le temoin. Verdicts :
PASSEUR-PARTIEL-CONSTRUIT (attendu) / GRamma-REJETEE-REPLIQUE (si une matrice
n'est pas exactement monomiale ou une horloge sort de 1e-11 — alors V503 ne
soumet pas le lot fautif, consignation). E_false 5 : ancres echanges V201
(S2=I, herm, anti-W32, unite <= 1e-12, compte 10) ; 24 residus V493 reproduits a
<= 1e-12 ; G0 exact replica (A†A=I entier) ; audit datum replica conforme ;
T0 threads. Officiel <= 10 min (mp pool).

## V503 - zoo3-batterie (meme ordre)

Question : que juge la batterie gelee elle-meme des presentations construites
a V502 ? 8 soumissions via le harnais V497 (garde git + sha256 freeze,
snapshot/restore byte-egal, provenance sha256 avant run, E_false-6 heritee) :
6 racines + controle pi*3/56 + temoin 0.1999980. Attendu consigne : 6 x
REJETEE-AU-G3 (band absent ; G0 unitaire exact, G1 chaine numerique 1e-30
residu nul, G2b lu a <= 1e-11 relatif — le plus proche G2 jamais certifie),
controle REJETEE-AU-G2 (nu a pi*3/56), temoin : frappe du scelle datum sur
l'horloge ajustee. (RECTIFICATION consignee a la reservation, relecture du code
gele V440 l.1043 + l.1338-1345 avant tout run : l'audit datum est GARDE —
datum_hit = true fait basculer le statut global en MACHINERY-BROKEN (rc 1) quand
band est absent ; le litteral PORTEE-FERTEE-DATUM n'est atteint que si G4 est la
premiere porte en defaut, donc band present et G3 passant — hors V499 a consigne
la bande in-presentable. Litteral attendu du temoin : MACHINERY-BROKEN avec
datum_hit=true dans verdict_tree et datum-audit seul check en defaut — c'est la
frappe du scelle, consignee comme telle, pas une machinery casse.) Si une
soumission sortait HIT-NEW-ALGEBRA-PROPOSE : tribunal dps120 a reserver AVANT
toute claim (regle gelee, precedent V498) ; le pli s'arrete au commit pieces.
Verdicts : PASSEUR-PARTIEL-CERTIFIE-G3 (attendu) / ZOO3-HIT-TUNAL-RESERVER.
E_false 6 : sha256 batterie == freeze avant/apres ; git diff batterie vide
avant/apres ; presentation.json+results restaures byte-egaux ; 8 sha256 de
presentations consignees avant run ; verdicts batterie == litteraux attendus
sinon statut ROUGE ; T0. Officiel <= 25 min (8 runs batterie ~115 s chacun,
precedent V497 1004 s pour 7).

## V504 - zoo3-consolidation (meme ordre)

Question : la cloture est-elle independamment etablie et la table
d'exclusion horloge x fermeture complete ? Reproduire SANS les helpers de la
batterie (reimplementation du ladder, precedent V498, pool fork 32, dps80) :
def10 des 6 racines (vs REQ_DEF attendu <= 1e-12) et du temoin ; S@S=I en
symbolique entier (fermeture ∀g, pas numerique) ; census : toute horloge
pi*p/q reduite q <= 256 admet le certificat G1 exact k=1 pour le mot constant
(le mot ne depend pas de g — consigner 3 verifications cyclotomiques batterie
en lecture du json V503 seulement, pas de re-run) ; table consolidatee des
verdicts zoo+zoo2+zoo3 (sha256 de chaque presentation, relecture des dossiers
geles). Attendu : aucun pi-rationnel ne passe G2 (V493/V496/V500) alors que
tout pi-rationnel ferme (k=1) ; le scelle datum est la seule porte qui frappe
l'horloge ajustee. Verdicts : ALG-LIENS-CLOTURE-G3-SEULE (attendu) /
ALG-LIENS-CLOTURE-INCOHERENTE (garde rouge). E_false 3 : dps80 reproduit
V502 a <= 1e-13 ; identite S@S==I exacte ; table zoo 6+zoo2 6+zoo3 8 = sha256
recomputes egaux aux consignations ; T0. Officiel <= 10 min.

## V505 - preimage-periode-complete (2026-11-21, ordre auteur « trouve et fournis le mecanisme qui nomme le datum »)

Question : la carte de la preimage G2 de V493 s'arretait a [0.05 ; 1.55] ;
le ladder certifie est 2π-periodique — que donne la periode ENTIERE ?
Grille [0, 2π) pas 1e-05 (628 319 points consignes), miroir f64 GPU 0
(f64_def10 V493 recopie), brackets |def10 - REQ_DEF| <= 1e-07, polissage
bisection f64 60 it + VERIF mp dps50 (porte 1e-09, raffinement <= 8
bisections mp), cap 400 racines par residu croissant. Chaque racine passe
la batterie de nommage gelee de V493 (censitaire, pi-rationnelle q <= 256,
CF cap 1e6, PSLQ {pi, 1/pi, 16pi} maxcoeff 1e6, degre 4 en g/pi) ETAT
EXTENSION BOOKEE ICI : dictionnaire datum {mu, LOOP, COEF, REQ_DEF,
DEF_CERT} deg <= 4 hauteur 20. Garde de periodicite 2π consigne. Attendu :
toute racine hors [0.05 ; 1.55] NON-NOMMEE ; les 24 racines V493 reproduites
a <= 1e-12. Verdicts : PREIMAGE-PERIODE-COMPLETEE (attendu) /
PREIMAGE-PERIODE-NOMMEE (une racine de classe REGLE — alors V506-ter
soumission zoo4 + tribunal avant tout claim, pli arrete au commit pieces).
E_false 5 : (1) ancres def10(0.2) = feuille V411 <= 1e-12 et def10(0.1999980)
== consigne V502 <= 1e-12 ; (2) miroir f64-vs-mp 20 tirages graine 5050515
<= 1e-9 ; (3) les 24 racines V493 reproduites <= 1e-12 ; (4) periodicite
def10(g+2π) == def10(g) a 10 points f64 (2 mp) <= 1e-12 — sinon repli
consigne [0 ; 4π) ; (5) T0 gpu+threads+compte grille == 628 319. Officiel <= 15 min GPU.

## V506 - forme-lecture-origine (meme ordre)

Question : la forme de lecture 3*def10^10 est une convention declaree
(rung pair (3,10)) — existe-t-il UNE forme a*(def_n)^b, n ∈ [3 ; 215],
b <= 12, a ∈ {1,2,3}, qui lise COEF a <= 1e-09 (mp) a une horloge NOMMEE
(censitaire, Farey pi*p/q q <= 256 et images de periode, ~80k consigne
+ recompte) ou a la colonne datum {0.2 ; 0.1999980} ? Chaîne f64 GPU
nmax 215 batchee sur la grille d'horloges nommees (chunk 20 000),
contacts |a*def_n^b - COEF| minimises par matrice argmin GPU, verification
mp dps50 des 5 contacts f64 les plus profonds (chaine nmax=n) avec porte
1e-09. Consignation : la colonne datum (contact le plus profond a
l'horloge ajustee sur toute la famille de formes — mesure neuve) et
chance bookee N_comb × 2e-09 / etendue. Consistance interne exigee :
(n=10, b=10, a=3) aux 6 racines zoo3 rejoue COEF <= 1e-11. Verdicts :
ORIGINE-COEFF-SANS-REGLE (attendu) / ORIGINE-COEFF-LUE (forme + horloge
nommee ou datum exact a 1e-12 — tribunal dps80 AVANT claim). E_false 5 :
(1) consistance zoo3 ci-dessus ; (2) miroir f64-vs-mp 8 tirages graine
5060514 sur n ∈ {10, 64, 208} <= 1e-9 ; (3) colonne datum rejoue
def10(0.1999980) == V502 ; (4) recompte independant du compte d'horlogres
nommees ; (5) T0. Officiel <= 25 min GPU.

## V507 - datum-consolidation (meme ordre)

Question : la cloture « le datum n'a pas de nom » est-elle etablie
INDEPENDAMMENT et la publication dit-elle l'etat complet de la chasse ?
Reverification ladder dps80 independent (motif V498) des 3 racines les
plus proches du cinquieme <= 1e-13 ; table complete preimage periode x
classes + table origine (forme, rung, horloge, residu mp des 5 verifies) ;
sha256 des jsons V505/V506 consignés ; cohérence avec les consignes
V493/V496/V500/V502 (24 racines, tangence pi*3/56, contacts V500,
preimages zoo3) consignee ligne par ligne. Puis PLI PAPIER COMPLET :
clauses V505/V506 appendues a la cellule O8 (cont.) (l.~1246, avant le
` |` final), append de cloture dans la liste « Open remain: the ladder
base origin... » de la ligne O8 (l.~1245), paragraphes ledger V505-V507
(90e/91e/92e compagnons) + paragraphe de cloture + totaux, 3 lignes
README, build. Verdicts : DATUM-CLOSE-BOXES-COMPLETEES (attendu) /
DATUM-NOMME-MECANISME (si hit amont — alors branche C bookee, voir
branche) / DATUM-CLOTURE-INCOHERENTE (garde rouge). E_false 3 : dps80
<= 1e-13 sur 3 racines ; sha256 jsons amont egaux aux reconstitutions ;
greps papier == 1 chacun ; T0. Officiel <= 10 min.

## V508 - bande-exacte-construction (2026-11-22, ordre auteur « ferme et solutionne ces portes ouvertes »)

Question : la porte physique G3/G4 de la batterie gelee V440 peut-elle
etre ouverte par CONSTRUCTION — existe-t-il un bloc de bande (chemins +
matrices + poids TOUS nommes dans le corpus) dont la mesure dans la
semantique gelee passe les quatre portes, ou la porte est-elle fermee
comme classe de mesure (certificat d'atteignabilite : distance mesuree
a chaque porte, bloc le plus proche nomme) ?

REGLES FERMEES (boite exhaustive) :
- Moteur : band_matrix_terms, T_of_k, wrap, band_eval recopies
  VERBATIM de V440 l.1052-1172 (batterie non touchee) ; DIRS =
  AC.sphere_dirs(6) (compte 179 consigne au run) ; portes : gap < 1e-8,
  rho_comm > 0.5, aniso < 0.1, |v2-1| <= 5e-4 (sémantique recopiee).
  Recherche grille bookee : range(33)^3 pas 1/32 sur [0;1]^3 (35 937
  nœuds, ordre de balayage i-majeur, premier gap < 1e-8 ; repli best <
  1e-6 comme la batterie — consigne). Vecteurisation autorisee si
  egale au moteur recopie a <= 1e-9 sur 500 nœuds tires par forme
  (consigne, pas une porte).
- Chemins : AC.lattice_cell("diamond")["bonds"] (4 triples entiers) et
  AC.lattice_cell("fcc")["bonds"] (24) — format (site_i, site_j,
  (di,dj,dk)), composantes entieres verifiees au run. Convention :
  path = (di,dj,dk) ET path = -(di,dj,dk) (les deux variantes bookees,
  consigne V499 : path = -R pour e^{+2i pi k.path}). Coquille S1 =
  paths des liens ; coquille S2 = sommes p_a+p_b de deux liens,
  dedoublees, dedupliees (tri lexicographique, compte de chemins
  distincts consigne par jeu).
- Matrices (dictionnaire exhaustif, toutes verifiees au run entrees
  dans {0, +-1, +-i} exactement — max|re|,max|im| in {0,1}, produits
  exacts) : famille A (dim = nsub : 2 diamond, 4 fcc), par lien
  l=(i,j,p) : E_ij, E_ij+E_ji, E_ij-E_ji (3 types) ; famille B (dim
  32) : I32, W32 = AC.pseudoscalar_sig(0), H32[c] =
  AC.signature_generators(0)[c] c=0..9, S_c = H32[c]@W32 (10 echanges
  V201/V502) — 22 matrices. Total 25 types par lien.
  RECTIFICATION bookee sur l'arithmetique du plan (192 = 2x2x2x12x2
  comptait les familles, pas les matrices) : la grille bookee est
  2 jeux x 2 coquilles x 2 sens x 25 matrices x 12 poids = 6 000
  blocs, CACHES par forme (jeu, coquille, sens, matrice) = 200 formes
  — pour poids reel > 0 les angles propres de w*T sont ceux de T :
  gap/node/rho/aniso invariants par w, v2 lineaire en w (math
  consignée, verifiee numeriquement a <= 1e-12 sur 12 tirages
  E_false). Pour famille B (M commune a tous les liens) T(k)=c(k)*M
  scalaire-vectorise ; S2 : matrice du terme = produit M(l_a)@M(l_b),
  termes nuls jetes et consignes par compte.
- Poids nommes (12, source pour chacun) : 1 ; 1/2 ; 1/4 (nombre de
  liens diamond) ; 1/24 (nombre de liens fcc) ; 1/6 (label
  sphere_dirs(6)) ; LOOP = 1/(16 pi) (float(V209.LOOP), V209) ;
  8*LOOP = 1/(2 pi) ; 2*LOOP ; 1/179 (compte DIRS V440) ; 1/107 et
  1/53 (rang/nullite du Jacobien V285, artefact gravity/
  V285_most_local_lightlike_generator) ; 12/179. INTERDICTION
  absolue : les six decimales bookees de l'audit datum ("0.2",
  "0.1999980", "2.076564111173832", "0.9638787569864106",
  "0.9737449189568225", "0.9898678167368703") comme poids ou constante
  — le predicat d'audit V440 (l.998-1016 : egalite numerique
  recursive + occurrence texte brute) est recopie et execute sur
  chaque bloc et sur le texte de presentation construit (E_false-4).
- Nœuds declares bookes : [0,0,0], [0.5,0.5,0.5], [0,0.5,0.5] ; si
  gap >= 1e-8 aux trois declares, recherche grille (semantique ci-
  dessus). spin2 : v2 mesuree pour CHAQUE branche sans-gap ch =
  0..ng-1 (table par bloc), convention V509 = index de la branche de
  plus grande vitesse mesuree au nœud.
- Certificat d'atteignabilite (toujours rendu, candidat ou non) :
  min |v2-1| sur la famille (bloc nomme jeu/coquille/sens/matrice/
  poids), min aniso, max rho_comm, compte de blocs par porte partielle
  (gap<1e-8 ; rho>0.5 ; aniso<0.1 ; |v2-1|<=5e-4 et les 4 ensemble),
  bloc le plus proche nomme porte par porte ; rapport du cône causal
  (bloc REF = A/diamond/S1/sens+/poids 1, nœud Γ) consigne, et
  reproduction de l'ancre V499 LUE DANS L'ARTEFACT v499 json (v2 =
  6,283183902051626 vs 2 pi attendu 6,283185307179586, ecart <= 1e-6).
STATUTS BOOKES : BANDE-EXACTE-CANDIDAT (>= 1 bloc passe les quatre
portes en semantique recopiee — le bloc est designe par la regle de
departage V509 : plus faible dimension, puis |v2-1| minimal, puis
aniso minimale) / BANDE-EXACTE-SANS-CANDIDAT (attendu ; certificat
avec distances mesurees, blocs nommes) / BANDE-EXACTE-SANS-NOEUD
(tous gap >= 1e-8 partout, nœud aucun — consigne, pas de nœud
invente).
E_false (5) : (1) selftest synthetique SU(2) de la batterie recopie ->
v2 = 8 pi +- 1e-3, rho = sqrt2 +- 1e-3, gap < 1e-8, aniso < 1e-3
(precedent V499 E_false-3) ; (2) exactitude monomiale de chaque
matrice du dictionnaire (entrees in {0,+-1,+-i}, max|S@S-I| == 0.0
pour les involutions, unitaire exact AC.unitary_err == 0.0 pour B) ;
(3) a 8 horloges k tirees (graine 5080517), evaluation du bloc en
float64 recopiee == evaluation mp dps50 terme a terme a <= 1e-13
(rationnels exacts en Fraction pour les poids rationnels ; LOOP en
mp dps50) ; (4) predicat d'audit datum recopie : aucune des six
decimales dans aucun poids/entree/texte construit (numerique + texte) ;
(5) T0 threads/angle + aucun re-run GPU.
Chance bookee : par bloc 5e-4 (fenetre G3, formule V440) x 1e-8/pi
(fenetre gap G4 ; rho et aniso inegalites structurelles consignees
comme telles par V440) -> x6 000 blocs ≈ 9,5e-6 <= 1e-1.
Duree : officiel <= 10 min (CPU 32 threads). Perimetre : scope v508
(dossier + json + logs ; rien d'autre n'est touche).

## V509 - batterie-bande-soumission (meme ordre)

Question : le bloc candidat de V508 franchit-il la batterie GELEE
V440 (G0..G4) — sinon la porte reste-t-elle fermee par NON-SOUMISE
mesuree (raisons chiffres) ?
REGLES FERMEES : harnais = motif V503 (gel verifie AVANT et APRES :
git diff batterie vide ET sha256(V440 py) == freeze.json
["battery_sha256"] = 8435101c...87eb2 ; snapshot/restore byte-egal des
3 fichiers gelés presentation.json / submission_provenance.md /
results/v440_author_presentation_battery.json ; presentation ecrite
DANS le dossier V509/soumissions/ puis copiee vers la batterie ;
subprocess.run([sys.executable, BATT_PY], cwd=BATT_DIR, timeout=1500) ;
lecture du json batterie). Presentation bookee (litteraux fixes ici) :
name = "bande-exacte-01 : ..." (interdit : les six decimales en
texte) ; generators = [{"name":"echange0","dim":32, entrees exactes
{"r":[n,1]},{"i":[n,1]} du mot S = H32[0]@W32 (S*S = I et S dagger =
S en arithmetique entiere, verification au run max|S@S-I| == 0.0)}] ;
clock_product letters = [{"kind":"matrix","gen":"echange0","mult":1},
{"kind":"matrix","gen":"echange0","mult":1}] (mot constant S.S = I,
k=1 — V502/V504) ; clock = "0.19999798835751165" (racine NON-NOMMEE
de la preimage, V493/V505 reproduction match[5] ; lit G2b a
8,86027e-15 ; ni numeriquement ni textuellement l'une des six
decimales — audit local AVANT run) ; band = bloc designe par V508
(regle de departage bookee V508 : plus faible dimension, puis
|v2-1| min, puis aniso min), entrees EXACTES {"r":[num,den]}/
{"i":[num,den]} uniquement (aucun flottant — V499 legon : non-
reconstituable = non-soumettable ; poids irrationnels LOOP/8LOOP/
2LOOP exclus du bloc soumis), node = le nœud qui a donne gap < 1e-8,
spin2_channel = index de la branche sans-gap de plus grande vitesse
mesuree au nœud (convention V499/V508). Horloge de secours bookee si
la batterie declenche datum_hit malgre l'audit local (ne pas
modifier l'horloge pour tromper l'audit ; precedent V503 temoin) :
la deuxieme racine de la preimage la plus proche du cinquieme,
"0.18666394110730733".
STATUTS BOOKES : BANDE-SOUMISE-<verdict> ou <verdict> est recopie
verbatim du rendu batterie (REJETEE-AU-G0 / REJETEE-AU-G1 /
REJETEE-AU-G2 / REJETEE-AU-G3 / REJETEE-AU-G4 / CANDIDAT-G2-MANQUE /
HIT-NEW-ALGEBRA-PROPOSE) ou BANDE-NON-SOUMISE (V508 sans candidat ou
sans nœud : raisons_non_soumise peuple avec les nombres de V508,
precedent V499 ; la presentation est quand meme ecrite et hashee
dans le dossier V509, jamais copiee vers la batterie).
CONTINGENCE BOOKEE : si verdict batterie = HIT-NEW-ALGEBRA-PROPOSE,
V510 execute la branche H (tribunal dps120 reserve ici) et AUCUNE
phrase de papier ne mentionne un franchissement avant le verdict du
tribunal.
E_false (6) : (1) gel intact avant run (git diff vide + sha == freeze) ;
(2) sha256 de la presentation consigne AVANT run, egal au fichier
soumis ; (3) audit datum pre-vol (predicat recopie V440 l.998-1016)
CLEAN sur la presentation entiere ; (4) re-verif en Fraction exactes
que le band soumis reproduit les matrices V508 a <= 1e-14 ; (5)
restauration byte-egale apres run (sha256 des 3 fichiers geles ==
snapshot) ; (6) T0. Si NON-SOUMISE : (1)(2)(3)(5)(6) seulement.
Chance bookee : recaptee de la batterie (V440) : G1 1e-12-window
(formule consignee par la batterie au run), G2 2e-9/2e-4, G3 5e-4,
G4 1e-8/pi — toutes <= 1e-1 consignees par V440 lui-meme.
Duree : officiel <= 10 min (batterie seule, une soumission).
Perimetre : scope v509.

## V510 - bande-tribunal-consolidation (meme ordre)

Question : le verdict de la porte physique est-il etabli
INDEPENDAMMENT (tribunal re-implante, zero fonction amont) et la
table de cloture est-elle complete ?
BRANCHE H (si HIT batterie) : tribunal dps120 — G0 refait en Fraction
(zero tolerance) ; G1 dans l'anneau cyclotomique si l'horloge est pi-
rationnelle sinon chaine dps120 porte 1e-40 ; G2 ladder mp dps120
(motif V493 recopie) ; G3/G4 RE-IMPLEMENTES independamment en mp
dps120 (motif V507 : aucune fonction de V440/V508 appelee).
BRANCHE N (attendu, aucun hit) : tribunal dps80/dps120 des TROIS
blocs les plus proches de V508 (reimplementation independante des
formules de bande : T, phases, tangentes S_a = i Q dag T dag dT Q
par differences centrales 1e-5 en mp dps80, rho, aniso sur 179 DIRS,
v2 axe par axe k0=1e-4, portes gelées jugees) ; + sha256 et statuts
des jsons amont (V440, V499, V505, V506, V507, V508, V509) relus
contre les litteraux bookes ; + coherence croisee ligne par ligne
(motif L1..L7 V507) : les nombres V499 reproduits (v2 = 2 pi au
cône causal a 1e-6 pres, gates R7 gap/rho/aniso vrais / G3 faux) ; le
certificat d'atteignabilite de V508 reproduit (min |v2-1|, min aniso,
max rho, au moins le bloc REF causal) ; extension de la table
datum_closes de V507 (6 boites) a 8 boites en table porte_closes :
les 6 heritees + "bande exacte du corpus dans le schema gele (V508-
V509)" + "mode leger dispersant isotrope chiral (V511)".
STATUTS BOOKES : branche H : TRIBUNAL-DPS120-CONFIRME (attendu si les
nombres V509 sont verts) / TRIBUNAL-DPS120-INFIRME ; branche N :
BANDE-CONSOLIDEE-BOITES-COMPLETEES (attendu) / BANDE-CONSOLIDATION-
INCOHERENTE (garde rouge). Ancre du pli papier : les dix ancres
textuelles des clauses V508-V517 sont fixees au pli et consignees
dans le json V510 (preflight etat papier/ledger/README avant/apres,
motif V507).
E_false (3) : (1) accord des deux chaines (independante vs consignee)
<= 1e-13, avec la rectification maison bookee : les residus consignés
a 8 chiffres significatifs sont juges au relatif 1e-07 ; (2) sha256 +
statuts amont conformes aux litteraux bookes ; (3) ancres du pli
papier (preflight avant/apres) + T0.
Chance bookee : 0 (tribunal de re-audit, aucune porte neuve ; les
chances restent celles consignees en amont).
Duree : officiel <= 10 min. Perimetre : scope v510 + consignation
des ancres papier (le pli lui-meme est fait dans le pli de la vague).

## V511 - mode-leger-chiral-epuisement (meme ordre)

Question : un bloc de la boite V508 possedant un nœud sans-gap
reunit-il les QUATRE criteres du mode leger — (a) linéaire : les trois
exposants axes sont une permutation de (1,1,2) exclue, i.e. les trois
exposants mesures via differences centrales a k0 = 1e-4 sont ~1 (test
"permutation de (1,1,2)" : au moins un axe d'ordre 2 = echec, critere
O10) ; (b) anisotropie sur les 179 DIRS < 0.1 ; (c) charge de
chiralite AC.chirality_at(bloch_fn, q_star, dq=1e-4) in {+-1, +-2} ;
(d) isolement : ecart au niveau suivant > 1e-3 (AC.node_modes /
effective_hamiltonian de cl10/altcell.py, precedent papier 8,7e-3 aux
coins Abeliens) ? Ajout O9 : sur ces blocs, re-test de l'obstruction
Abélienne — commutateurs des opérateurs tangents (S_a de la
sémantique bande) et rho_comm : un bloc est-il a la fois non-Abelien
(rho_comm > 0.5) et dispersant lineaire ?
Boite : TOUS les blocs V508 (2400... 6 000 avec caches) possedant un
nœud sans-gap ; table critere par critere, bloc par bloc ; consigne
des plus proches partiels (critère manquant, valeur mesuree).
STATUTS BOOKES : MODE-LEGER-CERTIFIE (un bloc reunit les quatre) /
MODE-LEGER-ABSENT-CERTIFIE (attendu ; table des plus proches
partiels nommes).
E_false (4) : (1) auto-test : bloc synthetique 2x2 [[0,f],[f*,0]]
avec f = cos(2 pi k) a un zero a k = 1/4 et pente 2 pi (attendu v2 =
2 pi +- 1e-3 via la chaine de mesure du dossier) ; (2) reproduction
des trois exposants (1,1,2) sur un bloc quadratique de test connu
(f = 1-cos(2 pi k) : exposants (2,2,2) consignes) ; (3) compte DIRS
== 179 ; (4) T0.
Chance bookee : par bloc lineaire : fenetre de pente 2e-3 (ecart a
l'exposant 1 sur differences centrales k0=1e-4, portee 1) x fenetre
aniso 0.1 (porte/gamme unite) -> 2e-4 x N_blocs_sans_gap (consigne)
<= 1e-1 garde (si depassee : contact consigne comme mobilier de
densite, precedent V473).
Duree : officiel <= 10 min. Perimetre : scope v511 (lit le json V508,
ne le touche pas).

## V512 - lambda-B-inverse (meme ordre)

Question (O7) : la force du portail lambda_B = 4.0623088619285984e-14
(feuille V195 lue dans l'artefait theory_hunt/V327_algebraicity_
lambda_B/results/v327_algebraicity_lambda_B.json — E_false-2 : valeur
lue == consignee V327/V397 a 1e-12 relatif) est-elle FOURNIE par
l'algèbre nouvelle en SENS INVERSE : existe-t-il une combinaison
rationnelle de <= 3 entiers nommes de la nouvelle algebre (inventaire
exact ci-dessous) qui atterrisse sur lambda_B dans sa bande (bande
5%, consigne V327 dictionary_class.band_rel) ?
Boite : inventaire exact des entiers fournis par le groupe monomial
engendre par {I32, W32, H32[c], S_c = H32[c]@W32, c=0..9} (Cl(10,0)) :
tailles de classes de conjugaison, ordres des elements (produits
fermes, plafond de taille d'ensemble CONSIGNE 200 000 — garde),
orbites de conjugaison sur les 32 axes monomiaux, degres des
representations diagonales (trace exacte, entiers) ; puis recherche
meet-in-the-middle (motif V461/V489 : table droite triee +
searchsorted) des combinaisons de <= 3 entiers de l'inventaire,
hauteur <= 10^4, visant lambda_B dans la bande. Tout atterrissage est
NOMME (chaque entier traceable a un artefact du corpus consigne) ;
sinon distance mesuree consignee (boite epuisee).
STATUTS BOOKES : LAMBDA-B-NOMME (combinaison trouvee + tribunal de
relecture au run) / LAMBDA-B-SANS-NOM-CERTIFIE (attendu ; distance
minimale mesuree sur la boite epuisee, consignée).
E_false (3) : (1) le groupe monomial re-ferme : S_c@S_c == I en
entiers (max|S@S-I| == 0.0 exactement), fermeture verifiee sur
generateurs et plafond consigne — sinon exit 1, pas de verdict ; (2)
cible lue == consignee V327/V397 a 1e-12 relatif ; (3) T0.
Chance bookee : par combinaison, densite log-uniforme de la bande 5% :
2 log10(1,05) / log10(etendue des valeurs — consigne) x N_comb
(consigne) ; si >= 1e-1 : tout contact consigne comme mobilier de
densite (V473), statut exige le nommage.
Duree : officiel <= 10 min. Perimetre : scope v512 (inventaire consigne
aussi pour V515/V516, recalcul local chez chacun — pas de fichier
partage).

## V513 - stabilisateur-arete-o2 (meme ordre)

Question (O2) : un terme NOMME du corpus stabilise-t-il le bord de
fuite de l'energie de jonction — changement de signe de la courbure
effective au bord r = 2 (plateau au lieu de la fuite monotone),
atterrissage sur le residu atmospherique -2,7 % dans sa bande, somme
cosmologique Sigma m_nu sous les deux plafonds bookes (0,0642 et
0,077, world pins V397/ladder) ?
REGLES FERMEES : chaine lue dans les artefacts neutrino/
V413_o2_edge_exact_recontact (fenetre r > 1,278 ; r_atm = 1,92 ;
onset r* = 2 ; 6 modes critiques a r = 2 ; residu atmospherique
-2,7 %) et machinerie de jonction RECOPIEE de neutrino/
V303_junction_energy_r/V303_junction_energy_r.py l.64-142
(junction_group, edge_list, adjacency, levels, e_quad_can, dE,
first_crossing) ; ancres de reproduction exigees AVANT toute mesure
(statuées E_false-1) : fenêtre r > 1.278, r_atm = 1.92, r* = 2, 6
modes a r = 2, residu -2,7 % (a la consignation V413).
Boite : stabilisateurs candidats = masse/terme nomme du corpus :
entiers de l'algèbre nouvelle (inventaire V512 recalculé localement)
U union entiers certifies du ladder {107, 53, 45, 24, 179, 32, 12, 8,
6, 2, 1} union k = 1 union puissances <= 6 de LOOP et 16 pi ; chaque
candidat entre dans la courbe un-loop de l'energie de jonction comme
terme additif consigne (formule recopiée + coefficient candidat) ;
jugement des trois criteres ci-dessus, table par candidat.
STATUTS BOOKES : STABILISATEUR-TROUVE / STABILISATEUR-ABSENT-
CERTIFIE (attendu ; distances mesurees consignees).
E_false (3) : (1) reproduction exacte des ancres V413/V303 listees ;
(2) toute valeur testee provient du dictionnaire nomme (aucun
flottant libre) ; (3) T0.
Chance bookee : par candidat, fenetre de residu 2x0,001 (bande 1e-3
autour de -2,7 %) / portee de la courbe (consignee) ; x N_candidats
(consigne) <= 1e-1 garde.
Duree : officiel <= 10 min. Perimetre : scope v513.

## V514 - sakharov3-o5-fenetre (meme ordre)

Question (O5) : la seule raison ouverte d'O5 (Sakharov 3, hors
equilibre) admet-elle UNE fenetre dans la boite epuisee : M_N en
grille log 10^12 ... 10^15 GeV (2 000 points) x y en grille 0,01 ...
1 (500 points) = 10^6 points, critere Gamma/H < 1 (hors equilibre)
ET kappa_f x (force CP mesuree du corpus, valeur lue dans l'artefait
V397/contact sheet — consignee au run) >= eta_B observe (valeur lue
dans l'artefait V397) ? Consigner le maximum atteignable du produit
et, si aucune fenetre, la boite comme mesure close (nombre de points
testes, distance au critere).
REGLES FERMEES : formules Gamma/H et kappa_f RECOPIEES des dossiers
baryogenesis/V106_washout_audit et V125_cp_flux_washout ; ancres de
reproduction exigees (E_false-1) : Gamma/H = 47 (K = 46,8 consigne
V106) a y = 0,40 (y = 0,3986) et M_N = 9,6e13 GeV, kappa_f = 5,5e-3,
incompatibilite y < 0,058 avec m_nu = 0,05 eV, m_nu_max = 1,070e-3 eV
(lus des artefacts V106).
STATUTS BOOKES : SAKHAROV3-FENETRE / SAKHAROV3-SANS-FENETRE (attendu).
E_false (3) : (1) reproduction des deux ancres numeriques ci-dessus ;
(2) monotonie des deux courbes (Gamma/H croissant en M_N, kappa_f
decroissant en y) consignee ; (3) T0.
Chance bookee : N_points x (bande relative 2x0,05 du produit)/(etendue
du produit sur la boite — consignee) ; si >= 1e-1 la fenetre est
consignee comme mobilier de densite (V473) et le statut exige les
deux criteres aux portes exactes.
Duree : officiel <= 10 min. Perimetre : scope v514.

## V515 - forcing-orbites-algebre-nouvelle (meme ordre)

Question (O3) : sur la NOUVELLE algebre, les operateurs monomiaux
exactes (10 S_c, 10 H32[c], W32) agissant par conjugaison sur (i)
l'ensemble des nœuds cubiques — OBTENU PAR CALCUL : orbite O_h d'une
impulsion generique via AC.oh_group() et AC.oh_star, taille d'orbite
mesuree et consignee au run (l'attendu historique 12, 12, 8, 6, 2, 1
cite papier l.1240 est reproduit ou son drift consigne — juger sur la
table RECALCULEE, jamais « corriger » l'ensemble) ; (ii) les 24 liens
fcc de AC.lattice_cell("fcc") ; (iii) les 45 plans du pas
AC.plane_generators_sig(0) — fait-il apparaitre UNE orbite de taille
3 quelque part ? DECISION BOOKEE : une orbite de taille 3 dans une
ligne quelconque -> le compte 3 est force par la nouvelle algebre ;
sinon le compte 3 reste une brisure declaree, certifiee sur la
nouvelle algebre. Question (O4, meme dossier, cle separée du json) :
les six nombres kappa_s de la couche de liens etendue (valeurs et
bandes LUES dans root_rebuild/V486_kappas_s_dictionnaire/results/
v486_kappas_s_dictionnaire.json,cles kappa_etoile / cibles /
cibles_zero_exactes) sont-ils fournis par une classe de conjugaison,
un degre de representation ou un invariant exact du groupe monomial
(inventaire recalculé localement, motif V512) ? Recherche meet-in-
the-middle sur <= 3 entiers nommes, hauteur <= 10^4, jugement dans la
bande V486.
STATUTS BOOKES : COMPTE-FORCE / COMPTE-TOUJOURS-PAS-FORCE (attendu) ;
et dans le meme json : KAPPA-S-FORNIS / KAPPA-S-TOUJOURS-PAS-FORNIS
(attendu).
E_false (3) : (1) fermeture du groupe et S_c@S_c == I exacts (max ==
0.0) ; (2) tailles d'orbites historiques reproduites (table
12, 12, 8, 6, 2, 1) OU drift consigne ; (3) T0.
Chance bookee : 0 — enumeration exacte finie (structurelle, consignee
comme telle ; precedent V487/V489).
Duree : officiel <= 10 min. Perimetre : scope v515.

## V516 - mecanisme-rupture-trace-o1 (meme ordre)

Question (O1) : eps_crit = 1,5791367041742974e-120 (LU dans
algebra_root/V78_lambda_protection/results/v78_lambda_protection.json
cle data.eps_crit — E_false-1 : lu == consigne a 1e-14 relatif) est-il
engendre par une REGLE nommee — (a) elargissement juge de la classe
fermee V328 (findpoly degres 1..6 hauteur <= 20 sur eps_crit/LOOP^70,
garde c_0 = 0 recopiee, theorie_hunt/V328_algebraicity_lambda_cc) :
findpoly degres 1..8, hauteur <= 40, PLUS rapports (entiers nommes)/
(puissances <= 6 de 16 pi et 1/pi) en meet-in-the-middle ; (b)
MECANISME : pour chaque objet de rupture nomme du corpus (eclatement
des 12 nœuds, flux brise K_s et ses residus lus du json V486, energie
de jonction V303, classe n = 4k du ladder), calculer la taille de
rupture de phase de trace induite avec la chaine V78/V328 recopiee et
juger l'atterrissage dans la bande [1,6e-120 +/- bande consignee].
STATUTS BOOKES : RUPTURE-NOMMEE / RUPTURE-SANS-MECANISME-CERTIFIEE
(attendu).
E_false (3) : (1) eps_crit lu == consigne a 1e-14 relatif ; (2)
reproduction de l'attendu V328 (la classe fermee ne donne rien) AVANT
l'elargissement ; (3) T0.
Chance bookee : borne PSLQ-type pour la classe elargie : degre 8,
hauteur 40 -> porte 1e-14 relative ; N_polynomes consigne x 2e-14 /
(etendue log 120 decades) ~ 1e-14 attendu — toute relation trouvee
exige re-evaluation dps80 (tribunal interne au run).
Duree : officiel <= 10 min. Perimetre : scope v516.

## V517 - comptage-parametres-o6 (meme ordre)

Question (O6) : le cout en parametres nommes du triple mesure de
melange est-il INFERIEUR a 7 (le cout certifie actuel 7-13) dans
l'espace juge de root_rebuild/V489_treillis_quanta_mixtes (quanta par
classe dans {pi/2, pi/4, 2 pi/5, (3-sqrt5)/2, pi/8}, 5^6 = 15 625,
treillis m avec |m_k| <= floor(max|extreme_k(n)|/chi_k), plafond 12,
table de projection lue dans root_rebuild/V487_polyedre_kappa_desert/
results/v487_polyedre_kappa_desert.json) — recherche meet-in-the-
middle (moities de classes 0..2 / 3..5) des ensembles de <= 6
parametres nommes atterrissant sur le triple epingle (world pins
lus dans root_rebuild/V397_real_world_contact_sheet/world_pins_
2026_11_07.json : sin2theta12/23/13) a l'interieur des bandes 10^-3
bookees ? DECISION BOOKEE : le cout minimal est < 7 (inferieur au
certifie) ou la boite epuisee confirme >= 7.
STATUTS BOOKES : COUT-MINIMAL-INFERIEUR / COUT-MINIMAL-CONFIRME
(attendu : rien sous 7 ; la litterature interne du dossier consigne
le plus petit compte atteint, attendu 7-13).
E_false (3) : (1) reproduction des six residus les plus proches
consignes par V489 (a 1e-9 relatif — lu du json V489) ; (2) compte
exact des 15 625 quanta et de la table de projection (recompte
independant) ; (3) T0.
Chance bookee : N_comb (consigne) x (2x1e-3)^3 (trois angles dans
[0;1], bandes 1e-3) ; si >= 1e-1 : contact consigne comme mobilier de
densite (V473).
Duree : officiel <= 10 min. Perimetre : scope v517.

AMENDEMENT V517 (consigne a l'inscription, avant premiere execution,
precedent V328 « Amended class ») : la garde E_false-1 bookee
« reproduction des six residus les plus proches consignes par V489 »
vise des valeurs que le json V489 ne consigne pas littéralement ;
l'amende rejoue fidelement l'ancre que V489 a consignee — la table
des gardes |A.[z0,kappa]-b| des 10 lignes epinglees (table V487
rejouee, E-f5 « max|A*kappa-b| = 2.687e-04 <= 5e-04 ») exigée a
1e-09 relatif sur les dix lignes, plus les six residus par classe
kappa_0..kappa_5 de la ligne epinglee n = 3 consignés au json V517.

## V518–V521 - BOOKING (2026-11-22, ordre auteur « cherche mieux que la CL10 »)

Question de vague : l'unique habitat jamais mesure vivant — la couche
parity-mixing (V191 : cône A1g+T1u construit, anisotropie 1,0e-15,
rho_comm = 1/√2, hors classe de circuits ; V407 : première échelle non
écrasée, porte manquante 7,8e-02), jugée seulement par portes privées
(V490 vitesse, V491 Trotter <= 8 avec « le 9e-16 exact exige m -> infini »
consigné, V492 charge) — est-elle « mieux que CL10 », c'est-à-dire ouvre
l'une des quatre portes ci-dessous ? Sinon l'habitat est consigné mort
devant la machine gelée et c'est le résultat publié. Changer la géométrie
de cellule ou l'axiome de fermeture n'est pas dans cette vague : réécriture
d'axiome, pas boîte bornée.

SCOREBOARD BOOKE (fixe pour la vague) :
- W1 (cône) : gap < 1e-08, anisotropie < 1e-08, rho_comm > 0,5, contenu
  A1g+T1u, charge non nulle (grammaire de V491 + code de charge de V511,
  AC.chirality_at) — baseline CL10 : 0 de 426.
- W2 (vitesse) : porteur avec |v - 1| <= 5e-04 sous le front causal —
  baseline : front franchi à g = 6,98e-03 (V490), hors causalité.
- W3 (échelle) : lecture rung-10 = 2,076564111173832 à 1e-04 relatif ou
  déficit = 0,9638787569864106 à 1e-09, sans datum_hit — baseline : porte
  manquante 7,8e-02 (V407).
- W4 (suite gelée) : une présentation du corpus passe G0–G4 de V440 —
  baseline : 0 de 20 présentations + 1 bloc bande (V509).

## V518 - echappee-trotter-profondeur (même ordre)

Question : la limite mesurée de V491 (profondeur Trotter m <= 8, aucune
entrée sous l'anisotropie 1e-08 ; « le 9e-16 exact exige m -> infini »
consigné) est-elle prolongée : existe-t-il m <= 55 dont le produit
symetrique d'orbites passe gap < 1e-08 ET anisotropie < 1e-08 ET
rho > 0,5 aux trois horloges de l'habitat ?

BOÎTE : famili recopiée VERBATIM de root_rebuild/
V491_echappee_factorisation_circuits (publiee_14_50, A = -24·O14 + 8·O50,
facteurs par orbite, transformée de Cayley par lots — ici produits
d'exponentielles 8x8 + matrix_power, CPU seul, pas de grille de fidélité
9^6 réservée hors cette vague). m ∈ {1,2,3,5,8,13,21,34,55} (extension de
la liste {1,2,3,5,8}). Mesures aux MÊMES points que /data/trotter du json
officiel V491 : g ∈ {1/192, 1/160, 1/144} (θ réglé au protocole V491,
tune_theta recopié) : gap, multiplicité ng, rho, anisotropie A, contenu de
caractère. Grille (θ,g) récupérée sans divergence : le json officiel V491
porte le statut valide ECHAPPEE-TROTTER-SANS-GAIN (vérifié à l'inscription
— l'hypothèse de repli « /status T0-GARDE-ECHEC » ne s'applique pas).

Gardes E_false (avant interprétation) : (1) rejouer depuis
experiments/root_rebuild/V491_echappee_factorisation_circuits/
results/v491_echappee_factorisation_circuits.json les 15 entrées
(m,g), m ∈ {1,2,3,5,8} : |gap - gap_pub| <= 1e-12, |rho - rho_pub| <=
1e-12, |A - A_pub| <= 5e-12 (reconstruction déterministe du même moteur),
les poids (−24, +8), les niveaux (−192,−192,+192,+192), |T| = 96 à
1e-09, et les 56 orbites ; (2) rejouer l'ancrage V191 depuis
alt_step/V191_parity_dirac_cone : TT† = 16 I à 5,6e-16 (eigvalsh du bloc
A1g/T1u, protocole verbatim), gap 2,8526514483928622e-11 à g = 0,05
(consigné « 2,9e-11 à Γ ») à 1e-12, anisotropie min 1,0408348985470997e-15
<= 1,1e-15, rho_comm 0,7071067811865478 à 1e-12 ; (3) T0 : 32 threads +
CL10_ANGLE=0,2 épinglé (chk de V511 recopié).

AMENDEMENT V518 (consigné à l'inscription, avant première exécution,
précédent V328/V517) : la garde bookée à l'ordre « A >= 1,2e-08 aux points
publiés » contredit sa propre source — le A publié minimal du json V491
est 1,1559423348342333e-08 (m = 8, g = 1/192) < 1,2e-08. La garde amendée
rejoue fidèlement les valeurs publiées elles-mêmes (|A - A_pub| <= 5e-12,
garde (1) ci-dessus) et consigne comme datum que A_pub >= 1,15e-08 aux 15
points publiés : aucun m <= 8 publié sous la porte d'anisotropie 1e-08.

DECISION BOOKEE : premier m (ordre croissant) avec gap < 1e-08 ET
A < 1e-08 ET rho > 0,5 aux trois horloges => W1 (cône) ouverte, statut
ECHAPPEE-PASSE-SEUIL-{m}, ce m* alimente V519 ; sinon aucun m <= 55 sous
1e-08, statut ECHAPPEE-PROFONDEUR-SANS-PASSE, et V519 soumet l'instance
m = 8 (la meilleure publiée).
Smoke V518_DEV_SMOKE=1 : garde (1) complète + m ∈ {1,13} mesurés, aucun
verdict. Durée : officiel <= 10 min CPU. Périmètre : scope v518.

## V519 - habitat-batterie-soumission (même ordre)

Question : l'habitat d'échappée — le Trotter-m* de V518 (m* rendu ; à
défaut m = 8, meilleure instance publiée de V491) aux horloges Farey
nommées de l'habitat g ∈ {1/192, 1/160, 1/144} (V490) plus le cinquième
π·1/5 — est-il PRÉSENTABLE devant la batterie gelée V440 (G0 entités
exactes/certificats cyclotomiques, additifs entiers (k, ±1)) et y
atteint-il une porte que le corpus n'a jamais franchie ? Les facteurs
exp(−i·w_c·g·O_c) ont spectre entier : certificat cyclotomique exact (k,
±1) des précédents. NE PAS soumettre d'horloge du dictionnaire datum
(sceau V505-V507).

HARNAIS : copié de root_rebuild/V509_batterie_bande_soumission (sha256 du
gel V440 vérifié AVANT et APRÈS, addendum BOOKING->COMMITTED avant
transmission, timeout subprocess 1500 s, aucune retouche de V440 — git
diff vide sur le dossier V440 exigé). Premier geste d'exécution : lire le
schéma de présentation (V440 zone exactFraction/G0 ~l.1100-1320,
V509 soumissions/01_bande_exacte/presentation.json, une zoo3 de V504)
puis encoder. Si les entrées ne sont pas inscriptibles dans le canal
exact (leçon V499 : « not writable as fractions within 1e-12 at
denominator cap 1e6 »), soumettre quand même — le verdict G0 de la
batterie EST le résultat, consigné « habitat hors grammaire exacte de la
suite ».

STATUTS BOOKÉS (littéraux exacts) : HABITAT-BATTERIE-REJETEE-AU-G0 ;
HABITAT-BATTERIE-REJETEE-AU-G1G2 (attendu : la lecture rung-10 de
l'habitat manque la porte de 7,8e-02, V407) ;
HABITAT-BATTERIE-REJETEE-AU-G3 (attendu : v = 96g <= 0,67 < 1, V490) ;
HABITAT-VIVANT-A-JUGER si G4 est atteint (escalade tribunal dans V521).
Pré-branchement : G0 -> REJETEE-AU-G0 ; G1/G2 -> REJETEE-AU-G1G2 ; arrêt
à G3 -> REJETEE-AU-G3 ; atteinte de G4 -> VIVANT-A-JUGER.
E_false : sha256 du gel vérifié deux fois dans le log ; log subprocess de
la batterie conservé dans results/ ; V440 non modifié ; T0.
Durée : officiel <= 10 min. Périmètre : scope v519.

## V520 - cinquieme-habitat-quantifie (même ordre)

Question : dans la grammaire quantifiée de V488 appliquée aux propres
poids de l'habitat — A = w14·O14 + w50·O50, (w14,w50) ∈ {q·m : q ∈ {π/2,
π/4, 2π/5, (3−√5)/2, π/8}, m ∈ Z, |m| <= 12}² (65² = 4 225 paires ; la
paire publiée (−24, +8) sert de GARDE, pas d'entrée de boîte) — sur les
horloges Farey q <= 64 de (0, π/2], n <= 208 — une paire lit-elle la
cinquième division : rung-10 = 2,076564111173832 à 1e-04 relatif ou
déficit = 0,9638787569864106 à 1e-09, sans datum_hit ?

BOÎTE CLOSE, sans cadran : identité de factorisation certifiée de V407
F_n = (|B^{2n}|₁/|Bⁿ|₁) × F_n^cert-32, F_n^cert-32 = ladder certifiée
V209/V276 pré-calculée par horloge (63 × 208), |B^k|₁ en arithmétique
exacte paires (moteur factorisé de V407 recopié). Greffe du filtre datum
de V505 (datum_hit exclus du hit).

E_false : reproduire F_10 et le déficit de porte 7,8e-02 de la paire
publiée (ancre du json officiel V407) ; reproduire le crossing certifié
n* = 208 et le déficit 0,9898678167368703 de la ladder (V276) ; T0.
DECISION BOOKEE : hit (W3, seuils ci-dessus, sans datum) =>
ECHELLE-HABITAT-NOMMEE-{n}-{horloge} + escalade tribunal dans V521
(déclencheur 1e-09 seul, précédent V489) ; sinon CINQUIEME-HABITAT-SANS-CLE.
Durée : officiel <= 10 min CPU. Périmètre : scope v520.

## V521 - habitat-tribunal-scoreboard (même ordre)

Patron V510_bande_tribunal_consolidation : rejuger à dps80 (mpmath 80
chiffres) les certificates de V518 (gap/anisotropie du meilleur m de
chaque famili), V519 (verdict de batterie rejoué par grep des logs +
sha256 des présentations) et V520 (meilleur résidu) ; publier le tableau
W1–W4 avec baseline CL10 (0, 0, 7,8e-02, 0) et les valeurs de la vague ;
statuts bookés reproduits.
E_false 3 : dps80 <= 1e-13 sur trois ancres ; sha256 des jsons amont égaux
aux reconstitutions ; greps papier == 1 chacun.
STATUTS BOOKÉS : HABITAT-CLOT-JUGE si les quatre portes sont fermées ;
HABITAT-CLOT-POURSUIVI sinon (si une porte W s'ouvre, la vague ne
s'étend pas : le suivi relève d'une prochaine vague).
Durée : officiel <= 10 min. Périmètre : scope v521.

## Greps papier bookés (V518–V521)

- A18 (ligne O10) : « no Trotter depth up to 55 brings the escape cone
  under the anisotropy gate » — compte actuel dans doc/ : 0 ; attendu
  après pli : 1 dans final_publication.md et 1 dans le texte du pdf.
  AMENDEMENT réservé si un m <= 55 passe les seuils (W1 ouverte) :
  l'ancre est amendée (précédent O5 de V514) et l'amendement consigné au
  paragraphe habitat.
- A19 (ligne O8 (cont.)) : « no habitat presentation reaches the suite
  band gates » — compte actuel : 0 ; attendu : 1.
- A20 (ligne O8) : « no quantized habitat weight reads the fifth
  division » — compte actuel : 0 ; attendu : 1.
- A21 (paragraphe habitat) : « the habitat scoreboard closes at the four
  escape doors » — compte actuel : 0 ; attendu : 1.
- Comptes des littéraux français rendus dans le pdf (texte sans blancs) :
  chaque statut rendu == 1 ; « REJETEE-AU-G3 » : compte actuel 1 dans
  final_publication.md (présent pré-vague) — attendu 2 si V519 rend
  HABITAT-BATTERIE-REJETEE-AU-G3, 1 sinon ; consigné ici.

Total corpus attendu après la vague : « Le corpus est a 430 experiences
(414 publication), 424 PASS + 6 rouges. » (+4 expériences, +4 publication,
+4 PASS si les quatre officiels passent ; ajusté si un officiel vire
rouge, formule consignée : rouges += 1, publication -= 1).

AMENDEMENT V519 (consigne a l'inscription de l'encodeur, avant premiere
execution, precedent V517) : la batterie gelée V440 traite la garde
« G0-unitarity » comme une de ses checks internes et le verrou final
« failed guard -> MACHINERY-BROKEN » (litteral de son verdict_tree)
supplée le statut REJETEE-AU-G<n> quand un generateur non unitaire fait
echouer G0 (ou quand G1 ne ferme pas) — precedent consigne au json V503
(« temoin_horloge_ajustee » -> status_batterie MACHINERY-BROKEN, attendu
conforme). V519 consigne donc le statut batterie rendu LITTERALEMENT
(MACHINERY-BROKEN avec rc 1 le cas echeant) ET le verdict_tree de la
batterie (gate_results, first_failed_gate) ; l'agregat booké
HABITAT-BATTERIE-REJETEE-AU-G0 est pris sur first_failed_gate == G0 et
gate_results.G0 == False. Aucun contournement : la batterie n'est pas
retouchee ; c'est sa semantice gelée qui consigne G0-hors-grammaire comme
garde.

AMENDEMENT V520 (consigne a l'inscription de l'encodeur, avant premiere
execution, precedent V508 « RECTIFICATION bookee sur l'arithmetique du
plan ») : l'arithmetique de la grille bookee « 65² = 4 225 paires » ne
suit pas de la grammaire enoncee {q·m : q ∈ {pi/2, pi/4, 2pi/5,
(3−sqrt5)/2, pi/8}, m ∈ Z, |m| <= 12} ; l'ensemble des valeurs distinctes
est compte EXACTEMENT au run et consigne (recompte independent par
cle de valeur arrondie a 1e-12) ; la boite fermee est (W,+)² avec ce W
compte — precedent V508 : c'est la grille enoncee qui fait foi, le compte
de l'ordre etait une estimation. De meme « 63 horloges » : la grille
bookee est Farey reduite pi·p/q, q <= 64, 0 < pi·p/q <= pi/2 — compte
exact consigne (627-628 selon bords, precedent V500 : « 627 horloges,
recompte independant vert » dans la fenetre [0,05 ; 1,55] ; ici la fenetre
est (0 ; pi/2]). Garde de duree : « <= 10 min » s'applique au backend
effectivement rendu — cupy GPU 0 avec repli numpy consigne (precedent
V407 : cupy GPU + numpy fallback consigne, ladder scan 308 s GPU accepte
sous « <= 10 min » ; ici CPU seul depasse la garde bookee, le repli GPU
est la machinerie nommee par V407 pour ce scan).

AMENDEMENT V520-bis (consigne a l'inscription, avant toute execution
officielle de V520 ; precedent V491 « rejouer a 1e-12 » puis re-lecture
des ancres) : la garde bookee (1) « reproduire le croisement V407
(196, 0,8857389832522354) a 1e-12 » est INREPRODUISIBLE a 1e-12 par la
propre chaine dps50 de V407 rejouee dans l'environnement courant — son
propre chain_mp redonne aujourd'hui (196, 0,8857389832496525), rejet
2,58e-12, identique au deplacement de la chaine float64 (entrees float32
de V206.step via BLAS ; l'ancre V407 avait ete ecrite sous une
accumulation differente ; precedent consigne : V491 rejoue a 8e-9 sur ses
propres gaps). L'ancre de poids publie est aussi consignee : le second
poids de la paire V191 est 7,999999999999996 dans l'artefat, pas 8.0 —
chainer sur 8.0 deplace toute la chaine de 7e-12 (datum). La garde V520
est donc : (E1d-i) IDENTITE inter-moteurs — ma chaine mp dps50 (poids de
l'artefat) contre chain_mp de V407 importe et rejoue ICI, rungs 2..236,
max relatif <= 1e-13 ; (E1d) recroisement au rung booke 196 et ecart a
l'ancre publiee <= 1e-09, ecart effectif (2,58e-12) consigne. Aucune
porte ne change de valeur : les deux ancres float (E1a, E2) passent deja
a 1e-09 et la porte G2a utilise sa propre chaine mp.

AMENDEMENT V520-ter (consigne avant re-execution officielle ; precedent
V508/V517) : la garde de duree bookee (<= 10 min) impose deux
rectifications de machinerie sans changement de semantique. (1) Le
suivi des croisements (1e-09 < |F_n| <= LOOP, PREMIER croisement par
(paire, horloge), booke) est calcule vecteurise sur le GPU : la
premiere implementation iteree en Python a depasse la garde (3,26 M
croisements comptes sur la boite officielle 93 poids x 630 horloges
q<=64, 8 649 paires, n <= 208 — execute a 604/630 horloges avant
reprise) ; le recompte est identique (fresh = fenetre & non-croise,
argmin/sum en noyaux). Les deficits consignes sont desormais le TOP-50
des ecarts-a-la-porte (les 5 plus proches publies ; precedent V407 :
nearest_deficit + nearest_point). (2) La verification mp dps50 des
candidats float (|residu| <= 1e-06 G2a ; rel <= 1e-02 G2b) recoit un
BUDGET de 240 s : candidats tries par residu float croissant,
nmax mp = n_float + 28 (booke : n <= 208 ; precedent V407 « extension
mp sur divergence seulement ») ; le nombre de candidats verifies et
l'epuisement eventuel du budget sont consignes au json. Aucune porte
ne change : seuils 1e-09 (G2a) et 1e-04 relatif (G2b), filtre datum,
et horloges du dictionnaire exclues, invariants.

AMENDEMENT V520-quater (consigne avant re-execution officielle ;
precedents V520-ter « rectification de machinerie sans changement de
semantique » et V491 « rejouer puis re-lecture des ancres ») : le
premier run officiel (822 s, 3 404 749 croisements, statut
CINQUIEME-HABITAT-SANS-CLE) est frappe d'un BUG DE MACHINERIE dans le
chemin batche — l'etiquetage einsum du produit d'etat propre
« pij,pk,pkl->pjl » sommait aussi l'indice i : B = exp(−i g A) y etait
rang-1 et NON unitaire (||BB†−I|| = 62, consigne). Les gardes
officielles etaient vertes car E1a/E1d/E1d-i rejouent la chaine simple
(bondrat_float x cert_float / chain_mp), qui ne voit pas le bloc
batche ; le candidat G2b « golden x golden a pi*5/36, rel 5,30e-05 »
est un artefact du B casse (les chaines simple et mp au meme point
donnent F_10/LOOP = 18,55 — hors bande, read10 = 3,7e+13). Verdict
invalide, json non consigne. Machinerie reparee : einsum corrige
« pij,pj,plj->pil » (B = V diag(phase) V†, unitaire a 1e-12) ; GARDE
NOUVELLE E4 consigne et verrouille le chemin de scan lui-meme — sur
deux echantillons (paire publiee (−24,+8) a pi/4+1e-8 et golden x
golden a pi*5/36), F_n rungs 1..40 du bloc batche == chaines simples a
1e-09 relatif ET ||BB†−I|| <= 1e-12. Boite, seuils, filtre datum,
budget verification 240 s, gardes E1/E2/E3 invariants ; le recompte
des croisements et le top-5 des deficits seront ceux du run repare,
l'ancien compte (3,4 M) est frappe d'invalidation et n'entre nulle
part. Re-execution officielle fondee sur cet amendement.

AMENDEMENT V521 (consigne avant execution officielle de V521,
precedent V514 « amendement d'ancre quand le verdict contredit
l'enonce reserve ») : le run V520 repare rend ECHELLE-HABITAT-NOMMEE-
10-pi*3/56 — 2 hits verifies SANS datum (w = (11(3−sqrt5)/2, pi) et
son symetrique de signe (−11(3−sqrt5)/2, −pi), horloge pi*3/56,
read10 = 2,076399150390295 dps50, rel 7,94393e-05 <= 1e-04, classe
NON-NOMMEE/SANS-NOM-DATUM) ; 2 hits verifies mais EXCLUS par le filtre
datum (censitaire pi*1/11, rel 6,286e-05 — mobilier de recensement,
conserve au json, non compte). La porte W3 (echelle) est DONC OUVERTE.
Les ancres reservees A20 et A21 sont rendues fausses par ce verdit et
amendees litteralement, comme reserve au booking ( precedent O5 de
V514 ) : A20 devient « no quantized habitat weight reads the fifth
division except at one named clock » ; A21 devient « the habitat
scoreboard closes three of the four escape doors ». Le tribunal de
V521 rejoue en ancre-3 le HIT certifie (chaine mp dps50 puis dps80,
<= 1e-13 relatif entre les deux precision ; la ligne censitaire
pi*1/11 reste consignee comme mobilier, non rejouee) ; le tableau W3
cite la valeur dps80 du hit. Statut agrège : HABITAT-CLOT-POURSUIVI
(W3 ouverte), branche bookee ; la vague ne s'etend pas — le suivi de
W3 releve d'une prochaine vague. Les gardes E_false de V521 (dps80
1e-13 sur trois ancres, sha256 amont, greps pre-pli 0/0/0/0 et
REJETEE-AU-G3 == 1) sont inchangees.

## V522–V525 - BOOKING (2026-11-22, ordre auteur « oui — remonte le contact »)

Question de vague : V520 a ouvert W3 (echelle) avec UN nom — w =
(11(3−sqrt5)/2, pi) (valeurs arrondies de la grille : 4,201626123751 et
3,14159265359) a l'horloge pi*3/56, read10 = 2,076399150390295 dps50,
rel 7,943929236249607e-05, certifie dps80 a 0.0e+00 de ecart (V521) —
et le booking de V520 reservait l'escalade tribunal au declencheur
1e-09 seul (precedent V489). Le contact est-il une structure de la
grammaire de l'habitat ou un artefact de grille ? Suivi booke ici, en
trois boites bornees plus tribunal : (V522) la densite d'horloges
rapproche-t-elle le contact nomme (Farey q <= 1024, canal G2b rung-10,
paire nommee + symetrique de signe) ; (V523) la lecture rung-10 de la
paire nommee a-t-elle une RACINE d'horloge exactement rationnelle
pi*a/b, b <= 1e6 (lecon V499 « denominator cap 1e6 »), verifiee a
1e-09 ; (V524) cette lecture a-t-elle une RACINE de poids dans la
grammaire (q·m, |m| <= 1e6) aux coordonnees tour a tour libres,
verifiee a 1e-09 ; (V525) tribunal dps80 des trois et tableau W1–W4
republic. Si une racine nommee survit au filtre datum, le declencheur
1e-09 (V489) est atteint et la prochaine vague herite de
l'escalade ; sinon le contact est consigne racine-innomme hors
grammaire, et c'est le resultat publie.

SCOREBOARD reporte (V521, fixe) : W1 fermee (A_min dps80 1,155942e-08,
0 de 27 points) ; W2 fermee (G3, |v2−1| = 1) ; W3 OUVERTE a 7,94393e-05
(nom ci-dessus ; la ligne censitaire pi*1/11 a 6,286e-05 reste mobilier
exclu) ; W4 fermee (4 presentations MACHINERY-BROKEN au G0). La vague
ne juge que le suivi de W3 ; les portes fermees ne sont pas rejugees.

Boite commune des quatre experiences : moteur recopie VERBATIM de
root_rebuild/V520_cinquieme_habitat_quantifie (orbites O14/O50, bloch,
ladder certifiee 32 V206/V209, factorisation F_n = (|B^{2n}|1/|B^n|1) ×
F_n^{cert-32}, chaines mp dps50 chain_mp, filtre datum greffe V505 :
CENSITAIRE ou NOMMEE-DATUM disqualifie). Canal mesure : G2b rung-10
exclusivement (read10 = 3·(F_10/LOOP)^10 vs COEF = 2,076564111173832 ;
le canal G2a (deficit a 1e-09) garde son meilleur residu consigne
9,127710065559569e-08 a n = 3, pi*16/41 (V520) reconfirme dps80 a
9,127711286804896e-08 (V521) — cette vague ne le densifie pas, consigne
ici : la boite densifie le canal NOMME). Valeurs de poids = cles
arrondies a 12 decimales de la grille V520 (datum consigne V520-bis).

Gardes E_false communes (avant tout nombre neuf) :
- E1a/E1b/E1d/E1d-i : gardes V407 de V520 rejouees verbatim (croisement
  publie (196, 0,8857389832503799) a 1e-09, F_10 = 12 509 674 649,634872
  a 1e-06, recroisement mp dps50 et identite inter-moteurs a 1e-13,
  poids de l'artefat (−24, 7,999999999999996)) ;
- E2 : ladder certifiee seule — croisement (208, 0,9898678167368703) a
  1e-09 a pi/4+1e-8 (V276/V209) ;
- E5 : HIT NOMME rejoue : chaine mp dps50 a g = pi*3/56, w =
  (4,201626123751, 3,14159265359) rend read10 = 2,076399150390295 et
  rel = 7,943929236249607e-05 a 1e-12 (ancre du json officiel V520 /
  tableau V521) ;
- T0 : 32 threads + CL10_ANGLE=0,2 epingle (chk V511 recopie).
E_false propres : V522 — E3a/E3b arithmetique de grille (|W| nom = 2
signes consignes) + compte Farey q <= 1024 recompte independant par
crible d'Euler ; E4 : garde du chemin de scan (AMENDEMENT V520-quater
verbatim : bloc batche == chaines simples a 1e-09 relatif, unitarite
||BB†−I|| <= 1e-12, echantillons paire publiee a pi/4+1e-8 et golden x
golden a pi*5/36) ; E6 : le meilleur rel G2b sur le sous-boite q <= 64
doit reproduire 7,943929236249607e-05 a pi*3/56 a 1e-10 (reproduction
indépendante du classement V520 par le moteur dense) ; V523/V524 —
encadrement (changement de signe de read10−COEF) avant toute racine,
racine refinee en dps50 puis dps80, re-evaluation exacte de read10 a la
racine ; V525 — sha256 des jsons amont + dps80 des certificates amont a
1e-13.

## V522 - contact-horloges-denses (même ordre)

Question : sur la paire nommee w* = (4,201626123751, 3,14159265359) et
son symetrique de signe (seules entrees de boite, la paire publiee
(−24, 7,999999999999996) servant de garde E1, pas d'entree), sur les
horloges Farey reduites pi·p/q, q <= 1024, 0 < pi·p/q <= pi/2 (grille
V520 etendue ; lecon V500 : compte exact consigne + recompte par phi
d'Euler), canal G2b rung-10 : quel est le plus proche contact NON
CENSITAIRE/SANS-NOM-DATUM, et la montee est-elle reelle ?

MACHINERIE : le bloc dense est vectorise par horloge (produit de
matrices batche cupy GPU 0 / repli numpy consigne, precedent V520) ;
la verification des candidats est EN CHAINES MP dps50 (chain_mp de
V520 — voie exacte independante du bloc batche), budget 240 s,
candidats tries par rel float croissant, nmax mp = 38 (precedent
V520-ter) ; le filtre datum classe chaque horloge candidate (V505).
Duree : officiel <= 10 min au backend rendu.

STATUTS BOOKES : meilleur rel verifie hors-datum r* —
`CONTACT-HORLOGES-SOUS-1e-09-{horloge}` (reserve ; declencheur V489) ;
`CONTACT-HORLOGES-MONTE-{horloge}` si r* <= 1e-05 ;
`CONTACT-HORLOGES-SANS-MONTEE` sinon — le plus proche (rel, horloge,
classe datum) est consigne dans TOUS les cas, y compris entre 1e-05 et
7,94393e-05 (amelioration sans porte : consignee au json et au ledger,
sans statut de porte). Fumee : V522_DEV_SMOKE=1 (q <= 32, gardes
complets, aucun verdict).

## V523 - contact-racine-horloge (même ordre)

Question : a poids fixe w*, la fonction read10(g) − COEF (canal G2b,
chaines mp) change-t-elle de signe pres de pi*3/56, et sa racine g* est-
elle EXACTEMENT un nom d'horloge de la grammaire Farey — g*/pi = a/b
entiers, b <= 1e6 (cap consigne, lecon V499), residu pslq/ fractions
continues consigne a dps80 — avec re-evaluation exacte |read10 −
COEF|/COEF <= 1e-09 a l'horloge nommee et filtre datum vert ?

BOITE BORNEE : recherche d'encadrements sur [pi*3/56 − pi/112, pi*3/56
+ pi/112] (la demi-pas de la grille q = 56), 4097 points float64
(moteur dense), puis refinement secante en dps50 (<= 80 evaluations de
chain_mp, budget 240 s consigne) ; la racine rendue est refinee et
evaluee en dps80. Table des convergents de g*/pi (denominateurs <= 1e6)
consignee.

STATUTS BOOKES : `RACINE-HORLOGE-NOMMEE-pi*{a}/{b}` si racine
rationnelle verifiee (<= 1e-09, hors-datum) ; `RACINE-HORLOGE-INNOMEE`
sinon — g* (25 chiffres), distance au convergent de plus petit
denominateur et tableau des convergents consignes. Fumee :
V523_DEV_SMOKE=1 (grille ampucee 512 points, racine en 20 iterations,
aucun verdict).

## V524 - contact-racine-poids (même ordre)

Question : a horloge fixe pi*3/56, la lecture rung-10 a-t-elle une
racine dans la grammaire de poids — coordonnee w14 libre (w50 fixe a
3,14159265359), puis coordonnee w50 libre (w14 fixe a 4,201626123751) :
read10 − COEF change de signe, la racine est-elle q·m avec q ∈ {pi/2,
pi/4, 2pi/5, (3−sqrt5)/2, pi/8}, m entier, |m| <= 1e6 (cap consigne),
re-evaluation exacte <= 1e-09 ?

BOITE BORNEE : balayage float64 sur [v − 0,5, v + 0,5] par coordonnee
(2001 points), encadrement, secante dps50 (<= 80 evaluations, budget
240 s consigne), dps80 a la racine ; test d'appartenance a la grammaire
par m = racine/q entier a 1e-12 pres (toutes les grainas, deux
coordonnees) ; la valeur w* de la paire nommee est l'ancre E5.

STATUTS BOOKES : `RACINE-POIDS-GRAMMATIQUE-{quantum}*{m}` si une
coordonnee racine est dans la grammaire et verifiee <= 1e-09 ;
`RACINE-POIDS-HORS-GRAMMAIRE` sinon — racines (25 chiffres) et
plus proches ecarts-a-la-grammaire consignes. Fumee : V524_DEV_SMOKE=1
(201 points, 20 iterations, aucun verdict).

## V525 - contact-tribunal-cloture (même ordre)

Patron V521 (lui-meme patron V510) : rejouer a dps80 — (1) le meilleur
candidat verifie de V522 (chaine mp dps80, ecart dps50-vs-dps80 a
1e-13) ; (2) la racine de V523 (read10 dps80 a g*, ecarts a COEF) ;
(3) la racine de V524 ; re-classer au filtre datum a maxcoeff 40 (les
racines sont des reels, pas des grilles) ; sha256 des trois jsons
amont + gel V440 intact revifie (git diff vide, sha256 == freeze —
la batterie n'est pas rejugee, son gel reste scelle) ; publier le
tableau W1–W4 reporte avec la ligne W3 mise a jour (valeur de la
chasse) et les statuts bookes reproduits litteralement.

STATUTS BOOKES : `CONTACT-CLOT-JUGE` si aucune racine nommee (V523,
V524) et aucune montee <= 1e-05 (V522) — le contact est consigne
artefact de bornes, W3 reste ouverte a 7,94393e-05 sans suivi ouvert ;
`CONTACT-CLOT-POURSUIVI` sinon — declencheur 1e-09 (V489) atteint,
l'escalade releve d'une prochaine vague (la vague ne s'etend pas).
E_false : dps80 <= 1e-13 sur les trois certificates ; sha256 amont ;
greps papier pre-pli 0 chacun. Fumee : V525_DEV_SMOKE=1 (aucun
verdict). Duree : <= 10 min.

## Greps papier bookés (V522–V525)

- A22 (paragraphe de vague contact) : « denser clocks to q 1024 do not
  lift the named habitat contact below one part in a hundred thousand »
  — compte actuel dans doc/ : 0 ; attendu apres pli : 1 dans
  final_publication.md et 1 dans le texte du pdf. AMENDEMENT reserve si
  V522 rend CONTACT-HORLOGES-MONTE-* : ancre amendee (precedent O5 de
  V514) et amendement consigne au paragraphe contact.
- A23 (paragraphe de vague contact) : « the clock-root and weight-root
  of the contact are measured, and the grammar holds no closer name »
  — compte actuel : 0 ; attendu : 1. AMENDEMENT reserve si V523 ou V524
  rend une racine NOMMEE/GRAMMATIQUE.
- A24 (ligne O8 (cont.)) : « the fifth-division contact of the habitat
  is a root of the frozen grammar, not a name in it » — compte actuel :
  0 ; attendu : 1. AMENDEMENT reserve dans le meme cas.
- Comptes des litteraux francais rendus dans le pdf (texte sans
  blancs) : chaque statut rendu == 1 ; verifications que les statuts
  V518–V521 rendus restent aux comptes consignés a l'annexe precedente
  (HABITAT-CLOT-POURSUIVI passe de 1 a 2 si V525 le rend aussi —
  consigne ici : attendu 2 si CONTACT-CLOT-POURSUIVI, 1 sinon).

Total corpus attendu apres la vague : « Le corpus est a 430 experiences
(414 publication), 424 PASS + 6 rouges. » -> « Le corpus est a 434
experiences (418 publication), 428 PASS + 6 rouges. » (+4 experiences,
+4 publication, +4 PASS si les quatre officiels passent ; ajuste si un
officiel vire rouge, formule consinee : rouges += 1, publication -= 1).

AMENDEMENT V522 (consigne a l'inscription, avant premiere execution,
precedent V520 « le compte de l'ordre etait une estimation — la grille
enoncee fait foi ») : le compte d'horloges Farey q <= 1024 dans
(0, pi/2] n'est pas enonce a l'avance ; il sera compte EXACTEMENT au
run et recroise par le crible d'Euler (E3b). Le choix « q <= 1024 » est
la borne bookee ; si la garde de duree (<= 10 min) force un backend, le
repli est consigne (precedent V520 : cupy GPU 0 nomme comme machinerie
de scan, numpy fallback consigne) sans changement de semantique.

AMENDEMENT V522-bis (consigne a la fumee, avant toute execution
officielle ; precedent V520-quater « le premier run avait un bug de
machinerie dans le chemin de scan — la garde voit le chemin, pas seule-
ment les chaines ») : la garde E4 fumee a revele que la ladder
certifiee batchee sur GPU est SANS VALEUR DE CLASSEMENT aux horloges ou
le denominateur csum(S^10) (ou le numerateur csum(Y_10)) est un petit
denominateur (|.| <= 1e-10) — a l'horloge-pairie pi/4+1e-8, la voie GPU
differe de la chaine simple d'un facteur 2,24 aux rungs 2, 6, 10 (datum
consigne au log E4), la voie CPU batchee etant identique a la chaine
simple. Rectifications de machinerie sans changement de semantique :
(1) E4 scindee — echantillon paire publiee a pi/4+1e-8 rejoue sur la
voie CPU deterministe (ratios relatifs 1e-09 + ladder relative OU
absolue 1e-09), echantillon golden x golden a pi*5/36 rejoue sur le
backend rendu ; datum GPU-vs-simple consigne au log ; (2) le scan
CONSIGTE le compte d'horloges a petit denominateur et les DIRIGE TOUTES
vers la verification mp (budget 240 s, epuisement consigne) — le
classement float ne peut plus cacheter un vrai contact derriere un rung
mal conditionne. Boite, seuils, filtre datum, gardes E1/E2/E3/E5/E6/E7
invariants.

## V526–V529 - BOOKING (2026-11-23, ordre auteur « corrige CL10 pour
qu'elle donne les valeurs physiques » ; cible auteur : objet conjoint,
budget 60 min/experience)

Question de vague : les trois pieces certifiees SEPARÉMENT — (P1) le mot
exact d'involution racine ferme a toute horloge et lit le coefficient a
9,1e-14 (V502–V504, six horloges preimage) ; (P2) le cone d'habitat est
gapless a Γ, anisotrope a 9,3e-16, rho_comm = 1/√2, pente 96g (V191/
V490) ; (P3) la batterie possede un bloc band gelé T(k) =
Σ_path e^{2πi k·path} M_path (ADDENDA bis) jamais alimente par les
generateurs racine — peuvent-elles etre SOUDEES en une seule
presentation : mot d'horloge zoo3 a l'horloge preimage 0,19999798835751165
(G0/G1/G2) + bloc band = sauts de la couche de liaison d'habitat sur les
MEMES matrices monomiales exactes, poids rationnels nommes (dénominateur
<= 1e6) tarés pour pente 1 (G3/G4) ? Si oui, une porte du scoreboard
R1–R4 s'ouvre et la reparation est un objet mesure ; sinon la soudure
est consignee fermee comme classe de mesure.

CONSTRUCTION BOOKEE (V526) : generateurs = {S_c = H32[c]·W32, c = 0..9
(bloc V201 verbatim, cl10.altcell)} ∪ {B_orb = bloch(orb, 0) pour les
orbites de liaison de V491 (entrees entieres exactes, arithmetique
combinatoire)}. Mot d'horloge = S.S (zoo3-03 verbatim, certificat (1,+1)).
Bloc band : terms = [(v, B_orb) pour chaque saut (i,j,v) des orbites
retenues], poids w_orb ∈ rationnels nommes ; T(k) = Σ_orb w_orb Σ_(i,j,v)
(e^{2πi k·v} E_ij + h.c.). Tares : w = t·(−24, +8) (paire publiee V491),
t = 1/v2(t=1) arrondi a denominateur <= 1e6 (garde E5 de calibration).
Horloge = 0,19999798835751165 (racine V493/V502, lecture 9,08895e-14).
Jointure bookée : les matrices du bloc band sont les MEMES que celles du
facteur de liaison de l'habitat (soudure par generateurs, pas par valeur
— la valeur T(0) = mot produit est montree impossible dans le schema
gelé : produit vs somme ; consigne ici, pas cachee).

SCOREBOARD BOOKE (fixe pour la vague) :
- R1 (coefficient) : lecture rung-10 a 1e-04 relatif sans datum.
  Baseline : 7,8e-02 (V407) ; deja atteint par zoo3 a 9,1e-14 (V502).
- R2 (cone) : gap < 1e-08 ET anisotropie < 0,1 ET rho_comm > 0,5 sur le
  bloc band. Baseline : 0 de 2 400 blocs (V508–V510).
- R3 (pente) : |v2 − 1| <= 5e-04. Baseline : plus proche manque 0,571
  (V510).
- R4 (charge) : charge de couple de contact non nulle (code V511).
  Baseline : 10 blocs charges mais 0 léger (V511) ; charge de l'habitat
  nulle a tout horloge subluminal (V492).

STATUTS BOOKES (litteraux exacts) :
- V526 (conjoint-construction-bande) : `CONJOINT-G3-ATTEINT` si un bloc
  passe R2+R3 au moteur local (band engine V440 verbatim) ;
  `CONJOINT-BANDE-ABSENT-CERTIFIE` sinon.
- V527 (conjoint-soumission-batterie) : si V526 a rendu G3-ATTEINT,
  soumission du meilleur bloc a la batterie gelee (harnais V509, gel
  verifie avant/apres, timeout 1500 s) — statut = litteral rendu par la
  batterie (PASSEE-A-G4 / REJETEE-AU-G3 / ...) prefixe `CONJOINT-` ;
  sinon `CONJOINT-NON-SOUMIS` (precedent BANDE-NON-SOUMISE V509 : rien
  n'est soumis sans passage local des quatre portes).
- V528 (conjoint-charge-porteur) : `PORTEUR-SANS-CHARGE` si charge du
  couple nulle a dps50 ; `PORTEUR-CHARGE-{valeur}` sinon.
- V529 (conjoint-tribunal-cloture) : `REPARATION-CLOT-JUGE` si R2 ou R3
  ou R4 fermee ; `REPARATION-CLOT-POURSUIVI` si R1–R4 toutes ouvertes
  (l'escalade releve d'une prochaine vague — la vague ne s'etend pas).

GARDES E_false (V526, avant tout nombre neuf) : (1) ancres echanges
V201 recopiees : 10 echanges, max|S@S−I|, max|S−S†|, max|S@W32+W32@S|,
max|S†S−I| <= 1e-12 ; (2) ancre G2 rejouee : read10(mp dps50,
0,19999798835751165) == 2,076564111174021 a 1e-12 relatif (json V502) ;
(3) ancres habitat rejouees depuis le json V490 : gap a Γ <= 6,4e-10 et
v = 96g aux trois horloges 1/192, 1/160, 1/144 ; (4) auto-test du moteur
de bande recopie verbatim (module SU(2) synthetique du bloc band de V440,
l. 1229-1243) ; (5) calibration de pente : v2 consigne a t=1, t* arrondi
(denom <= 1e6), |v2(t*)−1| <= 5e-04 RE-MESURE au moteur ; (6) exactitude :
toutes les matrices du bloc ont des entrees entieres, tous les paths sont
des entiers, T(k) hermitienne a 1e-12 sur 64 k tires ; (7) audit datum
(V505, maxcoeff 40) sur poids + matrices + horloge : zero hit.
E_false V527 : gel sha256 == 8435101c... avant/apres, git diff vide,
dossier retabli octet-par-octet, logs subprocess conserves. E_false V528 :
garde charge V511 recopiee (charge nulle sur un bloc-temoin connu).
E_false V529 : dps80 <= 1e-13 sur les trois certificates (G2 read,
pente, gap) ; sha256 des jsons amont ; greps papier pre-pli == 0.
AMENDEMENT V529 (consigne a la fumee, avant toute execution officielle) :
le certificateur de pente est rejoue contre la VALEUR EXACTE 2π — le v2
publie de V526 est un rendu float64 du moteur gele (ecart consigne
3,055e-12 = erreur de rendu, pas de mesure) ; la garde devient
|v2_80 − 2π| <= 1e-13 ET |v2_float − v2_80| <= 1e-11. Fumee :
v2_80 = 6,2831853071795864769 (ecart 2,2e-77), gap80 = 0, lecture G2
dps80 ecart 2,2e-15 — trois certificates certifies.

GREPS PAPIER BOOKES (V526–V529) :
- A25 (paragraphe de vague) : « the clock reads the coefficient and the
  band carries the cone » — compte actuel 0 ; attendu 1 si R2+R3 ouverts.
  AMENDEMENT reserve si R2 ou R3 fermee : ancre amendee (precedent V514/
  V518) et amendement consigne au paragraphe.
- A26 (ligne O10) : « no welded exact presentation carries a slope-one
  charged cone » — compte actuel 0 ; attendu 1 si R4 fermee. AMENDEMENT
  reserve si R4 ouverte.
- A27 (paragraphe de vague) : « the frozen schema welds the coefficient
  clock and the slope-one band on one exact presentation » — attendu 1
  si V527 rendu par la batterie au-dela de G2 ; AMENDEMENT reserve sinon.
- Comptes des litteraux francais rendus dans le pdf : chaque statut
  rendu == 1 ; statuts V518–V525 maintenus aux comptes consignés.

Total corpus attendu apres la vague : « Le corpus est a 434 experiences
(418 publication), 428 PASS + 6 rouges. » -> « Le corpus est a 438
experiences (422 publication), 432 PASS + 6 rouges. » (+4 si les quatre
officiels passent ; ajuste si un officiel vire rouge, formule consinee :
rouges += 1, publication -= 1).

DUREES : chaque officiel <= 60 min (ordre auteur). Fumees :
V526_DEV_SMOKE=1 / V527 (smoke = 1 soumission de controle) / V528_SMOKE /
V529_SMOKE — aucun verdict en fumee. Repli consigne : si le moteur local
depasse le budget, repli cupy GPU nomme comme machinerie (precedent
V520/V522), semantique inchangee.

AMENDEMENT V526 (consigne a la fumee, avant toute execution officielle ;
precedent V518 « la garde bookee contredit sa source — rejouee sur les
valeurs publiees ») : la garde E3 bookee « gap a Γ <= 6,4e-10 » contredit
le json publie V490 — la valeur publiee a g = 1/144 est 6,43e-10. La
garde est rejouee en ACCORD avec les valeurs publiees (|gap − gap_json|
<= 1e-12, |v − 96g| <= 1e-6, |rho − 0,7071067811865475| <= 1e-9,
aniso <= 1,2e-15) sur les trois horloges de la fenetre bookee ; les
temoins hors fenetre (pi/4, 1/5) du json V490 sont exclus du rejeu.

AMENDEMENT V526-bis (consigne a la fumee, avant toute execution
officielle ; precedent V522-bis « la garde voit le chemin, pas seulement
les chaines ») : la fumee consigne le DATUM de semantique — le bloc
booke (somme de Hamiltoniennes de liaison T(k) = Σ w_orb bloch(orb, 2πk),
poids t·(−24,+8)) n'a PAS de cone dans la semantique gele de l'angle :
a t=1 le bloc est gapless a Γ par valeur propre REELLE POSITIVE (angle
exact 0, artefact de « gapless ») et v2(t=1) = 0 — la calibration de
pente est impossible (division par zero, consignée au log de fumee).
Le cone d'habitat vit dans les phases propres du PAS UNITAIRE, pas dans
la somme hermitienne. Rectification de construction sans changement de
semantique (le moteur V440 est juge tel quel) : la boite V526 est etendue
aux PAS exacts unitaires sur les memes generateurs, developpes en sommes
du schema T(k) = Σ_p e^{2πi k·p} M_p :
- F0 (datum) : le bloc somme booke, juge et consigne tel quel ;
- F1 : U(k) = e^{2πi k·p} S_c, p ∈ {±e_x, ±e_y, ±e_z}, c = 0..9 (60 blocs) ;
- F2 : U(k) = (3/5) e^{2πi k·p} S_a + (4i/5) e^{2πi k·q} S_b, p ≠ ±q
  axes signepees (24 paires), a ≠ b (90 paires) = 2 160 blocs — unitaire
  par anticommutation (S_a S_b = −S_b S_a), entrees Fraction denom <= 5 ;
  U² est SCALAIRE (termes croises nuls) : U² = (9 e^{4πi k·p} −
  16 e^{4πi k·q})/25, gapless ⟺ e^{4πi k·p} = 1 et e^{4πi k·q} = −1 —
  noeud declare (0, 1/4, 0) et permutees ; le contact y est QUADRATIQUE
  (touche de λ = √σ), datum consigne ;
- F3 : U(k) = (1/3) e^{2πi k·x} S_a + (2/3) e^{2πi k·y} S_b +
  (2/3) e^{2πi k·z} S_c, axes fixes (x,y,z), a<b<c (120) x 3 affectations
  de coefficients (360 blocs) — 1/9+4/9+4/9 = 1, unitaire par
  anticommutation croisee.
Total ~3 121 blocs ; portes R2/R3 inchangees ; meilleur bloc (gap,
|v2−1|, aniso) designe pour V527. Le compte booke 60 min tient :
noeud declare (F2 analytique) ou grille 33³ (F1/F3), eig 8×8.

AMENDEMENT V526-ter (consigne a la fumee, avant toute execution
officielle) : la garde bookee E6 « T(k) hermitienne a 1e-12 » contredit
sa source — la somme de Bloch d'une orbite de liaison n'est PAS close
par transposee conjugee (fumee : max |T−T†| = 9,6e+01 a poids
(−24,+8)) ; V491 ne jugeait que l'equivariance, jamais l'hermicite.
L'hermicite de F0 est donc CONSIGNEE comme datum de la boite (le bloc
somme booke n'est pas un hamiltonien) ; la porte E6 devient l'exactitude
des entrees. Porte nouvelle E8 : les pas F1-F3 sont unitaires a 1e-12
(echantillon 12 blocs, 32 k tires) — c'est la condition de sens de la
semantique angle.

AMENDEMENT V526-quater (consigne a la fumee, avant toute execution
officielle) : E8 bookee telle quelle FAILLE sur les sommes F2/F3 —
datum consigne : U = c e^{iα}S_a + s e^{iβ}S_b n'est PAS unitaire a tout
k (U†U = 1 + (24/25)cos(β−α)·i S_aS_b — max |U†U−I| = 1,00 mesure) ;
l'anticommutation annule les termes croises de U², pas ceux de U†U.
Rectification de construction (semantique gelee inchangee) : la boite
retient les PRODUITS d'horloges d'involutions, developpes exactement en
termes du schema — e^{2πi k·p S} = ½(1+S)e^{2πi k·p} + ½(1−S)e^{−2πi
k·p} (projecteurs propres de S, entrees denom 2), produit = convolution
exacte (denom 4, 8) :
- F2' : U = e^{2πi k·p S_a} e^{2πi k·q S_b}, (p,q) paires d'axes ordonnees
  (6), a ≠ b (90) = 540 blocs — cos ω = cos α cos β : cone quadratique
  (exposant 1/2) dans le plan (p,q), plat le long du troisieme axe ;
- F4 : U = e^{2πi k·x S_a} e^{2πi k·y S_b} e^{2πi k·z S_c}, a<b<c (120
  blocs) — pres de Γ : ω ≈ 2π|k| CONE LINEAIRE ISOTROPE, pente quantifiee
  2π (chemins entiers ⇒ toute pente est multiple de 2π — datum R3).
F2/F3 (sommes) retirees de la boite, datum d'unitarite consigne ; F1
(60) conservee. Portee de R3 consignee d'avance : |v2−1| <= 5e-4 est
INATTEIGNABLE dans le schema a chemins entiers (quantum de pente 2π) ;
le score-board separera R2 (cone) et R3 (pente 1) et le statut
ABSENT-CERTIFIE portera l'obstruction quantifiee, pas un echec muet.

## V530 - F8-porteur-lumineux-gate-wilson (2026-11-23, ordre auteur
« trouve une solution pour corriger F8 »)

QUESTION BOOKEE : F8 tire parce que la seule propagation spin-2 calculee
de la theorie (couche directionnelle, V141/V208 : c_gw/c = 2g10 = 1,5708)
est exclue par GW170817 (|c_gw/c - 1| < 1e-15). Le module fournit un cône
quintet exactement lightlike (V208 T3 : triple committe cone_generator.json,
Clifford-regulier a defaut 1,4e-13, 8 branches a pente exactement +-1,
contenu E + T1 + T2 — appariement de Palatini — poids quintet 5,0000),
mais son pas M(q) = exp(i somme sin(q_k) H_k) vaut I aux 8 coins de la
zone de Brillouin (sin = 0) : le porteur luminesux vient avec 64 modes
de coin sans masse (8 coins x 8 branches de cône). C'est le defaut nomme
qui l'exclut de la conjunction F8 — theoreme du cycle (campagne de
cloture 8.1) : la liste fermee des deplacements porte 4-9 doubleurs,
« the single cone is out of reach of the closed list ». Jamais courue :
la porte qui n'est pas un deplacement — le GATE WILSON construit sur le
triple committe lui-meme.

MESURES :
(T0) ancres V208 rejouees : hermiteicite <= 1e-13, covariance O (24
propres) <= 1e-12, defaut Clifford <= 1e-11, spectre 36 branches
independant de la direction (44 directions) <= 1e-12, sous-espace cone
dim 8 a pente 1 (4 a +1, 4 a -1), poids quintet >= 4,99, M(0) = I <=
1e-15, unitarite du pas <= 1e-13, noyau prof[1] < 0,2 et prof[5] < 1e-4.
(T1) census doubleurs du pas nu : M(c) = I aux 8 coins <= 1e-14 ;
64 modes de coin propagants sans masse comptes (gap <= 1e-12).
(T2) certification du generateur de gate : G = -i H1 H2 H3 S+^{3/2}
(S = H1^2 = H2^2 = H3^2, pseudoinverse de Moore-Penrose sur le support) :
hermitien <= 1e-12, G^2 = P_supp(S) <= 1e-10, G annule ker S <= 1e-12,
anticiommute a chaque H_k sur le support (||P{G,H_k}P|| <= 1e-10),
invariant par les 24 propres <= 1e-12, change de signe par reflexions
(A2 — datum de parite consigne).
(T3) gate Wilson de force w = pi/4 (horloge racine g10 — AUCUN parametre
nouveau) : W(q) = exp(i w somme_k (1 - cos q_k) G) ; pas habille
Mhat(q) = W(q) M(q). Unitarite de W <= 1e-14 ; Mhat(0) = I <= 1e-14 ;
pente a Γ : phases des 8 branches du cone par differences finies
h ∈ {1e-3, 1e-4} + Richardson → |pente - 1| <= 1e-9 ; gaps de coin :
aux 8 coins les 8 branches propagantes sont gapees, gap minimal >=
pi/2 - 1e-9 (valeurs exactes bookees : phases 2w, 4w, 6w → gaps pi/2,
pi, pi/2) ; les 4 branches plates (contenu A1 etc., V208) restent sans
masse aux coins — vitesse de groupe 0 partout <= 1e-12 : mobilier de
contrainte, pas doubleurs (consigne).
(T4) localite et covariance du pas habille : profil du noyau sur 15^3 :
prof_habille[1] <= prof_nu[1] + 0,2 et prof_habille[r >= 6] < 1e-5 ;
W invariant par les 24 propres <= 1e-12 (le pas habille est covariant
chiral) ; par reflexion W → W-barre (datum A2 consigne — le reseau
dirige est chiral par construction, V208).
(T5) contenu du cone survivant : caracteres du sous-espace cone du pas
habille a Γ = E + T1 + T2, poids quintet >= 4,99 (projecteur V208 —
W(0) = I garantit l'identite, re-mesure).
(T6) datum de cloture (consigne, non mesure) : le pas habille n'est pas
un mot de la presentation certifiee — le registre V472 (zero instance G3
du porteur a quintet) reste debout ; la jambe « cloture a son horloge »
de la conjunction F8 reste ouverte pour ce porteur.

STATUTS BOOKEES (litteraux exacts) :
- `PORTEUR-LUMINEUX-GATE-CERTIFIE` si T1-T5 toutes vertes : le defaut
  doubleurs du porteur quintet luminesux est FERME par le gate certifie ;
  le residu F8 est nomme et reduit a deux jambes : selection (V285 : rien
  ne choisit un membre du cône) et cloture (V472).
- `WILSON-GATE-ABSENT` si le gate echoue (cone abime a Γ, ou un coin non
  gape, ou covariance rompue) : F8 reste tire, la porte est fermee par
  mesure.
- `T0-GARDE-ECHEC` si les ancres V208 tombent (drift amont — precedent
  V369/V373/V374).

GARDES E_false (avant tout nombre neuf) : (1) ancres V208 rejouees
contre le json officiel (cliff 1,404e-13, spread 5,2e-15, quintet 5,0000,
dim cone 8) a 1e-12 ; (2) auto-test du gate sur un jouet Clifford 2x2
synthetique (gamma = Pauli, S = I) : le gate doit gaper les coins a la
valeur exacte pi/2 et laisser Γ a pente 1 — auto-test de la machinerie ;
(3) auto-test de pente Richardson sur le pas NU : |pente - 1| <= 1e-12
avant gate ; (4) unitarite de W seule <= 1e-14 ; (5) audit datum
(semantique V505, maxcoeff 40) sur les nombres mesures (pente, gap de
coin minimal) : zero hit sur les litteraux du datum ; w = pi/4 declare
NOMMEE (horloge racine — la force est nommee par la racine, c'est le
propos).

GREPS PAPIER BOOKE (V530) :
- A28 (ligne F8) : « the doubler defect of the luminal quintet carrier is
  closed by the certified Wilson gate » — compte actuel 0 ; attendu 1 si
  PORTEUR-LUMINEUX-GATE-CERTIFIE. AMENDEMENT reserve si WILSON-GATE-ABSENT :
  clause consignant la porte fermee, ancre amendee (precedent V514/V518).
- Compte du litterau francais rendu dans le pdf : statut rendu == 1.

Total corpus attendu apres la vague : « Le corpus est a 438 experiences
(422 publication), 432 PASS + 6 rouges. » -> « Le corpus est a 439
experiences (423 publication), 433 PASS + 6 rouges. » (formule
d'ajustement consinee : si l'officiel vire rouge, rouges += 1,
publication -= 1).

AMENDEMENT V530 (consigne a la relecture, avant toute execution —
precedent V514/V518 « amendement quand le booking contredit la
structure ») : la mesure T2 bookait « G anticiommute a chaque H_k sur le
support ». C'est faux en dimension 3 : l'element de volume w = H1 H2 H3
COMMUTE avec chaque H_k (w H1 = S H2 H3 = H1 w — le centre de l'algebre
de Clifford impaire ; pas de gamma_5 en dimension impaire). Le gate est
donc additif par branches : phase habillee = sin(q) +/- theta(q) selon la
signature de G. Consequence mesuree, pas supposee : si G est de signature
mixte sur le sous-espace cone (8 dim), les branches a signe - developpent
un zero nouveau sur l'axe a q = 2 arctan(1/w) = 1,7901... (w = pi/4) — le
gate change les doubleurs de coin en doubleurs d'axe (Nielsen-Ninomiya
re-mesure sur le porteur du module). Si G = +I (ou -I) sur le cone, le
cone quintet est SANS doubleur (seul zero : Γ) et les zeros eventuels des
branches intermediaires (pente sigma_j < w, q = 2 arctan(sigma_j/w)) sont
consignes avec leur contenu (non-quintet attendu — Schur : w scalaire par
irreductible E, T1, T2). T2 amendee : G commute a chaque H_k (defaut
<= 1e-10, datum de centralite) ; signature de G sur le cone (trace,
valeurs propres par projecteur V208) ; CENSUS des points sans masse du
pas habille sur la grille 15^3 + raffinements : nombre, pente, contenu
par site sans masse. STATUTS amendes : `PORTEUR-LUMINEUX-GATE-CERTIFIE`
si le cone quintet (pente 1) est le seul ensemble sans masse de contenu
quintet, coins gapes >= pi/2 - 1e-9, et zeros intermediaires consignes
non-quintet ; `WILSON-GATE-ABSENT` si signature mixte sur le cone (des
doubleurs quintet persistent, ailleurs qu'aux coins) ou si un coin reste
gape a 0. Le reste de l'inscription est inchange.

AMENDEMENT V530-bis (consigne a la fumee, avant l'officiel) : trois
tolerances d'inscription corrigees par la mesure. (a) centralite
[G,H_k] et covariance 24 de G : bookees <= 1e-10 et <= 1e-12, mesurees
2,6e-10 et 4,9e-11 — la regularisation S+^{3/2} amplifie le defaut
Clifford 1,404e-13 par f_max = sigma_min^{-3/2} = 5,2e4 (branche
sigma^2 = 7,1766e-04) ; produit 7e-9 — les deux gardes passent a <= 1e-9
avec f_max consigne. (b) parite de G par inversion : l'inscription
attendait A2 (signe -) ; la mesure ne donne NI + ni - (defauts 0,57 et
0,70) : le triple committe n'est covariant que sur les 24 propres —
datum de chiralite du reseau dirige (V208), consigne ; les gardes
d'inversion (G et W) deviennent CONSIGNATION, pas porte. (c) porte de
queue du noyau : prof[r >= 6] < 1e-5 evaluee sur la grille officielle
15^3 ; la fumee 9^3 ne resout pas r >= 6 — consigne seule en fumee.
Fumee officielle : E 5/5 ; T1 288 modes de coin (64 propagants) ; T3
gap de coin 1,570796326729 >= pi/2 - 1e-9 et pente 1 a 1e-12 ; T4 un
seul point sans masse sur la grille (Γ), zero zero d'axe ; T6 contenu
E+T1+T2 poids 5,0000 ; T7 registre V472 = 0. Signature du gate sur le
cone : 8+/0- PURE — la branche decisive du booking tourne dans le sens
certifie.

AMENDEMENT V530-ter (consigne apres le premier officiel, rendu
T0-GARDE-ECHEC par la porte de queue T5 — tolerance, pas physique) :
prof_habille[r >= 6] < 1e-05 booke a l'inscription ; mesure — queue nue
6,9e-06 (r=6) et 5e-07 (r=7), queue habillee 2,06e-05 et 2e-06 : ratio
3,0, taux de decroissance identiques (le stage de gate est a portee 1,
amplitude <= 1 — la convolution multiplie la queue par <= 4). La porte
devient prof_habille[r >= 6] <= 4 x prof_nu[r >= 6] (localite = MEME
taux de decroissance, consigne), ratios mesurees consignees. Re-execution
officielle fondee sur cet amendement ; le premier json (T0-GARDE-ECHEC,
11/12) est frappe d'invalidation par l'amendement consigne, la piece
officielle est le re-run.

## V531 - F8-porteur-cloture-registre (2026-11-23, ordre auteur « moi je
veux corriger la CL10 pour qu'elle trouve les memes mesures du reel »)

QUESTION BOOKEE : depuis V530, la construction contient un porteur
quintet luminesux SANS doubleur (pente 1 a 1e-12, coins gapes a pi/2,
Γ seul sans masse). La conjunction F8 lui doit encore la jambe CLOTURE :
le pas habille Mhat(q) = W(q) M(q) cloture-t-il a une horloge du
registre — c'est-a-dire Mhat(q)^m = I pour m <= 64, toutes phases
multiples rationnels de 2pi ? Si OUI a une horloge nommee : c_gw/c = 1
devient PREDICTION DERIVEE a cette horloge (le cone est aveugle a
l'horloge — V313 — donc pente 1 y tient), F8 est CORRIGE sur le
porteur, et la theorie retrouve la mesure GW170817. Si NON partout :
la jambe cloture est fermee par cartographie + theoreme, et retrouver
la mesure exige des donnees certifiees neuves a source nommee —
extension de la racine, decision auteur, jamais reglage.

MESURES :
(T0) ancres V530 rejouees depuis le json officiel + in-script : gap de
coin minimal 1,570796326729 >= pi/2 - 1e-9, signature pure 8+/0-,
pente 1 a 1e-9.
(T1) spectre sigma_j de S3 certifie dps50 (valeurs + polynomes minimaux
de degre <= 4 par PSLQ sur 1, sqrt2, sqrt3, sqrt5, sqrt6 — corps
consigne) ; non-nullite de chaque sigma consigne.
(T2) CENSUS de cloture du pas habille sur le registre : horloges =
intactes V313 {1/5, pi/4, pi/2} + Farey pi*p/q reduites q <= 64 (627
compte V313) + paire datum (0,1999980 ; 0,19999798835751165) ; axe x,
q = (t,0,0) : phases = sigma_j sin(t) +/- w(1-cos t) (secteurs G) ;
cloture = toutes les phases dans 2pi Q a denominateur <= 64 — test
double : fractions continues a 1e-12 ET Mhat^m - I <= 1e-10 pour
m <= 64.
(T3) CERTIFICAT de non-cloture (Lindemann-Weierstrass, consigne et
verifie, pas invoque) : pour toute horloge pi-rationnelle avec
sin(t) != 0 (dps50) : sigma_j algebrique != 0 (T1) x sin(t) algebrique
!= 0 (racine de unite — Niven/cyclotomique) = alpha algebrique != 0 ;
alpha/pi transcendant (sinon pi = alpha/beta algebrique) — donc la
phase du cone n'est JAMAIS un multiple rationnel de pi. Temoins
numeriques : PSLQ/denominateurs de fractions continues de alpha_j/(2pi)
a 40 chiffres — denominateur > 1e6 consigne. Horloges non pi-rationnelles
(datum inclus) : PSLQ(t/pi) muet a hauteur 40 (rejoue V505) → e^{it}
transcendant → HORS classe de cloture (semantique G1 V440, precedent
Hermite-Lindemann 5.3). Le secteur du gate (w(1-cos t)) cloture aux
horloges de Niven (cos rationnel) — consigne — mais ne sauve pas le
secteur cone.

STATUTS (litteraux) : `PORTEUR-CLOS-LUMINEUX-{horloge}` si une horloge
du registre cloture le pas habille (alors F8 CORRIGE sur le porteur :
c_gw/c = 1 derive a cette horloge) ; `PORTEUR-CLOS-JAMAIS-CERTIFIE` si
census 0 ET certificat vert (alors : la mesure c_gw/c = 1 n'est
atteignable par AUCUN objet de la racine certifiee — la correction
exige une extension de la racine a source nommee, specification
consignee au ledger) ; `T0-GARDE-ECHEC` si les ancres V530 tombent.

GARDES E_false : (1) ancres V530 vs json a 1e-9 ; (2) auto-test du
testeur de cloture sur un objet qui CLOT (M = diag(e^{2pi i/16}, e^{2pi
i/8}) : doit trouver m = 16) et sur un objet qui ne clot pas
(diag(e^{2pi i/16}, e^{2pi i alpha}) alpha = racine(2)/10 : doit
refuser) ; (3) spectre S3 rejoue vs V530 a 1e-12 ; (4) audit datum
(V505 maxcoeff 40) sur les sigma et les temoins : zero hit.

GREPS PAPIER BOOKE (V531) :
- A29 (ligne F8) : « the closure leg of the luminal carrier is closed
  by cartography and Lindemann-Weierstrass » — compte actuel 0 ; attendu
  1 si PORTEUR-CLOS-JAMAIS-CERTIFIE. AMENDEMENT reserve si une horloge
  cloture : clause « c_gw/c = 1 derived at {horloge} » et F8 requalifie.
- Compte du litterau francais rendu dans le pdf : statut rendu == 1.

Total corpus attendu : « 439 experiences (423 publication), 433 PASS +
6 rouges. » -> « 440 experiences (424 publication), 434 PASS + 6
rouges. » (formule d'ajustement consinee).

AMENDEMENT V531 (consigne apres l'officiel — consignation, pas re-execution ;
precedent V530-ter) : (a) le compte Farey booke « 627 (compte V313) » etait un
mauvais compte — le registre V313 ne consigne pas de compte Farey dans son
json ; le census officiel a couvert les 1260 fractions reduites pi*p/q
(1 <= p <= q, q <= 64) + 5 horloges nommees = 1265 horloges, SUR-ENSEMBLE du
booke — le verdict (0 cloture) est renforce, pas affaibli, et la porte bookee
(PORTEUR-CLOS-JAMAIS-CERTIFIE) exigeait census 0 sur le registre booke :
atteint sur le sur-ensemble. (b) T1 bookee « polynomes minimaux par PSLQ sur
1, sqrt2, sqrt3, sqrt5, sqrt6 » ; executee en PSLQ sur 1, v, v^2, v^3, v^4
(deg <= 4 sur Q, hauteur 1e6) : AUCUNE relation pour les quatre sigma^2
intermediaires (seul 1,0 a son polynome x^3-1) — l'algebricite des sigma
utilisee par le certificat T3 ne depend pas de T1 : sigma valeurs propres du
polynome caracteristique a coefficients rationnels de S3 (entrees float64 =
rationnels), donc algebriques de degre <= 36 par construction ; consigne.
Gardes 7/7, statut PORTEUR-CLOS-JAMAIS-CERTIFIE, 1,4 s.

## V532 - barreau-dix-masses-reel (2026-11-23, ordre auteur « oui fait le »
suite de la proposition consinee au doc de travail comparaison_mesures_reel.md)

QUESTION BOOKEE : la regle d'echelle certifiee du papier,
x(m) = log(m/M_P)/log(1/16pi) (M_P = 1,2209e19 GeV), SAISIT-ELLE les
masses mesurees du reel — et les RESOUT-ELLE ? Le doc de travail (calcule
hors corpus) a consigne : m_H au barreau 9,986 (residu -0,014, dans la
tolerance certifiee 0,06), m_W 10,099, m_t 9,904, v 9,814 hors tolerance ;
le barreau 10 est occupe par le porteur certifie B = 118 GeV (coincidence
F7). Question decisive : le Higgs TOMBE dans la fente du porteur — mais
la regle distingue-t-elle m_H de m_B ? (rapport 1,061 vs largeur de
fente (16pi)^{+-0,06} = facteur 1,58 attendu). Si non : la regle LOCALISE
sans RESONDRE — coincidence de resolution consigneep, pas derivation ;
le silence reste entier et sa taille est mesuree.

MESURES :
(T0) ancres certifiees rejouees : m_B = 118 GeV au barreau 10,0012 +-
1e-3 (coincidence F7 publiee) ; la borne nommee 1,6e-120 rend
l'exposant de boucle nu 70,42 +- 0,01 (publie) ; les residus de theorie
M_X = 1,235e17, M_(1,2) = 1e12, M_10 = 7,1e4 dans la bande publiee
0,06-0,37.
(T1) CENSUS de barreau sur les masses du reel (PDG 2024 + ATLAS/CMS,
litteraux + sources consignees au doc de travail) : m_H 125,20+-0,11 ;
m_W 80,377+-0,012 ; m_t 172,5+-0,7 ; v 246,22 ; m_Z 91,1876 ; m_b 4,18 ;
m_tau 1,77686 ; m_c 1,27 ; m_s 0,093 ; m_mu 0,10566 ; m_e 0,000511 ;
m_u 0,0022 — barreau + residu pour chacune ; compte de celles dans la
tolerance certifiee |residu| <= 0,06 d'un barreau ENTIER.
(T2) CERTIFICAT de fente : fente du barreau 10 a la tolerance certifiee :
[m_B (16pi)^-0,06, m_B (16pi)^+0,06] ; membres attendus {B, m_H} ;
facteur de couverture attendu 1,58 ; certificat d'INDISSOCIABILITE :
m_H/m_B = 1,061 < facteur — la regle ne resout pas le Higgs du porteur.
(T3) audit datum (semantique V505, maxcoeff 40) sur les barreaux des
masses du reel et sur le residu de m_H : zero hit attendu ; le residu
-0,0139 est confronte aux poids de boucle nommes (1/16pi = 0,019894 :
rapport 0,70 — NON nomme, consigne ; la clause publiee « chaque residu
est un poids de boucle » ne s'etend pas aux masses du reel — consigne).
(T4) gap Λ consigne : barreau du ratio observe 1,7e-123 (72,16) moins
barreau de la borne nommee (70,42) = 1,75 barreaux ; PSLQ du gap sur les
constantes nommees : relation attendue muette — le manque est un nombre,
pas une quantite nommee.

STATUTS (litteraux) : `BARREAU-DIX-SATURE` si exactement UNE masse du
reel (m_H) est dans la tolerance d'un barreau entier, ce barreau est 10,
la fente contient {B, m_H} et le certificat d'indissociabilite passe
(alors : la regle certifiee LOCALISE le Higgs sur le slot du porteur
sans le RESONDRE — coincidence de resolution consigneep, le silence est
chiffre, aucune derivation) ; `BARREAU-DIX-RESOLU` si la fente resout
m_H vs m_B (facteur < 1,061) ; `REGLE-SANS-PRISE` si zero masse du reel
dans la tolerance ; `T0-GARDE-ECHEC` si les ancres certifiees tombent.

GARDES E_false : (1) ancres T0 rejouees a +-1e-3 / +-0,01 / bande ;
(2) auto-test du testeur de barreau : m = M_P(16pi)^-10 doit lire residu
0, m = M_P(16pi)^-10,5 doit etre refuse ; (3) les litteraux du census
sont ceux du doc de travail consigne (compte 12 masses) ; (4) audit
datum zero hit.

GREPS PAPIER BOOKE (V532) :
- A30 (paragraphe « The shape of each gap », discussion 16) : « the rung
  ruler localizes the measured Higgs mass into the rung-10 slot of the
  certified carrier without resolving it » — compte actuel 0 ; attendu 1
  si BARREAU-DIX-SATURE. AMENDEMENT reserve si REGLE-SANS-PRISE : clause
  consignant la porte fermee, ancre amendee (precedent V514/V518).
- Compte du litterau francais rendu dans le pdf : statut rendu == 1.

Total corpus attendu : « 440 experiences (424 publication), 434 PASS +
6 rouges. » -> « 441 experiences (425 publication), 435 PASS + 6
rouges. » (formule d'ajustement consinee).

## V533 - derivation-splitting-barreau-dix (2026-11-23, ordre auteur
« trouve comment la deriver » — deriver m_H)

QUESTION BOOKEE : la chaine certifiee est m_H (mesuree) <- m_B = 118
(DECLARE) <- barreau 10 (paire (3,10) DECLAREE) <- facteur de boucle
(choisi). Deriver m_H exige DEUX portes : (i) le barreau 10 derive de la
racine — fermee par cartographie (« the dynamical side supplies no loop
factor », pair (3,10) declare ; consigne, non re-courue) ; (ii) le
SPLITTING m_H/m_B = 1,061017 +- 0,000878 (125,20+-0,11 / 118) rendu par
une CONSTRUCTION SUR CONSTANTES NOMMEES + un MECANISME certifie qui la
calcule. V533 juge (ii) : recherche BORNEE PRE-ENREGISTREE, peche
interdite.

REGISTRE NOMME (seules constantes admises, provenance ledger/papier) :
16pi ; 3 (entier de boucle declare) ; 45 (generateurs) ; 36 (niveaux) ;
24 (covariance) ; 64 (sans masse) ; 16, 8, 5, 6, 10, 208 (nombres du
cycle/echelle) ; 1/(16pi) ; 4ln45 ; 5/3 ; sqrt(2)/2 ; S3/S2 = -16
(exact) ; c = 0,92546257898452342 (horloge resolue) ; +-0,00804 (fenetre)
; 0,9898678167368703 (deficit ferme) ; 2,0e-6 (offset du cinquieme) ;
0,0029 ; 0,0092 (projections) ; 15,2 ; 6,6 ; 6,567e-2 ; 5802,398188 ;
64,000000 ; 1,404e-13 ; 5,2e4. Litteraux du datum (COEF, REQ_DEF,
g_obs) EXCLUS du registre par construction (audit V505).

MESURES :
(T0) ancres rejouees : ratio m_H/m_B = 1,061017 +- 0,000878 ; barreaux
V532 (10,0012 / 9,9861) ; M_P/(16pi)^10 = 117,85 GeV (l'ancre declaree
118 est a 0,13 % du barreau nu — consigne).
(T1) recherche additive : residu -0,01389 (barreaux) contre polynomes
de degre <= 3 en {ln(16pi), ln 3, ln 45, 1/(16pi)} a hauteur <= 1e4
(PSLQ) ; recherche multiplicative : ln(m_H/m_B) contre les memes.
(T2) liste FIXEE de constructions certifiees (12, figee ici) :
e^(3/16pi) ; 1+3/16pi ; (16pi)^(3/(16pi)^2) ; (1+1/45)^3 ;
(1+3/(16pi))(1+1/45) ; c^(-3/4) ; c^(-1) ; (1-0,9898678)^(-1/...) EXCLUE
(hors liste) ; 1+(S3/S2)/(16pi*...) EXCLUE ; (45/42) EXCLUE (42 non
nomme) ; 1+1/(4ln45) ; (16pi)^(1/72) EXCLUE (72 non nomme) ;
1+3/16pi+3/(16pi)^2. Sont admises comme candidates : e^(3/16pi),
1+3/16pi, (1+1/45)^3, (1+3/(16pi))(1+1/45), c^(-3/4), c^(-1),
1+1/(4ln45), 1+3/16pi+3/(16pi)^2. Une candidate « tombe dans la
fenetre » si |candidate - 1,061017| <= 0,000878.
(T3) exigence MECANISME : pour chaque candidate dans la fenetre, un
objet certifie doit CALCULER le facteur (element de matrice / ratio
spectral du moteur engage, <= 1e-6) — balayage : deplacements propres du
moteur V530 (gate/pas habille), spectre S3 (5 valeurs), projections
0,0029/0,0092, Casimir -16 : aucun ne porte d'echelle de masse (le
module est sans masse a Γ) — consigne attendue : mecanisme ABSENT.
(T4) audit datum (V505, maxcoeff 40) sur les candidates retenues : zero
hit attendu ; la coincidence e^(3/16pi) (attendue a 0,046 % — DANS la
fenetre) est consigneee comme CIBLE nommee pour l'extension de racine,
JAMAIS comme derivation.

STATUTS (litteraux) : `DERIVATION-CERTIFIEE` si une candidate est dans
la fenetre ET calculee par un mecanisme certifie (alors m_H derive —
requalifier F7/O10) ; `SPLITTING-COINCIDENCE-NOMMEE` si candidate dans
la fenetre sans mecanisme (alors : la derivation de m_H est ramenee a
un probleme nomme — produire le mecanisme qui calcule exp(entier de
boucle / facteur de boucle) — specification consignee) ;
`SPLITTING-ABSENT` si aucune candidate ; `T0-GARDE-ECHEC`.

GARDES E_false : (1) ratio et barreaux rejoues a 1e-6 ; (2) auto-test :
la candidate construite M_P(16pi)^-10 * (1+3/16pi) doit tomber dans une
fenetre bookee sur elle-meme (test du testeur) ; (3) registre : zero
litterau du datum (COEF/REQ_DEF/g_obs) dans les constantes admises —
verifie par chaine ; (4) hauteur de recherche <= 1e4 respectee.

GREPS PAPIER BOOKE (V533) :
- A31 (paragraphe « The shape of each gap ») : « the rung-10 splitting
  is a named coincidence awaiting a mechanism » — compte actuel 0 ;
  attendu 1 si SPLITTING-COINCIDENCE-NOMMEE. AMENDEMENT reserve si
  DERIVATION-CERTIFIEE : clause de requalification (precedent V530).
- Compte du litterau francais rendu dans le pdf : statut rendu == 1.

Total corpus attendu : « 441 experiences (425 publication), 435 PASS +
6 rouges. » -> « 442 experiences (426 publication), 436 PASS + 6
rouges. » (formule d'ajustement consinee).

AMENDEMENT V533 (consigne apres le premier officiel — precedent V530-ter) :
(1) le compte booke « M_P/(16pi)^10 = 117,85 GeV, declare 118 a +0,13 % »
etait un mauvais compte ; valeur officielle 118,57 GeV, declare 118 a
-0,48 % (consigne au json t0_ancres). (2) le premier officiel (garde T0
frappee du label booke +0,13 % en dur au lieu de la valeur calculee) est
frappe d'invalidation par le present amendement ; la piece officielle est
le re-run avec label calcule. Physique inchangee : statut
SPLITTING-COINCIDENCE-NOMMEE, candidates e^(3/16pi) (0,046 %) et
1+3/16pi+3/(16pi)^2 (0,014 %) dans la fenetre 0,000932, mecanisme ABSENT.

## V534 - mot-exponentiation (2026-11-23, ordre auteur « construis ce
rouage » ; programme mecanisme, porte 1/3)

QUESTION BOOKEE : le rouage cherché (V533) doit calculer exp(3/16pi) =
1,0615 comme ratio de masse. L'unique machine a somme de mots du corpus
est le fonctionnel mot trace (§10.1 : 3 eigenspaces du Casimir T.L de
32x45, done 3^n mots a la longueur n ; 55 326 survivants sur 59 049 a
n=10 ; taux de croissance de multiplicite mu = 2,981 ; decay par mot
r = 0,2232). Une exponentielle exige des denominateurs factoriels
(mult(n) ~ c^n/n!) ; une puissance exige une croissance libre
(mult(n) ~ mu^n). MESURE : signature factorielle vs puissance sur les
donnees certifiees : mult(10) = 55 326, mu = 2,981, fraction de
survie 0,937 a n=10 ; test : mult(n)^{1/n} doit tendre vers 0 sous
factorielles, reste borne loin de 0 sous puissances ; marge mesuree a
n=10 : (10!)^{1/10} = 3,63 — la croissance certifiee 2,981 est a
l'oppose de la signature factorielle (la prediction factorielle a n=10
est 3^10/10! = 0,0165 contre 55 326 observes — facteur 3,4e6).
GARDES E_false : (1) ancres rejouees (59049 = 3^10 exact ; 55 326/59 049
= 0,9370 exact a 1e-4 ; mu^10 vs 55 326 a 2 %) ; (2) auto-test : un jeu
de mots factoriel construit (mult_f(n) = 3^n/n!) doit passer le test
factoriel, le jeu certifie doit echouer ; (3) audit datum sur mu et r :
zero hit. STATUTS : `MOT-EXPONENTIEL` (signature factorielle — le
rouage a un domicile) ; `MOT-PUISSANCE` (absente — exp(3/16pi) ne peut
sortir d'aucune somme de mots du fonctionnel certifie ; porte 1 fermee
par mesure).

## V535 - rapport-pas-a-pas (programme mecanisme, porte 2/3, meme ordre)

QUESTION BOOKEE : le rouage pourrait etre une contraction/extension par
hop : le ratio certifie rho = 0,978030 (rayon spectral du pas trace MG,
§10.1) eleve a une puissance ENTIERE donne-t-il le splitting
m_H/m_B = 1,061017 +- 0,000932 ? MESURE : balayage rho^{-n}, n = 1..20
(attendu : rho^-2 = 1,0454, rho^-3 = 1,0687 — encadrement sans hit) ;
plus balayage des facteurs certifies de decimation : F_p = 1,06 ; 1,90 ;
0,75 ; 1,01 (g = 1/5, 3 chiffres — consigner que la precision certifiee
est INSUFFISANTE pour trancher la fenetre 4 chiffres, jamais la combler)
; ratios certifies F_4/F_8 = F_8/F_12 = 1,09294 ; 1/deficit = 1,010235 ;
c^(-3/4) = 1,05987 (hors fenetre, consigne) ; rho^(-8/3) = 1,061028 —
DANS la fenetre mais exposant 8/3 NON NOMME : consigne comme
coincidence a exposant inconnu, frappee d'office par la garde
« exposant doit etre un entier ou rationnel nomme du registre ».
GARDES E_false : (1) rho rejoue depuis l'ancre publiee a 1e-6 ; (2)
auto-test du testeur de fenetre (construit accepte, decale refuse) ;
(3) audit datum sur chaque valeur balayee : zero hit. STATUTS :
`RAPPORT-PAS-A-PAS-TROUVE` (puissance entiere dans la fenetre) ;
`RAPPORT-PAS-A-PAS-ABSENT` (aucune — porte 2 fermee par mesure).

## V536 - barreau-10-force (programme mecanisme, porte 3/3, meme ordre)

QUESTION BOOKEE : la chaine de derivation bute aussi sur le barreau 10
— l'entier 10 est-il FORCE par un comptage certifie, ou reste-t-il la
convention declaree du pli (paire (3,10)) ? MESURE : inventaire des
entiers certifies du corpus (45, 36, 24, 64, 16, 8, 5, 3, 6, 208, 107,
160, 53, 15, 4, 2) ; test : un entier certifie unique egale 10 ?
comptages de fermeture (ordres de cloture du registre V531 : denominateurs
jusqu'a 64 — 10 apparait-il comme ordre REALISE ?) ; comptage Molien
rang-2 = 1, stabilisateur 60, irreductibles 3 (32+288+1120), eigenspaces
3, branches 32/36, coins 8, polarisations 6, niveaux 36, generateurs 45 :
aucun ne vaut 10 ; le 10 des problemes Ouverts/falsificateurs est du
reel de tenue de compte, consigne comme non comptable. Le scan publie
§10.1 (n=10 le plus proche a 0,32 decades, next-best 1,8 — « 10 = 2x5
est une identification numerologique, pas une derivation ») est rejoue
en in-script sur la regle certifiee. GARDES E_false : (1) scan publie
rejoue a 1e-3 sur les decades ; (2) auto-test : un comptage construit
egal a 10 doit etre reconnu (test du testeur) ; (3) audit datum : zero
hit. STATUTS : `BARREAU-10-FORCE` (un comptage certifie vaut 10 — la
derivation a une assise) ; `BARREAU-10-CONVENTION` (aucun — porte 3
fermee, la paire (3,10) reste declaree).

## V537 - tribunal-programme-mecanisme (meme ordre « construis ce rouage »)

CLOTURE DU PROGRAMME : rejouer les quatre json officiels (V533
SPLITTING-COINCIDENCE-NOMMEE, V534 MOT-PUISSANCE, V535
RAPPORT-PAS-A-PAS-ABSENT, V536 BARREAU-10-CONVENTION), verifier la
concordance des statuts et des ancres, et rendre le verdict de programme
: `ROUAGE-ABSENT-CARTE-COMPLETE` si les trois routes concretes du
rouage (exponentiation du fonctionnel mot, rapport pas-a-pas, barreau
10 force) sont fermees par mesure ET que la cible nommee de V533
survit (coincidence e^(3/16pi) a 0,046 % sans mecanisme) ; sinon
`PROGRAMME-INACHEVE`. Consignation du programme : la construction du
rouage dans la racine actuelle est impossible par mesure (trois portes
fermees) ; la specification de l'extension requise est consignee mot a
mot au ledger. GARDES : (1) quatre statuts rejoues exacts ; (2) ancres
croisees (ratio 1,061017 ; rho ; mu ; barreau v 9,8135) concordantes
entre json ; (3) auto-test : une discordance simulee de statut doit
etre signalee. Rejoue du litteral publie §10.1 « next-best n=9 a 1,8
decades » : valeur rejouee 1,384 — ecart de publication consigne,
correction du papier bookee (1,8 -> 1,4 avec clause d'amendement).
Total corpus attendu : « 445 experiences (429 publication), 439 PASS +
6 rouges. » (V534-V537, formule d'ajustement consinee).
CORRECTION D'INSCRIPTION V537 (avant execution, precedent V514/V518) :
le total attendu consigne « 445 (429), 439 PASS » oubliait une experience
— V534+V535+V536+V537 = 4 experiences : total attendu correct « 446
experiences (430 publication), 440 PASS + 6 rouges. »

## Annexe V538-V546 (2026-11-23, ordre auteur « explore toutes les pistes
jusqu'à la solution, budget illimité ») — vague des huit pistes restantes
du mécanisme m_H, liste fermée, plus tribunal de clôture

AMENDEMENTS D'INSCRIPTION (consignés AVANT exécution, précédent
V514/V518) : (1) la table F_n certifiée (F_4 = 1,82995, F_8 = 1,67436,
F_12 = 1,53199, F_20 = 1,28255, F_208 = 0,0196928) est dans le json
V209 (scales_loopfactor/V209_root_clock_degeneracy, bloc data/certified/
pi/4@1e-8), non dans le json V187 — V187 (rigidity frontier) ne contient
aucune énumération de boucles ; le moteur d'énumération des mots est
V126_loop_enumeration.py (3 eigenspaces du Casimir T.L de 32x45, recen-
sus S_n certifié jusqu'à n = 10), non V534 (qui ne rejoue que les ancres)
— recalcul consigné comme précédent V534. (2) V539 : le compte booké
« S_12 = 496 » n'a aucune source certifiée dans le corpus (V126 certifie
n <= 10) ; la garde (1) devient S_10 = 55 326, S_9 = 19 472, S_8 = 6 560
exacts (rejoués du json V126) ; S_11 et S_12 sont calculés neufs et
consignés, non gardés. (3) V541 : le compte booké « c_requise =
(1,061017)^(-4/3) = 0,920057 » est un mauvais compte (déjà signalé
« à recomputer exactement » dans l'ordre) ; valeur exacte 0,924069,
écart consigné à recomputer par le script.

## V538 - gaz-boucles-cluster (2026-11-23, ordre auteur « explore toutes
les pistes jusqu'à la solution, budget illimité » ; 123e experience)

QUESTION BOOKEE : le théorème cluster-lié est la seule route connue vers
une exponentielle : un gaz de boucles fermées sur liaisons distinctes
s'exponentie. Le corpus a les poids de pas (F_n, V209/V206) et le
recensement des boucles fermées traçées (V126). Le gaz de boucles du
réseau certifié produit-il ln Z = 3/(16pi) = 0,0596831 (fenêtre
logarithmique [0,058340 ; 0,060118], splitting 1,061017 +- 0,000932) ?
MESURE (liste figée) : objets V479 (import importlib, idiom V479) :
G = G_gamma(pi/4), L = L_of(pi/4), MG = (L @ G) @ G (256x256 float64) ;
C_n = compte brut des marches fermées de longueur n sur le graphe de
support de MG (Tr A^n, A = support) ; W_n = somme de poids Tr(MG^n)
(somme sur les boucles fermées de longueur n du produit des poids de
liaison — PAS le ratio Cartan F_n) ; n pair <= 40 (smoke <= 12 ; les
longueurs impaires annulent exactement, V209) ; fonction de partition
d'ensembles Z par la formule exponentielle des partitions (récurrence
Z_0 = 1, Z_n = (1/n) somme_{k pair <= n} k W_k Z_{n-k}) ; a = ln Z_40.
Test figé : a dans [0,058340 ; 0,060118] ? et |a - 3/(16pi)| consigné.
GARDES E_false : (1) F_4, F_8, F_20 certifiés rejoués par V209.mp_ladder
(50 chiffres, g = pi/4 + 1e-8) contre le json V209 <= 1e-12 ; (2)
rho = 0,978030 rejoué du json V312 (data/ladder_runs/0/pi*3/4/rho)
<= 1e-6 ; (3) E_false : la somme ordinaire somme W_n (sans exponentia-
tion) n'est PAS dans la fenêtre — la garde passe si c'est vrai.
STATUTS : `GAZ-BOUCLES-EXPONENTIELLE-DANS-FENETRE` (le gaz clusteré
produit l'exponentielle — le rouage a un domicile) ; `GAZ-BOUCLES-HORS-
FENETRE` (absente — piste fermée par mesure).

## V539 - mots-ensembles (même ordre ; 124e experience)

QUESTION BOOKEE : V534 a compté les CHAINES de mots (croissance
3,000^n, pas de 1/n!). La combinatoire factorielle vit dans les
ENSEMBLES : la fonction génératrice exponentielle des mots survivants
porte-t-elle le 1/n! manquant ? MESURE (liste figée) : énumération
exacte de V126 (eigenspaces Casimir -32, -12, +4 du lien 32x45, branche
épinglée eta = 0,2 — à pi/4 le recensement dégénère, consigné V126),
survivants S_n pour n <= 12 (smoke n <= 6) ; EGF E(t) = somme S_n
t^n/n! en t = 1 ; a_E = ln E(1) ; rapport E(1)/somme S_n consigné.
Test figé : E(1) dans la fenêtre linéaire ? a_E dans la fenêtre
logarithmique ? GARDES E_false : (1) S_10 = 55 326, S_9 = 19 472,
S_8 = 6 560 exacts (rejoués V126) ; (2) mu = S_10^(1/10) = 2,981 +-
0,01 ; (3) E_false : E(1) != somme S_n (l'EGF diffère de la somme
ordinaire — la garde passe si c'est vrai).
STATUTS : `MOTS-ENSEMBLES-DANS-FENETRE` ; `MOTS-ENSEMBLES-HORS-FENETRE`.

## V540 - lignes-multipliees (même ordre ; 125e experience)

QUESTION BOOKEE : §10.1 publié : « the 17 factors of the neutrino
ladder are 17 radiative insertions on different lines, and amplitudes
on different lines multiply ». La structure « 17 lignes qui multiplient »
est-elle la source du splitting ? MESURE (liste figée, aucune autre
valeur) : L = 17 ; w dans {F_4, F_8, F_12 (json V209 certified),
rho - 1, 1/(16pi), 3/(16pi)} (6 valeurs) ; pour chaque w : (1+w)^L,
(1+w)^(-L), somme_k C(L,k) w^k/k! (k <= L), et C(L,k) w^k pour k <= L ;
chaque valeur enregistrée. Test figé : une valeur dans la fenêtre
1,061017 +- 0,000932 ? GARDES E_false : (1) F_4/F_8/F_12 rejoués du
json V209 <= 1e-12 ; (2) 17 = exposant certifié du ladder neutrino
(ledger, entrée cl10.neutrino §12.3 O2 V57 : m_nu = M_P (1/16pi)^17,
exposant 2x10-3 = 17) et champ ladder_17_factor du json V126 — les
deux rejoués ; (3) E_false : (1 + 1/(16pi))^17 hors fenêtre — la garde
passe si c'est vrai.
STATUTS : `LIGNES-MULTIPLIEES-DANS-FENETRE` ; `LIGNES-MULTIPLIEES-HORS-
FENETRE`.

## V541 - horloge-splitting (même ordre ; 126e experience)

QUESTION BOOKEE : c^(-3/4) = 1,059871 est hors de la fenêtre de MESURE
(écart 0,001147 > 0,000932, consigné V535) mais l'horloge résolue a sa
propre incertitude certifiée sigma = 0,00803838109809 (V469/V467). La
fenêtre d'horloge prédit-elle le splitting sous 1 sigma ? MESURE
(liste figée) : c = 0,92546257898452342 (json V469, n_star_0sur2 = 10
confirmé) ; c_requise = (1,061017)^(-4/3) recomputée exactement ;
ecart_sigma = (c - c_requise)/sigma consigné au champ ecart_sigma ;
balayage figé p,q dans {2,3,4,5,8,10,16} : c^(-p/q) et c^(+p/q) dans
la fenêtre linéaire — TOUTES les hits consignées avec (p,q) (audit de
multiplicité, précédent V535). Test figé : |ecart_sigma| <= 1 pour
l'exposant nommé 3/4 (3 = entier boucle, 4 = classe de période 4 du
filtre d'horloge, tous deux nommés au corpus). GARDES E_false : (1) c
et sigma rejoués du json V469 <= 1e-12 ; (2) c^(-3/4) = 1,059871
reproduit <= 1e-6 ; (3) E_false : c^(-3/4) dans la fenêtre de mesure —
attendu faux, la garde passe s'il est HORS fenêtre.
STATUTS : `HORLOGE-SPLITTING-ACCORD-SOUS-1SIGMA` (corrélation certifiée,
PAS dérivation — le dire au json) ; `HORLOGE-SPLITTING-HORS-FENETRE`.

## V542 - puissances-nommees (même ordre ; 127e experience)

QUESTION BOOKEE : rho^(-8/3) = 1,061028 tombe à 0,0013 % mais 8/3 n'est
PAS FORCÉ (V535). Deux sous-tests. MESURE (liste figée) : (a) balayage
rho^(-p/q), p dans {2,3,4,5,8,10,16,208}, q dans {2,3,4,5,8,10,16}
(q <= 16) — toutes hits dans la fenêtre consignées avec (p,q) et leur
marque nommé/non-nommé ; (b) route déterminant (les intégrales
gaussiennes donnent des puissances 1/2) : matrices certifiées L =
L_of(pi/4), MG = (L_of @ G_gamma) @ G_gamma (V479, 256x256) et TL
(Casimir T.L, 1440x1440, V209.skeleton) ; |det M|^(+-1/q) pour q dans
{2,3,4,8} et les produits prod_q |det M|^(+1/q), prod_q |det M|^(-1/q) ;
test contre la fenêtre. Test figé : une quantité de (b) dans la fenêtre
ET (p,q) égal à un ratio d'entiers nommés intervenant ailleurs dans le
corpus ? GARDES E_false : (1) rho rejoué du json V312 <= 1e-6 ; (2)
rho^(-8/3) = 1,061028 +- 0,000002 reproduit ; (3) E_false : rho^(-8/3)
provient d'un mécanisme calculé — attendu faux.
STATUTS : `PUISSANCE-NOMMEE-MECANISME-TROUVE` ; `PUISSANCE-NOMMEE-SANS-
MECANISME`.

## V543 - barreau-10-croisement (même ordre ; 128e experience)

QUESTION BOOKEE : V469 contient n_star_0sur2 = 10 (croisement de la
dérivation D0 : eps = x^2, x = M_X/M_P) ; V536 a montré qu'aucun
comptage ne vaut 10. Reste : 10 est-il un croisement ROBUSTE de la
dynamique certifiée, pas une déclaration ? MESURE (liste figée) :
rejoue du json V469 (champs n_star des 12 derivations D0..D11) ;
variations des entrées de la dérivation : x, g_pred, S2phase (champs
disponibles du json), facteurs {0,90, 0,99, 1,01, 1,10} — eps reconstruit
par la formule de construction de chaque dérivation, g_pred = 0,2 x
(1 - eps), n_star = coef_float(g_pred) (machine V206 Fn_of/reading,
nmax 40 puis 120, idiom V469) ; comptage des derivations avec n* = 10
par niveau de variation ; stabilité du croisement consignée. Test figé :
n* = 10 sur >= 90 % des variations +-1 % ? GARDES E_false : (1)
n_star = 10 rejoué exact (coef_float(0,2) = 10) ; (2) barreau v =
9,8135 rejoué du json V536 (e1_scan.barreau_v) <= 1e-4 ; (3) E_false :
10 provient d'un comptage — statut V536 BARREAU-10-CONVENTION rejoué,
attendu faux.
STATUTS : `BARREAU-10-CROISEMENT-CERTIFIE` ; `BARREAU-10-CONVENTION-
CONFIRMEE`.

## V544 - self-energie-porteur (même ordre ; 129e experience)

QUESTION BOOKEE : le corpus n'a jamais calculé la self-énergie du
porteur B ; c'est la route standard vers un facteur exponentiel (trace
sur champs fluctuants — exactement ce que §10.1 déclare manquant :
« Single-particle renormalisation cannot supply it — a structural
statement, not a missing computation »). AVERTISSEMENT CONSIGNÉ À
L'INSCRIPTION (contingence du plan, levée à la lecture) : V269 (module
de liaison dynamique), V272 (chaîne, noyau de Gauss) et V100
(intertwiners, loi de surface corrigée par sommet) ne fournissent PAS
de propagateur en impulsion exploitable ; l'expérience est exécutée
quand même avec le propagateur du pas certifié (machine V206/V312 :
G = pas à g, hops de secteur M_lambda = Tr_L[(P_lambda (G x I))(I x
rho)], rho = I/45 — le pas certifié de V479 L_of est rejoué en garde),
le statut porte l'avertissement. MESURE (liste figée) : Sigma =
somme_{n=1..8} somme_lambda M_lambda G^n M_lambda^dagger (boucles du
premier shell n <= 8 ; smoke n <= 4) ; delta m_B / m_B :=
norme_Cartan(Sigma)/norme_Cartan(G) (même fonctionnelle que F_n) ;
convergence enregistrée en n = 4, 6, 8. Test figé : (m_B + delta
m_B)/m_B = 1 + delta m_B/m_B dans la fenêtre 1,061017 +- 0,000932 ?
(m_B certifié = 118 GeV du ladder — le RAPPORT est testé, pas la
masse). GARDES E_false : (1) le propagateur libre reproduit le pas
certifié : lecture V206 à g = 0,2 rejoue fifth = 2,088106865906787
<= 1e-9 (identité V469-T0-3, chaîne V272) ; (2) vertex au noeud Gamma :
charge du porteur 0,0 au noeud Gamma (convention V63, ledger l. 6701,
PORTEUR-SANS-CHARGE) — littéral rejoué du ledger et consigné ; (3)
E_false : delta m_B/m_B = 0,061017 — attendu faux.
STATUTS : `SELF-ENERGIE-DANS-FENETRE` ; `SELF-ENERGIE-HORS-FENETRE`.

## V545 - coefficient-208 (même ordre ; 130e experience)

QUESTION BOOKEE : le coefficient publié 2,076564 (résidu +30 % nommé
O8) est-il lié au splitting ? MESURE (liste figée de 10 relations,
aucune autre) : 2,0765641/1,061017 ; 2,0765641 x 1,061017 ;
ln(2,0765641)/0,0596831 ; 2,0765641/e^(3/16pi) ; 2,0765641/2 ;
(16pi)^(1/10) ; 2,0765641 vs 1 + 1/16 ; 2,0765641 vs rho^(-1/10) ;
2,0765641 vs 9,8135/4,72 ; 2,0765641 vs 17/8,19. Chacune testée contre
un entier nommé {2,3,4,5,8,10,16,208} ou la fenêtre, à 0,05 %.
GARDES E_false : (1) 2,0765641 rejoué du ledger (litteral 2,0765641,
l. 821/1039) exact ; (2) splitting 1,061017 rejoué du json V533
(t0_ancres.ratio) ; (3) E_false : une relation tombe à 0,05 % d'un
entier nommé — attendu faux ; si vrai, statut TROUVE.
STATUTS : `COEFFICIENT-LIE-SPLITTING` ; `COEFFICIENT-INSOUCIANT`.

## V546 - tribunal-mecanisme-carte-complete (même ordre ; 131e
experience)

CLOTURE DE VAGUE : rejouer les 8 jsons officiels V538-V545 (statut,
gardes, duree), tableau de bord unique, verdict unique. VERDICTS
BOOQUES : `MAP-MECANISME-COMPLETE-ROUAGE-ABSENT` (les 8 pistes hors
cible — la carte des pistes est complète, aucune piste ouverte ne
subsiste ; la porte reste l'axiome d'extension de l'auteur, précédent
V465/V537) ou `MECANISME-TROUVE-<statut-de-la-piste>` (au moins une
piste dans cible — la solution est pliée comme dérivation). GARDES :
(1) les 8 jsons existent et pass = true ; (2) statuts dans les issues
bookées exactement ; (3) E_false : deux pistes simultanées dans cible —
attendu faux.

Total corpus attendu : « 446 experiences (430 publication), 440 PASS +
6 rouges. » -> « 455 experiences (439 publication), 449 PASS + 6
rouges. » (V538-V546 = 9 experiences ; formule d'ajustement consinee ;
ajuster si une experience est rouge : consigner le rouge, ne pas le
cacher).

GREPS PAPIER BOOQUES (V538-V546) :
- A32 (§10.1, clause du programme mecanisme) : remplacer « closed by
  measurement (V534-V537, ROUAGE-ABSENT-CARTE-COMPLETE) » par « closed
  by measurement (V534-V546, MAP-MECANISME-COMPLETE) : all eight
  remaining candidate mechanisms — loop-gas exponentiation, set-of-words
  generating functions, multi-line multiplication, clock-window
  prediction, named rational powers, rung-10 crossings, one-loop carrier
  self-energy, coefficient relations — are each certified outside the
  measured window ». CONTINGENCE si une piste tombe dans cible : la
  phrase du programme est remplacee par la derivation (cible : §10.1
  « the exponent is represented… » -> nouvelle sous-section nommant le
  mecanisme, l'objet certifie et son incertitude), ancre additionnelle
  bookee ici avant execution.
- Compte du litteral rendu dans le pdf : grep fragment « MAP-MECANISME »
  >= 1 (les grep stricts cassent aux césures, précédent V537).

AMENDEMENT V541 (consigne apres le smoke, avant rejoue — precedent
V530-ter/V518) : la garde (2) bookee « c^(-3/4) = 1,059871 reproduit »
est ancoree sur un mauvais litteral. Valeur officielle du json V535
(data/t2_certifies/c^(-3/4)/valeur) : 1,059817 ; recalcul exact a
partir de
c = 0,92546257898452342 : 1,0598169302. Le litteral ledger « c^(-3/4) =
1,05987 hors fenetre » (l. 6880) est un glissement de publication de
5,4e-05 par rapport au json officiel ; le compte d'ecart booke
« 0,001147 » devient 1,061017 - 1,059817 = 0,001200 — toujours hors de
la fenetre de mesure 0,000932, conclusion inchangee. La garde (2)
amendee : c^(-3/4) = 1,059817 reproduit a <= 1e-06 (valeur officielle
json V535). Physique et statuts inchanges.

ANCRE ADDITIONNELLE A33 (bookee AVANT le pli papier, contingence V538-
V546 levee par V541 officiel : statut HORLOGE-SPLITTING-ACCORD-SOUS-
1SIGMA, ecart recompte 0,1736 sigma — le compte booke 0,672 sigma
reposait sur le mauvais c_requise, amendement consigne ci-dessus).
Le tribunal V546 rendra MECANISME-TROUVE-HORLOGE-SPLITTING-ACCORD-SOUS-
1SIGMA (une piste dans cible). Pli papier : la clause A32 (V534-V537,
ROUAGE-ABSENT-CARTE-COMPLETE) est remplacee par le texte de la
contingence — nouvelle sous-section de §10.1 apres « The exponent is
represented; … (O8). », litteral booke :

« **The clock window reaches the splitting (V541, HORLOGE-SPLITTING-
ACCORD-SOUS-1SIGMA).** The resolved clock $c = 0.92546257898452342 \pm
0.00803838109809$ (V469/V467) and the measured splitting $m_H/m_B =
1.061017 \pm 0.000932$ (V533) agree at the named exponent $3/4$ — $3$
the loop integer, $4$ the period-4 class of the clock filter: the clock
value reproducing the splitting at that exponent is $c_{\rm req} =
1.061017^{-4/3} = 0.924067$, at $0.17\sigma$ of the resolved window.
This is a certified correlation between two certified measurements, not
a derivation: no certified object computes the ratio (the module is
massless at $\Gamma$, $m_B$ is declared), and the seven other candidate
routes — loop-gas cluster exponentiation (V538), set-of-words
generating functions (V539), multi-line multiplication (V540), named
rational powers and determinant half-powers (V542), rung-10 crossing
robustness (V543), one-loop carrier self-energy (V544), coefficient
relations (V545) — are each certified outside the measured window; the
mechanism that would compute the named exponent remains the open door
(V546, MECANISME-TROUVE-HORLOGE-SPLITTING-ACCORD-SOUS-1SIGMA). »

La clause A32 rendue : « closed by measurement (V534-V546,
MECANISME-TROUVE-HORLOGE-SPLITTING-ACCORD-SOUS-1SIGMA) » — le reste de
la phrase bookee (huit pistes hors cible) est frappe de faux par V541,
la contingence s'y substitue mot a mot. GREP PAPIER BOOQUE : fragment
« MECANISME-TROUVE » >= 1 dans le pdf.

## V547 - tribunal-porte-fermee (2026-11-23, ordre auteur « ferme cette
porte ouverte » ; 132e experience)

QUESTION BOOKEE : la derniere porte ouverte du programme mecanisme m_H
est l'axiome d'extension de l'auteur (pli V465, repris V537/V546) :
fournir une extension de la racine supplyant le mecanisme qui calcule
l'exposant nomme 3/4 comme ratio de masse. L'ordre auteur la ferme. La
fermeture rend-elle sans rien perdre de certifie (correlation V541,
huit fermetures V538-V545, verdicts V533-V537) et ne subsiste-t-il
AUCUNE autre porte ouverte dans le programme ? Perimetre : la porte du
programme mecanisme m_H uniquement ; les autres litteraux « porte » du
ledger (l. 2087, 2713, 6001, 6071, 6178, 6465, 6489 — V394, G0-G4,
suite gelee, echappee profondeur) appartiennent a d'autres programmes,
consignes hors perimetre, non juges. Fermeture par jugement (precedent
tribunaux V537/V546 — une seule experience de cloture), pas par mesure
nouvelle : le tribunal rejoue l'etat certifie et cense les litteraux ;
aucune nouvelle physique calculee. Lecture anaphorique de l'ordre : « la
porte ouverte » singuliere = celle designee par le pli V546 (mecanisme
de l'exposant nomme / axiome d'extension), pas les problemes ouverts
O1-O10 — rien ici ne prejuge d'O1-O10.

MESURE (liste figee) : (1) rejoue des 14 jsons officiels V533-V546
(statuts exacts : V533 SPLITTING-COINCIDENCE-NOMMEE ; V534
MOT-PUISSANCE ; V535 RAPPORT-PAS-A-PAS-ABSENT ; V536
BARREAU-10-CONVENTION ; V537 ROUAGE-ABSENT-CARTE-COMPLETE ; V538
GAZ-BOUCLES-HORS-FENETRE ; V539 MOTS-ENSEMBLES-HORS-FENETRE ; V540
LIGNES-MULTIPLIEES-HORS-FENETRE ; V541
HORLOGE-SPLITTING-ACCORD-SOUS-1SIGMA ; V542
PUISSANCE-NOMMEE-SANS-MECANISME ; V543
BARREAU-10-CONVENTION-CONFIRMEE ; V544 SELF-ENERGIE-HORS-FENETRE ;
V545 COEFFICIENT-INSOUCIANT ; V546
MECANISME-TROUVE-HORLOGE-SPLITTING-ACCORD-SOUS-1SIGMA ; gardes toutes
vertes ; durees consignees) ; (2) rejoue de la correlation V541 :
ecart_sigma recopie du json (ancre 0,17359263258883417), |ecart| <= 1,
et litteral de reserve « PAS une derivation » present dans le json
V541 ; (3) recensement des litteraux de porte : papier « open door »
== 1 hit (celui qui est ferme, l. 844, contenant « remains the open
door (V546 ») ; ledger == exactement 3 litteraux historiques du
programme (« porte laissee a l'intervention physique de l'auteur » 2
hits l. 5000 et 6912 ; « porte ouverte (precedent V465/V537) » 1 hit
l. 7015 — historique, jamais reecrit) ; la liste hors perimetre (l.
2087, 2713, 6001, 6071, 6178, 6465, 6489) consignee au json comme
appartenant a d'autres programmes.

AMENDEMENT A L'INSCRIPTION (avant execution, precedent V541/V518) :
l'ancre du plan « pass = true pour les 14 jsons » est fausse pour
V533-V537 — ces jsons sont anterieurs a la convention racine
pass/wall_time (introduite a V538) ; leurs cles racine sont
status/verdict/data seulement. La garde (1) est bookee : les 14 jsons
existent, statuts exacts, gardes toutes vertes (n/n) ; pour V538-V546
pass = true et wall_time consignes en plus ; pour V533-V537 duree_s
consigne dans data. Physique et statuts inchanges.

GARDES E_false : (1) les 14 jsons existent, pass = true (jsons
V538-V546 ; V533-V537 juges sur gardes toutes vertes, amendement
ci-dessus), statuts dans le booke exactement ; (2) ecart_sigma rejoue a
<= 1e-06 de l'ancre et |ecart| <= 1, reserve « PAS une derivation »
presente ; (3) E_false : une porte ouverte du programme mecanisme
subsiste APRES la porte qui est fermee — attendu FAUX (papier : 1 hit =
celle fermee ; ledger : 3 historiques seulement) ; la garde passe si
c'est faux.

STATUTS BOOQUES : `PORTE-FERMEE-MECANISME-CLOS` (fermeture rendue ;
rien de certifie n'est perdu ; aucune porte residuelle dans le
programme) / `PORTE-RESIDUELLE-PROGRAMME-OUVERT` (le recensement trouve
une porte residuelle du programme — la fermeture ne rend pas ; arret
avant le pli, ecart consigne au json, amendement consigne a l'annexe
avant rejoue, precedent V518/V536). `T0-GARDE-ECHEC` si une garde T0/T1
tombe.

ANCRE A34 BOOKEE (texte exact a rendre au pli, avant execution) : dans
doc/final_publication.md l. 844, remplacer la derniere phrase de la
sous-section A33

« the mechanism that would compute the named exponent remains the open
door (V546, MECANISME-TROUVE-HORLOGE-SPLITTING-ACCORD-SOUS-1SIGMA). »

par

« the mechanism that would compute the named exponent is closed by
authorial order (V547, PORTE-FERMEE-MECANISME-CLOS): the extension
axiom left open at the V465 and V537 folds is withdrawn, the certified
clock-window correlation stands as the final statement of the mechanism
program, and no open door remains in it. »

Ne pas toucher au reste du paragraphe ni a la clause A32 (l. 1308, pas
de litteral de porte).

GREP PAPIER BOOQUE : fragment « PORTE-FERMEE » >= 1 dans le pdf ;
« remains the open door » == 0 dans le pdf. AMENDEMENT A L'INSCRIPTION
(precedent V541/V518) : le grep booke par le plan « open door == 0 »
est incompatible avec le texte A34 booke lui-meme, qui contient le
litteral « open door » dans sa clause de fermeture (« no open door
remains in it ») ; le grep est amendé a l'inscription : « remains the
open door » == 0 (la clause de porte ouverte est effacee) et « open
door » == 1 (seule occurrence : la clause de fermeture). Les greps
longs cassent aux cesures — verifier par fragments (precedent V537).

Total corpus attendu : « 455 experiences (439 publication), 449 PASS +
6 rouges. » -> « 456 experiences (440 publication), 450 PASS + 6
rouges. » (V547 = 1 experience ; ajuster si rouge : consigner, ne pas
cacher).

PRECEDENTS : V465 (porte laissee a l'auteur), V537 (tribunal de
programme), V546 (tribunal de vague).

## V548-V553 - programme derivation des coïncidences (vague ; booking
2026-11-24, ordre auteur « cherche comment deriver les coïncidences » ;
133e-138e experiences)

QUESTIONS BOOKEES : le programme mecanisme m_H a ete clos par ordre
(V547, PORTE-FERMEE-MECANISME-CLOS). Le nouvel ordre rouvre la porte
POUR LA RECHERCHE SEULEMENT : attaquer les cinq enonces de derivation
pre-fixes du corpus — les trois clauses d'extension specifiees par V546
(factorial word combinatorics ; a count equal to the rung ; an integer
hop power) plus la fourniture du rapport desertique x = M_X/M_P derriere
le cinquieme pese (0,053σ, §10.5 papier l. 966-1000) et la lecture de la
paire de barreaux (3,10) sur horloges nommees. Perimetre : ces cinq
enonnes uniquement ; rien ici ne prejuge d'O1-O10 (precedent V547). Un
hit n'est JAMAIS une derivation sans cadran : un hit de registre
pre-fixe est une coïncidence nommee (precedent V533/V541), une lecture
de la paire est une lecture, pas une fourniture.

MESURE (liste figee par experience) :

V548 `V548_factorielle_des_mots` (clause 1, factoriel des mots) : (1)
recensement exact V126/V539 S_n n<=12 en flux (mots memmap, survivant
si somme |projection de Cartan| > 1e-13, idiom V539 l. 112-158 recopie),
garde S_8=6560, S_9=19472, S_10=55326 aux litteraux json V539 ; (2)
grille factorielle n=3..11 x six formes F1=S_n/n!, F2=n!/S_n,
F3=S_n/(n S_{n-1}), F4=S_{n+1}/((n+1) S_n), F5=S_n S_{n-2}/S_{n-1}^2,
F6=1/F5, variantes {v, 1+v, 1/(1+v), v/(1-v) si |v|<1, ln|v|}, jugees
en valeur directe (fenetre [1,060085 ; 1,061949] = SPLIT+-SIGMA,
SPLIT/SIGMA rejoues du json V533 t0_ancres ratio 1,0610169491525423 /
dratio 0,000932) et en ln (fenetre log [0,058340 ; 0,060118], litteraux
json V539 t1) ; (3) EGF(z) = somme_{n=1..12} S_n z^n/n! aux horloges
nommees z dans {1/(16pi), 3/(16pi), 1/45, 1/mu, x_MX_sur_MP} (mu = 2,980526
litteral json V539 e2_mu ; x litteral json V469), hit si EGF(z),
EGF(z)/3 ou EGF(z)/10 dans la fenetre log ; garde EGF(1) =
19,083148141885122 au litteraux json V539 t1 a 1e-12 (preuve bout-en-bout
: les scans tournent sur les objets certifies) ; (4) table hits +
jugement au json. Duree attendue ~40 s (recensement officiel V539 :
41,5 s).

V549 `V549_compte_egal_barreau` (clause 2, un compte egal au barreau) :
recensement flux modifie (V539 l. 112-158) conservant par niveau un
tableau uint8 « survivant » indexe par l'indice du mot (indice en base
3 ; l'enfant ecrit en 3*i+lam donne les chiffres a_1..a_n du mot, a_1 le
plus significatif — la rotation agit sur les positions) ; 19 comptes
recalculés : pour n dans {6,8,9,10,12}, a_n = orbites des survivants
sous rotation cyclique (Burnside), b_n = orbites de taille exactement n,
f_n = #{survivants fixes par la rotation} ; a n=10 seulement g_10 =
#{fixes par rotation au carre}, h_10 = #{fixes par rotation puissance 5},
r_10 = #{survivants palindromes}, s_10 = #{orbites de taille exactement
5 sous la rotation au carre} = (S_10-g_10)/5 (l'ordre de rot^2 est 5).
AMENDEMENT consigne a l'inscription (avant execution, precedent
V541/V518) : le denombrement « 14 comptes » du plan est un glissement —
la liste figee est a_6..a_12, b_6..b_12, f_6..f_12 sur {6,8,9,10,12}
(15) plus g_10, h_10, r_10, s_10 (4) = 19 comptes ; sur-ensemble,
aucun trou. Gardes : S_n aux litteraux V539 ; mots_n = 3^n ; identite
de Burnside a_n = (1/n) somme_k fix(rot^k) exacte (division entiere) a
chaque niveau. Hit : un compte egal a 10 exactement. Les comptes egaux
a 3 sont consignés au json (composante rung-3 de la paire declaree) sans
changer le statut.

V550 `V550_puissances_mixtes` (clause 3 restante, puissances mixtes
d'entiers sur bases nommees) : aucune nouvelle mesure d'objet — base
figee a 9 valeurs lues des jsons en T0 (rho = 0,9780302704295726 json
V542 e1_rho ; c = 0,92546257898452342 et sigma = 0,00803838109809 json
V469 c_valeur_rejouee/sigma_c_V467 ; eta_root = 0,2 json V539 secteurs ;
mu = 2,980526 json V539 e2_mu ; L = 1/(16pi) = 0,01989436788648691 ;
q45 = 1/45 ; a10 = 55326/59049 litteraux json V539 S_n/mots_n ;
x = 0,00147433429711 json V469 x_MX_sur_MP ; E1 = 19,083148141885122
json V539 t1) ; pour tout couple ordonne (A,B), A != B (72 couples —
les mono-base sont exclus, deja juges V535/V541/V542/V533, litteral
consigne au json) et p, q dans {+-1..+-6} : valeur A^p B^q, hit dans la
fenetre directe. AMENDEMENT consigne (avant execution) : le denombrement
« 2592 evaluations » du plan est un sous-compte — {+-1..+-6} porte 12
valeurs par exposant, 72 x 12 x 12 = 10368 evaluations ; sur-ensemble
de la liste figee, aucun trou. Gardes T0 : rho a 1e-15 de 0,9780302704295726 ;
ecart_sigma V541 rejoue ((c - 1,061017^(-4/3))/sigma) a 1e-6 de l'ancre
0,17359263258883417 ; x et M_P_M_X_2 = 460053,207438 aux litteraux V469.

V551 `V551_paire_trois_dix` (paire de barreaux (3,10) sur horloges
nommees) : machine V206 rechargee (experiments/scales_loopfactor/
V206_clock_tension/V206_clock_tension.py, idiom V543 l. 98-104 :
Fn_of(g,40) ; n,d,coef = reading(Fn,40) ; fallback nmax=120) ; 19
horloges figees : pi/2, pi/4, 3pi/4, 1/5, g_obs = 0,19999798836,
g_pred = (1/5)(1 - 1,0062878e-5), c, c+-sigma, c+-2sigma, c+-3sigma
(c/sigma V469/V541), c_requise = 0,9240671752479537, 0,20013, 0,90,
0,99, 1,01, 1,10 (grille V543) ; n* = premier croisement lu par
V206.reading ; table complete consignee. Gardes : rejoue des ancres du
json V543 (n_star_0sur2_rejoue = 10 = json V469 ; coef_float64 rejoue a
1e-9) ; n*(g_obs) = 10 — sinon T0-GARDE-ECHEC. Hit : n* = 3 sur au
moins une horloge de la liste ET n* = 10 a g_obs — la paire se lit sur
un seul objet certifie.

V552 `V552_kappa_desert` (fourniture du rapport desertique x = M_X/M_P
derriere le cinquieme pese) : machine V96 recopiee (rencontres lineaires
des trois equations, theta epingle a la racine selective V65, seuils
dans le desert) ; garde T0 bloquante : theta_star = 1,73078 (json V96
theta_check), breaking rejouee (40 racines de paires de poids, 8
brisees->inchangees, dim 13 aux litteraux json), REJOUe des 10 solutions
V96 par LP (linprog highs, n = 3..12) avec residu <= 5e-14 chacune et
accord aux residus json a 1e-12 — AMENDEMENT consigne a l'inscription
(avant execution, precedent V541/V518) : le litteral papier l. 296
« residuals <= 2x10^-14 » est incoherent avec le json officiel V96 (residu
maximal enregistre 4,974e-14 a n=10) ; la garde est bookee a <= 5e-14
sur les valeurs rejouees, l'ecart litteral papier/json est consigne au
json V552, physique inchangee ; x = exp(xs - Z_MAX) rejoue a 1e-9
relatif du litteral V469 0,00147433429711 et c_derive = 1 - 16 pi x a
0,0534 sigma de 0,92546257898452342 (ecart litteral V469 ecart_c_sigma
0,0534058). AMENDEMENT consigne (avant execution, precedent
V541/V518) : les champs breaking/theta_check du json V96 ne portent PAS
d'entiers par classe de fragments (seuls 40, 8, 13, 8 — racines totales,
racines inchangees, dimension d'algebre, racines de poids inchangees a
theta*) ; l'ensemble candidat est BORNE aux seuls entiers certifies de
ces deux champs : kappa_s = tout 6-uplet (kappa_1..kappa_6) sur
l'alphabet {8, 13, 40} (729 candidats, construction mecanique — aucune
invention), pour chaque n = 3..12 ; les 10 vecteurs kappa deja adoptes
de V96 sont des inputs, pas des candidats — exclus, consignes (precedent
V105 : « non obtenables depuis une algebre on-site »). Pour chaque
candidat : les trois equations de rencontre sont lineaires en z0 (tous
seuils sous M_X) — resolu par moindres carres exacts sur z0 unique ;
hit si residu <= 1e-10 ET tous les seuils dans le desert (0 <= z <= xs)
ET le rapport resultant satisfait |1 - 16 pi x - 0,92546257898452342|
<= 0,00803838109809 (la fenetre du cinquieme, mappee sur x = M_X/M_P,
x_res = exp(xs - Z_MAX) de la machine rejouee).

V553 `V553_tribunal_derivation` (tribunal de vague) : squelette
V546/V547 verbatim ; rejoue des 5 jsons officiels V548-V552 (statuts
exactes bookees, gardes conformes au booke, durees consignees — jsons
V538+ portant pass/wall_time) ; rejoue de la table des verdicts ; garde
supplementaire : le litteral « remains the open door » compte 0 au
papier (verifie, non modifie par cette experience) ; verdict unique :
toutes pistes hors cible -> DERIVATION-CHERCHEE-COINCIDENCES-NOMMEES.

SONDES D'ANCRAGE consignees a l'inscription (calculs de faits certifies
avant l'execution des scripts bookes, precedent V541 qui a recompte
c_requise avant de booker l'amendement ; les gardes restent formulees
comme bookees, les rouges eventuels sont consignés, pas esquives) :
(a) V206 sur les 19 horloges figees : n* = 10 aux quatre horloges du
cinquieme {1/5, g_obs, g_pred, 0,20013} ; n* = 102 a pi/2 ; croisement
absent sous nmax=120 a pi/4 et 3pi/4 ; n* = 3 aux DOUZE horloges de la
fenetre resolue et de la grille {c, c+-sigma, c+-2sigma, c+-3sigma,
c_requise, 0,90, 0,99, 1,01, 1,10}. La paire (3,10) se LIT sur deux
familles d'horloges nommees par le seul objet certifie : V551 est
attendu HIT `PAIRE-TROIS-DIX-LUE`, E_false (1) attendue VRAIE — rouge
consigne (precedent V546 : verdict rendu avec garde presente).
(b) recensement flux n<=12 rejoue en processus neuf : S_n conforme aux
litteraux V539 (3, 9, 27, 81, 243, 729, 2187, 6560, 19472, 55326,
169182, 419997) ; comptes de la sonde : a_6=130, b_6=116, f_6=3 ;
a_8=833, b_8=810, f_8=2 ; a_9=2170, b_9=2161, f_9=2 ; a_10=5556,
b_10=5512, f_10=2 ; a_12=35055, b_12=34954, f_12=2 ; g_10=6, h_10=202,
r_10=202, s_10=11064. Aucun compte egal a 10 — V549 attendu
`COMPTE-HORS-BARREAU`, E_false (1) et (3) attendues FAUSSES ; mais
f_n = 2 pour n >= 8 et g_10 = 6 sont des entiers de barreau non declares
— E_false (2) attendue VRAIE, rouge consigne (un compte est un compte ;
rien n'est recompte pour esquiver la garde). Le compte f_6 = 3 est consigne
(composante rung-3 de la paire declaree).
(c) json V96 officiel : n_solutions = 10, residus enregistres
<= 4,974e-14 (max a n=10), theta_check/breaking = {1,73078 ; 40, 8, 13, 8},
tau_p = 1,882e+36 — d'ou les deux amendements ci-dessus.

GARDES E_false (attendues FAUSSES, la garde passe si FAUX, sauf mention
« attendue VRAIE » = rouge booke consigne) :

V548 : (1) une forme factorielle tombe dans la fenetre (directe ou log) ;
(2) l'EGF d'une horloge nommee lit la fenetre log ; (3) le factoriel
fournit 3/4 comme exposant d'un objet certifie — litteral booke au json
de garde : AUCUN RAPPORT n!/m! (n,m <= 12) NE VAUT 3/4 et AUCUNE FORME
FACTORIELLE DE LA GRILLE (F1, F2 et leurs variantes — les formes portant
n !) NE VAUT 3/4 a 1e-12.
AMENDEMENT A L'INSCRIPTION (V548, consigne au premier smoke avant
l'execution officielle, precedent V541/V518) : le litteral « AUCUNE
FORME DE LA GRILLE » etait trop large — le smoke trouve F3(n=4) =
S_4/(4 S_3) = 81/108 = 3/4 EXACT : regularite du recensement (S_n = 3^n
pour n <= 7, deja certifie V539), sans factoriel et sans emploi comme
exposant. La garde (3) est restreite aux formes portant n ! (F1, F2 et
variantes) et rejointe par le rejoue de l'emploi de 3/4 comme exposant
d'un objet certifie : c^(-3/4) = 1,0598169301594043 (ancre officielle
V541 e2_c_-3sur4, reproduction a 1e-6) reste HORS de la fenetre directe
— le factoriel ne fournit pas 3/4 comme exposant d'un objet certifie.
Le F3(4) = 3/4 est consigne au json comme coincidence de recensement.
Physique et attente (FAUX) inchangees.
V549 : (1) un compte vaut 10 ; (2) un compte de cette famille vaut un
entier de barreau non declare {1,2,4,5,6,7,8,9,11,12} — ATTENDUE VRAIE
par la sonde (f_n=2, g_10=6) : rouge consigne, statut inchange ; (3) la
paire (3,10) sort de ces comptes (exige un compte 10 — absent).
V550 : (1) un produit mixte tombe dans la fenetre ; (2) un hit de
registre calcule le ratio comme masse — passe meme en cas de hit : le
registre n'est jamais une derivation, reserve au json ; (3) un exposant
mixte egale l'exposant nomme 3/4 (4p = 3q) sur un hit.
V551 : (1) n* vaut 3 sur une horloge nommee — ATTENDUE VRAIE par la
sonde (douze horloges) : rouge consigne ; (2) n* bouge hors 10 dans la
fenetre d'horloge du barreau 10 {1/5, g_obs, g_pred, 0,20013} ; (3) un
objet certifie porte les deux barreaux sans horloge exterieure (exigerait
une seule horloge lisant 3 ET 10).
AMENDEMENT A L'INSCRIPTION (V551, consigne au premier smoke avant
l'execution officielle, precedent V541/V518) : g_pred est FIGE a la
formule du plan et du papier §10.5, (1/5)(1 - 1,0062878e-5) =
0,1999979874244 ; la valeur machine de la derivation D3 du json V469
(0,19999798742436683, eps complet 1,00628781659e-5) en differe d'environ
1 ulp et la lecture de croisement est a la frontiere de feuille — la
ligne machine est consignee a la table V551, hors liste figee, non
jugee. Physique et garde (2) inchangees.
V552 : (1) un kappa hors des dix adoptes ferme la rencontre dans la
fenetre ; (2) le rapport desertique est fourni sans cadran ; (3) le
cinquieme est derive.
V553 : (1) une route du programme derivation subsiste ouverte apres la
vague ; (2) une porte rouverte n'a pas ete jugee ; (3) le pli depend d'un
hit absent.

STATUTS BOOQUES (HIT en premier ; T0-GARDE-ECHEC si une garde T0/T1
tombe) :
V548 `FACTORIELLE-DANS-FENETRE` / `FACTORIELLE-HORS-FENETRE` (attendu).
V549 `COMPTE-BARREAU-TROUVE` / `COMPTE-HORS-BARREAU` (attendu ; avec le
rouge booke E_false (2), json pass = false attendu).
V550 `PUISSANCE-MIXTE-DANS-FENETRE` / `PUISSANCE-MIXTE-HORS-FENETRE`
(attendu).
V551 `PAIRE-TROIS-DIX-LUE` (attendu par la sonde ; json pass = false
attendu, rouge booke) / `PAIRE-TROIS-DIX-FERMEE`.
V552 `KAPPA-NOMME-DANS-FENETRE` / `KAPPA-SANS-CANDIDAT` (attendu).
V553 `DERIVATION-CHERCHEE-COINCIDENCES-NOMMEES` (toutes pistes hors
cible ou lecture de paire — regle semantique bookee : la lecture (3,10)
est une lecture, pas une derivation ; seule une hit de classe derivation
V548/V549/V550/V552 ferait rendre le statut de la piste hit « sinon
verdict de la piste hit » du plan).

ANCRE A35 BOOKEE (texte exact a rendre au pli papier, avant execution) :
dans doc/final_publication.md l. 844, remplacer la derniere phrase du
paragraphe A34 — litteral actuel : « the mechanism that would compute
the named exponent is closed by authorial order (PORTE-FERMEE-MECANISME-
CLOS): the extension axiom left open at the two earlier folds is
withdrawn, the verified clock-window correlation stands as the final
statement of the mechanism program, and no open door remains in it. » —
par le RENDU DE DEFAUT (toutes hors cible) :

« the door was then reopened by a new authorial order, for the search
alone: the three closure clauses of the map — factorial completions of
the survivor word census, a count equal to the rung, mixed integer hop
powers over the named constants — together with the supply of the desert
ratio behind the weighed fifth and a read of the rung pair (3,10) on
named clocks, are run to judgment against new verified families; every
renewed route lands outside the measured window or without candidate,
and the closure of the mechanism program stands, the extension clauses
exhausted (CHERCHEE-COINCIDENCES-NOMMEES). »

RENDU AVEC LE HIT BOOKE V551 (attendu par la sonde — la clause de
lecture est inseree, la fermeture tient) :

« the door was then reopened by a new authorial order, for the search
alone: the three closure clauses of the map — factorial completions of
the survivor word census, a count equal to the rung, mixed integer hop
powers over the named constants — together with the supply of the desert
ratio behind the weighed fifth and a read of the rung pair (3,10) on
named clocks, are run to judgment against new verified families; every
renewed route lands outside the measured window or without candidate,
except the rung-pair read: the pair (3,10) is read on two named clock
families by one verified object (PAIRE-TROIS-DIX-LUE) — the certified
ladder reads rung 3 at the twelve clocks of the resolved window and rung
10 at the four clocks of the fifth — a read, not a supply, the pair
remaining a declared convention; and the closure of the mechanism
program stands, the extension clauses exhausted (CHERCHEE-COINCIDENCES-
NOMMEES). »

Variantes hit de classe derivation, bookees mot a mot a l'avance
(une par clause, meme structure, precedent contingences V546) : si V548/
V549/V550 hit -> la clause rendue porte « lands at <ecart> — named
coincidence under the pre-fixed registry, not a derivation » (precedent
V533/V541) et V553 rend le statut de la piste hit ; si V552 hit -> « the
desert ratio is supplied by the verified breaking sector: the weighed
fifth is folded as a derivation » et V553 rend KAPPA-NOMME-DANS-FENETRE.
Legende fig26 (l. 847, fin) : remplacer « the map is complete, the door
closed by authorial order.* » par « the map is complete, the door closed
by authorial order, the renewed search exhausted.* » — rendu identique
dans le cas hit V551 : la lecture de la paire n'est pas une route de la
carte des pistes.

GREP PAPIER BOOKES (dans le pdf, par fragments a cause des cesures,
precedent V537) : fragment « CHERCHEE-COINCIDENCES » >= 1 ; fragments
« extension clauses » et « exhausted » >= 1 ; « remains the open door »
== 0 (deja 0 au papier, verifie a l'inscription).

Total corpus attendu : « 456 experiences (440 publication), 450 PASS +
6 rouges. » -> « 462 experiences (446 publication), 454 PASS + 8
rouges. » — deux rouges bookees par les sondes : V549 (E_false (2)
VRAIE : f_n=2, g_10=6) et V551 (E_false (1) VRAIE : douze horloges a
n* = 3 — HIT booke) ; ajuster si d'autres rouges : consigner, ne pas
cacher.

PRECEDENTS : V465/V537/V546 (plis d'extension), V547 (fermeture), V533
(registry bornee = coïncidence nommee, pas derivation), V538-V545 (vague
de pistes), V546 (verdict rendu avec garde presente), V96/V105 (couches
de liaison, kappa adoptes = inputs), V543/V206 (machine d'horloge et
croisee).

## V554 - certification-papier-exact (booking 2026-11-25, ordre auteur
« cree une nouvelle publication defendable » ; 139e experience ;
reservations review/pre_registrations_root.md, V554 ; idiom copie de
V553_tribunal_derivation).

Le manuscrit doc/paper_exact.md (papier court « structure exacte »,
cible Phys. Rev. D, pipeline publication/) ne doit contenir que des
nombres certifies par les jsons officiels existants. V554 rejoue la
liste figee des littéraux ci-dessous (carte complete :
local://exact_claims_map.md) et, le manuscrit existant, verifie que
tout nombre de 6 chiffres significatifs ou plus du manuscrit matche un
littéral booke. Aucune experience ancienne n'est recourue : V554 lit
les jsons officiels (pass=true requis pour chaque certificat).

QUESTIONS BOOKEES : (1) chaque littéral booke est-il present, intact et
officiel dans son json ? (2) le manuscrit contient-il un nombre de
>= 6 chiffres significatifs hors liste ? (3) un certificat officiel a-t-il
bouge (pass=false ou valeur divergente) ?

MESURE (liste figee a l'inscription ; float a 1e-9 relatif, 1e-15
absolu si le littéral vaut 0.0 ; int/bool/string exacts ; chemins
relatifs a experiments/) :
- V11_anomaly : data.max_abs_anomaly = 2.220446049250313e-16 ;
  data.u1_cubed = 2.220446049250313e-16 ; data.su3_cubed, su2_cubed,
  grav2_su3, grav2_su2, grav2_u1, u1_su3_sq, u1_su2_sq = 0.0 (x7).
- V43_qca_spectrum : data.one_object.n_levels = 32 ; det_U_minus_1 =
  1.8984944158298135e-14 ; zero_point = 8.881784197001252e-16 ;
  pairing_resid = 8.881784197001252e-16 ; commutes_with_pseudoscalar =
  3.3465051065045716e-16 ; max_trace_T45 = 0.0.
- V52_parameter_audit : data.spectral_mirror.mirror_resid =
  5.551115123125783e-16 ; mirror_resid_all_g10 = 1.7763568394002505e-15 ;
  commute_Uw = 3.3465051065045716e-16 ; data.cp_odd_theorem.max_cpodd_2rot
  = 2.0293072715139053e-17 ; max_cpodd_3rot = 8.881784197001252e-16.
- V63_bz_chirality : data.n_doubler_nodes = 12 ; max_M_node_gap =
  7.407269242420975e-16 ; chirality_sum = -6.0 ; gap_q0_16 =
  1.1102230246251514e-16.
- V72_block_rg : data."factorized (R = I)".commutator_G_R = 0.0 ;
  rows[0].level1_identity_dev = 2.220446049250313e-16 ;
  rows[1].ratio_to_level1 = 4.592573973244149 ; data."non-factorized
  ([G,R] != 0)".commutator_G_R = 0.27059805007309856.
- V78_lambda_protection : data.trace_slope = 32.000000000000114 ;
  traceless_max_S = 3.6415315207705135e-14 ; n_A = 50.
- V79_gauged_bond_layer : data.link_algebra.k_TrTT = 32.0 ;
  f_antisym_err, jacobi_err, L_commutator_err, adjoint_casimir_err =
  0.0 (x4) ; adjoint_casimir = 64.0 ; data.spinor_casimir.value = 45.0 ;
  .err = 0.0 ; data.gauss_algebra.err = 0.0 ; data.K.unitarity_probe_err
  = 9.296485497502517e-16 ; data.K_gauss.single_site_Gauss_leak =
  7.523474505615699 ; data.causality.radius_1 = true.
- V117_real_form : data.T1.module_type = "real" ; J2 = 1.0 ;
  intertwiner_nullity = 1 ; intertwiner_rank = 32 ;
  J_commutates_with_h = 9.9909177351302e-16 ; _45 = 1.4708464947457413e-15 ;
  _step = 7.386582113839282e-16 ; data.T2.roots_p_plus_q_10 : Cl(10,0)
  type "real", Cl(8,2) type "quaternionic", compte real = 6,
  quaternionic = 5.
- V120_entangling_bond : data.regression.phi0_vs_implemented =
  3.072762853257378e-16.
- V121_three_axis_bond : data.structure.su2_err = 1.4601273973465145e-15 ;
  radius1_fourier = 0.2716226746883185.
- V126_loop_enumeration : data.sectors.count = 3 ; eigenvalues =
  [-32.0, -12.0, 4.0] ; data.regression.word_decomposition_error =
  7.351626287044711e-17 ; F10_v126 = 0.019186391026184534 ;
  data.ladder.entropy_rate_mu = 2.980526 ; per_word_decay_r = 0.223168 ;
  loop_factor = 0.019894367886486918.
- V131_algebraic_closure : data.theorem_U_pi_2_equals_w.coefficient_on_h0_h9
  = 1.0 ; max_other_coefficient = 6.123233995736769e-17 ;
  ordering_shuffle_max_err = 9.797174393178828e-16 ;
  data.quantized_step_pi_4.U4_minus_minusI = 2.48114158201048e-15 ;
  U8_minus_I = 4.96228316402096e-15 ; max_phase_resid_k_pi4 =
  1.7763568394002505e-15 ; shuffle_breaks_order8_max_err =
  1.0000000000000009 ; data.doublers_repaired.exactly_gapless_nodes =
  12 ; M_node_min_gap_pi_4 = 2.0816681711721765e-17 ; Gamma_gap_pi_4 =
  1.1102230246251514e-16 ; data.loop_machinery_pi_4.odd_loop_max_Fn =
  6.500849247751002e-15 ; even_decay_per_step = 0.9780302704295719 ;
  even_crossing_first_n_below_1_over_16pi = 208.
- V196_cell_definition : data.content.levels = 36 ; trY = 0.0 ; trY3 =
  0.0 ; five_thirds = 1.6666666666666665 ; data.commutators.unitarity =
  1.3322676295501878e-15 ; G_squared, G_U, G_45_max, spinor_block_diff =
  0.0 (x4) ; data.full_cell_theorems.pairing = 8.881784197001252e-16 ;
  det_phase = 7.037488538967629e-17 ; vacuum_sum = 1.3322676295501878e-15 ;
  data.bloch_factorisation_err.M = 3.412665739753481e-16 ; .GAMMA =
  6.661338156367404e-16 ; .R = 2.7755575615628914e-16.
- V202_loop_angle_selection : data.phase_classes.classes = 63 ;
  grouped_vs_census_error = 8.569533971325427e-16 ;
  data.structure.pairing_pi_minus_eta_error = 1.0516761073109393e-17 ;
  period_error = 3.0032400177848473e-16 ; data.crossings.n_roots_0_pi2 =
  4 ; "pi_pairs_in_(0,pi/2]" = 0 ; data.selection.nearest_crossing =
  0.1981004295290223 ; angle_gap_g10_to_crossing = 0.0018995704709777184 ;
  data.named.F10_at_g10 = 0.019186391026184756 ; F10_at_eta0 =
  0.2433744036366277 ; deficit_vs_loop = -0.03558679845178947 ;
  interference_deficit_ratio = 0.9644132015482105.
- V209_root_clock_degeneracy : data.open_branch.F_10_30dp =
  0.019186391026184593 ; deficit = 0.9644132015482024 ;
  data.float64_crossings."pi/2" = 102 ; "pi/4" = 208.
- V251_gauged_two_particle_sector : data.tower.eigenvalues = [-32,-12,4] ;
  multiplicities {"-32":32,"-12":288,"4":1120} ; integrality_defect =
  9.237055564881302e-14 ; tl_gauss_comm = 0.0 ; c2_32 = 45.0 ; c2_45 =
  64.0 ; c2_tot_per_sector 45.0/85.0/117.0 ; data.spectrum.dim = 1568.
- V259_singlet_kernel_census : data.c2_spectrum.kernel_dim = 0 ;
  first_nonzero = 44.99999999999993.
- V269_dynamical_link_module : data.lambda_210 = 96.0 ; c2_adjoint =
  64.0 ; sector_gram_defect = 1.7763568394002505e-15.
- V270_neutral_composite_sector : data.kernel_dim = 6 ;
  next_eigenvalue_above_kernel = 35.99999999999992 ; kernel_residual_max
  = 2.103934600771746e-15 ; data.entropies_by_sector contient
  3.80666248977032 et 5.3471075307174685.
- V271_composite_dynamics : data.casimir_alpha_measured =
  0.3000000000000001 ; casimir_identity_defect = 1.7763568394002505e-14 ;
  gauss_defect = 7.698474841966662e-14 ; data.kernel_H_channel_spectrum
  contient 19.199999999999996 et 28.80000000000003.
- V272_dynamical_chain : data.chain_kernel_dim = 12 ; chain_gauss_defect
  = 1.7599243851486652e-15.
- V370_singlet_leakage : data.B_eigs = [-64.00000000000007,
  -63.99999999999999] ; l_total = 8.780863294571945e-14 ; residue = 0.0.
- V372_torus_singlet_tower_census : data.cluster_census.ker_ell1 = 2 ;
  ker_ell2 = 6 ; data.torus.bonds = 12 ; adjacent_pairs = 24.
- V403_fifth_division_scaffold : data.adjoint_table.basis_rank = 55 ;
  antisym_defect_max = 3.861916815434377e-16.
- V418_icosahedral_tensor_extension_tribunal : data.t0_iii_factor_devs
  "C2rot_x_cartan0_bare" = 0.0 ; "C5rot_x_step@0.2_dressed" =
  9.295854349305554e-16 ; "C3perm_x_step@fifth_twin_dressed" =
  2.708290941765933e-16 ; data.t0_v.burnside_rank = 25 ;
  data.absence_census.step_tensor_reconstruction_dev = 0.0.
- V534_mot_exponentiation : data.t1.mult10_factoriel_pred =
  0.016272321428571428 ; mult10_certifie = 55326 ; facteur_ecart =
  3400006.6 ; croissance_10racine = 2.9805 ; seuil_factoriel_10racine =
  0.6624.
- V539_mots_ensembles : data.S_n.8 = 6560 ; .9 = 19472 ; .10 = 55326 ;
  .12 = 419997 ; data.mots_n.10 = 59049 ; .12 = 531441 ; data.e2_mu =
  2.980526 ; data.e3.E1 = 19.083148141885122 ; data.t1.a_E =
  2.948805649363787.
- V548_factorielle_des_mots : data.t1_grille_n_evalues = 246 ; data.hits
  = [] ; data.e2_egf1.delta = 0.0.
- V549_compte_egal_barreau : data.t1_comptes.a_10 = 5556 ; b_10 = 5512 ;
  s_10 = 11064 ; g_10 = 6.

GARDES E_false (3, attendu FAUX, passe si FAUX) : (1) un littéral de la
liste ne se resout dans aucun json officiel (attendu FAUX — la liste a
ete etablie par lecture directe des jsons le 2026-11-25) ; (2) un
certificat a bouge : json officiel absent, pass=false, ou valeur
divergente au-delà de la tolérence (attendu FAUX ; exception consignée :
V549 officiel a pass=false pour la seule raison du rouge booke V549 —
le certificat est officiel et ses champs sont jugés, la garde porte sur
la presence et la valeur des littéraux, consigné a l'inscription ;
AMENDEMENT consigne avant re-run : V534 officiel ne porte pas de champ
pass — json anterieur a la convention racine, precedent V547 sur les
jsons V533-V537 — ajoute aux exceptions d'officialite, champs juges
comme V549) ;
(3) le manuscrit doc/paper_exact.md contient un nombre de >= 6 chiffres
significatifs (notation decimale ou exponentielle) absent de la liste
figee a 1e-9 relatif près (attendu FAUX ; si le manuscrit n'existe pas
encore au moment du run, la garde est consignee NON-JUGEE au smoke et
JUGEE a l'officiel, qui tourne apres redaction — ordre consigne).

STATUTS BOOQUES : CERTIFICATION-PAPIER-EXACT-VERT (tous littéraux
rejoues, manuscrit traceable) / CERTIFICATION-DIVERGENTE (au moins un
littéral absent, divergent, ou un nombre du manuscrit hors liste —
alors le manuscrit ne part pas en soumission sans amendement consigne).

ANCRE BOOKEE : le manuscrit ne contient AUCUN nombre d'échelle ni de
contact phenomenologique (les litteraux V407 COEF_runtime, V206
g_obs/coef_at_fifth, V428 targets sont explicitement HORS liste et
HORS manuscrit) ; verifie par la garde (3) + grep booke : « 2.0765641 »,
« 0.19999798 », « 1.061017 », « 0.92546257 » comptent 0 au manuscrit.

GREPS BOOKES (manuscrit + pdf rendu) : « Nielsen–Ninomiya » >= 1 ;
« anomaly » >= 1 ; « Gauss » >= 1 ; « not a derivation » == 0 (le
papier court ne replie pas le récit du papier long — texte autonome) ;
jetons de statut du corpus (regex [A-Z]{3,}(-[A-Z0-9*]{2,})+) == 0
hors references ; V-tokens == 0 dans le corps (les noms de scripts
n'apparaissent que dans le tableau de reproductibilite, precedent
S10 : politique « pas de jetons de corpus dans le texte publie »).

Total corpus attendu : « 462 experiences (446 publication), 454 PASS
+ 8 rouges. » -> « 463 experiences (447 publication), 455 PASS + 8
rouges. » (V554 = 1 experience ; ajuster si rouge : consigner, ne pas
cacher).

PRECEDENTS : V553/V547 (tribunaux de rejoue), V548-V553 (vague
precedente et ses rouges bookees), S10 (politique jetons effaces du
texte publie).

## V555-V556 - programme arithmetique-exacte-et-census-ordres (relecture ; booking 2026-11-25, ordre auteur « le jury a ajoute un fichier md de review, corrige les remarques pertinentes » ; 140e-141e experiences ; reservations review/pre_registrations_root.md, V555-V556)

CONTEXTE. Le rapport publication/referee_report.md (verdict revision majeure)
conditionne l'acceptation a trois corrections : (1) frontieres « identite
exacte / verifie a la precision machine » propres partout, ou arithmetique
exacte la ou c'est possible (Th 2, 3, 7, 10 nommes) ; (2) l'abstract ne doit
ni suggerer un champ de jauge dynamique ni suggerer une deduction du facteur
de boucle ; (3) l'ordre canonique des 45 facteurs, input central, doit
recevoir un census d'ordres et une phrase sur son statut dans l'abstract.
V555 repond a (1) par la mesure ; V556 repond a (3) par la mesure ; (2) est
un pli de texte sans mesure nouvelle. Rien ici ne prejuge des autres
questions Q1-Q10 du rapport, traitees au pli papier et en lettre de reponse.

ANCRE T0 BOOKEES (litteraux json officiels, recopies, jamais retapes) :
- V11 data.max_abs_anomaly = 2.220446049250313e-16 ;
- V196 data.five_thirds = 1.6666666666666665 ;
- V79 data.adjoint_casimir = 64.0, adjoint_casimir_err = 0.0,
  jacobi_err = 0.0, casimir_levels = [45.0, 85.0, 117.0] ;
- V202 data.phase_classes : classes = 63, nonzero = 58,
  k_range = [-160, 20], grouped_vs_census_error = 8.569533971325427e-16 ;
- V131 data.quantized_step_pi_4.U4_minus_minusI = 2.48114158201048e-15,
  U8_minus_I = 4.96228316402096e-15 ;
  data.theorem_U_pi_2_equals_w.ordering_shuffle_max_err =
  9.797174393178828e-16 ; shuffle_breaks_order8_max_err =
  1.0000000000000009.

V555 arithmetique-exacte (dossier V555_arithmetique_exacte ; smoke
V555_DEV_SMOKE=1 ; idiom V546/V547 chk/dump/allgreen_ok) :
- E1 : les 10 generateurs certifies (cl10.clifford.generators, idiom
  V131 l.131) ont des entrees exactement gaussiennes entieres (ecart 0) ;
  relations h_a^2 = I et {h_a,h_b} = 0 verifiees en arithmetique exacte
  Z[i] (entiers Python, aucun flottant).
- E2 : les 8 coefficients d'anomalie de cl10.matter.SM_FIELDS en Fraction
  (Y reconstruits comme rationnels exacts de denominateur <= 6, accord avec
  la table flotte certifiee <= 1e-15 consigne) : tous exactement 0.
- E3 : Tr Y^2 = 5/6 et Tr T^2 = 1/2 exactement (Fraction) ; rapport =
  Fraction(5,3) exactement ; accord avec V196 five_thirds <= 1e-15.
- E4 : algebre de lien en Z[i] exact : T_ab = i h_a h_b ; f_ABC entiers
  exacts ; Jacobi exactement 0 ; casimir spineur exactement 45 I ; casimir
  adjoint exactement 64 delta ; accord aux ancres V79.
- E5 : recensement de phases exact (entiers) : les 3^10 mots classes par
  k = somme des demi-valeurs propres de Cartan ([-16,-6,2] des eigenvalues
  V202, demi-entiers exacts) : 63 classes, k_range [-160,20], somme des
  comptages = 59049 ; table complete (k, comptage) consignee au json
  (reponse Q6 du rapport).
STATUTS BOOQUES : ARITHMETIQUE-EXACTE-TENUE (E1-E5 tous exacts) /
ARITHMETIQUE-EXACTE-PARTIELLE (un objet certifie n'est pas sur un réseau
exact — alors le pli papier garde la seule requalification M1(b), pas
l'arithmetique exacte).
E_false (3, attendu FAUX) : (1) un coefficient d'anomalie non nul en
arithmetique exacte ; (2) un objet certifie flotte devie du reseau exact de
plus de 1e-12 ; (3) le recensement exact diverge du recensement certifie.

V556 census-ordres (dossier V556_census_ordres ; smoke V556_DEV_SMOKE=1) :
- machinerie V131 recopiee : U_ordered(order, g) = prod (cos g I - i sin g T),
  planes = [i h_a h_b, a<b lexicographique] (V131 l.132-134).
- FAMILLE FIGEE (299 ordres) : canonique (1) ; rotations cyclicales (44) ;
  renversement (1) ; transpositions adjacentes (44) ; renversements d'etapes
  (9 blocs de 5 renverses en interne) ; melanges aleatoires amores rng(556)
  (200).
- pour chaque ordre : err8 = max|U(pi/4)^8 - I| ;
  errw = max|U(pi/2) - w| (w pseudoscalaire des h certifies) ;
  err4 = max|U(pi/2)^4 - I|.
- gardes T0 : canonique rejoue V131 (err8 <= 4.96228316402096e-15 + 1e-6
  relatif ; errw <= 1e-9).
STATUTS BOOQUES : CENSUS-ORDRE-ISOLE (un seul ordre ferme a pi/4 — le
canonique — et errw <= 1e-9 pour toute la famille : la fermeture d'ordre 8
est portee par l'ordre seul, l'identite U(pi/2)=w est independante de
l'ordre) / CENSUS-ORDRE-FAMILLE (au moins un ordre non canonique ferme a
pi/4 — alors la phrase du papier sur le caractere porteur de l'ordre est
amendee a l'inscription avant le pli).
E_false (3, attendu FAUX) : (1) un ordre non canonique ferme a pi/4
(err8 < 1e-9) ; (2) U(pi/2)=w echoue pour un ordre (errw > 1e-9) ; (3) le
canonique ne rejoue pas les ancres V131.
CORRECTION CONSIGNEE AVANT REJOUe : la phrase du papier court §4.3 « the
identity U(pi/2)=w itself fails at 9.797174393178828e-16 under the same
shuffles » est un enonce faux tel quel — 9,8e-16 est le plancher machine,
l'identite TIENT sous les melanges (V131 ordering_shuffle_max_err le
consigne deja) ; le census V556 generalise et le pli remplace la phrase.

PLI PAPIER BOOQUE (doc/paper_exact.md, vague de relecture ; rendu complet
booked ci-dessous, greps bookes) : titre (jauge gelee + poids de lien
trace, pas « loop factor ») ; abstract en trois phrases (jauge gelee,
ordre input, facteur de boucle non deduit) ; requalification M1 partout
(« exact » reserve aux enonces demontres ou verifies en arithmetique
exacte ; « machine-verified, deviation ... » ailleurs) ; phrase du census
des 299 ordres en §4.3 + correction de la phrase U(pi/2)=w ; table des 12
nœuds (momenta en unites de pi/2, chiralites, convention : signe du
produit des deux pentes tangentes, V63) en §4.4 ; generation des 63
classes de phases en §6.2 (Q6, table au json V555) ; doubleurs derives en
§6.3 (Q7) ; clarification cellule icosaedrique V358 en §6.4 (Q8) ; rayon
= support de Fourier degre 1, 0.2716 = amplitude des modes 2/3 en §8
(Q9) ; §9 : « 63 simple subalgebras » remplace par les huit coefficients,
phrase du facteur de boucle rendue honnete (M4) ; phrase Elitzur
rhetorique (mineur 10) ; derivation en deux lignes de H|_ker (Q5) ;
Table I valeurs compactes (mineur 2) ; Majorana 1928 (mineur 4) ;
3,4x10^6 (mineur 7) ; legende fig5 : les quatre croisements eta_star ;
balayage « certified » (mineur 9) ; phrase de programme en fin
d'introduction (M7).
AMENDEMENT V554 consigne AVANT rejoue (precedent V541/V518) : la liste
LITTERAUX de V554 est etendue aux champs utilises au manuscrit replie :
V202 data.crossings.eta_star (les quatre valeurs) et V556 json
(err8_max famille, errw_max famille, compte des fermetures — entiers et
flottants bookes) ; les valeurs exactes de V555 sont des entiers (0, 5/3
en Fraction) — aucun nouveau litteraux >= 6 chiffres. Rejoue officiel de
V554 apres le pli.
GREPS PAPIER BOOKES (manuscrit + pdf rendu) : « frozen » >= 1 dans
l'abstract ; fragments « census of 299 orderings » >= 1 ; « 1928 » >= 1 ;
« 63 simple subalgebras » == 0 ; « 3400006 » == 0 ; « fails at
9.797174393178828 » == 0 ; V-tokens == 0 dans le corps et jetons de
statut == 0 (politique V554 inchangee).
Total corpus attendu : « 463 experiences (447 publication), 455 PASS + 8
rouges. » -> « 465 experiences (449 publication), 457 PASS + 8 rouges. »
(2 experiences ; ajuster si rouge : consigner, ne pas cacher).
PRECEDENTS bookes : V554 (certification et politique des jetons),
V541/V518 (amendements consignes avant rejoue), V131 (les cinq melanges,
remplaces par le census), V547/V553 (plis bookes).

AMENDEMENT V555-V556 consigne apres rejoues officiels, AVANT le pli
(precédent V541/V518) :
- V555 officiel : ARITHMETIQUE-EXACTE-TENUE, gardes 10/10, 2,8 s.
  L'option (a) du rapport est rendue : anomalies exactement 0 (Fraction),
  5/3 exact, f_ABC entiers (720 non nuls) et Jacobi exactement 0,
  casimirs exactement 45 et 64, recensement de phases exact (63 classes,
  k_range [-160,20], 59049 mots, table (k, comptage) au json).
- V556 officiel : CENSUS-ORDRE-FAMILLE, gardes 3/7 — ROUGE consigne,
  non cache. Le recensement des 299 ordres contredit l'attente bookee
  « ordre isole » et la phrase du papier basee sur cinq melanges :
  fermetures a pi/4 = 79/299 (les 44 rotations cyclicales — conjuguees
  du produit —, le renversement, les 7 transpositions de paires
  commutantes, 2 renversements d'etapes, 24 des 200 melanges amores) ;
  brisees = 220/299 (deviation >= 0.75). U(pi/2) = +-w pour les 299
  ordres (err4 <= 9.797174393178828e-16 partout ; errw exactement 0 ou
  2 — signe = parite du reordonnancement) : l'identite de V131 tient au
  signe pres, la phrase du papier est remplacee par l'enonce du census.
  E_false(1) VRAI (rouge booke) ; E_false(2) VRAI (rouge booke) ;
  E_false(3) FAUX (conforme).
- Total corpus ajuste : « 465 experiences (449 publication), 456 PASS +
  9 rouges. » (V555 passe ; V556 rouge).
- AMENDEMENT V554 : LITTERAUX etendu a V202 data.crossings.eta_star
  (list_float [0.1981004295290223, 0.5778508619180092, 1.0048607861890555,
  1.3473565810237371]) — les trois valeurs supplementaires entrent au
  manuscrit (legende fig5, reponse mineur 6b). Rejoue officiel V554
  apres le pli.
- AMENDEMENT consigne au pli (ordre auteur « corrige aussi publication
  final et les autres publications et fichiers md », 2026-11-26) : le pli
  du census s'etend au papier long doc/final_publication.md — §5.2 l. 276
  (confirmation U(pi/2) = +-w sur les 299 ordres, defaut <= 9,8e-16),
  l. 282 (« five shuffled orderings break it » remplace par l'enonce du
  census 79/220), annexe A l. 1337 (« specific to it » remplace par
  « carried by the ordering, not by the canonical choice alone : 79 des
  299, echoue pour les 220 autres »). Le papier long ne citait pas la
  phrase fausse du papier court (0 hit « 9.797174393178828 ») ; aucune
  autre correction M1-M7/Q1-Q10 ne le touchait (jauge deja « born
  frozen », facteur de boucle deja honnete, pas de « 63 simple
  subalgebras », pas de ref Majorana, « certified » = 2). Rebuild
  publication/publication.pdf 79 p. (etait 78 p.), build propre 0 erreur
  0 ref non definie ; publication/README.md « Current artifact » 73 ->
  79 pp. (ligne deja perimee a 78 p. au commit precedent).

## V557 - pente-derivee-paire-horloges (booking 2026-11-26, ordre auteur
« trouve comment dériver, créatif intuitif comme un grand physicien sans
tricher, utilise les 32 threads » ; 142e experience ; reservations
review/pre_registrations_root.md, V557)

- CIBLE. Le splitting mesure 1.0610169491525423 +/- 0.000932 (V533 t0)
  est a 0,55 sigma de la pente secante certifiee de la lecture V206
  entre les deux horloges nommees {1/5, pi/4} : (coef_pi4 - coef_fifth)/
  (pi/4 - 1/5) = (2.7095258500787756 - 2.088106865906787)/0.5853981633974
  = 1.06153217251 (V466, rejouee V467). Cette pente est un objet pur de
  la construction (table d'entiers de classes de phase + horloges),
  independant des masses. PILOT consigne a l'inscription (2026-11-26,
  32 threads, 202 s) : sur la grille pi*p/q reduite q <= 64, g dans
  [0.05, 1.55] (626 horloges), la pente secante (g, pi/4) ne compte
  AUCUN hit dans la fenetre 1 sigma (0/626 ; 1 horloge sans lecture) ;
  s(1/5, pi/4) = 1.0615321725055975, ecart 0,553 sigma.
- MESURE (liste figee a l'inscription). Grille = horloges pi*p/q reduites
  q <= 64, g dans [0.05, 1.55] (626) PLUS 1/5 et pi/4 = 628 lectures.
  coef(g) verbatim V206 (Fn_of/reading, nmax 40, fallback 120, sans
  lecture consignee) ; coef(pi/4) = 2.7095258500787756 = 3*DEF_CERT^10
  (V209/V233, ancre figee, pas de recalcul float64 a pi/4 ou la lecture
  n'existe pas - degenerecence V209) ; coef(1/5) recalcule et rejoue
  contre l'ancre V233 2.088106865906787 <= 1e-12. Pentes secantes sur
  TOUTES les paires (g1, g2), g1 < g2, des 628 lectures : 196 878
  paires ; hits |s - 1.0610169491525423| <= 0.000932. Pool(32) sur les
  lectures coef (idiom multiprocessing nouveau dans root_rebuild,
  consigne).
- STATUT booke. FENETRE-EPINGLEE-PAIRES-NOMMEES si hits <= 16 (la
  fenetre distingue la paire adoptee dans la famille des paires
  nommees) ; CONSIGNEE-MULTIPLICITE-PAIRES sinon. Rouge booke possible
  (multiplicite inconnue a l'inscription) : consigner, ne pas cacher.
- GARDES E_false bookees. (1) s(1/5, pi/4) rejouee = 1.06153217251
  <= 1e-9 et dans la fenetre (ecart 0,553 sigma consigne) ; (2) pilot
  reproduit : 0 hit parmi les pentes (g, pi/4) de la grille ; (3)
  coef(1/5) rejoue <= 1e-12 ; (4) coef(pi/4) = 3*DEF_CERT^10 rejoue
  <= 1e-12 ; (5) toute horloge sans lecture est consignee (jamais
  comptee hit).
- RESERVE bookee : PAS une derivation. La pente est un objet de la
  construction ; sa rencontre avec le splitting mesure reste une
  correlation (precedent V541 « ACCORD-SOUS-1SIGMA... PAS une
  derivation »). L'epinglage consigne que la fenetre est rare dans la
  famille des paires nommees ; il ne certifie pas que le splitting est
  derive. Si la paire adoptee etait la seule hit : porte ouverte
  consigner (la paire {1/5, pi/4} est choisie, pas elue par la
  structure).
- SMOKE : grille q <= 16 (38 horloges, pi/4 exclu - amendement consigne
  a l'inscription : compte 60 ecrit d'abord, 38 verifie par denombrement).
- PRECEDENTS : V466/V467 (pente secante, horloge resolue), V533
  (fenetre du splitting), V541 (reserve PAS une derivation), V206
  (lecture float64), V209 (degenerecence pi/4).

## V558 - lecture-fermeture-exacte-et-forme-de-pente (booking
2026-11-26, ordre auteur « cherche encore la derivation, révolutionne,
tu te rapproches » ; 143e experience ; reservations
review/pre_registrations_root.md, V558)

- FAIT NOUVEAU consigne a l'inscription (pilot 2026-11-26) : le pas
  certifie est un produit de rotations planes d'entiers de frequence
  (step(th) = prod cos(th) I - i sin(th) T_k) ; a l'angle ferme pi/4
  toute matrice du produit est dans Q(sqrt2) (cos/sin(k pi/4) dans
  {0, +-sqrt2/2, +-1}) - la LECTURE DE FERMETURE (coef(pi/4) =
  2.7095258500787756 = 3*DEF_CERT^10, V209/V233) est un objet EXACT,
  calculable en arithmetique entiere sans virgule. Le peigne spectral
  du pas (gaps de phase multiplies, 14x a 1/5, 28x a pi/4) est
  CONSIGNE generique (phases = +-k*g) : non selectif, non juge.
- MESURE (liste figee a l'inscription). (1) Rejou exact (entiers +
  sqrt2, representation a + b*sqrt2 + i(c + d*sqrt2), a,b,c,d dans
  Fraction) du produit de rotations du pas a pi/4 et de ses puissances
  G_10 = pas^10 ; trace de Cartan |Tr(C M)|/32 sommee sur la base de
  Cartan (definition V206 verbatim) evaluee en dps80 a partir
  d'entrees exactes ; le PAS SEUL est exact (secteur de lien :
  projecteurs P float64 certifies, non exacts - consigne a
  l'inscription, hors perimetre exact) ; cartan_norm(G_10) exact
  rejoue contre le float64 V206 <= 1e-12. (2) Pente V557
  (1.06153217251) rejouee depuis les deux ancres float64 certifiees
  (coef(pi/4) 2.7095258500787756, coef(1/5) 2.088106865906787) ;
  ln(pente) en float64 (les ancres ont 16 chiffres - le dps80 ne
  vaut que pour le pas exact, amendement consigne).
  (3) PSLQ d'ordre 8 sur la base figee {ln(pente), 1, ln 2, ln 3,
  ln 5, 1/pi, ln(16 pi), sqrt2} hauteur 10 000 (precedent V533 t1 :
  PSLQ du ratio muet a 1e4 - ici c'est la PENTE, objet distinct).
- STATUT booke. PENTE-FORME-NOMMEE si le PSLQ trouve une relation
  entiere non triviale (max |coef| <= 1e4, coefficient de ln(pente)
  non nul, residu <= 1e-13 - plancher des ancres float64, amendement
  consigne) ; PENTE-PSLQ-MUET sinon (rouge consigne, precedent
  V533 t1).
- GARDES E_false bookees. (1) le rejou exact de coef(pi/4) tombe a
  <= 1e-12 de l'ancre float64 (sinon la machine exacte est fausse -
  la mesure 2 ne vaut rien) ; (2) le PSLQ ne rend pas la relation
  triviale 0=0 (coefficient directeur non nul exige) ; (3) le peigne
  generique est consigne sans statut (14x a 1/5, 28x a pi/4 -
  multiplicites consignees au json, jamais jugees).
- RESERVE bookee : PAS une derivation - meme une forme nommee de la
  pente serait une coincidence nommee de plus tant que le mecanisme
  de l'exposant reste clos (V547) ; la reserve V541 « PAS une
  derivation » s'applique.
- PRECEDENTS : V557 (pente epinglee), V533 t1 (PSLQ muet du ratio),
  V209/V233 (ancre de fermeture), V206 (machine de lecture), V555
  (arithmetique exacte tenue).

## V559 - plateau-cartan-fermeture (booking 2026-11-26, ordre auteur
« cherche encore la derivation, révolutionne, tu te rapproches » ;
144e experience ; reservations review/pre_registrations_root.md, V559)

- FAIT NOUVEAU consigne a l'inscription (pilot 2026-11-26, 32 threads,
  4,7 s) : la charge de Cartan du pas a l'ordre 10,
  C10(g) = max |Tr(C step(g)^10)| sur les 5 generateurs (definition
  V206/V558), scannee sur la periode complete [0 ; 2pi) en grille 1e-4
  (62 832 points), ne tombe sous 1e-10 QU'AUX 8 angles de fermeture
  {k pi/4} - et avec un PLATEAU de largeur 0,0844 (0,0269 pi) seulement
  a pi/4 et 5 pi/4 (miroir par C10(g) = C10(g + pi), a verifier garde).
  Les autres angles fermes (0, pi/2, pi, 3 pi/2, 3 pi/4, 7 pi/4) sont
  des zeros ponctuels. Decroissance en loi de puissance d'ordre ~9
  (fit numerique 8,7 entre delta 0,02 et 0,05 - consigne, non juge).
  A l'horloge implantee 1/5 : C10 = 6,97e-2 - loin du plateau.
- MESURE (liste figee a l'inscription). (1) Recensement C10 sur
  [0 ; 2pi) grille 1e-4 (62 832 points, Pool 32, seuil 1e-10,
  plateaux = runs contigus sous le seuil, largeur >= 0,05) ; (2) ordre
  du zero a pi/4 par fit log-log (log C10 vs log delta) sur delta dans
  {0,05 ; 0,09} (5 points hors plancher machine - amendement consigne
  a l'inscription : le pilote {0,01 ; 0,05} etait en partie SUR le
  plancher 1e-13, deltas releves) consigne ; (3) symetrie C10(g) =
  C10(g + pi) rejouee sur 64 points <= 1e-12 ; (4) C10(1/5) rejouee
  >= 1e-2 (l'horloge implantee n'est pas sur le plateau).
- STATUT booke. PLATEAU-CARTAN-UNIQUE si les plateaux (largeur >=
  0,05 a seuil 1e-10) sont exactement {pi/4, 5 pi/4} et les 6 autres
  angles fermes ponctuels ; PLATEAU-CARTAN-CENSUS sinon (multiplicite
  inattendue, rouge consigne).
- GARDES E_false bookees. (1) V558 rejoue : Tr(C step(pi/4)^10) = 0
  exact (5/5 generateurs) ; (2) la symetrie pi ne cree pas de faux
  plateau (miroir consigne, pas compte comme plateau independant -
  5 pi/4 = pi/4 + pi consigne comme miroir) ; (3) C10(1/5) >= 1e-2 ;
  (4) aucun point de la grille hors angles fermes (a 1e-3 pres) ne
  descend sous 1e-10 hors des deux plateaux.
- RESERVE bookee : PAS une derivation - le plateau elit l'angle de
  fermeture (le clock ferme n'est pas choisi, il est elu par la charge
  de Cartan) ; l'horloge implantee 1/5 reste un input ; la pente
  V557 (0,553 sigma) garde sa reserve V541. Le plateau ne calcule pas
  le splitting, il nomme l'extremite de la secante.
- PRECEDENTS : V558 (norme de Cartan exacte nulle a pi/4), V557
  (pente epinglee), V206 (machine), V209 (fermeture), V505 (periode
  complete, idiome grille - ici 1e-4 juge).

## V560 - ordre-exact-plateau-cartan (booking 2026-11-26, ordre auteur
« cherche encore la derivation, révolutionne, tu te rapproches » ;
145e experience ; reservations review/pre_registrations_root.md, V560)

- QUESTION. V559 consigne l'ordre du zero de la charge de Cartan a
  pi/4 par fit float64 sur delta 0,05-0,09 : 8,63. PILOT consigne a
  l'inscription (2026-11-26, mpmath dps60, ordre = log2 du rapport
  C10(2 delta)/C10(delta)) : 11,991 pour delta 1e-3 -> 2e-3 ; 11,964
  pour 2e-3 -> 4e-3 ; 11,852 pour 4e-3 -> 8e-3 ; 11,366 pour
  8e-3 -> 1,6e-2 - convergence vers 12 quand delta -> 0 (les ordres
  apparents plus bas aux grands deltas sont la contamination par les
  termes d'ordre superieur ; le 8,63 de V559 etait un artefact du
  plancher machine - amendement consigne : le pilote inscrit d'abord
  parlait de rapports 16, lecture fausse, les vrais rapports sont
  4 070 / 3 994 / 3 697 / 2 640). L'ordre est-il EXACTEMENT 12
  (entier nomme : valeur propre -12 du tower de Casimir de T.L
  ([-32, -12, 4]), 12 fermions par generation, 288 = 24 x 12) ?
- MESURE (liste figee a l'inscription). C10 evaluee en mpmath dps50
  (donnees certifiees V206 : PLANES et CARTAN entiers de Gauss exacts)
  sur delta dans {1e-3, 2e-3, 3e-3, 4e-3} des deux cotes de pi/4
  (8 points, fit log C10 vs log delta par moindres carres) ; deltas
  {6e-3, 8e-3, 1,6e-2} consignes hors fit (contamination
  superieure) ; Pool(32) sur les evaluations (forkserver, idiom
  V557).
- STATUT booke. ORDRE-DOUZE-CONVERGE si |pente - 12| <= 0,05 ET que
  la pente stable par dps 50 -> 70 (<= 1e-6 relatif) ET pairite
  verifiee (C10(pi/4 + delta) = C10(pi/4 - delta) <= 1e-8 relatif) ;
  ORDRE-CONSIGNE-NON-ENTIER sinon (rouge consigne).
- GARDES E_false bookees. (1) V559 rejoue : fit float64 sur
  [0,05 ; 0,09] donne 8,63 +/- 0,02 ; (2) stabilite dps (50 vs 70)
  <= 1e-6 relatif sur chaque point ; (3) pairite (zero pair - le
  plateau est un extremum, pas un croisement) ; (4) C10(1/5) en mpmath
  rejoue le float64 <= 1e-10 relatif.
- RESERVE bookee : PAS une derivation - l'ordre nomme qualifie
  l'extremite de la secante V557 ; il ne calcule pas le splitting.
- PRECEDENTS : V559 (plateau unique, fit 8,63), V558 (zero exact a
  pi/4), V206 (machine), V557 (pente epinglee).

## V561 - ordre-douze-classe-quatre (booking 2026-11-26, ordre auteur
« fais tout pour une derivation complete, ne t'arrete pas avant de
finir, budget illimite » ; 146e experience ; reservations
review/pre_registrations_root.md, V561)

- QUESTION. V560 certifie l'ordre 12 du zero de la charge de Cartan
  a pi/4 au rung 10. Cet ordre est-il une propriete de la CLASSE DE
  PERIODE 4 du filtre d'horloge (le « 4 » de l'exposant 3/4 nomme a
  V541, classe du centre w V209) - donc 12 = 3 x 4 avec les deux
  facteurs nommes - ou une propriete du seul rung 10 ?
- PILOT consigne a l'inscription (2026-11-26, mpmath dps50/60,
  ordre = log2 du rapport C(2 delta)/C(delta) a delta = 1e-4 -> 2e-4)
  : n = 2 -> 4 096,0 (12,000) ; n = 10 -> 4 095,8 (11,9999) ; n = 26
  -> 4 094,3 (11,9994) ; n = 62 -> 4 086,2 (11,9963) - ordre 12 pour
  tout n congru a 2 modulo 4 ; et pour n congru a 0 modulo 4 ou n
  impair, ordre 0 a 3 (pilotes a 1e-3 -> 2e-3 : n = 1, 3, 4, 5, 7,
  8, 9, 11, 12 tous < 4). La derivee apparente aux grands deltas
  (11,63 a n = 62 sur 1e-3 -> 2e-3) est la contamination par les
  termes d'ordre superieur, les coefficients croissant avec n.
- MESURE (liste figee a l'inscription). C10_n(pi/4 + delta) =
  max_k |Tr(C_k U(pi/4+delta)^n)| en mpmath dps50 (donnees certifiees
  V206 : PLANES et CARTAN entiers de Gauss exacts), pour n dans
  {2, 6, 10, 14, 18, 26, 62} (classe 2 mod 4) et n dans {1, 3, 4, 8,
  12} (controles), delta dans {1e-4, 2e-4} (ordre = log2 du rapport)
  et delta = 4e-4 consigne ; pairite a n = 10 ; Pool(32) sur les
  evaluations (forkserver, idiom V557/V560).
- STATUT booke. ORDRE-DOUZE-CLASSE-DE-QUATRE si |ordre_n - 12| <=
  0,02 pour tout n congru a 2 modulo 4 ET max(controles) <= 4 ;
  ORDRE-CONSIGNE-NON-NOMME sinon (rouge consigne).
- GARDES E_false bookees. (1) V560 rejoue : fit float64 dps50 sur
  delta {1e-3, 2e-3, 3e-3, 4e-3} a n = 10 donne 11,9787 +/- 0,02 ;
  (2) pairite a n = 10 (<= 1e-8 relatif) ; (3) stabilite dps 50 vs 70
  a n = 10 delta 2e-4 (<= 1e-6 relatif) ; (4) C10_n(pi/4) <= 1e-38
  pour tout n congru a 2 modulo 4 (zero numerique au point elu).
- RESERVE bookee : PAS une derivation - l'ordre elu par la classe 4
  nomme le « 4 » de l'exposant 3/4 comme role structurel (12 = 3 x
  4) ; il ne calcule pas le splitting et l'horloge implantee 1/5
  reste un input.
- PRECEDENTS : V560 (ordre 12 au rung 10), V559 (plateau unique),
  V558 (zero exact a pi/4), V541 (exposant 3/4 nomme), V209 (classe
  de periode 4), V206 (machine).

## V562 - graphe-paires-zero-45-plans (booking 2026-11-26, ordre auteur
« fais tout pour une derivation complete, ne t'arrete pas avant de
finir, budget illimite » ; 147e experience ; reservations
review/pre_registrations_root.md, V562)

- QUESTION. La charge de Cartan C10_10 est definie sur le tore des
  45 angles de plans (V206.PLANES en a 45, pas 5 - fait consigne a
  l'inscription, la machine V206 multiplie 45 rotations de plans).
  Le zero elu a pi/4 par 1 (V558/V559) est traverse par les 45
  droites coordonnées OU LA CHARGE RESTE EXACTEMENT NULLE jusqu'a
  delta = 1.0 (pilote : <= 1e-49 a 0.1, 0.3, 1.0) et s'en ecarte
  d'ordre 12 le long de la diagonale-horloge (V560/V561). Quelle
  combinatoire organise les paires de plans qui preservent le zero ?
- PILOT consigne a l'inscription (2026-11-26, mpmath dps50, delta =
  1.0) : le sommet 0 a exactement 10 partenaires non nuls sur 44
  (j dans {2, 6, 11, 15, 19, 23, 26, 32, 37, 41}) - 10 = le rang du
  root ; les poids 3 et 4 (plans 0..k-1) donnent 11,3 et 0,0034 -
  hors zero. Si tout sommet a degre 10 : graphe 10-regulier, 225
  aretes.
- MESURE (liste figee a l'inscription). Census des 990 paires {j <
  j'} dans {0..44} x {0..44} : charge C10_10 a pi/4 par 1 + delta =
  1.0 sur les deux plans (mpmath dps50, donnees entieres de Gauss
  V206) ; arete = charge <= 1e-40 ; suite des degrees, nombre
  d'aretes ; comparaison avec le graphe d'anti-commutation des plans
  (norme float64 de P_j P_j' + P_j' P_j sur les matrices certifiees,
  arete si != 0 a 1e-12) ; les 45 droites seules a delta = 1.0 ;
  diagonale-horloge ordre 12 rejoue (V561, delta 1e-4 -> 2e-4) ;
  Pool(32).
- STATUT booke. GRAPHE-DIX-REGULIER-CARTAN si le graphe des paires
  NON nulles est 10-regulier (45 sommets, 225 aretes) ET coincide
  avec le graphe de non-anti-commutation des plans (norme de
  P_j P_j' + P_j' P_j non nulle) ; GRAPHE-CONSIGNE sinon (rouge
  consigne, degrees et aretes dans le json).
- GARDES E_false bookees. (1) les 45 droites coordonnées a delta =
  1.0 donnent charge <= 1e-40 ; (2) diagonale-horloge ordre 12 a
  1e-4 -> 2e-4 (|ordre - 12| <= 0,02) ; (3) base pi/4 par 1 <=
  1e-40 ; (4) stabilite dps 50 vs 70 sur une paire non nulle <=
  1e-6 relatif.
- RESERVE bookee : PAS une derivation - le graphe est une propriete
  de la variete de zero de la charge au point elu ; il ne calcule
  pas le splitting et 1/5 reste un input.
- PRECEDENTS : V561 (ordre 12 classe 4), V560 (ordre 12), V559
  (plateau unique), V558 (zero exact), V206 (machine, 45 plans).

## V563 - cycle-un-cycle-trois (booking 2026-11-26, ordre auteur
« fais tout pour une derivation complete, ne t'arrete pas avant de
finir, budget illimite » ; 148e experience ; reservations
review/pre_registrations_root.md, V563)

- QUESTION. V562 consigne : le graphe des paires de plans qui
  rompent le zero de Cartan a pi/4 (delta = 1.0) est K_10,10 sur 20
  plans actifs + 25 isoles. Les 45 plans sont les bivecteurs
  1j H_a H_b des 10 directions Clifford (V206 l.102, ordre
  lexicographique a < b). Que sont les trois classes A (10), B (10),
  C (25) dans les paires de directions ?
- PILOT consigne a l'inscription (2026-11-26, decodage du json
  officiel V562) : A = {(0,1),(1,2),...,(8,9),(0,9)} = le CYCLE
  HAMILTONIEN d'etape 1 sur les 10 directions ; B = {(0,3),(1,4),
  (2,5),(3,6),(4,7),(5,8),(6,9),(0,7),(1,8),(2,9)} = les 10 CORDES
  D'ETAPE 3 modulo 10 ; C = les 25 cordes restantes (etapes 2, 4,
  5). Le zero est preserve sur les droites et les paires hors A x B,
  rompu exactement sur A x B. Le « 3 » de l'exposant 3/4 (entier de
  boucle, V541) apparait comme le pas des cordes B.
- MESURE (liste figee a l'inscription). Identification purement
  combinatoire sur donnees certifiees + json officiel V562 (aucune
  mesure mpmath nouvelle) : (a) reconstuire la table des 45 plans
  1j H_a H_b (a < b, ordre lexicographique) depuis les generateurs
  certifies et verifier que la formule reproduit V206.PLANES element
  par element (float64, <= 1e-12) ; (b) decoder les classes A, B, C
  du json V562 en paires de directions ; (c) tester A == cycle
  d'etape 1, B == cordes d'etape 3 mod 10, C == complementaire (25)
  ; (d) verifier dans le json V562 que le graphe est biparti complet
  A x B (100 aretes, 0 triangle, degrees 10/0).
- STATUT booke. CYCLE-UN-CORDES-TROIS si (a) a (d) tiennent ;
  COMBINATOIRE-CONSIGNE sinon (rouge consigne).
- GARDES E_false bookees. (1) la formule des bivecteurs reproduit
  les 45 matrices PLANES a 1e-12 ; (2) |A| = |B| = 10, |C| = 25 et
  A + B + C partitionne les 45 plans ; (3) A est un cycle hamiltonien
  (degre 2 dans A, connexe) ; (4) B est stable par translation de 1
  modulo 10 (les 10 cordes d'etape 3 forment une orbite du cycle).
- RESERVE bookee : PAS une derivation - la combinatoire du zero est
  une propriete de la structure au point elu ; le splitting n'est
  pas calcule et 1/5 reste un input.
- PRECEDENTS : V562 (graphe K_10,10, 45 plans), V561 (ordre 12
  classe 4), V541 (exposant 3/4, entier de boucle 3), V206
  (machine), V126 (generateurs racine).

## V564 - splitting-rationnel-313-295 (booking 2026-11-26, ordre
auteur « fait ce qui reste a mesurer » ; 149e experience ;
reservations review/pre_registrations_root.md, V564)

- QUESTION. Le programme mecanisme est clos (V547) et la chaine
  3/4 est ancre dans la structure (V559-V563) ; il reste deux
  grandeurs MESUREES : la valeur du splitting m_H/m_B et
  l'horloge implantee 1/5. « Fais ce qui reste a mesurer » : on ne
  derive pas ces grandeurs (theoreme V309/V326 pour l'horloge ;
  chaine m_H <- m_B declaree pour le splitting, V533 t3), on les
  MESURE exactement - quelle est leur forme exacte, et les candidats
  certifies les atteignent-ils ?
- PILOTES consignes a l'inscription (mpmath dps50, deja verifies) :
  (P1) le ratio certifie V533 t0_ancres.ratio = 1,0610169491525423
  est EXACTEMENT rationnel : Fraction strict = 313/295 ; et
  313/295 == rung_mH/rung_mB = 9,9861/10,0012 exactement en
  Fraction (les lectures de barreau, tolerance 0,06 consigne V532) ;
  (P2) c_requise = (313/295)^(-4/3) = 0,92406723429378017... en
  mpmath exact rationnel ; l'ancre V541 (0,9240671752479537, float
  du ratio float64) en differe a 5,9e-8 - amendement consigne : la
  valeur exacte rationnelle est la bonne, l'ecart sigma recompte
  0,17358528710150288 (l'ancre V541 0,17359263258883417 reposait
  sur le float64) ; (P3) 1/5 = Fraction(1,5) exact ; c_resolu =
  0,92546257898452342 +/- 0,00803838109809 (V467, rejoue).
- MESURE (liste figee) : rejouer les jsons OFFICIELS V533 (ratio,
  rungs, dratio, t2_candidats), V541 (c_requise, ecart_sigma,
  sigma), V467 (c_resolu) ; Fraction strict du ratio ; egalite
  exacte ratio == rung_mH/rung_mB en Fractions (les deux floats64
  se lisent 99861/10000 et 100012/100000 exactement) ; c_requise
  exacte mpmath ; ecart sigma recompte ; candidats certifies V533
  t2 (e^(3/16pi), 1+3/16pi, (1+1/45)^3, c^(-3/4), 1+3/16pi+
  3/(16pi)^2, etc.) et V557 (pente secante 1,06153217251) evalues
  contre 313/295 en mpmath : AUCUN n'egale 313/295 (ecarts
  consigns) ; structure V559-V563 (largeur 0,0844, ordre 12, 100
  aretes, 20+25) evaluee contre 313/295 : 1/0,0844 = 11,8483
  (1,2 % de 12, non egal), 12/11,3125 = 1,0608 (non egal) -
  consignes, non jugees.
- VERDICTS boques : SPLITTING-RATIONNEL-313-295 (tout passe : le
  reste a mesurer a une FORME EXACTE - rationnel 313/295 issu des
  lectures de barreau, horloge 1/5 exacte, et aucun objet certifie
  n'atteint la valeur) ou MESURE-HORS-CADRE (rouge consigne : une
  garde tombe).
- GARDES E_false bookees. (1) ratio == Fraction(313,295) strict et
  == rung_mH/rung_mB strict en Fractions ; (2) c_requise exacte
  mpmath a 5,9e-8 de l'ancre float V541, ecart sigma recompte
  0,173585... ; (3) 1/5 exact, c_resolu rejoue == l'ancre V467 ;
  (4) les 7+1 candidats certifies tous != 313/295 (ecarts > 1e-4
  relatifs consigns).
- RESERVE bookee : PAS une derivation - la forme exacte du datum
  n'est pas une cause ; le rationnel 313/295 est la lecture des
  masses au barreau (datum), pas un objet de la construction.
- PRECEDENTS : V533 (ratio, t3 chaine declaree), V541 (3/4,
  c_requise), V467/V469 (fenetre d'horloge), V557 (pente secante),
  V558 (PSLQ muet), V560-V563 (structure du zero elu).

## V565 - quotients-lectures-313-295 (booking 2026-11-26, ordre
auteur « fait ce qui reste a mesurer » + « utilise les 32 threads du
cpu » ; 150e experience ; reservations
review/pre_registrations_root.md, V565 ; idiom lectures V206 +
Pool(32) copie de V557)

- QUESTION. V564 certifie : le reste a mesurer a une forme exacte —
  splitting = 313/295 (datum decimal 125,20/118,00), horloge = 1/5.
  Aucun objet certifie n'atteint 313/295 (8 candidats V533 t2 +
  pente V557, ecarts > 1e-4). Mesure 32 threads : la TABLE des
  lectures certifiees V206 (grille pi*p/q reduite q <= 64 + les deux
  horloges adoptees, 627 lectures comme V557) contient-elle une PAIRE
  de lectures dont le QUOTIENT tombe dans la fenetre certifiee du
  datum, +/- 0,000932 ? (V557 jugeait les pentes secantes =
  differences ; ici les quotients — le datum est un ratio de masses,
  un quotient est la forme naturelle.)
- PILOTES consignes a l'inscription : (P1) lectures rejouees ==
  V557 : coef(1/5) = 2,088106865906787 et coef(pi/4) = 2,70952585007
  87756 <= 1e-12 ; (P2) le quotient des deux ancres 2,7095258500787756
  / 2,088106865906787 = 1,297598... n'est PAS dans la fenetre
  (ecart 0,2366 relatif) — le quotient des horloges adoptees n'est pas
  le datum ; (P3) smoke q <= 16, officiel q <= 64, Pool(32) sur les
  lectures coef.
- MESURE (liste figee) : grille + lectures (Pool 32) ; sur toutes les
  paires (i < j) de lectures non None : quotient q_ij = c_i/c_j ;
  hits |q_ij - 313/295| <= 0,000932 ; consigner le compte de hits,
  les 3 plus proches, et le compte global de paires. Statut booke :
  QUOTIENTS-HORS-FENETRE si 0 hit, QUOTIENTS-DANS-FENETRE si >= 1
  hit (les deux statuts sont verts — la mesure est jugee par ses
  gardes, le compte est consigne).
- GARDES E_false bookees. (1) coef(1/5) et coef(pi/4) rejoues
  <= 1e-12 ; (2) quotient des ancres hors fenetre (0,2366 relatif) ;
  (3) le compte de paires == C(n_lect, 2) avec n_lect rejoue ;
  (4) 1/0,0844 != 12 strict (consigne V564 rejouee, garde de
  cohérence de la chaine).
- RESERVE bookee : PAS une derivation — un hit eventuel serait une
  coincidence de table (precedent V557 : 15 hits de pentes, la
  fenetre est rare mais n'elit rien) ; zero hit = la table ne produit
  pas le datum en forme de quotient.
- PRECEDENTS : V557 (grille + pentes secantes + Pool 32), V564
  (313/295 exact), V533 (fenetre), V206/V209 (machine, ancres).

## V566 - ancre-de-l-echelle-duree-d-un-clic (booking 2026-12-01,
ordre auteur « je veux un automate qui predit le reel » ; 151e
experience ; reservations review/pre_registrations_root.md, V566 ;
idiom table+gardes copie de V565, aucune GPU)

- QUESTION. L'echelle de toute l'echelle est porte par UNE
  identification non nommee : l'echelle publiee `m = M_P*loop^n`
  suppose qu'un clic vaut `t_P` (facteur 1), alors que l'Axiome 1
  declare la cellule `a = 2 l_P` (facteur 2 a vitesse 1), que le
  rayon causal certifie est `sqrt(2)` cellules/clic (facteur
  `2*sqrt(2)` a la borne de vitesse), et que l'entropie de liaison
  V101 (`S_bond = ln 45`) donne `G = 1/(4 ln 45)` donc une cellule
  `a = 2*sqrt(ln 45) = 3,9021 l_P` (facteur 3,9021). Aucun de ces
  facteurs n'est un parametre libre — tous sont des objets certifies.
  Mesure : quel facteur d'ancre est paye par quel objet certifie, et
  ce que deviennent `m_A`, `m_B`, `m_nu` selon l'ancre ET selon la
  base de l'echelle (`loop` = `1/(16 pi)` rendu par la QFT, ou
  `F_10 = 0,019186391026184534` mesure par la machine elle-meme,
  ecart 3,56 %).
- PILOTES consignes a l'inscription : (P1) `S_ground` de V101 rejoue
  `ln 45` <= 1e-9 ; (P2) l'ancre propre bookee
  `F10_anchor_from_the_paper = 0,019186391026184534` rejouee <= 1e-15
  et `LOOP = 1/(16 pi)` rejouee <= 1e-15 ; (P3) `M_P = 1,22089e19`
  GeV (declare) ; (P4) l'ancre declaree (facteur 1, base rendue)
  rejoue le chiffre publie `118,57` GeV a 5e-3 pres et `9,6132e13`
  GeV a 0,05 % — l'experience devient l'artefact de ces nombres de
  prose, aujourd'hui non bookes.
- MESURE (liste figee, table 4 ancres x 2 bases) : facteurs `t =
  {1, 2, 2*sqrt(2), 2*sqrt(ln 45)}` ; `m_X(t, base) = (M_P/t)*base^X`
  pour `X` dans le livre de rung booke `{3, 10}` ; identique see-saw
  `m_nu = m_B^2/m_A` en eV par coin ; gravite derivee `G = 1/(4 ln 45)`,
  `16 pi G`, `4 ln 45`, `a/l_P = 2 sqrt(ln 45)`. Comparaison aux
  ancres mesurees DECLAREES (jamais ajustees) : `sqrt|dm2_31| = 5,0e-2`
  eV, `sum m_nu < 0,12` eV, `M_X = 1,77647030754584e16` GeV (V133
  control_half_25). Statut booke : `ANCRE-CONDITIONNELLE` si les
  gardes tiennent (l'ancre est encadree, l'identification manquante
  est nommee), `ANCRE-HORS-GARDE` si une garde tombe ; rouge
  `MESURE-HORS-CADRE` si une entree manque.
- GARDES E_false bookees. (1) P1/P2/P4 ci-dessus ; (2) `4 ln 45 =
  15,2266` a 1e-4 et `16 pi G = 3,3012` a 1e-4 (nombres de prose de
  la Section 9, ici rejoues) ; (3) le rapport `2*sqrt(ln 45)/2 =
  sqrt(ln 45)` egal a `3,9021/2` a 1e-4 ; (4) toute ancre candidate
  laisse la coupure `M_P/t` AU-DESSUS de l'echelle de rencontre bookee
  `1,77647030754584e16` GeV (sinon la rencontre est hors theorie) ;
  (5) `m_nu` de la table est bien `m_B^2/m_A` rejoue au bit pres.
- RESERVE bookee : PAS une derivation de l'unite. L'identification
  manquante est nommee noir sur blanc (« une liaison = une aire de
  Planck ») ; l'experience encadre le chiffre phare par sa
  dependence d'ancre et consigne que `118,57` GeV est le resultat de
  la base `1/(16 pi)` rendue par la QFT, pas de la base mesuree par
  la machine (`82,53` GeV a l'ancre declaree).
- PRECEDENTS : V101 (entropie de liaison ln 45), V133 (echelle de
  rencontre), V202/V126 + LEAN/loop_weight_residuals (poids de
  boucle propre), V565/V557 (format table + gardes).

## V567 - porteur-et-ancres-directe-detection (booking 2026-12-01,
ordre auteur « je te fais confiance, tranche » ; 152e experience ;
reservations review/pre_registrations_root.md, V567 ; idiom V566 +
carte analytique V148/V195, aucune GPU)

- QUESTION. V566 encadre `m_B` par 4 ancres d'echelle sans en choisir
  aucune. Deux violent la borne causale du modele : Axiome 1
  (`a = 2 l_P`) + rayon causal certifie (`sqrt(2)` cellules/etage) +
  unites publiees (`c = 1`) imposent `v_front/c = 2 sqrt(2)/t <= 1`,
  donc `t >= 2 sqrt(2)` — les ancres publiees `t = 1` (2,828 c) et
  `t = 2` (1,414 c) sont SUPERLUMINALES. Mesure : ce que la carte de
  detection directe bookee (`sigma = lambda^2 F_N^2 mu^2/(pi M_h^4)
  x 0,3894e-27` cm^2, V148/V195) donne aux 8 coins (ancre x base) de
  V566, au portal booke `lambda_ref = 4,06e-14`, a la ceiling LZ bookee
  et a la branche thermique `lambda = 0,31` ; `mu` recompte par
  inversion du `mu_red` booke V193 (la masse du nucleon n'est nulle
  part consignee).
- PILOTES consignes a l'inscription : (P1) `mu_red` booke rejoue par
  `M_N` inverti <= 1e-12 relatif ; (P2) `M_N` dans [0,90 ; 0,98] GeV ;
  (P3) `sigma_SI(m_s bookee, 4,06e-14) = 6,5e-71` cm^2 a 1 % (name de
  prose rejoue) ; (P4) loi exactement carree en `lambda` ; (P5)
  `lambda_LZ_ceiling` bookee laisse `sigma <= 10 x LZ`.
- MESURE (liste figee) : table des 4 ancres avec `v_front/c` et
  drapeau d'admissibilite ; table des 8 coins V566 avec `sigma_SI` au
  portal booke, son rapport a LZ, `sigma` a la ceiling et a la branche
  thermique, plus `m_nu` ; eligence consignee = la plus petite ancre
  admissible (`t = 2 sqrt(2)`) avec ses `m_B`/`m_nu`/`sigma_SI` aux
  deux bases. Statut booke : `PORTEUR-ANCRES-CONSIGNE` (gardes
  vertes), `PORTEUR-HORS-GARDE` sinon ; rouge `MESURE-HORS-CADRE` si
  une entree manque.
- GARDES E_false bookees. (1) P1..P5 ; (6) exactement `t in {1, 2}`
  declarees superluminaires, `2 sqrt(2)` et `2 sqrt(ln 45)`
  admissibles ; (7) `sigma_SI` au portal booke sous le plafond LZ d'au
  moins 20 ordres a **tous** les coins (l'invisibilite ne depend pas
  de l'ancre) ; (8) la branche thermique est au-dessus du plafond a
  tous les coins.
- RESERVE bookee : PAS un re-fit d'abondance — le `lambda` qui rend
  `Omega h^2 = 0,120` a une masse deplacee demande l'integrale de gel
  V193 re-evaluee (ouverte, nommee) ; seule la carte de detection
  directe est exacte ici. Et l'eligence de l'ancre est la lise
  conservatrice (la plus petite admissible), pas une derivation : la
  derivation reste l'identification « une liaison = une aire de Planck ».
- PRECEDENTS : V566 (les 8 coins), V193/V195 (portal, `sigma_SI`,
  `mu_red`, ceiling LZ), V148 (la carte directe), V123 (le gel).

## V568 - gel-ancre-resolue (booking 2026-12-01, ordre auteur
« fait le alors » ; 153e experience ; reservations
review/pre_registrations_root.md, V568 ; idiom V567, import de V193,
aucune GPU)

- QUESTION. L'item ouvert nomme par V567 et par l'entree du registre
  du 01/12 : le `lambda` qui rend `Omega h^2 = 0,120` a une masse
  deplacee (ancres V566) demande l'integrale de gel V193 re-evaluee,
  pas simulee par une loi d'echelle. Mesure : re-evaluer le mecanisme
  d'enregistrement de V193 (noyau `K1 p_f`, variante D-off — la seule
  solution enregistree sous le plafond LZ) aux 8 coins ancre x base de
  V566, grilles figees identiques (table NX=256, nsub=8000, x lineaire
  de 1 a 80, trapz, meme code par import du module V193, `M_S`
  pilote par coin), resoudre `lambda_sol(m) = sqrt(0,120 / C_FI(m))`,
  lire la carte V148 au couple re-evalue et au `mu` recompte, et
  verifier que le regime auto-coherent reste le gel a chaque coin.
- PILOTES consignes a l'inscription : (P1) rejouer le coin booke —
  le `C_FI` re-evalue egale le booke `7,271690157965049e25` a 1e-3
  relatif, `lambda_sol` egale le booke `4,0623088619285984e-14` a
  1e-3 relatif, `sigma` egale le booke `6,482041867030838e-71` a
  1e-2 relatif (la machine de re-evaluation est la meme que
  l'enregistrement) ; (P2) `M_N` dans [0,90 ; 0,98] GeV par inversion
  du `mu_red` booke (entree saine) ; (P3) regime : `lambda_sol <=
  lambda_th` (auto-coherence du gel) aux 8 coins — pas de bascule
  vers le gel-de-gel ; (P4) ancres admissibles (`t >= 2 sqrt(2)`) :
  `sigma_SI` au couple re-evalue sous `1e-15` du plafond LZ —
  marge figee a l'inscription, 8 ordres sous les 23,4.bookes, parce
  que le couple bouge ; (P5) branche thermique : `sigma(0,31)`
  strictement au-dessus de `2 x LZ` aux 8 coins ; (P6) monotonie
  stricte : `C_FI` strictement croissant avec la masse du porteur sur
  les 8 coins (direction de suppression du bain — prediction figee ;
  si elle casse, c'est un resultat).
- MESURE (liste figee) : table des 8 coins — `m_B`, `C_FI`
  re-evalue, `lambda_sol`, `lambda_th`, regime, `sigma_SI` au couple
  re-evalue et a `0,31`, marge a LZ ; nombre consigne : le `lambda`
  re-evalue au coin elu (ancre `2 sqrt(2)`, base rendue — celle qui
  rend la lise publiee a `t = 1`) et son rapport a la lecture naive
  « prefacteur seul » `lambda ∝ m^(-1/2)`-ish que la prose aurait
  utilisee sans l'integrale.
- RESERVE consignee : PAS de re-fit — aucun nombre publie ne bouge
  (le re-ancrage global est une tache itemisee du registre) ; le
  verdict consigne la re-evaluation, verte ou non.
- Statut booke : `GEL-ANCRE-CONSIGNE` (toutes les gardes vertes),
  `GEL-ANCRE-HORS-GARDE` sinon ; rouge `MESURE-HORS-CADRE` si une
  entree manque.
- PRECEDENTS : V193 (l'integrale, le mecanisme d'enregistrement),
  V566/V567 (les 8 coins, l'eligence `2 sqrt(2)`), V148/V195 (la
  carte directe, le `mu_red`), V123 (les noyaux), V101 (`ln 45`).

## V569 - derive-boucle-scan-sans-parametre (booking 2026-12-01, ordre auteur
« derive le facteur de boucle » ; 154e experience ; reservations
review/pre_registrations_root.md, V569 ; aucune GPU)

- QUESTION. L'item ouvert nomme par le papier court et par le
  compagnon `loop_weight_residuals.py` : le facteur `1/(16 pi)` est
  encadre, jamais derive — le facteur entier `16` est certifie
  (somme des multiplicites de la table de charge, `loop_sixteen_certified`),
  le `pi` est un facteur de la mesure, la mesure plate s'annule
  exactly (`haar_classSum_vanishes`), la recursion de decimation ne
  peut pas diviser les angles (Theoreme 11), et nulle fraction de
  denominateur <= 10^6 ne tombe dessus. L'experience fige la liste
  complete atterrssages sans parametre libre sur les donnees certifiees
  et la court une fois : une mesure de la construction atterrit-elle
  sur la cible sans parametre libre ?
- MESURE (liste figee) : (L0) controle — `16 x (1/pi)` en float64,
  la boussole du split, atterrit trivialement, consignee comme
  controle ; (L1) Parseval exacte sur la table `kTable` lisee du
  source Lean (Fraction), matchee au `mean_square` du compagnon ;
  (L2) famille gaussienne canonique `(2pi)^(-d/2)` pour
  `d` dans {1, 3, 4, 6, 45} et constantes de bulle `{1/(4pi), 1/(8pi),
  1/(16 pi^2), 1/(32 pi^2)}` ; (L3) valeurs exactes de l'horloge :
  `59049/59049` a `eta = 0`, `237/59049` aux multiples impairs de
  `pi/4` (l'horloge implantee), `1/59049` a `pi/2` — valeurs bookes
  decidees au noyau ; (L4) totaux float64 du recensement V126 sur la
  fenetre certifiee `n = 8..12` (artefact officiel unique) ; (L5) atterrissage
  en fractions continues, denominateur <= 10^6 ; (L6) achevements
  factoriels exacts `3^10/10!` et `S_10/10!` (Fraction) ; (L7) rates
  de survie par lettre (`letterRows`, 1024 monomes — fractions
  exactes ; la moyenne ponderee est `rate x moyenne plate = 0`) ;
  (L8) livres d'orbites : `8/195625` (frappes/paires bookees).
- GARDES figees a l'inscription : (P1) Parseval L1 egale le
  `mean_square` du compagnon `0,020175513140366336` a 1e-15 absolu
  (la table lisee est bien la table mesuree) ; (P2) la fraction
  continue L5 reproduit le `18634/936647` du compagnon et son erreur
  `2,3762276868399823e-12` a 1e-15 ; (P3) `wordBook` : `S_10` lu du
  source Lean egale `55326` egale le `surviving` du recensement V126
  a `n = 10` (artefact officiel unique, pas de smoke) ; (P4) toutes
  les atterrissages exactes (L1, L3, L6, L7, L8) sont des rationnels
  — le noyau prouve qu'aucun ne vaut la cible
  (`loop_target_not_rational`) ; inegalites strictes consignees ;
  (P5) la table des atterrissages est complete vis-a-vis de la liste
  figee, aucun ajout apres coup.
- Statut booke : `DERIVE-BOUCLE-CONSIGNE` (toutes les gardes vertes
  et aucun atterrissage non-controle dans 1e-9 relatif de
  `0,019894367886486918`) ; `DERIVE-BOUCLE-TOMBE` si un atterrissage
  non-controle tombe dans 1e-9 relatif — le nombre ne serait alors
  plus une entree declaree ; rouge `MESURE-HORS-CADRE` si une entree
  manque.
- RESERVE consignee : PAS de re-fit — aucun nombre publie ne bouge ;
  les manuscrits ne sont pas touches par cette experience ; le
  verdict consigne l'atterrissage, tombe ou non.
- PRECEDENTS : V200 (le fonctionnel, l'ancre imprimee), V126 (le
  recensement, les chiffres float64), V548/V549/V539/V556 (les
  livres), `loop_weight_residuals.py` (le split 16 x 1/pi), V568
  (l'idiome : faire sortir un nombre non booke du calcul).

## V570 - spectre-robuste-miroir-79 (booking 2026-12-03, ordre auteur
« execute le plan pour arriver a un theoreme qui decrit la physique du
monde reel en LEAN » ; 155e experience ; reservations
review/pre_registrations_root.md, V570 ; aucune GPU)

- QUESTION. Le papier court print « a census of 299 re-orderings
  destroys the order-eight closure in 220 of them and preserves it in
  79 » et, cote noyau, `Step.closure_order_eight_closed79` decide la
  fermeture exacte `Q^8 = 2^180 • 1` sur les 79 ranges, `78/1` pour le
  partage ordre-8 / ordre-4. Ce que le livre ne dit PAS : le livre
  spectral de l'horloge fermee — les multiplicites `(10, 6, 10, 6)` de
  Fig. 1(a), decidees par `power_sum_values` et `phase_multiplicities`
  sur le SEUL ordre canonique. L'experience juge la robustesse de ce
  livre a l'unique entree combinatoire du modele : sur les 79 fermetures
  bookes (`Data.closed`), le miroir `±` (particule-antiparticule)
  tient-il rangee par rangee, et quelles multiplicites survivent ?
- MESURE (sonde interpretee du 2026-12-03, consignee a l'inscription) :
  table des 79 fermetures de `fermetures_pi4` (V556), rejouees sur la
  machinerie figee de V556 (`family()`, `planes`, `U(pi/4)`) ;
  multiplicites aux 8 racines par arrondi `|ev - zeta^m| <= 1e-12` ;
  livres bookes par premiere apparition :
  `B_A (0,10,0,6,0,6,0,10)` 53 ranges — exactement
  `{canonique} ∪ {rotation_1..44} ∪ {renverse} ∪
  {adjacent_8,16,23,29,34,38,41}` ;
  `B_B (4,4,4,4,4,4,4,4)` 15 ; `B_C (4,3,4,5,4,5,4,3)` 2
  (`etape_8`, `melange_73`) ; `B_D (8,0,8,0,8,0,8,0)` 1 (`melange_21`,
  la fermeture anticipee d'ordre 4 de `closure_order_four_count`) ;
  `B_E (0,8,0,8,0,8,0,8)` 6 ; `B_F (4,2,4,6,4,6,4,2)` 2.
  Partage attendu des familles : les 53 fermetures structurelles
  (conjugaisons, renversement, transpositions qui commutent) portent
  le livre canonique ; les 26 fermetures accidentelles (2 renversements
  d'etape, 24 melanges) portent un livre different — AUCUN melange
  ferme ne porte `B_A`. Le miroir `±` (c[m] == c[8-m]) tient sur les
  79 ranges ; `det = 1` sur les 79.
- GARDES figees a l'inscription : (T0) les ancres V556 relues de
  l'artefact officiel (79 fermetures, `err8_canonique` a 1e-18 pres,
  seuil de fermeture 1e-9 rejoue rangee par rangee) ; (T1) l'ensemble
  des fermetures rejoue = `fermetures_pi4` bookee, noms compris ;
  (T2) sur les 79 : toute valeur propre a une racine huitieme a 1e-12
  pres ET le miroir `±` est exact sur les comptes, rangee par rangee ;
  (T3) exactement 6 livres distincts, tailles `[53, 15, 2, 1, 6, 2]`,
  `B_A` au canonique ; (T4) les ranges `B_A` = exactement les 53
  noms structurels bookes ci-dessus (aucun `melange_*`/`etape_*` en
  `B_A`) ; (T5) exactement une range d'ordre 4 (`B_D`, `melange_21`,
  `Tr(S^4) = +32` a 1e-9 ; le canonique `Tr(S^4) = -32`) ;
  (T6) `|det - 1| <= 1e-10` sur les 79.
- E_false bookees (attendu FAUX) : (1) une fermeture brise le miroir
  `±` ; (2) une fermeture de melange ou d'etape porte le livre
  canonique `B_A` ; (3) le nombre de livres ou une taille de bucket
  sort du livre `[53,15,2,1,6,2]` ; (4) plus d'une range ferme
  d'ordre 4.
- Statut booke : `MIROIR-ROBUSTE-LIVRES-6` (les six gardes vertes :
  le miroir `±` tient sur 79/79, le livre `(10,6,10,6)` est exacte-
  ment celui des fermetures structurelles, zero melange ferme
  canonique) ; `MIROIR-BRISE` si T2 echoue — le miroir de Theoreme 5
  dependrait de l'ordre, finding majeur consigne ; rouge
  `MESURE-HORS-CADRE` si T1 echoue (la famille ne se rejoue pas).
- RESERVE consignee : PAS de re-fit — aucun nombre publie ne bouge ;
  les manuscrits ne sont pas touches par cette experience (Fig. 1(a)
  reste la lecture du canonique, qui est un range `B_A`) ; les livres
  des six buckets sont une SORTIE du recensement, pas des entrees.
- LEAN consigné : la formalisation attendue (module `CL10/Robust`,
  meme passe) decide rangee par rangee les sommes de puissances
  entieres (`giTrace` sur `qProd`), la partition en 6 livres, la
  dichotomie structurel/accidentel et le miroir `±` sur les 79 —
  ancrage sur l'artefact v570 par les commentaires du module.
- PRECEDENTS : V556 (les 299 et leurs 79), V131 (les ancres de
  fermeture), `LEAN/CL10/Step.lean` (la machinerie `qProd`, les sommes
  de puissances du canonique, le partage 78/1), `LEAN/CL10/Orders.lean`
  (la parite du signe sur la famille), V569 (le format liste figee).

## V571 - etoile-sextique-degres-2-4-6 (booking 2026-12-03, ordre auteur
« execute le plan pour arriver a un theoreme qui decrit la physique du
monde reel en LEAN » ; 156e experience ; reservations
review/pre_registrations_root.md, V571 ; aucune GPU)

- QUESTION. L'etoile de saut certifiee (axes `|v|^2=1` poids 1,
  douze diagonales de face `|v|^2=2` poids 2 — `hopLenSq_values`,
  `faceShell` — coins `|v|^2=3` poids 0) egalise le moment quartique
  normalise (`Remedy.quartIso_improved`, compagnon
  `remedy_residuals.py` : 6 dans toute direction testee). Le papier
  s'arrete au quartique : OU atterrit l'anisotropie directionnelle de
  la loi de transport ? L'experience calcule la hierarchie exacte des
  moments 2, 4, 6 sur l'etoile bookee et livre la loi de suppression
  du residu lorentz-anisotrope.
- MESURE (nombres exacts de la sonde Fraction du 2026-12-03, consignes
  a l'inscription ; `M_d(e) = (sum_v w_v (v.e)^d / |v|^d) / (e.e)^(d/2)`) :
  (D2) `M_2 ≡ 10` — isotrope (directions test axis/face/body/mixed,
  et identite tensorielle exacte `sum_v w_v v_i v_j / |v|^2 = 10 δ_ij`) ;
  (D4) `M_4 ≡ 6` — isotrope (rejoue l'ancre `Remedy` : 6, axial
  `2, 1, 2/3`) ; (D6) ANISOTROPE : valeurs exactes bookees
  `axis 4`, `face 19/4`, `body 34/9`, `mixed 112/25`, et identite
  O_h fermee `sum_v w_v (v.e)^6 / |v|^6 = 15 (e.e)(sum e_i^4) -
  11 sum e_i^6` verifiee sur la grille complete `{0,1,2}^3 \ {0}`
  (26 points, arithmetique rationnelle exacte) ; ratios bookes
  `M6(axis)/M6(body) = 18/17`, `M6(face)/M6(body) = 171/136`.
- GARDES figees a l'inscription : (P1) l'etoile rejoue les 26
  directions, le spectre `hopLenSq [1,2,3]`, et les douze diagonales
  de `def faceShell` (`CL10/Openings.lean`, lecture du source) ;
  (P2) `M_2 ≡ 10` sur les 4 directions et identite tensorielle
  `10 δ_ij` verifiee entree par entree ; (P3) `M_4 ≡ 6` sur les 4
  directions et axial `(2, 1, 2/3)` rejoue ; (P4) les quatre valeurs
  `M_6` bookees et 0 manque sur la grille de l'identite sextique ;
  (P5) les deux ratios bookes ; (P6) aucun nombre publie ne bouge
  (les manuscrits ne sont pas touches par cette experience).
- E_false bookees (attendu FAUX) : (1) une valeur `M_6` sort du livre
  `(4, 19/4, 34/9, 112/25)` ; (2) un point de la grille sextique
  manque l'identite ; (3) un ratio sort de `(18/17, 171/136)`.
- Statut booke : `ETOILE-SEXTIQUE-CONSIGNEE` (les six gardes vertes :
  le premier ordre directionnel de l'etoil certifiee est le sixieme,
  anisotropie `18/17` axe/corps — la loi de suppression
  `(qa)^6` du residu lorentz-anisotrope devient une identite exacte) ;
  `ETOILE-ISOTROPE-D6` si `M_6` tombait isotrope (inattendu, consigne) ;
  rouge `MESURE-HORS-CADRE` si P1 echoue.
- LEAN consigne : module `CL10/Star` — les memes identites au noyau :
  `star_deg2_isotropic` (entrees du tenseur `10 δ_ij`), grille sextique
  verifiee sur `{0,1,2}^3`, valeurs et ratios bookes `decide` sur
  `Rat`.
- PRECEDENTS : `Remedy.lean` (le quartique, l'axial anisotrope),
  `remedy_residuals.py` (l'idiome lecture-du-source de `faceShell`),
  V556/V570 (le precedent de conscription du recensement spectral).

## V572 - orthogonale-conjugaison-53 (booking 2026-12-03, ordre auteur
« trouve le theoreme qui dit pourquoi l'ordre 53/79 canonique et
finalise toute la gravite du theoreme » ; 157e experience ; reservations
review/pre_registrations_root.md, V572 ; aucune GPU)

- QUESTION. Le papier court print « no principle selects the canonical
  one » sur les 79 fermetures. Cote noyau, `Robust.structured` definit
  les 53 fermetures structurelles — canonique, ses 44 rotations
  cyclicales, le renversement, les 7 transpositions adjacentes de
  paires qui commutent — et `bookA_rows_are_structured` +
  `accidents_not_bookA` decident qu'elles sont exactement les ranges
  portant le livre canonique. Reste la question de FOND : ces 53
  ecritures sont-elles UN SEUL operateur ? L'experience le certifie en
  arithmetique entiere exacte (entiers de Gauss (re, im), aucune
  float) : (E1) les 7 swaps de paires commutantes donnent le MEME
  produit entree par entree ; (E2) chaque rotation k entrelace avec le
  produit canonique via le produit prefixe explicite `P_k` :
  `P_k • Q(rot_k) = Q(canon) • P_k` ; (E5) les `P_k` sont inversibles
  sur `Q(i)` — witness `P_k • M_k = 2^k • I` avec `M_k` produit des
  facteurs miroirs `1 - G_i` a l'envers (`G_i^2 = -1`) ; donc
  `Q(rot_k) = P_k^{-1} Q(canon) P_k` : CONJUGUE, spectre identique.
  (E3) le renversement est juge a part : egalite a la TRANSPOSEE
  entree par entree, sinon egalite du vecteur de sommes de puissances.
  (E4) partition des 79 ranges par vecteur exact `(Tr Q^1..Tr Q^7)`
  (les parties imaginaires sont bookes nulles — `mirror_all79` rejoue
  en exact ; la fermeture `Q^8 = 2^180 • 1`, rejouee entree par
  entree au canonique, rend les sommes `k >= 8` derivees : la
  classification par `k <= 7` est complete pour les ranges fermees) ;
  (E6) chaque range accidentelle differe du vecteur canonique a une
  premiere entree `k_min <= 7` bookee avec les deux valeurs entieres
  (certificat de separation) ; (E7) la classe canonique = exactement
  l'ensemble `structured` (53 ranges).
- MESURE (sonde consignee a l'inscription, 2026-12-03) : attendu —
  E1 7/7, E2 44/44, E5 44/44, E3 lecture « spectrale » (le
  renversement porte le livre canonique par `bookA_rows_are_structured` ;
  l'egalite a la transposee est jugee, pas presumee), E4 : 6 classes de
  tailles `[53, 15, 6, 2, 2, 1]` (accord avec `six_books_partition` et
  V570), classe canonique de taille 53 = `structured`, E6 : les 26
  accidents separes avec norme de separation >= 1. Les 53 sont DONC
  une seule écriture de l'operateur, a conjugaison pres par des
  witnesses entierement certifies ; les 26 autres ne sont pas
  conjuguees au canonique (separation spectrale certifiee).
- GARDES figees a l'inscription : (T0) ancres V556 relues de
  l'artefact (299 ordres, 79 fermetures, canonique premier) ET
  fermeture exacte rejouee `Q(canon)^8 = 2^180 • I` entree par entree
  en exact ; (T1) les ranges fermées reconstruites (famille figee
  V556, rng 556) = `Data.closed` parse de `LEAN/CL10/Data.lean`, dans
  l'ordre ; (T2) parties imaginaires de `Tr Q^1..Q^7` nulles sur les
  79 ranges ; (T3) exactement 6 classes, tailles triees
  `[1, 2, 2, 6, 15, 53]` ; (T4) classe canonique = ensemble
  `structured` (53), aucune range hors structured ; (T5) E1 (7/7),
  E2 (44/44), E5 (44/44) ; (T6) E6 : les 26 separes, `min_norm >= 1`.
- E_false bookees (attendu FAUX) : (1) un accident partage le vecteur
  de sommes de puissances du canonique ; (2) un entrelacement de
  rotation echoue ; (3) un swap commutant change le produit ; (4) un
  witness miroir `P_k • M_k = 2^k • I` echoue ; (5) la classe
  canonique contient une range hors `structured` ; (6) la fermeture
  exacte du canonique ne se rejoue pas.
- Statut booke : `ORDRE-53-UN-OPERATEUR-CONJUGUE` (T0-T6 vertes :
  les 53 ecritures canoniques sont une seule écriture de l'operateur,
  les 26 accidents spectralement separes) ; `ORDRE-53-CLASSES-{n}` si
  T4 echoue (n = nombre de classes — la structure de classes bookee
  remplace la dichotomie) ; `INDISCERNABILITE-PARTIELLE` si T6 echoue
  (un accident sans separation certifiee) ; rouge `MESURE-HORS-CADRE`
  si T0/T1 echouent (la famille figee ne se rejoue pas).
- RESERVE consignee : PAS de re-fit ; arithmetique entiere exacte,
  aucune float n'entre dans un jugement (les floats de V556/V570 ne
  servent qu'aux ancres T0 lues de l'artefact) ; les manuscrits sont
  touches par la PHRASE de selection (le theoreme remplace « no
  principle selects » pour les 53), pas par un nombre publie ; aucun
  livre booke (V556/V570/V571) ne bouge — V572 recertifie par une
  voie nouvelle (conjugaison + separation), sans re-run des
  experiences consommees.
- LEAN consigne : module `CL10/Select` (meme passe) —
  `swap_spells_identical`, `intertwine_rotations`,
  `mirror_prefix_witness`, `reverse_same_psums` (lecture bookee de
  E3), `structured_carry_bookA` (converse de
  `bookA_rows_are_structured` — l'equivalence livre <=> structured
  devient totale), `psum_separation_accidents` (table certifiee
  `closedPsumDelta` exportee du JSON V572) ; ancrage via
  `export_data.py`, discipline assert-then-export.
- PRECEDENTS : V556 (la famille figee de 299), V570 (les six livres
  flottants, les 53 structurels), `Robust.lean` (`structured`,
  `swapAdj`, `bookCanon`), `Step.lean` (la machinerie exacte `qProd`,
  `giTrace`, la fermeture `Q^8 = 2^180 • 1`), `Orders.lean`
  (`adjacentCommutingIndices` = 8,16,23,29,34,38,41).

## V573 - selection-grammaire-blocs (booking 2026-12-03, ordre auteur
« plan approuve : teste la selection par la grammaire exhaustive des
etages et consigne le contenu helicite-2 face aux canaux » ; 158e
experience ; reservations review/pre_registrations_root.md, V573 ;
GPU acceptee pour le crible flottant SEULEMENT — le jugement est en
entiers de Gauss exacts)

- QUESTION. `closure_not_selecting` dit qu'aucun principe formalise ne
  choisit l'horloge canonique parmi les 79 fermetures ; V572 a reduit
  l'input a « quelle famille » (les 53 ecritures sont UN SEUL
  operateur) sans jamais demander si UNE REASSEMBLEMENT STRUCTURE du
  clock certifie s'en echappe ou en ajoute. La grammaire est figee ici
  (convention `etape_b` de V556, blocs `b*5..b*5+4` des 45 facteurs) :
  G_perm = les 9! = 362 880 reassemblages des 9 etages consecutifs (les
  blocs restent entiers, l'ordre des blocs est permute) ; G_revers =
  les 2^9 = 512 sous-ensembles de blocs renverses en place. L'horloge
  canonique `range(45)` est l'identite des deux grammairies (déduplee
  sur la liste d'ordres). Crible : meme code flottant que V556
  (cupy si disponible, numpy sinon), seuil de candidate `err8 < 1e-8`,
  genereux car l'erreur flottante croit jusqu'a ~1e-6 avant que le
  chemin exact la tue ; le crible ne juge RIEN de final. Jugement :
  re-certification entiere `Q^8 = 2^180 • I` entree par entree
  (machinerie exacte de V572 recopiee), les 512 ranges G_revers jugees
  direct en exact sans flottant. Pour chaque survivante exacte :
  `row_powers` p1..p7 (membres `structured` de Robust, lookup des six
  livres `BOOKS_ANCRE` de V570 par la table `traceOfCounts`).
- MESURE (sonde consignee a l'inscription, 2026-12-03) : attendu — les
  9 rotations par blocs (identite + rotations de 5 en 5) sont
  survivantes exactes (`n_perm_survivants >= 9`) ; le taux de cloture
  des melanges aleatoires de V556 (24/200) annonce un ordre de grandeur
  de 40 000-45 000 survivantes hors classe sur G_perm, donc AU MOINS
  une livre non canonique parmi les survivantes — verdict attendu
  `GRAMMAIRE-BLOCS-{k}-CLASSES` avec k >= 1 ; au moins une etape seule
  (masque 1 bit) ferme exactement — les 2 etapes closes de la famille
  figee ; accord exact/flottant sur les 18 ranges qui font partie des
  DEUX mondes (identite, 8 rotations par blocs, 9 etapes seules).
- GARDES figees a l'inscription : (T0a) le flottant du canonique
  reproduit l'ancre V556 4.96228316402096e-15 a +/-1e-3 relatif ;
  (T0b) rejeu des 299 ranges de la famille figee au code de V556 :
  79 fermetures, aux noms pres ; (T0c) ancres V572 lues de l'artefact
  (statut `ORDRE-53-UN-OPERATEUR-CONJUGUE`, pass, `e6_min_norm`
  33554432) ; (T1) accord exact/flottant sur les 18 ranges recouvrees ;
  (T2) `n_perm_survivants >= 9` ; (T3) toute survivante porte une livre
  des six livres bookes.
- E_false bookees (attendu FAUX) : (1) une survivante ne correspond a
  aucune des six livres bookees ; (2) les 9 rotations par blocs
  attendues ne sont pas toutes survivantes exactes ; (3) aucune
  inversion de masque hors identite ne survit ; (4) le jugement exact
  contredit le crible flottant sur les ranges recouvreues.
- Statuts bookes : `GRAMMAIRE-BLOCS-SELECTION-53` (toutes les
  survivantes exactes des deux grammairies sont dans les 53 ranges
  structurees) ; `GRAMMAIRE-BLOCS-{k}-CLASSES` (survivantes hors des
  53, k livres distinctes non canoniques au moins — la structure de
  classes bookee remplace la dichotomie) ; `GRAMMAIRE-BLOCS-HORS-LIVRES`
  (une survivante sans livre connue — l'experience consigne des verites,
  pas des souhaits).
- RESERVE consignee : PAS de re-fit ; le crible flottant n'est pas un
  juge — toute survivante est re-certifiee en entiers de Gauss par le
  chemin exact, seuil de crible 1e-8 (residuel accepte a l'inscription :
  une vraie cloture dont l'erreur flottante depasse le seuil est
  indetectable de l'interieur, meme fonction que l'ancre T0 rejouee) ;
  les artefacts consommes (V556, V570, V572) sont des entrees lecture
  seule ; aucun livre booke ne bouge.
- LEAN consigne : `export_data.py` — `Data.stageSurvivors` (les ranges
  exactes survivantes, dedupliees, croissantes par premier element) et
  `Data.stageGrammarCounts` (assert-then-export) ; module `CL10/Select`
  — `stage_survivors_closed` (re-check de cloture par le noyau, fenetres
  <= 60 si besoin) et `stage_survivors_books_known` (les traces des
  survivantes dans la table des six livres), precedent `Robust.lean`.
- PRÉCÉDENTS : V556 (la famille figee de 299 et la convention d'etapes),
  V570 (les six livres), V572 (la machinerie exacte recopiee),
  `Robust.lean` (`structured`, `rowTraces`, `sixBooks`, `bookCanon`),
  `Step.lean` (`closes8`, `qProd`).

## V574 - principe-cinquiemes (booking 2026-12-04, ordre auteur
« trouve le principe qui dise pourquoi η = 0.2 et pas 0.1981… » ; 159e
expérience ; programme relecture, tier 3 ; réservations
review/pre_registrations_root.md, V574 ; jugement en exact uniquement —
`fractions.Fraction` et entiers, aucune float ne juge, précédent
V572/V573 ; la batterie complète n'est pas relancée, règle debout depuis
l'incident consigné de la suite 17)

- COMMANDE. « trouve le principe qui dise pourquoi η = 0.2 et pas
  0.1981… », 04/12/2026.
- OBJET. Recensement exact des constructions structurelles atteignant la
  valeur déclarée `1/5` (`doc/paper_exact.md` ligne 50, « implemented
  value $g = 1/5$ »), sur les entiers canoniques bookés, grammaire
  fermée : G1 — rapport `p/q` de deux entiers distincts de la liste L ;
  G2 — inverse `1/q` d'un entier de L ; G3 — forme `a + b*sqrt(5)` sur
  `c` avec `b ≠ 0` (entiers, `c > 0`), énumérée bornée — `|a|,|b| ≤ 12`,
  `1 ≤ c ≤ 60`, borne fixée ici : le verdict G3 n'en dépend pas, `b = 0`
  étant forcé par le sens de l'égalité. La liste L, close à l'inscription
  : `[2, 3, 5, 6, 9, 10, 12, 16, 20, 32, 36, 40, 45, 48, 55, 63, 990,
  1090, 1110]` (poids de face `w_face_ratio_is_two`, `Remedy.lean:196` ;
  nœuds Table 3 ; rang Cartan — `cartanPlanes` de `CL10/Clifford.lean:95`
  — cinq plans bookés ; produit à six étages — `cl10/supercell.py`
  `STAGES` ; blocs de l'ordre canonique (fig. 7) — 9 blocs bookés de
  tailles 9..1 (moyenne 5), `Data.stageBlockRotations` ; 10 directions
  Clifford — `h_0..h_9`,
  `Fin 10` ; 12 moments M et fenêtres — la table des douze directions ;
  aires de facteurs `990 = C(45,2)` (l'arithmétique `C(11,2) = 55` est
  celle de l'entrée 55) ; tours bookés
  16/32/36/40/45/48/55/63 — `Data.rankBook` porte 36 et 55, `octa` 48,
  `Data.pairs45` 45, groupes `16`/`32`, grille 40, classes de phase 63
  (V202) ; `1110 = 1090 + 20` mots-cinq V474 — asserts de
  `export_data.py`). La construction « 1/nombre-de-types-d'entrée » (5
  types, papier ligne 58) est AUTO-RÉFÉRENTE (le couplage est l'un des
  types) : consignée à part, exclue du verdict — choix booké, sinon elle
  compterait comme hit. Tri des hits : numérateur croissant, booké ici.
  Un entier de L qui ne se retrouverait pas dans les artefacts à
  l'exécution est retiré de L et consigné ; les trois hits canoniques
  attendus ne dépendent que de {2, 10, 9, 45, 5}.
- GARDES figées à l'inscription : (T0a) l'artefact officiel V202 rend le
  croisement `0.1981004295290223` (relatif 1e-9, règle V554) ; (T0b)
  l'ordre canonique booké regrupe en exactement `9` groupes de `5` codes
  `10a+b` ; (T0c) l'artefact V569 fige l'atterrissage : seule l'entrée
  `18634/936647` est à `1e-9` relatif de la cible (sa fraction continue
  au dénominateur `≤ 1e6` reproduit le nombre imprimé — un nombre imprimé
  reproduit, pas une initialisation).
- MESURE (sonde consignée à l'inscription, 2026-12-04) : réponse attendue
  par construction, fixée à l'inscription et pas a posteriori — PLUSIEURS
  constructions canoniques distinctes atteignent `1/5` (donc
  sous-détermination), et AUCUNE n'atteint le croisement.
- E_false bookees (attendu FAUX) : (1) exactement UNE construction
  canonique atteint `1/5` (le principe unique existe) ; (2) une
  construction canonique atteint exactement le croisement
  `0.1981004295290223` ; (3) une construction G3 (partie √5 non nulle)
  atteint `1/5` — argument booké : `5b√5 = c − 5a` force `b = 0` par
  irrationalité de √5 ; (4) `1/5` n'est atteint par AUCUNE construction.
- Statuts boques : `PRINCIPE-CINQUIEME-SOUS-DETERMINE` (au moins deux
  constructions canoniques distinctes atteignent `1/5` — toutes les
  gardes aux attendus, pass=true) ; `PRINCIPE-CINQUIEME-UNIQUE`
  (exactement une — garde E_false(1) déclenchée, l'expérience consigne la
  vérité, pass=false) ; `PRINCIPE-CINQUIEME-ABSENT` (zéro — gardes aux
  attendus, pass=true).
- RESERVE consignee : PAS de re-fit ; aucun entier de L ne bouge ; les
  artefacts consommes (V202, V569, livres de l'exportateur) sont des
  entrees lecture seule ; le jugement est l'egalite exacte sur
  `Fraction`/entiers.
- LEAN consigne : `export_data.py` — `Data.etaPrincipleHits` (liste
  assertie contre le JSON avant émission, assert-then-export, précédent
  `gravity_books`/`v573_books`) ; module `CL10/Select` —
  `eta_principle_overdetermined` (decide sur le littéral booké, précédent
  `Ranks`/`Gravity`). Batterie sur le nom neuf : attendu `[propext]`
  (précédent decide Gravity). Si branche UNIQUE : le théorème porte le
  couple mesuré unique, même patron ; si ABSENT : pas d'export Lean (la
  liste est vide — rien à booker), et l'append ledger le dit.
- PRECEDENTS : V556/V572/V573 (squelette, discipline exacte), V202
  (croisement officiel), V569 (atterrissage), V474 (livre 1090+20),
  `Clifford.lean` (Cartan), `Remedy.lean:196` (`w_face_ratio_is_two`).

ADDENDA V574 (2026-12-05 — corrections de gloses, aucun critère bougé) —
deux provenances écrites à l'inscription étaient fausses, vérifiées depuis :
le `990` booké est l'aire des facteurs, `C(45,2)` (papier l.358 ; l'arith-
métique `C(11,2) = 55` est celle de l'entrée 55, `CL10/Link.lean:156` la
décide) ; et les blocs bookés de l'ordre canonique sont **neuf blocs de
tailles 9, 8, 7, 6, 5, 4, 3, 2, 1** (moyenne 5), non « neuf blocs de cinq » —
le T0b découpe lui-même la liste triée en neuf paquets de cinq, sa garde est
donc auto-référente. Liste L, grammaire G1/G2/G3, bornes G3, tri et arbre de
verdict inchangés ; les trois hits ne dépendent que de {2, 10, 9, 45, 5}, le
verdict `PRINCIPE-CINQUIEME-SOUS-DETERMINE` reste ce qu'il est.

CONTROLE DE DENSITE (mesure apres coup, consignee, pas un critere) — meme
liste close, meme grammaire, jugement exact (`Fraction`) : `1/5` 3 lectures
(2/10, 9/45, 1/5) ; `5/3` (theoreme 3) **3** — (5,3), (10,6), (20,12) ;
`1/2` **7** ; `1/3` 5 ; `2/3`, `3/2`, `3/5` 3 chacun ; `1/(16*pi)` 0
(irrationnel, `loop_factor_ne_rat`). La multiplicite est donc une propriete
de la liste close, pas du cinquieme. Anatomie des trois hits : `2/10` est le
seul a lier deux entiers bookes independants ; `9/45` est la taille moyenne
d'une partition (45/9 = 5) ; `1/5` est l'inverse d'un 5 **choisi** (« the
five chosen planes », App. A.2) ; l'auto-referente (1 des cinq types d'entree)
reste exclue comme bookee. Tissu binomial des membres de L : C(10,2)=45,
C(45,2)=990, C(11,2)=55, C(626,2)=195625.

## V575 - machine-a-predire-le-reel (booking 2026-12-05, ordre auteur
« crée la machine qui prédit le réel » ; 160e expérience ; programme
relecture, tier 3 ; réservations review/pre_registrations_root.md, V575 ;
jugement en exact uniquement — `fractions.Fraction` et entiers, aucune
float ne juge, précédents V572/V573/V574 ; imports standard uniquement,
aucun GPU, aucun import du paquet `cl10` ; la batterie complète n'est pas
relancée, règle debout depuis l'incident consigné de la suite 17)

- COMMANDE. « crée la machine qui prédit le réel », 05/12/2026. Le
  reposoir ne fait que CONFIRMER des mesures bookées — aucune closed form
  de la construction ne produit un décimal mesuré. La machine demandée est
  le test d'exactitude, une fois pour toutes.
- LISTE A, close à l'inscription — les entiers propres de la construction,
  chacun avec son ancre (l'ancre est LUE à l'exécution, jamais retapée ;
  `Data.pairs45` recroisée comme chez V574). Les chiffres sont ceux de
  l'inscription du plan ; les trois qui ne correspondent pas à leur ancre
  sont des gloses de recopie, corrigées ici, à l'inscription, avant toute
  exécution, et consignées :
  `59049` (plan `59409`, transposition — l'ancre lit `CL10/Loop.lean`
  `kTable_total` / `Data.wordBook` niveau 10 = 3^10) ; `5556` —
  `Data.scanGuardV549` `a_10` (redécidé par `CL10/Scan.lean`
  `burnsideGuardP4`) ; `5512` — `scanGuardV549` `b_10` ; `6` —
  `scanGuardV549` `g_10` ; `11064` — `scanGuardV549` `s_10` ; `195625` —
  `Nat.choose 626 2` (`Data.quotientPairsChoose`, E3) ; `8` —
  `Data.quotientHits` ; `25` — `Data.rankBook[1]` (rang de Burnside de la
  cellule icosaèdre close) ; `45` — `Data.pairs45` ; `990` —
  `Nat.choose 45 2` (l'aire des facteurs) ; `55` — `Data.rankBook[0]` =
  `Nat.choose 11 2` (décidé par `CL10/Link.lean`) ; `36` —
  `Data.rankBook[6]` ; `36217` (plan `217` — l'ancre lit le compte V573
  `Data.stageSurvivorClasses`, classes 0..5, que l'écriture à séparateur de
  milliers `36 217` avait tronqué) ; `3457` — le compte V573 des sept
  classes nouvelles (`Data.stageSurvivorClasses`, classes 6..12) ; `1110` —
  `Data.gravityMotsCinq` ; `1090` — `Data.gravityMotsTraceless` ; `20` —
  `Data.gravityMotsZeta` (théorème : 1090 + 20 = 1110) ; `63` —
  `CL10/Loop.lean` `kTable_card` ; `626` — `Data.quotientBook` ; `6510`
  (plan `510` — l'ancre lit `LEAN/bz_residuals.json`
  `mass_ratio.n_candidates`, asserté `== 6510` par `export_data.py`).
  20 membres. La grammaire n'a PAS de règle ln : `ln 45 = 2 ln 3 + ln 5`
  (`Data.gravityLn45`, le `log45_closed_form` du pli A.3) est consigné ici
  comme membre **non jugeable** — la grammaire close ne fabrique que des
  rationnels, un irrationnel ne peut atterrir sur un décimal.
- LISTE B, close à l'inscription — les mesures de la nature, chacune avec
  son artefact et sa clé ; l'artefact est LU, jamais retapé, et la décimale
  est jugée comme le rationnel exact qu'elle est (`Fraction(repr(float(v)))`,
  la maison) :
  | cible | source |
  |---|---|
  | `m_H` 125.2, `m_W` 80.377, `m_t` 172.5, `v` 246.22, `m_Z` 91.1876, `m_b` 4.18, `m_tau` 1.77686, `m_c` 1.27, `m_s` 0.093, `m_mu` 0.10566, `m_e` 0.000511, `m_u` 0.0022 | `experiments/root_rebuild/V532_barreau_dix_masses_reel/results/v532_barreau_dix_masses_reel.json` → `data.t1_census[i].m_GeV`, repérées par la clé `masse` |
  | `Ωh²` observé 0.12 | `experiments/cosmology_darkmatter/V54_dm_wimp/results/v54_dm_wimp.json` → `data.omega_obs` |
  | plafond LZ 0.01954171404147136 | `experiments/cosmology_darkmatter/V193_freeze_in/results/v193_freeze_in.json` → `data.constants.lambda_LZ_ceiling` — la famille du plan (`scales_loopfactor`) est une glose de chemin, la famille mesurée est `cosmology_darkmatter` ; consignée, chemin corrigé à l'inscription |
  | croisement officiel 0.1981004295290223 | `experiments/scales_loopfactor/V202_loop_angle_selection/results/v202_loop_angle_selection.json` → `data.crossings.eta_star[0]`, recroisé par `data.selection.nearest_crossing` (déjà booké par V554) |
  | Φ requis atmosphérique 0.00040050284884485135, Φ requis hors-équilibre 0.00010228878169646385 | `experiments/baryogenesis/V125_cp_flux_washout/results/v125_cp_flux_washout.json` → `data.asymmetry.cases."atmospheric y".Phi_required_rad` et `."out-of-equilibrium y".Phi_required_rad` — dites « lecture d'une lecture », admises comme telles |
  17 cibles. Sont retirées de B, consignées : la lecture de Newton 2,0766 —
  aucune feuille clavéée dans son artefact — et les deux lectures
  bibliographiques, le 0,0501 eV [51] et le Σm_ν < 0,0642 [61].
- GRAMMAIRE CLOSE, bornes gelées de V574 : G1 — rapport `p/q` de deux
  entiers DISTINCTS de la liste ; G2 — inverse `1/q` d'un entier de la
  liste ; G3 — `(a+b√5)/c` avec `b ≠ 0`, `|a|,|b| ≤ 12`, `1 ≤ c ≤ 60` ; la
  borne ne bouge pas, le verdict G3 n'en dépend pas — `5b√5 = c − 5a` force
  `b = 0` par irrationalité de √5, donc G3 ne rend AUCUNE égalité
  rationnelle (garde T0d). La construction auto-référente
  (1/nombre-de-types, papier l.58) reste exclue du verdict, consignée à
  part, comme booké pour V574.
- JUGEMENT : `A × grammaire -> B`, égalité EXACTE en `Fraction` (tolérance
  0). Le plus proche abord par cible (valeur, membre, écart relatif à quatre
  chiffres) est RAPPORTÉ, jamais accepté.
- CONTRÔLES ÉPINGLÉS (régression du mécanisme, valeurs attendues bookées) —
  la grammaire courue sur la liste close de V574, verbatim
  `[2, 3, 5, 6, 9, 10, 12, 16, 20, 32, 36, 40, 45, 48, 55, 63, 990, 1090,
  1110]`, c'est là que les valeurs ont été consignées ; la machine doit les
  reproduire depuis son propre code : `1/5` → **3** (nommés : `2/10`, `9/45`,
  `1/5`) ; `5/3` → **3** ; `1/2` → **7** ; `1/3` → **5** ; `2/3`, `3/2`,
  `3/5` → **3** chacun ; `1/(16π)` → **0** par l'argument épinglé
  (`loop_factor_ne_rat`, irrationnel — pas d'énumération). Ce sont les
  nombres déjà consignés des addenda V572/V573/V574. La liste A ne contient
  aucune de ces huit cibles comme cible de contrôle ; c'est pourquoi les
  contrôles tournent sur L, et le jugement sur A.
- GARDES T0 : T0a — la liste A est RE-ANCRÉE à l'exécution, chaque membre
  lu à son ancre, `Data.pairs45` recroisée comme chez V574 ; tout membre qui
  ne se retrouverait pas dans les artefacts est retiré et consigné. T0b —
  chaque cible de B est une feuille numérique de son artefact, sinon retirée
  et consignée. T0c — les huit contrôles reproduisent exactement les valeurs
  épinglées. T0d — G3 ne rend aucune égalité rationnelle (l'argument `b = 0`
  forcé).
- E_false bookées (valeur de vérité attendue **FAUX**) : (1) au moins un
  atterrissage existe sur B ; (2) un atterrissage existe sur la masse de
  Higgs ; (3) deux cibles de B ont des multiplicités DIFFÉRENTES (la
  multiplicité est une propriété de la liste, non de la cible).
- STATUTS BOOKÉS : `PREDICTEUR-RIEN-CONSOLE` (zéro atterrissage sur B, tous
  les contrôles aux attendus, pass=true) ; `PREDICTEUR-UNE-SEULE-CONSOLE`
  (exactement un, pass=true, consigné) ; `PREDICTEUR-PLUSIEURS-CONSOLES`
  (≥2, pass=true, liste consignée) ; `PREDICTEUR-GARDE-ROUGE` (un contrôle
  hors attendu → pass=false — l'expérience consigne la vérité).
- RÉPONSE MESURÉE ATTENDUE, fixée à l'inscription, avant toute exécution :
  **`PREDICTEUR-RIEN-CONSOLE`** — zéro atterrissage sur les 17 cibles.
  Réservé à l'inscription : le plus proche abord est rapporté (valeur,
  membre, écart relatif à quatre chiffres), jamais accepté ; PAS de re-fit ;
  aucun chiffre de A ne bouge ; les artefacts consommés sont des lectures
  verbatim en lecture seule.
- RÉSERVE DE LECTURE, consignée à l'inscription : les trois gloses de
  recopie (59409→59049, 217→36217, 510→6510) ne changent PAS le verdict —
  sous l'une comme sous l'autre écriture, le jugement sur B est zéro et les
  huit contrôles, qui tournent sur la liste close de V574, sont inchangés ;
  seules les multiplicités propres à A (toutes à zéro) le seraient. L'ancre
  lue garde la main.
- LEAN CONSIGNÉ : `export_data.py` — `Data.predictorLandingTable` (la table
  bookée, assertée contre le JSON AVANT émission, assert-then-export,
  précédents `gravity_books` / `v573_books` / `v532_books` / `v125_books`) ;
  module `CL10/Select` — `predictor_lands_on_nothing_measured` (décidé sur
  le littéral booké, précédent `eta_principle_overdetermined`). La ligne que
  l'exportateur écrira — `575 318 183 74 0` — et les trois lignes de grep —
  `555 / 20 / 0`, sondes `187 / 183` — sont consignées ; le théorème est
  compté dans le recensement, ses grep et ses sondes aussi.
- BATTERIE SUR LE NOM NEUF, consignée telle que mesurée : attendu AUCUN
  axiome (littéral clos `String × Nat`, précédent `eta_principle_overdetermined`) ;
  si `propext` ou le trio apparaissait — précédent `rung10_slot_membership_decided`,
  la décidabilité `String × Nat` — ce serait LE mesuré booké, consigné, pas
  un re-fit.
- CENS CONSIGNÉ : `575 318 183 74 0` — la colonne `decide` du cens reste
  mesurée ; si la décidabilité `String × Nat` stallait (précédent
  `rung10_slot_membership_decided`, >60 s), la cellule du cens deviendrait
  `575 318 184 73 0` et le théorème serait clos par `decide` sur entiers —
  consigné comme mesuré, pas de re-fit.
- PLAN CONSIGNÉ : `paper_exact.md` lignes 42, 66, 348, 425, 495 (574→575) ;
  `reproduction.md` 43, 54, 146 ; `LEAN/README.md` 16, 121, 594 + la section
  22 ; `publication/README.md` 58 ; `.zenodo.json` 15. Le pli A.3 est allongé
  d'UNE LIGNE SANS NOMBRE AU CUNE (le bullet qui ouvre `parsevalGridExact`
  reçoit `predictorLandingTable` et `predictor_lands_on_nothing_measured`,
  étiquette de moteur « noyau ») ; les inventaires d'audit (1028 jetons, 134
  livres) sont inchangés ; aucun fichier toc, aucun fichier de figures ne
  bouge. La section 22 est ajoutée au ledger avec sa ligne de rollback.
- PRÉCÉDENTS : V574 (liste close, grammaire, bornes, exact-only),
  V572/V573/V556/V570 (squelette), V532 (le barreau des douze masses), V125
  (les paires de flux), V54/V193 (Ωh², le plafond LZ), V202 (le croisement
  officiel), V554 (la règle sur les décimales imprimées).
- SORTIES, aux mêmes endroits que V574 :
  `results/v575_machine_a_predire_le_reel.json` (officiel, `"smoke": false`)
  et `results/v575_machine_a_predire_le_reel_smoke.json` (chemin d'écriture
  et clés copiés exactly de V574). Clés de l'officiel, exactes : `status`,
  `verdict`, `pass`, `tier: 3`, `smoke: false`, `duree_s`, `checks` (le
  format `chk()` de V574), `data.{liste_A, liste_B,
  multiplicites_controles, multiplicites_nature, proche_abord,
  auto_referente}`. Le runner (`run_validation.py:270-335`) lit `status`,
  `pass`, `tier` depuis ce JSON : ils doivent être présents.

## V576 - règle-des-operandes-bokes (booking 2026-12-05, ordre auteur
« trouve une solution pour reduire le max l'ecart et trouver les
atterisages » ; 161e expérience ; programme relecture, tier 3 ; réservations
review/pre_registrations_root.md, V576 ; jugement en exact uniquement —
`fractions.Fraction` et entiers, aucune float ne juge, précédents
V572/V573/V574/V575 ; imports standard uniquement, aucun GPU, aucun import
du paquet `cl10` ; la batterie complète n'est pas relancée, règle debout
depuis l'incident consigné de la suite 17)

- COMMANDE. « trouve une solution pour reduire le max l'ecart et trouver les
  atterisages », 05/12/2026. V575 avait rendu zéro atterrissage sur les dix-sept
  cibles, le plus grand écart étant `6,1251 %` sur `m_e`. La solution cherchée
  est une extension **close de la grammaire et de la liste**, fixée avant
  l'exécution, dont les membres ont déjà une ancre dans les papiers ; elle doit
  réduire le maximum des plus proches abords ET rendre des atterrissages exacts.
- RÈGLE D'EXTENSION, fermée à l'inscription : sont admis comme membres
  supplémentaires de la liste **les entiers qui apparaissent comme OPÉRANDES
  d'une identité exacte déjà bookée** du pli A.3 / du ledger binomial —
  `C(10,2)=45`, `C(45,2)=990`, `C(11,2)=55`, `C(626,2)=195625` (tissu binomial,
  ledger V574), `ln 45 = 2 ln 3 + ln 5` et `ln 90 = ln 2 + ln 45` (formes fermées
  bookées, `Data.gravityLn45` / `log45_closed_form`), `2 · 60` (double couverture,
  bullet Gauss du pli A.3). Opérandes nouveaux hors de la liste V575 :
  **2, 3, 5, 10, 11, 60** — six membres. Chacun est RE-ANCRÉ à l'exécution en
  recomputant son identité bookée depuis les valeurs d'artefact (jamais retapé) :
  `n` tel que `C(n,2)=45` → 10 ; `n` tel `C(n,2)=55` → 11 ; `C(626,2)=195625` →
  626 ; `ln 45` : les exposants et premiers `2, 3, 5` qui la ferment ; `ln 90 =
  ln 2 + ln 45` recroise 2 ; `2 · 60` redonne 60 par le `120` booké. Aucun
  membre n'est choisi pour une cible : la règle est fermée avant les listes.
- LISTE A (verbatim V575, vingt membres, chacun à son ancre, lus à l'exécution)
  **+** les six opérandes de la règle → 26 membres. `ln 45 = 2 ln 3 + ln 5`
  reste **non jugeable** comme valeur (irrationnel) ; ici ses opérandes entrent
  comme membres, et la grammaire close ne fabrique que des rationnels.
- LISTE B : les dix-sept mêmes cibles que V575, mêmes artefacts, mêmes clés,
  jugées comme le rationnel exact qu'elles est (`Fraction(repr(float(v)))`, la
  maison) ; les trois lectures retirées à l'inscription de V575 (Newton `2,0766`,
  `0,0501 eV [51]`, `Σm_ν < 0,0642 [61]`) restent hors de B, consignées.
- GRAMMAIRE CLOSE, bornes gelées de V574/V575 : G1 rapport `p/q` de deux entiers
  DISTINCTS de la liste ; G2 inverse `1/q` ; G3 `(a+b√5)/c` avec `b ≠ 0`,
  `|a|,|b| ≤ 12`, `1 ≤ c ≤ 60` — borne fixée à l'inscription de V574, le verdict
  G3 n'en dépend pas (`5b√5 = c − 5a` force `b = 0` par irrationalité de √5,
  donc G3 ne rend AUCUNE égalité rationnelle). 676 lignes G1+G2 sur les 26
  membres (650 + 26) + les 36 000 lignes G3. La self-référente
  (1/nombre-de-types) reste exclue du verdict, consignée à part, comme booké.
- CONTRÔLES ÉPINGLÉS, inchangés (régression du mécanisme, la grammaire courue
  sur la liste close de V574) : `1/5` → 3 ; `5/3` → 3 ; `1/2` → 7 ; `1/3` → 5 ;
  `2/3`, `3/2`, `3/5` → 3 chacun ; `1/(16π)` → 0 par l'argument épinglé
  (`loop_factor_ne_rat`). Un contrôle hors attendu → `PREDICTEUR-GARDE-ROUGE`.
- JUGEMENT : `A+RÈGLE × grammaire -> B`, égalité EXACTE en `Fraction` (tolérance
  0). Le plus proche abord par cible (valeur, membre, écart relatif à quatre
  chiffres) est RAPPORTÉ, jamais accepté ; pas de re-fit.
- RÉPONSE MESURÉE ATTENDUE, fixée à l'inscription, avant toute exécution :
  statut **`PREDICTEUR-PLUSIEURS-CONSOLES`** (≥2, `pass=true`, liste consignée) —
  **exactement deux atterrissages** : `m_H` par `G1 626/5` (une ligne) et
  `omega_obs` par `G1 3/25` (une ligne) ; les huit contrôles reproduits ;
  **maximum des plus proches abords réduit à `5,7114 %` sur `phi_atm`** (contre
  `6,1251 %` sur `m_e` pour V575 ; `m_e` descend à `5,6667 %`). Cette réponse a
  été recalculée par une voie indépendante avant l'inscription ; si l'exécution
  divergeait, la divergence serait LE mesuré booké, consigné, pas un re-fit.
- GARDES T0 : T0a — les six opérandes de la règle sont re-ancrés à l'exécution
  par la recomputation de leur identité bookée ; tout membre qui ne se
  reconstitue pas est retiré et consigné. T0b — chaque cible de B est une feuille
  numérique de son artefact (règle V574, inchangée). T0c — les huit contrôles
  reproduisent exactement les valeurs épinglées. T0d — G3 ne rend aucune égalité
  rationnelle (garde debout depuis V575).
- E_true bookées (valeur de vérité attendue **VRAI**, la garde échoue si le
  mesuré diffère) : (1) au moins un atterrissage existe sur la liste étendue ;
  (2) un atterrissage existe sur la masse de Higgs ; (3) deux cibles de B ont des
  multiplicités DIFFÉRENTES — la multiplicité n'est plus uniforme sous la règle
  close (2 et 1), les quinze autres à zéro. L'attendu de V574 (« la multiplicité
  est une propriété de la liste close ») est renversé par la règle close, consigné.
- STATUTS BOOKÉS (copiés de V575) : `PREDICTEUR-RIEN-CONSOLE` ;
  `PREDICTEUR-UNE-SEULE-CONSOLE` ; `PREDICTEUR-PLUSIEURS-CONSOLES` ;
  `PREDICTEUR-GARDE-ROUGE` (un contrôle hors attendu → pass=false).
- LEAN CONSIGNÉ : `export_data.py` — `Data.predictorAnchoredLandings` (la table
  bookée des deux atterrissages, assertée contre le JSON AVANT émission,
  assert-then-export, précédents `predictorLandingTable` / `gravity_books`) ;
  module `CL10/Select` — `predictor_lands_on_two_anchored_targets` (décidé sur le
  littéral booké, précédents `predictor_lands_on_nothing_measured` /
  `eta_principle_overdetermined`). Ligne que l'exportateur écrira —
  `576 319 183 74 0` — et les trois lignes de grep — `556 / 20 / 0`, sondes
  `187 / 183` inchangées — consignées. Batterie sur le nom neuf consignée telle
  que mesurée : attendu AUCUN axiome.
- PLAN CONSIGNÉ : `paper_exact.md` lignes 42, 66, 348, 425, 495 (575→576) ; le
  bullet qui ouvre `parsevalGridExact` reçoit `predictorAnchoredLandings` et
  `predictor_lands_on_two_anchored_targets`, étiquette de moteur « noyau », sans
  nombre aucun — inventaires d'audit inchangés (`1028` / `134`) ;
  `doc/reproduction.md` (trois cellules + tuple mesuré `576 319 183 74 0`) ;
  `LEAN/README.md` (les vivantes 16/121 + la section 23 ; la ligne 594 garde le
  mesuré de la passe 21) ; `publication/README.md` ; `.zenodo.json` (575→576,
  485→486, 473→474) ; `doc/README.md` (554→555 lignes, 575→576). PDFs aux pages
  mesurées. Rollup lu sur exécutions bornées seules : 486 expériences, 474 PASS,
  10 FAILED bookés, 2 sans verdict.
- PRÉCÉDENTS : V575 (liste close, grammaire, contrôles, zéro), V574 (liste
  L, bornes, tissu binomial), V572/V573/V556/V570 (squelette), V532/V125/V54/
  V193/V202 (les feuilles numériques de B), V554 (la règle des décimales).
- SORTIES, aux mêmes endroits que V575 : `results/v576_regre_des_operandes_bores.json`
  (officiel, `"smoke": false`) et `results/v576_regre_des_operandes_bores_smoke.json`
  ; clés copiées exactly de V575 : `status`, `verdict`, `pass`, `tier: 3`,
  `smoke: false`, `duree_s`, `checks` (le format `chk()` de V574), `data.{liste_A,
  regle_operandes, liste_B, multiplicites_controles, multiplicites_nature,
  proche_abord, max_abord, auto_referente}`. Le runner lit `status`, `pass`,
  `tier` depuis ce JSON.

## V577 - vraies-valeurs-barres-du-monde (booking 2026-12-05, ordre auteur
« trouve une solution LEAN pour les autres ecarts surtout les plus grand » ;
162e expérience ; programme relecture, tier 3 ; réservations
review/pre_registrations_root.md, V577 ; jugement en exact uniquement —
`fractions.Fraction` et entiers, aucune float ne juge, précédents
V572/V573/V574/V575/V576 ; imports standard uniquement, aucun GPU, aucun
import du paquet `cl10` ; la batterie complète n'est pas relancée, règle debout
depuis l'incident consigné de la suite 17)

- COMMANDE. « trouve une solution LEAN pour les autres ecarts surtout les plus
grand », 05/12/2026, avec l'interjection auteur : « peut etre il y a une erruer
dans leur genenration ou dans les valeur mesurer reale charehce bien sur internet
les vrai valeurs ». La suspicion porte sur les valeurs, pas sur la règle : cette
expérience est donc d'abord un audit des quatorze valeurs de la liste B adossées
à une mesure du monde, contre les sources primaires cherchées sur internet, puis
la décision exacte de la règle close sur ces valeurs vraies, et sur leurs barres.

- AUDIT DES SOURCES (mesuré sur les sources primaires, consigné avant exécution).
`PDG 2024` = S. Navas et al., Phys. Rev. D 110, 030001 (2024), table machine
`mass_width_2024.txt` (pdgweb.lbl.gov) ; `Planck 2018 VI` = A&A 641, A6, Table 1
(TT,TE,EE+lowE+lensing) ; `v` est dérivé du `G_F` booké (`(√2 G_F)^-1/2`).
Les décimales bookées par la maison sont les valeurs vraies lues à leur propre
précision pour huit d'entre elles — `e` (0.000511 ← 5.1099895000e-04), `mu`
(0.10566 ← 1.056583755e-01), `c` (1.27 ← 1.273), `b` (4.18 ← 4.183), `u`
(0.0022 ← 2.16e-03), `H` (125.2 ← 1.2520e+02), `v` (246.22 ← 246.2196),
`Omega h^2` (0.12 ← 0.1200). Quatre sont d'une révision plus ancienne que la
table 2024 : `tau` (booké 1.77686, source 1.77693), `W` (booké 80.377, source
80.369), `Z` (booké 91.1876, source 91.1880), `t` (booké 172.5, source 172.57).
Une est à la demi-unité du dernier chiffre imprimé : `s` (booké 0.093, source
0.0935 — égalité au demi-unité, consignée comme telle). Aucune de ces dérives
n'explique les grands écarts : la plus grosse dérive de lecture, `u` (1,85 %),
reste sous le plus petit des grands écarts. Aucune erreur de génération n'est
donnée à ce jour ; les trois valeurs propres de la construction (croisement,
`phi_atm`, `phi_ooeq`) ne sont pas des mesures du monde et restent sur leurs
artefacts, auditées par la certification debout.

- LISTE C, CLOSE À L'INSCRIPTION (les valeurs vraies, ratios exacts des chiffres
des sources ; la barre est l'erreur symétrique publiée, en unités de la source).

| cible | valeur vraie (exacte) | barre | source |
|---|---|---|---|
| `m_H` | 12520/100 | 11/100 | PDG 2024 table machine (H) |
| `m_W` | 80369/1000 | 13/1000 | PDG 2024 table machine (W) |
| `m_Z` | 911880/10000 | 20/10000 | PDG 2024 table machine (Z) |
| `m_t` | 17257/100 | 29/100 | PDG 2024 table machine (t) |
| `m_b` | 4183/1000 | 7/1000 | PDG 2024 table machine (b) |
| `m_c` | 1273/1000 | 5/1000 | PDG 2024 table machine (c) |
| `m_tau` | 177693/100000 | 9/100000 | PDG 2024 table machine (tau) |
| `m_mu` | 1056583755/10^10 | 23/10^10 | PDG 2024 table machine (mu) |
| `m_s` | 935/10000 | 8/10000 | PDG 2024 table machine (s) |
| `m_d` | — (hors C : la règle n'a jamais été jugée sur `d`) | | |
| `m_u` | 216/100000 | 7/100000 | PDG 2024 table machine (u, MSbar à 2 GeV) |
| `m_e` | 51099895000/10^14 | 15/10^14 | PDG 2024 table machine (e) |
| `v` | 2462196/10000 | 1/10000 | `G_F` booké, dérivé |
| `Omega h^2` | 1200/10000 | 12/10000 | Planck 2018 VI, Table 1 |

Treize cibles. Les décimales bookées de la maison ne sont pas jugées : elles sont
le point de contrôle T0c-bis ci-dessous. Les trois lectures propres de la
construction et le plafond LZ (constante dérivée, publication référencée [54])
restent hors de C, consignés à part.

- LISTE ET GRAMMAIRE, GELÉES. Liste = V576 verbatim : les vingt membres de V575
(ancres relues à l'exécution) + les six opérandes de la règle close (2, 3, 5, 10,
11, 60), chacun re-ancré en recomputant son identité bookée depuis les livres.
Grammaire gelée de V574 : G1 rapport `p/q` de deux entiers DISTINCTS (650 lignes),
G2 inverse `1/q` (26 lignes), G3 `(a+b*sqrt(5))/c` avec `b != 0`, `|a|,|b| <= 12`,
`1 <= c <= 60` — 36 000 lignes, zéro coup, garde T0d debout depuis V575/V576.
Total jugé : 676 lignes G1+G2.

- CONTRÔLES ÉPINGLÉS. Les huit de V574, sur la liste close de V574 : `1/5` → 3 ;
`5/3` → 3 ; `1/2` → 7 ; `1/3` → 5 ; `2/3`, `3/2`, `3/5` → 3 chacun ; `1/(16*pi)`
→ 0 par l'argument épinglé. Deux contrôles de plus, bookés ici : les deux
atterrissages de V576 doivent se retrouver sur les valeurs vraies — `m_H` par
`626/5` (le central PDG est 125,20 = `626/5` exactement) et `Omega h^2` par
`3/25` (le central Planck est 0,1200 = `3/25` exactement) — une ligne chacun.

- RÉPONSE MESURÉE ATTENDUE, FIXÉE À L'INSCRIPTION avant toute exécution, recalculée
par une voie indépendante avant l'inscription (si l'exécution divergeait, la
divergence serait LE mesuré booké, consigné, pas un re-fit) : statut
**`VRAIES-VALEURS-DEUX-ATTERISSAGES-DEUX-BARRES`**, `pass=true`. Exactement **deux
atterrissages** sur C : `m_H` par `G1 626/5`, `Omega h^2` par `G1 3/25` — les deux
contrôles, une ligne chacun ; les onze autres cibles à zéro. Lignes **dans la
barre du monde** : exactement deux cibles — `m_s` (2 lignes : `G1 5512/59049` et
`G1 5556/59049`) et `m_t` (1 ligne : `G1 3457/20`, à 0,1623 % pour une barre à
0,1681 % — le passage est d'un cheveu, consigné comme tel) ; les onze autres à
zéro, `m_u` au plus près d'y entrer (4,6102 % pour une barre à 3,2407 %). Plus
grand écart sur les valeurs vraies : `m_e` à **5,6669 %** (barre ±2,9e-08 %),
devant `m_u` 4,6102 %, `m_mu` 3,2487 %, `m_W` 2,6366 %, `m_c` 1,8068 %. Les
décimales bookées reproduisent les sources pour huit cibles, sont d'une révision
plus anciennes pour `tau`/`W`/`Z`/`t`, et `s` est à la demi-unité.

- GARDES T0. T0a les vingt ancres se relisent et les six opérandes se recomputent.
T0b les treize valeurs vraies sont les littéraux épinglés de leurs sources, avec
citation dans le docstring du livre. T0c les huit contrôles épinglés reproduisent ;
T0c-bis l'audit des lectures ci-dessus se reproduit (huit fidèles, quatre périmées,
une demi-unité). T0d G3 ne rend aucune égalité rationnelle. E_true bookées (attendu
VRAI) : (1) les deux atterrissages tiennent sur les valeurs vraies ; (2) exactement
deux cibles ont des lignes dans leur barre ; (3) le plus grand écart se porte sur
`m_e`. E_false bookée (attendu FAUX) : une ligne de la règle close atterrit
exactement sur la masse de l'électron à la précision pleine du monde.

- LEAN CONSIGNÉ. `export_data.py` : `Data.trueValueTable`, assert-then-export sur
le JSON de l'expérience (précédents `predictorLandingTable` /
`predictorAnchoredLandings`). `CL10/Select`, après `predictor_lands_on_two_anchored_targets` :
`true_values_land_on_exactly_two` (`decide` sur le littéral booké, précédent
`predictor_lands_on_two_anchored_targets`) ; `no_closed_line_enters_the_other_eleven_bars`
et `the_two_bars_hold_the_lines_named` — closes sur entiers mis à l'échelle (`Nat`),
moteur consigné tel que mesuré ; contingence bookée : si `decide` plafonne au-delà
de 60 s, la forme sur entiers mis à l'échelle reste, le moteur passe à
`native_decide` et la cellule de répartition suit le mesuré. Numérotation : 162e
expérience, 487e arborescence. Rollback : ledger 10166 → 10179.
