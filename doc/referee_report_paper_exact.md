# Referee report — *An exactly unitary Clifford quantum cellular automaton with Spin(10) content*

Manuscript: `doc/paper_exact.md`, compiled as `publication/paper_exact.pdf` (17 pp, 8 figures, 6 tables, 39 references). Review model: single referee of a top-tier general physics journal (Physical Review Letters standing). Report written before the corrections; the disposition of each point is recorded in the last section.

**Recommendation: minor revision.** The results are sound, the numbers are internally consistent, and the paper is unusually disciplined about the boundary between what is derived and what is declared. The defects are presentational: a vocabulary collision, three local overstatements, two claims stated near-tautologically, one section block too dense to read, and machine residuals printed to sixteen digits. Nothing requires a new computation, and I asked for none.

## Summary

The paper constructs one explicit object — a cubic-lattice cellular automaton whose cell carries the $36$-level module of $\mathrm{Cl}(10,0)$ ($\mathbf{32}$ Dirac plus two neutral singlet pairs), updated by a fixed order-eight product of $\mathrm{Spin}(10)$ plane rotations and swaps — and states eleven numbered claims about it, of which the exact ones are verified in integer or rational arithmetic and additionally formalized in a proof assistant over a decidable monomial substrate ($190$ declarations, no admitted fact). Its structure is a bookkeeping structure: anomaly cancellation and the $5/3$ of one $\mathbf{16}$, a $\pm$-paired spectrum whose mechanism is the real Frobenius–Schur type of the signature, an adjoint bond layer with an exactly closing Gauss law and an exact $32\oplus288\oplus1120$ tower. Its negative results are the more interesting part: twelve exactly gapless doubler nodes with net index $-6$ displayed rather than hidden; composites "born frozen" on the neutral kernel, so the bond layer supplies kinematics and not forces; a traced bond weight that is an exact cosine functional of the Wilson angle and crosses $1/(16\pi)$ only at angles none of which is the implemented coupling; and an additive-angle no-go for producing a loop factor by single-particle coarse-graining.

The paper's discipline is real and worth naming: it prints every machine deviation, marks every input as an input, refuses to call the loop factor derived, and moves the whole implementation (scripts, pre-registrations, artifacts, formalization) into an appendix so that Sections 1–8 read as physics. A referee can check the provenance of any printed number from the claim-to-script map, and the kernel-versus-compiled audit of the formalization is stated as a count, not as a boast.

## Checks this referee reproduced (arithmetic only, no new computation)

Survivor census: $3^{10}/10! = 0.01627$, $S_{10}/10! = 0.01525$, $\mu = 55326^{1/10} = 2.980526$, $E(1)/\sum_{n\le12}S_n = 2.85\times10^{-5}$. Burnside counts reconcile: with $a_{10}=5556$ orbits, $b_{10}=5512$ of exact size $10$, $g_{10}=6$ survivors fixed by the squared rotation and $s_{10}=(S_{10}-g_{10})/5 = 11064$, the orbit sizes forced by those counts give $5512\cdot10 + 40\cdot5 + 2\cdot2 + 2\cdot1 = 55326$. Loop-factor bookkeeping: $0.0191863910/0.0198943679 = 0.964413$ ✓ the printed deficit ratio. Mass datum: $125.20/118.00 = 313/295 = 1.061017$ ✓. Ordering census bookkeeping: $1+44+1+44+9+200 = 299$, closures $1+44+1+7+2+24 = 79$ ✓; the $6.6\sigma$ outlier claim reproduces as $(28.0-7)/3.2 = 6.56$. Bond-layer bookkeeping: $1568 = 128+1440$, $1440 = 32\cdot45$, $91\,125 = 45^3$, $288 = 36\cdot8$ ✓. The Lean corpus counts $190$ `theorem`+`lemma` declarations, which is the number the paper quotes — including the three non-ASCII names of the monoid hom, which a naive `grep` loses.

So none of my points below is about the paper's arithmetic. They are about what it says and how it is arranged.

## Major points

**M1 — The word "measured" carries two incompatible meanings, and one sentence is contradicted by the paper's own numbers.** Section 1(iii) asserts "No number in this paper is a mass, a mixing angle, or a coupling measured from nature", yet Section 2 uses the mass datum $125.20/118.00$ and Section 4.2 fixes a Peierls flux from the observed baryon asymmetry; both come from nature. Meanwhile "measured" is used throughout for *computed on the certified construction by an archived script* ("the measured splitting", "the measured dispersion exponent"). The method note defines *certified* and the exact/numerics boundary but never defines *measured*, and never says what nature's numbers are doing there. Fix: define the three words in one place, and state that nature's numbers enter only as declared inputs and never as derived outputs.

**M2 — The genre and the dimension of the result arrive too late.** The reader learns in the last line of Section 8 that the lattice unit is unfixed and that no number is a physical measurement; the lattice is described as "cubic", and its dimensionality is only implicit in $(q_x,q_y,q_z)$ and a "block Brillouin zone". A reader of a letters journal needs the genre in the first page: three spatial dimensions, discrete time, an existence-and-identity result about one specified construction, nothing fitted to experiment.

**M3 — One numerical reconciliation in Section 8 does not check as written.** "a GPU census of $4000$ random reorderings closes $537$, matching the $79$ of $299$": $537/4000 = 13.4\%$ against $79/299 = 26.4\%$. The quantity that matches is the random-shuffle subset of the Section 4.3 census, $24/200 = 12\%$; the $26\%$ figure includes the structured conjugacies that close by construction. Compare like with like.

**M4 — "The model has exactly five inputs" understates the parameter count.** The stage weights $\alpha_{ab}$ are $45$ real numbers, so the honest count is five *kinds* of input — $48$ real parameters plus one ordering plus the module representation. Since the paper's whole claim is that its inputs are declared, the count should be exact.

**M5 — The doubling framing is inconsistent inside one section.** Section 4.4 opens "The step transports with the doubling of a naive lattice fermion", and two paragraphs later states that the node set "is not the naive one" (twelve nodes, $\pi/2$-lattice momenta, net charge $-6$ rather than the naive eight and $-4$). Relatedly, "the Nielsen–Ninomiya theorem is satisfied, not evaded" needs one clause saying *which premise* is met, since a net index of $-6$ is not the $0$ a naive species count would give: the theorem's premise — one chiral mode with every partner gapped — is what fails here. Finally the flat-axis count conflicts with itself: "each with one exactly flat tangent axis" and "the third tangent axis is exactly flat at every node" against "the $M$-point stabilizer … the two flat tangent axes of Table 3". Describe the order-four site group by name (the node group is $C_{2v}$) instead of by an axis count.

**M6 — Section 7's headline negative is stated near-tautologically.** "if the word sums carried the $1/n!$ denominators … the multiplicity at $n=10$ would be $0.016272$; the verified count is $55326$, a factor $3.4\times10^6$ away": the ratio of a count to the same count divided by $n!$ is $n!$ by construction ($3.63\times10^6$), and $0.016272$ is $3^{10}/10!$, the *free word* count, not the survivor count. The comparison that carries content is against $1/(16\pi)$: the completed values are $0.01627$ (free words) and $0.01525$ (survivors) against $0.019894$, ratios $0.82$ and $0.77$. Give those.

**M7 — Section 7's orbit census is unreadable as printed.** Five counts ($a_{10}$, $b_{10}$, $11064$, $g_{10}$) appear with no definitions, and "$11064$ of exact size $5$ under the squared rotation" reads as a typographical slip beside $5512$. The artifact defines them ($a_{10}$ = orbits of survivors under cyclic rotation; $b_{10}$ = orbits of exact size $10$; $s_{10}$ = orbits of exact size $5$ under the squared rotation, whose order is $5$; $g_{10}$ = survivors fixed by the square), and they reconcile with $S_{10}$. Print the definitions and the sum rule, or drop the census to the two counts the argument uses.

**M8 — Theorem 11 is stated as a universal while the evidence shown is a recursion plus four gates.** "Every exact single-particle renormalization … none divides them, for any bond gate" is supported in the text by the Schur-complement recursion and by "three Haar-random $\mathrm{Spin}(10)$ gate realizations and the structured choice $R=G^\dagger$". State the hypothesis the recursion needs (the level-$1$ block is the Schur complement of the one-particle fiber; the angles enter only through products of hop matrices weighted by path counts) and label the four realizations as tests of the recursion, not as the proof.

**M9 — The Frobenius–Schur table is correct, but one sentence overstates the choice of signature.** "the choice $\mathrm{Cl}(10,0)$ is the real member whose Weyl split carries the Model": six of the eleven signatures are real, and the complex $\mathbf{32}$ splits as $\mathbf{16}\oplus\overline{\mathbf{16}}$ for every even dimension, so this is not a uniqueness theorem the paper proves. The signature is an input, justified by a compatibility — certified generators realizing the real form, together with the $\mathbf{16}\oplus\overline{\mathbf{16}}$ that carries the Standard Model embedding — and the classification should be cited [28,29] as the source of that compatibility.

**M10 — Machine residuals are printed to sixteen significant digits in about forty places** ($3.412665739753481\times10^{-16}$, $2.7755575615628914\times10^{-16}$, …). The digits are not information: four significant digits are honest and the text becomes far easier to read. Keep full precision only where the digits are the point — $0.3000000000000001$ against the expected $0.3$, $44.99999999999993$ against $45$, the slope $32.000000000000114$ against the module dimension.

**M11 — Two passages carry too much at once.** The Cartan-charge paragraph of Section 4.3 contains an exact Gaussian-integer identity, a $62\,832$-angle census, a plateau width, a flatness order of $12$, a coordinate-line statement and the $K_{10,10}$ pair graph: eight claims, no figure. Section 8's "Answers and named residuals" block is a single paragraph of seven hundred words covering five independent items that the same section has already labelled. Section 6.4 (tensor factorization, Burnside rank $25$, the $12$-face $I_h$ cell, the $160 = 5\times32$ scaffold of rank $55$) is appendix-grade material inside the body of a letters paper. Split the first two; compress the third.

## Minor and editorial points

**m1 — Title.** Thirty words, "exact" three times, and "the cosine traced bond weight" is opaque out of context.

**m2 — Abstract.** About three hundred and thirty words with sentences running past a hundred and twenty; it also reports the *destruction* rate of the ordering census ($220/299$) without its *survival* rate ($79/299$), which is the more surprising number and the reason the ordering is unselected.

**m3 — Table 1.** State which of the eight coefficients are non-trivially checked: $\mathrm{SU}(2)^3$, gravitation$^2\times\mathrm{SU}(2)$ and gravitation$^2\times\mathrm{SU}(3)$ vanish for representation reasons, so "all eight vanish" mixes five results with three tautologies. Print the exact values in the column and put the float floor in the caption; the current mixture of "$0.0$" and "$2.2\times10^{-16}$ (float floor…)" in one value column is confusing.

**m4 — Table 4** begins at $n=8$ with no stated reason; give the enumeration window.

**m5 — "elected"** (twice in Section 4.3) is a political metaphor where "selected" is meant.

**m6 — Section 1(ii):** "the scale-separating number of *any* lattice approach to the Standard Model" overstates; the hierarchy problem is not the loop factor alone.

**m7 — Section 1's** "Why this object matters for physics is one sentence, since the paper itself develops no phenomenology:" is meta-commentary. Print the sentence.

**m8 — Figure numbering is dual and undocumented.** The source cites Figs. 31, 32, 33 — the numbering of the companion long paper, whose figure files these are — while the typesetter emits them as Figs. 6, 7, 8 and resolves the cross-references to the local numbers. The printed reader sees correct numbers, but the authoring convention is invisible and fragile: a prose cite must name the file number, and a sentence that mentions a local number in the form "Figs. 6 and 7" is silently converted into two cross-references to non-existent targets. State the convention once in Appendix A.

**m9 — A common misreading worth heading off in Section 2:** the state space is complex; the "real form" of Section 4.2 is a property of the module's intertwiner, not of the state space.

**m10 — References** are in order and the entries I checked are accurate (Nielsen, *Phys. Lett. B* **105**, 219; Atiyah–Bott–Shapiro, *Topology* **3**, 3; Pólya, *Acta Math.* **68**, 145; Kogut–Susskind, *Phys. Rev. D* **11**, 395). Two entries are arXiv-only [11,16]; cite the journal version where one exists. The keyword list should name lattice gauge theory.

**m11 — Section 9** repeats Section 8; acceptable in a letters paper, and the closing sentence is the best line in the manuscript.

## What I would not allow to change

The practice of printing every deviation and naming every input; the refusal to call the loop factor derived; the display of the doublers instead of their concealment; the empty singlet kernel stated as an obstruction with the Elitzur analogy explicitly marked as rhetorical rather than logical; and the appendix's separation of what the proof kernel closes from what rests on a compiled evaluator, which is stated as counts ($0$ of $40$ sites for plain `decide`, $4$ of $17$ for `norm_num`) rather than as a claim.

## Disposition of the points (applied, with verification)

| point | change | where |
|---|---|---|
| M1 | *certified* / *measured* / *exact* defined in one paragraph; nature's numbers declared as inputs, never derived outputs; Section 1(iii) restated consistently | §1 method note, §1(iii) |
| M2 | genre and dimension stated in §1 and in the Conventions: three spatial dimensions, discrete time, existence-and-identity result, no fit to experiment | §1, §2 Conventions |
| M3 | $537/4000 = 13.4\%$ now compared with the $24/200 = 12\%$ shuffle subset and explicitly not with the $26\%$ of the $79$ closures | §8 *Ordering* |
| M4 | "five kinds of input … $48$ real parameters and one ordering" | §2 Inputs |
| M5 | "a doubler spectrum: twelve gapless nodes, not the eight of a naive nearest-neighbour fermion"; the Nielsen–Ninomiya premise named as what fails, net index $-6$; site group given as $C_{2v}$ of order $4$ instead of an axis count | §4.4, §8 Doubling |
| M6 | the factorial negative restated as $3^{10}/10! = 0.01627$ and $S_{10}/10! = 0.01525$ against $1/(16\pi) = 0.019894$ (ratios $0.82$, $0.77$); the tail ratio $2.8\times10^{-5}$ printed | §7 |
| M7 | the Burnside letters defined, $s_{10} = (S_{10}-g_{10})/5$, and the sum rule $5512\cdot10 + 40\cdot5 + 2\cdot2 + 2\cdot1 = 55326$ printed | §7 |
| M8 | Theorem 11's hypothesis stated; the four gate realizations labelled as tests of the recursion | §6.3 |
| M9 | the signature given as an input justified by a compatibility, with the classification cited; no uniqueness claim | §4.2 after Table 2 |
| M10 | every machine residual quoted as $X.XXX\times10^{-n}$ (four significant digits); $16$-digit forms kept only where the digits are the point | throughout |
| M11 | the Cartan-charge paragraph split in two; Section 8's five open items given one labelled paragraph each; §6.4 compressed | §4.3, §8, §6.4 |
| m1–m7 | shorter title; abstract rewritten (with the $79$ of $299$ survival rate); Table 1 caption and value column; Table 4 window; "selected"; "a lattice approach"; meta-sentence dropped | abstract, §1, Tables 1 and 4, §4.3 |
| m8 | the dual figure-numbering convention stated in A.2, and no prose sentence introduces a bare "Figs. 6 and 7" that the typesetter would resolve | Appendix A.2 |
| m9–m10 | complex state space vs real intertwiner stated in §2; keyword added | §2, keywords |

Verification after the last edit: `publication/build.sh` returns 0 with its `OK:` line; the LaTeX log has **no error** and **no undefined reference**; the PDF is 17 pp, prints Figs. 1–8 and Tables I–VI, and all textual figure cites resolve to the local numbers (1, 2, 3, 4, 5, 6, 7, 8); Sections 1–9 carry no source identifier (all of them are in Appendix A.3, as before); the pre-submission certification replay `V554_certification_papier_exact` returns `CERTIFICATION-PAPIER-EXACT-VERT` with guards 7/7. Two float warnings remain, both placement only: Table 5 is 48 pt taller than a page's reserved float group (pre-existing), and the new Table 6 is placed as a deferred float; nothing is dropped from the text.

## Addendum — three reader questions, answered in place (2026-11-29)

The eleven major points, the eleven editorial points and their disposition above are
the record of the round they were written for; they are not rewritten here. This
addendum answers the three questions a reader of this report puts to the manuscript
as it now stands, and gives the provenance each answer rests on.

**Is the Table-3 charge book compatible with the octahedral symmetry?** It is not a
book of symmetry at all, and Section 4.4 now says so beside the table. The twelve
directions are one orbit of the $48$-element octahedral signed-permutation group with
a Klein four-group site group (`oh_order_48`, `shell_stabilizer_is_4`,
`LEAN/CL10/Openings.lean`), and the only admissible $\{\pm1\}$ characters of that
orbit are the trivial one and inversion parity: an equivariant sign book would be
constant (sum $\pm12$) or opposite on $\pm q$ pairs (sum $0$). The printed book is
three $+1$ and nine $-1$ for a sum of $-6$ — neither. Nor is equivariance expected:
the step's octahedral equivariance is *measured broken* off $\Gamma$
(`cl10/supercell.py:cubic_equivariance` — exact at $\Gamma$ at $1.1\times10^{-16}$,
broken at $1.40\times10^{-1}$ on the $M$ momenta, $1.46\times10^{-1}$ at $R$,
$1.07\times10^{-1}$ generically), and the charge is a slope sign at those momenta:
`LEAN/bz_residuals.py` prints `chirality_convention` as "sign of the product of the
two non-flat tangent slopes (V63_bz_chirality), assignable where those slopes are
linear".

**In what sense is there a chiral fermion?** Two senses, kept apart in the text. The
proven one is the internal Weyl split $\mathbf{16}/\overline{\mathbf{16}}$ of
Theorem 1. The measured one is the twelve node charges of magnitude $1$ on the face
shell (`node_charge_magnitude_homogeneous`, `LEAN/CL10/Limits.lean`) — a two-dimensional book of signs, not an index. The light point $\Gamma$ carries no two-axis
charge of its own: `LEAN/bz_residuals.json` → `light_mode.chirality_status` reads
"not assignable at Gamma: the gap is quadratically flat (exponent 2.00), so there is
no Fermi velocity and no two-axis charge; the node charges of the M star (chiral sum
-6) are the certified book", and its `dispersion_exponent` is
$1.9999937052967163$.

**Is the face-shell weight $2$ swept or forced?** Forced, and the balance is now
printed in Sections 2 and 8. For the star's quartic moment written
$A\,(e\!\cdot\!e)^2 + B\sum_i e_i^4$, the anisotropic coefficient is
$B = 2\,w_{\rm ax} - w_{\rm face} - \tfrac{16}{9}\,w_{\rm coin}$, so degree-four
isotropy is the integer balance $18\,w_{\rm ax} - 9\,w_{\rm face} - 16\,w_{\rm coin} = 0$;
at the declared corner weight $0$ that forces $w_{\rm face} = 2\,w_{\rm ax}$, and
`w_face_ratio_is_two` decides $18\cdot 1 - 9\cdot 2 - 16\cdot 0 = 0$
(`LEAN/CL10/Remedy.lean:160-166`), with `quartIso_improved` measuring the
cancellation on the four non-coplanar directions. What the construction declares is
the corner weight and the shell list, not the ratio. The only weight swept anywhere
in the repository is the Wilson bond weight (`LEAN/bz_residuals.json` →
`wilson.coeff_sweep`, $w = 0.1$ to $1.0$), which is an input of the bond term and not
a property of the module.

**What the manuscript reads now** (measured, not assumed): `wc -l doc/paper_exact.md`
= `455` lines, and the build prints `Pages: 22` for
`publication/paper_exact.pdf`; the `17` pp and `190` declarations quoted in this
report's header are those of the round above. Guards after the last edit:
`V554_certification_papier_exact` → `statut CERTIFICATION-PAPIER-EXACT-VERT (gardes
7/7)`, exit `0`, with `t2_manuscrit` `hors_liste: []` and `nombres_ge_6_chiffres: 32`.

**Bibliographic note (same date).** Two reference identifiers did not resolve:
`arXiv:1001.2407` is Sidoli *et al.*, "New results with Swift on Supergiant Fast
X-ray Transients" (astro-ph, arXiv API), and no arXiv record matches
`au:Gottesman AND ti:"chiral quantum walks"` — entry [11] is now T. Farrelly, *Quantum*
**4**, 368 (2020); `arXiv:quant-ph/9409017` returns 404 and INSPIRE holds no record for
it or for that title — entry [16] is now B. Schumacher and R. F. Werner, "Reversible
quantum cellular automata," `arXiv:quant-ph/0405174` (2004). The list stays at `39`
entries and the numbers [11] and [16] are unchanged. The abstract is one paragraph of
`341` words, as the APS style requires.

Four more entries were corrected against Crossref and INSPIRE metadata on the same
date: Kaplan's first page is `342`, not `348` (PLB **288**, 342 (1992), hep-lat/9206013);
Narayanan–Neuberger's title is "A construction of lattice chiral gauge theories"
(NPB **443**, 305 (1995)); 't Hooft's naturalness talk sits in *Recent Developments in
Gauge Theories* (Cargèse 1979), NATO ASI Series B **59**, 135 (Plenum, 1980), not in
Lecture Notes in Physics 90; and the Margolus entry is the Crossref-verified
"Physics-like models of computation," *Physica D* **10**, 81 (1984) — the printed
*Physica D* **45**, 72 (1990) has no record in Crossref or INSPIRE. The bibliography
now carries its own verified DOI map (`publication/doi_paper_exact.json`, `22` DOIs of
`39` references, regenerated by `fetch_dois.py ../doc/paper_exact.md
doi_paper_exact.json`), so the compiled reference list links to the papers it names:
before this pass the build injected the consolidated paper's DOIs by number, and
`34` of the short paper's `39` links pointed elsewhere.
