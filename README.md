# CL10 — Causal Clifford Theory: a quantum cellular automaton on Cl(10,0)

**Mohammed Haouach** — independent researcher  \haouach.mohammed@gmail.com\

[![ORCID](https://img.shields.io/badge/ORCID-0009--0006--2907--0530-A6CE39?logo=orcid&logoColor=white)](https://orcid.org/0009-0006-2907-0530)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23321106.svg)](https://doi.org/10.5281/zenodo.23321106) [![Release](https://img.shields.io/github/v/release/MohammedHAOUACH/CL10?label=release)](https://github.com/MohammedHAOUACH/CL10/releases) [![License: CC BY 4.0](https://img.shields.io/badge/License-CC_BY_4.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

## Publication & citation

| | |
|---|---|
| **Concept DOI** — always resolves to the latest Zenodo version | [10.5281/zenodo.23321106](https://doi.org/10.5281/zenodo.23321106) |
| **Archive DOI** — the archived Zenodo snapshot (Preprint, CC BY 4.0) | [10.5281/zenodo.23321228](https://doi.org/10.5281/zenodo.23321228) |
| **Zenodo record** — the archived v1.0.2 snapshot: four paper PDFs (consolidated + the three then-companion papers) + the source archive | [zenodo.org/records/23321228](https://zenodo.org/records/23321228) |
| **GitHub release** — the consolidated PDF + the journal PDF as assets, + source archives | [v1.2](https://github.com/MohammedHAOUACH/CL10/releases/tag/v1.2) |

```bibtex
@misc{haouach2026cl10,
  author = {Haouach, Mohammed},
  title  = {Causal Clifford Theory (CL10): a quantum cellular automaton on
            Cl(10,0) --- Standard Model kinematics, exactly unitary causal
            dynamics, and a lattice gravitational sector},
  year   = {2026},
  doi    = {10.5281/zenodo.23321106},
  url    = {https://doi.org/10.5281/zenodo.23321106},
}
```

**Licence.** Everything in this repository — code, documentation, papers and
figures — is under the **CC BY 4.0** licence ([LICENSE](LICENSE)), the same
licence as the [Zenodo record](https://zenodo.org/records/23321228).

**The root object.** The theory is a unitary quantum cellular automaton (QCA)
on a Planck lattice whose 2x2x2 cells carry the $36$-level cell module of Axiom 1 — the
$32$-dimensional Dirac module of $\mathrm{Cl}(10,0)$ (ten mutually anticommuting
generators) and two neutral singlet sectors, each a conjugate pair of levels: $A$ at
ladder rung $3$ (the seesaw partner) and
$B$ at rung $10$ (the dark matter), with an exact $B$-parity — on eight sub-sites
(on-site space $\mathbb{C}^{288}$), updated by one six-stage product of
$\mathrm{Spin}(10)$ plane rotations and swap-rotations, the singlet pairs carrying their
rung masses as on-site phases.

What the root gives **with no added field** (demonstrated, §§3–7 of the paper): the
$(1{+}3)$ Minkowski subalgebra (time $=h_1$, space $=i\,h_{2,3,4}$ — the light
cone is a GUT sub-algebra); the 16-component Weyl module = one SM generation
with all eight anomalies cancelling; the **45** adjoint containing the twelve
gauge bosons; the $5/3$ hypercharge normalisation; exactly unitary dynamics
($\det U = 1$, $\pm$-paired spectrum, exact matter/antimatter spectral mirror)
with front speed exactly one cell per stage. The **closure axiom** — the update
must be an element of the root — quantizes the rotation angle to
$g \in \{\pi/2, \pi/4\}$: the fundamental step has order 8 and the on-site
update has **zero continuous unfixed numbers**.

What is **not** derived from the root, stated plainly: the gravitational sector
adds the metric $g_{\mu\nu}$ and $G = 1$ by hand; the electroweak/Planck
hierarchy, the DM mass and the neutrino ladder are organised by one loop-factor
**ansatz** $(1/16\pi)^n$ with fitted coefficients; the Born rule, the
spin–statistics identification and the split-node set are declared inputs.
Every headline number carries a provenance class — *algebraic*, *conventional*,
*fitted*, *conditional* or *open* (the audit, Section 13 of the paper).

## What carries the proof

Two layers, kept apart on purpose.

The **certified core** is the short exact-identities paper
([`doc/paper_exact.md`](doc/paper_exact.md), built to
`publication/paper_exact.pdf`) and the Lean 4 formalization of the same
statements ([`LEAN/`](LEAN/README.md)): **586 theorems + 20 lemmas = 606
declarations, 0 `sorry`**, of which 359 close by kernel `decide`/`norm_num`, 164
by `native_decide` and 83 by an ordinary tactic. Its checks carry no numerics and
need no card - `lake build`, the declaration census, `number_audit`, `V554` - and
all are green on the current tree: `Build completed successfully (18300 jobs)`,
`606 359 164 83 0`, `PASS` on both manuscripts, `CERTIFICATION-PAPIER-EXACT-VERT
(gardes 7/7)`. Seven of that paper's eight figures redraw **byte-identical** under
`CL10_BACKEND=numpy` (the kernel map — number 8 of the short paper, `doc/figures`
number 32 and its `publication/figures_extra` double, redrawn in explicit numpy at
suites 24, 25 and 28 — are not), so the whole core reproduces on a machine with no GPU.

The **phenomenology** is the consolidated paper's layer: the 491 experiments of
[`experiments/`](experiments/README.md) — measured numbers with named residuals,
pre-registered and replayed, but not of the same rank as the identities above.
Its rollup is labelled, not polished: the current one records **480 PASS of 491**,
ten experiments rendering their own recorded negative verdict and one artifact
retired, so the runner's hard-tier line reads `FAILED`.
[`doc/reproduction.md`](doc/reproduction.md) states exactly what a machine without
the pinned card can reproduce.

## The paper

The work is published as **one consolidated paper**: [`doc/final_publication.md`](doc/final_publication.md) · [PDF](doc/final_publication.pdf) — the full construction, its measured consequences, the parameter audit and the open problems, in a single unified text — plus a REVTeX two-column journal build, [`publication/publication.pdf`](publication/publication.pdf).

A short exact-identities paper states the machine-checked theorems: [`doc/paper_exact.md`](doc/paper_exact.md) · [PDF](publication/paper_exact.pdf). Its exact-arithmetic layer is formalized in Lean — [`LEAN/`](LEAN/README.md), 606 theorems and lemmas, `lake build` green, no `sorry`; its five open items carry derived answers and GPU-measured named residuals (`LEAN/census_order.py`, `LEAN/bz_residuals.py`, `LEAN/sector_letters.py`).

The compiled PDF (`review/tools/build_pdfs.sh`) is an asset of the [v1.2 GitHub release](https://github.com/MohammedHAOUACH/CL10/releases/tag/v1.2); the [Zenodo archive](https://zenodo.org/records/23321228) holds the v1.0.2-era snapshot.

## Selected results

All 33 figures are **computed from the construction** — `python3 -m make_figures`,
no hand-entered data ([make_figures/README.md](make_figures/README.md)); each is
placed in the paper and validated by the named experiment
([experiments/README.md](experiments/README.md)).

| | |
|---|---|
| <img src="doc/figures/fig3_one_object_32spectrum.png" width="440"><br>**Fig. 3 — the one object**: the 32-level on-site QCA spectrum and its invariants ([`V43`](experiments/spacetime_matter/V43_qca_spectrum)). | <img src="doc/figures/fig1_young.png" width="440"><br>**Fig. 1 — the Young double-slit as a single-electron measurement** on the automaton (the Tonomura flow): the wave + collapse run of `simulation/young`. |
| <img src="doc/figures/fig2_hydrogen.png" width="440"><br>**Fig. 2 — hydrogen driven by the CL10 lattice photon**: resonant $1s\to 2p$ absorption, the $296^3$ GPU run ([`V62`](experiments/phenomenology/V62_hydrogen_production), §6). | <img src="doc/figures/fig17_ladder_of_scales.png" width="440"><br>**Fig. 17 — the ladder of scales**: one loop factor $(1/16\pi)^n$ organises the four scales — the ansatz, its fitted coefficients named (§12). |
| <img src="doc/figures/fig20_desert_unification.png" width="440"><br>**Fig. 20 — the desert solution**: three $10\oplus\overline{10}$ pairs + one $(1,2)$ pair meet at $M_X = 1.8\times10^{16}$ GeV — at the cost of two fitted thresholds (§13.4). | <img src="doc/figures/fig8_isotropy_search.png" width="440"><br>**Fig. 8 — the isotropy search, a computed failure**: no isotropy point exists on the full Wilson family ([`V115`](experiments/dynamics_spectrum/V115_cone_isotropy)) — reported as O9/F1, not hidden. |

## The layout

```
CL10/
├── pyproject.toml            # deps: kingdon, einops, jax[cuda13], cupy-cuda13x
├── doc/
│   ├── README.md           # the paper tree: what each file is, the dependency direction, the build commands
│   ├── final_publication.md  # the consolidated paper
│   ├── *.pdf                 # the compiled paper
│   ├── facts_ledger.md       # the facts ledger (exact constructions, numerical protocol, reproducibility)
│   ├── api.md                # the complete CL10 API reference
│   └── figures/              # the 33 publication figures — 30 for the consolidated paper, 3 for the short one (make_figures/; fig 1 = young QCA, fig 2 = hydrogen product)
├── review/                   # the manuscript pipeline + the provenance guard
│   ├── README.md            # what each tool does
│   ├── pre_registrations.md  # the pre-registration record: every experiment's question, object class and branch words, written and committed BEFORE the run
│   ├── tools/
│       ├── fit_tables.py     # per-table column widths from content (sqrt(L) balance + longest-word floor)
│       ├── fix_tables.py     # post-pandoc: atomic table cells (no mid-row page splits), repeated headers
│       ├── build_pdfs.sh     # fit_tables -> pandoc -> fix_tables -> xelatex x2 -> doc/*.pdf
│       └── number_audit.py   # every decimal the manuscripts print, traced to an artefact
├── publication/              # the REVTeX 4.2 journal build of the consolidated paper (alt pipeline)
│   ├── README.md             # the pipeline, the files, the prerequisites, the checks after a build
│   ├── build.sh              # preprocess -> pandoc -> pdflatex x3 -> publication.pdf
│   ├── preprocess.py / filter.lua / template.tex / fetch_dois.py / doi.json
│   └── publication.pdf
├── LEAN/                    # the Lean formalization of the exact paper's identities (606 theorems and lemmas, no sorry; see LEAN/README.md)
│   ├── CL10.lean / CL10/   # Basic (monomial layer), Clifford, Step, Matter, Link, Words, Composite, Loop
│   └── export_data.py      # reads the certified data out of cl10/ into Data.lean
├── make_figures/             # the figure generators: `python -m make_figures` regenerates all 34 (see make_figures/README.md)
│   ├── __init__.py           # the registry in paper order + GPU pinning + the V62 subprocess (fig 2)
│   └── algebra/scales/couplings/dynamics/residuals/style .py
├── cl10/                     # the library: 46 modules on one core (GPU-first, CPU-fallback)
│   ├── engine.py             # the single computation core: the backend choice, the array type, the primitives (matmul/einsum/roll, the spectral operators, the integrator) and the GPU/host routing policy
│   ├── config.py             # the configuration loader: reads config.yaml, applies the environment, exposes CFG
│   ├── config.yaml           # ONE file for the numbers: backend policy, routing thresholds, pool, physics + SM inputs, angle branches, desert thresholds, tolerance bands
│   ├── coupling.py           # the one parameter of the step: the root-clock angle (closed pi/4, the default; implemented 1/5 and half pi/2 are reference angles) and the two coupling readings (alpha_10 = g^2, g_0 = 1/8) - the readings are conventions, Section 13
│   ├── parpool.py            # the forked process pool the experiments batch through (pool: in config.yaml, CL10_NJOBS)
│   ├── clifford.py           # the Cl(10) root (the 10 generators, the 1024)
│   ├── spacetime.py          # the (1,3) inside the GUT (time+space GUT dirs)
│   ├── matter.py             # the 16 Weyl + 16-bar + the anomaly cancellation
│   ├── gauge.py              # the 45 + the 5/3 unification + gauge-gravity
│   ├── qca.py                # the (1,3) metric field + the on-site QCA factor (the 3+1 evolution: einstein / gravity / numrel)
│   ├── u10pred.py            # the headline numbers (proton, seesaw, families)
│   ├── sm_qca.py             # the full SM QCA (the 45 plane rotations at g_10)
│   ├── cell.py               # THE cell, one definition: the 32-D Cl(10,0) Dirac module S plus the singlet sectors A (rung 3, seesaw) and B (rung 10, dark matter), B-parity exact, rungs as on-site phases loop^n = m/M_P (Axiom 1; self-test + V196)
│   ├── supercell.py          # the automaton: the cell is the 2x2x2 block (8 sub-sites x the 36-level cell module = C^288; the 32-level spinor block carries the geometry), the one time-independent six-stage step (internal layer + staggered bond stages), the exact Bloch matrix M(q) on the block zone, the causal radius (V36)
│   ├── altcell.py            # the alt-cell library: the generalized signatures and cells the icosahedral shift-module censuses run, without touching clifford/sm_qca/supercell
│   ├── starcell.py           # the star module: the committed step with the icosahedral star substituted for the cubic shift module (V214-V217)
│   ├── spincell.py           # the icosahedral star cell with a Clifford bond layer: the non-factorizing step candidate (V225-V228)
│   ├── continuum.py          # does the root have a rotation-invariant infrared? the three algebraic facts that decide it (V212, V213)
│   ├── smatrix.py            # the S-matrix of the QCA (V41): the first processes
│   ├── qca_spectrum.py       # the 32-level QCA spectrum: the one object + its invariants (V43)
│   ├── unification.py        # the 5/3, the coupling readings from the root (V38, conventions), the running
│   ├── electroweak.py        # the QCA step -> the SM effective action; sin^2 = 3/8 as the GUT boundary condition (not a prediction)
│   ├── family.py             # the 3-family construct + the 3-generation QCA step (V26)
│   ├── yukawa.py             # the democratic rank-1 3x3 ({3,0,0}) + the tribimaximal PMNS
│   ├── qcd.py                # the QCD area law + the linear potential (sigma = 1 in Planck units)
│   ├── holo.py               # the holographic area law (the entropy scales with area)
│   ├── baryogenesis.py       # the Sakharov audit + the BDP washout (V106, V125)
│   ├── cosmology.py          # the cosmology (the O1 vacuum cancellation, the hierarchy)
│   ├── cosmology3.py         # the unified cosmology (dark matter + dark energy + antimatter) + the DM scale
│   ├── einstein.py           # gravity: the Riemann curvature, the EH action derived from the QCA dynamics (V37)
│   ├── nonlinear_gravity.py  # the 4-D non-linear gravity (analytic de Sitter): the full Riemann + Einstein tensor — the analytic reference
│   ├── gravity.py            # the 4-D non-linear gravity (V50): the general Riemann/Ricci/Einstein/Kretschmann COMPUTED from any metric (2-route verified), the black hole recovered by computation, the discrete EH action (G = 1, dynamics <- action), and the non-linear (state-dependent) QCA metric evolution
│   ├── numrel.py             # the 3+1 BSSN/Z4 numerical relativity (V51, O9): the 2-route 0-row, the constraints, Z4 damping
│   ├── cpt.py                # the CPT theorem (the 16/16-bar are CPT conjugates)
│   ├── lattice_rg.py         # the QCA lattice RG: the S-matrix to the cross-sections (O9)
│   ├── yukawa_3x3.py         # the 3-gen Yukawa mass matrix: the democratic base (V45, O6) + the quark CKM, honestly (V49)
│   ├── parameter_audit.py    # the parameter audit (V52): the 2-route root, the 16/16-bar spectral mirror, the CP-odd theorem, the provenance table
│   ├── hier_exponent.py      # the hierarchy exponent -17 = the 10-loop factor (10 = n_gen) (V53, O8)
│   ├── dm_wimp.py            # the sub-Planck DM scale = the 10-loop WIMP scale, M_P*(1/16pi)^10 = 118 GeV; its carrier is the cell singlet B (cl10/cell.py), the portal strength open (V54, O7)
│   ├── eta_cp.py             # the CP-violating factor = the 2-loop factor (1/16pi)^2 (V55, O5)
│   ├── g10_selection.py      # the 1-loop data check of the angle reading (V56, O4: the data prefer n = 7, so 1/n_qubits is a convention)
│   ├── neutrino.py           # the 2-step seesaw on the 10-loop ladder; the ladder value is excluded by sum m_nu (V57, O2, F3)
│   ├── uvrunning.py          # the UV-bounded discrete RG: the coarse-graining tower U^(2^p) is bounded (no Landau pole); the coupling values stay open (O4)
│   ├── four_limits.py        # the four limits and their common object (V59): bookkeeping that groups the residuals, not a derivation
│   └── paths.py              # the experiment-path resolver: an experiment is addressed by name, never by category
├── experiments/              # the verification program: 489 numbered experiments in 17 categories — each with its pre-registration, its script and its JSON verdict next to the code; the provenance registry every printed number replays from (the 3 of `alt_step` are exploration; retired experiments live in the git history)
│       ├── algebra_root/     # the root, the 36-level cell definition (V196), the closure of the coupling, the provenance audit
│       ├── spacetime_matter/ # the (1+3) subalgebra, one anomaly-free generation, the 45, the mirror, the flavour structure
│       ├── dynamics_spectrum/ # unitarity, the causal radius, the n-particle sector, the doubling, the node geometry, the cone isotropy no-gos (V115/V118/V142), the graviton content, the continuum census, the icosahedral shift module (V212–V217, V219, V220) and its covariant Clifford-bond cell (V225–V228), the paired-sector reality-interface and interaction cuts (V366–V372)
│       ├── gauged_layer/     # the adjoint bond layer: Gauss, the centre obstruction, the area law, confinement, the dressed-gate quintet (V140/V141)
│       ├── gravity/          # the discrete EH action, curvature from any metric, 3+1 evolution, the metric-as-bilinear content theorem and the committed exact-cone generator (V208)
│       ├── scales_loopfactor/ # the closed-loop factor and its weight functional, the angle-selection census, the ladder length, the composition law, the rung arithmetic, the module's closed-word census and K0 rung labels (V218, V221)
│       ├── couplings_unification/ # alpha_10 = 1/25, the desert solution, the proton lifetime, the supplier search
│       ├── neutrino/         # the seesaw ladder, the 1/3 candidate, the protection, the Delta L = 2 no-go
│       ├── cosmology_darkmatter/ # the 118 GeV ladder mass and its carrier (the cell singlet B), the spinor-module no-go, the relic abundance, the portal
│       ├── baryogenesis/     # the Sakharov audit, the asymmetry product, the washout, the real-form obstruction
│       ├── family_number/    # why the count 3 is an input, and what its symmetric alternative costs
│       ├── phenomenology/    # the 296^3 hydrogen run (Fig. 2)
│       ├── pillar_surgery/   # bounded surgery of the four pillars: the clock, the root signature, the lightcone dictionary, the four-scale ledger (V308-V314)
│       ├── theory_hunt/      # the hunt for the closest theory: quantizer census, weight double-contact, selection conjunction, five-contact ledger (v1 + v2 with the supply slots), rung-weight census, sector-sum and resummation supply tests, cone decoration census, joint-centre rung-17 test, channel-triple test, dictionary bridge theorem, the six open-problem closure censuses, the clock-transcendence test, the clock-closure rigidity theorem, and the named-clock-root census (V315-V335)
│       ├── root_rebuild/     # the root rebuild and the elected theory: the 2/5 root and 2I engine (V336-V338), the icosahedral cell and its nodes, contacts and clocks (V339-V344, V349), the 12-face closed sphere and its engine transplant (V345-V348), backreaction fixed points and the one-loop inverse sector (V350-V353), the elected theory — uniqueness at the fifth and the one-dial build (V354-V355), and the pentagon engine rebuild — the closure-free clock, the built engine and its gap, the extended pentagrid gapless verdict (V356-V360), and the rhombic dodecahedral cell — exactly gapless, its complete engine built, the elected battery ruling it not the clock (V361-V362), and the Escher stellation of that cell — tips and notches exactly complementary, a mechanically keyed perfect tiling (V363) — and the tension ledger certifying the elected dial unnamed by any pair of published named quantities (V364) — and unnamed even as an algebraic invariant of its own dressing machinery (V365) — and the module-replacement tribunal and the carrier arc (V377-V382) — and the cubond arc: the exact Clifford bond engine on the certified algebra (V383), its certified ladder functional lifted to the engine (V384), the engine's content census (V385), chiral-continuity ledger (V386), doubler masses under the engine's own Wilson selection (V387) and the Standard-Model pattern test of the selected content (V388)
│       ├── beyond_step/      # the lattice-sum scope of the composite door and the dressed class: full-lattice pair plus string (V373), the threshold scan (V374), the dressed-spectra contact census (V375), the CP-odd theorem on the dressed class (V376)
│       ├── alt_step/         # exploration: the root-swap cone searches at the root's own clock (V191, V192, V201)
│       └── README.md         # every experiment, its verdict, and the paper section it validates
├── simulation/               # the 3-D visualizations on the CL10 engine
│   ├── README.md             # the three simulations: what each shows, what is CL10 and what is input, the shared conventions
│   ├── young/                # the Young double-slit as a single-electron measurement (Fig. 1)
│   ├── hydrogen/             # the 3-D hydrogen atom + the CL10 photon (Fig. 2): the levels are the real Rydberg eigenstates (an INPUT), the photon is the CL10 free massless field; the video/stills are `python -m simulation.hydrogen`, the Fig. 2 panels are the V62 product
│   └── blackhole/            # the black-hole visualization (`python -m simulation.blackhole`)
├── run_validation.py         # the runner: fingerprint-gated (only new/changed re-run; --full re-runs all 489), writes the hard-tier verdict
├── run_figures.sh            # the 33 figures on the pinned GPU card (aborts if the card is too full for cupy)
└── results/
    ├── README.md                   # what is tracked (the verdicts) and what is regenerable (the logs)
    ├── validation_summary.json     # the full-suite rollup: one entry per experiment + the hard-tier verdict
    ├── validation_fingerprints.json # the SHA-256 baseline the incremental gate re-runs against
    └── <run logs, git-ignored>     # run_log.txt, figures_run_<date>.log, crashes/<Vxx>.log
```

## The engine: GPU-first, one core, one configuration file

`cl10/engine.py` is the **single** computation core. It picks the backend at
import time — **CuPy** (GPU) when available, else **JAX** (XLA/GPU, with
float64 enabled), else **NumPy** (CPU) — and exposes one array type `E.Array`
plus the primitives every experiment and every module uses (matmul, `einsum`,
`roll`, the spectral operators, the QCA step, the integrator). All of `cl10/`
and `experiments/` go through this one core, so the whole theory runs on the
**RTX 3090** out of the box and degrades to CPU cleanly.

**One file holds the numbers.** `cl10/config.yaml` (loaded by `cl10/config.py`)
carries the backend order, the free-memory gate, the probe sizes, the routing
thresholds, the process-pool shape, the physics and Standard Model inputs
($M_{\rm Pl}$, $M_Z$, $v_{\rm EW}$, $\Omega_{\rm DM}h^2$, the beta-function
coefficients, the loop factor), the angle branches, the desert thresholds and
the shared tolerance bands. Edit a value there and the engine, every library
module, the experiments that use those inputs (they read the library constants:
`u10pred.M_X_DESERT`, `dm_wimp.OMEGA_OBS`, `eta_cp.DELTA_B_OBS`, `u10pred.LOOP`,
`u10pred.V_EW`, `coupling.G10`) and the entry points (the runner's `--jobs`,
`run_figures.sh` gate, the figure generator's own gate) follow — no file-by-file change. Every measured constant
is written ONCE, at its best published precision (PDG 2024, CODATA 2022, Planck
2018): no experiment carries a second rounding of the same quantity. Precedence:
environment, then the YAML, then the built-in defaults. The one deliberate exception: **which
physical card** is pinned by the simulation panels (`gpu:` in
`simulation/*/config.yaml`), which also own their scene parameters.

**Where the work runs is a policy, not an accident.** The primitives work
**where the data lives**: a device array is never pulled to the host by
`np.roll`/`np.einsum` — without that rule a device array is pulled to the host
by those calls and the real-space automaton runs on the CPU whatever the backend is; a host array is never pushed to the device.
The linear algebra (`eigvals`, `eigvalsh`, `eig`, `det`, `inv`, `norm`,
`matrix_rank`) is routed by the configured size thresholds: above
`routing.eig_gpu_min_dim` it runs on the device, below it on the host, because
that is **measured** on this host — a CuPy call on a 128×128 matrix costs
~50 ms against ~8 ms for NumPy, and CuPy has no batched eigendecomposition, so
the many-small-matrix work (the per-bond Bloch grids of V186/V187) is host work
parallelised by `cl10/parpool.py`. `E.route_report()` prints the policy.

Environment switches the code actually reads (they override the YAML):
`CL10_BACKEND=numpy|cpu` (force the CPU core; `cupy`/`jax` pin a GPU core — a
pinned GPU core never falls back: if the card cannot host it, the run fails
loudly rather than reporting a GPU verdict computed on the CPU),
`CL10_GPU_MIN_FREE_MIB` (the free-memory gate, default 2048),
`CL10_ANGLE=implemented|closed|half` (the rotation-angle branch, Section 1.4:
the default `closed` $g_{10} = \pi/4$ is the order-8 root clock the closure axiom
forces, `implemented` $g_{10} = 1/5$ is the Wilson-family reference spectrum
(convention $1/n_{\rm qubits}$), `half` $g_{10} = \pi/2$ the degenerate second
root; the values live in `cl10/config.yaml`), `CL10_NJOBS` (the
worker count: `parpool`, the runner's `--jobs`), and
`CL10_SMOKE=1` (the shrunken experiment grids).

```python
import cl10
cl10.engine.backend_info()     # backend, einops/kingdon, the gate, the routing thresholds
cl10.engine.route_report()     # where each class of work runs under the current config
cl10.config.CFG.physics.m_planck_gev      # 1.220890e19 - the single source, at PDG precision
cl10.engine.Array              # the array type (cp.ndarray / jax.Array / np.ndarray)
h = cl10.clifford.generators() # the 10 Cl(10) generators (10 x 32x32)
```

## Run it

```bash
cd CL10
source .venv/bin/activate        # GPU (cupy) if installed, else CPU
python3 run_validation.py # incremental gate: re-runs only new or changed experiments (--full re-runs all 489), prints the verdict; live progress bar
                                 # on a terminal (--no-bar for plain output)
python3 run_validation.py V142_frame_averaging V141_regular_link_quintet_coupling
                                 # single experiments by exact directory name (the summary still folds every
                                 # on-disk verdict: a subset run leaves a complete summary)
./run_figures.sh                 # the 33 figures on the pinned GPU card, with a figure progress bar; ABORTS if
                                 # the card has < 2 GiB free (FORCE=1 to run anyway, NEED=MiB to move the gate)
python3 run_validation.py V185_separation_lemma V186_cone_inverse V187_rigidity_frontier
                                 # the cone programme alone, on the CPU core (the 880-bond V186 scan is ~40x
                                 # faster on 12 CPU workers than on a 3090: cupy has no batched eigvals, and
                                 # V186/V187 pin CL10_BACKEND=numpy whatever the caller exports)
python3 -m make_figures          # the same generator without the card check: --only N | --fast | --cpu
python3 -m simulation.hydrogen   # regenerates the hydrogen video + stills (the Fig. 2 scene)
./review/tools/build_pdfs.sh     # fit_tables -> pandoc -> fix_tables -> xelatex x2 -> doc/*.pdf
                                 # needs pandoc >= 3 + texlive (xelatex, pandoc filters)
python3 review/tools/number_audit.py # the provenance guard: every printed decimal is an artefact
                                 # number (leaf or status text), a citation, a section reference, or
                                 # declared arithmetic - exit 1 means a number nothing produced
bash publication/build.sh        # alt: the REVTeX 4.2 two-column build of the paper -> publication/publication.pdf
python3 -m pytest tests/         # the engine invariants as an executable guard (unitarity, the causal
                                 # front, the 16-sector closure, the spectral mirror, the cubic equivariance)
```

## The verification program

The paper states the **seven criteria** a unification claim must meet (with the
paper's own verdict on each), the **ten open problems** (O1–O10) and the
**ten falsifiers** (F1–F10). `run_validation.py` gates the **489** experiments
of `experiments/` (17 categories — the provenance registry of every number
either paper prints: the founding suites, the root-rebuild, elected-theory,
module-tribunal, carrier, cubond and mu-supply arcs, and the value passes
V539–V565 that froze the printed integers; the per-experiment index, with the
paper section each verdict validates, is
`experiments/README.md`), and rolls them into one verdict. The runner writes

> **hard-tier verdict** = every tier 0–3 check PASS — the single object, the
> kinematics, the dynamics, the **anomaly-free** matter and the **$5/3$
> normalisation**. The cosmology and falsifiability tiers are supporting; the
> open problems are reported, not hidden.

**What the passes mean.** Most check **internal consistency** — algebraic
identities, unitarity of the step, agreement between two numerical routes — and
would pass for any theory built on this root; they are not tests against
nature. The comparisons against data ($v/M_P$, $m_\nu$, $\Delta B$,
$m_{\rm DM}$, $\Omega_{\rm DM}h^2$, $\tau_p$) are the phenomenological content,
and each carries the residual named in the paper.

**The parameter audit** (Section 13 of the paper) classifies every headline number:
**7 algebraic** invariants; **free parameters 1 → 0** (the closure axiom
quantizes the 't Hooft angle to $g \in \{\pi/2, \pi/4\}$ — the physical root
$\theta = 1.731$ is one of two discrete roots fixed by the closure of the
coupling); **3 conventions** ($\alpha_{10} \equiv g_{10}^2$, $g_0 = 1/8$,
the ladder base $1/(16\pi)$ — a declared named input of the scale sector,
V275/V276); **12 fitted coefficients** ($1.18$, $n_{\rm 2step} = 3$, the two
desert thresholds, the DM portal $\lambda_*$, the six flavour-dependent
bond-layer couplings $\kappa_s$, and the loop clock $g_{\rm obs} =
0.1999980$ — its non-derivability from the root a theorem of the reserved
classes, V309/V326); **1 conditional** (the hierarchy coefficient built
from measured inputs); **10 open residuals** (O1–O10).

**Where the framework fails, stated plainly.**
- **Lorentz isotropy (O9/F1).** The doubler cones are linear in every sampled
  direction but anisotropic; no isotropy point exists on the full Wilson family
  (V115), the node little groups give three nodal planes, not a cone (V118,
  V139), the entangling bond layers reach at most $0.658$ of the required
  commutator (V120/V121), and **frame averaging over the ten generators is
  exactly blind to the anisotropy**: rebuilt in four random $\mathrm{SO}(10)$
  frames the node gap moves by $1.8\times10^{-15}$, the anisotropy by $0$, the
  tangent commutators stay at the noise floor — all momentum dependence lives
  in the sub-site factor of the Kronecker bond layer (V142).
  The cone question is closed in both directions: at an inversion-invariant
  momentum no single-parity multiplet can carry a linear crossing — an $O_h$
  representation theorem, $\mathrm{Hom}_{O_h}(T_{1u}, D\otimes D^*) = 0$ for all
  ten irreps — and an exactly isotropic non-abelian cone exists only on a
  parity-degenerate $A_{1g}\oplus T_{1u}$ pair outside that class (V191); the
  engine's own six-stage product is searched for that node over the largest
  cubic-covariant stage family jointly with the internal angle ($33\,800$ points,
  $60$ exactly gapless): $8$ single-parity multiplets flat to $1.3\times10^{-12}$,
  $52$ parity-mixed touchings that disperse but are Abelian
  ($\rho_{\mathrm{comm}} \le 1.2\times10^{-11}$) — $0$ conical nodes (V192).
  Interleaving the root's own $10$ sector-swap involutions $h_a w$ into the
  internal layer (on the $32$-D Dirac module, involutions exact to $0$): the
  gapless points turn into $6$-dim $T_{2g}\oplus T_{1u}$ multiplets with
  non-commuting tangent operators ($\rho_{\mathrm{comm}}$ up to $0.80$) yet
  flat to slope $1.7\times10^{-12}$ — the swap buys the non-commutativity and
  not the dispersion, $0$ conical nodes (V201).
- **Unification (O4/F5).** In the standard normalisation $\alpha = g^2/4\pi$,
  running $\alpha_{10} = 1/25$ down gives $\alpha_2(M_Z) = 0.0086$ and an
  SU(3) Landau pole; the desert solution (three $10\oplus\overline{10}$ pairs
  at $1.2\times10^7$ GeV + one $(1,2)$ pair at $1.0\times10^{12}$ GeV) meets
  exactly at $M_X = 1.8\times10^{16}$ GeV but keeps two fitted thresholds; the
  mechanism's own single-angle root meets at $8.9\times10^{14}$ GeV, excluded
  by proton decay (V64–V74); the bond-layer fix closes the meeting for all
  $n = 3..12$ at the cost of six named $\kappa_i$ (residual 0.005–0.065); the
  supplier space is exhausted — the $\kappa_i$ come from no on-site algebra
  element (V105), no class invariant (V122), the broken flux (V137, residual
  0.605), and no second-order bond number: the superexchange shift misses at
  0.577 and its combination with flux and Cartan shift at 3.46, $R^2 \le 0.30$
  (V145/V146).
- **Dark matter (O7/F7).** The dark matter is a level of the cell: the neutral singlet sector $B$ (Axiom 1, `cl10/cell.py`) at the ladder rung-10 mass $29.18$ GeV on the loop the automaton measures for itself, read at the stage duration the causal bound forces ($41.92$ GeV on the loop the Standard Model lends; admissible bracket $21.15$-$41.92$ GeV - `V566`/`V567`: four certified anchors, two of them superluminal and excluded, crossed with the two loop bases), exactly stable under the B-parity of the cell - the spinor module provably carries no qualifying state (the grading theorem and the mass census of V194; the census itself is V66/V75, $0$ survivors over $720$ angles). The relic abundance is a **computed** number: freeze-in through the singlet-Higgs portal at $\lambda_B = 4.06\times10^{-14}$ gives $\Omega h^2 = 0.120$, the observed value, with $\sigma_{\rm SI} = 6.5\times10^{-71}$ cm$^2$ - direct-detection invisible (V193, V195); the thermal branch ($\lambda_B = 0.31$) is excluded by LZ, the root-supplied couplings give $\Omega h^2 = 0.081$-$0.156$, and every bond-number portal predicts $2.5\times10^{-45}$-$6.3\times10^{-41}$ cm$^2$, above the LZ-class bound (V147/V148). The nodal-plane density $D = 1485$ enhances the final-state phase space by $(100/m)^3$-type factors the standard curve cannot see. One number in the sector is open: the portal strength $\lambda_B$ (O7), the only quantity the root does not supply.
- **Baryogenesis (O5/F6).** The heavy-neutrino decay is in equilibrium
  ($\Gamma_N/H \simeq 4.6$ at $y = 1/8$); the automaton satisfies **none** of
  the three Sakharov conditions (a computed theorem: every CP-odd invariant
  vanishes); the bond-layer route needs $J = 10^{-4}$ for one extra input.
  The $A\to BB$ channel with the $13$ root bond strengths as coupling
  candidates kills the resonant route for $9$ of them (branching below the
  $6.4\%$ CP-strength ratio): the route survives only for $\kappa < 3.04$,
  and the channel produces no relic (V199).
- **Doubling (O9).** At the root clock the 16-sector spectrum is exactly gapless
  on a line network ($\Gamma$ plus six face-diagonal lines, the 12 M points
  pinned); the quantized internal Wilson factor re-gaps the M nodes, but the
  split-node set is an input and the scale it predicts is excluded.
- **$\Lambda$ (O1/F4).** The tree-level $\Lambda = 0$ is protected
  ($\det U = 1$ pins the quasi-energy sum, V78); the observed $\Lambda$ is a
  named trace-phase breaking of $1.6\times10^{-120}$, no mechanism.
- The computed CKM is the identity; only $\sin^2\theta_{12} = 1/3$ is derived
  (O6). The QCD string tension used is $\sigma = 1$ in Planck units (O9).

**Gravity.** V50 computes the general 4-D Riemann/Ricci/Einstein/Kretschmann
from an **arbitrary** metric, 2-route verified against analytic de Sitter
($6.5\times10^{-7}$), Schwarzschild recovered by computation; V51 does the 3+1
constraint 0-row with Z4 damping. $G = 1$ is an **input**; the sector adds
$g_{\mu\nu}$ by hand and reproduces GR to $O(h^2)$, not machine precision. The
massless quintet of the directed-link layer disperses linearly and
leading-order isotropically (V140), the regular link closes the hopping
obstruction (V141) — but the **velocity trilemma** is computed: no
$O_h$-covariant step on the 6-bond module is isotropic at $v = 1$, and V142
closes the frame-averaging escape.

Each experiment constructs its object from the **declared** inputs, computes
the residual against the stated value, and writes a JSON verdict (`tier`,
`property`, `pass`, `residual`, and — for a check that ran correctly whose
pre-registered physics branches did not fire — `inconclusive`) that
`run_validation.py` aggregates into
[`results/validation_summary.json`](results/validation_summary.json).

**Reproducibility.** Every number the paper quotes is produced by a script in
this repository, and the suite is deterministic: fixed seeds, fixed grids, and
each verdict is recomputed from the construction rather than read from disk. The
numbers were verified **internally** — spot-checks against the text, the second
symbolic construction of Appendix A, the exact $3^n$-word loop enumeration — and
the pipeline has **not** been independently re-executed by a second party;
independent re-execution is invited. The published runs used one RTX 3090 with
CuPy; `CL10_BACKEND=numpy` runs the same suite on the CPU core, and
`CL10_ANGLE=implemented|half` re-runs it at the reference angles.

The exact-identity layer of the short paper is additionally formalized in
Lean ([`LEAN/`](LEAN/README.md): 606 theorems and lemmas over the certified
integer data, `lake build` green, no `sorry`).
