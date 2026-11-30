# doc — the paper and its references

One consolidated manuscript, two references, 25 computed figures. The
manuscript is the **only** paper file: the figures are computed from the
construction, the PDFs are built from the Markdown, and the journal layout is
generated from the same source. Nothing here is hand-copied from another file.
Back to the [CL10 README](../README.md).

## The files

| file | what it is |
|---|---|
| `final_publication.md` | **the consolidated paper**: the whole theory in one manuscript (1442 lines, 93 pp compiled, 82 pp in the journal layout, 30 figures, 8 tables, 69 references). Every claim, number and provenance label lives here. |
| `paper_exact.md` | **the short exact-identities paper**: the machine-checked theorems in one REVTeX manuscript (489 lines, 29 pp compiled as `publication/paper_exact.pdf`, 8 figures, 7 tables; Sections 1–8 carry physics only and the implementation lives in **Appendix A**: the claim-to-script map, the formalized layer with the statement-to-engine table, the index of certified names). Its exact-arithmetic layer is formalized in Lean — [`../LEAN/README.md`](../LEAN/README.md), 380 theorems and lemmas, no `sorry`; the five open items of its Section 8 carry derived answers and GPU-measured named residuals (`../LEAN/bz_residuals.py`, `../LEAN/loop_weight_residuals.py`, `../LEAN/limits_residuals.py`, and the jump-star and multiplicity remedy in `CL10/Remedy.lean` with `../LEAN/remedy_residuals.py`). |
| `facts_ledger.md` | the facts ledger: the exact constructions, the numerical protocol, the reproducibility statement, the reading map of the code. |
| `reproduction.md` | **the reproduction page**: commands, environment pins and expected outputs for the Lean build, the guards and the six companions |
| `referee_report_paper_exact.md` | the single-referee report of this short paper (summary, reproduced arithmetic checks, eleven major and eleven editorial points, recommendation, and the disposition of every point in the corrected manuscript; a dated addendum answers the three reader questions in place). |
| `api.md` | the API reference of the 44 `cl10` modules — signatures, returned keys, provenance vocabulary, the runner contract. Regenerated from the live modules, never from memory. |
| `figures/` | the 33 PNGs, every one computed by [`make_figures`](../make_figures/README.md): 1-30 cited by the consolidated paper, 31-33 by the short paper, whose build also copies its eight figures from [`../publication/figures_extra`](../publication/figures_extra) |
| `figures_extra` | the short paper's eight figures, under its own numbers: five drawn by [`../publication/make_figures_exact.py`](../publication/make_figures_exact.py) from the certified run artifacts, three renumbered copies of figs 31-33 (the `also=` argument of `save()`); `publication/build.sh` copies them into `build/figures` beside `doc/figures`, whose names they do not collide with |
| `*.pdf` | the compiled paper. |
| `*.tex`, `*.aux`, `*.log`, `*.out` | LaTeX intermediates of the build, **git-ignored**, safe to delete. |

## The dependency direction

```
doc/final_publication.md
   ├─ review/tools/build_pdfs.sh ────> doc/final_publication.pdf
   └─ publication/build.sh ──────────> publication/publication.pdf (the REVTeX 4.2 two-column build)
doc/paper_exact.md
   └─ publication/build.sh (explicit source) ──> publication/paper_exact.pdf

cl10/ + archive/experiments/ ── make_figures ──> doc/figures/*.png ──(embedded by the builds above)
cl10/ ── introspection ───────────────> doc/api.md
```

Edit the manuscript, then regenerate.

## Commands

```bash
./review/tools/build_pdfs.sh           # fit_tables -> pandoc -> fix_tables -> xelatex x2 -> doc/final_publication.pdf
bash publication/build.sh              # the REVTeX build of the manuscript -> publication/publication.pdf
bash publication/build.sh ../doc/paper_exact.md build/paper_exact_gen.md   # the short paper -> publication/paper_exact.pdf
python3 -m make_figures                # the 25 figures -> doc/figures/  (./run_figures.sh adds the card check)
```

`build_pdfs.sh` needs `pandoc >= 3` and `texlive` (`xelatex`, the pandoc
filters). After any figure or manuscript change, rebuild the PDFs — a PDF older
than its figures is a stale artifact, not a preview.

## Citation

The compiled PDFs are the assets of the
[v1.2 GitHub release](https://github.com/MohammedHAOUACH/CL10/releases/tag/v1.2).
The archived [Zenodo snapshot](https://zenodo.org/records/23321228) is from
the v1.0.2 era (four then-current paper PDFs + source archive); the concept DOI
[10.5281/zenodo.23321106](https://doi.org/10.5281/zenodo.23321106) always
resolves to the latest archived version.
