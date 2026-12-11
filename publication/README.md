# publication — the journal build

One manuscript source, one command, one PDF. Two manuscripts build here, each
read-only and edited outside this directory: `doc/final_publication.md` (the
consolidated paper) and `doc/paper_exact.md` (the short exact-identities
paper). Nothing in this directory edits either source.

The consolidated paper builds here; its standalone compiled PDF builds through
`review/tools/build_pdfs.sh`. Both compiled PDFs are the assets of the
[v1.2 GitHub release](https://github.com/MohammedHAOUACH/CL10/releases/tag/v1.2);
the archived [Zenodo snapshot](https://zenodo.org/records/23321228) (v1.0.2
era, cite [10.5281/zenodo.23321106](https://doi.org/10.5281/zenodo.23321106))
carries that era's four paper PDFs + the source archive. The short paper's PDF
is the committed `paper_exact.pdf`, and its numbers carry their own experiment
guard, `experiments/root_rebuild/V554_certification_papier_exact/`
`V554_certification_papier_exact.py` (`CERTIFICATION-PAPIER-EXACT-VERT`,
guards 7/7). Back to the
[CL10 README](../README.md).

```bash
bash publication/build.sh        # -> publication/publication.pdf
bash publication/build.sh ../doc/paper_exact.md build/paper_exact_gen.md   # -> publication/paper_exact.pdf
```

The source's basename fixes the artifact names and picks the paper's own
verified DOI map (`doi_<base>.json` when one exists, else `doi.json`).

| manuscript | PDF | pages | figures | tables | references | DOI map |
|---|---|---|---|---|---|---|
| `doc/final_publication.md` | `publication.pdf` | 87 | 31 | 10 tables | 69 | `doi.json` |
| `doc/paper_exact.md` | `paper_exact.pdf` | 35 | 8 | 8 | 43 | `doi_paper_exact.json` (`22` of `43`) |

## The pipeline

The same pipeline runs on either manuscript; `<base>` below is the
manuscript's basename (`publication` for `doc/final_publication.md`,
`paper_exact` for `doc/paper_exact.md`).

```
doc/<manuscript>.md
  └─ preprocess.py     manuscript -> build/<base>_gen.md
                       (Divs around figures / tables / the bibliography)
  └─ pandoc            build/<base>_gen.md
       --lua-filter=filter.lua    Divs -> \figure / \figure* / \table* /
                                  thebibliography; injects the verified DOIs
                                  from the paper's own DOI map (doi.json, or
                                  doi_<base>.json when one exists, e.g.
                                  doi_paper_exact.json) as doi.org links
       --template=template.tex    revtex4-2, aps/prd, twocolumn
  └─ pdflatex x3       build/<base>.tex -> build/<base>.pdf
  └─ cp                -> publication/<base>.pdf   (the committed artifact)
```

Both papers are REVTeX 4.2 `aps,prd,twocolumn`. Both builds are clean: 0
errors, 0 undefined references, all floats placed in ascending order within
two pages of their first textual reference; the remaining overfull hboxes are
the dense display-math paragraphs. The short paper's exact-identity layer is
formalized in Lean (`../LEAN/`, 606 theorems and lemmas, no `sorry`).

## Files

| file | role |
|---|---|
| `build.sh` | the one command (copies `../doc/figures/` into `build/` first) |
| `preprocess.py` | manuscript -> pandoc-friendly markdown (Divs for figures/tables/refs) |
| `filter.lua` | Divs -> figure / figure* / table* / thebibliography + DOI links |
| `template.tex` | the REVTeX 4.2 document template |
| `fetch_dois.py` | resolves + verifies every reference against Crossref (title similarity, year, volume/page) -> a `{"<ref number>": "<doi>"}` map; `fetch_dois.py [SRC.md] [OUT.json]`, defaults `../doc/final_publication.md` -> `doi.json` (the short paper: `fetch_dois.py ../doc/paper_exact.md doi_paper_exact.json`); re-run it when the bibliography changes |
| `doi.json` | the verified map of the **consolidated** paper, consumed by `filter.lua` |
| `doi_paper_exact.json` | the verified map of the **short exact-identities paper** (`22` DOIs of its `43` references; the other `21` carry no DOI — the four references [40–43] added in this pass, plus five books, two proceedings volumes, one arXiv-only report, and nine references no Crossref or INSPIRE record reaches) |
| `publication.pdf` | the committed compiled consolidated paper |
| `paper_exact.pdf` | the committed short exact-identities paper (built with the explicit-source command above) |
| `build/` | git-ignored scratch: intermediates + the figure copies; safe to delete, `build.sh` regenerates everything |

## Prerequisites

`pandoc >= 3`, `texlive` with `pdflatex`, `texlive-publishers` (revtex4-2),
`poppler-utils` (`pdfinfo`, used by the build's final report).

## Figures

The figures live in `doc/figures/` and are generated from the construction
by `python -m make_figures` (see `make_figures/README.md`). Regenerate the
figures first, then rebuild the PDF — `build.sh` copies them into `build/`.

The short paper has eight figures under its own numbers, all in
`publication/figures_extra/`. Five are drawn for that paper alone by
`python publication/make_figures_exact.py` (`fig1_one_object_32spectrum` …
`fig5_loop_selection`), each drawn quantity asserted against the JSON of the
experiment that produced it (V43, V63, V131, V202, V251, V387), so the script
fails loudly if an artifact and a drawn number disagree. Three are renumbered
second copies of renders that `make_figures/openings.py` also writes into
`doc/figures/` as figs 31–33 — numbers of the consolidated paper's sequence,
which prints thirty figures and does not itself print these three — written by
the same `save()` through its `also=` argument (`fig6_charge_singlet`,
`fig7_order_outlier`, `fig8_kernel_map`). None of the eight basenames exists
in `doc/figures/`, so `build.sh`'s `cp figures_extra/*.png` **adds** them to
`build/figures/` rather than replacing anything; the consolidated build copies
them too and simply never references them.

In the manuscript each figure is an image line followed by its italic caption
line, and every figure is cited in the prose (`(Fig. 7)` / `(Figs. 13, 14)`).
`preprocess.py` binds each pair into a `{.figure}` / `{.figurewide}` Div (the
wide class is chosen from the PNG aspect ratio, > 1.8:1) and moves it after
the paragraph of its first `\ref{fig:N}`; `filter.lua` emits
`\begin{figure}[!ht]` / `\begin{figure*}[!t]` with `\caption` + `\label`.
Adding a figure therefore needs no LaTeX in the manuscript: image, caption,
and one in-text reference.

Tables are sized the same way, from an estimate of the wrapped height (real
word wrapping per cell, TeX kept verbatim the way pandoc's `stringify` does):
a one-column `{.table}` float when the table fits a column, a full-width
`{.tablewide}` float otherwise. A table taller than one float becomes a
**page-reserved group**: `{.tablepage}` + `{.tablecont .tablepage}` floats
emitted with `[p]` placement (their own pages, no interleaved text, no blank
page from a `\clearpage` flushing unrelated figures), set `\scriptsize` with
`\arraystretch` 0.90, each repeating the header row, the continuation carrying
an italic "Table N (continued)" line without consuming a table number. The
number of floats `K` is the smallest that fits the page budget and the row
boundary is the DP-optimal one minimising the tallest float: a greedy fill
lands a point over budget and buys a page the table does not need, and a
`table*` taller than the page is **clipped** — rows silently vanish, which is
the bug this group exists to prevent.

## Checks after a build

`build.sh` prints pages + page size. For the full clean-build claim, grep the
paper's own log — `build/publication.log` or `build/paper_exact.log` — for
`!`, `undefined`, `Overfull`. Then `python3 review/tools/number_audit.py
[manuscript]` re-traces every decimal the manuscript prints to the artefact
that produces it (it takes the manuscript as its argument; run it on
`doc/final_publication.md` and on `doc/paper_exact.md` respectively) — a build
is only clean if that passes. On `doc/paper_exact.md` it reports
`128 decimal tokens -> 126 artefact-backed, 2 bibliography, ... 0 unexplained`
and `PASS`.

The short paper carries one guard the consolidated paper does not:
`experiments/root_rebuild/V554_certification_papier_exact/V554_certification_papier_exact.py`
replays the literal list frozen at its registration against the official
experiment JSONs, then checks that every number of >= 6 significant digits in
`doc/paper_exact.md` matches a booked literal (the bibliography and the
reproducibility table are excluded from that scan). Its verdict is
`CERTIFICATION-PAPIER-EXACT-VERT (gardes 7/7)`; the divergent verdict is
`CERTIFICATION-DIVERGENTE`.
