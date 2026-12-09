# Reproduction page

One page, one terminal: the commands that reproduce every number of
[`paper_exact.md`](paper_exact.md), with the environment they were pinned in and the
output each command must print. Nothing here is decorative: the Lean build *is* the
proof check, the guards *are* the number check, and the companions' exit code `0` *is*
their acceptance test (the six `LEAN/` scripts have no numbered experiment directory;
their assertions are their pre-registration).

## 1. Pins

| component | pinned value |
|---|---|
| Lean toolchain | `leanprover/lean4:v4.36.0` (`LEAN/lean-toolchain`) |
| Mathlib | tag `v4.36.0`, rev `fc4f59e577feb1a4956671bc04ac18aaaf8cd842` (`LEAN/lake-manifest.json`) |
| Python env | `.venv/bin/python` with numpy `2.5.5` |
| GPU backend | `CL10_BACKEND=cupy`; every `LEAN/` companion pins GPU 0 with `os.environ.setdefault("CUDA_VISIBLE_DEVICES", "0")`; the free-memory gate `CL10_GPU_MIN_FREE_MIB` (default 2048 MiB) applies |
| CPU | `nproc = 32` threads |

Everything below runs in that environment; **section 8** lists what a machine
without the card still reproduces.

## 2. The build (this is the proof check)

```bash
cd LEAN && LEAN_NUM_THREADS=32 lake build
```

Expected: `Build completed successfully (18298 jobs)`, ≈17 min on 32 threads.
Lake defaults to `System.numJobs` (= 32) build jobs, so the threads are already the
default; note that `lake build -j 32` is **not** a flag in this Lake version
(`error: unknown short option '-j'`). `LEAN_NUM_THREADS=32` drives the elaboration
threads.

## 3. The declaration census

```bash
cat LEAN/CL10/*.lean | grep -c "^theorem "     # 567
cat LEAN/CL10/*.lean | grep -c "^lemma "       # 20
cat LEAN/CL10/*.lean | grep -c "\bsorry\b"     # 0
```

567 theorems + 20 lemmas = **587** declarations, **0** `sorry`. Only `theorem` and
`lemma` lines count; `def`s do not. The engine split of Fig. 8 (which discharge
closes each declaration — kernel `decide`/`norm_num`, compiled `native_decide`,
ordinary tactic) is recomputed by

```bash
.venv/bin/python -c "from make_figures.openings import census; \
rows, sorry = census(); es = [e for _m, d in rows for _n, _k, e in d]; \
print(len(es), es.count('kernel'), es.count('compiled'), es.count('other'), sorry)"
```

which must print `587 348 164 75 0` — total `587`, kernel `348`, compiled `164`,
ordinary tactic `75`, `sorry` `0`.
`make_figures/openings.py` asserts the **total** before drawing fig. 32 — never the
split, which moves with each new `native_decide` site. The compiled-site count
quoted in `LEAN/README.md` is re-measured by

```bash
.venv/bin/python - <<'PY'
import re, glob
D = re.compile(r"^(theorem|lemma) (\S+)", re.M)
sites = decls = 0
for f in glob.glob("LEAN/CL10/*.lean"):
    s = open(f, encoding="utf-8").read(); h = list(D.finditer(s))
    for i, m in enumerate(h):
        e = h[i+1].start() if i+1 < len(h) else len(s)
        c = len(re.findall(r"\bnative_decide\b", s[m.start():e]))
        sites += c; decls += c > 0
print(sites, decls)
PY
```

Run from the repository root, it must print `167 164` — the number quoted in
`LEAN/README.md`'s verification-boundary paragraph.

## 4. The paper's own guards

```bash
.venv/bin/python run_validation.py --jobs 32 V554_certification_papier_exact
# → CERTIFICATION-PAPIER-EXACT-VERT (gardes 7/7)
.venv/bin/python review/tools/number_audit.py
# → PASS … 0 unexplained  (on doc/final_publication.md)
```

V554 replays the artifacts behind every printed number of the short paper:
certificates official (T0/E2), values replayed to literals (T1), and every
≥6-significant-digit decimal of the manuscript present in the pre-registered list
(T2), plus negative controls. The short paper's numbers are guarded by T2; the
consolidated manuscript's by `number_audit.py`.

## 5. The six companions

Each is `cd LEAN && ../.venv/bin/python <script>.py` (≈30–300 s each, GPU 0, 32 CPU
threads; `OMP_NUM_THREADS=32` where the script sets it). Acceptance: exit `0` with all
internal guards OK, and the named JSON artifact rewritten beside the script.

| script | artifact | what it certifies |
|---|---|---|
| `census_order.py` | `order_census.json` | the $299$-ordering closure census and chirality facts behind `CL10/Openings.lean` |
| `bz_residuals.py` | `bz_residuals.json` | the named residuals of Section 8's open items, on GPU 0 |
| `loop_weight_residuals.py` | `loop_weight_residuals.json` | the exact cosine functional's phase-class table and nodal grid |
| `limits_residuals.py` | `limits_residuals.json` | the node moments and little-group census behind `CL10/Limits.lean` |
| `remedy_residuals.py` | `remedy_residuals.json` | the jump-star moments and band anisotropy behind `CL10/Remedy.lean` |
| `sector_letters.py` | `sector_letters.json` | the exact Gaussian-integer sector letters at the certified clock: `status: "SECTOR-LETTERS-EXACT"`, 18 guards OK, and `censusExact` reporting **zero** survivors at every level `1…7` (`census_mod` zero through `n = 10` modulo three ~2^19 primes) |

## 6. The clock branch

`cl10/config.py` resolves the Wilson angle once: `"default_branch": "closed"` gives
`g10 = math.pi / 4`, the `"implemented"` branch gives `0.2`; `enforce_angle` raises if
a module pins `CL10_ANGLE` after the config import. The two censuses are therefore two
readings of one predicate:

- at the **closed** clock (π/4), the exact integer survivor test is *decided in Lean*
  — no word of the letter algebra survives through length 10, the booked window of
  Table 4 through `n = 10` (`quarter_clock_survivors_empty`,
  `quarter_clock_census_is_zero` in `LEAN/CL10/Words.lean`), mirroring
  `sector_letters.py`'s `censusExact`;
- the booked census (`Data.wordBook`, `Words.S`, Table 4 of the paper: `S_8 = 6560` of
  `6561`) is a reading of the **implemented** float branch `CL10_ANGLE = 0.2`, replayed
  from the archived `V126`/`V539` artifacts, not recomputed.

## 7. The PDFs

```bash
bash review/tools/build_pdfs.sh
# → doc/final_publication.pdf (consolidated manuscript, 99 pp)
bash publication/build.sh ../doc/paper_exact.md build/paper_exact_gen.md
# → publication/paper_exact.pdf (the short paper; page count as printed by the build)
grep -c '^! ' build/<base>.log      # 0
grep -ci undefined build/<base>.log # 0
```

The builds need `pandoc >= 3` and `texlive` (`xelatex`, the pandoc filters). A `^! `
line or an `undefined` reference in the log is a failed build, not a warning.

## 8. Without the pinned card

The proof and the number check carry no numerics; only the six companions and the
machine-precision panels need the card.

| what | needs `GPU 0`? | what it printed here |
|---|---|---|
| `lake build` - the proof check (section 2) | no | `Build completed successfully (18298 jobs)` |
| the declaration census (section 3) | no | `587 348 164 75 0` |
| `number_audit.py` on both manuscripts | no | `PASS`, `0 unexplained` |
| `V554_certification_papier_exact` — replays the booked literals, computes nothing | no | `CERTIFICATION-PAPIER-EXACT-VERT (gardes 7/7)` |
| the eight figures of the short paper, drawn from the booked JSONs | no — `CL10_BACKEND=numpy` redrew them byte-identical | six PNGs unchanged in git; fig. 32 and the engine-census fig. 8 redraw with the new census |
| the six companions (section 5): the word census, the Brillouin-zone sums, the 512-point π/4 grid, the 20 000 random re-orderings | **yes** — they pin `cupy` on GPU 0; without cupy they do not even start (the host transfer `E.asnumpy` has no numpy twin, and the float guards sit at `1e-16`) | re-run on the pinned env, artifacts identical except `wall_time` |
| the two slow figures of the consolidated paper (Figs 1–2) | **yes** | — |

So the route a referee without a card can take is complete for the exact claims:
section 2, section 3, section 4 and the eight figures. What stays behind the card
is only the measured residue and the panels that draw it — and the card is pinned
to GPU 0 with a free-memory gate, so a busy card raises `OutOfMemoryError`
instead of slowing down: re-run when GPU 0 is free, or point
`CUDA_VISIBLE_DEVICES` at a free device.
