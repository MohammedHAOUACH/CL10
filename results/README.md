# results — the run artifacts

The verdicts and the logs. The **verdicts are tracked** (they are the evidence
the paper cites); the **logs are not** (they are re-runnable output). Back to
the [CL10 README](../README.md).

## Tracked

| path | what it is |
|---|---|
| `validation_summary.json` | the full-suite rollup written by `run_validation.py`: `n`, `n_pass`, `pass`, `hard_tier` + `hard_tier_criterion`, `backend_parent` + `backend_requested` + `n_backend_reported` + `n_backend_gpu` (the GPU coverage of the run), `n_named_residuals`, `named_residuals` (the experiments carrying a named residual, i.e. the open problems O1-O10), and one entry per experiment — `id`, `dir`, `tier`, `property`, `pass`, `status`, `residual`, `wall_time`, `returncode`, `crashed`, `backend` (where the experiment says which core computed it), and the experiment's own `verdict` object embedded whole (`data`, `tol`, …). |
| `hydrogen_transition_table.json` | the $1s\to2p$ resonance table behind Fig. 2, from the V62 hydrogen run |
| `../experiments/<category>/<Vxx>/results/*.json` | each experiment's own verdict, written next to its code. The rollup folds them, so a subset run still produces a complete summary. |

## Ignored (regenerable)

| pattern | produced by |
|---|---|
| `figures_run_<date>.log` | `./run_figures.sh` — the 33 figures |
| `run_log.txt` | `run_validation.py` — the live progress log of the last suite run |
| `crashes/<Vxx>.log` | `run_validation.py` — the log of an experiment that crashed; a crash newer than a verdict marks that verdict STALE |
| `validation_fingerprints.json` | the `--fingerprint-baseline` SHA-256 record the incremental gate re-runs against |
| `experiments/**/results/kernel.npz` | the Gauss-Laplacian kernel caches the gauged-layer experiments rebuild on demand |

## Regenerate

```bash
python3 run_validation.py --report-only   # re-roll the verdicts already on disk, run nothing
python3 run_validation.py --jobs 8        # the whole suite
python3 run_validation.py V43_qca_spectrum    # one experiment by exact directory name
```

A verdict is a claim about a run: it records the backend that computed it where
the experiment reports one, the tolerance used, and the wall time. If a number
in the paper moves, the matching verdict file is where it moved first.

A verdict is reported **STALE** (counted as a failure) when
`crashes/<Vxx>.log` is newer than it: the experiment crashed after writing that
verdict, and a subset run would otherwise fold the older PASS into the rollup.
Re-running the experiment replaces the verdict and clears the flag.
