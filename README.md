# Same Marginals, Different Designs: Exact Robustness Radii under Coupled Discrepancy

Reproducibility software and computational evidence, version 1.0.0. **Andrei Toma and Antonio Clim**, Department of Economic Informatics and Cybernetics, Bucharest University of Economic Studies, Romania. Correspondence: antonio.clim@csie.ase.ro.

## Scope

The package computes exact robustness radii for fixed observation designs in finite rational affine/polyhedral discrepancy models. It includes rational model generators, infinitesimal basis cover (IBC), independent Fourier–Motzkin references, specialised exact comparators, ray and anisotropic queries, conflict-cut design, certificate validation and the recorded computational workloads. Instances are generated mathematical examples, not measured physical systems. The comparison retains negative and unresolved results; it does not establish universal superiority of IBC. The original timing experiments precede final verifier-format hardening.

## Installation and integrity

The recorded environment was CPython 3.13.5, NumPy 2.3.5, SciPy 1.17.0 (HiGHS) and Matplotlib 3.10.8. Use a fresh virtual environment outside the extracted package. Run from the package root:

```bash
python -B verify_package.py
python -m pip install -r requirements.txt
```

Never use Python `-O` or `-OO`. No network is needed after dependency installation. Use a new output directory outside this tree for every replay. The forked timing benchmark requires Linux/POSIX. For a Git checkout, verify an extracted `git archive` of the commit, not the checkout containing `.git`. `SHA256SUMS.txt` covers the distributed file bytes.

## Exact queries and verification

```bash
python -B code/cli.py radius examples/reversal_joint.json --output ../radius.json
python -B code/cli.py verify examples/reversal_joint.json --certificate ../radius.json
python -B code/hostile_cli_checks.py ../adversarial_replay
python -B code/check_t1_plus.py . ../separation_replay.json
python -B code/representation_gap.py . ../representation_replay.json
python -B code/dilation_checks.py ../dilation_replay.json
python -B code/dilation_targeted.py ../dilation_targeted_replay.json
python -B code/audit_replay.py . ../evidence_replay
```

The evidence audit independently checks saved ray answers, point outcomes and exact witnesses, scaling answers, representation formulae and atlas answers; it does not rerun timed searches. A `null` radius means no finite failure radius on the specified ray. `failing_endpoint` determines whether equality belongs to the failure region. `UNRESOLVED` is not a certificate. See the mathematical notes in `docs/` for assumptions, including the distinction between local note labels and article theorem numbering.

## Additional deterministic checks

```bash
python -B code/checks.py ../core_replay models reversals sat masters edges
python -B code/or_design.py . ../allocation_replay 0 6
python -B code/or_budget_extension.py . ../allocation_budget_replay.json
```

## Timed reproduction (Linux)

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -B code/fork_benchmark.py . ../rays_replay 0 104
python -B code/point_challenge.py . ../points_replay 0 84
python -B code/scaling_and_ablations.py . scale ../scale_replay 0 30
python -B code/scaling_and_ablations.py . ablation ../ablations_replay.json
python -B code/atlas_challenge.py . ../atlas_replay.json
```

Run disjoint index ranges if execution limits require batching. The primary launcher is `fork_benchmark.py`; `run_rays.py` and `ray_worker.py` reproduce the initial subprocess procedure, not the primary timing comparison. The protocol amendment explains the restart. Times, RSS and timeout counts may vary; all completed answers must agree. `summarise.py` rewrites the summary from the package's recorded results: run it only on a copy. See `docs/EXECUTION_NOTES.md` for the retained launch failures and timing limitations.

## Figures

Install `plotting/requirements.txt` for figure verification and optional TIFF export. The 11 CSV files derive from exact analytical parameters and the recorded summary. From the package root:

```bash
python -B plotting/code/verify_plotting.py --out-dir ../plotting_replay
python -B code/build_figures.py --out-dir ../figure_replay
```

The companion figure distribution supplies the reference PDFs, editable ODG files, vector exports and 1200-dpi TIFFs. See `plotting/PLOTTING_GUIDE.md` for individual figures and reference comparisons.

## Evidence index

| Path | Content |
|---|---|
| `examples/` | Exact joint and product example inputs |
| `results/cases.json`, `results/rays_fork/` | Primary models, 104 worker records, completed and incomplete prefixes |
| `results/ray_workload_metrics.csv`, `results/summary.json` | Recorded timing, completion and RSS summaries |
| `results/points/`, `results/scaling/` | Point proposals, verified outcomes, scaling and unresolved workloads |
| `results/structural/`, `results/dilation/` | Structural checks, separation and common-dilation tests |
| `results/or/`, `results/or_budget_extension.json` | Allocation instances, exact cut and budget comparisons |
| `results/audit/` | Independent evidence checks and historical replay receipt |
| `docs/` | Protocols, amendment, protocol provenance and supporting derivations |
| `plotting/` | Source parameters, CSV tables, summary and plotting scripts |

The release normalises descriptive identifiers and explanatory annotations without changing the model arrays, numerical results, witnesses or recorded timings. Protocol provenance distinguishes original protocol digests from the distributed transcriptions. See `CITATION.cff`, `CITATION.md` and `RIGHTS.md` for attribution and component-specific licences.
