# DG/UFF geometry and docking: measured follow-up

Final campaign: **run_v4**, engine `209823a996a65185420318662139b62d46c0317450b5ca4f640e1e30c859f76d`.
The protocol retains seed 42, pH 7.4, 20 A box, one DG candidate, ten restarts, 4000 steps and 120 s timeout. All failures remain in denominators.

## Complete redocking comparison

| Dataset / run | Completed / attempted | Top-1 / all | Top-5 / all | Top-10 / all | Top-1 / completed | PB / completed |
|---|---:|---:|---:|---:|---:|---:|
| posebusters / run_v1 | 111/308 | 16.56% | 21.43% | 24.68% | 45.95% | 91.89% |
| casf2016 / run_v1 | 112/285 | 15.44% | 21.75% | 23.86% | 39.29% | 96.43% |
| posebusters / L-BFGS only | 227/308 | 16.23% | 28.90% | 32.47% | 22.03% | 82.82% |
| casf2016 / L-BFGS only | 210/285 | 20.35% | 29.47% | 33.68% | 27.62% | 89.05% |
| posebusters / run_v4 | 232/308 | 19.48% | 30.19% | 33.12% | 25.86% | 85.34% |
| casf2016 / run_v4 | 214/285 | 25.61% | 33.33% | 34.74% | 34.11% | 88.32% |

Success is symmetry-corrected heavy-atom RMSD <=2.5 A in the receptor frame, without pose alignment. Conditional success changes population as coverage changes.

## Matched completed cases: regression accounting

| Dataset | Compared source | Common completed | Successes before -> after | Lost completed | Newly completed |
|---|---|---:|---:|---:|---:|
| posebusters | run_v1 | 110 | 51 -> 42 | 1 | 122 |
| casf2016 | run_v1 | 112 | 44 -> 55 | 0 | 102 |
| posebusters | baseline_v0 | 35 | 15 -> 14 | 0 | 197 |
| casf2016 | baseline_v0 | 15 | 7 -> 7 | 0 | 199 |
| posebusters | parameter_only | 72 | 33 -> 29 | 0 | 160 |
| casf2016 | parameter_only | 72 | 39 -> 36 | 0 | 142 |

Paired comparisons with fewer successes remain regressions even when full-dataset coverage and success improve:
- posebusters versus run_v1: 51 -> 42 successes on 110 common completed cases.
- posebusters versus baseline_v0: 15 -> 14 successes on 35 common completed cases.
- posebusters versus parameter_only: 33 -> 29 successes on 72 common completed cases.
- casf2016 versus parameter_only: 39 -> 36 successes on 72 common completed cases.

Matched sets are selected by completion status, not RMSD. These are descriptive paired counts, not evidence of universal accuracy or statistical equivalence.

## Failure stages

| Dataset | Stage | Count |
|---|---|---:|
| posebusters | uff_param | 34 |
| posebusters | uff_converge | 26 |
| posebusters | receptor_types | 6 |
| posebusters | dg | 6 |
| posebusters | pose_evaluation | 3 |
| posebusters | score | 1 |
| casf2016 | receptor_types | 30 |
| casf2016 | uff_converge | 22 |
| casf2016 | uff_param | 15 |
| casf2016 | dg | 2 |
| casf2016 | pose_evaluation | 1 |
| casf2016 | ligand_preflight | 1 |

## Full DUDE-Z screening

| Target | Completed / attempted | AUC v1 -> current | EF1% v1 -> current | EF5% v1 -> current |
|---|---:|---:|---:|---:|
| dudez/AA2AR | 4305/4590 | 0.499 -> 0.636 | 3.326 -> 0.000 | 3.104 -> 2.439 |
| dudez/ABL1 | 2961/3213 | 0.410 -> 0.557 | 0.000 -> 1.545 | 1.267 -> 1.901 |
| dudez/ACES | 4674/5049 | 0.458 -> 0.432 | 4.000 -> 4.000 | 2.016 -> 1.814 |
| dudez/ADA | 3208/3366 | 0.433 -> 0.381 | 1.500 -> 0.000 | 0.604 -> 0.000 |
| dudez/ADRB2 | 3076/3315 | 0.347 -> 0.525 | 0.000 -> 4.500 | 0.307 -> 2.458 |

Unscored molecules are tied at the worst rank. Random expectations are AUC 0.5 and EF 1; improved geometry does not automatically improve enrichment.

## Independent geometry and convergence evidence

- Fixed panel: 20 molecules; all arithmetic checks passed: True; all minimizations converged: True; all native DG preparations succeeded: True.
- Maximum energy/analytic-gradient discrepancies: 9.95e-14 kcal/mol and 6.42e-08 kcal/mol/A.
- Tenfold tighter force criterion: maximum heavy-atom RMS displacement 0.000128 A. The force threshold remains 1e-3; it was not relaxed.
- Unfiltered NCI prefix: 934/1000 complete preparations. Unsupported chemistry and errors remain failures.
- Crystal sanity: 20/20 native minimizations converged. Displacement <=0.3 A: native 15/20, RDKit UFF control 15/20. These are isolated ligands without crystal contacts.
- Exact native reproducibility: 20 hash-selected real complexes.
- All recorded native minimization statuses: `{'converged': 451, 'max_steps': 37, 'stalled': 11}`.
- Local finite-mesh stationarity: 4498/4500 evaluated poses at 0.001 A/rad with <=1e-5 improving score difference. This is not global convergence.

## Search sensitivity on fixed independent case selection

| Change | Successful comparisons | Median absolute score change | Median pose RMSD, A | Pose RMSD <=1 A |
|---|---:|---:|---:|---:|
| new_seed | 20 | 0.037 | 0.253 | 12/20 |
| double_restarts | 20 | 0.000 | 0.000 | 12/20 |
| double_steps | 20 | 0.028 | 0.178 | 13/20 |

Different near-degenerate poses remain search uncertainty even when the score is stable. Repeated identical seeds do not resolve this uncertainty.

## Explicit Meeko / AutoDock Vina controls

The same hash-selected 20 source cases are attempted. These are diagnostic subsets with independent ETKDG/UFF coordinates, Meeko templates, Vina exhaustiveness 8 and up to ten clustered modes; search/preparation differ from native.

| Receptor H policy | Completed / all | Top-1 <=2.5 A / all | Top-10 <=2.5 A / all |
|---|---:|---:|---:|---:|
| retain | 6/20 | 20.00% | 30.00% |
| template | 11/20 | 40.00% | 50.00% |

Retain uses supplied receptor H. Template removes receptor H/CONECT records, preserves heavy coordinates and lets strict Meeko templates reconstruct chemistry/H. No bad-residue deletion is enabled. Template failures remain in the denominator. These are not full-benchmark substitutes or global-convergence proofs.

## Scope and artifacts

- Native changes: safeguarded L-BFGS, common conjugation typing, supported UFF inversion, corrected DG overlap penalty and torsional/local mesh refinement.
- `lbfgs_ablation` isolates the minimizer on both complete redocking sets. `run_v2` and `run_v3` are interrupted intermediate investigations, not final full-corpus results. run_v3 retains a completed PoseBusters phase.
- Receptor remains fixed. No pKa titration, induced-fit/MD, free-energy/kinetic model or trained ML scorer is claimed.
- Worker concurrency and external receptor preparation affect runtime; runtime is not a controlled speed comparison.
- [Final manifest](benchmarks/results/run_v4/manifest.json), [comparison](benchmarks/results/run_v4/comparison.json), [convergence audit](benchmarks/results/run_v4/convergence-audit.json).
- [Convergence definitions, requested tools and supplied concepts](docs/geometry-convergence.md).
- [Historical benchmark report](BENCHMARK_REPORT.md).
