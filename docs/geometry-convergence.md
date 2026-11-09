# Geometry and docking convergence — 2026-11-06

## Scope and decisions

This increment implements the user's request to repair DG/UFF geometry and
convergence, investigate the CASF regression, repeat the existing protocol and
publish the changes to `main`. The selected Architecture Compass route is
`plan-run-refactor` (available routes: setup, audit, refactor, plan-refactor,
plan-run-refactor). The task explicitly authorizes source, test, evidence and
documentation changes and publication. No global host configuration is changed.
The repository was clean at `c431448`; no separate accepted ADR catalog exists.
This document records the bounded implementation decisions in the established
`docs/` convention rather than introducing host-specific governance files.

Scientific correctness is a high-risk proof obligation. Software tests,
independent arithmetic, optimizer stationarity, search stability and experimental
pose accuracy are separate gates. The complete campaigns, not favorable subsets,
determine scientific conclusions. Failed scientific targets remain reported.

1. Retain the native engine and unchanged public preparation protocol. Keep
   baseline_v0, parameter_only and run_v1 immutable. Archive and fingerprint new
   engines and write new named runs. Do not fit weights using benchmark poses.
2. Replace PR+ nonlinear CG with safeguarded L-BFGS, memory 10. Preserve force,
   energy and iteration tolerances, stereo checks and term-local derivatives.
   Positive-curvature updates preserve a positive inverse-Hessian approximation;
   non-descent directions and failed searches reset the history. The line search
   retains Armijo decrease and strong-Wolfe curvature tests.
3. Add the published UFF inversion energy for supported degree-three sp2 C/N/O
   and degree-three P centers, with three permutations sharing the force
   constant. Use bounded lone-pair/alternating-pi conjugation rules for common
   amides, anilines, amidines, esters and conjugated carbonyls. No charge is
   neutralized and no unsupported metal-coordination energy is invented.
4. Correct the DG overlap penalty: coincident atoms with a positive lower
   distance bound contribute a violation and a deterministic separating
   subgradient. They can no longer be silently accepted as zero penalty.
   Correct donor hybridization also corrects DG angle bounds for amides/esters.
5. Refine torsional coordinates as well as rigid translation and rotation after
   annealing. Record a local finite-mesh diagnostic for every exported pose.
   Search budget and seed sensitivity are evaluated separately.
6. Allow an initially out-of-box ligand to reach a feasible orientation instead
   of trapping the search in `inf-inf = NaN` rejection. A failed restart no
   longer aborts other independent restarts. Return an error when no restart
   finds a feasible pose, and record requested/returned/failed restart counts.
   A valid all-trans 20-carbon chain in a 20-Angstrom box reproduces the old
   failure independently of benchmark poses; the corrected test passes and
   still rejects an impossible 2-Angstrom box.

The recovery path is a regular Git revert; immutable historical results remain
available. Full run manifests and their source archives identify the actual
engine even when later tests or documentation are added to the working tree.

## What convergence means

**UFF minimization** retains both requirements:

```text
max_i |dE/dx_i| <= 1e-3 kcal mol^-1 Angstrom^-1
|E_new-E_old| <= 1e-8 * max(1, |E_new|)
```

Only unconstrained coordinates enter the force criterion. Energy stagnation,
small steps, line-search failure and reaching 2000 iterations do not substitute
for a small force. The result remains `converged`, `max_steps` or `stalled`.
This proves local first-order stationarity of the implemented potential, not a
global minimum, positive Hessian, solution-phase equilibrium or experimental
binding affinity. PDBQT rounding happens after full-precision minimization;
the force tolerance is not claimed for the rounded interchange coordinates.

**Why keep the threshold?** A fixed 20-molecule panel independent of docking
labels covers chains, aromatic/fused rings, stereochemistry, an amide, ester,
ions, a macrocycle and a phosphine. At RDKit-serialized aromatic graph inputs,
native UFF energies agree with independent RDKit energies within `1e-6`
kcal/mol and numerical gradients with RDKit analytic gradients within `1e-4`
kcal/mol/Angstrom. Actual maximum discrepancies in the recorded validation are
approximately `1e-13` and `6.5e-8`. Halving the differentiation step changes the
final force by less than `2.6e-8`, well below the stopping threshold.

Tightening the force criterion to `1e-4` converges on all 20 cases and changes
heavy-atom coordinates by at most `1.28e-4` Angstrom RMS, and energy by at most
`3.54e-7` kcal/mol. This supports retaining `1e-3` on this panel; it does not
establish universal error bounds for all molecules. The threshold was not
relaxed to improve benchmark coverage. The reference panel is an arithmetic
test after RDKit aromatic serialization, not proof of general parser/sanitizer
equivalence. See [the recorded results](../reference/uff/geometry-validation.json)
and [the generator](../tools/validate_geometry.py).

**Pose search** records `local_improvement`: the largest score decrease found by
testing positive/negative displacements of `0.001` Angstrom in translation and
`0.001` radians in rotation/torsion. The audit reports how many are below
`1e-5` score units. This is an explicitly specified finite-mesh diagnostic,
not a Cartesian gradient norm or a proof of global convergence. A different
seed and doubled steps/restarts measure sensitivity. Exact repeated output
from one seed is reproducibility, not independent search convergence.

**Experimental accuracy** remains receptor-frame symmetry-corrected heavy-atom
RMSD, Top-1/5/10 at the old 2.5 Angstrom threshold and separately at 2 Angstrom,
with full PoseBusters validity. Errors, skips and timeouts remain in the full
dataset denominator. Better minimization alone cannot certify correct binding.

## Protocol and evidence

`lbfgs_ablation` changes only the minimizer relative to v1 and repeats both full
redocking sets. `run_v2` is a preserved, interrupted intermediate run: the
separate search audit identified unfinished local refinement. `run_v3` adds
explicit final mesh polishing and preserves its completed PoseBusters phase;
the full campaign is interrupted following the independently reproduced
infeasible-initialization/restart bug. `run_v4` includes that fix and final mesh
polishing (up to 200 moves, never relabeling exhaustion as convergence), the
physical typing/inversion and torsional refinement fixes, and repeats 308
PoseBusters, 285 CASF-2016 and all 19,533
DUDE-Z compounds across the same five targets. Parameters remain seed 42,
pH 7.4, 20 Angstrom box, one DG candidate, ten restarts, 4000 steps and a
120-second timeout. Receptor preparation remains PDBFixer/OpenMM; ligand
tautomer/charge policy remains unchanged. Worker counts are recorded; timing
under concurrent execution is not an isolated performance benchmark.

```powershell
cargo test --workspace --locked
cargo build --release --locked -p chem-workflow --bin benchmark-bridge
target/reference-env/Scripts/python.exe tools/validate_geometry.py --out target/geometry-validation.json
target/reference-env/Scripts/python.exe -m benchmarks.run_iteration --out benchmarks/results/NEW_RUN
target/reference-env/Scripts/python.exe -m benchmarks.compare_runs --from run_v1 --to NEW_RUN
```

Evaluation-only operations `uff-evaluate` and `minimize-geometry` accept supplied
coordinates. The docking operation still generates its own ligand geometry;
experimental poses never initialize docking. `prepare-ligand` supports isolated
preparation diagnostics without a receptor. Changing the evaluation-only force
tolerance does not change native docking defaults.

The independent fixed 20-case search audit covers 1000 poses across the original
budget, a second seed, doubled restarts and doubled steps. All 1000 satisfy the
local mesh criterion after at most 25 additional moves. Global search
uncertainty remains: only 12/20 second-seed and doubled-restart comparisons,
and 13/20 doubled-step comparisons, keep their best pose within 1 Angstrom.
Small score changes must not be confused with unique-pose convergence.

The unfiltered first 1000 NCI inputs give 934 complete preparations, 21 UFF
coverage rejections, 15 PDBQT coverage rejections, 13 unconverged UFF cases,
12 disconnected structures, four DG failures and one other error. This is
measured partial coverage, not a claim of universal convergence. Evaluation-only
crystal minimization of the same hash-selected baseline 20 cases converges for
20/20 native and 20/20 RDKit UFF controls. Both keep 15/20 within 0.3 Angstrom
of the crystal pose; the remaining displacement is retained as a failed sanity
threshold. A free isolated-ligand minimum need not coincide with its constrained
crystal geometry, and optimizer convergence does not prove that causal account.

## Requested tools and the supplied conceptual materials

| Tool | Role and disposition for this increment |
|---|---|
| [RDKit](https://rdkit.org/) | Executed as independent energy/analytic-gradient reference; existing explicit external provider and preparation boundary retained. |
| [Molscrub](https://github.com/forlilab/molscrub) | ETKDG/UFF and microstate/protomer preparation are relevant alternate preparation controls. Enabling enumeration changes the tested states and must be a separately labelled protocol. Not silently substituted into run_v2. |
| [Meeko](https://github.com/forlilab/Meeko) | Existing environment provides Meeko 0.8.0. An explicit optional RDKit/Meeko/Vina control uses independent ETKDG/UFF coordinates and strict receptor templates on the fixed hash-selected 20 cases; its distinct typing and search budget are labelled separately. It does not replace the native path. |
| [ProDy](http://www.bahargroup.org/prody/) | Appropriate for later receptor ensemble/normal-mode analysis. Adding receptor states changes the fixed-receptor experiment and requires a separate benchmark. |
| [cctbx/reduce2](https://github.com/cctbx/cctbx_project) and [geostd](https://github.com/phenix-project/geostd/) | Relevant receptor H placement/orientation and chemical restraint control. Require a verified installation, dictionary revision and charge/topology identity checks; not an optimizer-convergence criterion. |
| [py3Dmol/3Dmol](https://3dmol.org/) | Optional inspection/visualization; a rendered plausible structure does not validate energy or pose convergence. Existing native HTML visualization remains available. |
| ML scoring | Deferred in this bounded repair. No model, training split or leakage-free validation contract is supplied. A learned scorer cannot fix a missing force-field term or an unconverged geometry. Any later pretrained model needs pinned weights, training-set overlap analysis and a separately reported control. |

The supplied documents discuss free energies, protonation/water, CS/IF,
ensembles, MD/MSM/BD, entropy, membranes/PTMs, covalent chemistry and kinetic
rates. These are scientifically distinct models and prerequisites, not terms
that can be inferred by tightening a docking stopping criterion. Current rigid
receptor docking makes no claim to compute kon/koff, free energies, induced fit,
water networks, membrane dynamics or QM/MM reaction barriers. Their suggested
RMSD thresholds do not replace the frozen 2.5-Angstrom comparison protocol.

Input provenance (SHA256; originals remain user attachments):

- Multiphysical/time-process concept: `bc7694b403dbb9ccf157652b68c61f607cfa289edff546dbb5a6512695caffa6`.
- Mathematical models/energy and motion: `fdce2108ec758ba02072ece550c7b312cb3e21db366acdb5eba032672dcaff2e`.

The independent primary implementation references are pinned in
[geometry-sources.json](../reference/uff/geometry-sources.json), including RDKit
Inversion.cpp, Utils.cpp, UFF Builder.cpp and BFGSOpt.h. BSD attribution is
retained alongside the source snapshots. L-BFGS uses the standard two-loop
recursion; it is not a claim of RDKit's dense-BFGS implementation equivalence.

The optional `python -m benchmarks.vina_control --source benchmarks/results/run_v1
--engine PATH_TO_VINA --out NEW_CONTROL_DIRECTORY` uses official AutoDock Vina
1.2.7, seed 42, exhaustiveness 8, up to ten modes, one CPU per job and a
120-second whole-task budget. Input ligand states and saved PDBFixer receptors
are retained, but geometry, PDBQT preparation, mode clustering and search differ
from the native campaign. Strict Meeko template failures remain in the subset
denominator; no `allow_bad_res` deletion is enabled. The published Windows
binary is downloaded only into ignored `target/`, with observed SHA256
`e0c4b2715e0c1a74f6e92d0f3be0328ac97542eafbc111e6b1efad897a73cce5`.
This is a diagnostic subset, not a full-benchmark substitute or global
convergence certificate. Toolchain and per-case results are retained separately
under `benchmarks/results/vina_control_20`. A paired control in
`vina_control_template_h_20` uses `--receptor-hydrogens template`: it strips H
and CONECT records, retains heavy-atom coordinates and reconstructs receptor
chemistry/H through strict Meeko templates. This is a different receptor
preparation policy, not a pH titration model. The first control's failures remain
recorded rather than being overwritten. Meeko's primary
[receptor overview](https://github.com/forlilab/Meeko/blob/develop/docs/source/rec_overview.rst)
documents optional input H, exact heavy-atom template matching, and template
assignment of connectivity/formal charges.

## Local raw-artifact storage

The full screening generates more raw files than the observed free disk space
could hold. Completed DUDE-Z task leaves are therefore packed losslessly into
stream-compressed `tar.xz` batches. The numerical code, inputs, outputs and CSV
denominators are unchanged. Every file is hashed, the archive is independently
read and checked, and the original is checked again before its generated task
leaf is removed. A transactional index is persisted before removal. An OS lock
prevents concurrent archivers and lets final sealing wait for archival to finish.
Active tasks, source datasets and historical runs are not compacted.

The local `dudez/case-archives/` batches are ignored by Git, like the original raw
case directories; `dudez/case-archive-index.json` publishes their inventories and
checksums. Each archive retains a full per-file SHA256 manifest. The first
200-case batch shrank from 134.7 MiB to 3.3 MiB without losing bytes. Tests cover
round-trip recovery, refusal to overwrite changed files, unsafe paths, and
retaining all sources when archive verification fails.

```powershell
python -m benchmarks.archive_cases --run benchmarks/results/run_v4 --compact --watch
python -m benchmarks.archive_cases --run benchmarks/results/run_v4 --restore benchmarks/results/run_v4/dudez/case-archives/batch-00001.tar.xz
```

`--results-only` restores just the small `result.json` cache entries for an
interrupted run, without expanding all raw coordinates. The normal resume
fingerprints still apply: changed engines, methods or inputs must not reuse
stale records. Full raw-file restoration is intended for inspection/replay and
requires enough disk space for the selected batch. Archival adds CPU/I/O load;
these concurrent runs do not establish an isolated throughput benchmark.
