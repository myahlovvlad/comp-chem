# UFF coverage v1 reference evidence

`Params.cpp` and `AtomTyper.cpp` are frozen primary RDKit sources, distributed under the accompanying BSD license. URLs and exact SHA-256 values are in `docs/force-field-registry.json`. The original UFF paper is Rappé et al., JACS 1992, DOI: https://doi.org/10.1021/ja00051a040.

The v1 inventory is limited to ten coverage cases: five isolated-ion rows, S(VI), three charged nitrogen environments, and resonant O(-1). Reusing an existing UFF row for a supported charge environment does not neutralize that atom. General transition-metal coordination and charged states outside the stated rules are rejected in ligand minimization. Static receptor admission uses the existing Vina Met_D category; this is not a claim of a new metal coordination potential.

`tools/generate_uff_fixtures.py` uses independently installed RDKit (version/seed in `fixtures-manifest.json`) to generate small charged/sulfone fragments and read bond equilibrium lengths/force constants. `crates/force-field/tests/coverage_v1.rs` checks these constants, finite energies, new minimizer convergence, force derivatives against whole-energy differences, and stable ion–carbon vdW minima. No bonded metal angle geometry is claimed.

`plot-requirements.txt` pins an optional, separate plotting environment; it does not modify benchmark runtime dependencies:

```powershell
python -m venv target/plot-env
target/plot-env/Scripts/python -m pip install -r reference/uff/plot-requirements.txt
target/plot-env/Scripts/python tools/plot_convergence.py benchmarks/results/run_v1/diagnostics
```
