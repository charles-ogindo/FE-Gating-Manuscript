# FE-Gating-Manuscript

Reviewer and reproduction repository for the manuscript **"A Formal Gate for
Endpoint Free-Energy Estimation"** (Ogindo, C.).

The repository holds the method source, the benchmark records, the calibration
records and the scripts that reproduce the reported figures and the
beta-tubulin analysis. The interactive application that surrounds the method,
comprising the web frontend, the viewer, the API server, authentication and the
job database, is excluded, because it is not evidence for any claim in the
manuscript.

---

## The gate

A trajectory qualifies for endpoint free-energy estimation when it satisfies
two structural conditions.

1. **Pose convergence.** The running mean of the pocket-aligned pose RMSD
   converges and stays within a specified tolerance until the end of the
   trajectory.
2. **Core-contact retention.** The ligand retains a mean fraction of at least
   0.70 of the applicable core contacts over the converged window.

A receptor residue contacts the ligand when the shortest distance between their
heavy atoms is less than 4.0 A. Core contacts are derived from six replicate
simulations of a reference ligand, which is the ligand of highest measured
affinity in a benchmark series, or an experimentally established binder at the
site in a prospective screen.

When an experimentally established binder fails the reference-contact
criterion, replicate simulations of that ligand yield a ligand-specific core,
and the gate evaluates retention of that core in the same trajectory. For a
compound of unknown affinity the reference core governs qualification, and
ligand-specific contacts are reported as a diagnostic.

The effective number of independent samples is reported for each trajectory.
It can prompt a recommendation to extend a simulation. It does not change the
qualification verdict.

A verdict is **qualified** or **declined**. The record states which condition a
declined trajectory failed.

---

## Layout

```
backend/app/
  free_energy/        gate logic, MM-GBSA scoring, convergence sampling, artifact schema
    gating.py           qualification logic
    sampling.py         convergence and sampling-plan logic
    energy_convergence.py  autocorrelation-corrected convergence and effective sample size
    mmgbsa.py           MM-GBSA energy decomposition
    mmgbsa_runner.py    MM-GBSA over MD frames
    protocol.py         end-to-end protocol descriptor
  md/
    engine_openmm.py    explicit-solvent MD engine
    engine_surrogate.py RDKit fallback engine for the test suite
    analyze.py          RMSD, contact and retention analysis
    io.py               docked-pose resolution
    report.py           MD report bundle
    figures.py          MD figures
    job.py              run_md_job orchestrator
  docking/
    md_receptor_prep.py receptor preparation, cofactors, ion templates
  utils/rmsd.py         Kabsch superposition
backend/tests/          hermetic test suite, synthetic trajectories, no GPU or network

data/benchmark/
  calibration/          per-receptor core-contact sets and retention frequencies
  decoys/               displaced decoy and control poses gated against the reference core
  ligand_specific_cores/ cores derived from replicate runs of the ligand itself, for rescued runs
  screening/            one record per screening run: estimated and measured binding
                        free energy, and the qualification verdict
  stage9_threshold_sweep.json  qualification outcomes at retention thresholds 0.60, 0.70, 0.80

scripts/
  run_replicates_taxol.py       replicate MD sweep for the beta-tubulin calibration
  aggregate_replicates_taxol.py replicate aggregator
  stability_diagnostics.py      per-run convergence diagnostics
  fe_windows.py                 operative-window estimates and effective sample size
  pocket_aligned_rmsd.py        pocket-frame RMSD diagnostic
  stage9_threshold_sweep.py     threshold sweep

figures/                figure scripts and rendered panels
structures/             worked-example coordinates
examples/               worked example inputs
docs/
  meeko_env.lock.txt    exact conda environment (conda list --explicit)
  energy_convergence_calibration.json
```

Starting coordinates for beta-tubulin derive from Protein Data Bank entry
1JFF, which is not redistributed here. Fetch it from the PDB.

---

## Reproducing the reported results

The environment is pinned in `docs/meeko_env.lock.txt`.

```
conda create --name fegate --file docs/meeko_env.lock.txt
conda activate fegate
python -m pytest backend/tests -q
```

The test suite runs on synthetic trajectories and needs no GPU, database or
network.

Benchmark simulations ran under Windows Subsystem for Linux 2 on a single
NVIDIA GeForce RTX 3060 Ti with 8 GB of memory.

---

## Components

Docking uses AutoDock Vina (v1.2.5) and supports GNINA. Molecular dynamics uses
OpenMM. RDKit (2024.03.5) assigns ligand bond orders from a SMILES template.
Open Babel prepares receptors. The force-field stack is AMBER14 protein
parameters with the associated TIP3P ion templates, GAFF-2.11 ligand
parameters, AM1-BCC partial charges, explicit TIP3P solvent under NPT, and
OBC2 implicit solvent at the MM-GBSA stage.

---

## License

MIT. See `LICENSE`.
