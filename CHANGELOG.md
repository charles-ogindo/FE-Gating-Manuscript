# Changelog

Notable changes to this reviewer and reproduction repository.

## 2026-12-17 — Decoy and ligand-specific core records added

The screening records were regenerated under the current gate; a verdict is
qualified or declined. The decoy poses with their core retention and the
ligand-specific cores for the five rescued runs were added under `data/benchmark/`.
The reference cores carry their residue lists in `core_contacts`; hold frequencies are not stored for these receptors.
The beta-tubulin reference core is included as its residue list.

## 2026-12-17 — Repository aligned with the submitted manuscript

The repository now holds only the material that supports the manuscript
"A Formal Gate for Endpoint Free-Energy Estimation".

- Development logs, per-run diagnostic sweeps and intermediate result tables
  were removed. They described method states that the manuscript does not use,
  and a reader comparing them against the manuscript would find figures that
  do not correspond.
- The scripts whose only output was one of those tables were removed with
  them.
- `README.md` was rewritten. It states the two conditions of the gate, the
  contact definition, the calibration of the core contacts, the ligand-specific
  core step for established binders, and the role of the effective sample size.
- A verdict is recorded as qualified or declined.

## 2026-09-28 — Benchmark data added

Fourteen-receptor benchmark records, the retention threshold sweep and the
figure scripts.
