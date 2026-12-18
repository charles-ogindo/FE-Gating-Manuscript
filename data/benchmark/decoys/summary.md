# Decoy and control poses: per-band summary

Source rows: `poses.csv` (3457 poses; MCL1, SYK, PDE2, thrombin, PTP1B). Displacement is the ligand heavy-atom RMSD from the supplied pose, no superposition (stored `displacement_post` in `benchmark/decoys/manifest.jsonl`). SD is the population SD (ddof 0), the convention of `benchmark/decoys/generate_decoys.py::_sd`. Rejected = reference-core retention < 0.70.

| band | contact-retention range (nominal, own contacts) | observed own-contact range | poses | mean displacement (Å) | min (Å) | max (Å) | SD (Å) | rejected | rejected fraction |
|---|---|---|---|---|---|---|---|---|---|
| 0 | control (minimized supplied pose) | 0.900 to 1.000 | 134 | 0.05 | 0.01 | 0.12 | 0.02 | 0 | 0.000 |
| 1 | [0.80, 0.95) | 0.800 to 0.944 | 670 | 1.14 | 0.20 | 6.98 | 0.74 | 25 | 0.037 |
| 2 | [0.70, 0.80) | 0.700 to 0.789 | 647 | 2.02 | 0.24 | 8.45 | 1.09 | 172 | 0.266 |
| 3 | [0.55, 0.70) | 0.550 to 0.692 | 666 | 2.95 | 0.47 | 8.79 | 1.59 | 490 | 0.736 |
| 4 | [0.30, 0.55) | 0.300 to 0.545 | 670 | 5.13 | 1.29 | 9.36 | 2.01 | 668 | 0.997 |
| 5 | [0.00, 0.30) | 0.059 to 0.294 | 670 | 7.32 | 3.63 | 8.95 | 0.81 | 670 | 1.000 |

## Observation on band membership

0 of the 3323 band 1-5 poses have an own-contact retention outside their band's nominal half-open range. Band numbers are reproduced as stored; none was reassigned.
