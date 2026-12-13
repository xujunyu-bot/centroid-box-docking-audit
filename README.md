# Score–pose discordance in centroid-box docking: data and qc-kit

Repository: https://github.com/xujunyu-bot/centroid-box-docking-audit  

Companion repository for the manuscript

> **Score–pose discordance in centroid-box docking: a paired benchmark audit with a juvenile
> idiopathic arthritis case study**
> (submitted to *Journal of Molecular Graphics and Modelling*, 2026)

Every number in the paper can be regenerated from the files below; every figure has a matching
CSV, and `qc-kit` reproduces the 17-target audit in one command.

## Authors

Junyu Xu, Guo Chen, Jinfeng Hu, Mengyu Wu, Li Zhu
(Department of Pediatrics, The First Affiliated Hospital of Huzhou University, Huzhou, China)

## What is in the box

| path | content |
|---|---|
| `data/sample30_manifest.csv` | the 30 crystallographic complexes (stratified sample, seed 20261212) |
| `data/four_arm_results.csv` | the four-arm design: 30 complexes x 4 boxes (rec/lig × 22/30 Å), score, RMSD, event |
| `data/paired_results.csv` | the original two-box paired dockings (rec 30 Å vs lig 22 Å), per-mode scores and RMSDs |
| `data/containment_22A_ligand_boxes.csv` | fraction of crystal-site atoms inside each 22 Å ligand-centred box |
| `data/containment.csv` | geometry of each 30 A receptor-centred box |
| `data/rmsd_crosscheck.csv` | audit RMSD vs spyrmsd vs geometric-matching RMSD for all 60 top-1 poses |
| `data/docking_variants.csv` | seed replicates, exhaustiveness 32 subset, byte-identical repeat runs |
| `data/local17_audit.csv` | the 17 juvenile idiopathic arthritis targets |
| `data/literature_sample.csv` | the 30 sampled docking papers, six reporting items each |
| `data/posebusters_checks.csv` | PoseBusters geometry results for the 60 top-1 poses |
| `results/event_table.json` | arm-level event counts, Wilson intervals and paired McNemar tests |
| `qc_kit/` | the `qc-kit` command-line tool (selftest: 17/17 targets reproduced) |
| `Docking_QC_checklist.md` | one-page checklist for readers preparing a submission |

## Four-arm result (the paper's main table)

| box | edge | centre | events (of 30) | 95% CI |
|---|---|---|---|---|
| rec, 22 Å | 22 | receptor geometric centre | 20 | 48.8-80.8% |
| lig, 22 Å | 22 | ligand centroid | 11 | 21.9-54.5% |
| rec, 30 Å | 30 | receptor geometric centre | 24 | 62.7-90.5% |
| lig, 30 Å | 30 | ligand centroid | 14 | 30.2-63.9% |

Paired exact McNemar: rec vs lig at 22 A, 11 vs 2 discordant, p = 0.022; at 30 A, 10 vs 0, p = 0.0020.
Exhaustiveness 32 on the same ten complexes changed no classification in either arm.

## Reproduce

```bash
python -m venv .venv && . .venv/Scripts/activate   # Windows
pip install -r qc_kit/requirements.txt
qc-kit selftest --cases qc_kit/examples/inputs/cases_17.csv
```

Expected output: `selftest: 17 ok, 0 failed (tolerance 0.05)`.

## Notes and caveats

* The M4 literature sample covers 30 recent network-toxicology/network-pharmacology docking papers;
  JIA is a case study applied to the same protocol, not the sampling frame.
* The positive-control re-docking of mefenamate is reported as **not assessable** (the prepared ligand
  differs from the deposited crystal ligand; see Supplementary Note S1).
* The sampled complexes are drawn from a 359-case rebuild of the PoseBusters benchmark (the published
  paper reports 308); the 51-case difference is reported as a deviation, not resolved case by case.

## Licence

MIT (see `LICENSE`). Data are derived from the public PoseBusters benchmark and the wwPDB.