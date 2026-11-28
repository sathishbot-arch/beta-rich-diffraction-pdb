# Validation run, 28 November 2026

Input: the archived 27 Nov 2026 snapshot, https://doi.org/10.5281/zenodo.24601243 (`pdb_snapshot_27nov2026.zip`, MD5 d121b9298662aa5aecc28841be354c85). The table was built with `tests/build_table_from_archive.py`: 205,624 usable entries (62,979 helix-rich, 122,259 mixed, 20,386 β-rich); MD5 of the resulting `entries_table.csv` was ed61c8eb31dfe0b3e0c025b4ef3a1ce0.

| File | Made by | Result |
|---|---|---|
| `crosscheck_independent.txt` | `tests/crosscheck_independent.py --results expected_results/results.json` | 18/18 values agree |
| `known_answer_real.json` | `tests/validate_known_answer.py --reps 20` | all checks passed |
| `known_answer_reps/*.jsonl` | the same run, one line per replicate | 5 scenarios × 20 replicates |
| `known_proteins_raw.json` | 20 entries fetched with the step-1 GraphQL query on 28 Nov 2026, reduced to the fields step 2 reads | input for the next file |
| `known_proteins_classification.csv` | `tests/known_proteins_check.py` | no helix-rich ↔ β-rich swap |

Environments. The known-answer run was done twice, with identical estimates and confidence limits (p-values agreed to a relative 10⁻⁹):

- in short pieces with `--reps-dir` on a Linux shell with Python 3.10.12, numpy 2.2.6, pandas 2.3.3, scipy 1.15.3, statsmodels 0.15.0;
- in one piece with Python 3.13.18, numpy 2.4.6, pandas 3.1.1, scipy 1.17.1, statsmodels 0.15.0, patsy 1.0.3 (the files in this folder).
