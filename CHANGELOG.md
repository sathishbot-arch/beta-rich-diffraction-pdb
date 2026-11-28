# Changelog

## v1.1.2 (validation)

No change to `src/` or to any number in `expected_results/`. New files that check the analysis is correct:

- `tests/crosscheck_independent.py`: recomputes the headline numbers (class counts, medians, Cliff's delta, Mann-Whitney, Kruskal-Wallis, unadjusted and adjusted regression with HC3 95% CIs) with separate code that imports nothing from `src/`, and compares them with `results.json`.
- `tests/validate_known_answer.py`: replaces the resolution values with simulated ones that carry a known beta-rich effect (-10, -5, -2 and 0%, and -5% with a molecular-weight confounder) and checks that step 3's own regression recovers it (bias, 95% CI coverage, false-positive rate). Each replicate has its own random stream, so a run can be split and resumed (`--reps-dir`, `--time-budget`).
- `tests/known_proteins_check.py`: classifies 20 textbook proteins (all-alpha, all-beta, alpha/beta, alpha+beta) with step 2's code.
- `tests/build_table_from_archive.py`: builds `data/entries_table.csv` straight from the Zenodo zip with little memory (streams the 570 MB JSON through step 2's `entry_row()`).
- `tests/smoke_test.sh` now also runs the three validation scripts on synthetic data.
- `expected_results/validation/`: output of the 28 Nov 2026 validation run on the archived 27 Nov 2026 snapshot (all checks passed). See the README section "Validation".

## v1.1.1 (re-release of v1.1.0)

The v1.1.0 release on GitHub and Zenodo missed the updated `src/`, `expected_results/`, `figures/` and `tests/` folders because of an upload error. v1.1.1 contains the complete code and expected outputs that produced the numbers in the manuscript. There are no other changes.

## v1.1.0 (pre-submission revision)

Steps 1–6 and every number in `expected_results/` are unchanged. New steps:

- `src/01b_fetch_extra_fields.py`: fetches Wilson B, data-collection temperature, radiation source and CATH domain classes for the same entry IDs.
- `src/02b_add_extra_columns.py`: helix and strand fractions over modelled residues only, plus the new columns.
- `src/07_extended_analyses.py`: continuous strand and helix fractions, class cut-offs of 40/50/60%, modelled-residue classes, CATH classes, Wilson B, temperature and source, total vs direct effect (with and without the Matthews coefficient and space group), optional exclusion of the pilot entries, 2,000-resample CIs, and the subgroup forest plot (Figure 2).
- `src/08_crystal_contacts.py`: secondary structure of crystal-contact residues in single-chain crystals (gemmi + FreeSASA). Exploratory.
- `src/09_fill_manuscript_values.py`: writes the new values into the manuscript tokens `[[KEY]]` and inserts Figure 2, so that no value is typed by hand. It warns if the step-3 numbers no longer match `expected_results/`.
- `tests/`: a smoke test on synthetic data that checks the code runs without a network connection. Its numbers mean nothing.
- Figure 1 is now written at 600 dpi (`--dpi`). LICENSE and CITATION.cff name the author.
- `expected_results/` and `figures/` now come from the 27 Nov 2026 run (Python 3.11.9, Windows); `requirements.txt` lists the exact package versions of that run.
- Windows support: `run_all.ps1`, and every script now reads and writes UTF-8 explicitly.
- The pilot-exclusion check (`--pilot-ids`) is optional; it was not run for the paper because the pilot entry list is not available.
