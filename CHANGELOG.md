# Changelog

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
