# β-rich vs helix-rich protein crystal structures: resolution across the PDB

[![Code DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24600934.svg)](https://doi.org/10.5281/zenodo.24600934) [![Data DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24601243.svg)](https://doi.org/10.5281/zenodo.24601243)

This is the analysis code for a short communication. It asks whether the secondary-structure make-up of a protein relates to the resolution of its X-ray crystal structure, across the whole Protein Data Bank (PDB). Every X-ray entry is classified as helix-rich, β-rich or mixed. The script then compares their reported resolutions with non-parametric tests and effect sizes, removes sequence redundancy, and adjusts for confounders with regression.

**Main finding (27 Nov 2026 snapshot):** β-rich entries have slightly better reported resolution than helix-rich ones, about 0.1 Å or roughly 4–6% at 2 Å. The effect survives 30% sequence-identity deduplication and adjustment for size, oligomeric state, space group, solvent content, era, phasing method, organism, expression host, membrane proteins and antibodies. It is small, concentrated in small monomeric proteins, and its mechanism is untested.

## Data source

- **RCSB PDB Search API** (`https://search.rcsb.org/rcsbsearch/v2/query`) supplies the list of all entries with `exptl.method = X-RAY DIFFRACTION`. On 27 Nov 2026 this was 209,760 entries.
- **RCSB PDB Data API, GraphQL** (`https://data.rcsb.org/graphql`) supplies per-entry and per-entity metadata. See `src/01_fetch_pdb_entries.py` for the exact query.
- **Query date for the published numbers:** 27 November 2026. (A first run on 26 November 2026 gave the same entry count and nearly identical results; its raw file is not available, so the paper uses the 27 November run.)
- **The PDB grows every week.** A fresh fetch will give slightly different counts and statistics. Exact reproduction needs the same snapshot.

## Definitions

| Term | Definition |
|---|---|
| Helix / strand fraction | Residues covered by RCSB PROMOTIF `HELIX_P` (includes 3₁₀) / `SHEET` features on the first instance of each protein entity. Weighted by sample sequence length and summed over the entry's protein entities |
| Usable entry | ≥ 30 protein residues and a reported resolution |
| **helix-rich** | helix fraction ≥ 0.50 |
| **β-rich** | strand fraction ≥ 0.50 |
| **mixed** | all other entries |
| Antibody / Ig flag | Entity description matches antibody, Fab, immunoglobulin, nanobody/VHH, scFv, heavy/light chain, T-cell receptor and similar (names such as myosin or ferritin heavy chain excluded), **or** a Pfam immunoglobulin-domain annotation |
| Membrane flag | Any entity annotated by mpstruc, PDBTM or OPM |
| 30% / 50% cluster | RCSB sequence-identity group (`rcsb_polymer_entity_group_membership`) of the entry's largest protein entity. Deduplication keeps one random entry per group |
| Cliff's δ | P(helix-rich res > β-rich res) − P(<). Positive means β-rich has better (lower) resolution |
| Adjusted effect | OLS on log(resolution) with HC3 errors. The β-rich coefficient is reported as % change vs helix-rich. Covariates: log MW, log chains per ASU, log mean chain length, oligomeric state, space group (top 12), Matthews coefficient, deposition-year spline, phasing method, structural-genomics flag, source organism (top 10), expression host, Ig, membrane and nucleic-acid flags. R-free is added only as a sensitivity covariate, because it tracks resolution |

## Repository layout

```
src/01_fetch_pdb_entries.py         RCSB Search + GraphQL download (all X-ray entries)
src/02_build_dataset.py             one row per entry; classes; Ig / membrane flags; covariates
src/03_analyze_statistics.py        medians, IQR, Mann-Whitney, KS, Kruskal-Wallis, Cliff's delta,
                                    Hodges-Lehmann + bootstrap CI, 30%/50% dedup (+20 random picks),
                                    adjusted / median regression, R-free sensitivity, subgroups
src/04_cluster_robust_regression.py SEs clustered on 30% sequence clusters; class x MW interaction
src/05_make_figure.py               Figure 1 (violin + box, all entries and 30%-cluster set)
src/06_r2_decomposition.py          R² of each factor alone and drop-one ΔR² (Table S2)
src/01b_fetch_extra_fields.py       v1.1: Wilson B, temperature, radiation source, CATH domain classes
src/02b_add_extra_columns.py        v1.1: modelled-residue fractions and the extra columns
src/07_extended_analyses.py         v1.1: continuous fractions, cut-offs, modelled residues, CATH, Wilson B,
                                    data collection, total vs direct effect, pilot exclusion,
                                    2,000-resample CIs, subgroup forest plot (Figure 2)
src/08_crystal_contacts.py          v1.1: secondary structure of crystal-contact residues (gemmi + freesasa)
src/09_fill_manuscript_values.py    v1.1: writes the new numbers into the manuscript tokens [[KEY]]
src/common.py                       shared covariate preparation, model formulas, dedup helper
tests/smoke_test.sh                 runs steps 2-7 and 9 on SYNTHETIC data, then the validation scripts (no network)
tests/crosscheck_independent.py     v1.1.2: recomputes the headline numbers with separate code (imports nothing from src/)
tests/validate_known_answer.py      v1.1.2: known-answer simulation (planted effects, confounder, false positives)
tests/known_proteins_check.py       v1.1.2: class assignment of 20 textbook proteins
tests/build_table_from_archive.py   v1.1.2: builds data/entries_table.csv from the Zenodo zip with little memory
run_all.sh                          runs every step (Linux/macOS, bash)
run_all.ps1                         the same for Windows PowerShell
expected_results/validation/        v1.1.2: outputs of the 28 Nov 2026 validation run
expected_results/                   results.json, cluster_robust.json, r2_decomposition.json, extended_results.json, crystal_contacts_summary.json from the 27 Nov 2026 run
figures/                            Fig1_resolution_by_ss_class.png, Fig2_effect_by_subgroup.png (600 dpi, 27 Nov 2026 run)
```

## Reproduce

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt          # published numbers made with Python 3.11.9 on Windows
./run_all.sh                             # full fetch (~0.6 GB JSON, about 10 min) + analysis (~1.5 min)
# or, if you already have data/raw_entries.json:
SKIP_FETCH=1 ./run_all.sh
# quick test of the fetcher only:
python src/01_fetch_pdb_entries.py --out data/raw_test.json --limit 200
```

Outputs go to `outputs/`: `results.json`, `cluster_robust.json`, `r2_decomposition.json`, `Fig1_resolution_by_ss_class.png`, and from v1.1 `extended_results.json`, `Fig2_effect_by_subgroup.png`, `crystal_contacts.csv` and `crystal_contacts_summary.json`.

### Using the archived input data

The exact input files for the published numbers are archived on Zenodo (https://doi.org/10.5281/zenodo.24601243, CC0 1.0). Download `pdb_snapshot_27nov2026.zip`, unzip `raw_entries.json` and `raw_extra.json` into `data/`, and run with `SKIP_FETCH=1 SKIP_EXTRA_FETCH=1 ./run_all.sh` (Windows: `.\run_all.ps1 -SkipFetch -SkipExtraFetch`). This reproduces `expected_results/` without a new download.

### Windows (PowerShell)

```powershell
cd <folder with the repository>
python -m pip install -r requirements.txt
powershell -ExecutionPolicy Bypass -File .\run_all.ps1 -SkipFetch
```

### v1.1 steps on their own

```bash
# needs data/raw_entries.json from step 1
python src/01b_fetch_extra_fields.py --raw data/raw_entries.json --out data/raw_test_extra.json --limit 200   # quick test first
SKIP_FETCH=1 ./run_all.sh                                          # everything else
SKIP_FETCH=1 PILOT_IDS=data/pilot_ids.json ./run_all.sh            # also drop the 5,877 pilot entries
python src/09_fill_manuscript_values.py --outputs outputs --docx Beta_Rich_Diffraction_Communication_v2.docx Beta_Rich_Diffraction_Supporting_Information_v2.docx
bash tests/smoke_test.sh                                           # code check on synthetic data, no network
```

Step 9 first checks that `outputs/results.json` matches `expected_results/results.json`. With a new snapshot the check will warn you: then every number in the manuscript changes, not only the new ones. Steps 3–8 use fixed random seeds, so the same raw snapshot and package versions give the same output.

## Expected results (27 Nov 2026 snapshot)

| Number in the communication | Value | Where in the output |
|---|---|---|
| Usable X-ray entries | 205,624 | `results.json → N_total` |
| Class sizes helix-rich / mixed / β-rich | 62,979 / 122,259 / 20,386 | `summary_all.*.N` |
| Median resolution helix-rich / mixed / β-rich | 2.00 / 2.02 / 1.92 Å | `summary_all.*.median` |
| Cliff's δ (helix-rich vs β-rich) | 0.104 (2,000-resample CI 0.095–0.113) | `tests_all[…].cliffs_delta`; `extended_results.json → I_bootstrap` |
| Hodges–Lehmann shift | 0.10 Å | `… .HL_shift_A` |
| Mann–Whitney p; KS D | 1.3 × 10^-111; 0.088 | `… .MWU_p, KS_D` |
| Kruskal–Wallis H | 1011 | `tests_all.kruskal_H` |
| 30% clusters: median helix-rich vs β-rich | 2.10 vs 1.96 Å (δ = 0.177; shift 0.15 Å) | `summary_dedup30`, `tests_dedup30` |
| 20 random cluster picks: δ range | 0.142–0.189 | `dedup30_20seeds.cliff_range` |
| Adjusted effect (β-rich vs helix-rich) | −4.58% (95% CI −4.94 to −4.23) | `regression.adjusted` |
| Cluster-robust CI | −6.65 to −2.47% | `cluster_robust.json` |
| With R-free (sensitivity) | −2.52% | `regression["adjusted+Rfree(sensitivity)"]` |
| Adjusted median regression | −0.089 Å | `regression.median_regression_adjusted` |
| 30% clusters, adjusted | −5.97% | `regression.adjusted_dedup30` |
| Monomers: β-rich vs helix-rich median | 1.70 vs 1.91 Å (δ = 0.227) | `stratified.olig.monomer` |
| Hetero-oligomers | δ = 0.014, p = 0.14 | `stratified.olig["hetero-oligomer"]` |
| v1.1: adjusted effect per +10 points strand / helix | −2.06% / −0.98% | `extended_results.json → A_continuous` |
| v1.1: adjusted effect at cut-offs 40 / 50 / 60% | −2.94% / −4.58% / −7.42% | `B_thresholds` |
| v1.1: CATH mainly β vs mainly α (δ; adjusted) | 0.068; −4.81% | `D_CATH` |
| v1.1: Wilson B, adjusted / adjusted + log(resolution) | −10.73% / −3.82% | `E_WilsonB` |
| v1.1: crystal contacts per 100 residues, helix-rich / β-rich | 19.56 / 23.19 | `crystal_contacts_summary.json` |

## Validation (v1.1.2)

Three scripts check that the analysis gives correct numbers, not only that it runs. They were run on 28 Nov 2026 on the archived input data (https://doi.org/10.5281/zenodo.24601243); the outputs are in `expected_results/validation/`. All checks passed.

```bash
pip install ijson
python tests/build_table_from_archive.py --zip pdb_snapshot_27nov2026.zip --out data/entries_table.csv
python tests/crosscheck_independent.py --table data/entries_table.csv --results expected_results/results.json
python tests/validate_known_answer.py  --table data/entries_table.csv --reps 20 --reps-dir outputs/validation_reps
python tests/known_proteins_check.py
```

1. **Rebuilding the table from the archive** gives 205,624 usable entries (62,979 helix-rich, 122,259 mixed, 20,386 β-rich), the same as `expected_results/results.json`.
2. **Independent re-calculation** (`crosscheck_independent.py`): 18 of 18 numbers agree with `results.json`, including the adjusted effect, −4.58% (95% CI −4.94 to −4.23), recomputed with plain numpy least squares and a hand-written HC3 covariance.
3. **Known-answer simulation** (`validate_known_answer.py`, 20 replicates per scenario on the real 202,757-row covariate table): the resolution values are replaced with simulated ones carrying a known β-rich effect, and step 3's own regression is run.

| Planted effect | Mean estimate (SD) | 95% CI contains truth | p < 0.05 |
|---|---|---|---|
| −10% | −9.93% (0.23) | 18/20 | 20/20 |
| −5% | −4.98% (0.21) | 20/20 | 20/20 |
| −2% | −1.99% (0.23) | 18/20 | 20/20 |
| 0% | +0.03% (0.17) | 20/20 | 0/20 |
| −5%, with β-rich entries given 0.4× molecular weight and molecular weight affecting resolution | unadjusted −14.78%, adjusted −4.98% | adjusted 19/20 | – |

4. **Known proteins** (`known_proteins_check.py`): of 20 textbook proteins, none was put in the opposite class (no all-α protein called β-rich, no all-β protein called helix-rich). All 6 all-α proteins are helix-rich. Because the classes follow secondary-structure content (≥ 50% of residues) rather than fold, 5 of 8 all-β proteins (40–50% strand) fall in "mixed", and 2 of 6 α/β or α+β proteins (TIM, adenylate kinase; just over 50% helix) fall in "helix-rich".

`validate_known_answer.py` gives each replicate its own random stream, so the run can be split into short pieces (`--reps-dir DIR --time-budget 35`, repeated until it prints the summary). The 28 Nov run was done this way on Linux (Python 3.10.12, numpy 2.2.6, pandas 2.3.3, scipy 1.15.3, statsmodels 0.15.0) and repeated in one piece with Python 3.13 and the package versions in `requirements.txt`; the estimates and confidence limits were identical. Details are in `expected_results/validation/README.md`.

## Caveats

- Resolution is the depositor-reported value, and high-resolution cutoff conventions have changed over time.
- Secondary-structure fractions use the full sample sequence as the denominator, so unmodelled residues count as neither helix nor strand.
- The Ig and membrane flags come from keywords and annotations, so they are approximate.
- The PDB contains only successful structures, and all results are observational associations.
- Fold class explains very little of the variance in resolution (R² ≈ 0.006 on its own).
- The bootstrap CI for the full-set Hodges–Lehmann shift collapses to 0.10–0.10 Å because resolutions are reported in 0.01 Å steps. From v1.1 the uncertainty of the full-set effect is given as a 2,000-resample CI for Cliff's δ instead.
- Wilson B is reported by depositors for only part of the PDB, so the Wilson-B check uses a subset.
- The crystal-contact analysis (step 8) uses single-chain monomers only and the deposited HELIX/SHEET records; it is exploratory.

## Citation, license and contact

See `CITATION.cff`. The code is under the MIT License (see `LICENSE`). The data come from the RCSB PDB; please also cite Berman *et al.* (2000), *Nucleic Acids Res.* 28, 235–242, https://doi.org/10.1093/nar/28.1.235.

Contact: please open a GitHub issue.
