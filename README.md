# β-rich vs helix-rich protein crystal structures: resolution across the PDB

This is the analysis code for a short communication. It asks whether the secondary-structure make-up of a protein relates to the resolution of its X-ray crystal structure, across the whole Protein Data Bank (PDB). Every X-ray entry is classified as helix-rich, β-rich or mixed. The script then compares their reported resolutions with non-parametric tests and effect sizes, removes sequence redundancy, and adjusts for confounders with regression.

**Main finding (26 Nov 2026 snapshot):** β-rich entries diffract to slightly better resolution than helix-rich ones, about 0.1 Å or roughly 4–6% at 2 Å. The effect survives 30% sequence-identity deduplication and adjustment for size, oligomeric state, space group, solvent content, era, phasing method, organism, expression host, membrane proteins and antibodies. It is small, concentrated in small monomeric proteins, and its mechanism is untested.

## Data source

- **RCSB PDB Search API** (`https://search.rcsb.org/rcsbsearch/v2/query`) supplies the list of all entries with `exptl.method = X-RAY DIFFRACTION`. On 26 Nov 2026 this was 209,760 entries.
- **RCSB PDB Data API, GraphQL** (`https://data.rcsb.org/graphql`) supplies per-entry and per-entity metadata. See `src/01_fetch_pdb_entries.py` for the exact query.
- **Query date for the published numbers:** 26 November 2026.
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
src/common.py                       shared covariate preparation, model formulas, dedup helper
run_all.sh                          runs steps 1-5
expected_results/                   results.json, cluster_robust.json, r2_decomposition.json from the 26 Nov 2026 run
figures/                            Fig1_resolution_by_ss_class.png (300 dpi)
```

## Reproduce

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt          # tested with Python 3.13.5
./run_all.sh                             # full fetch (~0.6 GB JSON, about 10 min) + analysis (~1.5 min)
# or, if you already have data/raw_entries.json:
SKIP_FETCH=1 ./run_all.sh
# quick test of the fetcher only:
python src/01_fetch_pdb_entries.py --out data/raw_test.json --limit 200
```

Outputs go to `outputs/`: `results.json`, `cluster_robust.json` and `Fig1_resolution_by_ss_class.png`. Steps 3–5 use fixed random seeds. On the same raw snapshot they reproduce `expected_results/` exactly, which was checked on the original data.

## Expected results (26 Nov 2026 snapshot)

| Number in the communication | Value | Where in the output |
|---|---|---|
| Usable X-ray entries | 205,624 | `results.json → N_total` |
| Class sizes helix-rich / mixed / β-rich | 62,953 / 122,296 / 20,375 | `summary_all.*.N` |
| Median resolution helix-rich / mixed / β-rich | 2.00 / 2.02 / 1.92 Å | `summary_all.*.median` |
| IQR helix-rich / β-rich | 1.71–2.40 / 1.60–2.34 Å | `summary_all.*.q1, q3` |
| Cliff's δ (helix-rich vs β-rich) | 0.105 | `tests_all["helix-rich vs β-rich"].cliffs_delta` |
| Hodges–Lehmann shift | 0.10 Å | `… .HL_shift_A` |
| Mann–Whitney p; KS D | 6.6 × 10⁻¹¹³; 0.088 | `… .MWU_p, KS_D` |
| Kruskal–Wallis H | 1020 (p = 2.6 × 10⁻²²²) | `tests_all.kruskal_H, kruskal_p` |
| 30% clusters: median helix-rich vs β-rich | 2.10 vs 1.96 Å (δ = 0.175; shift 0.15 Å, CI 0.13–0.20) | `summary_dedup30`, `tests_dedup30` |
| 20 random cluster picks: δ range | 0.148–0.177 | `dedup30_20seeds.cliff_range` |
| Adjusted effect (β-rich vs helix-rich) | −4.6% (95% CI −5.0 to −4.3) | `regression.adjusted` |
| Cluster-robust CI | −6.7 to −2.5% | `cluster_robust.json` |
| With R-free (sensitivity) | −2.6% | `regression["adjusted+Rfree(sensitivity)"]` |
| Adjusted median regression | −0.089 Å | `regression.median_regression_adjusted` |
| 30% clusters, adjusted | −5.6% | `regression.adjusted_dedup30` |
| Monomers: β-rich vs helix-rich median | 1.70 vs 1.91 Å (δ = 0.23) | `stratified.olig.monomer` |
| Hetero-oligomers | 2.20 vs 2.20 Å (δ = 0.01, p = 0.15) | `stratified.olig["hetero-oligomer"]` |
| Ig share of β-rich; β-rich Ig vs non-Ig median | 31.3%; 2.2 vs 1.8 Å | `confounder_profile`, `beta_Ig_vs_nonIg` |

## Caveats

- Resolution is the depositor-reported value, and high-resolution cutoff conventions have changed over time.
- Secondary-structure fractions use the full sample sequence as the denominator, so unmodelled residues count as neither helix nor strand.
- The Ig and membrane flags come from keywords and annotations, so they are approximate.
- The PDB contains only successful structures, and all results are observational associations.
- Fold class explains very little of the variance in resolution (R² ≈ 0.006 on its own).
- The bootstrap CI for the full-set Hodges–Lehmann shift collapses to 0.10–0.10 Å because resolutions are reported in 0.01 Å steps.

## Citation, license and contact

See `CITATION.cff` (to be completed when the communication is published). The code is under the MIT License (see `LICENSE`). The data come from the RCSB PDB; please also cite Berman *et al.* (2000), *Nucleic Acids Res.* 28, 235–242, https://doi.org/10.1093/nar/28.1.235.

Contact: please open a GitHub issue.
