# Windows PowerShell version of run_all.sh. Run from the repository folder:
#   powershell -ExecutionPolicy Bypass -File .\run_all.ps1 -SkipFetch
# Switches:
#   -SkipFetch        reuse data\raw_entries.json instead of downloading a new snapshot
#   -SkipExtraFetch   reuse data\raw_extra.json
#   -SkipContacts     skip step 8 (crystal contacts; downloads up to 3,000 mmCIF files)
#   -PilotIds <file>  also refit without the pilot entries (JSON list of PDB IDs)
#   -Python <cmd>     Python command to use (default: python)
param(
  [switch]$SkipFetch,
  [switch]$SkipExtraFetch,
  [switch]$SkipContacts,
  [string]$PilotIds = "",
  [string]$Python = "python"
)
$ErrorActionPreference = "Stop"
$env:PYTHONUTF8 = "1"   # UTF-8 files and console on Windows
Set-Location -Path $PSScriptRoot
New-Item -ItemType Directory -Force -Path data, outputs | Out-Null

function Step([string[]]$cmdArgs) {
  Write-Host ">> $Python $($cmdArgs -join ' ')" -ForegroundColor Cyan
  & $Python @cmdArgs
  if ($LASTEXITCODE -ne 0) { throw "Step failed: $($cmdArgs[0])" }
}

if (-not $SkipFetch) {
  Step @("src/01_fetch_pdb_entries.py", "--out", "data/raw_entries.json")
} elseif (-not (Test-Path "data/raw_entries.json")) {
  throw "data\raw_entries.json not found. Copy it into the data folder, or run without -SkipFetch (this downloads a NEW snapshot, so all numbers will change)."
}
Step @("src/02_build_dataset.py", "--raw", "data/raw_entries.json", "--out", "data/entries_table.csv")
Step @("src/03_analyze_statistics.py", "--table", "data/entries_table.csv", "--out", "outputs/results.json")
Step @("src/04_cluster_robust_regression.py", "--table", "data/entries_table.csv", "--out", "outputs/cluster_robust.json")
Step @("src/05_make_figure.py", "--table", "data/entries_table.csv", "--out", "outputs/Fig1_resolution_by_ss_class.png")
Step @("src/06_r2_decomposition.py", "--table", "data/entries_table.csv", "--out", "outputs/r2_decomposition.json")

# ---- v1.1 extended analyses ----
if (-not $SkipExtraFetch) {
  Step @("src/01b_fetch_extra_fields.py", "--raw", "data/raw_entries.json", "--out", "data/raw_extra.json")
}
Step @("src/02b_add_extra_columns.py", "--table", "data/entries_table.csv", "--extra", "data/raw_extra.json", "--out", "data/entries_table_ext.csv")
$a7 = @("src/07_extended_analyses.py", "--table", "data/entries_table_ext.csv", "--out", "outputs/extended_results.json", "--fig", "outputs/Fig2_effect_by_subgroup.png")
if ($PilotIds -ne "") { $a7 += @("--pilot-ids", $PilotIds) }
Step $a7
if (-not $SkipContacts) {
  Step @("src/08_crystal_contacts.py", "--table", "data/entries_table.csv", "--out", "outputs/crystal_contacts.csv", "--summary", "outputs/crystal_contacts_summary.json")
}
Step @("src/09_fill_manuscript_values.py", "--outputs", "outputs", "--list")
Write-Host "All done. Compare outputs\ with expected_results\ (steps 3-6)." -ForegroundColor Green
Write-Host "To fill the manuscript: $Python src/09_fill_manuscript_values.py --outputs outputs --docx <manuscript>.docx <SI>.docx"
