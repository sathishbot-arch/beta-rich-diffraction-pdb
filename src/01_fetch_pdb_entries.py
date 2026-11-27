#!/usr/bin/env python3
"""Step 1 - Fetch X-ray PDB entries and per-entry metadata from the RCSB PDB Data API.

What it does
  1. Gets the list of all entries whose experimental method is X-ray diffraction,
     using the RCSB Search API (unless --ids-file is given).
  2. Queries the RCSB Data API (GraphQL, https://data.rcsb.org/graphql) in batches of
     100 entries for: resolution, space group, molecular weight, chain counts,
     deposition date, R-free, phasing method, Matthews coefficient / solvent content,
     structural-genomics flag, global oligomeric state of the first assembly and,
     per protein entity: sequence length, description, source organism, expression
     host, 30%/50%/... sequence-identity group IDs, Pfam / membrane annotations and
     the PROMOTIF helix (HELIX_P) / strand (SHEET) coverage of the first instance.
  3. Slims the records (drops GO/InterPro annotations and unused features) and writes JSON.

Usage
  python src/01_fetch_pdb_entries.py --out data/raw_entries.json            # all X-ray entries
  python src/01_fetch_pdb_entries.py --out data/raw_test.json --limit 200   # quick test
Options: --ids-file FILE (JSON list of entry IDs), --sample N (random subset, seed 2026),
         --threads 6.
The PDB grows every week, so a fresh fetch will not give exactly the published numbers.
"""
import argparse, json, random, time
from concurrent.futures import ThreadPoolExecutor
import requests
import sys as _sys
if hasattr(_sys.stdout, 'reconfigure'):
    _sys.stdout.reconfigure(encoding='utf-8', errors='replace')  # Windows consoles

GRAPHQL_URL = "https://data.rcsb.org/graphql"
SEARCH_URL = "https://search.rcsb.org/rcsbsearch/v2/query"

QUERY = """query($ids:[String!]!){entries(entry_ids:$ids){rcsb_id
rcsb_entry_info{resolution_combined molecular_weight deposited_polymer_monomer_count polymer_entity_count_protein polymer_entity_count_nucleic_acid deposited_polymer_entity_instance_count}
rcsb_accession_info{deposit_date}
refine{ls_R_factor_R_free pdbx_method_to_determine_struct}
exptl_crystal{density_Matthews density_percent_sol}
symmetry{space_group_name_H_M}
pdbx_SG_project{initial_of_center}
assemblies{rcsb_struct_symmetry{oligomeric_state kind}}
polymer_entities{rcsb_id entity_poly{rcsb_entity_polymer_type rcsb_sample_sequence_length}
rcsb_polymer_entity{pdbx_description}
rcsb_entity_source_organism{scientific_name}
rcsb_entity_host_organism{scientific_name}
rcsb_polymer_entity_group_membership{group_id aggregation_method similarity_cutoff}
rcsb_polymer_entity_annotation{type name}
polymer_entity_instances{rcsb_polymer_instance_feature_summary{type coverage}}}}}"""

# Annotation types kept (Pfam for Ig detection; mpstruc/PDBTM/OPM/MemProtMD for membrane proteins)
KEEP_ANNOTATIONS = {"Pfam", "mpstruc", "PDBTM", "OPM", "MemProtMD", "SCOP", "SCOP2", "CATH", "ECOD"}
KEEP_FEATURES = ("HELIX_P", "SHEET", "UNOBSERVED_RESIDUE_XYZ")


def list_xray_ids():
    """Return all PDB entry IDs with experimental method X-RAY DIFFRACTION (RCSB Search API)."""
    q = {"query": {"type": "terminal", "service": "text",
                   "parameters": {"attribute": "exptl.method", "operator": "exact_match",
                                  "value": "X-RAY DIFFRACTION"}},
         "return_type": "entry", "request_options": {"return_all_hits": True}}
    r = requests.post(SEARCH_URL, json=q, timeout=300)
    r.raise_for_status()
    return [h["identifier"] for h in r.json()["result_set"]]


def slim(entry):
    """Drop bulky fields we do not use, to keep the JSON small."""
    for p in entry.get("polymer_entities") or []:
        p["rcsb_polymer_entity_annotation"] = [a for a in (p.get("rcsb_polymer_entity_annotation") or [])
                                               if a["type"] in KEEP_ANNOTATIONS]
        for inst in p.get("polymer_entity_instances") or []:
            inst["rcsb_polymer_instance_feature_summary"] = [
                f for f in (inst.get("rcsb_polymer_instance_feature_summary") or []) if f["type"] in KEEP_FEATURES]
        p["polymer_entity_instances"] = (p.get("polymer_entity_instances") or [])[:1]  # first instance only
    return entry


def fetch_batch(ids):
    """Fetch one batch of entries, with simple retry/back-off."""
    for attempt in range(5):
        try:
            r = requests.post(GRAPHQL_URL, json={"query": QUERY, "variables": {"ids": ids}}, timeout=120).json()
            return [slim(e) for e in r["data"]["entries"] if e]
        except Exception:
            time.sleep(3 * (attempt + 1))
    print("FAILED batch starting", ids[0], flush=True)
    return []


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default="data/raw_entries.json")
    ap.add_argument("--ids-file", help="JSON list of entry IDs (skips the Search API call)")
    ap.add_argument("--sample", type=int, help="random subset of N IDs (seed 2026)")
    ap.add_argument("--limit", type=int, help="take only the first N IDs (for testing)")
    ap.add_argument("--threads", type=int, default=6)
    ap.add_argument("--batch", type=int, default=100)
    a = ap.parse_args()

    ids = json.load(open(a.ids_file, encoding='utf-8')) if a.ids_file else list_xray_ids()
    print("X-ray entry IDs:", len(ids), flush=True)
    if a.sample:
        random.seed(2026)
        ids = random.sample(ids, min(a.sample, len(ids)))
    if a.limit:
        ids = ids[:a.limit]
    batches = [ids[i:i + a.batch] for i in range(0, len(ids), a.batch)]
    out = []
    with ThreadPoolExecutor(a.threads) as ex:
        for k, res in enumerate(ex.map(fetch_batch, batches)):
            out += res
            if k % 50 == 0:
                print(f"batch {k}/{len(batches)}  entries {len(out)}", flush=True)
    import os
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    json.dump(out, open(a.out, "w", encoding='utf-8'))
    print("done", len(out), "entries ->", a.out, time.strftime("%Y-%m-%d %H:%M %Z"))


if __name__ == "__main__":
    main()
