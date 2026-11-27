#!/usr/bin/env python3
"""Step 1b - Fetch extra per-entry fields used by the extended analyses (added in v1.1).

Kept separate from step 1 so that the original snapshot (data/raw_entries.json) and every number
from steps 2-6 stay exactly as they were. The entry IDs are read from that file.

Fields fetched (RCSB PDB Data API, GraphQL):
  reflns.B_iso_Wilson_estimate        Wilson B factor (A^2), reported by depositors for part of the PDB
  diffrn.ambient_temp                 data-collection temperature (K)
  diffrn_source.source / .type / .pdbx_synchrotron_site   radiation source
  per protein instance (first instance of each protein entity):
  rcsb_polymer_instance_annotation    CATH (and SCOP) domain annotations, with lineage, used to
                                      give each entry a CATH class (mainly alpha / mainly beta / ...)

Usage
  python src/01b_fetch_extra_fields.py --raw data/raw_entries.json --out data/raw_extra.json
  python src/01b_fetch_extra_fields.py --raw data/raw_entries.json --out data/raw_extra_test.json --limit 200
Options: --no-cath (skip the instance annotations if the API rejects that part of the query),
         --threads 6, --batch 100.
Run the --limit 200 test first: any GraphQL error message is printed in full.
"""
import argparse, json, os, sys, time
from concurrent.futures import ThreadPoolExecutor
import requests
import sys as _sys
if hasattr(_sys.stdout, 'reconfigure'):
    _sys.stdout.reconfigure(encoding='utf-8', errors='replace')  # Windows consoles

GRAPHQL_URL = "https://data.rcsb.org/graphql"

Q_HEAD = """query($ids:[String!]!){entries(entry_ids:$ids){rcsb_id
reflns{B_iso_Wilson_estimate}
diffrn{ambient_temp}
diffrn_source{source type pdbx_synchrotron_site}
"""
Q_CATH = """polymer_entities{entity_poly{rcsb_entity_polymer_type rcsb_sample_sequence_length}
polymer_entity_instances{rcsb_polymer_instance_annotation{type annotation_id name annotation_lineage{id name depth}}}}
"""
Q_TAIL = "}}"


def slim(e):
    """Keep only CATH/SCOP annotations of the first instance of each protein entity."""
    for p in e.get("polymer_entities") or []:
        inst = (p.get("polymer_entity_instances") or [])[:1]
        for i in inst:
            i["rcsb_polymer_instance_annotation"] = [
                a for a in (i.get("rcsb_polymer_instance_annotation") or []) if a.get("type") in ("CATH", "SCOP")]
        p["polymer_entity_instances"] = inst
    return e


def fetch_batch(args):
    ids, query = args
    last_err = None
    for attempt in range(5):
        try:
            r = requests.post(GRAPHQL_URL, json={"query": query, "variables": {"ids": ids}}, timeout=120)
            j = r.json()
            if j.get("errors"):
                last_err = json.dumps(j["errors"])[:2000]
                # A schema error will not go away on retry: report it and stop this batch.
                if "Validation" in last_err or "FieldUndefined" in last_err or "undefined" in last_err.lower():
                    print("GraphQL error (check field names or use --no-cath):", last_err, flush=True)
                    return []
            if j.get("data") and j["data"].get("entries") is not None:
                return [slim(e) for e in j["data"]["entries"] if e]
        except Exception as ex:   # network hiccup: wait and retry
            last_err = repr(ex)
        time.sleep(3 * (attempt + 1))
    print("FAILED batch starting", ids[0], "last error:", last_err, flush=True)
    return []


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--raw", default="data/raw_entries.json", help="step-1 output; only its IDs are used")
    ap.add_argument("--ids-file", help="JSON list of entry IDs (instead of --raw)")
    ap.add_argument("--out", default="data/raw_extra.json")
    ap.add_argument("--limit", type=int)
    ap.add_argument("--threads", type=int, default=6)
    ap.add_argument("--batch", type=int, default=100)
    ap.add_argument("--no-cath", action="store_true")
    a = ap.parse_args()

    if a.ids_file:
        ids = json.load(open(a.ids_file, encoding='utf-8'))
    else:
        ids = [e["rcsb_id"] for e in json.load(open(a.raw, encoding='utf-8'))]
    if a.limit:
        ids = ids[:a.limit]
    query = Q_HEAD + ("" if a.no_cath else Q_CATH) + Q_TAIL
    batches = [(ids[i:i + a.batch], query) for i in range(0, len(ids), a.batch)]
    print("entries:", len(ids), " batches:", len(batches), flush=True)
    out = []
    with ThreadPoolExecutor(a.threads) as ex:
        for k, res in enumerate(ex.map(fetch_batch, batches)):
            out += res
            if k % 50 == 0:
                print(f"batch {k}/{len(batches)}  entries {len(out)}", flush=True)
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    json.dump(out, open(a.out, "w", encoding='utf-8'))
    print("done", len(out), "of", len(ids), "entries ->", a.out, time.strftime("%Y-%m-%d %H:%M %Z"))
    if len(out) < 0.99 * len(ids):
        print("WARNING: fewer than 99% of entries returned. Check the messages above.", file=sys.stderr)


if __name__ == "__main__":
    main()
