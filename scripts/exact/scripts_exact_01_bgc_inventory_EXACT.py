"""
EXACT SCRIPT 01 — BGC Inventory Table
Used to generate: bgc_inventory.csv

This is the exact script run on NZ_CP018133.1 (Bacillus velezensis ATR2).

TO REUSE ON ANOTHER GENOME:
  Change only the two lines marked  ← EDIT HERE
  Everything else works automatically from the JSON.
"""

import json
import re
import pandas as pd

# ============================================================
#  EDIT HERE for a different genome
# ============================================================
ANTISMASH_DIR    = "/workspace/antismash_out/NZ_CP018133.1"   # ← EDIT HERE: path to your antiSMASH output folder
GENOME_ACCESSION = "NZ_CP018133.1"                            # ← EDIT HERE: base name of your .json file (no extension)
# ============================================================

JSON_PATH  = f"{ANTISMASH_DIR}/{GENOME_ACCESSION}.json"
OUTPUT_CSV = "bgc_inventory.csv"


def parse_loc(loc_str):
    """Parse antiSMASH location string e.g. '[348326:413734](+)' -> (start, end)."""
    m = re.search(r'[<>]?(\d+):[<>]?(\d+)', loc_str)
    return (int(m.group(1)), int(m.group(2))) if m else (None, None)


with open(JSON_PATH) as f:
    data = json.load(f)

rec      = data["records"][0]
areas    = rec["areas"]
features = rec["features"]

# Get genome length from source feature
genome_len = 4_006_746  # fallback
for feat in features:
    if feat["type"] == "source":
        _, ge = parse_loc(feat["location"])
        if ge:
            genome_len = ge
        break

gene_feats = [f for f in features if f["type"] == "gene"]

rows = []
for i, area in enumerate(areas):
    region_num = i + 1
    start      = area["start"]
    end        = area["end"]
    size       = end - start
    products   = area["products"]

    candidates = area.get("candidates", [])
    kinds      = list({c["kind"] for c in candidates})
    kind_str   = "/".join(kinds) if kinds else "single"

    n_proto = len(area.get("protoclusters", {}))

    n_genes = 0
    for g in gene_feats:
        gs, ge = parse_loc(g["location"])
        if gs is not None and start <= gs and ge <= end:
            n_genes += 1

    on_edge = (start < 10_000) or (end > genome_len - 10_000)

    rows.append({
        "Region":          region_num,
        "Contig":          GENOME_ACCESSION,
        "Start (bp)":      start,
        "End (bp)":        end,
        "Size (bp)":       size,
        "BGC Type(s)":     "; ".join(products),
        "Candidate Kind":  kind_str,
        "Protoclusters":   n_proto,
        "Genes in Region": n_genes,
        "On Contig Edge":  on_edge,
    })

df_inv = pd.DataFrame(rows)
df_inv.to_csv(OUTPUT_CSV, index=False)

print(f"Genome: {GENOME_ACCESSION} | Length: {genome_len:,} bp")
print(f"BGCs detected: {len(df_inv)}")
print(f"Total BGC coverage: {df_inv['Size (bp)'].sum():,} bp "
      f"({df_inv['Size (bp)'].sum() / genome_len * 100:.1f}%)")
print(f"Largest BGC: Region {df_inv.loc[df_inv['Size (bp)'].idxmax(), 'Region']} "
      f"({df_inv['Size (bp)'].max():,} bp)")
print(f"Smallest BGC: Region {df_inv.loc[df_inv['Size (bp)'].idxmin(), 'Region']} "
      f"({df_inv['Size (bp)'].min():,} bp)")
print(f"Edge-truncated: {df_inv['On Contig Edge'].sum()}")
print(f"\nSaved: {OUTPUT_CSV}")
print(df_inv.to_string(index=False))
