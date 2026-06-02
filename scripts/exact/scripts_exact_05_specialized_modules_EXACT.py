"""
EXACT SCRIPT 05 — Specialized Module Annotations
Used to generate: specialized_modules.csv, subclusterblast_summary.csv

This is the exact script run on NZ_CP018133.1 (Bacillus velezensis ATR2).

Results for this genome:
  RRE hits:           1  (BMJ37_RS03875, Plantazolicin_C_RRE, e=1.5e-38, score=121.8)
  Lanthipeptide motifs: 0
  Lassopeptide motifs:  0
  Sactipeptide motifs:  0
  Thiopeptide motifs:   0
  Terpene predictions:  4 (R5: phytoene-like, R9: squalene/hopanoid,
                            R12: FPP, R13: FPP/GGPP/GFPP/HPP)
  SubClusterBlast hits: 1 (R15: bacilysin tetrahydrotyrosine, 100%)

TO REUSE ON ANOTHER GENOME:
  Change only the two lines marked  ← EDIT HERE
"""

import json
import re
import pandas as pd

# ============================================================
#  EDIT HERE for a different genome
# ============================================================
ANTISMASH_DIR    = "/workspace/antismash_out/NZ_CP018133.1"   # ← EDIT HERE
GENOME_ACCESSION = "NZ_CP018133.1"                            # ← EDIT HERE
# ============================================================

OUTPUT_SPEC  = "specialized_modules.csv"
OUTPUT_SUBCB = "subclusterblast_summary.csv"
TOP_N_SUBCB  = 3   # top N SubClusterBlast hits per region

JSON_PATH = f"{ANTISMASH_DIR}/{GENOME_ACCESSION}.json"


def parse_loc(loc_str):
    m = re.search(r'[<>]?(\d+):[<>]?(\d+)', loc_str)
    return (int(m.group(1)), int(m.group(2))) if m else (None, None)


def get_region(pos, region_bounds):
    for rnum, (s, e) in region_bounds.items():
        if s is not None and s <= pos <= e:
            return rnum
    return None


def extract_rre(modules, features, region_bounds):
    """Extract RRE Finder hits (RiPP recognition elements)."""
    rre = modules.get("antismash.modules.rrefinder", {})
    hits_by_cds = rre.get("hits_by_cds", {})
    rows = []
    for cds_id, hit_info in hits_by_cds.items():
        if isinstance(hit_info, dict):
            hit_info = [hit_info]
        for h in (hit_info if isinstance(hit_info, list) else [hit_info]):
            loc_str = h.get("location", "")
            gs, ge  = parse_loc(loc_str) if loc_str else (None, None)
            rnum    = get_region(gs, region_bounds) if gs else None
            rows.append({
                "Region":      rnum,
                "Module":      "RRE Finder",
                "CDS":         cds_id,
                "Domain":      h.get("domain", "?"),
                "Identifier":  h.get("identifier", "?"),
                "Description": h.get("description", "?"),
                "Score":       h.get("score", "?"),
                "E-value":     h.get("evalue", "?"),
            })
    return rows


def extract_lanthipeptides(modules):
    """Extract lanthipeptide motifs."""
    lanth  = modules.get("antismash.modules.lanthipeptides", {})
    motifs = lanth.get("motifs", {})
    rows   = []
    if isinstance(motifs, dict):
        for motif_id, motif_info in motifs.items():
            rows.append({
                "Region":      motif_info.get("region", "?"),
                "Module":      "Lanthipeptide",
                "CDS":         motif_id,
                "Domain":      motif_info.get("type", "?"),
                "Identifier":  "—",
                "Description": motif_info.get("peptide_sequence", "?"),
                "Score":       motif_info.get("score", "?"),
                "E-value":     "—",
            })
    return rows


def extract_terpene(modules):
    """Extract terpene cyclase/synthase predictions."""
    terp  = modules.get("antismash.modules.terpene", {})
    preds = terp.get("protocluster_predictions", {})
    rows  = []
    for pc_id, pred in preds.items():
        cds_preds = pred.get("cds_predictions", {})
        products  = pred.get("products", [])
        for cds_id, domain_list in cds_preds.items():
            for dom in domain_list:
                reactions = dom.get("reactions", [])
                reaction_str = "; ".join(
                    f"{'+'.join(r.get('substrates', []))} -> {'+'.join(r.get('products', []))}"
                    for r in reactions
                )
                rows.append({
                    "Region":      None,   # protocluster → region mapping not done here
                    "Module":      "Terpene",
                    "CDS":         cds_id,
                    "Domain":      dom.get("domain_type", "?"),
                    "Identifier":  f"PC {pc_id}",
                    "Description": f"Products: {', '.join(products)}",
                    "Score":       "—",
                    "E-value":     "—",
                    "Reactions":   reaction_str,
                })
    return rows


def extract_t2pks(modules):
    """Extract T2PKS predictions."""
    t2pks = modules.get("antismash.modules.t2pks", {})
    preds = t2pks.get("protocluster_predictions", {})
    rows  = []
    for pc_id, pred in preds.items():
        rows.append({
            "Region":      None,
            "Module":      "T2PKS",
            "CDS":         "—",
            "Domain":      "—",
            "Identifier":  f"PC {pc_id}",
            "Description": str(pred),
            "Score":       "—",
            "E-value":     "—",
        })
    return rows


def extract_subclusterblast(modules, areas, top_n=3):
    """Extract SubClusterBlast hits from JSON."""
    cb      = modules.get("antismash.modules.clusterblast", {})
    sub     = cb.get("subcluster", {})
    results = sub.get("results", [])

    rows = []
    for r in results:
        rnum      = r["region_number"]
        ranking   = r.get("ranking", [])
        area      = areas[rnum - 1]
        bgc_types = "; ".join(area["products"])

        if not ranking:
            rows.append({
                "Region":                rnum,
                "BGC Type(s)":           bgc_types,
                "Rank":                  1,
                "Sub-cluster Accession": "No hit",
                "Description":           "—",
                "Cluster Type":          "—",
                "Gene Hits":             0,
                "Similarity (%)":        0,
            })
            continue

        for rank_idx, hit in enumerate(ranking[:top_n]):
            ci = hit[0]
            si = hit[1]
            rows.append({
                "Region":                rnum,
                "BGC Type(s)":           bgc_types,
                "Rank":                  rank_idx + 1,
                "Sub-cluster Accession": ci.get("accession", "?"),
                "Description":           ci.get("description", "?"),
                "Cluster Type":          ci.get("cluster_type", "?"),
                "Gene Hits":             si.get("hits", 0),
                "Similarity (%)":        si.get("similarity", 0),
            })
    return rows


def main():
    print(f"Loading {JSON_PATH} ...")
    with open(JSON_PATH) as f:
        data = json.load(f)

    rec      = data["records"][0]
    areas    = rec["areas"]
    features = rec["features"]
    modules  = rec["modules"]

    region_bounds = {i + 1: (a["start"], a["end"]) for i, a in enumerate(areas)}

    # ── Specialized modules ───────────────────────────────────────────────────
    spec_rows = []

    rre_rows = extract_rre(modules, features, region_bounds)
    print(f"RRE hits: {len(rre_rows)}")
    spec_rows.extend(rre_rows)

    lanth_rows = extract_lanthipeptides(modules)
    print(f"Lanthipeptide motifs: {len(lanth_rows)}")
    spec_rows.extend(lanth_rows)

    terp_rows = extract_terpene(modules)
    print(f"Terpene predictions: {len(terp_rows)}")
    spec_rows.extend(terp_rows)

    t2pks_rows = extract_t2pks(modules)
    print(f"T2PKS predictions: {len(t2pks_rows)}")
    spec_rows.extend(t2pks_rows)

    # Check for other RiPP types (count only — no motifs found in ATR2)
    lasso = modules.get("antismash.modules.lassopeptides", {})
    sacti = modules.get("antismash.modules.sactipeptides", {})
    thio  = modules.get("antismash.modules.thiopeptides", {})
    print(f"Lassopeptide motifs:  {len(lasso.get('motifs', {})) if isinstance(lasso.get('motifs'), dict) else 0}")
    print(f"Sactipeptide motifs:  {len(sacti.get('motifs', {})) if isinstance(sacti.get('motifs'), dict) else 0}")
    print(f"Thiopeptide motifs:   {len(thio.get('motifs',  {})) if isinstance(thio.get('motifs'),  dict) else 0}")

    if spec_rows:
        df_spec = pd.DataFrame(spec_rows)
        df_spec.to_csv(OUTPUT_SPEC, index=False)
        print(f"\nSaved: {OUTPUT_SPEC} ({len(df_spec)} rows)")
    else:
        print("\nNo specialized module annotations found.")

    # ── SubClusterBlast ───────────────────────────────────────────────────────
    sub_rows = extract_subclusterblast(modules, areas, top_n=TOP_N_SUBCB)
    df_sub   = pd.DataFrame(sub_rows)
    df_sub.to_csv(OUTPUT_SUBCB, index=False)
    print(f"Saved: {OUTPUT_SUBCB} ({len(df_sub)} rows)")

    # Summary
    hits = df_sub[(df_sub["Rank"] == 1) & (df_sub["Sub-cluster Accession"] != "No hit")]
    print(f"\nSubClusterBlast hits: {len(hits)} region(s)")
    for _, r in hits.iterrows():
        print(f"  R{int(r['Region'])}: {r['Sub-cluster Accession']} — "
              f"{r['Description']} ({int(r['Similarity (%)'])}%)")


if __name__ == "__main__":
    main()
