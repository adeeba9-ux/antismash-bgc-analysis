"""
EXACT SCRIPT 03 — MIBiG KnownClusterBlast Summary
Used to generate: mibig_hits_summary.csv

This is the exact script run on NZ_CP018133.1 (Bacillus velezensis ATR2).

Results for this genome:
  Known BGCs (≥50% similarity): 8
    R1:  surfactin         (BGC0000433.5, 82%)
    R3:  plantazolicin     (BGC0000569.5, 100%)
    R6:  macrolactin H     (BGC0000181.5, 100%)
    R7:  bacillaene        (BGC0001089.5, 100%)
    R8:  fengycin          (BGC0001095.5, 100%)
    R11: difficidin        (BGC0000176.5, 100%)
    R13: bacillibactin     (BGC0000309.5, 100%)
    R15: bacilysin         (BGC0001184.4, 100%)
  Novel candidates (<50% or no hit): 7
    R2 (phosphonate), R4 (PKS-like), R5 (terpene),
    R9 (terpene), R10 (T3PKS), R12 (terpene-precursor), R14 (NRPS)

TO REUSE ON ANOTHER GENOME:
  Change only the two lines marked  ← EDIT HERE
"""

import json
import pandas as pd

# ============================================================
#  EDIT HERE for a different genome
# ============================================================
ANTISMASH_DIR    = "/workspace/antismash_out/NZ_CP018133.1"   # ← EDIT HERE
GENOME_ACCESSION = "NZ_CP018133.1"                            # ← EDIT HERE
# ============================================================

OUTPUT_CSV      = "mibig_hits_summary.csv"
NOVEL_THRESHOLD = 50   # % similarity below which a BGC is flagged "novel"
TOP_N_HITS      = 3    # top N MIBiG hits to extract per region

JSON_PATH = f"{ANTISMASH_DIR}/{GENOME_ACCESSION}.json"


def main():
    print(f"Loading {JSON_PATH} ...")
    with open(JSON_PATH) as f:
        data = json.load(f)

    rec     = data["records"][0]
    areas   = rec["areas"]
    cb      = rec["modules"]["antismash.modules.clusterblast"]
    kc      = cb["knowncluster"]
    results = kc["results"]
    mibig_version = kc.get("data_version", "unknown")

    print(f"MIBiG database version: {mibig_version}")
    print(f"Regions with KCB results: {len(results)}")

    rows = []
    for r in results:
        rnum    = r["region_number"]
        ranking = r["ranking"]

        # BGC type from areas
        area      = areas[rnum - 1]
        bgc_types = "; ".join(area["products"])

        if not ranking:
            # No MIBiG hit at all
            rows.append({
                "Region":               rnum,
                "BGC Type(s)":          bgc_types,
                "Rank":                 1,
                "MIBiG Accession":      "No hit",
                "Known Compound":       "—",
                "Cluster Type (MIBiG)": "—",
                "Similarity (%)":       0,
                "Gene Hits":            0,
                "Core Gene Hits":       0,
                "BLAST Score":          0,
                "Novel Candidate":      True,
            })
            continue

        for rank_idx, hit in enumerate(ranking[:TOP_N_HITS]):
            cluster_info = hit[0]
            score_info   = hit[1]
            sim = score_info.get("similarity", 0)
            rows.append({
                "Region":               rnum,
                "BGC Type(s)":          bgc_types,
                "Rank":                 rank_idx + 1,
                "MIBiG Accession":      cluster_info["accession"],
                "Known Compound":       cluster_info["description"],
                "Cluster Type (MIBiG)": cluster_info.get("cluster_type", "—"),
                "Similarity (%)":       sim,
                "Gene Hits":            score_info.get("hits", 0),
                "Core Gene Hits":       score_info.get("core_gene_hits", 0),
                "BLAST Score":          score_info.get("blast_score", 0),
                # Novel flag: only set on rank-1 row, based on similarity
                "Novel Candidate":      (rank_idx == 0 and sim < NOVEL_THRESHOLD),
            })

    df = pd.DataFrame(rows)

    # IMPORTANT: recompute novel flag directly from similarity on rank-1 rows
    # (avoids pandas .update() bug that can silently mis-assign flags)
    df.loc[df["Rank"] == 1, "Novel Candidate"] = df.loc[df["Rank"] == 1, "Similarity (%)"] < NOVEL_THRESHOLD

    df.to_csv(OUTPUT_CSV, index=False)
    print(f"\nSaved: {OUTPUT_CSV}")

    # Print summary
    top    = df[df["Rank"] == 1].copy()
    known  = top[~top["Novel Candidate"]]
    novel  = top[top["Novel Candidate"]]

    print(f"\n{'='*60}")
    print(f"Known BGCs (≥{NOVEL_THRESHOLD}% MIBiG similarity): {len(known)}")
    for _, r in known.iterrows():
        print(f"  R{int(r['Region'])}: {r['Known Compound']} "
              f"({r['MIBiG Accession']}, {int(r['Similarity (%)'])}%)")

    print(f"\nNovel/low-similarity BGCs (<{NOVEL_THRESHOLD}% or no hit): {len(novel)}")
    for _, r in novel.iterrows():
        print(f"  R{int(r['Region'])}: {r['BGC Type(s)']} | "
              f"top hit: {r['MIBiG Accession']} ({int(r['Similarity (%)'])}%)")


if __name__ == "__main__":
    main()
