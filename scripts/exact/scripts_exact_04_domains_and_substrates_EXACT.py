"""
EXACT SCRIPT 04 — Core Biosynthetic Gene & Domain Extraction
Used to generate: core_genes_domains.csv, domain_summary_per_region.csv

This is the exact script run on NZ_CP018133.1 (Bacillus velezensis ATR2).

Results for this genome:
  362 aSDomain features across 76 unique genes
  35 A-domains with substrate predictions (NRPyS Stachelhaus method)
  Top domain types: PKS_KS(41), PP-binding(40), PKS_KR(38), AMP-binding(35),
                    PCP(32), Condensation(32), Trans-AT_docking(29), PKS_DH2(26)

TO REUSE ON ANOTHER GENOME:
  Change only the two lines marked  ← EDIT HERE
"""

import json
import re
import pandas as pd
from collections import defaultdict

# ============================================================
#  EDIT HERE for a different genome
# ============================================================
ANTISMASH_DIR    = "/workspace/antismash_out/NZ_CP018133.1"   # ← EDIT HERE
GENOME_ACCESSION = "NZ_CP018133.1"                            # ← EDIT HERE
# ============================================================

OUTPUT_DOMAINS = "core_genes_domains.csv"
OUTPUT_SUMMARY = "domain_summary_per_region.csv"

JSON_PATH = f"{ANTISMASH_DIR}/{GENOME_ACCESSION}.json"


def parse_loc(loc_str):
    """Parse antiSMASH location string e.g. '[348326:413734](+)' -> (start, end)."""
    m = re.search(r'[<>]?(\d+):[<>]?(\d+)', loc_str)
    return (int(m.group(1)), int(m.group(2))) if m else (None, None)


def get_region(pos, region_bounds):
    """Return region number for a genomic position."""
    for rnum, (s, e) in region_bounds.items():
        if s is not None and s <= pos <= e:
            return rnum
    return None


def extract_substrate(domain_id, domain_preds):
    """
    Extract the top Stachelhaus substrate prediction for an AMP-binding (A) domain.
    Returns a string like 'Glu (score=1.00)' or '—' if not available.
    """
    if domain_id not in domain_preds:
        return "—"
    pred  = domain_preds[domain_id]
    nrpys = pred.get("nrpys", {})
    stach = nrpys.get("stachelhaus_matches", [])
    if not stach:
        return "—"
    subs = stach[0].get("substrates", [])
    if not subs:
        return "—"
    substrate = subs[0].get("short", "—")
    score     = stach[0].get("aa10_score", 0)
    return f"{substrate} (score={score:.2f})"


def main():
    print(f"Loading {JSON_PATH} ...")
    with open(JSON_PATH) as f:
        data = json.load(f)

    rec      = data["records"][0]
    areas    = rec["areas"]
    features = rec["features"]

    # NRPS/PKS domain predictions (substrate specificities)
    nrps_mod     = rec["modules"].get("antismash.modules.nrps_pks", {})
    domain_preds = nrps_mod.get("domain_predictions", {})
    print(f"Domain predictions available: {len(domain_preds)}")

    # Region bounds lookup: {region_num: (start, end)}
    region_bounds = {i + 1: (a["start"], a["end"]) for i, a in enumerate(areas)}

    # CDS annotation lookup: locus_tag -> {product, gene}
    cds_annot = {}
    for f in features:
        if f["type"] == "CDS":
            lt   = f["qualifiers"].get("locus_tag", ["?"])[0]
            prod = f["qualifiers"].get("product", ["hypothetical protein"])[0]
            gene = f["qualifiers"].get("gene", [""])[0]
            cds_annot[lt] = {"product": prod, "gene": gene}

    # Extract all aSDomain features
    asdom_feats = [f for f in features if f["type"] == "aSDomain"]
    print(f"aSDomain features: {len(asdom_feats)}")

    rows = []
    for f in asdom_feats:
        q         = f["qualifiers"]
        lt        = q.get("locus_tag",      ["?"])[0]
        domain    = q.get("aSDomain",       ["?"])[0]
        domain_id = q.get("domain_id",      ["?"])[0]
        subtypes  = q.get("domain_subtypes",[""])[0]
        score     = q.get("score",          ["?"])[0]
        evalue    = q.get("evalue",         ["?"])[0]

        loc_str = f["location"]
        gs, ge  = parse_loc(loc_str)
        rnum    = get_region(gs, region_bounds) if gs is not None else None

        ann = cds_annot.get(lt, {})

        # Substrate prediction only for AMP-binding (A) domains
        substrate = "—"
        if domain == "AMP-binding":
            substrate = extract_substrate(domain_id, domain_preds)

        rows.append({
            "Region":               rnum,
            "Locus Tag":            lt,
            "Gene":                 ann.get("gene", ""),
            "Product":              ann.get("product", "hypothetical protein"),
            "Domain":               domain,
            "Domain Subtype":       subtypes,
            "Domain ID":            domain_id,
            "HMMER Score":          score,
            "E-value":              evalue,
            "Substrate (A-domain)": substrate,
            "Start (bp)":           gs,
            "End (bp)":             ge,
        })

    df_dom = pd.DataFrame(rows).sort_values(["Region", "Start (bp)", "Domain"])
    df_dom.to_csv(OUTPUT_DOMAINS, index=False)
    print(f"\nSaved: {OUTPUT_DOMAINS}")
    print(f"  Total domain entries: {len(df_dom)}")
    print(f"  Unique genes with domains: {df_dom['Locus Tag'].nunique()}")

    # Domain type counts
    print("\nDomain type counts:")
    for dom, cnt in df_dom["Domain"].value_counts().items():
        print(f"  {dom}: {cnt}")

    # A-domain substrate summary per region
    a_doms = df_dom[df_dom["Domain"] == "AMP-binding"]
    print(f"\nA-domain substrate predictions ({len(a_doms)} total):")
    for rnum in sorted(a_doms["Region"].dropna().unique()):
        sub = a_doms[a_doms["Region"] == rnum][["Domain ID", "Substrate (A-domain)"]]
        print(f"  Region {int(rnum)}:")
        for _, r in sub.iterrows():
            did = r["Domain ID"].replace("nrpspksdomains_", "")
            print(f"    {did}: {r['Substrate (A-domain)']}")

    # Domain summary matrix: regions × domain types
    dom_summary = df_dom.groupby(["Region", "Domain"]).size().reset_index(name="Count")
    dom_pivot   = dom_summary.pivot(index="Region", columns="Domain",
                                    values="Count").fillna(0).astype(int)
    dom_pivot.to_csv(OUTPUT_SUMMARY)
    print(f"\nSaved: {OUTPUT_SUMMARY}")


if __name__ == "__main__":
    main()
