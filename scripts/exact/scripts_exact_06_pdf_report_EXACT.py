"""
EXACT SCRIPT 06 — Compiled PDF Report
Used to generate: report_BGC_NZ_CP018133.1.pdf  (18 pages, 222 KB)

This is the exact script run on NZ_CP018133.1 (Bacillus velezensis ATR2).

TO REUSE ON ANOTHER GENOME:
  1. Change GENOME_ACCESSION, ORGANISM_NAME, ANTISMASH_VER, GENOME_LEN_BP  ← EDIT HERE
  2. Replace the PREDICTED dict with your region products                   ← EDIT HERE
  3. Replace the REGION_NOTES dict with your region annotations             ← EDIT HERE
  4. All input CSVs and PNGs are auto-named from GENOME_ACCESSION — no
     other path changes needed if you run scripts 01-05 first.

Dependencies: reportlab, pypdf, pandas
    pip install reportlab pypdf pandas
"""

import os
import re
import pandas as pd
from datetime import date

from reportlab.lib.pagesizes import letter
from reportlab.lib.colors import HexColor
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.enums import TA_JUSTIFY, TA_CENTER, TA_LEFT
from reportlab.platypus import (SimpleDocTemplate, Paragraph, Spacer, Table,
                                 TableStyle, PageBreak, HRFlowable, Image,
                                 KeepTogether)

# ============================================================
#  EDIT HERE — genome identity
# ============================================================
GENOME_ACCESSION = "NZ_CP018133.1"                  # ← EDIT HERE
ORGANISM_NAME    = "Bacillus velezensis strain ATR2" # ← EDIT HERE
ANTISMASH_VER    = "8.0.4"                           # ← EDIT HERE
GENOME_LEN_BP    = 4_006_746                         # ← EDIT HERE (bp)
NOVEL_THRESHOLD  = 50   # % similarity below which a BGC is "novel"
# ============================================================

# Input files (outputs of scripts 01–05)
INVENTORY_CSV = "bgc_inventory.csv"
MIBIG_CSV     = "mibig_hits_summary.csv"
DOMAINS_CSV   = "core_genes_domains.csv"
SPEC_CSV      = "specialized_modules.csv"
SUBCB_CSV     = "subclusterblast_summary.csv"
BAR_CHART_PNG = "bgc_type_distribution.png"
GENOME_MAP_PNG= "bgc_genome_map.png"
OUTPUT_PDF    = f"report_BGC_{GENOME_ACCESSION}.pdf"

# ============================================================
#  EDIT HERE — per-region predicted products
#  Keys = region numbers (1-based integers)
# ============================================================
PREDICTED = {
    1:  "Surfactin (lipopeptide, biosurfactant/antibiotic)",
    2:  "Phosphonate compound (novel, no MIBiG hit)",
    3:  "Plantazolicin (azole-containing RiPP, antibacterial)",
    4:  "PKS-like polyketide (novel, <10% MIBiG similarity)",
    5:  "Terpene — phytoene/squalene-type (novel)",
    6:  "Macrolactin H (polyketide macrolide, antibacterial)",
    7:  "Bacillaene (polyene antibiotic, antifungal)",
    8:  "Fengycin/bacillomycin D (lipopeptide, antifungal)",
    9:  "Hopanoid (membrane terpene lipid, novel)",
    10: "T3PKS polyketide (novel, no MIBiG hit)",
    11: "Difficidin (polyketide, broad-spectrum antibacterial)",
    12: "Terpene precursor — FPP (isoprenoid, novel)",
    13: "Bacillibactin (catecholate siderophore) + circular bacteriocin",
    14: "Novel NRPS peptide (Asn-4-ohGln-Ser-Cys-Ser-Cys, no MIBiG hit)",
    15: "Bacilysin (dipeptide antibiotic)",
}

# ============================================================
#  EDIT HERE — per-region annotation notes
# ============================================================
REGION_NOTES = {
    1:  "Three large NRPS synthetases (SrfAA, SrfAB, SrfAC) and thioesterase SrfAD. "
        "A-domain predictions: Glu-Leu-Leu-Val-Asp-Leu-Leu, consistent with surfactin. "
        "82% similarity to BGC0000433.5.",
    2:  "Phosphonate biosynthesis cluster. 8 genes, 12 kb. No MIBiG hit. "
        "Phosphonate natural products are rare and biologically active. Priority novel candidate.",
    3:  "Plantazolicin-like TOMM RiPP. Precursor gene pznA annotated. YcaO-like cyclodehydratase "
        "and SagB/ThcOx dehydrogenase for azole ring formation. RRE hit: Plantazolicin_C_RRE "
        "(e=1.5e-38). 100% MIBiG similarity to BGC0000569.5.",
    4:  "PKS-like cluster. 40 genes, 41 kb. Only 7% similarity to butirosin — effectively no "
        "meaningful MIBiG match. Novel polyketide candidate.",
    5:  "Terpene cluster. PT_phytoene_like domain. Predicted products: PSPP, diapophytoene, "
        "squalene, phytoene, hydroxysqualene. No MIBiG hit.",
    6:  "Macrolactin H cluster. 46 genes, 88 kb. Trans-AT PKS with 11 KR, 11 KS, 6 DH2 domains. "
        "100% MIBiG similarity to BGC0000181.5.",
    7:  "Bacillaene cluster (hybrid transAT-PKS/T3PKS/NRPS). 55 genes, 110 kb. 100% MIBiG "
        "similarity to BGC0001089.5. A-domains predict Gly and Ala.",
    8:  "Fengycin/bacillomycin D cluster. 65 genes, 138 kb — the largest BGC. 100% MIBiG "
        "similarity to BGC0001095.5. 16 A-domains; 5 epimerization domains.",
    9:  "Terpene cluster. T2TS_squalene domain. Predicted products: hopanoid, polypodane. "
        "No MIBiG hit. Hopanoids are bacterial membrane lipids.",
    10: "T3PKS cluster. 52 genes, 41 kb. No MIBiG hit. Type III PKS produces aromatic "
        "polyketides. Novel candidate.",
    11: "Difficidin cluster. 61 genes, 106 kb. Trans-AT PKS. 100% MIBiG similarity to "
        "BGC0000176.5. Broad-spectrum polyketide antibiotic.",
    12: "Terpene-precursor cluster. PT_FPPS_like domain (PT_FPP_bact). Predicted product: FPP. "
        "No MIBiG hit. Terpene precursor supply cluster.",
    13: "Complex hybrid: bacillibactin siderophore + circular bacteriocin + terpene-precursor. "
        "63 genes, 65 kb. 100% MIBiG similarity to BGC0000309.5.",
    14: "Novel NRPS cluster. 36 genes, 65 kb. No MIBiG hit. 6 A-domains predict: "
        "Asn-4-ohGln-Ser-Cys-Ser-Cys. 2 epimerization domains. HIGH PRIORITY novel candidate.",
    15: "Bacilysin cluster. 42 genes, 41 kb. 100% MIBiG similarity to BGC0001184.4. "
        "SubClusterBlast confirms bacilysin tetrahydrotyrosine sub-pathway (100%).",
}
# ============================================================


# ── Brand colors (Phylo palette) ─────────────────────────────────────────────
PHYLO_GOLD      = HexColor("#D4A04A")
PHYLO_BLUE      = HexColor("#0279EE")
HEADING_COLOR   = HexColor("#111111")
BODY_TEXT       = HexColor("#2C2A26")
MUTED_TEXT      = HexColor("#8A8378")
TABLE_HEADER_BG = PHYLO_GOLD
TABLE_HEADER_FG = HexColor("#FFFFFF")
TABLE_ALT_ROW   = HexColor("#F9F7F3")
TABLE_BORDER    = HexColor("#D5CFC5")
PHYLO_OFF_WHITE = HexColor("#FAF9F3")


def build_styles():
    styles = getSampleStyleSheet()

    def add(name, **kwargs):
        if name not in styles.byName:
            styles.add(ParagraphStyle(name=name, **kwargs))

    add("ReportTitle",  fontName="Helvetica-Bold",    fontSize=24, textColor=HEADING_COLOR,
        spaceBefore=0, spaceAfter=6, leading=30)
    add("Subtitle",     fontName="Helvetica",          fontSize=11, textColor=PHYLO_GOLD, spaceAfter=4)
    add("Attribution",  fontName="Helvetica-Oblique",  fontSize=9,  textColor=MUTED_TEXT, spaceAfter=8)
    add("SectionHead",  fontName="Helvetica-Bold",     fontSize=15, textColor=HEADING_COLOR,
        spaceBefore=18, spaceAfter=8)
    add("SubHead",      fontName="Helvetica-Bold",     fontSize=11, textColor=HEADING_COLOR,
        spaceBefore=10, spaceAfter=4)
    add("Body",         fontName="Helvetica",          fontSize=9.5, textColor=BODY_TEXT,
        alignment=TA_JUSTIFY, spaceAfter=6, leading=14)
    add("BodyLeft",     fontName="Helvetica",          fontSize=9.5, textColor=BODY_TEXT,
        alignment=TA_LEFT, spaceAfter=4, leading=13)
    add("Caption",      fontName="Helvetica-Oblique",  fontSize=8.5, textColor=MUTED_TEXT,
        alignment=TA_CENTER, spaceAfter=12)
    add("TableCell",    fontName="Helvetica",          fontSize=8.5, textColor=BODY_TEXT, leading=12)
    add("TableHeader",  fontName="Helvetica-Bold",     fontSize=8.5, textColor=TABLE_HEADER_FG, leading=12)
    add("BulletItem",   fontName="Helvetica",          fontSize=9.5, textColor=BODY_TEXT,
        leftIndent=14, spaceAfter=3, leading=13)
    return styles


def divider():
    return HRFlowable(width="100%", thickness=1, color=PHYLO_GOLD,
                      spaceAfter=8, spaceBefore=4)


def callout(text, styles):
    data = [[Paragraph(text, styles["Body"])]]
    t = Table(data, colWidths=[460])
    t.setStyle(TableStyle([
        ("BACKGROUND",   (0, 0), (-1, -1), PHYLO_OFF_WHITE),
        ("BOX",          (0, 0), (-1, -1), 0.5, TABLE_BORDER),
        ("LINEBEFORE",   (0, 0), (0, -1),  3,   PHYLO_GOLD),
        ("TOPPADDING",   (0, 0), (-1, -1), 10),
        ("BOTTOMPADDING",(0, 0), (-1, -1), 10),
        ("LEFTPADDING",  (0, 0), (-1, -1), 12),
        ("RIGHTPADDING", (0, 0), (-1, -1), 12),
    ]))
    t.hAlign = "CENTER"
    return t


def make_table(headers, rows, col_widths, styles, zebra=True):
    header_row = [Paragraph(f"<b>{h}</b>", styles["TableHeader"]) for h in headers]
    data_rows  = [[Paragraph(str(c), styles["TableCell"]) for c in row] for row in rows]
    data = [header_row] + data_rows
    t = Table(data, colWidths=col_widths, repeatRows=1)
    cmds = [
        ("BACKGROUND",    (0, 0), (-1, 0),  TABLE_HEADER_BG),
        ("TEXTCOLOR",     (0, 0), (-1, 0),  TABLE_HEADER_FG),
        ("GRID",          (0, 0), (-1, -1), 0.4, TABLE_BORDER),
        ("BOX",           (0, 0), (-1, -1), 0.75, TABLE_BORDER),
        ("TOPPADDING",    (0, 0), (-1, -1), 5),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 5),
        ("LEFTPADDING",   (0, 0), (-1, -1), 6),
        ("RIGHTPADDING",  (0, 0), (-1, -1), 6),
        ("VALIGN",        (0, 0), (-1, -1), "MIDDLE"),
    ]
    if zebra:
        for i in range(2, len(data), 2):
            cmds.append(("BACKGROUND", (0, i), (-1, i), TABLE_ALT_ROW))
    t.setStyle(TableStyle(cmds))
    t.hAlign = "CENTER"
    return t


def page_chrome(canvas, doc):
    """Header and footer on every page."""
    canvas.saveState()
    w, h = letter
    title_short = f"BGC Analysis — {ORGANISM_NAME} ({GENOME_ACCESSION})"
    canvas.setFont("Helvetica", 8)
    canvas.setFillColor(MUTED_TEXT)
    canvas.drawString(60, h - 38, title_short)
    canvas.setStrokeColor(PHYLO_GOLD)
    canvas.setLineWidth(1)
    canvas.line(60, h - 46, w - 60, h - 46)
    canvas.setStrokeColor(TABLE_BORDER)
    canvas.setLineWidth(0.75)
    canvas.line(60, 38, w - 60, 38)
    canvas.setFont("Helvetica", 8)
    canvas.setFillColor(MUTED_TEXT)
    canvas.drawCentredString(w / 2, 24, f"Page {doc.page}")
    canvas.restoreState()


def build_story(styles):
    story = []

    # Load all CSVs
    df_inv   = pd.read_csv(INVENTORY_CSV)
    df_mibig = pd.read_csv(MIBIG_CSV)
    df_dom   = pd.read_csv(DOMAINS_CSV)
    df_spec  = pd.read_csv(SPEC_CSV) if os.path.exists(SPEC_CSV) else pd.DataFrame()
    df_sub   = pd.read_csv(SUBCB_CSV)

    # Recompute novel flags from similarity (avoids any CSV-round-trip issues)
    top_mibig = df_mibig[df_mibig["Rank"] == 1].copy()
    top_mibig["Novel Candidate"] = top_mibig["Similarity (%)"] < NOVEL_THRESHOLD

    n_bgcs    = len(df_inv)
    n_novel   = top_mibig["Novel Candidate"].sum()
    n_known   = n_bgcs - n_novel
    total_cov = df_inv["Size (bp)"].sum()

    # ── Title page ────────────────────────────────────────────────────────────
    story += [
        Spacer(1, 30),
        Paragraph("Biosynthetic Gene Cluster Analysis", styles["ReportTitle"]),
        Paragraph(f"{ORGANISM_NAME} | {GENOME_ACCESSION}", styles["Subtitle"]),
        Spacer(1, 4),
        Paragraph(
            f"<i>Generated by Biomni  |  {date.today().strftime('%B %d, %Y')}  |  "
            f"antiSMASH v{ANTISMASH_VER}</i>",
            styles["Attribution"]),
        divider(), Spacer(1, 8),
        Paragraph("Executive Summary", styles["SectionHead"]),
        Paragraph(
            f"Whole-genome secondary metabolite analysis of <i>{ORGANISM_NAME}</i> "
            f"({GENOME_ACCESSION}; {GENOME_LEN_BP:,} bp) using antiSMASH v{ANTISMASH_VER} "
            f"identified <b>{n_bgcs} biosynthetic gene clusters (BGCs)</b> spanning "
            f"{total_cov:,} bp ({total_cov / GENOME_LEN_BP * 100:.1f}% of the genome). "
            f"{n_known} BGCs match known MIBiG compounds (≥{NOVEL_THRESHOLD}% similarity); "
            f"{n_novel} BGCs are novel or low-similarity candidates.",
            styles["Body"]),
        callout(
            f"<b>Key finding:</b> {n_bgcs} BGCs detected; {n_known} known; "
            f"{n_novel} novel/low-similarity candidates.",
            styles),
        PageBreak(),
    ]

    # ── Methods ───────────────────────────────────────────────────────────────
    story += [
        Paragraph("1. Methods", styles["SectionHead"]), divider(),
        Paragraph(
            f"<b>Input:</b> {ORGANISM_NAME} ({GENOME_ACCESSION}; {GENOME_LEN_BP:,} bp).",
            styles["Body"]),
        Paragraph(
            f"<b>Tool:</b> antiSMASH v{ANTISMASH_VER} (bacteria mode) with KnownClusterBlast "
            "(MIBiG v4.0), SubClusterBlast, NRPS/PKS domain analysis (NRPyS Stachelhaus), "
            "active site finder, lanthipeptides, lassopeptides, sactipeptides, thiopeptides, "
            "RRE finder, terpene module, T2PKS, TFBS finder, TTA codon detection.",
            styles["Body"]),
        Paragraph(
            f"<b>Novel BGC definition:</b> No MIBiG hit or top-hit similarity "
            f"&lt;{NOVEL_THRESHOLD}%.",
            styles["Body"]),
        PageBreak(),
    ]

    # ── BGC Inventory ─────────────────────────────────────────────────────────
    story += [
        Paragraph("2. BGC Inventory", styles["SectionHead"]), divider(),
        Paragraph(
            f"antiSMASH detected <b>{n_bgcs} BGCs</b> ranging from "
            f"{df_inv['Size (bp)'].min():,} bp to {df_inv['Size (bp)'].max():,} bp. "
            f"Total genomic coverage: <b>{total_cov:,} bp "
            f"({total_cov / GENOME_LEN_BP * 100:.1f}%)</b>.",
            styles["Body"]),
        Spacer(1, 6),
    ]
    inv_headers = ["Reg.", "Start (bp)", "End (bp)", "Size (bp)", "BGC Type(s)", "Genes", "Kind"]
    inv_rows = [
        [str(int(r["Region"])), f"{int(r['Start (bp)']):,}", f"{int(r['End (bp)']):,}",
         f"{int(r['Size (bp)']):,}", r["BGC Type(s)"],
         str(int(r["Genes in Region"])), r["Candidate Kind"]]
        for _, r in df_inv.iterrows()
    ]
    story += [
        make_table(inv_headers, inv_rows, [30, 62, 62, 55, 135, 35, 81], styles),
        Spacer(1, 4),
        Paragraph("Table 1. BGC inventory.", styles["Caption"]),
        PageBreak(),
    ]

    # ── Type Distribution ─────────────────────────────────────────────────────
    story += [
        Paragraph("3. BGC Type Distribution", styles["SectionHead"]), divider(),
        Spacer(1, 6),
    ]
    if os.path.exists(BAR_CHART_PNG):
        story += [
            KeepTogether([
                Image(BAR_CHART_PNG, width=420, height=250),
                Spacer(1, 4),
                Paragraph("Figure 1. BGC type distribution (protoclusters).", styles["Caption"]),
            ]),
            Spacer(1, 10),
        ]
    if os.path.exists(GENOME_MAP_PNG):
        story += [
            KeepTogether([
                Image(GENOME_MAP_PNG, width=480, height=230),
                Spacer(1, 4),
                Paragraph("Figure 2. Linear genome map with BGC positions colored by type.",
                           styles["Caption"]),
            ]),
        ]
    story.append(PageBreak())

    # ── MIBiG Hits ────────────────────────────────────────────────────────────
    story += [
        Paragraph("4. MIBiG KnownClusterBlast Similarity", styles["SectionHead"]), divider(),
        Paragraph(
            f"KnownClusterBlast against MIBiG v4.0. {n_known} BGCs ≥{NOVEL_THRESHOLD}% "
            f"similarity; {n_novel} novel/low-similarity.",
            styles["Body"]),
        Spacer(1, 6),
    ]
    mibig_headers = ["Reg.", "BGC Type(s)", "MIBiG Accession", "Known Compound",
                     "Sim. (%)", "Hits", "Novel?"]
    mibig_rows = [
        [str(int(r["Region"])), r["BGC Type(s)"], r["MIBiG Accession"], r["Known Compound"],
         str(int(r["Similarity (%)"])) if r["Similarity (%)"] > 0 else "—",
         str(int(r["Gene Hits"])) if r["Gene Hits"] > 0 else "—",
         "YES" if r["Novel Candidate"] else "—"]
        for _, r in top_mibig.iterrows()
    ]
    story += [
        make_table(mibig_headers, mibig_rows, [30, 110, 75, 95, 45, 35, 40], styles),
        Spacer(1, 4),
        Paragraph("Table 2. Top MIBiG hit per region.", styles["Caption"]),
        PageBreak(),
    ]

    # ── Core Domains ──────────────────────────────────────────────────────────
    story += [
        Paragraph("5. Core Biosynthetic Genes and Domains", styles["SectionHead"]), divider(),
        Paragraph(
            f"<b>{len(df_dom)} biosynthetic domains</b> annotated across "
            f"<b>{df_dom['Locus Tag'].nunique()} genes</b>.",
            styles["Body"]),
        Spacer(1, 6),
    ]
    dom_counts = df_dom["Domain"].value_counts()
    DOMAIN_FUNC = {
        "PKS_KS":          "Ketosynthase — chain elongation (PKS)",
        "PP-binding":      "Phosphopantetheine binding (carrier)",
        "PKS_KR":          "Ketoreductase — beta-keto reduction (PKS)",
        "AMP-binding":     "Adenylation domain — amino acid activation (NRPS)",
        "PCP":             "Peptidyl carrier protein (NRPS)",
        "Condensation":    "Condensation domain — peptide bond formation (NRPS)",
        "Trans-AT_docking":"Trans-AT docking domain (trans-AT PKS)",
        "PKS_DH2":         "Dehydratase — double bond formation (PKS)",
        "Epimerization":   "Epimerization domain — D-amino acid incorporation (NRPS)",
        "Thioesterase":    "Thioesterase — chain release/cyclisation",
        "PKS_AT":          "Acyltransferase — extender unit selection (PKS)",
        "MT":              "Methyltransferase",
        "PKS_ER":          "Enoylreductase — full reduction (PKS)",
    }
    dom_rows = [[dom, str(cnt), DOMAIN_FUNC.get(dom, "—")]
                for dom, cnt in dom_counts.items()]
    story += [
        make_table(["Domain", "Count", "Function"], dom_rows, [120, 45, 295], styles),
        Spacer(1, 4),
        Paragraph("Table 3. Biosynthetic domain counts.", styles["Caption"]),
        PageBreak(),
    ]

    # A-domain substrates
    a_doms = df_dom[df_dom["Domain"] == "AMP-binding"].copy()
    a_rows = []
    for _, r in a_doms.iterrows():
        sub = str(r["Substrate (A-domain)"])
        if sub == "—":
            continue
        m = re.match(r'(.+?)\s*\(score=([\d.]+)\)', sub)
        substrate_clean = m.group(1) if m else sub
        score_clean     = m.group(2) if m else "—"
        a_rows.append([
            str(int(r["Region"])) if pd.notna(r["Region"]) else "?",
            r["Locus Tag"],
            r["Domain ID"].replace("nrpspksdomains_", ""),
            substrate_clean,
            score_clean,
        ])
    if a_rows:
        story += [
            Paragraph("5.1  NRPS A-Domain Substrate Predictions", styles["SubHead"]),
            Spacer(1, 6),
            make_table(
                ["Region", "Locus Tag", "Domain ID", "Predicted Substrate", "Score"],
                a_rows, [38, 90, 165, 100, 45], styles),
            Spacer(1, 4),
            Paragraph("Table 4. A-domain substrate predictions (NRPyS Stachelhaus method).",
                       styles["Caption"]),
            PageBreak(),
        ]

    # ── Per-Region Annotations ────────────────────────────────────────────────
    story += [
        Paragraph("6. Per-Region BGC Annotations", styles["SectionHead"]), divider(),
        Spacer(1, 8),
    ]
    for _, row in df_inv.iterrows():
        rnum      = int(row["Region"])
        mibig_row = top_mibig[top_mibig["Region"] == rnum].iloc[0]
        sim       = int(mibig_row["Similarity (%)"]) if mibig_row["Similarity (%)"] > 0 else 0
        novel     = mibig_row["Novel Candidate"]
        novel_tag = " ★ NOVEL CANDIDATE" if novel else ""

        stats_data = [[
            Paragraph(f"<b>Size:</b> {int(row['Size (bp)']):,} bp",          styles["TableCell"]),
            Paragraph(f"<b>Coords:</b> {int(row['Start (bp)']):,}–{int(row['End (bp)']):,}", styles["TableCell"]),
            Paragraph(f"<b>Genes:</b> {int(row['Genes in Region'])}",         styles["TableCell"]),
            Paragraph(f"<b>MIBiG:</b> {mibig_row['MIBiG Accession']} ({sim}%)", styles["TableCell"]),
        ]]
        stats_t = Table(stats_data, colWidths=[110, 155, 70, 125])
        stats_t.setStyle(TableStyle([
            ("BACKGROUND",    (0, 0), (-1, -1), HexColor("#F4F2EE")),
            ("BOX",           (0, 0), (-1, -1), 0.5, TABLE_BORDER),
            ("GRID",          (0, 0), (-1, -1), 0.3, TABLE_BORDER),
            ("TOPPADDING",    (0, 0), (-1, -1), 5),
            ("BOTTOMPADDING", (0, 0), (-1, -1), 5),
            ("LEFTPADDING",   (0, 0), (-1, -1), 6),
            ("RIGHTPADDING",  (0, 0), (-1, -1), 6),
        ]))
        stats_t.hAlign = "LEFT"

        block = [
            Paragraph(f"Region {rnum}: {row['BGC Type(s)']}{novel_tag}", styles["SubHead"]),
            stats_t,
            Spacer(1, 4),
            Paragraph(f"<b>Predicted product:</b> {PREDICTED.get(rnum, '—')}", styles["BodyLeft"]),
            Paragraph(REGION_NOTES.get(rnum, ""), styles["Body"]),
            Spacer(1, 6),
        ]
        story.append(KeepTogether(block))

    story.append(PageBreak())

    # ── Appendix ──────────────────────────────────────────────────────────────
    story += [
        Paragraph("Appendix: Output Files", styles["SectionHead"]), divider(),
        Spacer(1, 6),
        make_table(
            ["File", "Description"],
            [
                [INVENTORY_CSV,  "Master BGC table"],
                [MIBIG_CSV,      "MIBiG KnownClusterBlast hits (top 3 per region)"],
                [DOMAINS_CSV,    "All biosynthetic domains with A-domain substrate predictions"],
                ["domain_summary_per_region.csv", "Domain count matrix (regions x domain types)"],
                [SPEC_CSV,       "RiPP, terpene, siderophore module annotations"],
                [SUBCB_CSV,      "SubClusterBlast top hits per region"],
                [BAR_CHART_PNG,  "BGC type distribution bar chart"],
                [GENOME_MAP_PNG, "Linear genome map with BGC positions"],
                [OUTPUT_PDF,     "This report"],
            ],
            [200, 260], styles),
    ]

    return story


def main():
    print("Building PDF report ...")
    styles = build_styles()
    story  = build_story(styles)

    doc = SimpleDocTemplate(
        OUTPUT_PDF, pagesize=letter,
        topMargin=58, bottomMargin=52,
        leftMargin=60, rightMargin=60,
        title=f"BGC Analysis — {ORGANISM_NAME}",
        author="Biomni / Phylo",
    )
    doc.build(story, onFirstPage=page_chrome, onLaterPages=page_chrome)
    print(f"Saved: {OUTPUT_PDF}")

    # Validate
    from pypdf import PdfReader
    reader = PdfReader(OUTPUT_PDF)
    print(f"Pages: {len(reader.pages)}, Size: {os.path.getsize(OUTPUT_PDF) / 1024:.1f} KB")
    assert len(reader.pages) >= 5, "Too few pages — check inputs"
    print("Validation PASSED.")


if __name__ == "__main__":
    main()
