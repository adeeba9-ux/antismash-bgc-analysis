"""
EXACT SCRIPT 02 — BGC Type Distribution Bar Chart + Linear Genome Map
Used to generate: bgc_type_distribution.png/.svg, bgc_genome_map.png/.svg

This is the exact script run on NZ_CP018133.1 (Bacillus velezensis ATR2).

TO REUSE ON ANOTHER GENOME:
  1. Change ANTISMASH_DIR and GENOME_ACCESSION  ← EDIT HERE
  2. Update GENOME_LEN and GENOME_LABEL         ← EDIT HERE
  3. Replace SHORT_LABELS with your region labels ← EDIT HERE
  Everything else (colors, layout) works as-is.
"""

import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from collections import Counter

# ============================================================
#  EDIT HERE for a different genome
# ============================================================
ANTISMASH_DIR    = "/workspace/antismash_out/NZ_CP018133.1"   # ← EDIT HERE
GENOME_ACCESSION = "NZ_CP018133.1"                            # ← EDIT HERE
GENOME_LEN       = 4_006_746                                  # ← EDIT HERE (bp)
GENOME_LABEL     = "Bacillus velezensis ATR2 (NZ_CP018133.1, 4.0 Mb)"  # ← EDIT HERE

# Short labels for each region on the genome map.
# Keys = region numbers (1-based), values = label strings.
# Use \n for line breaks. Edit/add/remove entries to match your genome.
SHORT_LABELS = {                                               # ← EDIT HERE
    1:  "R1: NRPS\n(surfactin-like)",
    2:  "R2: phosphonate",
    3:  "R3: RiPP\n(plantazolicin)",
    4:  "R4: PKS-like",
    5:  "R5: terpene",
    6:  "R6: transAT-PKS\n(macrolactin)",
    7:  "R7: transAT-PKS/\nT3PKS/NRPS\n(bacillaene)",
    8:  "R8: NRPS/\ntransAT-PKS\n(fengycin)",
    9:  "R9: terpene",
    10: "R10: T3PKS",
    11: "R11: transAT-PKS\n(difficidin)",
    12: "R12: terpene-\nprecursor",
    13: "R13: NRPS/RiPP\n(bacillibactin)",
    14: "R14: NRPS",
    15: "R15: other\n(bacilysin)",
}
# ============================================================

INVENTORY_CSV = "bgc_inventory.csv"   # output of script 01
OUT_BAR_PNG   = "bgc_type_distribution.png"
OUT_BAR_SVG   = "bgc_type_distribution.svg"
OUT_MAP_PNG   = "bgc_genome_map.png"
OUT_MAP_SVG   = "bgc_genome_map.svg"

# Colorblind-friendly palette per BGC type
TYPE_COLORS = {
    "NRPS":                  "#0279EE",
    "transAT-PKS":           "#FF9400",
    "PKS-like":              "#E9A84C",
    "T3PKS":                 "#75A025",
    "terpene":               "#4CAF50",
    "terpene-precursor":     "#A5D6A7",
    "phosphonate":           "#FD9BED",
    "RRE-containing":        "#9C27B0",
    "azole-containing-RiPP": "#BA68C8",
    "betalactone":           "#FF5722",
    "NRP-metallophore":      "#795548",
    "RiPP-like":             "#D7CCC8",
    "other":                 "#9E9E9E",
}


def region_color(types_str):
    """Return color for the primary (first) BGC type in a region."""
    for t in [x.strip() for x in types_str.split(";")]:
        if t in TYPE_COLORS:
            return TYPE_COLORS[t]
    return "#BDBDBD"


def plot_bar_chart(df):
    """Horizontal bar chart of BGC type counts (protoclusters)."""
    all_types = []
    for types_str in df["BGC Type(s)"]:
        for t in types_str.split("; "):
            all_types.append(t.strip())

    type_counts = Counter(all_types)
    sorted_types = sorted(type_counts.items(), key=lambda x: -x[1])
    labels = [t for t, _ in sorted_types]
    counts = [c for _, c in sorted_types]
    colors = [TYPE_COLORS.get(l, "#BDBDBD") for l in labels]

    fig, ax = plt.subplots(figsize=(9, 5))
    bars = ax.barh(labels[::-1], counts[::-1], color=colors[::-1],
                   edgecolor="white", linewidth=0.6)

    for bar, cnt in zip(bars, counts[::-1]):
        ax.text(bar.get_width() + 0.05, bar.get_y() + bar.get_height() / 2,
                str(cnt), va="center", ha="left", fontsize=10, fontweight="bold")

    ax.set_xlabel("Number of BGCs / Protoclusters", fontsize=11)
    ax.set_title(f"BGC Type Distribution\n{GENOME_LABEL}", fontsize=12, fontweight="bold")
    ax.set_xlim(0, max(counts) + 1.5)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(axis="y", labelsize=9)
    ax.tick_params(axis="x", labelsize=9)
    plt.tight_layout()

    plt.savefig(OUT_BAR_PNG, dpi=150, bbox_inches="tight")
    plt.savefig(OUT_BAR_SVG, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"Saved: {OUT_BAR_PNG}, {OUT_BAR_SVG}")


def plot_genome_map(df):
    """Linear genome map with BGC positions, colored by type, alternating labels."""
    # Odd regions label above, even below
    SIDE = {r: ("above" if r % 2 == 1 else "below") for r in range(1, len(df) + 1)}
    MIN_BLOCK = 60_000  # minimum bp width to show region number inside block

    fig, ax = plt.subplots(figsize=(18, 7))
    plt.subplots_adjust(top=0.82, bottom=0.18)

    # Grey genome backbone
    ax.hlines(0, 0, GENOME_LEN, colors="#CCCCCC", linewidths=6, zorder=1)

    # Mb tick marks and labels
    for mb in range(0, int(GENOME_LEN / 1e6) + 2):
        pos = mb * 1e6
        if pos > GENOME_LEN:
            break
        ax.axvline(pos, color="#EEEEEE", linewidth=0.8, zorder=0)
        ax.text(pos, -1.55, f"{mb} Mb", ha="center", va="top",
                fontsize=9, color="#555555")

    for _, row in df.iterrows():
        rnum  = int(row["Region"])
        s     = row["Start (bp)"]
        e     = row["End (bp)"]
        size  = e - s
        color = region_color(row["BGC Type(s)"])
        side  = SIDE.get(rnum, "above")

        # BGC block
        rect = mpatches.FancyBboxPatch(
            (s, -0.18), size, 0.36,
            boxstyle="round,pad=0.0",
            facecolor=color, edgecolor="white", linewidth=1.0, zorder=3
        )
        ax.add_patch(rect)

        mid = (s + e) / 2

        # Region number: inside block if wide enough, else just above block
        if size >= MIN_BLOCK:
            ax.text(mid, 0, str(rnum), ha="center", va="center",
                    fontsize=8.5, fontweight="bold", color="white", zorder=4)
        else:
            ax.text(mid, 0.28, str(rnum), ha="center", va="bottom",
                    fontsize=7.5, fontweight="bold", color=color, zorder=4)

        # Annotation label with leader line
        label    = SHORT_LABELS.get(rnum, row["BGC Type(s)"])
        y_text   = 1.1  if side == "above" else -1.1
        y_anchor = 0.22 if side == "above" else -0.22

        ax.annotate(
            label,
            xy=(mid, y_anchor), xytext=(mid, y_text),
            ha="center", va="bottom" if side == "above" else "top",
            fontsize=7.5, color="#222222",
            arrowprops=dict(arrowstyle="-", color="#AAAAAA", lw=0.8),
            zorder=5, multialignment="center"
        )

    ax.set_xlim(-100_000, GENOME_LEN + 100_000)
    ax.set_ylim(-2.0, 2.0)
    ax.axis("off")

    # Legend (only types that appear in the genome)
    legend_items = [(t, c) for t, c in TYPE_COLORS.items()
                    if t not in ("RRE-containing", "azole-containing-RiPP", "RiPP-like")]
    patches = [mpatches.Patch(facecolor=c, edgecolor="white", label=l)
               for l, c in legend_items]
    ax.legend(handles=patches, loc="upper center", bbox_to_anchor=(0.5, 1.22),
              ncol=6, fontsize=8.5, frameon=False, handlelength=1.2, handleheight=0.9)

    ax.set_title(f"Biosynthetic Gene Clusters — {GENOME_LABEL}",
                 fontsize=12, fontweight="bold", pad=52)

    plt.savefig(OUT_MAP_PNG, dpi=180, bbox_inches="tight")
    plt.savefig(OUT_MAP_SVG, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"Saved: {OUT_MAP_PNG}, {OUT_MAP_SVG}")


def main():
    df = pd.read_csv(INVENTORY_CSV)
    print(f"Loaded {len(df)} BGCs from {INVENTORY_CSV}")
    plot_bar_chart(df)
    plot_genome_map(df)


if __name__ == "__main__":
    main()
