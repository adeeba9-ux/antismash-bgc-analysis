# antiSMASH BGC Analysis — *Bacillus velezensis* ATR2

Genome: **NZ_CP018133.1** | 4,006,746 bp | antiSMASH v8.0.4
**15 BGCs | 8 known compounds | 7 novel candidates | 21.5% genome coverage**

---

## Figures

### BGC Type Distribution
![BGC Type Distribution](results/bgc_type_distribution.png)

### Linear Genome Map
![Genome Map](results/bgc_genome_map.png)

---

## BGC Inventory

| Region | Size (bp) | Type | Known Compound | MIBiG Similarity |
|--------|-----------|------|----------------|-----------------|
| R1 | 65,408 | NRPS | Surfactin | 82% (BGC0000433.5) |
| R2 | 12,148 | phosphonate | — | No hit ★ |
| R3 | 22,408 | azole-containing-RiPP | Plantazolicin | 100% (BGC0000569.5) |
| R4 | 41,408 | PKS-like | — | 7% ★ |
| R5 | 27,408 | terpene | — | No hit ★ |
| R6 | 87,408 | transAT-PKS | Macrolactin H | 100% (BGC0000181.5) |
| R7 | 109,408 | transAT-PKS/T3PKS/NRPS | Bacillaene | 100% (BGC0001089.5) |
| R8 | 137,832 | NRPS/transAT-PKS/betalactone | Fengycin/Bacillomycin D | 100% (BGC0001095.5) |
| R9 | 27,408 | terpene | — | No hit ★ |
| R10 | 41,408 | T3PKS | — | No hit ★ |
| R11 | 105,408 | transAT-PKS | Difficidin | 100% (BGC0000176.5) |
| R12 | 22,408 | terpene-precursor | — | No hit ★ |
| R13 | 64,408 | NRPS/RiPP/terpene-precursor | Bacillibactin | 100% (BGC0000309.5) |
| R14 | 64,408 | NRPS | — | No hit ★ |
| R15 | 41,408 | other | Bacilysin | 100% (BGC0001184.4) |

★ Novel candidate

---

## Key Findings

**Known bioactive compounds (8):**
- Surfactin — lipopeptide biosurfactant/antibiotic
- Plantazolicin — azole-containing RiPP, antibacterial
- Macrolactin H — polyketide macrolide, antibacterial
- Bacillaene — polyene antibiotic, antifungal
- Fengycin/Bacillomycin D — lipopeptide, antifungal
- Difficidin — broad-spectrum polyketide antibiotic
- Bacillibactin — catecholate siderophore + circular bacteriocin
- Bacilysin — dipeptide antibiotic

**Novel candidates (7):**
- **R14 (NRPS, 65 kb) — highest priority:** A-domains predict Asn-4-ohGln-Ser-Cys-Ser-Cys; no MIBiG hit
- **R2 (phosphonate):** rare class, biologically active
- **R4 (PKS-like):** 7% MIBiG similarity only
- **R5 (terpene):** phytoene/squalene-type
- **R9 (terpene):** hopanoid/polypodane
- **R10 (T3PKS):** aromatic polyketide
- **R12 (terpene-precursor):** FPP synthase

---

## Domain Summary (362 domains across 76 genes)

| Domain | Count | Function |
|--------|-------|---------|
| PKS_KS | 41 | Ketosynthase |
| PP-binding | 40 | Carrier protein |
| PKS_KR | 38 | Ketoreductase |
| AMP-binding | 35 | Adenylation (A-domain) |
| PCP | 32 | Peptidyl carrier |
| Condensation | 32 | Peptide bond formation |
| Trans-AT_docking | 29 | Trans-AT PKS docking |
| PKS_DH2 | 26 | Dehydratase |

---

## Repository Contents

| File/Folder | Description |
|-------------|-------------|
| results/bgc_inventory.csv | Master BGC table |
| results/mibig_hits_summary.csv | MIBiG KnownClusterBlast hits |
| results/core_genes_domains.csv | 362 biosynthetic domains + A-domain substrates |
| results/domain_summary_per_region.csv | Domain count matrix |
| results/specialized_modules.csv | RiPP, terpene, siderophore annotations |
| results/subclusterblast_summary.csv | SubClusterBlast hits |
| results/bgc_type_distribution.png | Type distribution bar chart |
| results/bgc_genome_map.png | Linear genome map |
| results/report_BGC_NZ_CP018133.1.pdf | Full 18-page PDF report |
| scripts/exact/ | Reproducible Python analysis scripts |
| NZ_CP018133.1/ | Raw antiSMASH output |

---

## Reproduce the Analysis

pip install pandas matplotlib reportlab pypdf
cd scripts/exact
python 00_run_all_EXACT.py

To run on a different genome, edit these two lines in each script:
ANTISMASH_DIR    = "/path/to/your/antismash_output"
GENOME_ACCESSION = "YOUR_ACCESSION"

---

## Citation

- Blin et al. (2023) antiSMASH 7.0. Nucleic Acids Research 51:W46-W50. https://doi.org/10.1093/nar/gkad344
- Terlouw et al. (2023) MIBiG 3.0. Nucleic Acids Research 51:D603-D610. https://doi.org/10.1093/nar/gkac1049

---

## License
MIT License
