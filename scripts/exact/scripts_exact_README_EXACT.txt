EXACT SCRIPTS — antiSMASH BGC Analysis
NZ_CP018133.1 (Bacillus velezensis ATR2)
========================================

These are the EXACT scripts used to generate the analysis results.
All paths, labels, and annotations are hardcoded for NZ_CP018133.1.

FILES
-----
00_run_all_EXACT.py              Master runner — runs all scripts in order
01_bgc_inventory_EXACT.py        BGC inventory table (bgc_inventory.csv)
02_visualizations_EXACT.py       Bar chart + genome map (PNG + SVG)
03_mibig_hits_EXACT.py           MIBiG KnownClusterBlast summary (mibig_hits_summary.csv)
04_domains_and_substrates_EXACT.py  Core domains + A-domain substrates (core_genes_domains.csv)
05_specialized_modules_EXACT.py  RiPP, terpene, SubClusterBlast (specialized_modules.csv)
06_pdf_report_EXACT.py           Full 18-page PDF report

DEPENDENCIES
------------
pip install pandas matplotlib reportlab pypdf

REPRODUCE THE EXACT RESULTS
----------------------------
1. Unzip NZ_CP018133.1.zip to /workspace/antismash_out/NZ_CP018133.1/
2. cd to the folder where you want output files
3. python 00_run_all_EXACT.py

REUSE ON ANOTHER GENOME
------------------------
Three things to change (all marked  ← EDIT HERE  in each script):

1. In EVERY script (01–06):
   ANTISMASH_DIR    = "/path/to/your/antismash_output_folder"
   GENOME_ACCESSION = "YOUR_ACCESSION"   (must match the .json filename)

2. In 02_visualizations_EXACT.py:
   GENOME_LEN   = <your genome length in bp>
   GENOME_LABEL = "Your Organism Name (accession, X.X Mb)"
   SHORT_LABELS = {1: "R1: ...", 2: "R2: ...", ...}   (one entry per region)

3. In 06_pdf_report_EXACT.py:
   ORGANISM_NAME = "Your Organism Name"
   ANTISMASH_VER = "8.0.4"   (or your version)
   GENOME_LEN_BP = <your genome length in bp>
   PREDICTED     = {1: "...", 2: "...", ...}   (predicted product per region)
   REGION_NOTES  = {1: "...", 2: "...", ...}   (annotation notes per region)

Everything else (JSON parsing, domain extraction, PDF layout) is fully automatic.

KNOWN BUGS FIXED IN THESE SCRIPTS
-----------------------------------
- Novel candidate flag: recomputed directly from Similarity (%) on rank-1 rows
  (avoids pandas .update() silent mis-assignment)
- Gene location parsing: uses regex parse_loc() instead of dict indexing
  (avoids TypeError: string indices must be integers)
- ReportLab style conflict: add_style() checks styles.byName before adding
  (avoids KeyError: "Style 'Bullet' already defined")
