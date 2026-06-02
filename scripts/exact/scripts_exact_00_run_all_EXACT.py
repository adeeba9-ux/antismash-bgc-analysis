"""
EXACT MASTER RUNNER — runs all 5 analysis scripts in order
Used to reproduce the full NZ_CP018133.1 (Bacillus velezensis ATR2) analysis.

TO REUSE ON ANOTHER GENOME:
  1. Unzip your antiSMASH output folder somewhere (e.g. /workspace/antismash_out/YOUR_ACC/)
  2. Edit ANTISMASH_DIR and GENOME_ACCESSION below                ← EDIT HERE
  3. Edit SHORT_LABELS in 02_visualizations_EXACT.py              ← EDIT HERE
  4. Edit PREDICTED and REGION_NOTES in 06_pdf_report_EXACT.py    ← EDIT HERE
  5. Run:  python 00_run_all_EXACT.py

All output files are written to the current working directory.
"""

import subprocess
import sys
import os

# ============================================================
#  EDIT HERE for a different genome
# ============================================================
ANTISMASH_DIR    = "/workspace/antismash_out/NZ_CP018133.1"   # ← EDIT HERE
GENOME_ACCESSION = "NZ_CP018133.1"                            # ← EDIT HERE
# ============================================================

SCRIPTS_DIR = os.path.dirname(os.path.abspath(__file__))

SCRIPTS = [
    "01_bgc_inventory_EXACT.py",
    "02_visualizations_EXACT.py",
    "03_mibig_hits_EXACT.py",
    "04_domains_and_substrates_EXACT.py",
    "05_specialized_modules_EXACT.py",
    "06_pdf_report_EXACT.py",
]

# Inject ANTISMASH_DIR and GENOME_ACCESSION into each script's environment
env = os.environ.copy()
env["ANTISMASH_DIR"]    = ANTISMASH_DIR
env["GENOME_ACCESSION"] = GENOME_ACCESSION

print(f"{'='*60}")
print(f"antiSMASH BGC Analysis Pipeline")
print(f"Genome:  {GENOME_ACCESSION}")
print(f"Folder:  {ANTISMASH_DIR}")
print(f"{'='*60}\n")

for script in SCRIPTS:
    script_path = os.path.join(SCRIPTS_DIR, script)
    print(f"\n{'─'*60}")
    print(f"Running: {script}")
    print(f"{'─'*60}")
    result = subprocess.run(
        [sys.executable, script_path],
        env=env,
        capture_output=False,
    )
    if result.returncode != 0:
        print(f"\nERROR: {script} failed with exit code {result.returncode}")
        print("Fix the error above and re-run, or run the failing script individually.")
        sys.exit(result.returncode)
    print(f"OK: {script}")

print(f"\n{'='*60}")
print("All scripts completed successfully.")
print(f"{'='*60}")
