"""Rebuild the archived French and Italian rows read by step 02 and check them against the frozen file (run on demand).

Usage: python pipeline/00_check_legacy_france_italy.py --output data/processed/legacy_combined_reconstructed.csv
"""
from kcnh2_breakthrough.ingest import reconstructed_legacy_france_italy

if __name__ == "__main__":
    reconstructed_legacy_france_italy.main()
