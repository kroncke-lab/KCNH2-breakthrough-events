"""Step 00e: rebuild the processed French file from the site return and check it against the frozen copy.

Usage: python pipeline/00_check_france_processed.py
"""
from kcnh2_breakthrough.ingest import reconstructed_france

if __name__ == "__main__":
    reconstructed_france.main()
