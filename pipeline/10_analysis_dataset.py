"""Step 10: analysis dataset (release 2.13) with the Japanese rows from the second Japanese return.

Usage: python pipeline/10_analysis_dataset.py
"""
from kcnh2_breakthrough.dataset import analysis_dataset

if __name__ == "__main__":
    analysis_dataset.main()
