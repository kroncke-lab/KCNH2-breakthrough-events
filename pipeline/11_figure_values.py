"""Step 11: every estimate drawn in the figures, with resampling, imputation and the R checks (figure_values.json).

Feeds Table 2 (C-index bootstrap), Table S3, Figures 1, 3 and S1-S4; step 11b copies these values.

Usage: python pipeline/11_figure_values.py
"""
from kcnh2_breakthrough.models import figure_values

if __name__ == "__main__":
    figure_values.main()
