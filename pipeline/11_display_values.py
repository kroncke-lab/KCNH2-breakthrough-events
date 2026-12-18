"""Step 11b: every number printed in a display item, in one persisted file (display_values.json), with the R
verification of every displayed Cox model and the Kaplan-Meier curves on a fixed grid.

Feeds every display item; Tables 1, S1 and S2 and Figures 2 and S5 are computed here only.

Usage: python pipeline/11_display_values.py
"""
from kcnh2_breakthrough.models import display_values

if __name__ == "__main__":
    display_values.main()
