"""Step 09f: primary model with a pore-region term, release 2.12 (no display item).

The pore rows of Figures 2 and S4 of release 2.13 come from steps 11 and 11b.

Usage: python pipeline/09_pore_sensitivity.py --version 2.12 --results results/documented_treatment_v2.12
"""
from kcnh2_breakthrough.models import pore_sensitivity

if __name__ == "__main__":
    pore_sensitivity.main()
