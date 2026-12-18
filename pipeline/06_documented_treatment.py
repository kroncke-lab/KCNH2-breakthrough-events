"""Step 06: release 2.11 documented-treatment models (Cox models, PH tests, site interaction, flow, agents).

No display item reads its output; step 09a checks the clinical fields of its release 2.12 rows against this release.

Usage: python pipeline/06_documented_treatment.py models
"""
from kcnh2_breakthrough.models import documented_treatment

if __name__ == "__main__":
    documented_treatment.main()
