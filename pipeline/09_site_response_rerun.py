"""Steps 09a-09e and 09i: release 2.12 (French site response applied), run in stages.

Steps 09a (prepare) and 09b (models) write the France, Italy and USA rows, the registry inventory and the
first-visit inputs that steps 10 and 11 read. Steps 09c-09e and 09i (Kaplan-Meier, imputation, bootstraps and summary
of release 2.12) feed no display item; step 11 recomputes them for release 2.13.

Usage: python pipeline/09_site_response_rerun.py --stage prepare | models | km,clinical_example,imputation | bootstrap | bootstrap_prior | assemble
"""
from kcnh2_breakthrough.models import site_response_rerun

if __name__ == "__main__":
    site_response_rerun.main()
