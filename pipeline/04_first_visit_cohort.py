"""Step 04: first-visit cohort (USA follow-up from the first specialist visit), genetic scope, ClinVar groups and its models.

Release 2.9. No display item reads its output; step 09a rebuilds the cohort with the same code and records this
step's flow file among its inputs.

Usage: python pipeline/04_first_visit_cohort.py --out results/specialist_care_v2.9
"""
from kcnh2_breakthrough.dataset import first_visit_cohort

if __name__ == "__main__":
    first_visit_cohort.main()
