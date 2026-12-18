"""Step 02: four-site treatment cohort: corrections, time zero, censoring at a documented stop, index-event rule, exclusion codes.

Usage: python pipeline/02_treatment_cohort.py
"""
from kcnh2_breakthrough.dataset import treatment_cohort

if __name__ == "__main__":
    treatment_cohort.main()
