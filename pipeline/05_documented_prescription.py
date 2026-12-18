"""Step 05: documented-treatment windows at the USA site and the supporting analyses, with the R refits.

Release 2.10. No display item reads its output; step 06 does, and step 09a applies the same window code.

Usage: python pipeline/05_documented_prescription.py --out results/specialist_care_v2.10
"""
from kcnh2_breakthrough.dataset import documented_prescription

if __name__ == "__main__":
    documented_prescription.main()
