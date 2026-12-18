"""Steps 08 and 09h: severe-event analysis at the two sites that record event type (no display item).

Releases 2.11 and 2.12. No display item of release 2.13 shows a severe-event result.

Usage: python pipeline/08_severe_events.py --version 2.11   |   --version 2.12 --results results/documented_treatment_v2.12
"""
from kcnh2_breakthrough.models import severe_events

if __name__ == "__main__":
    severe_events.main()
