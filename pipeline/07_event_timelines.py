"""Step 07: USA event timelines and source audit for the severe-event analysis of steps 08 and 09h (no display item).

Usage: python pipeline/07_event_timelines.py
"""
from kcnh2_breakthrough.dataset import event_timelines

if __name__ == "__main__":
    event_timelines.main()
