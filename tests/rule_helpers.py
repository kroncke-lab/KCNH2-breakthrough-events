"""Shared helpers of the public rule tests (invented data only)."""
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parent.parent
REF_TXT = REPO / "tools/kcnh2_Q12809_reference.txt"   # public UniProt Q12809 sequence
D = pd.Timestamp


def kcnh2_reference():
    """KCNH2 reference residues by position, from the public UniProt sequence."""
    seq = [ln.strip() for ln in REF_TXT.read_text().splitlines() if ln.strip() and not ln.startswith("#")][0]
    return {i + 1: a for i, a in enumerate(seq)}
