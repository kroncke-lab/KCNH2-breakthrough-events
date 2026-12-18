"""Root of the working tree. Results and relative input paths are resolved against it."""
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
