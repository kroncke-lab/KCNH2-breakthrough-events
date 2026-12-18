"""Parsing of ages, numbers and protein labels written as text in the site files."""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Optional
import re

import numpy as np
import pandas as pd

from kcnh2_breakthrough.rules.variant_labels import usa_position_corrections


@dataclass
class DataPaths:
    """Container for file-system locations used during processing."""

    base_dir: Path
    output_dir: Path

    @classmethod
    def from_base(cls, base_dir: Path, output_subdir: str = "processed") -> "DataPaths":
        """Paths of a site folder and its output folder, created if missing."""
        base_dir = Path(base_dir).expanduser().resolve()
        output_dir = (base_dir / output_subdir).resolve()
        output_dir.mkdir(parents=True, exist_ok=True)
        return cls(base_dir=base_dir, output_dir=output_dir)


def load_excel(path: Path | str, sheet: str | int, *, skiprows: int = 0) -> pd.DataFrame:
    """Load an Excel worksheet with consistent column naming."""

    df = pd.read_excel(path, sheet_name=sheet, skiprows=skiprows)
    df.columns = (
        df.columns.str.strip()
        .str.lower()
        .str.replace("[^0-9a-z]+", "_", regex=True)
        .str.strip("_")
    )
    return df


def normalise_identifier(series: pd.Series) -> pd.Series:
    """Lowercase and trim identifiers to ensure consistent joins."""

    return series.astype(str).str.strip().str.lower()


def extract_age_years(value) -> Optional[float]:
    """Extract the numeric component of an age string and convert to years.

    Handles various formats:
    - "17y", "14.5y", "14,5y" -> 17.0, 14.5, 14.5
    - "3 month", "3 months" -> 0.25
    - "birth", "at birth" -> 0.0
    - "17yo" -> 17.0
    """

    if pd.isna(value):
        return np.nan

    text = str(value).strip().lower()

    # Handle birth cases
    if text in ("birth", "at birth"):
        return 0.0

    # Replace comma with dot for decimal handling
    text = text.replace(",", ".")

    # Check if it contains "month" or "months"
    if "month" in text:
        # Extract the number before "month"
        digits = "".join(ch for ch in text.split("month")[0] if (ch.isdigit() or ch == "."))
        try:
            months = float(digits) if digits else np.nan
            return months / 12.0 if pd.notna(months) else np.nan
        except ValueError:
            return np.nan

    # Otherwise extract all digits and dots
    digits = "".join(ch for ch in text if (ch.isdigit() or ch == "."))
    try:
        return float(digits) if digits else np.nan
    except ValueError:
        return np.nan


def extract_first_numeric(value) -> Optional[float]:
    """Extract only the first numeric value from a string.
    
    This is specifically useful for age fields that contain multiple numbers
    or ranges, where we want only the first/earliest value.
    
    Examples:
        '<11>?>24-26>?' -> 11.0
        '15' -> 15.0
        '20-25' -> 20.0
        '3.5' -> 3.5
    
    Args:
        value: Input value (string, number, or other)
        
    Returns:
        First numeric value as float, or np.nan if not found
    """
    if pd.isna(value):
        return np.nan

    text = str(value).strip()
    if not text:
        return np.nan

    # Find the first number in the string (integer or decimal)
    import re
    match = re.search(r'\d+\.?\d*', text)
    if match:
        try:
            return float(match.group())
        except ValueError:
            return np.nan

    return np.nan


_AMINO_ACID_MAP = {
    "ala": "A",
    "arg": "R",
    "asn": "N",
    "asp": "D",
    "cys": "C",
    "glu": "E",
    "gln": "Q",
    "gly": "G",
    "his": "H",
    "ile": "I",
    "leu": "L",
    "lys": "K",
    "met": "M",
    "phe": "F",
    "pro": "P",
    "ser": "S",
    "thr": "T",
    "trp": "W",
    "tyr": "Y",
    "val": "V",
}




def _protein_key(protein: str) -> str:
    """Return a compact lowercase protein key for exact source corrections."""
    token = str(protein).strip().replace(" ", "")
    token = token.removeprefix("p.").removeprefix("P.")
    return token.lower()


def convert_protein_format(protein) -> str:
    """Convert 3-letter amino acid HGVS descriptors to 1-letter format."""

    if pd.isna(protein):
        return ""
    tokenised = str(protein).strip()
    if not tokenised:
        return ""
    corrected = usa_position_corrections().get(_protein_key(tokenised))   # USA labels at impossible positions
    if corrected:
        tokenised = corrected
    tokenised = tokenised.removeprefix("p.")
    tokenised = tokenised.removeprefix("P.")
    lower = tokenised.lower()

    def _map_triplet(token: str) -> Optional[str]:
        return _AMINO_ACID_MAP.get(token[:3].lower())

    if lower.endswith("dup"):
        parts = tokenised.split()
        if len(parts) >= 2:
            aa = _map_triplet(parts[0])
            if aa:
                return f"{aa}{parts[1]}Ins"
    if lower.endswith("del"):
        parts = tokenised.split()
        if len(parts) >= 2:
            aa = _map_triplet(parts[0])
            if aa:
                return f"{aa}{parts[1]}Del"
    parts = tokenised.split()
    if len(parts) == 3:
        aa1 = _map_triplet(parts[0])
        aa2 = _map_triplet(parts[2])
        if aa1 and aa2:
            return f"{aa1}{parts[1]}{aa2}"
    compact_match = re.fullmatch(r"([A-Za-z]{3})(\d+)([A-Za-z]{3})", tokenised)
    if compact_match:
        aa1 = _map_triplet(compact_match.group(1))
        aa2 = _map_triplet(compact_match.group(3))
        if aa1 and aa2:
            return f"{aa1}{compact_match.group(2)}{aa2}"
    return tokenised


def select_amino_acid_for_gene(df: pd.DataFrame, target_gene: str = "KCNH2") -> pd.Series:
    """Select the amino-acid annotation paired to a target gene slot.

    Mayo rows can carry several gene/amino-acid pairs. The KCNH2 variant is not
    always in the first slot, so selecting the first amino-acid column can assign
    another gene's variant to KCNH2.
    """

    selected = pd.Series(pd.NA, index=df.index, dtype="object")
    target = target_gene.strip().upper()
    prefixes = ("1st", "2nd", "3rd", "4th")
    suffixes = ("", "_rev", "_orig")

    for prefix in prefixes:
        for suffix in suffixes:
            gene_col = f"{prefix}_gene{suffix}"
            amino_col = f"{prefix}_amino_acid{suffix}"
            if gene_col not in df.columns or amino_col not in df.columns:
                continue
            gene = df[gene_col].astype("string").str.strip().str.upper()
            amino = df[amino_col].astype("string").str.strip()
            amino = amino.mask(amino.eq(""))
            matched = amino.where(gene.eq(target))
            selected = selected.fillna(matched)

    return selected


def convert_to_binary_events(values: Iterable) -> pd.Series:
    """Convert arbitrary event descriptors into a binary series."""

    def _coerce(value) -> int:
        if pd.isna(value):
            return 0
        text = str(value).strip().lower()
        if not text:
            return 0
        if any(token in text for token in ("repetition", "≥", "<=", "≥", "≤")):
            return 1
        try:
            numeric = float(text)
        except ValueError:
            return int(bool(text))
        else:
            return int(numeric > 0)

    return pd.Series([_coerce(v) for v in values], dtype="Int64")


def ensure_non_negative(series: pd.Series) -> pd.Series:
    """Filter negative values to NaN, preserving dtype."""

    mask = series < 0
    if mask.any():
        series = series.mask(mask)
    return series
