"""Base classes for cohort-specific processors."""
from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, Optional

import pandas as pd

from ..harmonise import text as data_utils


@dataclass
class CohortConfig:
    """Container describing input Excel workbooks used by a cohort."""

    name: str
    revised_file: Path
    original_file: Optional[Path] = None
    revised_sheet: str | int = "Revised List"
    original_sheet: str | int = "KCNH2 Variant Carrier List"
    original_skiprows: int = 0
    output_filename_template: str = "{name}_kcnh2_breakthrough_{timestamp}.csv"


class CohortProcessor(ABC):
    """Abstract base class for cohort-specific ETL logic."""

    def __init__(self, config: CohortConfig):
        self.config = config

    @abstractmethod
    def process(self) -> pd.DataFrame:
        """Return a processed dataframe for the cohort."""

    def _timestamped_output_name(self, timestamp: str) -> str:
        return self.config.output_filename_template.format(name=self.config.name, timestamp=timestamp)

    def save(self, df: pd.DataFrame, output_dir: Path, timestamp: Optional[str] = None) -> Path:
        """Write a processed site table as a date-stamped CSV in output_dir and return its path."""
        timestamp = timestamp or pd.Timestamp.today().strftime("%Y%m%d")
        output_dir.mkdir(parents=True, exist_ok=True)
        path = output_dir / self._timestamped_output_name(timestamp)
        df.to_csv(path, index=False)
        return path

    # Shared utilities -------------------------------------------------
    def _load_revised(self) -> pd.DataFrame:
        df = data_utils.load_excel(self.config.revised_file, self.config.revised_sheet)
        df = df[df.notna().any(axis=1)]
        if "id" in df.columns:
            df["id"] = data_utils.normalise_identifier(df["id"])
            df = df[df["id"].astype(bool)]
        return df

    def _load_original(self) -> Optional[pd.DataFrame]:
        if not self.config.original_file:
            return None
        df = data_utils.load_excel(
            self.config.original_file,
            self.config.original_sheet,
            skiprows=self.config.original_skiprows,
        )
        if "id" in df.columns:
            df["id"] = data_utils.normalise_identifier(df["id"])
        return df[df.notna().any(axis=1)]

    def _merge_revised_original(self, revised: pd.DataFrame, original: Optional[pd.DataFrame]) -> pd.DataFrame:
        if original is None:
            return revised
        return revised.merge(original, on="id", how="left", suffixes=("_rev", "_orig"))

    def _coalesce_columns(self, df: pd.DataFrame, mapping: Dict[_timestamped_output_name, Iterable[_timestamped_output_name]]) -> pd.DataFrame:
        for target, columns in mapping.items():
            df[target] = pd.Series(dtype="object")
            for col in columns:
                if col in df.columns:
                    df[target] = df[target].fillna(df[col])
        return df
