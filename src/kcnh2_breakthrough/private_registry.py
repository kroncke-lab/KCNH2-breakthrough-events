"""Loader of the private record-level corrections registry (public schema, private content).

Every correction, exclusion, relabel and note that is keyed to one source record (a site record identifier)
lives in one private YAML file, never in code. This module reads and validates that file and rebuilds the
Python tables the pipeline uses (same names, key types, tuple values and insertion order as before), so
callers read them as ``rules.record_corrections.tables().USA_DATE_CORRECTIONS``.

Location: ``$KCNH2_REGISTRY``, else ``data/private/registry.yaml`` in the working tree (git-ignored).
Synthetic mode (``KCNH2_SYNTHETIC=1``) reads the public, invented registry ``tests/fixtures/registry.synthetic.yaml``
that matches the synthetic data written by ``tools/make_synthetic_data.py``.

Schema (``kcnh2-registry/1``)::

    schema: kcnh2-registry/1
    synthetic: false
    entries:                       # order matters: tables are rebuilt in file order
      - row: R001                  # registry row id; never derived from the record
        table: USA_DATE_CORRECTIONS
        category: date_fix
        site: usa                  # usa | italy | france | japan
        centre: null               # Japan: centre name as the source key uses it
        record: "<site record id>" # always a quoted string
        field: "<source column>"   # or null
        source_value: "<raw cell>" # or null
        used_value: "<value used>" # string; converted per table
        used_unit: null            # start_age_text only: years | months | days
        code: null                 # FRANCE_NOT_CARRIED exclusion code; JAPAN_DUPLICATE_SENSITIVITY set name
        reason: "..."              # private free text
        evidence: null
        decided_in: "v2"

Variant-identity tables (France):

    FRANCE_IDENTITY_ANSWER         one entry per record the site answered a variant-identity query for
        source_value: "<protein>|<cDNA>"   the site's answer, as read from the pinned response workbook
        used_value: "<protein>|<cDNA>"     the label and cDNA as first reported (cDNA may be empty)
        code: resolved | unresolved        whether the answer gives a protein change consistent with its cDNA
        field: registry | longitudinal     longitudinal when the record is also in the longitudinal return
    FRANCE_IDENTITY_UNRESOLVED     one entry per record left out as unresolved before the site answered
        source_value: "<protein>"          the reported protein label (the record is flagged only while it carries it)

Label tables (no record: an entry applies to every source row that carries the label; record must be null):

    FRANCE_CDNA_TYPO     a French protein typo settled by the reported cDNA
        source_value: "<protein as reported>", field: "<cDNA as reported, upper case, no spaces>", used_value: label
    USA_POSITION_TYPO    a USA label at an impossible KCNH2 position
        source_value: "<compact lower-case label as reported>", used_value: "<label read at the variant-table position>"
    USA_FEATURE_KEY, ITALY_FEATURE_KEY   a site label joined to the variant-table key it is stored under
        source_value: "<site label>", used_value: "<variant-table key>", reason: why
    LABEL_ALIAS          a spelling of one variant (any site: site "any")
        source_value: "<spelling, upper case, no spaces>", used_value: "<canonical label>"
    ASSAY_KEY_FIX        an assay value stored under the wrong key of the variant table (site "any")
        source_value: "<wrong key>", used_value: "<right key>"

Errors never echo a record identifier: they name the registry row.
"""
from __future__ import annotations

import hashlib
import os
import re
from dataclasses import dataclass, fields
from pathlib import Path
from types import SimpleNamespace
from typing import Dict, Optional, Tuple

from .config import DAYS_PER_YEAR
from .paths import REPO
REGISTRY_ENV = "KCNH2_REGISTRY"
SYNTHETIC_ENV = "KCNH2_SYNTHETIC"
DEFAULT_REGISTRY = REPO / "data/private/registry.yaml"
SYNTHETIC_REGISTRY = REPO / "tests/fixtures/registry.synthetic.yaml"
SCHEMA = "kcnh2-registry/1"

# table -> allowed categories (EXTERNALIZE_SPEC section 3)
TABLES: Dict[str, Tuple[str, ...]] = {
    "USA_DATE_CORRECTIONS": ("date_fix",),
    "JAPAN_DROP_DUPLICATES": ("duplicate_record",),
    "JAPAN_EXCLUDE": ("exclusion_not_kcnh2",),
    "JAPAN_QTC_TEXT": ("qtc_text",),
    "FRANCE_BB_START_AGE": ("start_age_text",),
    "FRANCE_EXCLUDE": ("exclusion_untreated",),
    "FRANCE_VARIANT_FIX": ("variant_label",),
    "SECOND_GENE_PATHOGENIC": ("exclusion_second_gene",),
    "MAYO_EXCLUDE_V24": ("exclusion_second_gene", "exclusion_label_mismatch"),
    "MAYO_KCNQ1_VUS_RELATIVES": ("sensitivity_exclusion",),
    "FRANCE_NOT_CARRIED": ("source_row_not_carried",),
    "FRANCE_ADD_FROM_WORKBOOK": ("added_from_source",),
    "FRANCE_BB_START_OTHER_BB": ("start_inferred",),
    "FRANCE_BB_START_AT_DIAGNOSIS": ("start_inferred",),
    "JAPAN_BB_STOP_AGE": ("stop_documented",),
    "FRANCE_BB_STOP_AGE": ("stop_inferred",),
    "FRANCE_SOURCE_VALUE_FIX": ("source_value_fix",),
    "JAPAN_VARIANT_NOTES": ("variant_note",),
    "JAPAN_DUPLICATE_SENSITIVITY": ("sensitivity_drop",),
    "FRANCE_IDENTITY_ANSWER": ("identity_answer",),
    "FRANCE_IDENTITY_UNRESOLVED": ("identity_unresolved",),
    "FRANCE_CDNA_TYPO": ("label_typo",),
    "USA_POSITION_TYPO": ("label_typo",),
    "USA_FEATURE_KEY": ("label_key",),
    "ITALY_FEATURE_KEY": ("label_key",),
    "LABEL_ALIAS": ("label_alias",),
    "ASSAY_KEY_FIX": ("label_key",),
}
# Tables keyed by a reported label, not by a record (record must be null; site may be "any").
LABEL_TABLES = ("FRANCE_CDNA_TYPO", "USA_POSITION_TYPO", "USA_FEATURE_KEY", "ITALY_FEATURE_KEY", "LABEL_ALIAS",
                "ASSAY_KEY_FIX")
# Further name under which a table resolves: the name the rule code uses for a table whose registry name carries a
# release number.
ALIASES = {"USA_SECOND_VARIANT_OR_KCNQ1": "MAYO_EXCLUDE_V24"}
SITES = ("usa", "italy", "france", "japan")

# Record formats of the four sources. Synthetic registries use reserved ranges that no site uses, and a real
# registry refuses them.
RECORD_FORMATS = {
    "usa": re.compile(r"^MAYO[_]\d{1,4}$"),
    "italy": re.compile(r"^mil\d{1,4}$", re.I),
    "france": re.compile(r"^\d{2,4}/[A-Za-z]+[./][A-Za-z]+$"),
    "japan": re.compile(r"^\d{1,4}$"),
}
SYNTHETIC_FORMATS = {
    "usa": re.compile(r"^(MAYO[_]9\d{3}|SYN-USA-\d{2})$"),
    "italy": re.compile(r"^(mz\d{4}|SYN-ITA-\d{2})$", re.I),
    "france": re.compile(r"^(7\d{3}/[a-z]+[./][a-z]+|SYN-FRA-\d{2})$"),
    "japan": re.compile(r"^(9\d{4}|SYN-JPN-\d{2})$"),
}
STRING_FIELDS = ("record", "centre", "field", "source_value", "used_value", "used_unit", "code", "reason",
                 "evidence", "decided_in", "site", "table", "category", "row")
UNITS = ("years", "months", "days")
IDENTITY_CODES = ("resolved", "unresolved")
IDENTITY_FIELDS = ("registry", "longitudinal")


class PrivateInputMissing(FileNotFoundError):
    """A private input (registry, input file or verification file) is not available."""


class RegistryError(ValueError):
    """The registry file is malformed. Messages name the registry row, never the record."""


@dataclass(frozen=True)
class Correction:
    """One record-level correction of the private registry."""
    row: str
    table: str
    category: str
    site: str
    centre: Optional[str]
    record: Optional[str]           # None only in the label tables
    field: Optional[str] = None
    source_value: Optional[str] = None
    used_value: Optional[str] = None
    used_unit: Optional[str] = None
    code: Optional[str] = None
    reason: Optional[str] = None
    evidence: Optional[str] = None
    decided_in: Optional[str] = None


@dataclass(frozen=True)
class Registry:
    """The parsed private registry: its corrections, path and SHA-256."""
    entries: Tuple[Correction, ...]
    sha256: Optional[str]
    path: Optional[Path]
    synthetic: bool


def synthetic_mode() -> bool:
    """True when KCNH2_SYNTHETIC asks for the invented registry and inputs."""
    return os.environ.get(SYNTHETIC_ENV, "").strip().lower() in ("1", "true", "yes")


def registry_path() -> Path:
    """Path of the active registry (synthetic, from KCNH2_REGISTRY, or the default private file)."""
    if synthetic_mode():
        return Path(os.environ.get(REGISTRY_ENV) or SYNTHETIC_REGISTRY).expanduser()
    env = os.environ.get(REGISTRY_ENV)
    return Path(env).expanduser() if env else DEFAULT_REGISTRY


def missing_message(path: Path) -> str:
    """Message for a missing registry, naming the environment variables to set."""
    return (f"Record-level corrections registry not found at {path}. It is private and never part of the public repository (schema: kcnh2_breakthrough/private_registry.py). "
            f"Set {REGISTRY_ENV}, or set {SYNTHETIC_ENV}=1 to use the invented example with the synthetic data.")


def _validate(i: int, raw: dict, synthetic: bool) -> Correction:
    rid = raw.get("row") if isinstance(raw, dict) else None
    label = f"registry row {rid!s}" if isinstance(rid, str) else f"registry entry #{i + 1}"
    if not isinstance(raw, dict):
        raise RegistryError(f"{label}: not a mapping")
    names = {f.name for f in fields(Correction)}
    unknown = set(raw) - names
    if unknown:
        raise RegistryError(f"{label}: unknown fields {sorted(unknown)}")
    for f in STRING_FIELDS:
        v = raw.get(f)
        if v is not None and not isinstance(v, str):
            raise RegistryError(f"{label}: field '{f}' must be a quoted string or null (got {type(v).__name__})")
    for f in ("row", "table", "category", "site"):
        if not raw.get(f):
            raise RegistryError(f"{label}: field '{f}' is required")
    table, category, site = raw["table"], raw["category"], raw["site"]
    if table not in TABLES:
        raise RegistryError(f"{label}: unknown table {table!r}")
    if category not in TABLES[table]:
        raise RegistryError(f"{label}: category {category!r} not allowed for table {table}")
    if site not in SITES and not (table in LABEL_TABLES and site == "any"):
        raise RegistryError(f"{label}: unknown site {site!r}")
    if table in LABEL_TABLES:
        if raw.get("record") is not None:
            raise RegistryError(f"{label}: entries of {table} name a label, not a record (record must be null)")
        if not raw.get("source_value") or not raw.get("used_value") or (table == "FRANCE_CDNA_TYPO" and not raw.get("field")):
            raise RegistryError(f"{label}: {table} needs source_value and used_value"
                                + (" and field (the cDNA)" if table == "FRANCE_CDNA_TYPO" else ""))
        return Correction(**{f.name: raw.get(f.name) for f in fields(Correction)})
    if not raw.get("record"):
        raise RegistryError(f"{label}: field 'record' is required")
    record = raw["record"]
    real_ok = bool(RECORD_FORMATS[site].match(record))
    syn_ok = bool(SYNTHETIC_FORMATS[site].match(record))
    if synthetic and not syn_ok:
        raise RegistryError(f"{label}: record does not match the synthetic {site} format")
    if not synthetic and (syn_ok or not real_ok):
        raise RegistryError(f"{label}: record does not match the {site} record format")
    if raw.get("used_unit") is not None and raw["used_unit"] not in UNITS:
        raise RegistryError(f"{label}: used_unit must be one of {UNITS}")
    if site == "japan" and table.startswith("JAPAN_") and table not in ("JAPAN_VARIANT_NOTES",
                                                                       "JAPAN_DUPLICATE_SENSITIVITY"):
        if not raw.get("centre"):
            raise RegistryError(f"{label}: Japan entries of {table} need a centre")
    if table == "FRANCE_IDENTITY_ANSWER":
        alleles = [str(raw.get(f) or "").split("|") for f in ("source_value", "used_value")]
        if any(len(a) != 2 or not a[0] for a in alleles) or not alleles[0][1]:
            raise RegistryError(f"{label}: source_value and used_value must be '<protein>|<cDNA>' (answer cDNA required)")
        if raw.get("code") not in IDENTITY_CODES or raw.get("field") not in IDENTITY_FIELDS:
            raise RegistryError(f"{label}: code must be one of {IDENTITY_CODES} and field one of {IDENTITY_FIELDS}")
    if table == "FRANCE_IDENTITY_UNRESOLVED" and not raw.get("source_value"):
        raise RegistryError(f"{label}: source_value (the reported protein label) is required")
    return Correction(**{f.name: raw.get(f.name) for f in fields(Correction)})


def parse_registry(text: str, *, path: Optional[Path] = None, sha256: Optional[str] = None) -> Registry:
    """Parse and check the text of a registry file."""
    import yaml  # PyYAML (declared in pyproject.toml)

    doc = yaml.safe_load(text)
    if not isinstance(doc, dict) or doc.get("schema") != SCHEMA:
        raise RegistryError(f"registry schema is not {SCHEMA}")
    synthetic = doc.get("synthetic", False)
    if not isinstance(synthetic, bool):
        raise RegistryError("'synthetic' must be true or false")
    entries = doc.get("entries") or []
    if not isinstance(entries, list):
        raise RegistryError("'entries' must be a list")
    out = tuple(_validate(i, e, synthetic) for i, e in enumerate(entries))
    seen_rows, seen_keys = set(), set()
    for c in out:
        if c.row in seen_rows:
            raise RegistryError(f"registry row {c.row}: duplicate row id")
        seen_rows.add(c.row)
        key = (c.table, _key(c))
        if key in seen_keys:
            raise RegistryError(f"registry row {c.row}: duplicate key within table {c.table}")
        seen_keys.add(key)
    return Registry(out, sha256, path, synthetic)


def load_registry(path: Optional[Path] = None, *, allow_missing: bool = False) -> Registry:
    """Read and validate the registry. A missing file raises PrivateInputMissing (allow_missing=True returns an
    empty, non-synthetic registry; for unit tests only)."""
    p = Path(path).expanduser() if path is not None else registry_path()
    if not p.is_file():
        if allow_missing:
            return Registry((), None, None, False)
        raise PrivateInputMissing(missing_message(p))
    data = p.read_bytes()
    reg = parse_registry(data.decode("utf-8"), path=p, sha256=hashlib.sha256(data).hexdigest())
    if synthetic_mode() and not reg.synthetic:
        raise RegistryError(f"{SYNTHETIC_ENV}=1 but the registry at {p} is not marked synthetic")
    if not synthetic_mode() and reg.synthetic:
        raise RegistryError(f"the registry at {p} is synthetic; set {SYNTHETIC_ENV}=1 to use it")
    return reg


def _key(c: Correction):
    t = c.table
    if t == "USA_DATE_CORRECTIONS" or t == "FRANCE_SOURCE_VALUE_FIX":
        return (c.record, c.field)
    if t in ("JAPAN_DROP_DUPLICATES", "JAPAN_EXCLUDE", "JAPAN_QTC_TEXT", "JAPAN_BB_STOP_AGE"):
        return (c.centre, c.record)
    if t == "SECOND_GENE_PATHOGENIC":
        return (c.site, c.record)
    if t == "JAPAN_DUPLICATE_SENSITIVITY":
        return (c.code, c.record)
    if t == "FRANCE_CDNA_TYPO":
        return (c.source_value, c.field)
    if t in LABEL_TABLES:
        return c.source_value
    return c.record


def _start_age(c: Correction, year_days: float) -> float:
    unit = c.used_unit or "years"
    if unit == "months":
        return int(c.used_value) / 12
    if unit == "days":
        return int(c.used_value) / year_days
    return float(c.used_value)


def legacy_tables(reg: Registry, *, year_days: float = DAYS_PER_YEAR) -> SimpleNamespace:
    """The record-level tables under their historical names (EXTERNALIZE_SPEC section 4 rebuild rules)."""
    t: Dict[str, object] = {name: {} for name in TABLES}
    relatives = []
    dup = {"drop_one": [], "drop_both": []}
    for c in reg.entries:
        k = _key(c)
        tab = t[c.table]
        if c.table == "USA_DATE_CORRECTIONS":
            tab[k] = (c.source_value, c.used_value, c.reason)
        elif c.table in ("JAPAN_DROP_DUPLICATES", "JAPAN_EXCLUDE"):
            tab[k] = c.reason
        elif c.table == "JAPAN_QTC_TEXT":
            tab[k] = (c.field, c.source_value, float(c.used_value), c.reason)
        elif c.table == "FRANCE_BB_START_AGE":
            tab[k] = (_start_age(c, year_days), c.reason)
        elif c.table in ("FRANCE_EXCLUDE", "FRANCE_ADD_FROM_WORKBOOK", "FRANCE_BB_START_AT_DIAGNOSIS",
                         "JAPAN_VARIANT_NOTES"):
            tab[k] = c.reason
        elif c.table == "FRANCE_VARIANT_FIX":
            tab[k] = (c.source_value, c.used_value, c.reason)
        elif c.table == "SECOND_GENE_PATHOGENIC":
            tab[k] = c.evidence
        elif c.table == "MAYO_EXCLUDE_V24":
            tab[k] = (c.reason, c.evidence)
        elif c.table == "MAYO_KCNQ1_VUS_RELATIVES":
            relatives.append(c.record)
        elif c.table == "FRANCE_NOT_CARRIED":
            tab[k] = (c.code, c.reason)
        elif c.table in ("FRANCE_BB_START_OTHER_BB", "FRANCE_BB_STOP_AGE", "JAPAN_BB_STOP_AGE"):
            tab[k] = (float(c.used_value), c.reason)
        elif c.table == "FRANCE_SOURCE_VALUE_FIX":
            tab[k] = c.used_value
        elif c.table == "FRANCE_IDENTITY_ANSWER":
            answer, first = c.source_value.split("|"), c.used_value.split("|")
            tab[k] = (answer[0], answer[1], first[0], first[1], c.code == "resolved", c.field == "longitudinal")
        elif c.table == "FRANCE_IDENTITY_UNRESOLVED":
            tab[k] = (c.source_value, c.reason)
        elif c.table in ("FRANCE_CDNA_TYPO", "USA_POSITION_TYPO", "LABEL_ALIAS", "ASSAY_KEY_FIX"):
            tab[k] = c.used_value
        elif c.table in ("USA_FEATURE_KEY", "ITALY_FEATURE_KEY"):
            tab[k] = (c.used_value, c.reason)
        elif c.table == "JAPAN_DUPLICATE_SENSITIVITY":
            if c.code not in dup:
                raise RegistryError(f"registry row {c.row}: code must be drop_one or drop_both")
            dup[c.code].append(f"japan:{c.record}")
    t["MAYO_KCNQ1_VUS_RELATIVES"] = tuple(relatives)
    t["JAPAN_DUPLICATE_SENSITIVITY"] = dup
    for old, new in ALIASES.items():
        t[old] = t[new]
    return SimpleNamespace(**t)


def summary_by_category(reg: Registry):
    """Counts by category and site: the only registry-derived table that may be published."""
    import pandas as pd

    rows = [dict(category=c.category, site=c.site) for c in reg.entries]
    if not rows:
        return pd.DataFrame(columns=["category", "site", "count"])
    return (pd.DataFrame(rows).value_counts(["category", "site"]).rename("count").reset_index()
            .sort_values(["category", "site"]).reset_index(drop=True))


_CACHE: Dict[Tuple[str, Optional[float]], SimpleNamespace] = {}


def tables(*, year_days: float = DAYS_PER_YEAR) -> SimpleNamespace:
    """Cached legacy tables of the active registry (loaded on first use)."""
    p = registry_path()
    key = (str(p), year_days)
    if key not in _CACHE:
        _CACHE[key] = legacy_tables(load_registry(p), year_days=year_days)
    return _CACHE[key]


def clear_cache() -> None:
    """Forget the loaded registry."""
    _CACHE.clear()
