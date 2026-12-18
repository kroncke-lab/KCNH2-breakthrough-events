"""Every Cox model whose estimates reach a display item of release 2.13, as data.

One row per model: the patient sample it is fitted to, its terms, strata, delayed entry and the display items that
print it. The display-values stage (step 11b, models/display_values.py) fits each row, persists every term, checks
the rows that step 11 also reports (figure_values.json) and refits all of them in R (r/verify_models.R).
Samples are built by `samples()` from the release 2.13 analysis dataset exactly as step 11 builds them.
"""
from __future__ import annotations

from dataclasses import dataclass

import pandas as pd

from kcnh2_breakthrough.config import (QTC_INTERACTION_CENTRE_MS, QTC_SUBGROUP_MAX_MS, QTC_SWEEP_MS,
                                      QTC_UNIT_MS, USA_RECENT_QTC_MAX_LAG_DAYS)

SITES = ("france", "italy", "japan", "usa")
BASE = ("sex_numeric", "qtc_per_10ms")
PRIMARY = BASE + ("peak_tail",)
SITE_TERMS = tuple(f"site_{s}" for s in SITES[1:])                  # France is the reference site
INTERACTION_TERMS = tuple(f"site_{s}_current" for s in SITES[1:])   # site x peak tail current loss
MULTIVARIABLE_TERMS = ("age_per_10y", "sex_numeric", "qtc_per_10ms", "pore", "clinvar_binary")


@dataclass(frozen=True)
class ModelSpec:
    """One Cox model (Efron ties). `fits` maps keys of figure_values.json `fits` to the term that key reports."""
    name: str
    sample: str
    terms: tuple
    displays: tuple
    strata: str | None = None
    entry: str | None = None
    robust: bool = False
    fits: tuple = ()


def _site_models():
    out = []
    for s in SITES:
        out.append(ModelSpec(f"site_{s}", f"site_{s}", PRIMARY, ("Figure 3",), fits=((s, "peak_tail"),)))
    for s in SITES:
        out.append(ModelSpec(f"omit_{s}", f"omit_{s}", PRIMARY, ("Figure S4", "Table S3"),
                             fits=((f"omit_{s}", "peak_tail"),)))
        out.append(ModelSpec(f"omit_{s}_base", f"omit_{s}", BASE, ("Table S3",)))
    return out


SPECS: tuple[ModelSpec, ...] = (
    ModelSpec("primary_base", "primary", BASE, ("Table 2",)),
    ModelSpec("primary", "primary", PRIMARY, ("Table 2", "Figure 3", "Figure S4"), robust=True,
              fits=(("All sites", "peak_tail"),)),
    *_site_models(),
    ModelSpec("europe", "europe", PRIMARY, ("Figure S4",), fits=(("europe", "peak_tail"),)),
    ModelSpec("age", "primary", PRIMARY + ("age_per_10y",), ("Figure S4",), fits=(("age", "peak_tail"),)),
    ModelSpec("by_site", "primary", PRIMARY, ("Figure S4", "Figure 3"), strata="cohort",
              fits=(("by_site", "peak_tail"),)),
    ModelSpec("by_sex", "primary", ("qtc_per_10ms", "peak_tail"), ("Figure S4",), strata="sex_numeric",
              fits=(("by_sex", "peak_tail"),)),
    ModelSpec("attained_age", "attained_age", PRIMARY, ("Figure S4",), strata="cohort", entry="entry_age",
              fits=(("attained_age", "peak_tail"),)),
    ModelSpec("bb_clock_delayed", "bb_clock", PRIMARY, ("Figure S4",), strata="cohort", entry="treatment_clock_entry",
              fits=(("bb_clock_delayed", "peak_tail"),)),
    ModelSpec("recent", "recent", PRIMARY, ("Figure S4",), fits=(("recent", "peak_tail"),)),
    ModelSpec("ignore_stops", "ignore_stops", PRIMARY, ("Figure S4",), fits=(("ignore_stops", "peak_tail"),)),
    ModelSpec("pore", "primary_pore", PRIMARY + ("pore",), ("Figure S4",), fits=(("pore", "peak_tail"),)),
    ModelSpec("specialist", "specialist", PRIMARY, ("Figure S4",), fits=(("specialist", "peak_tail"),)),
    ModelSpec("prior_base", "usa_italy", PRIMARY, ("Figure S4",), strata="cohort", fits=(("prior_base", "peak_tail"),)),
    ModelSpec("prior_adj", "usa_italy", PRIMARY + ("prior_event_any",), ("Figure S4",), strata="cohort",
              fits=(("prior_adj", "peak_tail"),)),
    ModelSpec("clinvar", "primary", PRIMARY + ("clinvar_binary",), ("Figure S4",), fits=(("clinvar", "peak_tail"),)),
    ModelSpec("plp", "plp", PRIMARY, ("Figure S4",), fits=(("plp", "peak_tail"),)),
    ModelSpec("other", "other", PRIMARY, ("Figure S4",), fits=(("other", "peak_tail"),)),
    ModelSpec("current_joint", "common", PRIMARY + ("traff_score",), ("Figure S3",),
              fits=(("current_joint", "peak_tail"), ("trafficking_joint", "traff_score"))),
    ModelSpec("current_separate", "common", PRIMARY, ("Figure S3",), fits=(("current_separate", "peak_tail"),)),
    ModelSpec("trafficking_separate", "common", BASE + ("traff_score",), ("Figure S3",),
              fits=(("trafficking_separate", "traff_score"),)),
    ModelSpec("common_base", "common", BASE, ("Figure S3",)),
    ModelSpec("interaction_site_covariate_reduced", "primary_site_terms", PRIMARY + SITE_TERMS, ("Figure 3",)),
    ModelSpec("interaction_site_covariate_full", "primary_site_terms", PRIMARY + SITE_TERMS + INTERACTION_TERMS,
              ("Figure 3",)),
    ModelSpec("interaction_site_stratified_full", "primary_site_terms", PRIMARY + INTERACTION_TERMS, ("Figure 3",),
              strata="cohort"),
    ModelSpec("multivariable_without", "primary_pore", MULTIVARIABLE_TERMS, ("Figure 2",)),
    ModelSpec("multivariable_with", "primary_pore", MULTIVARIABLE_TERMS + ("peak_tail",), ("Figure 2",)),
    # Figure S5 (exploratory): QTc subgroups at each threshold of the sweep, the 500-ms split and continuous interaction
    *(ModelSpec(f"qtc_{op}_{c}", f"qtc_{op}_{c}", PRIMARY, ("Figure S5",)) for c in QTC_SWEEP_MS for op in ("le", "lt")),
    ModelSpec("qtc_split_reduced", "qtc_split", PRIMARY + ("qtc_group",), ("Figure S5",)),
    ModelSpec("qtc_split_full", "qtc_split", PRIMARY + ("qtc_group", "qtc_group_x_current"), ("Figure S5",)),
    ModelSpec("qtc_continuous_full", "qtc_continuous", PRIMARY + ("current_x_qtc",), ("Figure S5",)),
)


def add_pore_flag(frame: pd.DataFrame, first: int, last: int) -> pd.DataFrame:
    """Residue number from a one-letter missense label and pore = 1 for residues first..last (inclusive)."""
    out = frame.copy()
    residue = out.variant_id.astype(str).str.extract(r"^[A-Z](\d+)[A-Z]$")[0]
    if residue.isna().any():
        raise ValueError("expected one-letter missense variant labels (for example A561V)")
    out["residue"] = residue.astype(int)
    out["pore"] = out["residue"].between(first, last).astype(int)
    return out


def samples(d: pd.DataFrame, specialist_rows: pd.DataFrame, pore_range: tuple[int, int]) -> dict:
    """Patient samples of the models, built from the release 2.13 analysis dataset as step 11 builds them.

    `specialist_rows`: the release 2.12 inputs of the earlier specialist-care definition (non-Japanese rows are used).
    """
    main = d[d.included_primary].copy().reset_index(drop=True)
    common = d[d.included_common].copy().reset_index(drop=True)
    dummies = pd.get_dummies(main.cohort, prefix="site", drop_first=True, dtype=float)
    terms = dummies.mul(main.peak_tail, axis=0).add_suffix("_current")
    if tuple(dummies.columns) != SITE_TERMS or tuple(terms.columns) != INTERACTION_TERMS:
        raise ValueError("every site must be present in the primary cohort for the interaction models")
    out = {
        "primary": main,
        "common": common,
        "europe": main[main.cohort.isin(["france", "italy"])],
        "attained_age": main.assign(duration=main.duration + main.entry_age),
        "bb_clock": main.assign(duration=main.duration + main.treatment_clock_entry),
        "recent": main[main.cohort.ne("usa") | (main.qtc_on_prescription & main.qtc_lag_days.le(USA_RECENT_QTC_MAX_LAG_DAYS))],
        "ignore_stops": main.assign(duration=main.duration_ignore_stops, event=main.event_ignore_stops),
        "primary_pore": add_pore_flag(main, *pore_range),
        "specialist": pd.concat([specialist_rows[specialist_rows.cohort.ne("japan")], main[main.cohort.eq("japan")]],
                                ignore_index=True),
        "usa_italy": main[main.cohort.isin(["usa", "italy"])],
        "plp": main[main.clinvar_binary.eq(1)],
        "other": main[main.clinvar_binary.eq(0)],
        "primary_site_terms": pd.concat([main, dummies, terms], axis=1),
    }
    for c in QTC_SWEEP_MS:
        out[f"qtc_le_{c}"] = main[main.qtc_original_ms.le(c)]
        out[f"qtc_lt_{c}"] = main[main.qtc_original_ms.lt(c)]
    grp = main.qtc_original_ms.le(QTC_SUBGROUP_MAX_MS).astype(float)
    out["qtc_split"] = main.assign(qtc_group=grp, qtc_group_x_current=grp * main.peak_tail)
    centred = main.qtc_per_10ms - QTC_INTERACTION_CENTRE_MS / QTC_UNIT_MS
    out["qtc_continuous"] = main.assign(current_x_qtc=main.peak_tail * centred)
    for s in SITES:
        out[f"site_{s}"] = main[main.cohort.eq(s)]
        out[f"omit_{s}"] = main[main.cohort.ne(s)]
    return out
