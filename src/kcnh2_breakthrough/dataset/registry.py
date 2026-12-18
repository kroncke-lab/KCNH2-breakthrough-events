"""Registry inventory: one row per carrier of each site, with the genetic-scope flags (Figure S1).

France and Japan are counted from their full source registries (the French registry workbook, the processed
Japanese return); the USA and Italy from the carriers of the combined cohort. The scope rules are those of
`rules/genetic_scope.py` and `rules/additional_variants.py`; `site_response_applied` says whether the French site's
answers to the identity queries (`rules/site_response.py`) are applied first.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from kcnh2_breakthrough import inputs
from kcnh2_breakthrough import verification
from kcnh2_breakthrough.ingest.clinvar import normalize_protein
from kcnh2_breakthrough.paths import REPO as ROOT
from kcnh2_breakthrough.rules import additional_variants, genetic_scope, site_response
from kcnh2_breakthrough.rules.documented_therapy import FRANCE_REGISTRY_TREATMENT
from kcnh2_breakthrough.rules.record_corrections import prepare_japan, tables
from kcnh2_breakthrough.rules.variant_labels import france_registry_label, peak_tail_table

FRANCE_SRC = inputs.path("bichat_full_original", verify=False)
FRANCE_RETURN = inputs.path("bichat_events", verify=False)
JAPAN_SRC = inputs.path("japan_processed_march", verify=False)
FEATURES = ROOT / "data/raw/features/merged_covariates.csv"


def france_source():
    """French registry records with their protein labels and whether the site returned follow-up for them."""
    raw = pd.read_excel(FRANCE_SRC, sheet_name=0, header=None).iloc[2:].copy()
    raw = raw[raw[2].notna()]
    rows = []
    returned = set(pd.read_excel(FRANCE_RETURN).patient_id.astype(str).str.lower().str.strip())
    for _, row in raw.iterrows():
        pid = str(row[2]).strip().lower()
        protein = france_registry_label(str(row[4]), row[3])
        labels = genetic_scope.protein_labels(protein)
        missense = bool(labels) and all(genetic_scope.is_missense(v) for v in labels)
        second = additional_variants.second_label_pathogenic(labels)
        treated = any(FRANCE_REGISTRY_TREATMENT.search(str(row[22 + 3 * k])) for k in range(4))
        onbb = str(row[12]).strip().lower()
        number = pd.to_numeric(onbb.replace(",", "."), errors="coerce")
        positive = bool(number > 0 or onbb in {"repetition", "≥ 1"})
        zero = bool(number == 0 or onbb == "<1")
        asym = str(row[5]).strip().lower()
        unknown = not positive and not zero and asym != "yes"
        rows.append(dict(cohort="france", patient_id=pid, variant_id=labels[0] if labels else normalize_protein(protein),
                         source_protein=str(row[4]), source_nucleotide=str(row[3]), is_missense=missense,
                         explanatory_second_variant=second, second_variant_evidence=("Additional KCNH2 " + ",".join(labels[1:]) + " has ClinVar P/LP" if second else ""),
                         additional_variant_note=("Multiple KCNH2 substitutions: " + ",".join(labels) if len(labels) > 1 else "Other-gene testing not supplied"),
                         documented_treatment=bool(treated), historical_event=positive,
                         historical_status_unknown=unknown, historical_asymptomatic=asym == "yes",
                         returned=pid in returned))
    result = pd.DataFrame(rows)
    assert result.patient_id.is_unique
    verification.check("france.registry_carriers", len(result))
    return result


def japan_source():
    """Japanese registry records with their protein labels, after the record-level corrections."""
    raw = pd.read_csv(JAPAN_SRC)
    corrected, _ = prepare_japan(raw, genetic_scope.reference())
    corrected = corrected[corrected._exclusion.isna()].copy()
    reg = tables()
    rows = []
    for _, row in corrected.iterrows():
        pid = str(row.id)
        protein = str(row.protein)
        missense = genetic_scope.is_missense(protein)
        second = ("japan", pid) in reg.SECOND_GENE_PATHOGENIC
        note = reg.JAPAN_VARIANT_NOTES.get(pid, "")
        rows.append(dict(cohort="japan", patient_id=pid, variant_id=normalize_protein(protein),
                         source_protein=str(row.variant), source_nucleotide=str(row.nucleotide),
                         is_missense=missense, explanatory_second_variant=second,
                         second_variant_evidence=reg.SECOND_GENE_PATHOGENIC.get(("japan", pid), ""),
                         additional_variant_note=note,
                         documented_treatment=pd.notna(row.age_bb_start_num), returned=True))
    result = pd.DataFrame(rows)
    assert result.patient_id.is_unique
    verification.check("japan.registry_carriers", len(result))
    return result


def measured_variants() -> set:
    """Normalised labels with a measured peak tail current (after the assay-key corrections)."""
    table = peak_tail_table(pd.read_csv(FEATURES))
    return set(table[table.notna()].index.map(normalize_protein))


def registry_inventory(combined, *, site_response_applied: bool):
    """Registry inventory of every site: one row per carrier with the scope flags and exclusion reasons
    (ANALYSIS_RULES.md, Sites and analysed populations, Eligible variants).
    """
    france = france_source()
    if site_response_applied:
        france = site_response.correct_inventory(france, genetic_scope.is_missense)
    rows = [france, japan_source()]
    for site in ["usa", "italy"]:
        source = combined[combined.cohort.eq(site)].copy()
        if site == "usa":
            source = source[~source.exclusion.eq(additional_variants.KCNQ1_LABEL)]
        rows.append(pd.DataFrame(dict(cohort=site, patient_id=source.patient_id,
            variant_id=source.variant_id, source_protein=source.variant_id,
            source_nucleotide=source.nucleotide_orig, is_missense=source.variant_id.map(genetic_scope.is_missense),
            explanatory_second_variant=(source.exclusion.fillna("").str.contains("second-gene") |
                (source.explanatory_second_variant.eq(True) if "explanatory_second_variant" in source else False)),
            second_variant_evidence=source.exclusion.fillna(""), additional_variant_note="",
            documented_treatment=True, returned=True)))
    inventory = pd.concat(rows, ignore_index=True)
    genetic_scope.apply_scope(inventory, measured_variants(), site_response_applied)
    assert not inventory.duplicated(["cohort", "patient_id"]).any()
    return inventory


def merge_scope(combined, *, site_response_applied: bool):
    """Add the scope flags of the registry inventory to the combined cohort; out-of-scope carriers are not eligible
    and carry their scope exclusion. Returns (cohort, inventory)."""
    inventory = registry_inventory(combined, site_response_applied=site_response_applied)
    columns = ["cohort", "patient_id", "is_missense", "explanatory_second_variant", "in_scope", "scope_exclusion",
               "additional_variant_note", "is_inframe", "peak_tail_measured", "identity_unresolved"]
    out = combined.merge(inventory[columns], on=["cohort", "patient_id"], how="left", validate="one_to_one")
    # USA records whose label matches KCNQ1 stay out of the inventory; they are already excluded.
    missing = out.in_scope.isna()
    assert out.loc[missing, "exclusion"].str.contains("KCNQ1").all()
    out["in_scope"] = out.in_scope.eq(True)
    out["eligible"] &= out.in_scope
    out.loc[~out.in_scope & out.scope_exclusion.notna(), "exclusion"] = out.loc[~out.in_scope & out.scope_exclusion.notna(), "scope_exclusion"]
    return out, inventory


def census(inventory, combined):
    """Counts by site from the registry to the analysed patients (Figure S1)."""
    rows = []
    for site, source in inventory.groupby("cohort"):
        source = source[source.in_scope]
        observed = combined[combined.cohort.eq(site) & combined.eligible]
        treated = source[source.documented_treatment.astype(bool)]
        row = dict(cohort=site, carriers=len(source), treated=len(treated), with_followup=len(observed),
                   breakthrough=int(observed.event.sum()), person_years=float(observed.duration.sum()),
                   pct_observed=100 * observed.event.sum() / len(observed) if len(observed) else np.nan,
                   events_per_100py=100 * observed.event.sum() / observed.duration.sum(),
                   historical_events=np.nan, historical_status_unknown=np.nan, pct_historical=np.nan)
        if site == "france":
            row.update(with_followup=np.nan, breakthrough=np.nan, person_years=np.nan, pct_observed=np.nan,
                       events_per_100py=np.nan, historical_events=int(treated.historical_event.sum()),
                       historical_status_unknown=int(treated.historical_status_unknown.sum()),
                       pct_historical=100 * treated.historical_event.sum() / len(treated))
        rows.append(row)
    return pd.DataFrame(rows)
