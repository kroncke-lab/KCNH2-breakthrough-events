"""Eligible variants (genetic scope).

Rule in force: a carrier is in scope only if the KCNH2 variant is a missense substitution: one amino acid replaced
by a different one, with the reference residue matching the canonical KCNH2 protein (UniProt Q12809). In-frame
insertions, deletions and duplications are out of scope even when their peak tail current was measured.
Substitutions of the initiator methionine (start-loss) are not missense. Frameshift, nonsense, synonymous,
splice-only and unresolved labels are out of scope. The same rule applies at all four sites, after the documented
relabels (`variant_labels`) and together with the exclusions for additional variants and unresolved identity
(`additional_variants`).

Spec: ANALYSIS_RULES.md, Eligible variants.
"""
from __future__ import annotations

import re
from functools import lru_cache

import numpy as np
import pandas as pd

from kcnh2_breakthrough import inputs
from kcnh2_breakthrough.harmonise.text import _AMINO_ACID_MAP
from kcnh2_breakthrough.ingest.clinvar import is_inframe_protein, normalize_protein
from kcnh2_breakthrough.rules import additional_variants
from kcnh2_breakthrough.rules.variant_labels import canonical_label, kcnh2_reference

START_LOSS = re.compile(r"^M1[ACDEFGHIKLNPQRSTVWY]$")
START_LOSS_EXCLUSION = "start-loss substitution (not missense)"
NOT_MISSENSE_EXCLUSION = "outside missense scope (in-frame variants not included)"


@lru_cache(maxsize=1)
def reference():
    """Reference KCNH2 protein sequence by residue, read from the AlphaMissense file."""
    return kcnh2_reference(inputs.path("alphamissense", verify=False))


def is_missense(value) -> bool:
    """True for a single amino-acid substitution whose reference residue matches the KCNH2 sequence."""
    key = normalize_protein(value)
    match = re.fullmatch(r"([ACDEFGHIKLMNPQRSTVWY])(\d+)([ACDEFGHIKLMNPQRSTVWY])", key)
    return bool(match and match[1] != match[3] and reference().get(int(match[2])) == match[1])


def is_inframe(value) -> bool:
    """True for an in-frame deletion, duplication or insertion whose residues match the KCNH2 sequence."""
    key = normalize_protein(value)
    if not is_inframe_protein(key):
        return False
    residues = re.findall(r"([ACDEFGHIKLMNPQRSTVWY])(\d+)", key)
    return all(reference().get(int(pos)) == aa for aa, pos in residues)


def is_start_loss(value) -> bool:
    """True for a substitution of the initiator methionine (start-loss), which is not missense."""
    return bool(START_LOSS.match(normalize_protein(value)))


def protein_labels(value):
    """Amino-acid substitutions named in a free-text protein field; frameshift, indel, splice and truncating labels
    give none.
    """
    text = normalize_protein(value)
    if re.search(r"FS|FX|DEL|DUP|INS|IVS|CNV|STOP|TER|\*", text):
        return []
    amino = "|".join(_AMINO_ACID_MAP)
    triplets = re.findall(rf"({amino})\s*(\d+)\s*({amino})", str(value), flags=re.I)
    if triplets:
        return [normalize_protein("".join(parts)) for parts in triplets]
    return re.findall(r"(?<![A-Z0-9])([ACDEFGHIKLMNPQRSTVWY]\d+[ACDEFGHIKLMNPQRSTVWY])(?![A-Z0-9])", text)


def apply_scope(inventory: pd.DataFrame, measured: set, site_response_applied: bool) -> pd.DataFrame:
    """Scope columns of a registry inventory (one row per carrier with `cohort`, `variant_id`, `is_missense` and
    `explanatory_second_variant`), in place and returned.

    Adds, in this order: the documented relabels (`variant_id`, `is_missense` of a relabelled carrier),
    `initiator_substitution`, `variant_scope_ok`, `is_inframe`, `peak_tail_measured` (label in `measured`),
    `identity_unresolved`, `in_scope` and the first applicable `scope_exclusion`. With `site_response_applied`, the
    unresolved identities are those the site's answers leave open; otherwise the documented unresolved labels.
    """
    relabelled = inventory.variant_id.map(canonical_label)
    changed = relabelled.ne(inventory.variant_id) & relabelled.notna()
    inventory["variant_id"] = relabelled
    inventory.loc[changed, "is_missense"] = inventory.loc[changed, "variant_id"].map(is_missense)
    inventory["initiator_substitution"] = inventory.variant_id.map(normalize_protein).str.match(START_LOSS.pattern)
    missense = inventory.is_missense & ~inventory.initiator_substitution
    inventory["variant_scope_ok"] = missense
    inventory["is_inframe"] = inventory.variant_id.map(is_inframe)
    inventory["peak_tail_measured"] = inventory.variant_id.map(normalize_protein).isin(measured)
    unresolved = additional_variants.unresolved_identity(inventory, site_response_applied)
    inventory["identity_unresolved"] = unresolved
    inventory["variant_scope_ok"] = inventory.variant_scope_ok & ~unresolved
    inventory["in_scope"] = inventory.variant_scope_ok & ~inventory.explanatory_second_variant
    start_loss = ~inventory.variant_scope_ok & inventory.initiator_substitution
    conditions = [start_loss, unresolved, ~inventory.variant_scope_ok, inventory.explanatory_second_variant]
    labels = [START_LOSS_EXCLUSION, additional_variants.UNRESOLVED_EXCLUSION, NOT_MISSENSE_EXCLUSION,
              additional_variants.SECOND_VARIANT_EXCLUSION]
    inventory["scope_exclusion"] = np.select(conditions, labels, default="")
    return inventory
