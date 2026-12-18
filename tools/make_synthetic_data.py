#!/usr/bin/env python3
"""Make a synthetic input tree for the KCNH2 breakthrough-event pipeline (public; no patient data).

Every value is drawn from the distributions written in this file. No real record is read, resampled, shuffled or
perturbed. Real files are used for one thing only: in --features real mode, the variant-level feature table is
copied as published (no patient data).

The site files keep the private layouts (sheets, headers, cell types and the coding quirks the parsers rely on) under
neutral file names, so the unchanged pipeline runs on them in synthetic mode (KCNH2_SYNTHETIC=1).

Usage:
    python tools/make_synthetic_data.py --out WORKDIR [--seed 20261203] [--features synthetic|real]
        [--real-features DIR] [--reference FILE]
WORKDIR must be empty or a previous synthetic tree; the generator refuses to write into a tree with real data.

Planted quirks (each listed in the synthetic registry, so the documented correction code runs):
    USA: one invalid-day ECG date and one year-range treatment date; one KCNQ1 truncating second variant;
         one v2.4 second-gene exclusion.
    Japan: three duplicate rows, one KCNQ1-only row, one on-BB QTc typed in the baseline column, one documented
           beta-blocker stop; text markers in QTc and follow-up cells; second-return edits to clinical cells only.
    France: one text start age, one start taken from a second beta-blocker, one start imputed at diagnosis, and
            invented variant-identity answers (rich text with struck-through originals; registry tables
            FRANCE_IDENTITY_ANSWER and FRANCE_IDENTITY_UNRESOLVED): one answer that leaves the identity unresolved and
            three that resolve it; two answered carriers in the longitudinal return, three registry-only records.

Writes under --out:
    data/raw/events/...                   site files (neutral names; see config/inputs.synthetic.yaml)
    data/raw/features/...                 variant features (synthetic or copied)
    config/inputs.synthetic.yaml          input configuration of the synthetic tree (paths and SHA-256 pins)
    tests/fixtures/registry.synthetic.yaml  invented record-level registry for the planted quirks
    data/synthetic/truth.csv              latent per-carrier truth (checks that the pipeline recovers the signal)
    data/synthetic/SYNTHETIC_RECEIPT.json seed, generator hash and SHA-256 of every file written
"""
from __future__ import annotations

import argparse
import gzip
import sys
import hashlib
import json
import shutil
from datetime import date, timedelta
from pathlib import Path

import numpy as np
import pandas as pd

GENERATOR_VERSION = "0.2.0"
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "src"))

# Neutral file names of the synthetic site files (input key -> path relative to the tree root)
FILES = dict(
    mayo_workbook="data/raw/events/usa_site_workbook.xlsx",
    mayo_workbook_probands="data/raw/events/usa_site_workbook_probands.xlsx",
    milan_workbook="data/raw/events/italy_site_workbook.xlsx",
    japan_return_march="data/raw/events/japan_return_first.xlsx",
    japan_return_november="data/raw/events/japan_return_second.xlsx",
    japan_receipt="data/raw/events/japan_source_receipt.json",
    bichat_events="data/raw/events/france_events_return.xlsx",
    bichat_full_original="data/raw/events/france_full_cohort/france_registry_original.xlsx",
    bichat_full_revised="data/raw/events/france_full_cohort/france_registry_revised.xlsx",
    bichat_variant_questions="data/raw/events/france_full_cohort/france_variant_answers.xlsx",
    bichat_reformatted="data/raw/events/france_return_reformatted.xlsx",
    bichat_receipt="data/raw/events/france_full_cohort/source_receipt.json",
    legacy_combined_fr_it="data/raw/events/legacy_combined_fr_it.csv",
    clinvar_snapshot="data/raw/features/clinvar_kcnh2_synthetic.json.gz",
    alphamissense="data/raw/features/Q12809.alpha.missense.txt",
)
GENERATED = dict(  # written by pipeline steps in the synthetic tree
    france_processed="data/raw/events/processed/france_kcnh2_breakthrough_20260417.csv",
    japan_processed_march="data/raw/events/processed/japan_kcnh2_breakthrough_20260331.csv",
    usa_processed="data/raw/events/processed/usa_mayo_kcnh2_breakthrough_20260127.csv",
    japan_processed_november="data/raw/events/processed/japan_kcnh2_breakthrough_20261130.csv",
    survival_merged="results/survival_analysis_v2.2_ontx_qtc_onbb/merged_survival_data_cleaned.csv",
    merged_covariates="data/raw/features/merged_covariates.csv",
)
NOT_GENERATED = dict(japan_overlay_legacy="data/raw/events/legacy_japan_overlay.csv")  # step 00f is not run on synthetic data

# ----------------------------------------------------------------------------------------------
# Written-down generating model (all parameters are round numbers, chosen by hand)
# ----------------------------------------------------------------------------------------------
MODEL = dict(
    # Cox model used to draw event times: rate = BASE_RATE * exp(lp), lp centred at typical values.
    base_rate_per_year=0.010,
    log_hr_peak_tail_per_10pct=np.log(1.60),   # built-in signal: hazard rises with current loss
    log_hr_qtc_per_10ms=np.log(1.09),
    log_hr_male=np.log(0.70),
    centre_peak_tail_per_10pct=7.0, centre_qtc_ms=480.0,
    truncating_peak_tail_per_10pct=8.0,        # no assay for truncating variants; treated as severe
    # Covariates
    qtc_onbb_ms="455 + 8 * peak_tail_raw + Normal(0, 35), clipped 380-650, rounded to 1 ms",
    qtc_pre_ms="qtc_onbb + Normal(10, 20), clipped 380-680",
    age_bb_start_years="Gamma(shape 1.6, scale 13), clipped 0.1-75",
    followup_years="Gamma(shape 1.5, scale 6), clipped 0.3-40",
    male_fraction=dict(usa=0.41, italy=0.53, japan=0.45, france=0.30),
)
SITE_ROWS = dict(usa=275, italy=164, japan=dict(NCVC=331, **{"Shiga-new": 165}, SUMS=92), france_registry=517,
                 france_return=78)
REGIONS = [  # (first, last, Beta a, Beta b) for latent dysfunction d in [0, 1]; peak_tail_raw = 4 d
    (1, 135, 1.2, 1.2),      # PAS / N-terminus
    (136, 397, 0.7, 2.0),    # proximal N-linker
    (398, 544, 1.0, 1.3),    # voltage sensor
    (545, 670, 2.2, 0.9),    # pore (S5-pore-S6)
    (671, 870, 1.1, 1.2),    # C-linker / CNBHD
    (871, 1159, 0.6, 2.2),   # distal C-terminus
]
AA3 = dict(A="Ala", R="Arg", N="Asn", D="Asp", C="Cys", Q="Gln", E="Glu", G="Gly", H="His", I="Ile",
           L="Leu", K="Lys", M="Met", F="Phe", P="Pro", S="Ser", T="Thr", W="Trp", Y="Tyr", V="Val")
AAS = sorted(AA3)
NT = "ACGT"


def sha(path: Path) -> str:
    """SHA-256 of a file."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_reference(path: Path) -> str:
    """KCNH2 reference protein sequence from the AlphaMissense file or a one-line sequence file."""
    if path.suffix == ".txt" and path.name.startswith("Q12809.alpha"):
        am = pd.read_csv(path, sep="\t", usecols=["protein_variant"])
        pv = am.protein_variant.str.extract(r"^([A-Z])(\d+)[A-Z]$").dropna().drop_duplicates()
        ref = {int(p): a for a, p in zip(pv[0], pv[1])}
        return "".join(ref[i] for i in range(1, max(ref) + 1))
    return [l.strip() for l in path.read_text().splitlines() if l.strip() and not l.startswith("#")][0]


# ----------------------------------------------------------------------------------------------
# Variant features
# ----------------------------------------------------------------------------------------------
def variant_table(rng, seq):
    """Every possible missense variant of KCNH2 with invented assay values, annotations and a latent dysfunction score.
    """
    rows = []
    for pos, ref in enumerate(seq, start=1):
        a, b = next((a, b) for lo, hi, a, b in REGIONS if lo <= pos <= hi)
        for alt in AAS:
            if alt != ref:
                rows.append((pos, ref, alt, a, b))
    v = pd.DataFrame(rows, columns=["pos", "ref", "alt", "a", "b"])
    v["var"] = v.ref + v.pos.astype(str) + v.alt
    v["d"] = rng.beta(v.a, v.b)
    n = len(v)
    # cDNA label, fixed per variant (codon start 3*pos-2; one base changed)
    k = rng.integers(0, 3, n)
    ref_nt = rng.choice(list(NT), n)
    alt_nt = np.array([rng.choice([x for x in NT if x != r]) for r in ref_nt])
    v["cdna"] = "c." + (3 * v.pos - 2 + k).astype(str) + ref_nt + ">" + alt_nt
    # Assay coverage: peak tail measured for ~1,000 variants (enriched for dysfunction), trafficking for ~80%
    p_meas = 0.02 + 0.08 * v.d
    v["peak_measured"] = rng.random(n) < p_meas
    v["peak_tail_raw"] = np.where(v.peak_measured, np.round(4 * np.clip(v.d + rng.normal(0, .05, n), 0, 1), 4), np.nan)
    traff = np.clip(4.4 * v.d - 0.3 + rng.normal(0, .6, n), 0, 4)
    v["traff_score"] = np.where(rng.random(n) < .80, np.round(traff, 4), np.nan)
    v["score_SE"] = np.where(v.traff_score.notna(), np.round(rng.gamma(2, 5, n), 3), np.nan)
    v["am_pathogenicity"] = np.round(np.clip(1 / (1 + np.exp(-(4 * (v.d - .4) + rng.normal(0, .8, n)))), .02, .999), 4)
    pen = np.clip(0.05 + 0.25 * v.d ** 1.5 + rng.normal(0, .02, n), .02, .95)
    v["LQT2_penetrance_adj"] = np.where(rng.random(n) < .32, np.round(pen, 5), np.nan)
    v["gnomad.v4"] = np.where(rng.random(n) < .05, rng.geometric(.3, n).astype(float), np.nan)
    has_cv = rng.random(n) < .06
    plp = (v.d > .55) & (rng.random(n) < .7)
    desc = np.where(plp, rng.choice(["Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"], n),
                    rng.choice(["Uncertain significance", "Uncertain significance", "not provided",
                                "Conflicting classifications of pathogenicity", "Likely benign"], n))
    v["clinvar.description"] = np.where(has_cv, desc, None)
    v["clinvar"] = np.where(has_cv & pd.Series(desc).str.contains("athogenic").to_numpy()
                            & ~pd.Series(desc).str.startswith("Conflicting").to_numpy(), 1.0,
                            np.where(has_cv & (rng.random(n) < .2), 0.0, np.nan))
    return v


def write_features(v, root: Path, rng, mode: str, real_dir: Path | None):
    """Write the variant-level source files (or copy real ones in 'real' mode)."""
    f = root / "data/raw/features"
    f.mkdir(parents=True, exist_ok=True)
    if mode == "real":
        for name, dest in [("merged_covariates.csv", "merged_covariates.csv"), ("Q12809.alpha.missense.txt", "Q12809.alpha.missense.txt"),
                           ("clinvar_snapshot.json.gz", Path(FILES["clinvar_snapshot"]).name)]:
            shutil.copy2(real_dir / name, f / dest)
        return
    # The merged feature table is not written here: step 00a builds it from the source files below, as for the study.
    g = v[v["gnomad.v4"].notna()]
    pd.DataFrame({"var": g["var"], "gnomad.v4": g["gnomad.v4"]}).to_csv(f / "gnomAD_v4.1.0_(non-UKB)_simple.csv", index=False)
    cv = v[v["clinvar.description"].notna()]
    pd.DataFrame({"var": cv["var"], "clinvar": cv["clinvar"], "clinvar.description": cv["clinvar.description"]}).to_csv(
        f / "clinvar_result_kcnh2_20240222.csv", index=False)
    am = pd.DataFrame(dict(uniprot_id="Q12809", protein_variant=v["var"], am_pathogenicity=v.am_pathogenicity,
                           am_class=np.select([v.am_pathogenicity > .564, v.am_pathogenicity < .34],
                                              ["pathogenic", "benign"], "ambiguous")))
    am.to_csv(f / "Q12809.alpha.missense.txt", sep="\t", index=False)
    # ClinVar snapshot with the same keys as the frozen NCBI snapshot
    recs = {}
    for i, r in v[v["clinvar.description"].notna()].reset_index(drop=True).iterrows():
        recs[str(900000 + i)] = dict(
            uid=str(900000 + i), accession_version=f"SCV-SYNTHETIC{i:06d}.1",
            title=f"NM_000238.4(KCNH2):{r.cdna} (p.{AA3[r.ref]}{r.pos}{AA3[r.alt]})",
            germline_classification=dict(description=r["clinvar.description"], review_status="synthetic record",
                                         trait_set=[dict(trait_name="Long QT syndrome 2")]))
    snap = dict(retrieved_utc="2026-01-01T00:00:00+00:00", query="SYNTHETIC", source="make_synthetic_data.py",
                count=len(recs), records=recs)
    with open(f / Path(FILES["clinvar_snapshot"]).name, "wb") as raw, \
            gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as h:   # mtime=0: identical bytes per seed
        h.write(json.dumps(snap).encode("utf-8"))
    # Source assay files used only by src/kcnh2_breakthrough/ingest/merge_covariates.py (percent of wild type)
    pt = v[v.peak_measured]
    pct = np.round(100 - 25 * pt.peak_tail_raw, 3)
    # Four assay files in the merge's order of preference; the last 10 % of measured variants go to the third and
    # fourth files (fractions of wild type, and % WT with three-letter protein labels).
    n3, n4 = int(len(pt) * .90), int(len(pt) * .95)
    third, fourth = pt.index[n3:n4], pt.index[n4:]
    pd.DataFrame({"var": pt.loc[third, "var"], "peak_tail": np.round(pct.loc[third] / 100, 4)}).to_csv(
        f / "gnomAD variants_200123.csv", index=False)
    to_xlsx(f / "215_KCNH2_variants.xlsx", {"Sheet1": pd.DataFrame({"unique missense indel": protein_3(pt.loc[fourth]),
                                                                    "% WT": pct.loc[fourth]})})
    normalize_xlsx(f / "215_KCNH2_variants.xlsx")
    pt = pt.loc[pt.index[:n3]]
    first = pt.index[: int(len(pt) * .55)]
    p533 = pd.DataFrame({"533 variants": [f"variant {i + 1}" for i in range(len(first))], "var": pt.loc[first, "var"],
                         "peak_tail": pct.loc[first]})
    for j in range(3, 9):
        p533[f"Unnamed: {j}"] = np.nan
    p533.to_csv(f / "533variants_CD.csv", index=False)
    rest = pt.index[int(len(pt) * .55):]
    pd.DataFrame({"var": pt.loc[rest, "var"], "peak_tail": np.round(pct.loc[rest] / 100, 4)}).to_csv(
        f / "peak_tail_50mV.csv", index=False)
    tr = v[v.traff_score.notna()]
    pd.DataFrame({"score": np.round(130 - 32 * tr.traff_score, 2), "score_SE": tr.score_SE, "var": tr["var"],
                  "type": "missense"}).to_csv(f / "trafficking-whole-enchilada-clean-raw_2.csv", index=False)
    pe = v[v.LQT2_penetrance_adj.notna()]
    pd.DataFrame({"var": pe["var"], "gnomad.v4": pe["gnomad.v4"].fillna(0), "p_mean_w": np.round(pe.LQT2_penetrance_adj * 3.5, 4),
                  "LQT2_penetrance_adj": pe.LQT2_penetrance_adj, "prior_mean": np.round(pe.LQT2_penetrance_adj * .98, 5),
                  "alpha_revised": np.round(pe.LQT2_penetrance_adj * 10, 4),
                  "beta_revised": np.round(10 - pe.LQT2_penetrance_adj * 10, 4)}).to_csv(
        f / "LQT2_Penetrance_Revised.csv", index=False)


# ----------------------------------------------------------------------------------------------
# Carriers (latent truth)
# ----------------------------------------------------------------------------------------------
def family_variants(rng, n, pool, mean_family=2.0):
    """Assign variants by family: family size 1 + Geometric, one variant per family."""
    out, fam, f = [], [], 0
    while len(out) < n:
        size = min(1 + rng.geometric(1 / mean_family) - 1, n - len(out))
        size = max(size, 1)
        var = pool.sample(1, weights=0.2 + pool.d, random_state=int(rng.integers(1 << 31))).iloc[0]
        out += [var] * size
        fam += [f] * size
        f += 1
    return pd.DataFrame(out).reset_index(drop=True), np.array(fam)


def draw_truth(rng, n, site, pool, truncating_share=0.0):
    """Invented carriers of one site: variants by family, sex, ages, QTc, follow-up and event times from the stated
    model.
    """
    var, fam = family_variants(rng, n, pool)
    t = pd.DataFrame(dict(site=site, family=fam, variant=var["var"].values, pos=var.pos.values,
                          ref=var.ref.values, alt=var.alt.values, cdna=var.cdna.values,
                          peak_tail_raw=var.peak_tail_raw.values))
    t["truncating"] = rng.random(n) < truncating_share
    t["male"] = (rng.random(n) < MODEL["male_fraction"][site]).astype(int)
    # Ages and times sit on a 0.25-year grid: sums and differences are then exact in binary floating point, so
    # Python (lifelines) and R (survival, timefix) see the same ties. See REPRO_PLAN.md, "near-ties".
    q4 = lambda x: np.round(np.asarray(x) * 4) / 4
    t["age_bb"] = q4(np.clip(rng.gamma(1.6, 13, n), .25, 75))
    raw = np.where(t.truncating, 3.6, t.peak_tail_raw)
    t["qtc_onbb"] = np.round(np.clip(455 + 8 * raw + rng.normal(0, 35, n), 380, 650))
    t["qtc_pre"] = np.round(np.clip(t.qtc_onbb + rng.normal(10, 20, n), 380, 680))
    t["followup"] = q4(np.clip(rng.gamma(1.5, 6, n), .5, 40))
    pt = np.where(t.truncating, MODEL["truncating_peak_tail_per_10pct"], t.peak_tail_raw / .4)
    lp = (MODEL["log_hr_peak_tail_per_10pct"] * (pt - MODEL["centre_peak_tail_per_10pct"])
          + MODEL["log_hr_qtc_per_10ms"] * (t.qtc_onbb / 10 - MODEL["centre_qtc_ms"] / 10)
          + MODEL["log_hr_male"] * t.male)
    t["rate"] = MODEL["base_rate_per_year"] * np.exp(lp)
    t["event_time"] = rng.exponential(1 / t.rate)
    et = np.maximum(q4(t.event_time), .25)
    t["event"] = (et < t.followup).astype(int)
    t["time"] = np.where(t.event == 1, et, t.followup)
    return t


def protein_1(t):
    """One-letter protein labels (for example A561V)."""
    return t.ref + t.pos.astype(str) + t.alt


def protein_3(t):
    """Three-letter protein labels (for example p.Ala561Val)."""
    return "p." + t.ref.map(AA3) + t.pos.astype(str) + t.alt.map(AA3)


def to_xlsx(path: Path, sheets: dict, header_rows: dict | None = None):
    """Write data frames as sheets of one workbook."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with pd.ExcelWriter(path, engine="openpyxl") as xw:
        for name, df in sheets.items():
            if header_rows and name in header_rows:      # pre-built grid with its own header rows
                df.to_excel(xw, sheet_name=name, header=False, index=False)
            else:
                df.to_excel(xw, sheet_name=name, index=False)


def normalize_xlsx(path: Path):
    """Rewrite an .xlsx so its bytes depend only on content: fixed zip timestamps and document dates."""
    import re
    import zipfile
    items = []
    with zipfile.ZipFile(path) as z:
        for info in z.infolist():
            data = z.read(info.filename)
            if info.filename == "docProps/core.xml":
                data = re.sub(rb"(<dcterms:(created|modified)[^>]*>)[^<]*(</dcterms:)", rb"\g<1>2026-01-01T00:00:00Z\g<3>", data)
            items.append((info.filename, data))
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        for name, data in items:
            zi = zipfile.ZipInfo(name, date_time=(1980, 1, 1, 0, 0, 0))
            zi.compress_type = zipfile.ZIP_DEFLATED
            z.writestr(zi, data)


def inline_to_shared_strings(path: Path):
    """openpyxl writes text (and rich text) as inline strings; Excel writes a shared-string table, and openpyxl's
    read-only reader only returns rich text from that table. Move every inline string into xl/sharedStrings.xml."""
    import re
    import zipfile
    with zipfile.ZipFile(path) as z:
        parts = {i.filename: z.read(i.filename) for i in z.infolist()}
    table, index = [], {}

    def to_shared(m):
        head, inner = m.group(1).decode(), m.group(2).decode()
        if inner not in index:
            index[inner] = len(table)
            table.append(inner)
        return f'{head} t="s"><v>{index[inner]}</v></c>'.encode()

    for name in [n for n in parts if n.startswith("xl/worksheets/sheet")]:
        parts[name] = re.sub(rb'(<c r="[A-Z]+[0-9]+"(?: s="[0-9]+")?) t="inlineStr"><is>(.*?)</is></c>', to_shared,
                             parts[name], flags=re.S)
    ns = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
    parts["xl/sharedStrings.xml"] = (f'<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n<sst xmlns="{ns}" '
                                     f'count="{len(table)}" uniqueCount="{len(table)}">' +
                                     "".join(f"<si>{t}</si>" for t in table) + "</sst>").encode()
    ct = parts["[Content_Types].xml"].decode()
    if "sharedStrings" not in ct:
        ct = ct.replace("</Types>", '<Override PartName="/xl/sharedStrings.xml" ContentType="application/'
                        'vnd.openxmlformats-officedocument.spreadsheetml.sharedStrings+xml"/></Types>')
        parts["[Content_Types].xml"] = ct.encode()
    rels = parts["xl/_rels/workbook.xml.rels"].decode()
    if "sharedStrings" not in rels:
        rels = rels.replace("</Relationships>", '<Relationship Id="rIdSST" Type="http://schemas.openxmlformats.org/'
                            'officeDocument/2006/relationships/sharedStrings" Target="sharedStrings.xml"/></Relationships>')
        parts["xl/_rels/workbook.xml.rels"] = rels.encode()
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        for name, data in parts.items():
            z.writestr(name, data)


def rand_date(rng, start: date, end: date):
    """Random date between start and end."""
    return start + timedelta(days=int(rng.integers(0, max((end - start).days, 1))))


# ----------------------------------------------------------------------------------------------
# USA (Mayo) workbook
# ----------------------------------------------------------------------------------------------
BB_NAMES_USA = ["Nadolol"] * 45 + ["Atenolol"] * 12 + ["Propranolol"] * 9 + ["Propanolol"] * 8 + ["Metoprolol"] * 3
NON_BB_USA = ["INT", "INT", "INT", "Untreated", "Mexiletine"]
EVENT_TYPES_USA = ["Syncope"] * 5 + ["Seizure"] * 2 + ["ICD shock", "SCA", "TdP", "VF-terminating shock"]


def make_usa(rng, pool, corr):
    """Synthetic USA workbooks in the layout of the site files."""
    n = SITE_ROWS["usa"]
    t = draw_truth(rng, n, "usa", pool)
    ids = [f"MAYO_{9001 + i}" for i in range(n)]
    t["patient_id"] = ids
    rows = []
    used_ages = set()
    cutoff = date(2023, 6, 30)
    for i, r in t.iterrows():
        # Calendar anchor: beta-blocker start 0.5-30 years before the 2023 data cut; birth = start - age
        bb_start = cutoff - timedelta(days=int(rng.uniform(0.5, 30) * 365.25))
        dob = bb_start - timedelta(days=int(r.age_bb * 365.25))
        age_dx = max(0.0, r.age_bb - rng.uniform(0, 2))
        dx = dob + timedelta(days=int(age_dx * 365.25))
        before = rng.random() < .59
        first_visit = bb_start + timedelta(days=int(rng.uniform(30, 900))) if before else \
            bb_start - timedelta(days=int(rng.uniform(0, 200)))
        first_visit = max(first_visit, dx)
        last = min(first_visit + timedelta(days=int(r.followup * 365.25)), cutoff)
        if last <= first_visit:
            last = first_visit + timedelta(days=30)
        on_bb = rng.random() > .14                      # ~14% never on a beta-blocker (E1)
        rec = {"MAYOID": ids[i], "Date of birth": pd.Timestamp(dob), "Sex": "Male" if r.male else "Female"}
        rec["Proband/Family"] = "Proband" if rng.random() < .34 else "Related to an affected family member"
        rec["1st Gene"] = "KCNH2 " if rng.random() < .32 else "KCNH2"
        rec["1st Amino Acid"] = protein_3(t.loc[[i]]).iloc[0]
        for k in ("2nd", "3rd", "4th"):
            rec[f"{k} Gene"], rec[f"{k} Amino Acid"] = None, None
        if rng.random() < .12:
            rec["2nd Gene"] = rng.choice(["KCNE1", "KCNQ1", "SCN5A", "ANK2", "KCNH2"])
            rec["2nd Amino Acid"] = "p.Gly38Ser" if rec["2nd Gene"] == "KCNE1" else "p.Val100Met"
        rec["Date of Diagnosis"] = pd.Timestamp(dx)
        rec["First Date MJA Visit "] = pd.Timestamp(first_visit)
        rec["Last Date Mayo Followup"] = pd.Timestamp(last)
        rec["Treatment before Mayo (Yes/No)"] = "Yes" if before else "No"
        # ECGs: slot availability 100/85/64/48/33/23/15 %
        n_ecg = 1 + int(np.searchsorted(np.cumsum([.15, .21, .16, .15, .10, .08]), rng.random()))
        # First ECG close to the first Mayo visit (within 60 days before to 30 days after); later ECGs spread to last follow-up
        e0 = first_visit + timedelta(days=int(rng.integers(-60, 31)))
        span = max((last - e0).days, 30)
        days = np.concatenate([[0], np.sort(rng.integers(1, span, n_ecg - 1))])
        for j, slot in enumerate(["1st", "2nd", "3rd", "4th", "5th", "6th", "7th"]):
            if j < n_ecg:
                d_ = e0 + timedelta(days=int(days[j]))
                base = r.qtc_onbb if (on_bb and d_ > bb_start) else r.qtc_pre
                rec[f"{slot} QTc"] = int(np.clip(base + rng.normal(0, 12), 360, 700))
                rec[f"{slot} QTc Date"] = pd.Timestamp(d_)
                rec[f"{slot} QTc prolonging meds?"] = "Yes" if rng.random() < .02 else "No"
            else:
                rec[f"{slot} QTc"], rec[f"{slot} QTc Date"], rec[f"{slot} QTc prolonging meds?"] = None, None, None
        # Treatments
        slots = []
        if on_bb:
            if rng.random() < .1 and dx < bb_start:      # never a no-treatment entry on the beta-blocker start date
                slots.append(("INT", dx))
            slots.append((rng.choice(BB_NAMES_USA), bb_start))
            if rng.random() < .45:
                later = bb_start + timedelta(days=int(rng.uniform(100, 3000)))
                slots.append((rng.choice(["Nadolol", "Nadolol + LCSD", "INT", "Untreated", "Propranolol", "Metoprolol"],
                                         p=[.55, .1, .17, .05, .08, .05]), later))
            if rng.random() < .12:
                slots.append((rng.choice(["Nadolol", "ICD", "Mexiletine + Nadolol"]),
                              slots[-1][1] + timedelta(days=int(rng.uniform(100, 2000)))))
        else:
            slots.append((rng.choice(NON_BB_USA), dx))
        names = ["First", "2nd", "3rd", "4th", "5th"]
        for j, nm in enumerate(names):
            if j < len(slots):
                rec[f"{nm} Treatment Start Date"] = pd.Timestamp(slots[j][1])
                rec[f"{nm} Treatment (name)"] = slots[j][0]
            else:
                rec[f"{nm} Treatment Start Date"], rec[f"{nm} Treatment (name)"] = None, None
        # Events: pre-treatment (indication) events for some, then the on-treatment outcome
        ev = []
        if rng.random() < .15:
            ev.append(bb_start - timedelta(days=int(rng.uniform(0, 400))) if rng.random() < .7 else bb_start)
        if on_bb and r.event == 1 and bb_start + timedelta(days=max(1, int(r.time * 365.25))) < last:
            ev.append(bb_start + timedelta(days=max(1, int(r.time * 365.25))))
            if rng.random() < .4:
                ev.append(ev[-1] + timedelta(days=int(rng.uniform(30, 900))))
        ev = sorted(e for e in ev if e <= last)[:18]
        # Ages in days at every dated point must not coincide across carriers: R (survival's timefix) merges
        # near-tied ages that lifelines keeps apart, which breaks the Python-R parity checks on attained age.
        points = ev + [last, first_visit, bb_start] + [d_ for _, d_ in slots]
        while {(p_ - dob).days for p_ in points} & used_ages:
            dob -= timedelta(days=1)
        used_ages |= {(p_ - dob).days for p_ in points}
        rec["Date of birth"] = pd.Timestamp(dob)
        for j in range(18):
            k = ["1st", "2nd", "3rd"][j] if j < 3 else f"{j + 1}th"
            dcol = f"{k} Event Date" + (" " if j == 0 else "")
            tcol = f"{k} Event Type (syncope, seizure, SCA" + (",TdP, VF)" if j == 0 else ")")
            rec[dcol] = pd.Timestamp(ev[j]) if j < len(ev) else None
            rec[tcol] = rng.choice(EVENT_TYPES_USA) if j < len(ev) else None
        rows.append(rec)
    df = pd.DataFrame(rows)
    # Planted quirks with matching synthetic corrections (exact raw text -> ISO date)
    treated = df["First Treatment (name)"].str.contains("olol", case=False, na=False) | \
        df["2nd Treatment (name)"].str.contains("olol", case=False, na=False)
    q = rng.choice(df.index[df["3rd QTc Date"].notna() & treated])
    d0 = df.at[q, "3rd QTc Date"]
    df["3rd QTc Date"] = df["3rd QTc Date"].astype(object)
    raw = f"{d0.month}/32/{str(d0.year)[2:]}"
    df.at[q, "3rd QTc Date"] = raw
    corr["USA_DATE_CORRECTIONS"].append(dict(mayoid=df.at[q, "MAYOID"], column="3rd_qtc_date", raw=raw,
                                             corrected=str(d0.date()), reason="invalid day (synthetic quirk)"))
    q = rng.choice(df.index[df["3rd Treatment Start Date"].notna() & treated]) if (df["3rd Treatment Start Date"].notna() & treated).any() else None
    if q is not None:
        d0 = df.at[q, "3rd Treatment Start Date"]
        df["3rd Treatment Start Date"] = df["3rd Treatment Start Date"].astype(object)
        raw = f"{d0.year}-{d0.year + 2}"
        df.at[q, "3rd Treatment Start Date"] = raw
        corr["USA_DATE_CORRECTIONS"].append(dict(mayoid=df.at[q, "MAYOID"], column="3rd_treatment_start_date", raw=raw,
                                                 corrected=f"{d0.year}-01-01", reason="range; start of range taken (synthetic quirk)"))
    # One carrier with a KCNQ1 truncating second variant (E4) and one KCNQ1-matching label (v2.4 exclusion)
    e4 = df.index[df["2nd Gene"].isna()][0]
    df.at[e4, "2nd Gene"], df.at[e4, "2nd Amino Acid"] = "KCNQ1", "p.Arg190Ter"
    corr["SECOND_GENE_PATHOGENIC"].append(dict(cohort="usa", patient_id=df.at[e4, "MAYOID"],
                                               reason="KCNQ1 p.Arg190Ter (truncating; synthetic)"))
    corr["MAYO_EXCLUDE_V24"].append(dict(mayoid=df.at[e4 + 1, "MAYOID"], reason="pathogenic second-gene variant",
                                         evidence="synthetic planted exclusion"))
    order = ["MAYOID", "Date of birth", "Sex", "Proband/Family"] + [c for c in df.columns if c not in
             ("MAYOID", "Date of birth", "Sex", "Proband/Family")]
    df = df[order]
    return df, t


# ----------------------------------------------------------------------------------------------
# Italy (Milan) workbook
# ----------------------------------------------------------------------------------------------
def make_italy(rng, pool):
    """Synthetic Italian workbook in the layout of the site file."""
    n = SITE_ROWS["italy"]
    t = draw_truth(rng, n, "italy", pool)
    t["patient_id"] = [f"mz{1001 + i}" for i in range(n)]
    rows = []
    for i, r in t.iterrows():
        age_dx = round(max(0.1, r.age_bb - rng.uniform(0, 1.5)), 1)
        hist = rng.random() < .2
        bb = rng.choice(["nadolol", "propranolol", "metoprolol", "bisoprolol"], p=[.77, .19, .02, .02])
        stopped = rng.random() < .07
        stop_age = int(r.age_bb + rng.uniform(1, max(1.5, r.followup))) if stopped else None
        rec = {"ID": f"MZ{1001 + i}", "kcnh2_nucleotide_change": r.cdna.replace("c.", ""),
               "kcnh2_aminoacid_change": protein_1(t.loc[[i]]).iloc[0],
               "Proband/Family Member": "P" if rng.random() < .54 else "F", "Sex": "M" if r.male else "F",
               "Age at diagnosis/yrs": age_dx, "Basal QTc": int(r.qtc_pre),
               "Cardiac Event at any time": int(hist or r.event), "Age at first CE": None, "Type of first CE": None,
               "Age at BB": float(r.age_bb), "Type of BB": bb,
               "Age at BB Stop": stop_age if stopped else "On going", "CE on BB": int(r.event),
               "Age at first CE on BB": r.age_bb + r.time if r.event else None,
               "Type of CE on BB": rng.choice(["Syncope", "Syncope", "ACA"]) if r.event else None,
               "TYPE of BB at CE": bb.capitalize() if r.event else None,
               "QTc at CE": int(r.qtc_onbb + rng.normal(20, 15)) if r.event and rng.random() < .8 else None,
               "QTc on BB": float(r.qtc_onbb) if rng.random() > .012 else None,
               "ICD": int(rng.random() < .14), "Age at ICD": None, "LCSD": int(rng.random() < .1), "Age at LCSD": None,
               "Age at last FU": int(np.ceil(r.age_bb + r.followup))}
        if hist or r.event:
            rec["Age at first CE"] = round(max(0.1, r.age_bb - rng.uniform(0, 3)), 1) if hist else rec["Age at first CE on BB"]
            rec["Type of first CE"] = rng.choice(["Syncope", "Syncope", "Syncope", "ACA"])
        if rec["ICD"]:
            rec["Age at ICD"] = float(int(r.age_bb + rng.uniform(0, 5)))
        if rec["LCSD"]:
            rec["Age at LCSD"] = round(r.age_bb + rng.uniform(0, 5), 1)
        rows.append(rec)
    df = pd.DataFrame(rows)
    ev = df.index[df["QTc at CE"].notna()]
    if len(ev):
        df["QTc at CE"] = df["QTc at CE"].astype(object)
        df.at[ev[0], "QTc at CE"] = "> 520"         # a threshold typed as text in a numeric column
    return df, t


# ----------------------------------------------------------------------------------------------
# Japan workbooks (March and November returns)
# ----------------------------------------------------------------------------------------------
JP_BB = ["Propranolol"] * 30 + ["Nadolol"] * 19 + ["Bisoprolol"] * 18 + ["Atenolol"] * 14 + ["Metoprolol"] * 4 + \
        ["Carvedilol"] * 4 + ["Carteolol　"]
JP_NOTE_REGISTRY_COL = "34-5-1d. β遮断薬　投与開始年齢"


def make_japan(rng, pool, corr):
    """Synthetic Japanese returns in the layout of the site files."""
    centres = SITE_ROWS["japan"]
    n = sum(centres.values())
    t = draw_truth(rng, n, "japan", pool, truncating_share=0.40)
    centre = sum(([c] * k for c, k in centres.items()), [])
    base_id = {"NCVC": 91001, "Shiga-new": 93001, "SUMS": 92001}
    counter = dict.fromkeys(centres, 0)
    rows = []
    for i, r in t.iterrows():
        c = centre[i]
        sid = base_id[c] + counter[c]
        counter[c] += 1
        p1 = f"{r.ref}{r.pos}{r.alt}"
        if r.truncating:
            stop = int(r.pos + rng.integers(20, 120))
            p1 = f"{r.ref}{r.pos}fsX{stop}" if rng.random() < .6 else f"{r.ref}{r.pos}X"
            mut, mut2 = "X", (f"fsX{stop}" if "fs" in p1 else "X")
        else:
            mut, mut2 = r.alt, r.alt
        treated = rng.random() < .49
        shiga = c == "Shiga-new"
        variant = (f"{p1} ({r.cdna.replace('c.', '').replace('>', '')})" if shiga else
                   f"{r.cdna}  p.{p1}" if rng.random() < .8 else f"{r.cdna}   p.{p1}")
        rec = {"REDCap ID": "none" if rng.random() < .08 else f"{int(rng.integers(1, 40))}-{int(rng.integers(100, 999))}",
               "施設Local ＃": None if shiga else int(rng.integers(1, 3000)),
               JP_NOTE_REGISTRY_COL: None,
               "Family": None if shiga else float(rng.integers(1, 2600)),
               "Study_ID": sid, "Family_ID": int(rng.integers(1, 400)) if rng.random() < .29 else None,
               "Center_Study_Name": c, "Variant": variant,
               "Nucleotide": None if shiga else r.cdna, "WT_AA": None if shiga else r.ref,
               "Residue_Number": None if shiga else float(r.pos), "Mutation": None if shiga else mut,
               "Mutation_2": None if shiga else mut2, "Protein": None if shiga else p1,
               "Study_Priority": "Priority 2: Nonsense/Truncating" if r.truncating else "Priority 1: Missense",
               "Clinical_LQTS_Diagnosis": None if shiga else rng.choice(["Yes", "No"], p=[.68, .32]),
               "Proband": rng.choice(["Proband", "Family", "proband", "family"], p=[.4, .32, .15, .13]),
               "Age_at_Diagnosis": int(max(0, r.age_bb - rng.uniform(0, 3))) if rng.random() < .89 else None,
               "Sex_Male_1": float(r.male) if treated or rng.random() < .94 else None,   # missing only if untreated
               "ICD_Placed": int(rng.random() < .1) if rng.random() < .78 else None,
               "QTc_Baseline_Pre_BB": float(r.qtc_pre) if rng.random() < .93 else None,
               "QTc_on_Beta_Blocker": float(r.qtc_onbb) if treated and rng.random() < .3 else None,
               "Beta_Blocker_Name": rng.choice(JP_BB) if treated else (rng.choice(["none", None]) if rng.random() < .3 else None),
               "Age_at_BB_Start": int(r.age_bb) if treated else None,
               "Age_at_1st_Event_Post_BB": None, "Age_at_Last_Follow_up": None,
               "Age_at_Appropriate_ICD_Shock": None, "": None}
        if treated:
            if r.event:
                rec["Age_at_1st_Event_Post_BB"] = float(int(r.age_bb)) + r.time
            rec["Age_at_Last_Follow_up"] = int(np.ceil(r.age_bb + r.followup)) + (1 if r.event else 0)
        else:
            rec["Age_at_Last_Follow_up"] = "―" if rng.random() < .12 else int(r.age_bb + r.followup)
        rows.append(rec)
    df = pd.DataFrame(rows)
    # Text quirks in QTc cells (parsers treat them as missing)
    for txt in ["need to measure", "480/500", "on BB", "very long"]:
        j = rng.choice(df.index[df.QTc_Baseline_Pre_BB.notna()])
        df["QTc_Baseline_Pre_BB"] = df.QTc_Baseline_Pre_BB.astype(object)
        df.at[j, "QTc_Baseline_Pre_BB"] = txt
    # Planted, documented corrections: 3 duplicates (Shiga-new copies of SUMS rows), 1 KCNQ1-only row,
    # 1 on-BB QTc typed in the baseline column, 1 documented beta-blocker stop.
    sums = df.index[df.Center_Study_Name.eq("SUMS")][:3]
    shiga = df.index[df.Center_Study_Name.eq("Shiga-new")][-4:]
    for s, d in zip(sums, shiga[:3]):
        keep = df.loc[d, ["Study_ID", "Center_Study_Name", "REDCap ID"]].copy()
        df.loc[d] = df.loc[s]
        df.loc[d, ["Study_ID", "Center_Study_Name", "REDCap ID"]] = keep.values
        df.at[d, "Variant"] = f"{df.at[s, 'Protein']} ({df.at[s, 'Nucleotide']})"
        for col in ["Nucleotide", "WT_AA", "Residue_Number", "Mutation", "Mutation_2", "Protein", "施設Local ＃", "Family",
                    "Clinical_LQTS_Diagnosis"]:
            df.at[d, col] = None
        corr["JAPAN_DROP_DUPLICATES"].append(dict(center="Shiga-new", study_id=str(df.at[d, "Study_ID"]),
                                                  reason=f"duplicate of SUMS {df.at[s, 'Study_ID']} (synthetic)"))
    x = shiga[3]
    df.at[x, "Variant"] = "KCNQ1 c.1022C>T only"
    corr["JAPAN_EXCLUDE"].append(dict(center="Shiga-new", study_id=str(df.at[x, "Study_ID"]),
                                      reason="site cell note: carries a KCNQ1 variant only"))
    q = df.index[df.Center_Study_Name.eq("Shiga-new") & df.Age_at_BB_Start.notna() & df.QTc_on_Beta_Blocker.isna()][0]
    df.at[q, "QTc_Baseline_Pre_BB"] = "472 on BB"
    corr["JAPAN_QTC_TEXT"].append(dict(center="Shiga-new", study_id=str(df.at[q, "Study_ID"]), column="qtc_baseline",
                                       raw="472 on BB", value=472.0, reason="on-BB QTc typed in the baseline column"))
    s = df.index[df.Center_Study_Name.eq("NCVC") & df.Age_at_BB_Start.notna() & (df.Age_at_BB_Start < 30)][0]
    df.at[s, "Age_at_Last_Follow_up"] = int(df.at[s, "Age_at_BB_Start"]) + 12
    df.at[s, "Age_at_1st_Event_Post_BB"] = None
    corr["JAPAN_BB_STOP_AGE"].append(dict(center="NCVC", study_id=str(df.at[s, "Study_ID"]),
                                          age=float(df.at[s, "Age_at_BB_Start"]) + 5, reason="cell note: stopped BB (synthetic)"))
    for j, note in zip(rng.choice(df.index, 4, replace=False),
                       ["synthetic site note A", "synthetic site note B", "synthetic note", "synthetic site note C"]):
        df.at[j, ""] = note
    march = df.copy()
    # November return: revised clinical cells only (same registry, same genetic fields, same notes)
    nov = df.copy()
    treated = nov.Age_at_BB_Start.notna()
    upd = treated & (rng.random(len(nov)) < .25) & nov.Age_at_Last_Follow_up.map(lambda v: isinstance(v, (int, np.integer)))
    nov.loc[upd, "Age_at_Last_Follow_up"] = nov.loc[upd, "Age_at_Last_Follow_up"].astype(int) + rng.integers(1, 4, upd.sum())
    fill = treated & nov.QTc_on_Beta_Blocker.isna() & (rng.random(len(nov)) < .08) & ~nov.index.isin([q])
    nov.loc[fill, "QTc_on_Beta_Blocker"] = np.round(t.loc[fill, "qtc_onbb"] + rng.normal(0, 10, fill.sum()))
    arrow = nov.index[treated & nov.Beta_Blocker_Name.eq("Propranolol")][:1]
    nov.loc[arrow, "Beta_Blocker_Name"] = "Propranolol→Atenolol"
    shock = nov.index[treated & nov.ICD_Placed.eq(0)][:3]
    for j in shock:
        if pd.notna(nov.at[j, "Age_at_1st_Event_Post_BB"]):
            nov.at[j, "Age_at_Appropriate_ICD_Shock"] = float(nov.at[j, "Age_at_1st_Event_Post_BB"]) + 1
    unk = nov.index[treated & ~nov.index.isin([q, s])][-1]
    nov["Age_at_BB_Start"] = nov.Age_at_BB_Start.astype(object)
    nov.at[unk, "Age_at_BB_Start"] = "unknown"
    reg = nov.Age_at_BB_Start.map(lambda v: float(v) if isinstance(v, (int, float, np.integer, np.floating)) and pd.notna(v) else np.nan)
    differ = rng.choice(reg.index[reg.notna()], 10, replace=False)
    reg.loc[differ] = reg.loc[differ] + rng.choice([-2.0, -1.0, 1.0, 2.0], 10)
    nov[JP_NOTE_REGISTRY_COL] = reg
    march = march.drop(columns=[JP_NOTE_REGISTRY_COL])
    return march, nov, t


JP_INSTRUCTIONS = ["KCNH2 Collaboration Data Request", None, "Please fill in/verify the YELLOW highlighted columns:",
                   "• QTc_on_Beta_Blocker: QTc measurement while on beta-blocker therapy",
                   "• Beta_Blocker_Name: Name of beta-blocker medication",
                   "• Age_at_BB_Start: Age at start of beta-blocker therapy",
                   "• Age_at_1st_Event_Post_BB: Age at first cardiac event after starting beta-blocker",
                   "• Age_at_Last_Follow_up: Age at last follow-up or current age",
                   "• Age_at_Appropriate_ICD_Shock: Age at first appropriate ICD shock", None,
                   "Study Priority Classification:", "• Priority 1: Missense - Single amino acid substitutions (e.g., A1144T)",
                   "• Priority 2: Nonsense/Truncating - Frameshift, deletions, insertions, stop codons", None,
                   "Total records: SYNTHETIC"]


def write_japan(path: Path, df: pd.DataFrame):
    """Write a Japanese return with the site's two header rows."""
    from openpyxl import Workbook
    wb = Workbook()
    ws = wb.active
    ws.title = "KCNH2_Collaboration_Data"
    ws.append([c if c else None for c in df.columns])
    for row in df.itertuples(index=False):
        ws.append([None if (v is None or (isinstance(v, float) and np.isnan(v))) else
                   (v.item() if hasattr(v, "item") else v) for v in row])
    ins = wb.create_sheet("Instructions")
    for line in JP_INSTRUCTIONS:
        ins.append([line])
    path.parent.mkdir(parents=True, exist_ok=True)
    wb.save(path)


# ----------------------------------------------------------------------------------------------
# France: registry (2 header rows), longitudinal return, reformatted return, variant response
# ----------------------------------------------------------------------------------------------
FR_GROUP = {3: "KCNH2 Variant", 9: "Cardiac Events ", 16: "ICD", 19: "Measured QTc", 22: "Medications (all used)"}
FR_SUB = ["Study_ID", "Center_Study Name", "ID", "Nucleotide", "Protein", "Asymtomatic Carrier", "Proband",
          "Age at diagnosis", "Sex", "Age at first event", "Total", "Events per year", "Events on β-blockers",
          "Ventricular Tachycardia", "Syncopal events", "SCD", "Placed", "Age at placement", "Appropriate Shocks",
          "Min", "Max", "baseline"] + ["name", "Age started", "Duration"] * 4
FR_RETURN_COLS = ["cohort", "variant_id", "patient_id", "sex", "age_diagnosis_bblock", "qtc",
                  "age_event_or_followup_bblockers", "had_event_on_bblockers", "duration_bblock_to_event_censoring",
                  "bblocker_name", "bblocker_age_started", "bblocker_duration", "med_2_name", "med_2_name.1",
                  "med_2_age_started", "med_2_duration", "med_2_name.2", "med_2_name.3", "med_3_name",
                  "med_3_age_started", "med_3_duration", "med_4_name", "med_4_age_started", "med_4_duration",
                  "icd_placed", "age_at_icd_placement", "appropriate_shocks", "proband", "asymptomatic_carrier",
                  "ventricular_tachycardia", "syncopal_events", "scd", "total_events", "events_per_year", "qtc_min",
                  "qtc_max", "qtc_baseline", "qtc_after médication", "study_id", "center_study_name",
                  "nucleotide_orig", "protein_orig", "nucleotide_rev", "protein_rev"]
FR_BB = ["nadolol"] * 50 + ["propranolol"] * 17 + ["acebutolol"] * 9 + ["Atenolol"] * 6 + ["bisoprolol"] * 5 + ["Nebivolol"]


def fr_text_cdna(c):
    """cDNA label written as the French site writes it."""
    pos, change = c[2:-3], c[-3:]
    return f"c.{pos} {change}"


def fr_text_protein(r):
    """Protein label written as the French site writes it."""
    return f"p.{AA3[r.ref]} {r.pos} {AA3[r.alt]}"


def make_france(rng, pool, corr):
    """Synthetic French registry, returns and query answers in the layout of the site files."""
    n = SITE_ROWS["france_registry"]
    t = draw_truth(rng, n, "france", pool, truncating_share=0.30)
    ids = [f"{7001 + i}/s/y" for i in range(n)]
    t["patient_id"] = ids
    grid = [[FR_GROUP.get(j) for j in range(34)], FR_SUB]
    returned = set(rng.choice(np.where(~t.truncating)[0], SITE_ROWS["france_return"], replace=False))
    ret_rows, ref_rows = [], []
    for i, r in t.iterrows():
        trunc = bool(r.truncating)
        cd = fr_text_cdna(r.cdna) if not trunc else f"c.{3 * r.pos - 1}_{3 * r.pos}del"
        pr = fr_text_protein(r) if not trunc else f"p.{AA3[r.ref]} {r.pos}fs*{r.pos + 40}"
        in_ret = i in returned
        treated = in_ret or rng.random() < .55
        bb = rng.choice(FR_BB) if treated else rng.choice(["none", "data missing"])
        start = float(int(r.age_bb))
        hist_events = int(rng.random() < .35 or r.event)
        onbb = (int(r.event) if in_ret else rng.choice([0, 0, 1, "data missing", "non available"]))
        row = [None, "BICHAT Hospital, Paris", ids[i], cd, pr, rng.choice(["no", "yes", "data missing"], p=[.6, .25, .15]),
               rng.choice(["yes", "no"], p=[.53, .47]),
               int(max(0, start - rng.uniform(0, 3))) if rng.random() < .85 else rng.choice(["data missing", "birth"]),
               "M" if r.male else "F",
               int(max(0, start - 1)) if hist_events else "non available",
               int(rng.integers(1, 5)) if hist_events else "non available",
               round(float(rng.uniform(.05, .4)), 2) if hist_events else "non available",
               onbb if hist_events or in_ret else "non available",
               int(rng.random() < .2) if hist_events else "non available",
               rng.choice([0, 1, 2, "repetition"]) if hist_events else "non available",
               rng.choice([0, 0, 0, "aborted "]) if hist_events else "non available",
               rng.choice(["no", "yes", "data missing"], p=[.8, .1, .1]), "non available", "non available",
               int(r.qtc_onbb - 30), int(r.qtc_pre + 20), int(r.qtc_pre) if rng.random() < .6 else "data missing",
               bb, start if treated else "data missing", "on going" if treated else "data missing"]
        row += [None] * 9
        if treated and rng.random() < .14:
            row[25:28] = ["Nadolol", float(int(start + rng.uniform(1, 8))), "on going"]
        grid.append(row)
        if in_ret:
            end = start + max(1.0, np.ceil(r.time)) if not r.event else start + max(1.0, float(round(r.time)))
            qafter = int(r.qtc_onbb) if rng.random() < .85 else "data missing"
            rr = dict(cohort="france", variant_id=protein_1(t.loc[[i]]).iloc[0], patient_id=ids[i],
                      sex="M" if r.male else "F", age_diagnosis_bblock=float(int(max(0, start - rng.uniform(0, 3)))),
                      qtc=float(qafter) if qafter != "data missing" else (float(r.qtc_pre) if rng.random() < .5 else None),
                      age_event_or_followup_bblockers=end, had_event_on_bblockers=int(r.event),
                      duration_bblock_to_event_censoring=round(end - start, 1), bblocker_name=bb,
                      bblocker_age_started=start, bblocker_duration=None, med_3_name=None, med_3_age_started=None,
                      med_3_duration=None, med_4_name=None, med_4_age_started=None, med_4_duration=None,
                      icd_placed=None, age_at_icd_placement=None,
                      appropriate_shocks=rng.choice(["non available", "data missing", 0], p=[.85, .1, .05]),
                      proband=row[6], asymptomatic_carrier="no",
                      ventricular_tachycardia=rng.choice([0, 0, 1, "repetition"]),
                      syncopal_events=rng.choice([0, 1, 2, "repetition"]), scd=rng.choice([0, 0, 0, "aborted "]),
                      total_events=float(row[10]) if isinstance(row[10], int) else None, events_per_year=None,
                      qtc_min=float(row[19]), qtc_max=float(row[20]),
                      qtc_baseline=float(row[21]) if isinstance(row[21], int) else None,
                      study_id=None, center_study_name="BICHAT Hospital, Paris", nucleotide_orig=cd,
                      protein_orig=pr, nucleotide_rev=cd, protein_rev=protein_1(t.loc[[i]]).iloc[0])
            rr["qtc_after médication"] = qafter
            m2 = row[25]
            for col in ["med_2_name", "med_2_name.1", "med_2_name.2", "med_2_name.3"]:
                rr[col] = m2
            rr["med_2_age_started"], rr["med_2_duration"] = (row[26], None) if m2 else (None, None)
            ret_rows.append(rr)
    ret = pd.DataFrame(ret_rows)[FR_RETURN_COLS]
    registry = pd.DataFrame(grid)
    # Planted rule-3.3 cases (documented beta-blocker, blank start) with matching corrections
    blank = ret.index[ret.med_2_name.isna()][:3]
    a, b, c = blank
    ret.at[a, "bblocker_age_started"] = None            # start age written as text ('birth') at the site
    ret.at[a, "age_diagnosis_bblock"] = 0.0
    corr["FRANCE_BB_START_AGE"].append(dict(patient_id=ret.at[a, "patient_id"], age=0.0, reason="'Age at BB start' 'birth' (synthetic)"))
    ret.at[b, "bblocker_age_started"] = None            # start = start of another recorded beta-blocker
    start_b = float(ret.at[b, "age_diagnosis_bblock"]) + 1
    for col in ["med_2_name", "med_2_name.1", "med_2_name.2", "med_2_name.3"]:
        ret.at[b, col] = "Nadolol"
    ret.at[b, "med_2_age_started"] = start_b
    ret.at[b, "bblocker_name"] = "atenolol"
    corr["FRANCE_BB_START_OTHER_BB"].append(dict(patient_id=ret.at[b, "patient_id"], age=start_b,
                                                 reason="atenolol start blank; nadolol (second drug) start (synthetic)"))
    ret.at[c, "bblocker_age_started"] = None            # no start anywhere -> diagnosis age (imputed)
    corr["FRANCE_BB_START_AT_DIAGNOSIS"].append(dict(patient_id=ret.at[c, "patient_id"],
                                                     reason="nadolol, no beta-blocker start recorded (synthetic)"))
    for k in (a, b, c):
        s0 = ret.at[k, "age_diagnosis_bblock"] if k != b else start_b
        if ret.at[k, "age_event_or_followup_bblockers"] <= s0:
            ret.at[k, "age_event_or_followup_bblockers"] = s0 + 3
    # Reformatted return (one sheet, 18 columns)
    refm = pd.DataFrame({"Patient ID": ret.patient_id, "Location": "BICHAT Hospital, Paris",
                         "Variant Protein ID": ret.protein_orig, "cDNA ID": ret.nucleotide_orig,
                         "Age at Diagnosis": ret.age_diagnosis_bblock, "Age at BB start": ret.bblocker_age_started,
                         "Age at Last Follow-up": ret.age_event_or_followup_bblockers.where(ret.had_event_on_bblockers.eq(0)),
                         "Duration of BB (years)": ret.duration_bblock_to_event_censoring,
                         "Post-BB Event Occurred": ret.had_event_on_bblockers,
                         "Age at Event (post-BB)": ret.age_event_or_followup_bblockers.where(ret.had_event_on_bblockers.eq(1)),
                         "BB ID": ret.bblocker_name, "QT Interval": ret.qtc_baseline, "Sex": ret.sex,
                         "Number of ICD Shocks Received": np.nan,
                         "QTc on BB": pd.to_numeric(ret["qtc_after médication"], errors="coerce"),
                         "Proband": ret.proband.eq("yes").astype(int), "Variant ID": ret.variant_id,
                         "QTc_was_imputed": False})
    return registry, ret, refm, t


def _text_protein(label):
    return f"p.{AA3[label[0]]} {label[1:-1]} {AA3[label[-1]]}"


def _text_cdna(cdna):
    return fr_text_cdna(cdna) if cdna else None


def invent_identity_answers(v, seed):
    """Invented variant-identity queries and answers (their own random stream, so the rest of the tree does not
    depend on them). Each item: first-reported (protein, cDNA), answered (protein, cDNA), whether the answer resolves
    the identity, whether the records are in the longitudinal return, and the number of records. In the unresolved
    item the first-reported cDNA encodes another protein (`encoded`, a row of v) and the answer keeps the protein with
    a cDNA that does not encode it."""
    g = np.random.default_rng([seed, 7])
    per_pos = v.pos.value_counts()
    cand = sorted(p for p, n in per_pos.items() if n >= 2 and 20 <= p <= v.pos.max() - 20)
    positions = [int(p) for p in g.choice(cand, 8, replace=False)]
    def at(pos, other=None):
        rows = v[v.pos.eq(pos) & (v["var"].ne(other) if other else True)]
        return rows.index[int(g.integers(len(rows)))]
    items = []
    lu, enc, ans = at(positions[0]), at(positions[1]), at(positions[2])
    items.append(dict(first=(v.at[lu, "var"], v.at[enc, "cdna"]), answer=(v.at[lu, "var"], v.at[ans, "cdna"]),
                      resolved=False, longitudinal=True, count=1, encoded=enc))
    a = at(positions[3]); b = at(positions[3], v.at[a, "var"])        # same residue, other substitution
    items.append(dict(first=(v.at[a, "var"], v.at[b, "cdna"]), answer=(v.at[b, "var"], v.at[b, "cdna"]),
                      resolved=True, longitudinal=False, count=1))
    a, b = at(positions[4]), at(positions[5])                          # position typo
    items.append(dict(first=(v.at[a, "var"], v.at[b, "cdna"]), answer=(v.at[b, "var"], v.at[b, "cdna"]),
                      resolved=True, longitudinal=False, count=2))
    a = at(positions[6]); b = at(positions[6], v.at[a, "var"])        # no first-reported cDNA
    items.append(dict(first=(v.at[a, "var"], ""), answer=(v.at[b, "var"], v.at[b, "cdna"]),
                      resolved=True, longitudinal=True, count=1))
    return items


def plant_bichat(ret, registry, rng, answers, corr):
    """Variant-identity answers (`invent_identity_answers`): for each answer, `count` records carry the first-reported
    protein/cDNA. Longitudinal answers are placed on treated carriers of the longitudinal return (with an on-treatment
    QTc); the others on registry-only records. Each answered record is registered (FRANCE_IDENTITY_ANSWER), and the
    unresolved one also as left out before the answer (FRANCE_IDENTITY_UNRESOLVED).
    Returns the rows of the answer workbook: (record, old cDNA text, old protein text, new cDNA, new protein)."""
    used, rows = set(), []
    in_return = set(ret.patient_id)
    reg_ids = registry[2].iloc[2:]
    for item in answers:
        (orig_p, orig_c), (rep_p, rep_c) = item["first"], item["answer"]
        for _ in range(item["count"]):
            if item["longitudinal"]:
                cand = ret.index[ret.bblocker_age_started.notna() & ~ret.patient_id.isin(used)
                                 & pd.to_numeric(ret["qtc_after médication"], errors="coerce").notna()
                                 & ret.med_2_name.isna()]
                k = cand[int(rng.integers(len(cand)))]
                pid = ret.at[k, "patient_id"]
                ret.loc[k, ["variant_id", "protein_rev"]] = [orig_p, orig_p]
                ret.at[k, "protein_orig"] = _text_protein(orig_p)
                ret.at[k, "nucleotide_orig"] = ret.at[k, "nucleotide_rev"] = _text_cdna(orig_c)
            else:
                cand = [x for x in reg_ids if x not in in_return and x not in used]
                pid = cand[int(rng.integers(len(cand)))]
            used.add(pid)
            mask = registry[2].eq(pid)
            registry.loc[mask, [3, 4]] = [_text_cdna(orig_c), _text_protein(orig_p)]
            rows.append((pid, _text_cdna(orig_c) or "", _text_protein(orig_p), rep_c, rep_p))
            corr["FRANCE_IDENTITY_ANSWER"].append(dict(patient_id=pid, answer=f"{rep_p}|{rep_c}", first=f"{orig_p}|{orig_c}",
                                                       resolved=item["resolved"], longitudinal=item["longitudinal"]))
            if not item["resolved"]:
                corr["FRANCE_IDENTITY_UNRESOLVED"].append(dict(patient_id=pid, label=orig_p))
    return rows


def write_france_response(path: Path, rows):
    """Response workbook: patient ID (col C), cDNA (col D), protein (col E) from row 3. The original text is kept
    struck through and the site's answer follows it in the same rich-text cell."""
    from openpyxl import Workbook
    from openpyxl.cell.rich_text import CellRichText, TextBlock
    from openpyxl.cell.text import InlineFont
    wb = Workbook()
    ws = wb.active
    ws.title = "KCNH2 Variant Carrier List"
    ws.append([FR_GROUP.get(j) for j in range(34)])
    ws.append(FR_SUB)
    strike = InlineFont(strike=True)
    for pid, old_cdna, old_protein, new_cdna, new_protein in rows:
        ws.append([None, "BICHAT Hospital, Paris", pid,
                   CellRichText([TextBlock(strike, str(old_cdna) + " "), new_cdna]),
                   CellRichText([TextBlock(strike, str(old_protein) + " "), new_protein])] + [None] * 29)
    path.parent.mkdir(parents=True, exist_ok=True)
    wb.save(path)
    inline_to_shared_strings(path)


def legacy_rows(ret: pd.DataFrame, italy: pd.DataFrame) -> pd.DataFrame:
    """French and Italian rows of the archived combined file, built from the synthetic site files."""
    cols = [c for c in FR_RETURN_COLS if c not in ("med_2_name.1", "med_2_name.2", "med_2_name.3", "qtc_after médication")]
    fr = ret[cols].copy()
    it = pd.DataFrame({"cohort": "italy", "variant_id": italy.kcnh2_aminoacid_change, "patient_id": italy.ID.str.lower(),
                       "sex": italy.Sex, "age_diagnosis_bblock": italy["Age at BB"],
                       "qtc": pd.to_numeric(italy["QTc on BB"], errors="coerce").fillna(italy["Basal QTc"]).round(),
                       "age_event_or_followup_bblockers": np.where(italy["CE on BB"].eq(1), italy["Age at first CE on BB"],
                                                                   italy["Age at last FU"]),
                       "had_event_on_bblockers": italy["CE on BB"], "bblocker_name": italy["TYPE of BB at CE"],
                       "bblocker_age_started": italy["Age at BB"], "icd_placed": italy.ICD.astype(str),
                       "age_at_icd_placement": italy["Age at ICD"], "proband": italy["Proband/Family Member"],
                       "qtc_baseline": italy["Basal QTc"], "nucleotide_orig": italy.kcnh2_nucleotide_change,
                       "protein_orig": italy.kcnh2_aminoacid_change})
    it["duration_bblock_to_event_censoring"] = it.age_event_or_followup_bblockers - it.age_diagnosis_bblock
    out = pd.concat([fr, it], ignore_index=True)
    return out[cols]


# ----------------------------------------------------------------------------------------------
def main():
    """Write the synthetic input tree, its invented registry and its input configuration."""
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--seed", type=int, default=20261203)
    ap.add_argument("--features", choices=["synthetic", "real"], default="synthetic")
    ap.add_argument("--real-features", type=Path, help="Directory with the published variant-level feature files")
    ap.add_argument("--reference", type=Path, default=HERE / "kcnh2_Q12809_reference.txt")
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    root = a.out.resolve()
    marker = root / "data/SYNTHETIC"
    if (root / "data").is_dir() and any((root / "data").iterdir()) and not marker.is_file():
        raise SystemExit(f"{root / 'data'} exists and is not a synthetic tree; refusing to write there")
    if (root / "config/inputs.yaml").is_file():
        raise SystemExit(f"{root} holds a private input configuration; run the generator in a separate work folder")
    ev = root / "data/raw/events"
    ev.mkdir(parents=True, exist_ok=True)
    marker.write_text("synthetic tree written by tools/make_synthetic_data.py\n")
    seq = read_reference(a.reference)
    v = variant_table(rng, seq)
    if a.features == "real":
        real = pd.read_csv(a.real_features / "merged_covariates.csv")
        keys = set(real.loc[real.peak_tail.notna(), "var"].astype(str).str.upper())
        v = v[v["var"].isin(keys)].copy()
        v["peak_tail_raw"] = v["var"].map(real.drop_duplicates("var").set_index("var").peak_tail)
        v["peak_measured"] = True
    pool = v[v.peak_measured & (v.pos > 1)].sample(260, weights=0.2 + v.loc[v.peak_measured & (v.pos > 1), "d"],
                                                   random_state=int(rng.integers(1 << 31)))
    # Corrected labels of the site answers must have assay values (the code reads their features); originals are left as
    # drawn. The unresolved label leaves the genetic scope by rule.
    answers = invent_identity_answers(v, a.seed)
    for item in answers:
        if item["resolved"] and item["answer"][0] != item["first"][0]:
            m = v["var"].eq(item["answer"][0])
            v.loc[m, "peak_measured"] = True
            v.loc[m, "peak_tail_raw"] = np.round(4 * np.clip(v.loc[m, "d"], 0, 1), 4)
            v.loc[m, ["traff_score", "score_SE"]] = np.nan
    # The unresolved label is refitted by the v2.9 sensitivity models as supplied and as the protein its DNA change
    # encodes (looked up in the ClinVar snapshot by cDNA): both need assay values, and the cDNA must name one protein.
    for item in (x for x in answers if not x["resolved"]):
        label, orig_c, enc = item["first"][0], item["first"][1], item["encoded"]
        clash = v.index[v.cdna.eq(orig_c) & (v.index != enc)]
        v.loc[clash, "cdna"] = orig_c[:-1] + ("A" if orig_c[-1] != "A" else "G")
        v.at[enc, "cdna"] = orig_c
        v.loc[enc, ["clinvar.description", "clinvar"]] = ["Conflicting classifications of pathogenicity", np.nan]
        for idx in (enc, v.index[v["var"].eq(label)][0]):
            v.at[idx, "peak_measured"] = True
            v.at[idx, "peak_tail_raw"] = float(np.round(4 * np.clip(v.at[idx, "d"], 0, 1), 4))
    # Cohort variants are well annotated in ClinVar (as in practice): 75% have a record, mostly P/LP when dysfunctional
    if a.features == "synthetic":
        idx = pool.index
        has = rng.random(len(idx)) < .75
        plp = (v.loc[idx, "d"].to_numpy() > .45) & (rng.random(len(idx)) < .8)
        v.loc[idx[has & plp], "clinvar.description"] = "Pathogenic"
        v.loc[idx[has & plp], "clinvar"] = 1.0
        v.loc[idx[has & ~plp], "clinvar.description"] = "Uncertain significance"
        v.loc[idx[has & ~plp], "clinvar"] = np.nan
    write_features(v, root, rng, a.features, a.real_features)
    corr = {k: [] for k in ["USA_DATE_CORRECTIONS", "SECOND_GENE_PATHOGENIC", "MAYO_EXCLUDE_V24", "JAPAN_DROP_DUPLICATES",
                            "JAPAN_EXCLUDE", "JAPAN_QTC_TEXT", "JAPAN_BB_STOP_AGE", "FRANCE_BB_START_AGE",
                            "FRANCE_BB_START_OTHER_BB", "FRANCE_BB_START_AT_DIAGNOSIS", "FRANCE_EXCLUDE",
                            "FRANCE_NOT_CARRIED", "FRANCE_ADD_FROM_WORKBOOK", "FRANCE_BB_STOP_AGE",
                            "FRANCE_IDENTITY_ANSWER", "FRANCE_IDENTITY_UNRESOLVED"]}
    usa, tu = make_usa(rng, pool, corr)
    P = {k: root / rel for k, rel in FILES.items()}
    to_xlsx(P["mayo_workbook_probands"], {"Indel and Missense KCNH2": usa})
    to_xlsx(P["mayo_workbook"], {"Indel and Missense KCNH2": usa.drop(columns=["Proband/Family"])})
    italy, ti = make_italy(rng, pool)
    to_xlsx(P["milan_workbook"], {"Foglio1": italy})
    march, nov, tj = make_japan(rng, pool, corr)
    write_japan(P["japan_return_march"], march)
    write_japan(P["japan_return_november"], nov)
    registry, ret, refm, tf = make_france(rng, pool, corr)
    response_rows = plant_bichat(ret, registry, rng, answers, corr)
    refm["Variant ID"] = ret.variant_id.values
    refm["Variant Protein ID"] = ret.protein_orig.values
    to_xlsx(P["bichat_full_original"],
            {"KCNH2 Variant Carrier List": registry,
             "Data Dictionary": pd.DataFrame([["Field", "Description"], ["(synthetic)", "Layout copy only"]])},
            header_rows={"KCNH2 Variant Carrier List": 2, "Data Dictionary": 0})
    to_xlsx(P["bichat_full_revised"], {"Export Summary": pd.DataFrame({"note": ["synthetic stub (only hashed)"]}),
                                       "Revised List": pd.DataFrame(columns=["ID"]),
                                       "Dictionnary": pd.DataFrame(columns=["Field"])})
    to_xlsx(P["bichat_events"], {"kcnh2_Bichat_bblocker_events (v": ret})
    to_xlsx(P["bichat_reformatted"], {"Sheet1": refm})
    write_france_response(P["bichat_variant_questions"], response_rows)
    for x in sorted((root / "data/raw").rglob("*.xlsx")):
        normalize_xlsx(x)
    P["legacy_combined_fr_it"].parent.mkdir(parents=True, exist_ok=True)
    legacy_rows(ret, italy).to_csv(P["legacy_combined_fr_it"], index=False)
    # Receipts: file, SHA-256 and role only (no record-level notes), explicit synthetic flag
    P["japan_receipt"].write_text(json.dumps(dict(cohort="japan", synthetic=True, workbooks=[
        dict(file=P["japan_return_march"].name, sha256=sha(P["japan_return_march"]), release_role="v2.1-v2.12"),
        dict(file=P["japan_return_november"].name, sha256=sha(P["japan_return_november"]), release_role="v2.13")]),
        indent=2) + "\n")
    fdir = P["bichat_receipt"].parent
    P["bichat_receipt"].write_text(json.dumps(dict(
        synthetic=True, retrieval="generated by tools/make_synthetic_data.py",
        files=[dict(file=p.name, purpose="synthetic", sha256=sha(p)) for p in sorted(fdir.glob("*.xlsx"))]), indent=2) + "\n")
    write_registry(root / "tests/fixtures/registry.synthetic.yaml", corr, a.seed)
    write_inputs_config(root / "config/inputs.synthetic.yaml", root)
    syn = root / "data/synthetic"
    syn.mkdir(parents=True, exist_ok=True)
    truth = pd.concat([tu, ti, tj, tf], ignore_index=True)
    truth.drop(columns=["a", "b"], errors="ignore").to_csv(syn / "truth.csv", index=False)
    files = sorted(p for p in (root / "data").rglob("*") if p.is_file() and p.name != "SYNTHETIC_RECEIPT.json")
    (syn / "SYNTHETIC_RECEIPT.json").write_text(json.dumps(dict(
        synthetic=True, generator="tools/make_synthetic_data.py", generator_version=GENERATOR_VERSION,
        seed=a.seed, features=a.features, model=MODEL,
        files={str(p.relative_to(root)): sha(p) for p in files}), indent=2, default=str, ensure_ascii=False) + "\n")
    print(f"Synthetic tree written to {root} ({len(files)} data files; seed {a.seed}; features {a.features})")


def _q(v):
    return "null" if v is None else json.dumps(v, ensure_ascii=False)


# Label tables of the registry (no record): invented spellings that no site file holds. They are not planted in the
# synthetic site files; the public unit tests read them from the synthetic registry.
LABEL_EXAMPLES = [
    # (table, category, site, label as reported, field, label or key used, reason)
    ("FRANCE_CDNA_TYPO", "label_typo", "france", "V481A", "C.1253T>C", "V418A", "invented typo settled by the cDNA"),
    ("FRANCE_CDNA_TYPO", "label_typo", "france", "L265P", "C.767T>C", "L256P", "invented typo settled by the cDNA"),
    ("USA_POSITION_TYPO", "label_typo", "usa", "leu4012pro", None, "Leu401Pro", "invented impossible position"),
    ("USA_POSITION_TYPO", "label_typo", "usa", "l4012p", None, "L401P", "invented impossible position"),
    ("USA_POSITION_TYPO", "label_typo", "usa", "gly9255ser", None, "Gly925Ser", "invented impossible position"),
    ("USA_POSITION_TYPO", "label_typo", "usa", "g9255s", None, "G925S", "invented impossible position"),
    ("USA_FEATURE_KEY", "label_key", "usa", "Arg27del", None, "R27Del", "invented: three-letter label; feature key R27Del"),
    ("ITALY_FEATURE_KEY", "label_key", "italy", "S62dup", None, "p.Ser62dup", "invented: dup label; feature key p.Ser62dup"),
    ("ITALY_FEATURE_KEY", "label_key", "italy", "V112_V115dupVTGV", None, "p.Val112_Val115dupVTGV",
     "invented: dup label; feature key p.Val112_Val115dupVTGV"),
    ("LABEL_ALIAS", "label_alias", "any", "K757,L760DUP", None, "K757_L760DUP", "invented spelling of one variant"),
    ("LABEL_ALIAS", "label_alias", "any", "K757,INS", None, "K757_L760DUP", "invented spelling of one variant"),
    ("LABEL_ALIAS", "label_alias", "any", "L212PRP", None, "L212P", "invented typing slip in an amino-acid name"),
    ("ASSAY_KEY_FIX", "label_key", "any", "K757L", None, "K757_L760DUP", "invented assay key stored under a wrong key"),
]


def write_registry(path: Path, corr: dict, seed: int):
    """The planted quirks as an invented registry (schema kcnh2-registry/1, synthetic: true)."""
    rows = []

    def add(table, category, site, record, **kw):
        rows.append(dict(row=f"S{len(rows) + 1:03d}", table=table, category=category, site=site, record=str(record), **kw))

    for r in corr["USA_DATE_CORRECTIONS"]:
        add("USA_DATE_CORRECTIONS", "date_fix", "usa", r["mayoid"], field=r["column"], source_value=r["raw"],
            used_value=r["corrected"], reason=r["reason"])
    for t, cat in (("JAPAN_DROP_DUPLICATES", "duplicate_record"), ("JAPAN_EXCLUDE", "exclusion_not_kcnh2")):
        for r in corr[t]:
            add(t, cat, "japan", r["study_id"], centre=r["center"], reason=r["reason"])
    for r in corr["JAPAN_QTC_TEXT"]:
        add("JAPAN_QTC_TEXT", "qtc_text", "japan", r["study_id"], centre=r["center"], field=r["column"],
            source_value=r["raw"], used_value=repr(float(r["value"])), reason=r["reason"])
    for r in corr["FRANCE_BB_START_AGE"]:
        add("FRANCE_BB_START_AGE", "start_age_text", "france", r["patient_id"], used_value=repr(float(r["age"])),
            used_unit="years", reason=r["reason"])
    for r in corr["SECOND_GENE_PATHOGENIC"]:
        add("SECOND_GENE_PATHOGENIC", "exclusion_second_gene", r["cohort"], r["patient_id"], evidence=r["reason"])
    for r in corr["MAYO_EXCLUDE_V24"]:
        cat = "exclusion_label_mismatch" if "matches KCNQ1" in r["reason"] else "exclusion_second_gene"
        add("MAYO_EXCLUDE_V24", cat, "usa", r["mayoid"], reason=r["reason"], evidence=r["evidence"])
    for r in corr["FRANCE_BB_START_OTHER_BB"]:
        add("FRANCE_BB_START_OTHER_BB", "start_inferred", "france", r["patient_id"], used_value=repr(float(r["age"])),
            reason=r["reason"])
    for r in corr["FRANCE_BB_START_AT_DIAGNOSIS"]:
        add("FRANCE_BB_START_AT_DIAGNOSIS", "start_inferred", "france", r["patient_id"], reason=r["reason"])
    for r in corr["JAPAN_BB_STOP_AGE"]:
        add("JAPAN_BB_STOP_AGE", "stop_documented", "japan", r["study_id"], centre=r["center"],
            used_value=repr(float(r["age"])), reason=r["reason"])
    for r in corr["FRANCE_IDENTITY_ANSWER"]:
        add("FRANCE_IDENTITY_ANSWER", "identity_answer", "france", r["patient_id"], source_value=r["answer"],
            used_value=r["first"], code="resolved" if r["resolved"] else "unresolved",
            field="longitudinal" if r["longitudinal"] else "registry", reason="invented answer (synthetic quirk)")
    for r in corr["FRANCE_IDENTITY_UNRESOLVED"]:
        add("FRANCE_IDENTITY_UNRESOLVED", "identity_unresolved", "france", r["patient_id"], source_value=r["label"],
            reason="protein and cDNA disagree (synthetic quirk)")
    for table, category, site, source, field, used, why in LABEL_EXAMPLES:
        rows.append(dict(row=f"S{len(rows) + 1:03d}", table=table, category=category, site=site, record=None,
                         field=field, source_value=source, used_value=used, reason=why))
    fields = ["row", "table", "category", "site", "centre", "record", "field", "source_value", "used_value", "used_unit",
              "code", "reason", "evidence", "decided_in"]
    lines = [f"# Invented record-level registry matching the synthetic data (tools/make_synthetic_data.py, seed {seed}).",
             "# Public: every record is synthetic. Schema kcnh2-registry/1.",
             "schema: kcnh2-registry/1", "synthetic: true", "entries:"]
    for r in rows:
        lines.append(f"  - row: {_q(r['row'])}")
        lines += [f"    {f}: {_q(r.get(f))}" for f in fields[1:]]
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_inputs_config(path: Path, root: Path):
    """Write the input configuration of the synthetic tree with the SHA-256 of every file."""
    lines = ["# Input configuration of the synthetic tree written by tools/make_synthetic_data.py (public; invented data).",
             "schema: kcnh2-inputs/1", "synthetic: true", "inputs:"]
    for key, rel in {**FILES, **GENERATED, **NOT_GENERATED}.items():
        pin = sha(root / rel) if key in FILES and (root / rel).is_file() else None
        role = "raw" if key in FILES else ("generated" if key in GENERATED else "absent")
        lines += [f"  {key}:", f"    path: {_q(rel)}", f"    sha256: {_q(pin)}", f"    role: {role}"]
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
