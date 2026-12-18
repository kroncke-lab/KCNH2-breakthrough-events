"""Tables 1, 2 and S1-S3 with their titles and notes, formatted from the aggregate release only.

Descriptive statistics, tests, model estimates and C-indices are read from display_values.json (computed by step
11b); this module only rounds and arranges them. Numbers are rounded half up from their 12-significant-digit value.
Every printed number is logged with its key (numbers_check.md).
"""
from __future__ import annotations

from decimal import Decimal, ROUND_HALF_UP

from kcnh2_breakthrough.figures.aggregates import Aggregates
from kcnh2_breakthrough.figures.numbers import LOG, count_word

SITES = ["france", "italy", "japan", "usa"]
NAME = {"france": "France", "italy": "Italy", "japan": "Japan", "usa": "USA"}
DASH, MINUS, NA = "–", "−", "—"
PP = "10 percentage points"
ABBR = {
    "CI": "CI, confidence interval", "ECG": "ECG, electrocardiogram", "HR": "HR, hazard ratio",
    "IQR": "IQR, interquartile range", "P/LP": "P/LP, pathogenic or likely pathogenic",
    "QTc": "QTc, QT interval corrected for heart rate",
}
FRANCE_NOTE = ("* France’s longitudinal return was symptom-selected; French and pooled event estimates describe this "
               "selected sample, not population risk.")
CONTINUOUS = [("Age at start of follow-up, years, median [IQR]", "entry_age", 1),
              ("QTc, ms, median [IQR]", "qtc_original_ms", 0),
              ("Follow-up, years, median [IQR]", "duration", 1),
              ("Peak tail current loss, %, median [IQR]", "peak_tail_raw", 1)]
# ClinVar labels in table order (group 1 = P/LP), and how the table names them.
CLINVAR_ORDER = [("Pathogenic", 1), ("Likely pathogenic", 1), ("Pathogenic/Likely pathogenic", 1),
                 ("Uncertain significance", 0), ("Conflicting classifications of pathogenicity", 0),
                 ("not provided", 0), ("Not found", 0)]
CLINVAR_LABEL = {"Pathogenic/Likely pathogenic": "Pathogenic/likely pathogenic (ClinVar combined label)",
                 "not provided": "No classification provided", "Not found": "No matching ClinVar record",
                 "Conflicting classifications of pathogenicity": "Conflicting classifications"}


# ------------------------------------------------------------------------------------------- formatting
def fnum(x, nd):
    """Round half up to nd decimals (from the 12-significant-digit value); typographic minus."""
    v = Decimal(f"{float(x):.12g}").quantize(Decimal(1).scaleb(-nd), rounding=ROUND_HALF_UP)
    if v == 0:
        v = abs(v)
    return f"{v:.{nd}f}".replace("-", MINUS)


def fint(n):
    """Integer with thousands separators."""
    return f"{int(n):,}"


def fhr(h, lo, hi):
    """Hazard ratio (95% CI), two decimals."""
    return f"{fnum(h, 2)} ({fnum(lo, 2)}{DASH}{fnum(hi, 2)})"


def fp(p):
    """P value: <0.001; three decimals below 0.1; two decimals from 0.1 (>0.99 at the top)."""
    if p < 0.001:
        return "<0.001"
    if p >= 0.1:
        out = fnum(p, 2)
        return ">0.99" if out == "1.00" else out
    return fnum(p, 3)


def fP(p):
    """P value with its letter, spaced as in the figure legends."""
    s = fp(p)
    return f"P {s[0]} {s[1:]}" if s[0] in "<>" else f"P = {s}"


def fci(x, lo, hi, nd=3):
    """Estimate (lower to upper)."""
    return f"{fnum(x, nd)} ({fnum(lo, nd)} to {fnum(hi, nd)})"


def fmed(q, nd):
    """Median [IQR] from the persisted 25th, 50th and 75th percentiles."""
    q1, q2, q3 = q
    return f"{fnum(q2, nd)} [{fnum(q1, nd)}{DASH}{fnum(q3, nd)}]"


def fev(k, n):
    """Count (percent)."""
    return f"{fint(k)} ({fnum(100 * k / n, 1)})"


def fen(k, n):
    """Events/patients (percent)."""
    return f"{fint(k)}/{fint(n)} ({fnum(100 * k / n, 1)})"


def log(table, where, printed, source, value):
    """Log one printed number of a table and return its text."""
    return LOG.add(table, where, printed, source, value)


# ------------------------------------------------------------------------------------------------ tables
def table1(v, tag="Table 1"):
    """Characteristics of the primary analysis cohort, by site."""
    t = v["tables"]["table1"]
    head = ["", "France*", "Italy", "Japan", "USA", "All sites"]
    keys = SITES + ["total"]
    rows = []

    def add(label, fun, desc):
        cells = []
        for k, h in zip(keys, head[1:]):
            c = t["columns"][k]
            printed, value = fun(c)
            cells.append(log(tag, f"{label} | {h.rstrip('*')}", printed, f"tables.table1.columns.{k}.{desc}", value))
        rows.append(dict(label=label, cells=cells))

    add("Patients, n", lambda c: (fint(c["patients"]), c["patients"]), "patients")
    add("Breakthrough events, events/patients (%)",
        lambda c: (fen(c["events"], c["patients"]), f"{c['events']}/{c['patients']}"), "events, .patients")
    add("Breakthrough events per 100 patient-years",
        lambda c: (fnum(100 * c["events"] / c["person_years"], 2), f"{c['events']} / {c['person_years']:.6f} y"),
        "events, .person_years (100 x events / years)")
    add("Distinct variants, n", lambda c: (fint(c["variants"]), c["variants"]), "variants")
    add("Male sex, n (%)", lambda c: (fev(c["male"], c["patients"]), c["male"]), "male, .patients")
    for label, col, nd in CONTINUOUS:
        add(label, lambda c, col=col, nd=nd: (fmed(c["quartiles"][col], nd),
                                              "q1, median, q3 = " + ", ".join(f"{x:.6g}" for x in c["quartiles"][col])),
            f"quartiles.{col}")
    jp_pr, jp_el, usa_n, pre = t["japan_primary"], t["japan_followed"], t["usa_primary"], t["usa_qtc_on_or_before_start"]
    fol, om, miss_cur = t["followed"], t["omitted"], t["omitted_missing_current"]
    log(tag, "note: treated follow-up / omitted", f"{fint(fol)} / {fint(om)}", "tables.table1.followed, .omitted",
        f"{fol} / {om}")
    log(tag, "note: Japan analysed of treated", f"{jp_pr} of {jp_el}", "tables.table1.japan_primary, .japan_followed",
        f"{jp_pr} / {jp_el}")
    log(tag, "note: Mayo QTc on or before the start of therapy", f"{pre} of {usa_n}",
        "tables.table1.usa_qtc_on_or_before_start, .usa_primary", f"{pre} / {usa_n}")
    for k in ("followed", "omitted", "japan_primary", "japan_followed", "usa_primary", "usa_qtc_on_or_before_start",
              "omitted_missing_current"):
        log(tag, f"note: {k}", fint(t[k]) if k in ("followed", "omitted") else str(t[k]), f"tables.table1.{k}", t[k])
    notes = [
        f"Complete-case subset of {fint(fol)} patients with follow-up during documented beta-blocker therapy; "
        f"{fint(om)} were omitted for missing QTc"
        + ("" if miss_cur == 0 else f" or peak tail current ({miss_cur})") + " (Table S1; Figure S1).",
        "Follow-up runs from the start of documented beta-blocker therapy or, for Mayo Clinic patients treated before "
        "their first Mayo Clinic visit, from that visit, to the first event, a documented stop of therapy or the last "
        "follow-up.",
        FRANCE_NOTE + f" The Japanese column is the {jp_pr} of the {jp_el} Japanese patients followed during therapy "
        "who had a recorded on-treatment QTc (Table S1).",
        "All patients carry a KCNH2 missense variant.",
        "QTc: recorded during beta-blocker therapy, except that at Mayo Clinic the latest dated ECG on or before entry "
        f"was used ({pre} of {usa_n} were recorded on or before the start of therapy; Figure S4). Peak tail "
        "current loss: 0% (normal peak tail current) to 100% (no current). Distinct variants overlap across sites.",
        "; ".join(ABBR[k] for k in ["ECG", "IQR", "QTc"]) + ".",
    ]
    return dict(id="Table 1", title="Characteristics of the primary analysis cohort, by site", header=head,
                rows=rows, notes=notes, numeric_from=1)


def table2(v, tag="Table 2"):
    """Models with and without peak tail current loss: hazard ratios, C-indices and the gain."""
    m1, m2 = v["models"]["primary_base"], v["models"]["primary"]
    dc, lr, t2 = v["discrimination"]["primary"], v["tests"]["primary_lr"], v["tables"]["table2"]

    def cell(c):
        return f"{fhr(c['hr'], c['lower'], c['upper'])}; {fP(c['p'])}"

    def L(where, model, term):
        c = v["models"][model]["coefficients"][term]
        return log(tag, where, cell(c), f"models.{model}.coefficients.{term}: hr, lower, upper, p (Wald)",
                   ", ".join(f"{c[k]:.6g}" for k in ("hr", "lower", "upper", "p")))

    rows = [
        dict(label="Hazard ratio (95% CI); P", cells=["", ""], kind="section"),
        dict(label=f"Peak tail current loss, per {PP}", cells=[NA, L("peak tail current loss, full model", "primary",
             "peak_tail")], indent=1),
        dict(label="QTc, per 10 ms", cells=[L("QTc, sex and QTc model", "primary_base", "qtc_per_10ms"),
                                           L("QTc, full model", "primary", "qtc_per_10ms")], indent=1),
        dict(label="Male sex (vs female)", cells=[L("male sex, sex and QTc model", "primary_base", "sex_numeric"),
                                                 L("male sex, full model", "primary", "sex_numeric")], indent=1),
        dict(label="Discrimination", cells=["", ""], kind="section"),
        dict(label="C-index (apparent)", cells=[
            log(tag, "C-index, sex and QTc", fnum(dc["c_base_apparent"], 3), "discrimination.primary.c_base_apparent",
                dc["c_base_apparent"]),
            log(tag, "C-index, full model", fnum(dc["c_full_apparent"], 3), "discrimination.primary.c_full_apparent",
                dc["c_full_apparent"])], indent=1),
        dict(label="Gain in C-index from peak tail current (95% CI)", cells=[NA, log(
            tag, "C-index gain (95% CI)", fci(dc["delta_c_apparent"], *dc["apparent_gain_ci"]),
            "discrimination.primary.delta_c_apparent, .apparent_gain_ci",
            f"{dc['delta_c_apparent']:.6g}, {dc['apparent_gain_ci'][0]:.6g}, {dc['apparent_gain_ci'][1]:.6g}")],
            indent=1),
    ]
    cb = log(tag, "note: optimism-corrected C, sex and QTc", fnum(dc["c_base_corrected"], 3),
             "discrimination.primary.c_base_corrected", dc["c_base_corrected"])
    cf = log(tag, "note: optimism-corrected C, full model", fnum(dc["c_full_corrected"], 3),
             "discrimination.primary.c_full_corrected", dc["c_full_corrected"])
    cg = log(tag, "note: optimism-corrected gain", fnum(dc["delta_c_corrected"], 3),
             "discrimination.primary.delta_c_corrected", dc["delta_c_corrected"])
    nb = log(tag, "note: bootstrap resamples", fint(dc["attempted"]), "discrimination.primary.attempted (all successful)",
             f"{dc['successful']}/{dc['attempted']}")
    if dc["successful"] != dc["attempted"]:
        raise ValueError("the note states that every bootstrap resample succeeded")
    lrp = log(tag, "note: likelihood-ratio P, adding peak tail current", fP(lr["p"]), "tests.primary_lr.chi2, .p",
              f"chi2 {lr['chi2']:.6g}, p {lr['p']:.6g}")
    ttl_n = log(tag, "title: events/patients", f"{m2['events']}/{m2['n']}", "models.primary.events, .n",
                f"{m2['events']}/{m2['n']}")
    lo_ms, hi_ms = t2["qtc_limits_ms"]
    n_hi = t2["qtc_above_max"]
    if t2["qtc_below_min"]:
        raise ValueError("the note covers values above the upper QTc limit only")
    words = {1: "One value", 2: "Two values", 3: "Three values"}
    clip_txt = (f" {words.get(n_hi, f'{n_hi} values')} above {hi_ms} ms {'was' if n_hi == 1 else 'were'} set to {hi_ms} ms."
                if n_hi else "")
    log(tag, "note: QTc values above the upper limit", str(n_hi), "tables.table2.qtc_above_max", n_hi)
    log(tag, "note: QTc limits", f"{lo_ms}{DASH}{hi_ms}", "tables.table2.qtc_limits_ms", f"{lo_ms}, {hi_ms}")
    log(tag, "note: upper QTc limit", str(hi_ms), "tables.table2.qtc_limits_ms[1]", hi_ms)
    notes = [
        "Cox proportional hazards models with Efron handling of ties; Wald P values; Harrell’s C-index. QTc was "
        f"entered per 10 ms after limiting values to {lo_ms}{DASH}{hi_ms} ms." + clip_txt,
        "C-indices are apparent; the confidence interval of the gain uses "
        f"{nb} bootstrap resamples of variant clusters (patients sharing a variant resampled together). "
        f"Optimism-corrected C-indices: {cb} and {cf} (gain {cg}). Gains are calculated from unrounded C-indices.",
        f"Adding peak tail current loss improved model fit (likelihood-ratio {lrp}). Sensitivity analyses are in "
        "Figure S4.",
        "; ".join(ABBR[k] for k in ["CI", "QTc"]) + ".",
    ]
    return dict(id="Table 2", title=f"Models of breakthrough events with and without peak tail current loss "
                f"({ttl_n} events/patients)", header=["", "Sex and QTc", "Sex, QTc and peak tail current loss"],
                rows=rows, notes=notes, numeric_from=1, emphasis=[1, 6])


def table_s1(v, tag="Table S1"):
    """Patients by event status, and patients not included in the primary analysis."""
    t = v["tables"]["table_s1"]
    n_ev, n_ne, n_na = t["n_event"], t["n_no_event"], t["n_not_included"]
    src = "tables.table_s1"
    rows = [dict(label="Site, n (%)", cells=["", "", log(tag, "P, site", fp(t["p_site"]),
                                                          f"{src}.p_site (chi-square test)", t["p_site"]), ""],
                 kind="section")]
    for c in SITES:
        s = t["site"][c]
        rows.append(dict(label=NAME[c], cells=[
            log(tag, f"{NAME[c]} | Event", fev(s["event"], n_ev), f"{src}.site.{c}.event / .n_event", f"{s['event']}/{n_ev}"),
            log(tag, f"{NAME[c]} | No event", fev(s["no_event"], n_ne), f"{src}.site.{c}.no_event / .n_no_event",
                f"{s['no_event']}/{n_ne}"),
            "",
            log(tag, f"{NAME[c]} | Not included", fev(s["not_included"], n_na), f"{src}.site.{c}.not_included / .n_not_included",
                f"{s['not_included']}/{n_na}")], indent=1))
    m = t["male"]
    rows.append(dict(label="Male sex, n (%)", cells=[
        log(tag, "Male sex | Event", fev(m["event"], n_ev), f"{src}.male.event", f"{m['event']}/{n_ev}"),
        log(tag, "Male sex | No event", fev(m["no_event"], n_ne), f"{src}.male.no_event", f"{m['no_event']}/{n_ne}"),
        log(tag, "Male sex | P", fp(t["p_male"]), f"{src}.p_male (two-sided Fisher exact test)", t["p_male"]),
        log(tag, "Male sex | Not included", fev(m["not_included"], m["not_included_known"]),
            f"{src}.male.not_included / .not_included_known", f"{m['not_included']}/{m['not_included_known']}")]))
    for lab, col, nd in CONTINUOUS:
        c = t["continuous"][col]
        short = lab.split(",")[0]
        if c["not_included"] is None:          # never show a single patient's value
            zt = NA
        else:
            zt = fmed(c["not_included"], nd) + ("" if c["not_included_known"] == n_na else f"; n={c['not_included_known']}")
        rows.append(dict(label=lab, cells=[
            log(tag, f"{short} | Event", fmed(c["event"], nd), f"{src}.continuous.{col}.event",
                ", ".join(f"{x:.6g}" for x in c["event"])),
            log(tag, f"{short} | No event", fmed(c["no_event"], nd), f"{src}.continuous.{col}.no_event",
                ", ".join(f"{x:.6g}" for x in c["no_event"])),
            log(tag, f"{short} | P", fp(c["p"]), f"{src}.continuous.{col}.p (two-sided Mann-Whitney U test)", c["p"]),
            log(tag, f"{short} | Not included", zt, f"{src}.continuous.{col}.not_included (n = {c['not_included_known']})",
                ", ".join(f"{x:.6g}" for x in c["not_included"]) if c["not_included"] else "not shown")]))
    rows.append(dict(label="Breakthrough events, n (%)", cells=[NA, NA, "", log(
        tag, "Breakthrough events | Not included", fev(t["not_included_events"], n_na), f"{src}.not_included_events",
        f"{t['not_included_events']}/{n_na}")]))
    rows.append(dict(label="Not included: QTc not recorded, n", cells=[NA, NA, "", log(
        tag, "Not included: QTc not recorded", fint(t["missing_qtc"]), f"{src}.missing_qtc", t["missing_qtc"])]))
    rows.append(dict(label="Not included: peak tail current not measured, n", cells=[NA, NA, "", log(
        tag, "Not included: peak tail current not measured", fint(t["missing_current"]), f"{src}.missing_current",
        t["missing_current"])]))
    log(tag, "note: Japan missing QTc", str(t["japan_missing_qtc"]), f"{src}.japan_missing_qtc", t["japan_missing_qtc"])
    head = ["", f"Event (n={n_ev})", f"No event (n={n_ne})", "P", f"Not included in primary analysis (n={n_na})"]
    for h, k, key in ((head[1], n_ev, "n_event"), (head[2], n_ne, "n_no_event"), (head[4], n_na, "n_not_included")):
        log(tag, f"column head: {h}", str(k), f"{src}.{key}", k)
    n_primary = n_ev + n_ne
    log(tag, "note: primary patients", fint(n_primary), f"{src}.n_event + .n_no_event", n_primary)
    notes = [
        f"Event and no-event columns describe the {fint(n_primary)} patients in the primary analysis.",
        f"Patients with eligible follow-up were omitted for missing QTc ({t['missing_qtc']}) or peak tail current "
        f"({t['missing_current']}). Most missing QTc values were from Japan ({t['japan_missing_qtc']}). Imputation "
        "analyses are in Figure S4.",
        "P: event versus no event (chi-square test for site, Fisher’s exact test for sex, Mann–Whitney U test "
        "otherwise).",
        "; ".join(ABBR[k] for k in ["IQR", "QTc"]) + ".",
    ]
    return dict(id="Table S1", title="Patients by event status, and patients not included in the primary analysis",
                header=head, rows=rows, notes=notes, numeric_from=1)


def table_s2(v, tag="Table S2"):
    """ClinVar classifications in the primary cohort: events/patients by label and by group."""
    t = v["tables"]["table_s2"]
    classes = t["classes"]
    order = [d for d, _ in CLINVAR_ORDER] + sorted(set(classes) - {d for d, _ in CLINVAR_ORDER})
    rows = []
    for gname, code, subtotal in [("Pathogenic or likely pathogenic (P/LP)", 1, "Subtotal, P/LP"),
                                  ("All other classifications", 0, "Subtotal, all other classifications")]:
        rows.append(dict(label=gname, cells=[""], kind="section"))
        gn = ge = 0
        for desc in order:
            if desc not in classes or classes[desc]["plp"] != code:
                continue
            c = classes[desc]
            gn += c["patients"]
            ge += c["events"]
            lab = CLINVAR_LABEL.get(desc, desc)
            rows.append(dict(label=lab, cells=[log(tag, lab, fen(c["events"], c["patients"]),
                                                   f"tables.table_s2.classes.{desc}.events, .patients",
                                                   f"{c['events']}/{c['patients']}")], indent=1))
        rows.append(dict(label=subtotal, cells=[log(tag, subtotal, fen(ge, gn), "tables.table_s2.classes: sum over the "
                                                     f"group (= fits.{'plp' if code else 'other'})", f"{ge}/{gn}")],
                         kind="subtotal"))
    unclassified = t["unclassified"]
    if unclassified:                       # identity unresolved against the ClinVar snapshot (synthetic data only)
        rows.append(dict(label="Not classified (variant identity unresolved)", cells=[""], kind="section"))
        for desc, c in sorted(unclassified.items()):
            rows.append(dict(label=desc, cells=[log(tag, desc, fen(c["events"], c["patients"]),
                                                    f"tables.table_s2.unclassified.{desc}.events, .patients",
                                                    f"{c['events']}/{c['patients']}")], indent=1))
    benign = ("The other classifications contain no benign or likely benign variants. "
              if not t["benign_or_likely_benign_present"] else "")
    notes = [
        "Counts are patients; carriers sharing a variant are counted separately.",
        f"ClinVar snapshot: {long_date_note(v)}; matched by exact DNA change where possible, otherwise by protein "
        "change. The P/LP subtotal includes all three pathogenic/likely pathogenic labels.",
        f"{benign}Within-group hazard ratios are in Figure S4.",
        ABBR["P/LP"] + ".",
    ]
    ttl = log(tag, "title: events/patients", f"{t['events']}/{t['patients']}", "tables.table_s2.events, .patients",
              f"{t['events']}/{t['patients']}")
    return dict(id="Table S2", title=f"ClinVar classifications in the primary analysis cohort ({ttl} events/patients)",
                header=["ClinVar classification", "Events/patients (%)"], rows=rows, notes=notes, numeric_from=1)


def long_date_note(v):
    """The ClinVar snapshot date as printed (logged)."""
    from kcnh2_breakthrough.figures.numbers import long_date
    d = v["definitions"]["clinvar_snapshot_date"]
    return log("Table S2", "note: ClinVar snapshot date", long_date(d), "definitions.clinvar_snapshot_date", d)


def table_s3(v, tag="Table S3"):
    """Discrimination at held-out sites (models fitted to the other three sites)."""
    t = v["tables"]["table_s3"]
    src = "tables.table_s3"
    rows = []
    for c in SITES + ["pooled within-site"]:
        r = t["rows"][c]
        pooled = c.startswith("pooled")
        lab = "All sites" if pooled else NAME[c] + ("*" if c == "france" else "")
        gain = fci(r["gain"], r["gain_lo"], r["gain_hi"]) if pooled else fnum(r["gain"], 3)
        cells = [log(tag, f"{lab} | events/patients", f"{r['events']}/{r['n']}", f"{src}.rows.{c}.events, .n",
                     f"{r['events']}/{r['n']}"),
                 log(tag, f"{lab} | C sex and QTc", fnum(r["c_base"], 3), f"{src}.rows.{c}.c_base", r["c_base"]),
                 log(tag, f"{lab} | C with peak tail", fnum(r["c_current"], 3), f"{src}.rows.{c}.c_current", r["c_current"]),
                 log(tag, f"{lab} | gain", gain, f"{src}.rows.{c}.gain" + (", .gain_lo, .gain_hi (fixed-model CI)" if pooled else ""),
                     f"{r['gain']:.6g}" + (f", {r['gain_lo']:.6g}, {r['gain_hi']:.6g}" if pooled else ""))]
        rows.append(dict(label=lab, cells=cells, kind="subtotal" if pooled else "row"))
    nb = log(tag, "note: resamples", fint(t["fixed_draws"]), f"{src}.fixed_draws", t["fixed_draws"])
    rlo, rhi = t["refit_ci"]
    refit = log(tag, "note: refitted-model interval", f"{fnum(rlo, 3)} to {fnum(rhi, 3)}",
                f"{src}.refit_ci ({t['refit_draws_successful']}/{t['refit_draws_attempted']} draws)", f"{rlo:.6g}, {rhi:.6g}")
    notes = [
        "Each site was held out in turn: Cox models were fitted to the other three sites, and Harrell’s C-index "
        f"was computed in the held-out site. All sites: patient pairs within the same site; 95% CI from {nb} "
        "variant-cluster resamples of held-out patients with the fitted models held fixed; refitting the models in each "
        f"resample gives {refit}. Gains are calculated from unrounded C-indices.",
        "* France returned records biased toward symptomatic patients.",
        "; ".join(ABBR[k] for k in ["CI", "QTc"]) + ".",
    ]
    return dict(id="Table S3", title="Discrimination at held-out sites",
                header=["Held-out site", "Events/patients", "C-index: sex and QTc",
                        "C-index: sex, QTc and peak tail current loss", "Gain in C-index"],
                rows=rows, notes=notes, numeric_from=1)


def render(A: Aggregates) -> list:
    """All tables, in article order."""
    v = A.values
    return [table1(v), table2(v), table_s1(v), table_s2(v), table_s3(v)]


__all__ = ["render", "count_word"]
