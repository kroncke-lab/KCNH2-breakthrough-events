#!/usr/bin/env python3
"""Pre-publication leak scanner: reports anything in a release folder that may disclose patient or private information.

Walks a directory tree and reports every place that may disclose patient or private information:

    <path>\t<line>\t<class>\t<masked excerpt>

Line 0 means the finding is about the file itself (type, size or name). Files of a forbidden type are reported as
such; tabular text files (.csv, .tsv) and gzip-compressed files are then also scanned line by line (after
decompression), so an allow rule for the type or size never hides their contents. The scanner never prints
an unmasked match: digits become '#', letters 'x', deny-list terms '█'. Context around a match is
printed with all digits masked and every other match in it masked too (use --context 0 for none).

Exit codes: 0 = clean, 1 = at least one finding, 2 = usage error.

Standard library only (Python 3.8+). Usage:

    python leak_scan.py RELEASE_DIR [--deny-list PRIVATE.txt] [--allow-list leak_allow.txt]
                        [--max-bytes 1048576] [--context 20] [--summary-only] [--ignore-class C1,C2]

Deny-list (private; never publish it): one term per line; blank lines and lines starting with '#'
are skipped. Terms match case-insensitively as whole tokens. A purely numeric term shorter than five
digits (e.g. a site study number) matches only (a) as a complete quoted literal ('123' or "123") on a
line that also mentions an ID word (patient, study_id, record, redcap, family, cohort, japan, ...), or
(b) right after an ID word or a '#' (id N, record #N, #N), so ordinary numbers do not fire.
A line 're:<regex>' adds a raw regular expression.

Allow-list (may be published): one rule per line --
    allow <glob>            the file may have a forbidden type or exceed the size limit
    ignore <class> <glob>   drop findings of <class> in files matching <glob> ('*' = all classes)
Globs match the path relative to RELEASE_DIR with '/' separators (fnmatch; '*' crosses '/').
"""
from __future__ import annotations

import argparse
import fnmatch
import gzip
import os
import re
import sys
from collections import Counter

# ----------------------------------------------------------------------------- configuration
FORBIDDEN_EXT = {
    ".xlsx", ".xls", ".xlsm", ".xlsb", ".ods", ".csv", ".tsv", ".docx", ".doc", ".odt", ".rtf",
    ".pdf", ".tif", ".tiff", ".rdata", ".rda", ".rds", ".sav", ".dta", ".sas7bdat", ".parquet",
    ".feather", ".h5", ".hdf5", ".pkl", ".pickle", ".npy", ".npz", ".db", ".sqlite", ".sqlite3",
    ".pptx", ".ppt", ".key", ".zip", ".gz", ".tgz", ".bz2", ".xz", ".7z", ".tar", ".rar",
    ".msg", ".eml", ".mbox", ".ris", ".enl", ".bib",
}
FORBIDDEN_NAMES = {".ds_store", "thumbs.db", "paths.env", ".env", "settings.local.json",
                   ".rhistory", "claude.md", "agents.md", ".cursorrules"}
FORBIDDEN_DIRS = {".venv", "venv", "site-packages", ".claude", ".idea", ".vscode", ".pytest_cache",
                  ".ipynb_checkpoints", "__pycache__", ".rproj.user", "archive", "results", "node_modules"}
SKIP_DIRS = {".git"}
# Forbidden types whose contents are still scanned (text tables; gzip is scanned after decompression).
SCANNED_FORBIDDEN_EXT = {".csv", ".tsv", ".gz"}
GZIP_MAX_BYTES = 256 * 1024 * 1024
MEDIA_EXT = {".png", ".jpg", ".jpeg", ".gif", ".svg", ".ico", ".woff", ".woff2", ".ttf", ".otf"}

MONTH = r"(?:Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Sept|Oct|Nov|Dec)[a-z]*\.?"
ID_CONTEXT = re.compile(r"redcap|japan|ncvc|sums|shiga|record|study.?id|patient|subject|famil|\bpid\b|mayoid|cohort|\bid\b", re.I)

PATTERNS = [
    # --- site record identifiers (formats seen in the four source files) ---
    ("id_usa_mayo", re.compile(r"(?<![A-Za-z0-9])MAYO[_\-]?\d{1,4}(?![0-9])", re.I), None),
    ("id_italy_milan", re.compile(r"(?<![A-Za-z0-9])MIL[_\-]?\d{1,4}(?![0-9])", re.I), None),
    ("id_france_bichat", re.compile(r"(?<![A-Za-z0-9/.])\d{2,4} ?/ ?[A-Za-z]{1,2} ?[/.] ?[A-Za-z]{1,3}(?![A-Za-z0-9/])"), None),
    ("id_japan_centre", re.compile(r"(?<![A-Za-z])(?:NCVC|SUMS|Shiga[-_ ]?new)['\"]?\s?[,:/_ -]\s?['\"]?\d{1,4}(?![0-9])"
                                   r"|(?<![A-Za-z0-9])\d{1,4}[-_](?:ncvc|sums|shiga[-_]?new)(?![A-Za-z])", re.I), None),
    ("id_japan_redcap", re.compile(r"(?<![\d.\-])\d{3}[-_]\d{2,4}(?![\d.\-])"), "ctx"),
    ("id_cohort_tuple", re.compile(r"\(\s*['\"](?:usa|italy|france|japan|mayo|milan|bichat)['\"]\s*,\s*['\"]"
                                   r"(?!(?:usa|italy|france|japan|mayo|milan|bichat|europe|all)['\"])(?![A-Z]\d{1,4}(?:[A-Z]|\*|del|dup|fs)\S{0,8}['\"])(?!p\.)"
                                   r"[^'\"\n]{1,30}['\"]", re.I), None),
    ("id_cohort_key", re.compile(r"(?i)(?<![A-Za-z])(?:usa|italy|france|japan|mayo|milan|bichat):(?=[^\s'\"]*\d)[A-Za-z0-9_/.\-]{1,24}"), None),
    ("id_literal", re.compile(r"(?:patient_id|study_id|mayoid|record_id|redcap_id|family_id|subject_id|\bpid|\bID)\s*"
                              r"(?:==|=|:|\.eq\(|\.isin\(\[?|\[)\s*['\"][^'\"\n]{1,24}['\"]"), None),
    ("id_family", re.compile(r"(?i)\bfam(?:ily)?[_ ]?(?:id)?\W{0,4}\d{2,5}\b|(?<=:)F\d{2,5}\b"), None),
    ("id_mrn", re.compile(r"(?i)\b(?:MRN|medical record(?: number)?|clinic number|hospital number|NHS number)\b\W{0,6}\d{4,}"), None),
    ("dob_context", re.compile(r"(?i)\b(?:DOB|date of birth|birth ?date|born(?: on)?)\b\W{0,8}\d"), None),
    # --- dates ---
    ("date_iso", re.compile(r"(?<![\d.])(?:19|20)\d{2}([-/.])(?:0?[1-9]|1[0-2])\1(?:0?[1-9]|[12]\d|3[01])(?![\d])"), None),
    ("date_numeric", re.compile(r"(?<![\d./-])(?:0?[1-9]|[12]\d|3[01])([/-])(?:0?[1-9]|[12]\d|3[01])\1(?:(?:19|20)\d{2}|\d{2})(?![\d/-])"
                                r"|(?<![\d./-])(?:0?[1-9]|[12]\d|3[01])\.(?:0?[1-9]|1[0-2])\.(?:19|20)\d{2}(?![\d.])"), None),
    ("date_text", re.compile(r"(?i)\b\d{1,2}[ -]" + MONTH + r",?[ -](?:19|20)\d{2}\b|\b" + MONTH + r" \d{1,2}(?:st|nd|rd|th)?,? (?:19|20)\d{2}\b"), None),
    ("date_compact", re.compile(r"(?<!\d)(?:19|20)\d{2}(?:0[1-9]|1[0-2])(?:0[1-9]|[12]\d|3[01])(?!\d)"), None),
    # --- contact details, paths, secrets, private links ---
    ("email", re.compile(r"[A-Za-z0-9._%+\-]+@[A-Za-z0-9.\-]+\.[A-Za-z]{2,}"), None),
    ("phone", re.compile(r"(?<![\d.])(?:\+\d{1,3}[ .-]?)?\(?\d{3}\)?[ .-]?\d{3}[.-]\d{4}(?![\d.])"
                         r"|\+\d{1,3}(?:[ .-]\d{1,4}){3,6}(?![\d.])"), None),
    ("abs_path", re.compile(r"(?:/Users|/home|/sessions|/private/var/folders|/Volumes|/mnt/user-data)/[^\s'\"`)]+"
                            r"|[A-Za-z]:\\{1,2}Users\\{1,2}[^\\\s'\"`]+"
                            r"|Library/(?:Mobile Documents|CloudStorage)[^\s'\"`]*", re.I), None),
    ("private_url", re.compile(r"https?://[^\s'\"`)]*(?:dropbox\.com|box\.com|drive\.google|docs\.google|sharepoint|onedrive|"
                               r"1drv\.ms|redcap|claude\.ai/(?:chat|code)|chatgpt\.com)[^\s'\"`)]*", re.I), None),
    ("secret", re.compile(r"(?i)(?:api[_-]?key|secret|token|passw(?:or)?d|bearer)\w*['\"]?\s*[:=]\s*['\"][A-Za-z0-9_\-./+]{8,}['\"]"
                          r"|ghp_[A-Za-z0-9]{20,}|github_pat_[A-Za-z0-9_]{20,}|sk-[A-Za-z0-9_\-]{20,}|AKIA[0-9A-Z]{16}"
                          r"|-----BEGIN [A-Z ]*PRIVATE KEY-----"), None),
    ("data_file_ref", re.compile(r"[\w\-. ()\[\]+&,]{0,80}\.(?:xlsx|xlsm|xls|sav|RData|docx?)\b", re.I), None),
]


# ----------------------------------------------------------------------------- masking helpers
def mask_token(s: str) -> str:
    """Token with every digit shown as '#' and every letter as 'x'."""
    return re.sub(r"[A-Za-z]", "x", re.sub(r"\d", "#", s))


def load_deny(path):
    """Returns (plain, numeric_quoted, numeric_after_id_word); any may be None."""
    if not path:
        return None
    plain, short_num, raw = [], [], []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            t = line.strip()
            if not t or t.startswith("#"):
                continue
            if t.startswith("re:"):
                raw.append(t[3:])
            elif t.isdigit() and len(t) < 5:
                short_num.append(re.escape(t))
            else:
                plain.append(re.escape(t))
    parts = []
    if plain:
        plain.sort(key=len, reverse=True)
        parts.append(r"(?<![A-Za-z0-9])(?:" + "|".join(plain) + r")(?![A-Za-z0-9])")
    if raw:
        parts.append("(?:" + "|".join(raw) + ")")
    deny = re.compile("|".join(parts), re.I) if parts else None
    quoted = after = None
    if short_num:
        alt = "|".join(sorted(set(short_num), key=len, reverse=True))
        quoted = re.compile(r"(?<=['\"])(?:" + alt + r")(?=['\"])")
        after = re.compile(r"(?i:\b(?:id|record|patient|study|redcap|family|no\.)[ _:=#-]{0,3}|(?<![A-Za-z0-9&])#)"
                           r"(?:" + alt + r")(?![A-Za-z0-9])")
    return deny, quoted, after


def find_spans(text, deny, use_ctx=True):
    """All (start, end, cls) matches in text. deny = load_deny() result or None."""
    out = []
    ctx_ok = bool(ID_CONTEXT.search(text)) if use_ctx else True
    for cls, rx, need in PATTERNS:
        if need == "ctx" and not ctx_ok:
            continue
        for m in rx.finditer(text):
            if m.end() > m.start():
                out.append((m.start(), m.end(), cls))
    if deny:
        plain, quoted, after = deny
        for rx, need_ctx in ((plain, False), (quoted, True), (after, False)):
            if rx is None or (need_ctx and not ctx_ok):
                continue
            for m in rx.finditer(text):
                if m.end() > m.start():
                    out.append((m.start(), m.end(), "deny_term"))
    return out


def masked_excerpt(text, spans, focus, width):
    """Masked context around one finding."""
    a, b, _ = focus
    lo, hi = (max(0, a - width), min(len(text), b + width)) if width > 0 else (a, b)
    pieces, i = [], lo
    deny_spans = [(s, e) for s, e, c in spans if c == "deny_term"]
    for s, e, c in sorted(spans):
        if e <= i or s >= hi:
            continue
        s2, e2 = max(s, i), min(e, hi)
        pieces.append(re.sub(r"\d", "#", text[i:s2]))
        seg = text[s2:e2]
        pieces.append("█" * len(seg) if any(ds <= s2 < de for ds, de in deny_spans) else mask_token(seg))
        i = e2
    pieces.append(re.sub(r"\d", "#", text[i:hi]))
    ex = "".join(pieces).replace("\t", " ").strip()
    return ("..." if lo > 0 else "") + ex + ("..." if hi < len(text) else "")


# ----------------------------------------------------------------------------- allow-list
def load_allow(path):
    """Allow and ignore rules of an allow-list file."""
    allow, ignore = [], []
    if path:
        with open(path, encoding="utf-8") as fh:
            for line in fh:
                p = line.split("#", 1)[0].split()
                if len(p) == 2 and p[0] == "allow":
                    allow.append(p[1])
                elif len(p) == 3 and p[0] == "ignore":
                    ignore.append((p[1], p[2]))
                elif p:
                    raise SystemExit(f"bad allow-list rule: {line.strip()!r}")
    return allow, ignore


def ignored(rel, cls, allow, ignore):
    """True when an allow-list rule drops this finding."""
    if cls in ("forbidden_type", "large_file", "forbidden_name", "forbidden_dir") and any(fnmatch.fnmatch(rel, g) for g in allow):
        return True
    return any((c == "*" or c == cls) and fnmatch.fnmatch(rel, g) for c, g in ignore)


# ----------------------------------------------------------------------------- scan
def scan(root, deny, allow, ignore, max_bytes, width, drop):
    """Scan every file under root and return the findings that no rule drops."""
    findings = []

    def add(rel, line, cls, ex):
        if cls in drop or ignored(rel, cls, allow, ignore):
            return
        findings.append((rel, line, cls, ex))

    for dirpath, dirnames, filenames in os.walk(root):
        reld = os.path.relpath(dirpath, root).replace(os.sep, "/")
        keep = []
        for d in sorted(dirnames):
            if d in SKIP_DIRS:
                continue
            reldir = (d if reld == "." else reld + "/" + d)
            if d.lower() in FORBIDDEN_DIRS:
                add(reldir + "/", 0, "forbidden_dir", mask_path(reldir + "/", deny))
            keep.append(d)
        dirnames[:] = keep
        for fn in sorted(filenames):
            full = os.path.join(dirpath, fn)
            rel = fn if reld == "." else reld + "/" + fn
            shown = mask_path(rel, deny)
            ext = os.path.splitext(fn)[1].lower()
            try:
                size = os.path.getsize(full)
            except OSError:
                continue
            for s, e, c in find_spans(rel, deny, use_ctx=False):
                if c not in ("date_compact", "data_file_ref"):
                    add(rel, 0, "path_" + c, shown)
            if fn.lower() in FORBIDDEN_NAMES:
                add(rel, 0, "forbidden_name", shown)
            if ext in FORBIDDEN_EXT or fn.lower().endswith(".json.gz"):
                add(rel, 0, "forbidden_type", shown + f" ({ext or 'no ext'})")
                if ext not in SCANNED_FORBIDDEN_EXT:
                    continue
            if size > max_bytes:
                add(rel, 0, "large_file", shown + f" ({size // 1024} KB)")
            if ext in MEDIA_EXT:
                continue
            try:
                with open(full, "rb") as fh:
                    data = fh.read()
            except OSError as exc:
                add(rel, 0, "unreadable", shown + f" ({type(exc).__name__})")
                continue
            if ext == ".gz":
                try:
                    with gzip.open(full, "rb") as fh:
                        data = fh.read(GZIP_MAX_BYTES + 1)
                except (OSError, EOFError) as exc:
                    add(rel, 0, "unreadable", shown + f" ({type(exc).__name__})")
                    continue
                if len(data) > GZIP_MAX_BYTES:
                    add(rel, 0, "large_file", shown + " (decompressed size over the scan limit)")
                    continue
            if b"\0" in data[:8192]:
                add(rel, 0, "binary_unknown", shown)
                continue
            text = data.decode("utf-8", errors="replace")
            for ln, line in enumerate(text.splitlines(), 1):
                spans = find_spans(line, deny)
                if not spans:
                    continue
                seen = set()
                for sp in sorted(spans):
                    key = (sp[2], sp[0])
                    if key in seen:
                        continue
                    seen.add(key)
                    add(rel, ln, sp[2], masked_excerpt(line, spans, sp, width)[:240])
    return findings


def mask_path(rel, deny):
    """File path with deny-list terms and identifiers masked."""
    spans = find_spans(rel, deny, use_ctx=False)
    spans = [s for s in spans if s[2] not in ("data_file_ref",)]
    if not spans:
        return rel
    out, i = [], 0
    for s, e, c in sorted(spans):
        if s < i:
            continue
        out.append(rel[i:s])
        out.append("█" * (e - s) if c == "deny_term" else mask_token(rel[s:e]))
        i = e
    out.append(rel[i:])
    return "".join(out)


def main(argv=None):
    """Scan a release folder and print the findings; exit 1 if there are any."""
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("root")
    ap.add_argument("--deny-list")
    ap.add_argument("--allow-list")
    ap.add_argument("--max-bytes", type=int, default=1_048_576)
    ap.add_argument("--context", type=int, default=20, help="characters of masked context per side (0 = match only)")
    ap.add_argument("--summary-only", action="store_true", help="print counts only, no excerpts")
    ap.add_argument("--ignore-class", default="", help="comma-separated classes to drop")
    a = ap.parse_args(argv)
    if not os.path.isdir(a.root):
        print(f"not a directory: {a.root}", file=sys.stderr)
        return 2
    deny = load_deny(a.deny_list)
    allow, ignore = load_allow(a.allow_list)
    drop = {c for c in a.ignore_class.split(",") if c}
    findings = scan(a.root, deny, allow, ignore, a.max_bytes, a.context, drop)
    if not a.summary_only:
        for rel, ln, cls, ex in findings:
            print(f"{rel}\t{ln}\t{cls}\t{ex}")
    by_cls = Counter(f[2] for f in findings)
    by_file = Counter(f[0] for f in findings)
    print(f"# findings: {len(findings)} in {len(by_file)} files", file=sys.stderr if not a.summary_only else sys.stdout)
    for c, n in sorted(by_cls.items()):
        print(f"#   {c}\t{n}", file=sys.stderr if not a.summary_only else sys.stdout)
    if a.summary_only:
        for f, n in by_file.most_common():
            print(f"#   file\t{n}\t{f}")
    return 1 if findings else 0


if __name__ == "__main__":
    sys.exit(main())
