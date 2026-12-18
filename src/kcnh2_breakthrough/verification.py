"""Checks of a run on the study data against the values of the frozen release (private).

Several build steps check that counts or estimates equal the values of the frozen releases of the real data (for
example the number of carriers and events in a release). Those expected values are data-specific and private: they
live in a YAML file next to the record-level registry, not in code.

* File: ``$KCNH2_VERIFY``, else ``verification.yaml`` in the folder of the active registry file.
* Real run with the file present (the default for the lab): every check runs and stops the build on a mismatch.
* Synthetic mode (``KCNH2_SYNTHETIC=1``): checks are skipped, each with a visible message.
* Real run without the file: checks are skipped with a warning.

Format (``kcnh2-verification/1``)::

    schema: kcnh2-verification/1
    checks:
      v2_11.treated_counts: [526, 62, 426, 49]
"""
from __future__ import annotations

import math
import os
import sys
from pathlib import Path
from typing import Iterable, Optional

from .private_registry import registry_path, synthetic_mode

VERIFY_ENV = "KCNH2_VERIFY"
SCHEMA = "kcnh2-verification/1"
_SKIP = object()
_DOC = {}
_TOLD = set()


class VerificationError(AssertionError):
    """A check failed: the result differs from the frozen release."""


def verification_path() -> Path:
    """Path of the private file of expected values (KCNH2_VERIFY, else beside the registry)."""
    env = os.environ.get(VERIFY_ENV)
    return Path(env).expanduser() if env else registry_path().parent / "verification.yaml"


def _checks() -> Optional[dict]:
    if synthetic_mode():
        return None
    p = verification_path()
    if str(p) not in _DOC:
        if not p.is_file():
            _DOC[str(p)] = None
        else:
            import yaml

            doc = yaml.safe_load(p.read_text(encoding="utf-8"))
            if not isinstance(doc, dict) or doc.get("schema") != SCHEMA or not isinstance(doc.get("checks"), dict):
                raise ValueError(f"{p}: not a {SCHEMA} file")
            _DOC[str(p)] = doc["checks"]
    return _DOC[str(p)]


def _tell(name: str) -> None:
    if name in _TOLD:
        return
    _TOLD.add(name)
    why = ("synthetic mode" if synthetic_mode() else
           f"WARNING: private verification file not found at {verification_path()}")
    print(f"[verification] {name}: skipped ({why})", file=sys.stderr)


def active() -> bool:
    """True when the checks run (real data and the private verification file present)."""
    return _checks() is not None


def expected(name: str):
    """Expected value of check `name`, or _SKIP when checks are not active."""
    checks = _checks()
    if checks is None:
        _tell(name)
        return _SKIP
    if name not in checks:
        raise VerificationError(f"verification value '{name}' missing from {verification_path()}")
    return checks[name]


def _norm(v):
    if isinstance(v, (list, tuple)):
        return [_norm(x) for x in v]
    if hasattr(v, "item") and not isinstance(v, (str, bytes)):
        return v.item()
    return v


def check(name: str, actual, *, abs_tol: Optional[float] = None) -> bool:
    """Compare `actual` with the expected value of `name`. Returns True when checked, False when skipped.
    Sequences compare element by element (tuples equal lists); with abs_tol, numbers compare within it."""
    want = expected(name)
    if want is _SKIP:
        return False
    got = _norm(actual)
    if abs_tol is not None:
        ok = math.isfinite(got) and abs(got - want) < abs_tol
    else:
        ok = got == want
    if not ok:
        raise VerificationError(f"verification '{name}' failed: got {got!r}, expected {want!r}")
    return True


def r_env(names: Iterable[str]) -> dict:
    """Environment for an R step: KCNH2_VERIFY_R="name=value;..." with the expected numbers (empty when skipped)."""
    vals = []
    for name in names:
        want = expected(name)
        if want is not _SKIP:
            vals.append(f"{name}={want!r}")
    return {"KCNH2_VERIFY_R": ";".join(vals)}
