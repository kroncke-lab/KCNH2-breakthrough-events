"""Input configuration: where each private input file is and which bytes it must have.

Site workbook names and their SHA-256 pins are private and never in code. Code asks for an input by key
(``inputs.path("mayo_workbook")``); the key is looked up in a YAML file:

* ``$KCNH2_INPUTS``, else ``config/inputs.yaml`` in the working tree (private, git-ignored);
* in synthetic mode (``KCNH2_SYNTHETIC=1``), ``config/inputs.synthetic.yaml`` (public, written by
  ``tools/make_synthetic_data.py``).

``config/inputs.example.yaml`` lists every key with its role and origin and placeholder paths.

Format (``kcnh2-inputs/1``)::

    schema: kcnh2-inputs/1
    synthetic: false
    inputs:
      mayo_workbook:
        path: data/raw/events/<file>.xlsx   # relative to the working tree, or absolute
        sha256: <64 hex>                    # optional; checked whenever the input is verified
        role: raw                           # raw | frozen | generated | reference
        origin: one line on where the file comes from
"""
from __future__ import annotations

import hashlib
import os
from pathlib import Path
from typing import Dict, Iterable, Optional

from .private_registry import REPO, SYNTHETIC_ENV, PrivateInputMissing, synthetic_mode

INPUTS_ENV = "KCNH2_INPUTS"
DEFAULT_INPUTS = REPO / "config/inputs.yaml"
SYNTHETIC_INPUTS = REPO / "config/inputs.synthetic.yaml"
EXAMPLE_INPUTS = REPO / "config/inputs.example.yaml"
SCHEMA = "kcnh2-inputs/1"

_CONFIG: Dict[str, dict] = {}
_VERIFIED: Dict[tuple, str] = {}


class InputMismatch(ValueError):
    """An input file's bytes differ from its pinned SHA-256."""


def config_path() -> Path:
    """Path of the active input configuration."""
    env = os.environ.get(INPUTS_ENV)
    if env:
        return Path(env).expanduser()
    return SYNTHETIC_INPUTS if synthetic_mode() else DEFAULT_INPUTS


def config() -> dict:
    """The active input configuration, read once per path."""
    p = config_path()
    key = str(p)
    if key not in _CONFIG:
        if not p.is_file():
            raise PrivateInputMissing(
                f"Input configuration not found at {p}. It is private (copy {EXAMPLE_INPUTS.relative_to(REPO)} and fill "
                f"in the paths). Set {INPUTS_ENV}, or set {SYNTHETIC_ENV}=1 to use the synthetic inputs.")
        import yaml

        doc = yaml.safe_load(p.read_text(encoding="utf-8"))
        if not isinstance(doc, dict) or doc.get("schema") != SCHEMA or not isinstance(doc.get("inputs"), dict):
            raise ValueError(f"{p}: not a {SCHEMA} input configuration")
        if bool(doc.get("synthetic", False)) != synthetic_mode():
            raise ValueError(f"{p}: synthetic flag does not match {SYNTHETIC_ENV}")
        _CONFIG[key] = doc
    return _CONFIG[key]


def entry(key: str) -> dict:
    """Configuration entry of input `key`; stop with a clear message if it is not defined."""
    inputs = config()["inputs"]
    if key not in inputs or not isinstance(inputs[key], dict) or not inputs[key].get("path"):
        raise PrivateInputMissing(f"Input '{key}' is not defined in {config_path()} (see {EXAMPLE_INPUTS.name}).")
    return inputs[key]


def _resolve(rel: str) -> Path:
    p = Path(rel).expanduser()
    return p if p.is_absolute() else REPO / p


def _sha(p: Path) -> str:
    st = p.stat()
    k = (str(p), st.st_size, st.st_mtime_ns)
    if k not in _VERIFIED:
        h = hashlib.sha256()
        with open(p, "rb") as fh:
            for block in iter(lambda: fh.read(1 << 20), b""):
                h.update(block)
        _VERIFIED[k] = h.hexdigest()
    return _VERIFIED[k]


class DeferredInput(type(Path())):
    """Placeholder for an input whose private configuration is absent. It can be named and joined like a path
    (so modules that define input paths at import time still import, e.g. to draw figures from aggregate files),
    but any attempt to open or stat it raises PrivateInputMissing with the configuration message."""

    def __fspath__(self):
        config()   # raises PrivateInputMissing naming the configuration file and the environment variable
        raise PrivateInputMissing(f"Input path {self} is a placeholder")

    def stat(self, *args, **kwargs):
        """Raise PrivateInputMissing: the input configuration is absent."""
        return self.__fspath__()

    def open(self, *args, **kwargs):
        """Raise PrivateInputMissing: the input configuration is absent."""
        return self.__fspath__()


def path(key: str, *, verify: bool = True) -> Path:
    """Path of input `key`. With verify=True the file must exist and match its pinned SHA-256 (if one is set).
    With verify=False and no configuration file, a DeferredInput placeholder is returned."""
    if not verify and not config_path().is_file():
        return DeferredInput(REPO / "private-input" / key)
    e = entry(key)
    p = _resolve(e["path"])
    if verify:
        if not p.is_file():
            raise PrivateInputMissing(f"Input '{key}' ({e.get('role', 'input')}) not found at {e['path']}.")
        want = e.get("sha256")
        if want and _sha(p) != want:
            raise _mismatch(key)
    return p


def _mismatch(key: str) -> InputMismatch:
    return InputMismatch(f"Input '{key}' differs from its pinned SHA-256 in {config_path().name}")


def sha256(key: str) -> Optional[str]:
    """Pinned SHA-256 of input `key` (None if not pinned)."""
    return entry(key).get("sha256")


def require_pin(key: str) -> str:
    """Pinned SHA-256 of input `key`; stop if none is set."""
    pin = sha256(key)
    if not pin:
        raise InputMismatch(f"Input '{key}' must have a pinned sha256 in {config_path().name}")
    return pin


def name(key: str) -> str:
    """File name of input `key` (the name stays in the private configuration)."""
    return Path(entry(key)["path"]).name


def verify(keys: Iterable[str]) -> None:
    """Check that each input exists and matches its pinned SHA-256."""
    for k in keys:
        path(k, verify=True)


def manifest(keys: Optional[Iterable[str]] = None) -> Dict[str, Optional[str]]:
    """{key: sha256 of the file on disk} for run manifests (keys, never file names)."""
    inputs = config()["inputs"]
    out = {}
    for k in (keys if keys is not None else inputs):
        p = _resolve(inputs[k]["path"])
        out[k] = _sha(p) if p.is_file() else None
    return out


def label(p) -> str:
    """Name of a file in run manifests: its input key when it is a configured input, else its path relative to the
    working tree (results and code files). Private file names therefore never reach a result file."""
    p = Path(p)
    try:
        entries = config()["inputs"]
        target = p.resolve()
    except PrivateInputMissing:
        entries, target = {}, None
    for key, e in entries.items():
        if isinstance(e, dict) and e.get("path") and _resolve(e["path"]).resolve() == target:
            return key
    return str(p.relative_to(REPO))


def private_configuration() -> Dict[str, Optional[str]]:
    """SHA-256 of the private registry and of the input configuration used by this run, for run manifests."""
    from .private_registry import registry_path

    out = {}
    for name, p in (("registry", registry_path()), ("input_configuration", config_path())):
        out[name] = _sha(p) if p.is_file() else None
    return out


def clear_cache() -> None:
    """Forget the loaded configuration and the computed checksums."""
    _CONFIG.clear()
    _VERIFIED.clear()
