"""Pytest configuration: public tests run in synthetic mode unless a private registry is set.

Public tests use invented data only. Without a private registry ($KCNH2_REGISTRY), the session runs in synthetic mode
(KCNH2_SYNTHETIC=1: the invented registry tests/fixtures/registry.synthetic.yaml and config/inputs.synthetic.yaml).
Tests that need the real records, the private results or golden values live in tests/private/ (git-ignored) and
skip when the private files are absent.
"""
from __future__ import annotations

import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if not os.environ.get("KCNH2_REGISTRY") and not os.environ.get("KCNH2_SYNTHETIC"):
    os.environ["KCNH2_SYNTHETIC"] = "1"


def pytest_report_header(config):
    from kcnh2_breakthrough import private_registry as PR

    if PR.synthetic_mode() or not PR.registry_path().is_file():
        n = len(list((ROOT / "tests/private").glob("test_*.py")))
        return f"synthetic mode: invented registry and inputs; tests/private not collected ({n} private files present)"
    return f"private registry: {PR.registry_path()}"
