"""Runtime requirements of the steps (the Rscript executable)."""
from __future__ import annotations

import shutil


def require_rscript() -> str:
    """Name of the R front end for subprocess calls. R is required where the pipeline runs its independent R checks
    (steps 05, 09a, 11 and 11b); stop with a clear message when it is missing."""
    if shutil.which("Rscript") is None:
        raise RuntimeError("Rscript was not found on PATH. This step runs independent checks in R: install R (>= 4.1) "
                           "with the 'survival' package (see the environment files) and put Rscript on PATH.")
    return "Rscript"
