"""Binary resolution and environment-driven configuration."""
from __future__ import annotations

import os
import shutil
from typing import List, Optional

DEFAULT_APBS_EXE = os.environ.get(
    "DEGRON_APBS_EXE", r"C:\Programs\utils\miniforge3\envs\bioenv\Library\bin\apbs.EXE"
)
DEFAULT_PDB2PQR_EXE = os.environ.get(
    "DEGRON_PDB2PQR_EXE", r"C:\Programs\utils\miniforge3\envs\bioenv\Scripts\pdb2pqr.EXE"
)


def _resolve_binary(candidates: List[str], fallback_path: str) -> Optional[str]:
    """Step 0: Resolve CLI binary via PATH first, then known local install fallback."""
    for name in candidates:
        found = shutil.which(name)
        if found:
            return found
    if fallback_path and os.path.exists(fallback_path):
        return fallback_path
    return None


def resolve_binary(candidates: List[str], fallback_path: str) -> Optional[str]:
    """Public alias for _resolve_binary."""
    return _resolve_binary(candidates, fallback_path)
