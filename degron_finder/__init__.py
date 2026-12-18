"""Degron Finder — modular degron discovery engine for PyMOL.

Pure modules (models, knowledge_base, scanning, scoring, electrostatics, config,
pipeline) can be used headless. PyMOL-dependent modules (structure, visualization,
plugin) import pymol lazily; gui imports PyQt5 lazily.
"""
from __future__ import annotations

from .config import DEFAULT_APBS_EXE, DEFAULT_PDB2PQR_EXE, resolve_binary
from .electrostatics import DxGrid, ElectrostaticMapper
from .knowledge_base import DEGRON_DB, load_degronopedia_pack
from .models import DegronHit, DegronMotif, ResidueRecord
from .pipeline import run_scan, scan_degrons_cli, scan_degrons_v8
from .scanning import AA3_TO_1, SequenceScanner, decode_residue, load_ptms_from_file
from .scoring import DegronScorer

__version__ = "12.0.0"

__all__ = [
    "AA3_TO_1",
    "DEGRON_DB",
    "DEFAULT_APBS_EXE",
    "DEFAULT_PDB2PQR_EXE",
    "DegronHit",
    "DegronMotif",
    "DegronScorer",
    "DxGrid",
    "ElectrostaticMapper",
    "ResidueRecord",
    "SequenceScanner",
    "__version__",
    "decode_residue",
    "load_degronopedia_pack",
    "load_ptms_from_file",
    "resolve_binary",
    "run_scan",
    "scan_degrons_cli",
    "scan_degrons_v8",
]
