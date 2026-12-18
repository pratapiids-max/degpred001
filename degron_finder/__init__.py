"""Degron Finder — modular degron discovery engine for PyMOL.

Pure modules (models, knowledge_base, scanning, scoring, electrostatics, config,
pipeline) can be used headless. PyMOL-dependent modules (structure, visualization,
plugin) import pymol lazily; gui imports PyQt5 lazily.
"""
from __future__ import annotations

from .config import DEFAULT_APBS_EXE, DEFAULT_PDB2PQR_EXE, resolve_binary
from .electrostatics import DxGrid, ElectrostaticMapper
from .evaluation import average_precision, roc_auc
from .knowledge_base import DEGRON_DB, load_degronopedia_pack
from .models import DegronHit, DegronMotif, ResidueRecord
from .pipeline import run_scan, scan_degrons_cli, scan_degrons_v8
from .annotations import annotate_object, fetch_ptm_map, merge_ptm_maps, pdb_to_uniprot
from .neo import diff_degrons, neo_degron_report, apply_mutations
from .scanning import AA3_TO_1, SequenceScanner, decode_residue, load_ptms_from_file
from .scoring import DegronScorer
from .calibration import CalibratedScorer, FeatureExtractor, LogisticModel

__version__ = "12.0.0"

__all__ = [
    "AA3_TO_1",
    "CalibratedScorer",
    "DEGRON_DB",
    "DEFAULT_APBS_EXE",
    "DEFAULT_PDB2PQR_EXE",
    "DegronHit",
    "DegronMotif",
    "DegronScorer",
    "DxGrid",
    "annotate_object",
    "fetch_ptm_map",
    "merge_ptm_maps",
    "pdb_to_uniprot",
    "ElectrostaticMapper",
    "FeatureExtractor",
    "LogisticModel",
    "ResidueRecord",
    "apply_mutations",
    "diff_degrons",
    "neo_degron_report",
    "SequenceScanner",
    "__version__",
    "average_precision",
    "decode_residue",
    "load_degronopedia_pack",
    "load_ptms_from_file",
    "resolve_binary",
    "roc_auc",
    "run_scan",
    "scan_degrons_cli",
    "scan_degrons_v8",
]
