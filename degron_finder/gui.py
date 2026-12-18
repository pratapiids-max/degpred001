"""Interactive PyQt5 dialog for PyMOL (PyQt5 imported lazily inside DegronQtDialog)."""
from __future__ import annotations

import csv
import json
from dataclasses import asdict
from typing import Dict, List, Set

from . import __version__
from .electrostatics import ElectrostaticMapper
from .knowledge_base import DEGRON_DB, load_degronopedia_pack
from .models import DegronHit, DegronMotif
from .pipeline import _parse_external_ptms_str, run_scan
from .scanning import load_ptms_from_file
from .visualization import DegronVisualizer

# --------------------------------------------------------------------------
# [7] Interactive PyMOL Dialog (PyQt5)
# --------------------------------------------------------------------------
class DegronQtDialog:
    """Step 7a: PyQt5 dialog for PyMOL with safe QWidget parent handling."""

    def __init__(self, parent=None):
        from PyQt5 import QtCore, QtWidgets
        from pymol import cmd

        self.QtCore = QtCore
        self.QtWidgets = QtWidgets
        self.cmd = cmd
        self.all_hits: List[DegronHit] = []
        self.filtered_hits: List[DegronHit] = []
        self.last_obj: str = ""
        self.loaded_file_ptms: Dict[str, Set[str]] = {}
        self.loaded_pack_motifs: List[DegronMotif] = []
        self.mapper_cache: Dict[str, ElectrostaticMapper] = {}

        qt_parent = parent if isinstance(parent, QtWidgets.QWidget) else None
        self.dialog = QtWidgets.QDialog(qt_parent)
        self.dialog.setWindowTitle(f"Degron Finder — Electrostatic & Structural Degron Engine ({__version__})")
        self.dialog.resize(1220, 720)
        self.dialog.setAttribute(QtCore.Qt.WA_DeleteOnClose, False)
        self._build_ui()
        self._refresh_objects()

    def _get_mapper(self, force_field: str) -> ElectrostaticMapper:
        ff = (force_field or "AMBER").strip().upper()
        if ff not in self.mapper_cache:
            self.mapper_cache[ff] = ElectrostaticMapper(self.cmd, force_field=ff)
        return self.mapper_cache[ff]

    def _build_ui(self) -> None:
        QtWidgets = self.QtWidgets
        root_layout = QtWidgets.QVBoxLayout(self.dialog)

        top_group = QtWidgets.QGroupBox("Target, PTM, Motif Pack & Per-Chain APBS Configuration")
        top_layout = QtWidgets.QHBoxLayout(top_group)
        top_layout.addWidget(QtWidgets.QLabel("Object:"))
        self.obj_combo = QtWidgets.QComboBox()
        self.obj_combo.currentTextChanged.connect(lambda _t: self._refresh_chains())
        top_layout.addWidget(self.obj_combo)

        btn_refresh = QtWidgets.QPushButton("Refresh")
        btn_refresh.clicked.connect(self._refresh_objects)
        top_layout.addWidget(btn_refresh)

        top_layout.addWidget(QtWidgets.QLabel("Chain:"))
        self.chain_combo = QtWidgets.QComboBox()
        self.chain_combo.setEditable(True)
        top_layout.addWidget(self.chain_combo)

        top_layout.addWidget(QtWidgets.QLabel("PTMs:"))
        self.ptm_edit = QtWidgets.QLineEdit()
        top_layout.addWidget(self.ptm_edit)

        btn_ptm_file = QtWidgets.QPushButton("Load PTM File")
        btn_ptm_file.clicked.connect(self._load_ptm_file)
        top_layout.addWidget(btn_ptm_file)

        btn_pack_file = QtWidgets.QPushButton("Load Motif Pack")
        btn_pack_file.clicked.connect(self._load_motif_pack)
        top_layout.addWidget(btn_pack_file)

        top_layout.addWidget(QtWidgets.QLabel("FF:"))
        self.ff_combo = QtWidgets.QComboBox()
        self.ff_combo.addItems(["AMBER", "PARSE", "CHARMM"])
        top_layout.addWidget(self.ff_combo)

        self.apbs_check = QtWidgets.QCheckBox("APBS")
        top_layout.addWidget(self.apbs_check)

        btn_map_pot = QtWidgets.QPushButton("Map Potential")
        btn_map_pot.clicked.connect(self.map_potential)
        top_layout.addWidget(btn_map_pot)

        btn_scan = QtWidgets.QPushButton("Scan Structure")
        btn_scan.clicked.connect(self.run_scan)
        top_layout.addWidget(btn_scan)
        root_layout.addWidget(top_group)

        flt_group = QtWidgets.QGroupBox("Filters & Export")
        flt_layout = QtWidgets.QHBoxLayout(flt_group)
        flt_layout.addWidget(QtWidgets.QLabel("Min Score:"))
        self.min_score_spin = QtWidgets.QDoubleSpinBox()
        self.min_score_spin.setRange(0.0, 100.0)
        self.min_score_spin.setValue(40.0)
        flt_layout.addWidget(self.min_score_spin)

        flt_layout.addWidget(QtWidgets.QLabel("Pathway:"))
        self.pathway_combo = QtWidgets.QComboBox()
        self.pathway_combo.addItems(["ALL"] + sorted({m.pathway for m in DEGRON_DB}) + ["DEGRONOPEDIA"])
        flt_layout.addWidget(self.pathway_combo)

        flt_layout.addWidget(QtWidgets.QLabel("Min Len:"))
        self.min_len_spin = QtWidgets.QSpinBox()
        self.min_len_spin.setRange(0, 200)
        flt_layout.addWidget(self.min_len_spin)

        flt_layout.addWidget(QtWidgets.QLabel("Max Len:"))
        self.max_len_spin = QtWidgets.QSpinBox()
        self.max_len_spin.setRange(0, 500)
        flt_layout.addWidget(self.max_len_spin)

        flt_layout.addWidget(QtWidgets.QLabel("Flank (±):"))
        self.flank_spin = QtWidgets.QSpinBox()
        self.flank_spin.setRange(0, 25)
        self.flank_spin.setValue(5)
        flt_layout.addWidget(self.flank_spin)

        btn_apply = QtWidgets.QPushButton("Apply Filters")
        btn_apply.clicked.connect(self._apply_filters)
        flt_layout.addWidget(btn_apply)

        btn_clear = QtWidgets.QPushButton("Clear Highlights")
        btn_clear.clicked.connect(self._clear_viz)
        flt_layout.addWidget(btn_clear)

        btn_json = QtWidgets.QPushButton("Export JSON")
        btn_json.clicked.connect(self._export_json)
        flt_layout.addWidget(btn_json)

        btn_csv = QtWidgets.QPushButton("Export CSV")
        btn_csv.clicked.connect(self._export_csv)
        flt_layout.addWidget(btn_csv)
        root_layout.addWidget(flt_group)

        self.headers = [
            "Ch", "Degron Motif", "Residues", "Sequence",
            "E3 Ligase / Pathway", "PTM Status", "Cooperativity", "Tier", "Score",
        ]
        self.table = QtWidgets.QTableWidget(0, len(self.headers))
        self.table.setHorizontalHeaderLabels(self.headers)
        self.table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows)
        self.table.itemSelectionChanged.connect(self._on_select_row)
        root_layout.addWidget(self.table, stretch=1)

        self.detail_text = QtWidgets.QPlainTextEdit()
        self.detail_text.setReadOnly(True)
        self.detail_text.setMaximumHeight(130)
        root_layout.addWidget(self.detail_text)

        self.status_label = QtWidgets.QLabel("Select an object and click 'Scan Structure'.")
        root_layout.addWidget(self.status_label)

    def _refresh_objects(self) -> None:
        objs = self.cmd.get_names("objects")
        self.obj_combo.blockSignals(True)
        self.obj_combo.clear()
        self.obj_combo.addItems(objs)
        if objs:
            self.obj_combo.setCurrentIndex(0)
        self.obj_combo.blockSignals(False)
        self._refresh_chains()

    def _refresh_chains(self) -> None:
        obj = self.obj_combo.currentText().strip()
        if not obj:
            return
        chains = self.cmd.get_chains(obj)
        items = ["ALL"] + chains
        self.chain_combo.blockSignals(True)
        self.chain_combo.clear()
        self.chain_combo.addItems(items)
        self.chain_combo.setCurrentText("ALL")
        self.chain_combo.blockSignals(False)

    def _load_ptm_file(self) -> None:
        path, _ = self.QtWidgets.QFileDialog.getOpenFileName(self.dialog, "Select PTM File", "")
        if path:
            self.loaded_file_ptms = load_ptms_from_file(path)

    def _load_motif_pack(self) -> None:
        path, _ = self.QtWidgets.QFileDialog.getOpenFileName(
            self.dialog, "Select DEGRONOPEDIA JSON Pack", "", "JSON files (*.json)"
        )
        if path:
            self.loaded_pack_motifs = load_degronopedia_pack(path)
            self.status_label.setText(f"Loaded {len(self.loaded_pack_motifs)} reference motifs from pack.")

    def _merged_ptms(self) -> Dict[str, Set[str]]:
        merged: Dict[str, Set[str]] = {k: set(v) for k, v in self.loaded_file_ptms.items()}
        for k, v in _parse_external_ptms_str(self.ptm_edit.text()).items():
            merged.setdefault(k, set()).update(v)
        return merged

    def map_potential(self) -> None:
        """Step 7b: Compute/reuse per-chain APBS maps for target + partner chains and color surfaces."""
        obj = self.obj_combo.currentText().strip()
        if not obj:
            return
        chain_choice = self.chain_combo.currentText().strip()
        target_ch = "" if chain_choice in ("", "ALL") else chain_choice
        mapper = self._get_mapper(self.ff_combo.currentText())
        if not mapper.is_available:
            self.status_label.setText(
                f"PDB2PQR/APBS not found (pdb2pqr={mapper.pdb2pqr_bin}, apbs={mapper.apbs_bin})."
            )
            return

        if target_ch:
            res = mapper.run_per_chain_apbs(obj, target_ch)
            ramps = DegronVisualizer().map_potential_surfaces(
                obj, target_ch, res.get("target_map"), res.get("partner_map"), chain_maps=res.get("chain_maps")
            )
        else:
            chains = self.cmd.get_chains(obj) or [""]
            chain_maps: Dict[str, str] = {}
            for ch in chains:
                m_name = mapper.run_pdb2pqr_apbs(obj, ch)
                if m_name:
                    chain_maps[ch or "ALL"] = m_name
            ramps = DegronVisualizer().map_potential_surfaces(obj, "", None, chain_maps=chain_maps)

        if ramps:
            self.status_label.setText(f"Mapped {len(ramps)} per-chain APBS surface(s) for '{obj}'.")
        else:
            self.status_label.setText(f"Mapped 0 APBS surfaces: {mapper.last_error or 'check chain/console'}")

    def run_scan(self) -> None:
        obj = self.obj_combo.currentText().strip()
        if not obj:
            return
        chain_choice = self.chain_combo.currentText().strip()
        self.all_hits = run_scan(
            obj,
            chain=chain_choice or "ALL",
            min_score=None,
            ptm_map=self._merged_ptms(),
            extra_motifs=list(self.loaded_pack_motifs),
            use_apbs=self.apbs_check.isChecked(),
            force_field=self.ff_combo.currentText(),
            min_len=int(self.min_len_spin.value()),
            max_len=int(self.max_len_spin.value()),
            flank=int(self.flank_spin.value()),
            visualize=True,
            print_summary=False,
        )
        self.last_obj = obj
        self._apply_filters()

    def _apply_filters(self) -> None:
        min_sc = float(self.min_score_spin.value())
        pw = self.pathway_combo.currentText()
        self.filtered_hits = [
            h for h in self.all_hits if h.total_score >= min_sc and (pw == "ALL" or h.motif.pathway == pw)
        ]
        self.table.setRowCount(0)
        viz = DegronVisualizer()
        viz.clear_previous()
        for idx, h in enumerate(self.filtered_hits):
            coop_label = f"Yes ({len(h.cooperative_partners)})" if h.cooperative_partners else "-"
            vals = [
                h.chain or "-", h.motif.name, h.span_label, h.matched_seq,
                h.motif.e3, h.ptm_status, coop_label, h.confidence, f"{h.total_score:.1f}",
            ]
            self.table.insertRow(idx)
            for col_i, val in enumerate(vals):
                self.table.setItem(idx, col_i, self.QtWidgets.QTableWidgetItem(str(val)))
            if self.last_obj:
                viz.highlight_hit(self.last_obj, h, idx, zoom=False)
        self.status_label.setText(f"Showing {len(self.filtered_hits)} / {len(self.all_hits)} hits in '{self.last_obj}'.")

    def _clear_viz(self) -> None:
        DegronVisualizer().clear_previous()

    def _on_select_row(self) -> None:
        rows = self.table.selectionModel().selectedRows()
        if not rows:
            return
        idx = rows[0].row()
        if 0 <= idx < len(self.filtered_hits):
            h = self.filtered_hits[idx]
            self.detail_text.setPlainText(
                f"Motif: {h.motif.name} | Pathway: {h.motif.e3} | Span: {h.span_label} ({h.matched_seq}) | Score: {h.total_score:.1f} | Metrics: {h.structural_metrics}"
            )
            if self.last_obj:
                DegronVisualizer().focus_hit(self.last_obj, h, idx)

    def _export_csv(self) -> None:
        if not self.filtered_hits:
            return
        path, _ = self.QtWidgets.QFileDialog.getSaveFileName(self.dialog, "Export CSV", "", "CSV files (*.csv)")
        if not path:
            return
        with open(path, "w", newline="", encoding="utf-8") as fh:
            writer = csv.writer(fh)
            writer.writerow(["object", "chain", "motif_name", "residue_span", "sequence", "e3", "ptm_status", "tier", "score", "doi", "pmid", "license"])
            for h in self.filtered_hits:
                writer.writerow([
                    self.last_obj, h.chain, h.motif.name, h.span_label, h.matched_seq,
                    h.motif.e3, h.ptm_status, h.confidence, h.total_score,
                    h.motif.doi, h.motif.pmid, h.motif.license,
                ])

    def _export_json(self) -> None:
        if not self.filtered_hits:
            return
        path, _ = self.QtWidgets.QFileDialog.getSaveFileName(self.dialog, "Export JSON", "", "JSON files (*.json)")
        if not path:
            return
        payload = [{
            "object": self.last_obj, "chain": h.chain, "motif": asdict(h.motif),
            "span": h.span_label, "sequence": h.matched_seq, "total_score": h.total_score,
            "confidence": h.confidence, "ptm_status": h.ptm_status, "structural_metrics": h.structural_metrics,
        } for h in self.filtered_hits]
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(payload, fh, indent=2)

    def is_alive(self) -> bool:
        return self.dialog is not None

    def show(self) -> None:
        self.dialog.show()
        self.dialog.raise_()
        self.dialog.activateWindow()
