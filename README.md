# Degron Finder (modular)

Modular refactor of the single-file PyMOL plugin `degron_finder_v11.py`
(electrostatic & structural degron engine).

## Layout

```
degron_finder/
├── models.py          ResidueRecord, DegronMotif, DegronHit        (pure)
├── knowledge_base.py  DEGRON_DB + DEGRONOPEDIA pack loader + PATHWAY_SYNERGY (pure)
├── scanning.py        AA3_TO_1, PTM loading, SequenceScanner       (pure)
├── scoring.py         DegronScorer, check registry weights, synergy (pure)
├── config.py          binary resolution (env: DEGRON_APBS_EXE, DEGRON_PDB2PQR_EXE)
├── electrostatics.py  DxGrid, ElectrostaticMapper (pdb2pqr/APBS)
├── structure.py       StructuralContext + STRUCTURAL_CHECKS registry (pymol lazily)
├── visualization.py   DegronVisualizer                (imports pymol lazily)
├── pipeline.py        run_scan(): shared orchestration (pymol lazily)
├── gui.py             DegronQtDialog (PyQt5)          (imports PyQt5 lazily)
├── plugin.py          __init_plugin__, menu entry, command registration
└── __init__.py        public API (safe to import headless)
degron_finder_v11.py   back-compat shim re-exporting the package
```

Dependency direction: `models → knowledge_base → scanning → (structure,
electrostatics) → scoring → pipeline → visualization/gui/plugin`.
Pure modules never import pymol or PyQt5.

## Extending

- **New structural checks**: add a method to `StructuralContext` and register it
  in `structure.STRUCTURAL_CHECKS`; add its pass/fail weights to
  `scoring.GEOMETRY_CHECK_WEIGHTS`. No scorer edits needed.
- **New synergy pairs**: set `synergy_with`, `synergy_bonus_self`,
  `synergy_bonus_partner`, `synergy_label`, `synergy_label_partner`, and
  (optionally) `synergy_distance` on the motifs in `knowledge_base.DEGRON_DB`.
  Pathway-level avidity rules live in `knowledge_base.PATHWAY_SYNERGY`.

## Install

```bash
pip install .            # core (headless scanning/scoring)
pip install ".[gui]"     # + PyQt5 for the PyMOL dialog
pip install ".[dev]"     # + pyflakes
```

## Usage

Headless/pure (no PyMOL needed for models, scanning, scoring, config):

```python
from degron_finder import DEGRON_DB, SequenceScanner, DegronScorer

hits = SequenceScanner().scan_records(records, motifs=DEGRON_DB)
```

Inside PyMOL: install like the original single file — the `degron_finder_v11.py`
shim still provides `__init_plugin__`, the `degron_finder_v8` menu item, and the
`scan_degrons_v8` command.

## Tests

```bash
python3 -m unittest discover -s tests -v
```

42 tests cover sequence decoding, PTM loading, motif scanning (location gates,
chain breaks, flanks, span-length filters), scoring (no-context and with a
duck-typed fake context), cooperative synergy rules, the knowledge-base pack
loader, and binary resolution. No PyMOL or PyQt5 required.
