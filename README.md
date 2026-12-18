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

## Auto-annotation (UniProt)

`degron_finder.annotations` fetches PTM and ubiquitination evidence so motifs
with `requires_ptm` get scored against real data:

- **Phospho / acetyl / hydroxy** sites from UniProt `Modified residue` features
- **K-GlyGly ubiquitination** sites from UniProt `Cross-link` features — hits
  spanning a known ubiquitinated lysine gain a `known_ubiquitination_site`
  metric and an `ubiquitination_evidence` score bonus
- **PDB → UniProt** chain resolution via the RCSB data API (object names that
  look like PDB IDs resolve automatically; otherwise pass `uniprot_acc`)
- **Caching** in `~/.degron_finder_cache/` (override with `DEGRONFINDER_CACHE`);
  every network call is failure-tolerant — offline use degrades to warnings,
  never exceptions

```python
from degron_finder import run_scan
hits = run_scan("1TUP", chain="A", auto_annotate=True)            # resolves PDB -> P04637
hits = run_scan("my_obj", auto_annotate=True, uniprot_acc="P25963")
```

Note: PhosphoSitePlus is richer than UniProt but requires credentials; export
its site tables and load them with `load_ptms_from_file()` / the GUI "Load PTM
File" to combine both sources.
## Neo-degron discovery from mutations

`degron_finder.neo` finds degrons **gained or lost by mutations** — candidate
neo-degrons (e.g. a point mutation completing a DSGxxS or ETGE motif) and
loss-of-degron events:

```bash
python scripts/neo_degron_scan.py --seq "PETFSDLWKLLPEN..." --mut R175H T284R --json report.json
```

```python
from degron_finder import neo_degron_report
rep = neo_degron_report(wt_seq, ["R175H", "T284R"])
# rep["neo_degrons"]: gained hits (motif, E3, span, sequence)
# rep["lost_degrons"]: destroyed hits
```

Mutations are HGVS-style protein substitutions with strict reference checking
(`W8R` fails cleanly if residue 8 is not W). Feed WT and mutant sequences from
TCGA/CPTAC missense calls to screen cancer mutation sets for degron-creating
or degron-breaking events.

## Calibration & benchmarking

The heuristic score (`total_score`) is a ranking signal, not a probability.
`degron_finder.calibration` adds a calibrator on top: a pure-Python logistic
model over sequence/PTM features that maps each hit to a calibrated
`calibrated_probability`.

```bash
python scripts/make_seed_benchmark.py            # synthetic seed windows (from DEGRON_DB patterns)
python scripts/train_calibrator.py               # train + LOO-by-pathway report -> data/calibrator_v1.json
```

Then in PyMOL or headless:

```python
from degron_finder import run_scan
hits = run_scan("1CDK2", chain="A", calibrator_path="data/calibrator_v1.json")
```

- **Metrics**: `degron_finder.evaluation` provides dependency-free ROC-AUC,
  average precision (PR-AUC), precision@k, and per-group reports.
- **Honest caveat**: the committed seed dataset (`data/benchmark/seed_degrons.json`)
  is *synthetic* — consensus-derived windows generated from the knowledge-base
  patterns, with cross-pathway matches as negatives. It exists to exercise the
  harness, not to claim real-world performance. To calibrate on real evidence,
  export curated E3↔substrate↔degron tuples (UbiBrowser, E3Atlas, BioGRID) into
  the same JSON schema (`key`, `motif_key`, `pathway`, `window`, `ptm_tags`) and
  rerun `scripts/train_calibrator.py`. The reported per-pathway LOO metrics are
  printed every training run so the score's quality is always visible.

## Install into PyMOL

**Option A — plugin zip (recommended).** Build and install the plugin archive:

```bash
python scripts/make_plugin_zip.py    # -> dist/degron_finder_pymol.zip
```

Then in PyMOL: **Plugin → Install Plugin…** → select `degron_finder_pymol.zip` → restart PyMOL.
The entry script and the `degron_finder` package sit at the zip root, which is
the layout PyMOL's installer expects. Do **not** install the GitHub "Source
code (zip)" — it nests everything under `degpred001-main/` and the plugin will
not load.

**Option B — manual copy.** Copy `degron_finder_v11.py` **and** the
`degron_finder/` folder (both must stay together) into PyMOL's startup
directory:

- Linux/Mac: `~/.pymol/startup/`
- Windows: `%APPDATA%\Pymol\startup\`

Restart PyMOL → **Plugin → Degron Finder**. To find the exact directory for
your installation, run in PyMOL's console:

```python
from pymol.plugins.installation import installed_path; print(installed_path())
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
