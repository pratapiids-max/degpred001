#!/usr/bin/env python
"""Build a PyMOL-installable plugin zip at dist/degron_finder_pymol.zip.

The archive keeps the entry script and the degron_finder package at its ROOT
(no nested repository folder), which is the layout PyMOL's "Install Plugin"
expects for zip archives.
"""
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ENTRY = "degron_finder_v11.py"
PACKAGE = "degron_finder"


def main() -> None:
    dist = ROOT / "dist"
    dist.mkdir(exist_ok=True)
    out = dist / "degron_finder_pymol.zip"
    with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as zf:
        zf.write(ROOT / ENTRY, ENTRY)
        for f in sorted((ROOT / PACKAGE).rglob("*.py")):
            zf.write(f, f"{PACKAGE}/{f.relative_to(ROOT / PACKAGE)}")
    print(out)


if __name__ == "__main__":
    main()
