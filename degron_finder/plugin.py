"""PyMOL plugin entry points: menu item, singleton dialog, and command registration."""
from __future__ import annotations

import sys
from typing import Any, Optional

from .gui import DegronQtDialog

_DIALOG_SINGLETON: Optional[Any] = None


def degron_finder_v8(app=None):
    """Step 8a: Launch or focus Degron Finder v8 inside PyMOL."""
    global _DIALOG_SINGLETON
    from PyQt5 import QtWidgets

    if _DIALOG_SINGLETON is None or not _DIALOG_SINGLETON.is_alive():
        raw_parent = app.root if (app is not None and hasattr(app, "root")) else app
        qt_parent = raw_parent if isinstance(raw_parent, QtWidgets.QWidget) else None
        _DIALOG_SINGLETON = DegronQtDialog(parent=qt_parent)
    _DIALOG_SINGLETON.show()
    return _DIALOG_SINGLETON


def degron_finder(app=None):
    """Backward-compatible alias for Degron Finder v8."""
    return degron_finder_v8(app=app)


def __init_plugin__(app=None) -> None:
    """Step 8c: Register Degron Finder v8 in PyMOL's Plugin menu."""
    from pymol.plugins import addmenuitemqt

    addmenuitemqt("Degron Finder v8", lambda: degron_finder_v8(app=app))


__init__ = __init_plugin__

if "pymol" in sys.modules:
    from pymol import cmd

    from .pipeline import scan_degrons_v8

    cmd.extend("degron_finder_v8", degron_finder_v8)
    cmd.extend("degron_finder", degron_finder)
    cmd.extend("scan_degrons_v8", scan_degrons_v8)
