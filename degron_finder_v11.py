#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Backward-compatibility shim for the original single-file degron_finder_v11.py.

Loads the modular `degron_finder` package and re-exports every public name the
original module exposed, so existing PyMOL plugin installs keep working.

PyMOL runs startup scripts without reliably adding their folder to sys.path,
so this shim inserts its own directory first — the `degron_finder` package
must sit next to this file.
"""

import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

from degron_finder import *  # noqa: F401,F403
from degron_finder import __version__  # noqa: F401
from degron_finder.plugin import __init_plugin__, degron_finder, degron_finder_v8  # noqa: F401
from degron_finder.pipeline import scan_degrons_v8  # noqa: F401

if "pymol" in sys.modules:
    from pymol import cmd

    cmd.extend("degron_finder_v8", degron_finder_v8)
    cmd.extend("degron_finder", degron_finder)
    cmd.extend("scan_degrons_v8", scan_degrons_v8)
