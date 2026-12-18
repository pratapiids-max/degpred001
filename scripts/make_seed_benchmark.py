#!/usr/bin/env python
"""Generate the synthetic seed benchmark: data/benchmark/seed_degrons.json.

For every motif in the knowledge base this script deterministically expands its
regex into concrete peptide windows (25 aa, motif centered; N/C-terminal motifs
anchored accordingly), annotates PTM positions required by the motif, and
records the labeled pathway. Flanks use a human-proteome-like amino acid
distribution.

These are consensus-derived positives for calibrator plumbing and regression
tests - NOT real substrate evidence. Replace with curated E3<->substrate
exports (UbiBrowser, E3Atlas, BioGRID) in the same JSON schema for production
calibration.
"""
import json
import zlib
from typing import Dict, List, Tuple
import random
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from degron_finder.knowledge_base import DEGRON_DB

BACKGROUND = (
    "AAAAAAARRRRRNNNNNDDDDDCCCCCQQQQQEEEEEEGGGGGGHHHIIIIILLLLLLLLLKKKKKMMMF"
    "FFFPPPPPSSSSSSSTTTTTTWYYVVVVVV"
)

TOKEN_RE = re.compile(r"(?:\(\?:([^\)]+)\)\?)?(\^\$?|[\$\^]?)(?:(\[([^\]]+)\]|.)((?:\{\d+(?:,\d+)?\})?))")


def _class_chars(body: str) -> List[str]:
    out = []
    i = 0
    while i < len(body):
        if i + 2 < len(body) and body[i + 1] == "-":
            out.extend(chr(c) for c in range(ord(body[i]), ord(body[i + 2]) + 1))
            i += 3
        else:
            out.append(body[i])
            i += 1
    return out


def _tokens(seq: str) -> List[Tuple[List[str], int, int]]:
    """Parse a simple token sequence: literals, classes, dots, bounded repeats."""
    tokens = []
    i = 0
    while i < len(seq):
        if seq[i] == "[":
            j = seq.index("]", i)
            chars = _class_chars(seq[i + 1:j])
            i = j + 1
        elif seq[i] == ".":
            chars = list("ACDEFGHIKLMNPQRSTVWY")
            i += 1
        else:
            chars = [seq[i]]
            i += 1
        lo, hi = 1, 1
        if i < len(seq) and seq[i] == "{":
            j = seq.index("}", i)
            body = seq[i + 1:j]
            i = j + 1
            if "," in body:
                lo, hi = (int(x) for x in body.split(","))
            else:
                lo = hi = int(body)
        tokens.append((chars, lo, hi))
    return tokens


def expand_pattern(pattern: str, rng: random.Random) -> Tuple[str, str]:
    """Return (expanded_motif_segment, placement) with placement in {'internal','n','c'}."""
    placement = "internal"
    if pattern.startswith("^"):
        placement = "n"
        pattern = pattern[1:]
    if pattern.endswith("$"):
        placement = "c" if placement == "internal" else placement
        pattern = pattern[:-1]

    branches = [pattern]
    m = re.match(r"^\(\?:(.+)\)\?(.+)$", pattern)
    if m:
        branches = [m.group(2), m.group(1) + m.group(2)]

    branch = rng.choice(branches)
    tokens = _tokens(branch)
    motif = "".join(rng.choice(chars) for chars, lo, hi in tokens for _ in range(rng.randint(lo, hi)))
    return motif, placement


def make_window(motif: str, placement: str, rng: random.Random, window_len: int = 25) -> str:
    if placement == "n":
        core, prefix, suffix = motif[:window_len], "", motif[window_len:]
        suffix = "".join(rng.choice(BACKGROUND) for _ in range(window_len - len(motif)))
        return core + suffix
    if placement == "c":
        motif = motif[-window_len:] if len(motif) > window_len else motif
        prefix = "".join(rng.choice(BACKGROUND) for _ in range(window_len - len(motif)))
        return prefix + motif
    pad = window_len - len(motif)
    left = rng.randint(max(0, pad - 6), pad)
    right = pad - left
    return rng.choice(BACKGROUND) * left + motif + rng.choice(BACKGROUND) * right


def ptm_tags_for(motif, window: str, span_start: int, span_end: int) -> Dict[str, List[str]]:
    tags: Dict[str, List[str]] = {}
    if not motif.requires_ptm:
        return tags
    for i in range(span_start, span_end + 1):
        aa = window[i]
        if motif.requires_ptm == "PHOSPHO" and aa in "STY":
            tags.setdefault("PHOSPHO", []).append(str(i + 1))
        elif motif.requires_ptm == "HYDROXY" and aa == "P":
            tags.setdefault("HYDROXY", []).append(str(i + 1))
        elif motif.requires_ptm == "ACETYL" and aa == "K":
            tags.setdefault("ACETYL", []).append(str(i + 1))
    return tags


def main() -> None:
    out_rows = []
    for motif in DEGRON_DB:
        for k in range(8):
            rng = random.Random(zlib.crc32(f"{motif.key}:{k}".encode()))
            seg, placement = expand_pattern(motif.pattern, rng)
            window = make_window(seg, placement, rng)
            span_start = window.index(seg) if placement != "n" else 0
            span_end = span_start + len(seg) - 1
            out_rows.append({
                "key": f"seed_{motif.key}_{k}",
                "motif_key": motif.key,
                "pathway": motif.pathway,
                "window": window,
                "ptm_tags": ptm_tags_for(motif, window, span_start, span_end),
            })
    out = Path(__file__).resolve().parents[1] / "data" / "benchmark"
    out.mkdir(parents=True, exist_ok=True)
    path = out / "seed_degrons.json"
    path.write_text(json.dumps(out_rows, indent=2) + "\n", encoding="utf-8")
    print(f"{len(out_rows)} seed windows -> {path}")


if __name__ == "__main__":
    main()
