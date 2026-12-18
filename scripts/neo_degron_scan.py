#!/usr/bin/env python
"""Scan a wild-type protein sequence plus mutations for gained/lost degrons.

Usage:
    python scripts/neo_degron_scan.py --seq "PETFSDLWKLL..." --mut W8R T284R
    python scripts/neo_degron_scan.py --fasta wt.fasta --mut R175H --json out.json

Mutations are HGVS-style protein-level substitutions. The report lists
candidate neo-degrons (gained), loss-of-degron events (lost), and retained
hits, using the same knowledge base as the PyMOL plugin.
"""
import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from degron_finder.neo import neo_degron_report


def read_fasta(path: str) -> str:
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    return "".join(line.strip() for line in lines if not line.startswith(">"))


def main() -> None:
    ap = argparse.ArgumentParser(description="Neo-degron / loss-of-degron scan")
    ap.add_argument("--seq", help="wild-type protein sequence")
    ap.add_argument("--fasta", help="FASTA file with the wild-type sequence")
    ap.add_argument("--mut", nargs="+", required=True, help="mutations, e.g. R175H T284R")
    ap.add_argument("--json", dest="json_out", help="write full report as JSON")
    args = ap.parse_args()

    if not args.seq and not args.fasta:
        ap.error("provide --seq or --fasta")
    wt = read_fasta(args.fasta) if args.fasta else args.seq.strip().upper()
    report = neo_degron_report(wt, args.mut)

    print(f"mutations applied: {', '.join(report['mutations_applied']) or 'none'}")
    for w in report["mutations_failed"]:
        print(f"  warning: {w}")
    print(f"\ncandidate neo-degrons ({len(report['neo_degrons'])}):")
    for h in report["neo_degrons"]:
        print(f"  + {h['motif_key']:16s} {h['matched_seq']:12s} pos {h['start']}-{h['end']}  {h['e3']} [{h['pathway']}]")
    print(f"\nloss-of-degron events ({len(report['lost_degrons'])}):")
    for h in report["lost_degrons"]:
        print(f"  - {h['motif_key']:16s} {h['matched_seq']:12s} pos {h['start']}-{h['end']}  {h['e3']} [{h['pathway']}]")
    print(f"\nretained hits: {len(report['retained_degrons'])}")

    if args.json_out:
        Path(args.json_out).write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        print(f"\nfull report -> {args.json_out}")


if __name__ == "__main__":
    main()
