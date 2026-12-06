#!/usr/bin/env python3
"""Check that every variant's totals equal the sum of its evidence-ledger rows.

Usage: python3 scripts/check_ledger.py <rare-variant-ranker output dir>
"""
import csv
import sys
from collections import defaultdict
from pathlib import Path

out = Path(sys.argv[1])
ledger = defaultdict(float)
base = defaultdict(float)
with (out / "tables" / "evidence_ledger.csv").open() as fh:
    for row in csv.DictReader(fh):
        pts = float(row["points"] or 0)
        ledger[row["variant_id"]] += pts
        if row["block"] != "T":
            base[row["variant_id"]] += pts
bad = 0
with (out / "tables" / "ranked_variants.csv").open() as fh:
    for row in csv.DictReader(fh):
        v = row["variant_id"]
        if abs(ledger[v] - float(row["total_celltype"])) > 1e-9 or abs(base[v] - float(row["total_baseline"])) > 1e-9:
            print(f"MISMATCH {v}: ledger={ledger[v]} baseline_ledger={base[v]} row={row['total_baseline']}/{row['total_celltype']}")
            bad += 1
        else:
            print(f"OK {v}: {row['total_baseline']} / {row['total_celltype']}")
sys.exit(1 if bad else 0)
