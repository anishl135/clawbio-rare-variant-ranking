#!/usr/bin/env python3
"""Convert variant-annotation's annotated_variants.tsv into ranker candidates.

The annotator and the ranker use different column names and the annotator does
not provide all evidence columns. This adapter is the bridge described in
docs/data_contracts.md: it maps the columns, collapses to one row per variant,
constructs a unique variant_id when needed, and leaves absent evidence blank so
the ranker marks it MISSING.
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

REQUIRED_ANNOTATION = {"input_id", "chrom", "pos", "ref", "alt", "gene", "consequence"}
OUTPUT_COLS = [
    "variant_id", "chrom", "pos", "ref", "alt", "gene_symbol", "gene_id", "consequence",
    "gnomad_af", "gnomad_ac", "gnomad_an", "gnomad_version", "loftee",
    "alphamissense", "spliceai_max", "loeuf", "mis_z", "clinvar", "inheritance",
]
EXTRA_EVIDENCE = [
    "gene_id", "gnomad_af", "gnomad_ac", "gnomad_an", "gnomad_version", "loftee",
    "alphamissense", "spliceai_max", "loeuf", "mis_z",
]


def variant_key(row: dict) -> tuple[str, str, str, str]:
    return tuple((row.get(k) or "").strip() for k in ("chrom", "pos", "ref", "alt"))


def constructed_id(row: dict) -> str:
    chrom, pos, ref, alt = variant_key(row)
    return f"{chrom}:{pos}:{ref}>{alt}"


def _severity(row: dict) -> int:
    try:
        return int(float(row.get("consequence_severity_rank") or "999"))
    except (TypeError, ValueError):
        return 999


def choose(rows: list[dict]) -> dict:
    """Pick the most informative row for one variant (gene, severity, priority)."""
    def key(row: dict) -> tuple:
        gene = (row.get("gene") or "").strip()
        try:
            priority = float(row.get("priority_score") or "-1")
        except (TypeError, ValueError):
            priority = -1.0
        return (0 if gene else 1, _severity(row), -priority)

    return sorted(rows, key=key)[0]


def load_inheritance(path: Path | None) -> dict[str, str]:
    if not path:
        return {}
    with path.open(encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        fields = set(reader.fieldnames or [])
        if not {"variant_id", "inheritance"} <= fields:
            raise ValueError(f"{path.name} needs variant_id,inheritance columns")
        return {
            (row.get("variant_id") or "").strip(): (row.get("inheritance") or "unknown").strip()
            for row in reader
            if (row.get("variant_id") or "").strip()
        }


def convert(rows: list[dict], inheritance: dict[str, str]) -> tuple[list[dict], int]:
    groups: dict[tuple[str, str, str, str], list[dict]] = {}
    for row in rows:
        if not all((row.get(k) or "").strip() for k in ("chrom", "pos", "ref", "alt")):
            continue
        if "," in (row.get("alt") or ""):
            raise ValueError(f"{constructed_id(row)}: multi-allelic ALT; split the VCF first")
        groups.setdefault(variant_key(row), []).append(row)

    # An input_id is usable as variant_id only if it is present, not '.', and
    # belongs to exactly one variant.
    id_counts: dict[str, int] = {}
    for group in groups.values():
        ids = {(r.get("input_id") or "").strip() for r in group}
        if len(ids) == 1:
            value = next(iter(ids))
            if value and value != ".":
                id_counts[value] = id_counts.get(value, 0) + 1

    out: list[dict] = []
    skipped_no_gene = 0
    for key, group in groups.items():
        row = choose(group)
        gene = (row.get("gene") or "").strip()
        if not gene:
            skipped_no_gene += 1
            continue
        raw_id = (row.get("input_id") or "").strip()
        variant_id = raw_id if raw_id and raw_id != "." and id_counts.get(raw_id) == 1 else constructed_id(row)
        record = {col: "" for col in OUTPUT_COLS}
        record.update({
            "variant_id": variant_id,
            "chrom": key[0], "pos": key[1], "ref": key[2], "alt": key[3],
            "gene_symbol": gene,
            "consequence": (row.get("consequence") or "").strip(),
            "clinvar": (row.get("clinvar_significance") or "").strip(),
            "inheritance": inheritance.get(variant_id, inheritance.get(raw_id, "unknown")),
        })
        for col in EXTRA_EVIDENCE:
            record[col] = (row.get(col) or "").strip()
        out.append(record)
    out.sort(key=lambda r: r["variant_id"])
    return out, skipped_no_gene


def main(argv: list[str] | None = None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    p = argparse.ArgumentParser(description="Convert variant-annotation output to ranker candidates.")
    p.add_argument("--input", type=Path, required=True, help="annotated_variants.tsv")
    p.add_argument("--output", type=Path, required=True, help="candidates.csv")
    p.add_argument("--inheritance", type=Path, help="optional variant_id,inheritance TSV")
    a = p.parse_args(argv)
    with a.input.open(encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        fields = set(reader.fieldnames or [])
        missing = REQUIRED_ANNOTATION - fields
        if missing:
            raise SystemExit(f"vcf-to-candidates: {a.input.name} missing columns {sorted(missing)}")
        rows = list(reader)
    records, skipped = convert(rows, load_inheritance(a.inheritance))
    a.output.parent.mkdir(parents=True, exist_ok=True)
    with a.output.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=OUTPUT_COLS, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(records)
    print(f"vcf-to-candidates: {len(rows)} annotation rows -> {len(records)} candidates "
          f"({skipped} skipped with no gene_symbol) -> {a.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
