"""Tests for the VCF-annotation -> candidate bridge (scripts/vcf_to_candidates.py)."""
from __future__ import annotations

import csv
import importlib.util
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("vcf_to_candidates", REPO / "scripts" / "vcf_to_candidates.py")
v = importlib.util.module_from_spec(spec)
sys.modules["vcf_to_candidates"] = v
spec.loader.exec_module(v)

HEADER = [
    "input_id", "chrom", "pos", "ref", "alt", "gene", "gene_id", "consequence",
    "consequence_severity_rank", "gnomad_af", "clinvar_significance", "priority_score",
]
ROWS = [
    ["rs1", "1", "100", "A", "G", "GENE1", "G1", "missense_variant", "5", "0.0001", "Pathogenic", "10"],
    ["rs1", "1", "100", "A", "G", "GENE1", "G1", "stop_gained", "1", "0.0001", "Pathogenic", "10"],
    [".", "2", "200", "C", "T", "GENE2", "G2", "stop_gained", "1", "", "", "5"],
    ["rs3", "3", "300", "G", "A", "", "", "intergenic_variant", "10", "", "", "1"],
    ["rs4", "4", "400", "T", "C", "GENE4", "G4", "missense_variant", "5", "", "", "2"],
]


def write_annotation(path: Path) -> Path:
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(HEADER)
        writer.writerows(ROWS)
    return path


def test_maps_dedupes_constructs_ids_and_joins_inheritance(tmp_path):
    ann = write_annotation(tmp_path / "annotated.tsv")
    inh = tmp_path / "inheritance.tsv"
    inh.write_text("variant_id,inheritance\n2:200:C>T,de_novo\n")
    with ann.open() as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    records, skipped = v.convert(rows, v.load_inheritance(inh))
    by_id = {r["variant_id"]: r for r in records}

    assert skipped == 1  # the intergenic row has no gene_symbol
    assert set(by_id) == {"rs1", "2:200:C>T", "rs4"}
    assert by_id["rs1"]["gene_symbol"] == "GENE1"
    assert by_id["rs1"]["consequence"] == "stop_gained"  # most severe duplicate row
    assert by_id["rs1"]["gnomad_af"] == "0.0001"
    assert by_id["rs1"]["clinvar"] == "Pathogenic"
    assert by_id["rs1"]["inheritance"] == "unknown"
    assert by_id["2:200:C>T"]["inheritance"] == "de_novo"  # constructed ID joined
    assert by_id["rs4"]["inheritance"] == "unknown"


def test_output_has_the_canonical_required_columns(tmp_path):
    ann = write_annotation(tmp_path / "annotated.tsv")
    with ann.open() as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    records, _ = v.convert(rows, {})
    assert set(records[0]) >= {"variant_id", "chrom", "pos", "ref", "alt", "gene_symbol", "consequence"}


def test_multi_allelic_alt_is_rejected():
    rows = [{"input_id": "rsX", "chrom": "1", "pos": "1", "ref": "A", "alt": "G,T",
             "gene": "GENE", "consequence": "missense_variant"}]
    try:
        v.convert(rows, {})
    except ValueError as exc:
        assert "multi-allelic" in str(exc)
    else:  # pragma: no cover
        raise AssertionError("multi-allelic ALT was accepted")


def test_inheritance_file_requires_columns(tmp_path):
    path = tmp_path / "bad.tsv"
    path.write_text("wrong,other\nx,y\n")
    try:
        v.load_inheritance(path)
    except ValueError as exc:
        assert "variant_id" in str(exc)
    else:  # pragma: no cover
        raise AssertionError("malformed inheritance file was accepted")


def test_cli_writes_the_candidates(tmp_path, capsys):
    ann = write_annotation(tmp_path / "annotated.tsv")
    out = tmp_path / "candidates.csv"
    assert v.main(["--input", str(ann), "--output", str(out)]) == 0
    assert "3 candidates" in capsys.readouterr().out
    with out.open() as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 3
    assert {"variant_id", "gene_symbol", "consequence"} <= set(rows[0])
