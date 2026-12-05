"""Tests for hpo-gene-phenotype-matcher (synthetic fixtures; see examples/)."""
from __future__ import annotations

import csv
import importlib.util
import json
import math
import sys
from pathlib import Path

import pytest
from hypothesis import given, settings, strategies as st
from inline_snapshot import snapshot

from clawbio.common import demo_runner

SKILL_DIR = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("hpo_gene_phenotype_matcher", SKILL_DIR / "hpo_gene_phenotype_matcher.py")
m = importlib.util.module_from_spec(spec)
sys.modules["hpo_gene_phenotype_matcher"] = m
spec.loader.exec_module(m)
EX = SKILL_DIR / "examples"


@pytest.fixture(scope="module")
def setup():
    onto = m.parse_obo_matcher(EX / "synthetic_hp.obo")
    ann = m.load_annotations(EX / "synthetic_phenotype.hpoa", EX / "synthetic_genes_to_disease.txt", onto)
    proband = m.load_proband(EX / "synthetic_proband_hpo.txt", onto)
    cands = m.load_candidates(EX / "synthetic_candidates.csv")
    return onto, ann, proband, cands


def run(setup, masked=frozenset()):
    onto, ann, proband, cands = setup
    return m.match(proband, cands, onto, ann, set(masked), "T", "test", "t")


def test_proband_excludes_onset_excluded_and_resolves_obsolete(setup):
    _, _, proband, _ = setup
    assert proband == ["HP:9000101", "HP:9000102", "HP:9000103"]


def test_moi_read_from_hpoa_aspect_I(setup):
    """Known answer from fixture phenotype.hpoa: SYNDIS:0003 has aspect-I HP:0000007 (AR)."""
    _, ann, _, _ = setup
    assert ann.disease_moi["SYNDIS:0003"] == {"AR"}


@pytest.mark.parametrize("inh,mois,expected", [
    ("de_novo", {"AD"}, "CONSISTENT"), ("de_novo", {"AR"}, "INCONSISTENT"),
    ("de_novo", {"XL"}, "CONSISTENT"), ("de_novo", {"AD", "AR"}, "CONSISTENT"),
    ("inherited_het", {"AR"}, "INCONSISTENT"), ("inherited_het", {"XL"}, "CONSISTENT"),
    ("compound_het", {"AR"}, "CONSISTENT"), ("compound_het", set(), "UNKNOWN"),
    ("biallelic_hom", {"AD"}, "INCONSISTENT"), ("biallelic_hom", {"XL"}, "INCONSISTENT"),
    ("biallelic_hom", set(), "UNKNOWN"), ("hemizygous", {"XL"}, "CONSISTENT"),
    ("hemizygous", {"AD"}, "INCONSISTENT"), ("unknown", {"AD"}, "UNKNOWN"), ("de_novo", set(), "UNKNOWN"),
])
def test_moi_consistency_table(inh, mois, expected):
    """Known answer aligned with the documented table: no MOI is UNKNOWN, not consistent."""
    assert m.moi_consistency(inh, mois) == expected


def test_best_matching_gene_gets_points(setup):
    res = run(setup)
    a = res["genes"]["SYNGENE_A"]
    assert a["status"] == "OK" and a["points_P"] > 0
    assert res["genes"]["SYNGENE_G"]["points_P"] == 0  # cardiac gene, neuro proband


def test_unannotated_gene_is_zero_not_negative(setup):
    g = run(setup)["genes"]["SYNGENE_D"]
    assert g["status"] == "NO_DISEASE_ANNOTATION" and g["points_P"] == 0.0


def test_masking_never_increases_score(setup):
    """Property: masking a gene's annotations never increases its similarity or points."""
    base = run(setup)["genes"]
    for gene in base:
        masked = run(setup, {gene})["genes"][gene]
        assert masked["similarity"] <= base[gene]["similarity"]
        assert masked["points_P"] <= base[gene]["points_P"]
        assert masked["status"] == "GENE_MASKED"


def test_points_bounded_and_evidence_one_row_per_variant(setup):
    res = run(setup)
    assert all(0.0 <= g["points_P"] <= 2.0 for g in res["genes"].values())
    assert len(res["evidence"]) == len(setup[3])
    assert {e["block"] for e in res["evidence"]} == {"P"}


def test_inconsistent_het_in_recessive_gene_flagged(setup):
    rows = {r["variant_id"]: r for r in run(setup)["moi"]}
    assert rows["SYN_V002"]["moi_status"] == "INCONSISTENT"  # inherited_het in AR-only SYNGENE_C
    assert rows["SYN_V003"]["moi_status"] == "CONSISTENT"    # de novo in AD SYNGENE_A


def test_demo_end_to_end(tmp_path):
    assert m.main(["--demo", "--output", str(tmp_path)]) == 0
    for f in ["report.md", "result.json", "tables/gene_phenotype_match.csv", "tables/moi_consistency.csv",
              "tables/evidence_rows.csv", "reproducibility/checksums.sha256"]:
        assert (tmp_path / f).exists(), f
    assert "It is not a medical device" in (tmp_path / "report.md").read_text()
    res = json.loads((tmp_path / "result.json").read_text())
    assert res["proband_terms"] and res["reference_provenance"]["phenotype_hpoa"]["sha256"]
    cmds = (tmp_path / "reproducibility" / "commands.sh").read_text()
    assert "$OUTPUT_DIR" in cmds and "/home/" not in cmds


@given(
    val=st.floats(-1e6, 1e6, allow_nan=False, allow_infinity=False),
    pop=st.lists(st.floats(-1e6, 1e6, allow_nan=False, allow_infinity=False), min_size=1, max_size=30),
)
@settings(deadline=None)
def test_percentile_bounds_hypothesis(val, pop):
    """Property (Hypothesis): empirical mid-rank percentile is always in [0, 100]."""
    pct = m.percentile(val, pop)
    assert 0.0 <= pct <= 100.0
    assert 0.0 <= m.points_for(pct) <= 2.0


# ── High/medium regressions: gene IDs, masked null, term table, audit, repro ──


def test_normalise_gene_id_prefix_and_ensembl_version():
    assert m.normalise_gene_id("NCBIGene:64170") == "64170"
    assert m.normalise_gene_id("ENSG00000123456.12") == "ENSG00000123456"
    assert m.normalise_gene_id("SYNG53011043") == "SYNG53011043"


def test_gene_id_only_candidate_resolves(tmp_path):
    cands = tmp_path / "c.csv"
    cands.write_text("variant_id,gene_id,inheritance\nV1,SYNG53011043,de_novo\n")
    out = tmp_path / "out"
    assert m.main([
        "--input", str(EX / "synthetic_proband_hpo.txt"), "--candidates", str(cands),
        "--hpo-obo", str(EX / "synthetic_hp.obo"), "--phenotype-hpoa", str(EX / "synthetic_phenotype.hpoa"),
        "--genes-to-disease", str(EX / "synthetic_genes_to_disease.txt"), "--output", str(out),
    ]) == 0
    res = json.loads((out / "result.json").read_text())
    assert "SYNGENE_A" in res["genes"]
    assert res["genes"]["SYNGENE_A"]["status"] == "OK"
    assert res["moi"][0]["gene_symbol"] == "SYNGENE_A"


def test_gene_id_beats_a_stale_symbol(tmp_path):
    cands = tmp_path / "c.csv"
    cands.write_text("variant_id,gene_symbol,gene_id,inheritance\nV1,OLD_SYMBOL,SYNG53011043,de_novo\n")
    out = tmp_path / "out"
    assert m.main([
        "--input", str(EX / "synthetic_proband_hpo.txt"), "--candidates", str(cands),
        "--hpo-obo", str(EX / "synthetic_hp.obo"), "--phenotype-hpoa", str(EX / "synthetic_phenotype.hpoa"),
        "--genes-to-disease", str(EX / "synthetic_genes_to_disease.txt"), "--output", str(out),
    ]) == 0
    res = json.loads((out / "result.json").read_text())
    assert "SYNGENE_A" in res["genes"]


def test_candidate_without_gene_fields_does_not_crash(tmp_path):
    cands = tmp_path / "c.csv"
    cands.write_text("variant_id,inheritance\nV1,unknown\n")
    out = tmp_path / "out"
    assert m.main([
        "--input", str(EX / "synthetic_proband_hpo.txt"), "--candidates", str(cands),
        "--hpo-obo", str(EX / "synthetic_hp.obo"), "--phenotype-hpoa", str(EX / "synthetic_phenotype.hpoa"),
        "--genes-to-disease", str(EX / "synthetic_genes_to_disease.txt"), "--output", str(out),
    ]) == 0
    res = json.loads((out / "result.json").read_text())
    assert res["genes"]["V1"]["status"] == "NO_DISEASE_ANNOTATION"


def test_masking_removes_gene_from_null_population(setup):
    base = run(setup)["n_population"]
    masked = run(setup, {"SYNGENE_A"})["n_population"]
    assert masked == base - 1


def test_term_table_category_is_used(tmp_path):
    onto = m.parse_obo_matcher(EX / "synthetic_hp.obo")
    table = tmp_path / "terms.csv"
    table.write_text(
        "hpo_id,status,category\n"
        "HP:9000101,observed,phenotypic_abnormality\n"
        "HP:9000102,observed,onset\n"
        "HP:0003593,observed,onset\n"
    )
    assert m.load_proband(table, onto) == ["HP:9000101"]


def test_term_table_obo_version_mismatch_is_refused(tmp_path, capsys):
    table = tmp_path / "terms.csv"
    table.write_text("hpo_id,status,category,source_version\nHP:9000101,observed,phenotypic_abnormality,other-release\n")
    with pytest.raises(SystemExit):
        m.main([
            "--input", str(table), "--candidates", str(EX / "synthetic_candidates.csv"),
            "--hpo-obo", str(EX / "synthetic_hp.obo"), "--phenotype-hpoa", str(EX / "synthetic_phenotype.hpoa"),
            "--genes-to-disease", str(EX / "synthetic_genes_to_disease.txt"), "--output", str(tmp_path / "out"),
        ])
    assert "HPO release" in capsys.readouterr().err


def test_checksums_cover_the_reproducibility_bundle(tmp_path):
    assert m.main(["--demo", "--output", str(tmp_path)]) == 0
    text = (tmp_path / "reproducibility" / "checksums.sha256").read_text()
    assert "reproducibility/commands.sh" in text
    assert "reproducibility/environment.yml" in text


def test_demo_repro_records_mask_genes(tmp_path):
    assert m.main(["--demo", "--mask-genes", "SYNGENE_A", "--output", str(tmp_path)]) == 0
    cmds = (tmp_path / "reproducibility" / "commands.sh").read_text().replace("\\\n", " ")
    tokens = cmds.split()
    assert "--mask-genes" in tokens and tokens[tokens.index("--mask-genes") + 1] == "SYNGENE_A"


def test_gene_match_csv_includes_matched_pairs(tmp_path):
    assert m.main(["--demo", "--output", str(tmp_path)]) == 0
    with (tmp_path / "tables" / "gene_phenotype_match.csv").open() as fh:
        rows = {r["gene_symbol"]: r for r in csv.DictReader(fh)}
    assert "matched_pairs" in rows["SYNGENE_A"]
    assert "HP:9000102" in rows["SYNGENE_A"]["matched_pairs"]
    assert rows["SYNGENE_C"]["matched_pairs"] == ""


def test_official_hpoa_comment_header_is_parsed(tmp_path):
    hpoa = tmp_path / "phenotype.hpoa"
    hpoa.write_text(
        "#description: test\n#version: test\n"
        "database_id\tdisease_name\tqualifier\thpo_id\treference\tevidence\tonset\tfrequency\tsex\tmodifier\taspect\tbiocuration\n"
        "SYNDIS:1\tDisease\t\tHP:9000101\t-\tTAS\t\t\t\t\tP\tTEST\n"
    )
    g2d = tmp_path / "genes_to_disease.txt"
    g2d.write_text(
        "ncbi_gene_id\tgene_symbol\tassociation_type\tdisease_id\tsource\n"
        "1\tGENE\tMENDELIAN\tSYNDIS:1\tTEST\n"
    )
    onto = m.parse_obo_matcher(EX / "synthetic_hp.obo")
    ann = m.load_annotations(hpoa, g2d, onto)
    assert ann.disease_terms["SYNDIS:1"] == {"HP:9000101"}
    assert ann.gene_diseases["GENE"] == {"SYNDIS:1"}


def test_known_answer_resnik_bma():
    """Known answer: two diseases, one term each -> IC = -ln(1/2); BMA for a matching term = ln(2)."""
    onto = m.MatcherOntology(
        names={"HP:0000001": "All", "HP:0000118": "Phenotypic abnormality",
               "HP:9000001": "A", "HP:9000002": "B"},
        parents={"HP:0000118": ["HP:0000001"], "HP:9000001": ["HP:0000118"],
                 "HP:9000002": ["HP:0000118"]},
        replaced_by={}, alt={}, version="test",
    )
    ann = m.Annotations(
        disease_terms={"D1": {"HP:9000001"}, "D2": {"HP:9000002"}},
        disease_moi={}, disease_name={}, gene_diseases={"G1": {"D1"}}, gene_id_symbol={},
    )
    sim = m.Similarity(onto, ann)
    assert sim.bma(["HP:9000001"], "D1") == pytest.approx(math.log(2))
    assert sim.gene_score(["HP:9000001"], "G1", set())[0] == pytest.approx(math.log(2))


def test_wrong_candidates_header_fails_cleanly(tmp_path, capsys):
    bad = tmp_path / "bad.csv"
    bad.write_text("wrong\tother\nx\ty\n")
    rc = m.main([
        "--input", str(EX / "synthetic_proband_hpo.txt"), "--candidates", str(bad),
        "--hpo-obo", str(EX / "synthetic_hp.obo"), "--phenotype-hpoa", str(EX / "synthetic_phenotype.hpoa"),
        "--genes-to-disease", str(EX / "synthetic_genes_to_disease.txt"), "--output", str(tmp_path / "out"),
    ])
    assert rc == 2
    assert "variant_id" in capsys.readouterr().err


def test_wrong_hpoa_header_fails_cleanly(tmp_path, capsys):
    bad = tmp_path / "bad.hpoa"
    bad.write_text("wrong\tother\nx\ty\n")
    rc = m.main([
        "--input", str(EX / "synthetic_proband_hpo.txt"), "--candidates", str(EX / "synthetic_candidates.csv"),
        "--hpo-obo", str(EX / "synthetic_hp.obo"), "--phenotype-hpoa", str(bad),
        "--genes-to-disease", str(EX / "synthetic_genes_to_disease.txt"), "--output", str(tmp_path / "out"),
    ])
    assert rc == 2
    assert "database_id" in capsys.readouterr().err


def test_wrong_g2d_header_fails_cleanly(tmp_path, capsys):
    bad = tmp_path / "bad.txt"
    bad.write_text("wrong\tother\nx\ty\n")
    rc = m.main([
        "--input", str(EX / "synthetic_proband_hpo.txt"), "--candidates", str(EX / "synthetic_candidates.csv"),
        "--hpo-obo", str(EX / "synthetic_hp.obo"), "--phenotype-hpoa", str(EX / "synthetic_phenotype.hpoa"),
        "--genes-to-disease", str(bad), "--output", str(tmp_path / "out"),
    ])
    assert rc == 2
    assert "gene_symbol" in capsys.readouterr().err


def test_demo_result_records_case_and_hpoa_version(tmp_path):
    assert m.main(["--demo", "--output", str(tmp_path)]) == 0
    res = json.loads((tmp_path / "result.json").read_text())
    assert res["case_id"] == "SYNTHETIC_CASE_01"
    assert res["masked_genes"] == []
    assert res["hpoa_version"] == "synthetic-demo-2026-12-05"


@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    assert demo_runner.demo_outputs("hpo-gene-phenotype-matcher", tmp_path, float_digits=6) == snapshot({'report.md': """\
# HPO Gene-Phenotype Matcher Report

**Input**: synthetic_proband_hpo.txt (SYNTHETIC DEMO)  \n\
**HPO annotations**: synthetic-demo-2026-12-05 (phenotype.hpoa synthetic-demo-2026-12-05)  \n\
**Proband terms**: HP:9000101 (SYNTHETIC seizure), HP:9000102 (SYNTHETIC focal seizure), HP:9000103 (SYNTHETIC developmental delay)  \n\
**Null population**: 49 genes with annotated diseases  \n\

| gene | best disease | similarity | percentile | points_P | disease MOI | status |
|---|---|---|---|---|---|---|
| SYNGENE_A | SYNDIS:0001 | 2.065 | 98.0 | +1 | AD | OK |
| SYNGENE_B | SYNDIS:0002 | 1.220 | 85.7 | +0 | AD | OK |
| SYNGENE_C | SYNDIS:0003 | 0.000 | 28.6 | +0 | AR | OK |
| SYNGENE_D | - | 0.000 | - | +0 | - | NO_DISEASE_ANNOTATION |
| SYNGENE_E | SYNDIS:0004 | 2.065 | 98.0 | +1 | AD | OK |
| SYNGENE_F | SYNDIS:0005 | 1.220 | 85.7 | +0 | AR | OK |
| SYNGENE_G | SYNDIS:0006 | 0.000 | 28.6 | +0 | XL | OK |
| SYNGENE_H | SYNDIS:0007 | 0.000 | 28.6 | +0 | AD | OK |
| SYNGENE_I | SYNDIS:0008 | 0.847 | 58.2 | +0 | AR | OK |
| SYNGENE_J | SYNDIS:0009 | 0.000 | 28.6 | +0 | AD | OK |
| SYNGENE_K | - | 0.000 | - | +0 | - | NO_DISEASE_ANNOTATION |

## Inheritance consistency

| variant | gene | genotype | disease MOI | status |
|---|---|---|---|---|
| SYN_V001 | SYNGENE_E | de_novo | AD | CONSISTENT |
| SYN_V002 | SYNGENE_C | inherited_het | AR | INCONSISTENT |
| SYN_V003 | SYNGENE_A | de_novo | AD | CONSISTENT |
| SYN_V004 | SYNGENE_H | de_novo | AD | CONSISTENT |
| SYN_V005 | SYNGENE_F | inherited_het | AR | INCONSISTENT |
| SYN_V006 | SYNGENE_G | inherited_het | XL | CONSISTENT |
| SYN_V007 | SYNGENE_B | de_novo | AD | CONSISTENT |
| SYN_V008 | SYNGENE_J | de_novo | AD | CONSISTENT |
| SYN_V009 | SYNGENE_I | compound_het | AR | CONSISTENT |
| SYN_V010 | SYNGENE_C | unknown | AR | UNKNOWN |
| SYN_V011 | SYNGENE_D | de_novo | - | UNKNOWN |
| SYN_V012 | SYNGENE_K | unknown | - | UNKNOWN |

## Top matched phenotype pairs

- **SYNGENE_A**: proband `HP:9000102` (SYNTHETIC focal seizure) matches disease term `HP:9000102` (SYNTHETIC focal seizure); MICA `HP:9000102` (SYNTHETIC focal seizure), IC 3.1987
- **SYNGENE_B**: proband `HP:9000101` (SYNTHETIC seizure) matches disease term `HP:9000101` (SYNTHETIC seizure); MICA `HP:9000101` (SYNTHETIC seizure), IC 1.4069
- **SYNGENE_E**: proband `HP:9000102` (SYNTHETIC focal seizure) matches disease term `HP:9000102` (SYNTHETIC focal seizure); MICA `HP:9000102` (SYNTHETIC focal seizure), IC 3.1987
- **SYNGENE_F**: proband `HP:9000101` (SYNTHETIC seizure) matches disease term `HP:9000101` (SYNTHETIC seizure); MICA `HP:9000101` (SYNTHETIC seizure), IC 1.4069
- **SYNGENE_I**: proband `HP:9000101` (SYNTHETIC seizure) matches disease term `HP:9000104` (SYNTHETIC microcephaly); MICA `HP:9000100` (SYNTHETIC nervous system abnormality), IC 0.8473

Genes without annotated diseases score 0 (not negative): they may be undescribed disease genes.
Points thresholds are experimental defaults.

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'result.json': """\
{
  "skill": "hpo-gene-phenotype-matcher",
  "version": "0.1.0",
  "generated_utc": "<TIMESTAMP>",
  "demo": true,
  "input": "synthetic_proband_hpo.txt",
  "hpo_version": "synthetic-demo-2026-12-05",
  "hpoa_version": "synthetic-demo-2026-12-05",
  "case_id": "SYNTHETIC_CASE_01",
  "masked_genes": [],
  "reference_provenance": {
    "input": {
      "file": "synthetic_proband_hpo.txt",
      "sha256": "c4fc00e776b86925c6c22fca6a738233731dfa3c6a648b038ba2e562c16666ad"
    },
    "candidates": {
      "file": "synthetic_candidates.csv",
      "sha256": "4eb24a8658443aca5a2ca595723cc506f46f46532b98644cc60bd58df720fb16"
    },
    "hpo_obo": {
      "file": "synthetic_hp.obo",
      "sha256": "6f4a26513a06dfa5ab30dabb72a7f469794daa4cca4a1541b764d18e6b45be33"
    },
    "phenotype_hpoa": {
      "file": "synthetic_phenotype.hpoa",
      "sha256": "3c9aa2bc91300ebb5fefc90ae971815f5ce6836ebe21503b4fe4fa9748ac9372"
    },
    "genes_to_disease": {
      "file": "synthetic_genes_to_disease.txt",
      "sha256": "503c01cfcbf29e0ab4bcca97efdce93319ebf4a6f00ba432dda3075c885c2e0c"
    }
  },
  "proband_terms": [
    "HP:9000101",
    "HP:9000102",
    "HP:9000103"
  ],
  "null_population_genes": 49,
  "thresholds": {
    "percentile_strong": 99.0,
    "points_strong": 2.0,
    "percentile_moderate": 90.0,
    "points_moderate": 1.0
  },
  "genes": {
    "SYNGENE_A": {
      "gene_symbol": "SYNGENE_A",
      "similarity": 2.0649,
      "percentile": 97.96,
      "points_P": 1.0,
      "status": "OK",
      "best_disease": "SYNDIS:0001",
      "best_disease_name": "SYNTHETIC disease of SYNGENE_A",
      "n_diseases": 1,
      "disease_moi": "AD",
      "matched_pairs": [
        {
          "proband_term": "HP:9000101",
          "disease_term": "HP:9000102",
          "mica": "HP:9000101",
          "ic": 1.4069
        },
        {
          "proband_term": "HP:9000102",
          "disease_term": "HP:9000102",
          "mica": "HP:9000102",
          "ic": 3.1987
        },
        {
          "proband_term": "HP:9000103",
          "disease_term": "HP:9000103",
          "mica": "HP:9000103",
          "ic": 1.5892
        }
      ]
    },
    "SYNGENE_B": {
      "gene_symbol": "SYNGENE_B",
      "similarity": 1.2204,
      "percentile": 85.71,
      "points_P": 0.0,
      "status": "OK",
      "best_disease": "SYNDIS:0002",
      "best_disease_name": "SYNTHETIC disease of SYNGENE_B",
      "n_diseases": 1,
      "disease_moi": "AD",
      "matched_pairs": [
        {
          "proband_term": "HP:9000101",
          "disease_term": "HP:9000101",
          "mica": "HP:9000101",
          "ic": 1.4069
        },
        {
          "proband_term": "HP:9000102",
          "disease_term": "HP:9000101",
          "mica": "HP:9000101",
          "ic": 1.4069
        },
        {
          "proband_term": "HP:9000103",
          "disease_term": "HP:9000101",
          "mica": "HP:9000100",
          "ic": 0.8473
        }
      ]
    },
    "SYNGENE_C": {
      "gene_symbol": "SYNGENE_C",
      "similarity": 0.0,
      "percentile": 28.57,
      "points_P": 0.0,
      "status": "OK",
      "best_disease": "SYNDIS:0003",
      "best_disease_name": "SYNTHETIC disease of SYNGENE_C",
      "n_diseases": 1,
      "disease_moi": "AR",
      "matched_pairs": [
        {
          "proband_term": "HP:9000101",
          "disease_term": "",
          "mica": "",
          "ic": 0.0
        },
        {
          "proband_term": "HP:9000102",
          "disease_term": "",
          "mica": "",
          "ic": 0.0
        },
        {
          "proband_term": "HP:9000103",
          "disease_term": "",
          "mica": "",
          "ic": 0.0
        }
      ]
    },
    "SYNGENE_D": {
      "gene_symbol": "SYNGENE_D",
      "similarity": 0.0,
      "percentile": null,
      "points_P": 0.0,
      "status": "NO_DISEASE_ANNOTATION",
      "best_disease": "",
      "best_disease_name": "",
      "n_diseases": 0,
      "disease_moi": "",
      "matched_pairs": []
    },
    "SYNGENE_E": {
      "gene_symbol": "SYNGENE_E",
      "similarity": 2.0649,
      "percentile": 97.96,
      "points_P": 1.0,
      "status": "OK",
      "best_disease": "SYNDIS:0004",
      "best_disease_name": "SYNTHETIC disease of SYNGENE_E",
      "n_diseases": 1,
      "disease_moi": "AD",
      "matched_pairs": [
        {
          "proband_term": "HP:9000101",
          "disease_term": "HP:9000102",
          "mica": "HP:9000101",
          "ic": 1.4069
        },
        {
          "proband_term": "HP:9000102",
          "disease_term": "HP:9000102",
          "mica": "HP:9000102",
          "ic": 3.1987
        },
        {
          "proband_term": "HP:9000103",
          "disease_term": "HP:9000103",
          "mica": "HP:9000103",
          "ic": 1.5892
        }
      ]
    },
    "SYNGENE_F": {
      "gene_symbol": "SYNGENE_F",
      "similarity": 1.2204,
      "percentile": 85.71,
      "points_P": 0.0,
      "status": "OK",
      "best_disease": "SYNDIS:0005",
      "best_disease_name": "SYNTHETIC disease of SYNGENE_F",
      "n_diseases": 1,
      "disease_moi": "AR",
      "matched_pairs": [
        {
          "proband_term": "HP:9000101",
          "disease_term": "HP:9000101",
          "mica": "HP:9000101",
          "ic": 1.4069
        },
        {
          "proband_term": "HP:9000102",
          "disease_term": "HP:9000101",
          "mica": "HP:9000101",
          "ic": 1.4069
        },
        {
          "proband_term": "HP:9000103",
          "disease_term": "HP:9000101",
          "mica": "HP:9000100",
          "ic": 0.8473
        }
      ]
    },
    "SYNGENE_G": {
      "gene_symbol": "SYNGENE_G",
      "similarity": 0.0,
      "percentile": 28.57,
      "points_P": 0.0,
      "status": "OK",
      "best_disease": "SYNDIS:0006",
      "best_disease_name": "SYNTHETIC disease of SYNGENE_G",
      "n_diseases": 1,
      "disease_moi": "XL",
      "matched_pairs": [
        {
          "proband_term": "HP:9000101",
          "disease_term": "",
          "mica": "",
          "ic": 0.0
        },
        {
          "proband_term": "HP:9000102",
          "disease_term": "",
          "mica": "",
          "ic": 0.0
        },
        {
          "proband_term": "HP:9000103",
          "disease_term": "",
          "mica": "",
          "ic": 0.0
        }
      ]
    },
    "SYNGENE_H": {
      "gene_symbol": "SYNGENE_H",
      "similarity": 0.0,
      "percentile": 28.57,
      "points_P": 0.0,
      "status": "OK",
      "best_disease": "SYNDIS:0007",
      "best_disease_name": "SYNTHETIC disease of SYNGENE_H",
      "n_diseases": 1,
      "disease_moi": "AD",
      "matched_pairs": [
        {
          "proband_term": "HP:9000101",
          "disease_term": "",
          "mica": "",
          "ic": 0.0
        },
        {
          "proband_term": "HP:9000102",
          "disease_term": "",
          "mica": "",
          "ic": 0.0
        },
        {
          "proband_term": "HP:9000103",
          "disease_term": "",
          "mica": "",
          "ic": 0.0
        }
      ]
    },
    "SYNGENE_I": {
      "gene_symbol": "SYNGENE_I",
      "similarity": 0.8473,
      "percentile": 58.16,
      "points_P": 0.0,
      "status": "OK",
      "best_disease": "SYNDIS:0008",
      "best_disease_name": "SYNTHETIC disease of SYNGENE_I",
      "n_diseases": 1,
      "disease_moi": "AR",
      "matched_pairs": [
        {
          "proband_term": "HP:9000101",
          "disease_term": "HP:9000104",
          "mica": "HP:9000100",
          "ic": 0.8473
        },
        {
          "proband_term": "HP:9000102",
          "disease_term": "HP:9000104",
          "mica": "HP:9000100",
          "ic": 0.8473
        },
        {
          "proband_term": "HP:9000103",
          "disease_term": "HP:9000104",
          "mica": "HP:9000100",
          "ic": 0.8473
        }
      ]
    },
    "SYNGENE_J": {
      "gene_symbol": "SYNGENE_J",
      "similarity": 0.0,
      "percentile": 28.57,
      "points_P": 0.0,
      "status": "OK",
      "best_disease": "SYNDIS:0009",
      "best_disease_name": "SYNTHETIC disease of SYNGENE_J",
      "n_diseases": 1,
      "disease_moi": "AD",
      "matched_pairs": [
        {
          "proband_term": "HP:9000101",
          "disease_term": "",
          "mica": "",
          "ic": 0.0
        },
        {
          "proband_term": "HP:9000102",
          "disease_term": "",
          "mica": "",
          "ic": 0.0
        },
        {
          "proband_term": "HP:9000103",
          "disease_term": "",
          "mica": "",
          "ic": 0.0
        }
      ]
    },
    "SYNGENE_K": {
      "gene_symbol": "SYNGENE_K",
      "similarity": 0.0,
      "percentile": null,
      "points_P": 0.0,
      "status": "NO_DISEASE_ANNOTATION",
      "best_disease": "",
      "best_disease_name": "",
      "n_diseases": 0,
      "disease_moi": "",
      "matched_pairs": []
    }
  },
  "moi": [
    {
      "variant_id": "SYN_V001",
      "gene_symbol": "SYNGENE_E",
      "inheritance": "de_novo",
      "disease_moi": "AD",
      "moi_status": "CONSISTENT"
    },
    {
      "variant_id": "SYN_V002",
      "gene_symbol": "SYNGENE_C",
      "inheritance": "inherited_het",
      "disease_moi": "AR",
      "moi_status": "INCONSISTENT"
    },
    {
      "variant_id": "SYN_V003",
      "gene_symbol": "SYNGENE_A",
      "inheritance": "de_novo",
      "disease_moi": "AD",
      "moi_status": "CONSISTENT"
    },
    {
      "variant_id": "SYN_V004",
      "gene_symbol": "SYNGENE_H",
      "inheritance": "de_novo",
      "disease_moi": "AD",
      "moi_status": "CONSISTENT"
    },
    {
      "variant_id": "SYN_V005",
      "gene_symbol": "SYNGENE_F",
      "inheritance": "inherited_het",
      "disease_moi": "AR",
      "moi_status": "INCONSISTENT"
    },
    {
      "variant_id": "SYN_V006",
      "gene_symbol": "SYNGENE_G",
      "inheritance": "inherited_het",
      "disease_moi": "XL",
      "moi_status": "CONSISTENT"
    },
    {
      "variant_id": "SYN_V007",
      "gene_symbol": "SYNGENE_B",
      "inheritance": "de_novo",
      "disease_moi": "AD",
      "moi_status": "CONSISTENT"
    },
    {
      "variant_id": "SYN_V008",
      "gene_symbol": "SYNGENE_J",
      "inheritance": "de_novo",
      "disease_moi": "AD",
      "moi_status": "CONSISTENT"
    },
    {
      "variant_id": "SYN_V009",
      "gene_symbol": "SYNGENE_I",
      "inheritance": "compound_het",
      "disease_moi": "AR",
      "moi_status": "CONSISTENT"
    },
    {
      "variant_id": "SYN_V010",
      "gene_symbol": "SYNGENE_C",
      "inheritance": "unknown",
      "disease_moi": "AR",
      "moi_status": "UNKNOWN"
    },
    {
      "variant_id": "SYN_V011",
      "gene_symbol": "SYNGENE_D",
      "inheritance": "de_novo",
      "disease_moi": "",
      "moi_status": "UNKNOWN"
    },
    {
      "variant_id": "SYN_V012",
      "gene_symbol": "SYNGENE_K",
      "inheritance": "unknown",
      "disease_moi": "",
      "moi_status": "UNKNOWN"
    }
  ],
  "disclaimer": "ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions."
}\
""", 'tables/evidence_rows.csv': """\
case_id,variant_id,block,field,raw_value,rule,points,status,source,source_version,query_or_file,retrieved_at
SYNTHETIC_CASE_01,SYN_V001,P,hpo_similarity_percentile,97.96,percentile>=99:+2; >=90:+1; else 0,1.0,OK,HPO annotations (best disease SYNDIS:0004),synthetic-demo-2026-12-05,synthetic_phenotype.hpoa; synthetic_genes_to_disease.txt,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V002,P,hpo_similarity_percentile,28.57,percentile>=99:+2; >=90:+1; else 0,0.0,OK,HPO annotations (best disease SYNDIS:0003),synthetic-demo-2026-12-05,synthetic_phenotype.hpoa; synthetic_genes_to_disease.txt,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V003,P,hpo_similarity_percentile,97.96,percentile>=99:+2; >=90:+1; else 0,1.0,OK,HPO annotations (best disease SYNDIS:0001),synthetic-demo-2026-12-05,synthetic_phenotype.hpoa; synthetic_genes_to_disease.txt,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V004,P,hpo_similarity_percentile,28.57,percentile>=99:+2; >=90:+1; else 0,0.0,OK,HPO annotations (best disease SYNDIS:0007),synthetic-demo-2026-12-05,synthetic_phenotype.hpoa; synthetic_genes_to_disease.txt,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V005,P,hpo_similarity_percentile,85.71,percentile>=99:+2; >=90:+1; else 0,0.0,OK,HPO annotations (best disease SYNDIS:0005),synthetic-demo-2026-12-05,synthetic_phenotype.hpoa; synthetic_genes_to_disease.txt,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V006,P,hpo_similarity_percentile,28.57,percentile>=99:+2; >=90:+1; else 0,0.0,OK,HPO annotations (best disease SYNDIS:0006),synthetic-demo-2026-12-05,synthetic_phenotype.hpoa; synthetic_genes_to_disease.txt,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V007,P,hpo_similarity_percentile,85.71,percentile>=99:+2; >=90:+1; else 0,0.0,OK,HPO annotations (best disease SYNDIS:0002),synthetic-demo-2026-12-05,synthetic_phenotype.hpoa; synthetic_genes_to_disease.txt,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V008,P,hpo_similarity_percentile,28.57,percentile>=99:+2; >=90:+1; else 0,0.0,OK,HPO annotations (best disease SYNDIS:0009),synthetic-demo-2026-12-05,synthetic_phenotype.hpoa; synthetic_genes_to_disease.txt,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V009,P,hpo_similarity_percentile,58.16,percentile>=99:+2; >=90:+1; else 0,0.0,OK,HPO annotations (best disease SYNDIS:0008),synthetic-demo-2026-12-05,synthetic_phenotype.hpoa; synthetic_genes_to_disease.txt,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V010,P,hpo_similarity_percentile,28.57,percentile>=99:+2; >=90:+1; else 0,0.0,OK,HPO annotations (best disease SYNDIS:0003),synthetic-demo-2026-12-05,synthetic_phenotype.hpoa; synthetic_genes_to_disease.txt,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V011,P,hpo_similarity_percentile,,percentile>=99:+2; >=90:+1; else 0,0.0,NO_DISEASE_ANNOTATION,HPO annotations (best disease none),synthetic-demo-2026-12-05,synthetic_phenotype.hpoa; synthetic_genes_to_disease.txt,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V012,P,hpo_similarity_percentile,,percentile>=99:+2; >=90:+1; else 0,0.0,NO_DISEASE_ANNOTATION,HPO annotations (best disease none),synthetic-demo-2026-12-05,synthetic_phenotype.hpoa; synthetic_genes_to_disease.txt,<TIMESTAMP>
""", 'tables/gene_phenotype_match.csv': """\
gene_symbol,similarity,percentile,points_P,status,best_disease,best_disease_name,n_diseases,disease_moi,matched_pairs
SYNGENE_A,2.0649,97.96,1.0,OK,SYNDIS:0001,SYNTHETIC disease of SYNGENE_A,1,AD,"HP:9000101->HP:9000102(HP:9000101,1.4069);HP:9000102->HP:9000102(HP:9000102,3.1987);HP:9000103->HP:9000103(HP:9000103,1.5892)"
SYNGENE_B,1.2204,85.71,0.0,OK,SYNDIS:0002,SYNTHETIC disease of SYNGENE_B,1,AD,"HP:9000101->HP:9000101(HP:9000101,1.4069);HP:9000102->HP:9000101(HP:9000101,1.4069);HP:9000103->HP:9000101(HP:9000100,0.8473)"
SYNGENE_C,0.0,28.57,0.0,OK,SYNDIS:0003,SYNTHETIC disease of SYNGENE_C,1,AR,
SYNGENE_D,0.0,,0.0,NO_DISEASE_ANNOTATION,,,0,,
SYNGENE_E,2.0649,97.96,1.0,OK,SYNDIS:0004,SYNTHETIC disease of SYNGENE_E,1,AD,"HP:9000101->HP:9000102(HP:9000101,1.4069);HP:9000102->HP:9000102(HP:9000102,3.1987);HP:9000103->HP:9000103(HP:9000103,1.5892)"
SYNGENE_F,1.2204,85.71,0.0,OK,SYNDIS:0005,SYNTHETIC disease of SYNGENE_F,1,AR,"HP:9000101->HP:9000101(HP:9000101,1.4069);HP:9000102->HP:9000101(HP:9000101,1.4069);HP:9000103->HP:9000101(HP:9000100,0.8473)"
SYNGENE_G,0.0,28.57,0.0,OK,SYNDIS:0006,SYNTHETIC disease of SYNGENE_G,1,XL,
SYNGENE_H,0.0,28.57,0.0,OK,SYNDIS:0007,SYNTHETIC disease of SYNGENE_H,1,AD,
SYNGENE_I,0.8473,58.16,0.0,OK,SYNDIS:0008,SYNTHETIC disease of SYNGENE_I,1,AR,"HP:9000101->HP:9000104(HP:9000100,0.8473);HP:9000102->HP:9000104(HP:9000100,0.8473);HP:9000103->HP:9000104(HP:9000100,0.8473)"
SYNGENE_J,0.0,28.57,0.0,OK,SYNDIS:0009,SYNTHETIC disease of SYNGENE_J,1,AD,
SYNGENE_K,0.0,,0.0,NO_DISEASE_ANNOTATION,,,0,,
""", 'tables/moi_consistency.csv': """\
variant_id,gene_symbol,inheritance,disease_moi,moi_status
SYN_V001,SYNGENE_E,de_novo,AD,CONSISTENT
SYN_V002,SYNGENE_C,inherited_het,AR,INCONSISTENT
SYN_V003,SYNGENE_A,de_novo,AD,CONSISTENT
SYN_V004,SYNGENE_H,de_novo,AD,CONSISTENT
SYN_V005,SYNGENE_F,inherited_het,AR,INCONSISTENT
SYN_V006,SYNGENE_G,inherited_het,XL,CONSISTENT
SYN_V007,SYNGENE_B,de_novo,AD,CONSISTENT
SYN_V008,SYNGENE_J,de_novo,AD,CONSISTENT
SYN_V009,SYNGENE_I,compound_het,AR,CONSISTENT
SYN_V010,SYNGENE_C,unknown,AR,UNKNOWN
SYN_V011,SYNGENE_D,de_novo,,UNKNOWN
SYN_V012,SYNGENE_K,unknown,,UNKNOWN
"""})
