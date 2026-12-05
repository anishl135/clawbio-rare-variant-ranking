"""Tests for hpo-celltype-mapper (synthetic fixtures; see examples/)."""
from __future__ import annotations

import csv
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pytest
from hypothesis import given, settings, strategies as st
from inline_snapshot import snapshot

from clawbio.common import demo_runner

SKILL_DIR = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("hpo_celltype_mapper", SKILL_DIR / "hpo_celltype_mapper.py")
m = importlib.util.module_from_spec(spec)
sys.modules["hpo_celltype_mapper"] = m
spec.loader.exec_module(m)
EX = SKILL_DIR / "examples"


@pytest.fixture(scope="module")
def ctx():
    names, parents, replaced, _ = m.parse_obo_mapper(EX / "synthetic_hp.obo")
    anc = m.Anc(parents)
    terms = m.load_proband_terms(EX / "synthetic_proband_hpo.txt", names, replaced, anc)
    atlas = m.Atlas(EX / "synthetic_single_cell_type.tsv")
    sets = m.term_gene_sets(EX / "synthetic_genes_to_phenotype.txt", terms, anc, replaced)
    return names, terms, atlas, sets


def run_b(ctx, exclude=frozenset(), seed=42, n_boot=2000):
    names, terms, atlas, sets = ctx
    return m.run_mode_b(terms, names, sets, atlas, set(exclude), 0.05, 3, n_boot, 200, seed, {})


def test_bh_known_answer():
    """Source: Benjamini & Hochberg (1995) step-up procedure; p=(0.01,0.04,0.03,0.005), m=4."""
    q = m.bh([0.01, 0.04, 0.03, 0.005])
    assert q == pytest.approx([0.02, 0.04, 0.04, 0.02])


def test_specificity_rows_sum_to_one(ctx):
    atlas = ctx[2]
    assert np.allclose(atlas.spec.sum(axis=1), 1.0)


def test_seizure_maps_to_neurons_and_negatives_reported(ctx):
    tests, status_rows, _ = run_b(ctx)
    sig = {(r["hpo_id"], r["cell_type"]) for r in tests if r["status"] == "SIGNIFICANT"}
    assert ("HP:9000101", "inhibitory neuron") in sig
    statuses = {r["hpo_id"]: r["status"] for r in status_rows}
    assert statuses.get("HP:9000102") == "TERM_TOO_SMALL"     # only 2 genes
    assert statuses.get("HP:9000103") == "NO_CELL_TYPE_FOUND"  # broadly expressed gene set


def test_deterministic_with_seed(ctx):
    a, _, _ = run_b(ctx, seed=1)
    b, _, _ = run_b(ctx, seed=1)
    assert [r["p_value"] for r in a] == [r["p_value"] for r in b]


def test_leave_gene_out_removes_gene(ctx):
    _, _, sizes = run_b(ctx, exclude={"SYNGENE_A"})
    _, _, base = run_b(ctx)
    assert sizes["HP:9000101"]["in_atlas_after_exclusion"] == base["HP:9000101"]["in_atlas_after_exclusion"] - 1


def test_q_values_valid_and_order_independent(ctx):
    """Property: q in [0,1], q >= p, and results do not depend on term order."""
    names, terms, atlas, sets = ctx
    t1, _, _ = m.run_mode_b(terms, names, sets, atlas, set(), 0.05, 3, 2000, 200, 5, {})
    t2, _, _ = m.run_mode_b(list(reversed(terms)), names, sets, atlas, set(), 0.05, 3, 2000, 200, 5, {})
    for r in t1:
        assert 0.0 <= r["q_value"] <= 1.0 and r["q_value"] >= r["p_value"] - 1e-12
    key = lambda r: (r["hpo_id"], r["cell_type"])
    assert {key(r): r["status"] for r in t1} == {key(r): r["status"] for r in t2}


def test_normal_approx_agrees_with_bootstrap_direction(ctx):
    names, terms, atlas, sets = ctx
    boot, _, _ = m.run_mode_b(terms, names, sets, atlas, set(), 0.05, 3, 4000, 200, 3, {})
    norm, _, _ = m.run_mode_b(terms, names, sets, atlas, set(), 0.05, 3, 4000, 0, 3, {})
    b = {(r["hpo_id"], r["cell_type"]): r["p_value"] for r in boot}
    n = {(r["hpo_id"], r["cell_type"]): r["p_value"] for r in norm}
    assert b[("HP:9000101", "inhibitory neuron")] < 0.01 and n[("HP:9000101", "inhibitory neuron")] < 0.01


def test_mode_a_table(tmp_path, ctx):
    names, terms = ctx[0], ctx[1]
    table = tmp_path / "assoc.tsv"
    with table.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["hpo_id", "cell_type", "p_value", "q_value", "atlas"])
        w.writerow(["HP:9000101", "inhibitory neuron", "1e-6", "1e-4", "synthetic"])
        w.writerow(["HP:9000103", "astrocyte", "0.2", "0.6", "synthetic"])
    tests, status = m.run_mode_a(terms, names, table, 0.05, {})
    st = {r["hpo_id"]: r["status"] for r in status}
    assert any(r["status"] == "SIGNIFICANT" for r in tests)
    assert st["HP:9000103"] == "NO_CELL_TYPE_FOUND" and st["HP:9000102"] == "TERM_NOT_IN_TABLE"


def test_demo_end_to_end(tmp_path):
    assert m.main(["--demo", "--output", str(tmp_path), "--n-boot", "2000"]) == 0
    for f in ["report.md", "result.json", "tables/celltypes_per_phenotype.csv", "figures/hpo_celltype_heatmap.png",
              "reproducibility/checksums.sha256"]:
        assert (tmp_path / f).exists(), f
    report = (tmp_path / "report.md").read_text()
    assert "NO_CELL_TYPE_FOUND" in report and "It is not a medical device" in report
    res = json.loads((tmp_path / "result.json").read_text())
    assert res["mode"] == "B_bootstrap" and res["reference_provenance"]["specificity_source"]["sha256"]
    cmds = (tmp_path / "reproducibility" / "commands.sh").read_text()
    assert "$OUTPUT_DIR" in cmds and "/home/" not in cmds


@given(pvals=st.lists(st.floats(0.0, 1.0, allow_nan=False, allow_infinity=False), min_size=1, max_size=25))
@settings(deadline=None)
def test_bh_properties_hypothesis(pvals):
    """Property (Hypothesis): BH q-values stay in [0, 1], are >= raw p, and preserve order."""
    qvals = m.bh(pvals)
    assert len(qvals) == len(pvals)
    for p, q in zip(pvals, qvals):
        assert p - 1e-12 <= q <= 1.0 + 1e-12
    for i in range(len(pvals)):
        for j in range(len(pvals)):
            if pvals[i] <= pvals[j]:
                assert qvals[i] <= qvals[j] + 1e-12


# ── High/medium regressions: mode mixing, term order, inputs, provenance ──


def test_term_table_category_is_used(tmp_path):
    names, parents, replaced, _ = m.parse_obo_mapper(EX / "synthetic_hp.obo")
    anc = m.Anc(parents)
    table = tmp_path / "terms.csv"
    table.write_text(
        "hpo_id,status,category\n"
        "HP:9000101,observed,phenotypic_abnormality\n"
        "HP:0000006,observed,inheritance\n"
        "HP:9000102,observed,onset\n"
    )
    assert m.load_proband_terms(table, names, replaced, anc) == ["HP:9000101"]


def test_term_table_obo_version_mismatch_is_refused(tmp_path, capsys):
    table = tmp_path / "terms.csv"
    table.write_text(
        "hpo_id,status,category,source_version\n"
        "HP:9000101,observed,phenotypic_abnormality,other-release\n"
    )
    with pytest.raises(SystemExit):
        m.main([
            "--input", str(table), "--hpo-obo", str(EX / "synthetic_hp.obo"),
            "--specificity-source", str(EX / "synthetic_single_cell_type.tsv"),
            "--gene-annotations", str(EX / "synthetic_genes_to_phenotype.txt"),
            "--output", str(tmp_path / "out"),
        ])
    assert "HPO release" in capsys.readouterr().err


def test_both_modes_are_refused(tmp_path, capsys):
    table = tmp_path / "assoc.tsv"
    table.write_text("hpo_id\tcell_type\tp_value\tq_value\tatlas\nHP:9000101\tinhibitory neuron\t1e-6\t1e-4\tsynthetic\n")
    with pytest.raises(SystemExit):
        m.main(["--demo", "--association-table", str(table), "--output", str(tmp_path / "out")])
    assert "not both" in capsys.readouterr().err


def test_reversed_terms_give_same_p_values(ctx):
    names, terms, atlas, sets = ctx
    a, _, _ = m.run_mode_b(terms, names, sets, atlas, set(), 0.05, 3, 2000, 200, 5, {})
    b, _, _ = m.run_mode_b(list(reversed(terms)), names, sets, atlas, set(), 0.05, 3, 2000, 200, 5, {})
    key = lambda r: (r["hpo_id"], r["cell_type"])
    assert {key(r): (r["p_value"], r["q_value"]) for r in a} == {key(r): (r["p_value"], r["q_value"]) for r in b}


def test_wrong_gene_annotation_header_fails_cleanly(tmp_path, capsys):
    bad = tmp_path / "bad.txt"
    bad.write_text("wrong\tother\nx\ty\n")
    rc = m.main([
        "--input", str(EX / "synthetic_proband_hpo.txt"), "--hpo-obo", str(EX / "synthetic_hp.obo"),
        "--specificity-source", str(EX / "synthetic_single_cell_type.tsv"),
        "--gene-annotations", str(bad), "--output", str(tmp_path / "out"),
    ])
    assert rc == 2
    assert "hpo_id" in capsys.readouterr().err


def test_mode_a_missing_q_is_refused(tmp_path):
    table = tmp_path / "assoc.tsv"
    table.write_text("hpo_id\tcell_type\tp_value\tq_value\tatlas\nHP:9000101\tinhibitory neuron\t1e-6\t\tsynthetic\n")
    with pytest.raises(ValueError, match="q_value"):
        m.run_mode_a(["HP:9000101"], {"HP:9000101": "x"}, table, 0.05, {})


def test_checksums_cover_the_reproducibility_bundle(tmp_path):
    assert m.main(["--demo", "--output", str(tmp_path)]) == 0
    text = (tmp_path / "reproducibility" / "checksums.sha256").read_text()
    assert "reproducibility/commands.sh" in text
    assert "reproducibility/environment.yml" in text


def test_demo_repro_records_all_run_parameters(tmp_path):
    assert m.main(["--demo", "--seed", "1", "--fdr", "0.1", "--output", str(tmp_path)]) == 0
    cmds = (tmp_path / "reproducibility" / "commands.sh").read_text().replace("\\\n", " ")
    tokens = cmds.split()
    for flag, value in (("--seed", "1"), ("--fdr", "0.1"), ("--min-expr", "1.0"), ("--boot-max-genes", "200")):
        assert flag in tokens
        assert tokens[tokens.index(flag) + 1] == value


def test_demo_result_records_min_expr_and_versions(tmp_path):
    assert m.main(["--demo", "--output", str(tmp_path)]) == 0
    res = json.loads((tmp_path / "result.json").read_text())
    assert res["min_expr"] == 1.0
    assert res["atlas_version"] == "synthetic"
    assert res["gene_annotations_version"].startswith("sha256:")


def test_cl_map_maps_cell_types(ctx):
    names, terms, atlas, sets = ctx
    tests, _, _ = m.run_mode_b(terms, names, sets, atlas, set(), 0.05, 3, 2000, 200, 5,
                               {"inhibitory neuron": "CL:0000498"})
    row = next(r for r in tests if r["hpo_id"] == "HP:9000101" and r["cell_type"] == "inhibitory neuron")
    assert row["cl_id"] == "CL:0000498"


@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    assert demo_runner.demo_outputs("hpo-celltype-mapper", tmp_path, float_digits=6) == snapshot({'report.md': """\
# HPO Cell-Type Mapper Report

**Mode**: B_bootstrap (SYNTHETIC DEMO)  \n\
**Atlas / table**: synthetic_single_cell_type.tsv  \n\
**FDR threshold**: 0.05  \n\
**Tests**: 24 term x cell-type tests (BH across all)  \n\

## HP:9000101 SYNTHETIC seizure

| cell type | cl_id | fold | p | q |
|---|---|---|---|---|
| excitatory neuron | UNMAPPED | 2.0772 | 0.0002 | 0.0024 |
| inhibitory neuron | UNMAPPED | 2.9912 | 9.999e-05 | 0.0024 |

## HP:9000102 SYNTHETIC focal seizure

**TERM_TOO_SMALL**

## HP:9000103 SYNTHETIC developmental delay

**NO_CELL_TYPE_FOUND**: no cell type reached FDR <= 0.05. This is reported as a valid negative result.

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'result.json': """\
{
  "skill": "hpo-celltype-mapper",
  "version": "0.1.0",
  "generated_utc": "<TIMESTAMP>",
  "demo": true,
  "input": "synthetic_proband_hpo.txt",
  "hpo_version": "synthetic-demo-2026-12-05",
  "fdr": 0.05,
  "proband_terms": [
    "HP:9000101",
    "HP:9000102",
    "HP:9000103"
  ],
  "excluded_genes": [],
  "atlas_version": "synthetic",
  "reference_provenance": {
    "input": {
      "file": "synthetic_proband_hpo.txt",
      "sha256": "c4fc00e776b86925c6c22fca6a738233731dfa3c6a648b038ba2e562c16666ad"
    },
    "hpo_obo": {
      "file": "synthetic_hp.obo",
      "sha256": "6f4a26513a06dfa5ab30dabb72a7f469794daa4cca4a1541b764d18e6b45be33"
    },
    "association_table": null,
    "specificity_source": {
      "file": "synthetic_single_cell_type.tsv",
      "sha256": "537351fb49407d93d4628d48a1fd621dc097e9efecbfb05ba5c146fcfba34c50"
    },
    "gene_annotations": {
      "file": "synthetic_genes_to_phenotype.txt",
      "sha256": "ff62d55842c6e69b395fba832ba4070aa986b39e9903f993d4cd0174fe7750e9"
    },
    "cl_map": null
  },
  "gene_annotations_sha256": "ff62d55842c6e69b395fba832ba4070aa986b39e9903f993d4cd0174fe7750e9",
  "gene_annotations_version": "sha256:ff62d55842c6",
  "mode": "B_bootstrap",
  "atlas": "synthetic_single_cell_type.tsv",
  "atlas_sha256": "537351fb49407d93d4628d48a1fd621dc097e9efecbfb05ba5c146fcfba34c50",
  "atlas_genes_expressed": 130,
  "atlas_cell_types": 12,
  "gene_set_sizes": {
    "HP:9000101": {
      "annotated": 12,
      "in_atlas_after_exclusion": 12
    },
    "HP:9000102": {
      "annotated": 2,
      "in_atlas_after_exclusion": 2
    },
    "HP:9000103": {
      "annotated": 10,
      "in_atlas_after_exclusion": 10
    }
  },
  "seed": 42,
  "n_boot": 10000,
  "min_genes": 3,
  "min_expr": 1.0,
  "boot_max_genes": 200,
  "terms": {
    "HP:9000101": {
      "significant_cell_types": [
        "excitatory neuron",
        "inhibitory neuron"
      ],
      "status": "SIGNIFICANT"
    },
    "HP:9000102": {
      "significant_cell_types": [],
      "status": "TERM_TOO_SMALL"
    },
    "HP:9000103": {
      "significant_cell_types": [],
      "status": "NO_CELL_TYPE_FOUND"
    }
  },
  "n_tests": 24,
  "disclaimer": "ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions."
}\
""", 'tables/celltype_tests_all.csv': """\
hpo_id,hpo_label,cell_type,cl_id,atlas,n_genes_in_set,fold_enrichment,p_value,q_value,method,excluded_genes,status
HP:9000101,SYNTHETIC seizure,astrocyte,UNMAPPED,synthetic_single_cell_type.tsv,12,0.6712,0.9939,1,B_bootstrap(n_boot=10000),,NOT_SIGNIFICANT
HP:9000101,SYNTHETIC seizure,cardiomyocyte,UNMAPPED,synthetic_single_cell_type.tsv,12,0.2805,1,1,B_bootstrap(n_boot=10000),,NOT_SIGNIFICANT
HP:9000101,SYNTHETIC seizure,chondrocyte,UNMAPPED,synthetic_single_cell_type.tsv,12,0.6076,0.8081,1,B_bootstrap(n_boot=10000),,NOT_SIGNIFICANT
HP:9000101,SYNTHETIC seizure,endothelial cell,UNMAPPED,synthetic_single_cell_type.tsv,12,0.551,1,1,B_bootstrap(n_boot=10000),,NOT_SIGNIFICANT
HP:9000101,SYNTHETIC seizure,excitatory neuron,UNMAPPED,synthetic_single_cell_type.tsv,12,2.077,0.0002,0.0024,B_bootstrap(n_boot=10000),,SIGNIFICANT
HP:9000101,SYNTHETIC seizure,fibroblast,UNMAPPED,synthetic_single_cell_type.tsv,12,0.8451,0.7707,1,B_bootstrap(n_boot=10000),,NOT_SIGNIFICANT
HP:9000101,SYNTHETIC seizure,hepatocyte,UNMAPPED,synthetic_single_cell_type.tsv,12,0.3606,1,1,B_bootstrap(n_boot=10000),,NOT_SIGNIFICANT
HP:9000101,SYNTHETIC seizure,inhibitory neuron,UNMAPPED,synthetic_single_cell_type.tsv,12,2.991,9.999e-05,0.0024,B_bootstrap(n_boot=10000),,SIGNIFICANT
HP:9000101,SYNTHETIC seizure,kupffer cell,UNMAPPED,synthetic_single_cell_type.tsv,12,0.5845,0.9999,1,B_bootstrap(n_boot=10000),,NOT_SIGNIFICANT
HP:9000101,SYNTHETIC seizure,microglia,UNMAPPED,synthetic_single_cell_type.tsv,12,0.5711,1,1,B_bootstrap(n_boot=10000),,NOT_SIGNIFICANT
HP:9000101,SYNTHETIC seizure,oligodendrocyte,UNMAPPED,synthetic_single_cell_type.tsv,12,0.489,1,1,B_bootstrap(n_boot=10000),,NOT_SIGNIFICANT
HP:9000101,SYNTHETIC seizure,t cell,UNMAPPED,synthetic_single_cell_type.tsv,12,0.6267,0.9995,1,B_bootstrap(n_boot=10000),,NOT_SIGNIFICANT
HP:9000103,SYNTHETIC developmental delay,astrocyte,UNMAPPED,synthetic_single_cell_type.tsv,10,1.092,0.2302,0.6932,B_bootstrap(n_boot=10000),,NOT_SIGNIFICANT
HP:9000103,SYNTHETIC developmental delay,cardiomyocyte,UNMAPPED,synthetic_single_cell_type.tsv,10,0.6317,0.6932,1,B_bootstrap(n_boot=10000),,NOT_SIGNIFICANT
HP:9000103,SYNTHETIC developmental delay,chondrocyte,UNMAPPED,synthetic_single_cell_type.tsv,10,0.8613,0.5315,1,B_bootstrap(n_boot=10000),,NOT_SIGNIFICANT
HP:9000103,SYNTHETIC developmental delay,endothelial cell,UNMAPPED,synthetic_single_cell_type.tsv,10,1.09,0.2311,0.6932,B_bootstrap(n_boot=10000),,NOT_SIGNIFICANT
HP:9000103,SYNTHETIC developmental delay,excitatory neuron,UNMAPPED,synthetic_single_cell_type.tsv,10,1.096,0.2988,0.7967,B_bootstrap(n_boot=10000),,NOT_SIGNIFICANT
HP:9000103,SYNTHETIC developmental delay,fibroblast,UNMAPPED,synthetic_single_cell_type.tsv,10,0.9395,0.5794,1,B_bootstrap(n_boot=10000),,NOT_SIGNIFICANT
HP:9000103,SYNTHETIC developmental delay,hepatocyte,UNMAPPED,synthetic_single_cell_type.tsv,10,0.8119,0.4582,0.9996,B_bootstrap(n_boot=10000),,NOT_SIGNIFICANT
HP:9000103,SYNTHETIC developmental delay,inhibitory neuron,UNMAPPED,synthetic_single_cell_type.tsv,10,1.334,0.1661,0.6932,B_bootstrap(n_boot=10000),,NOT_SIGNIFICANT
HP:9000103,SYNTHETIC developmental delay,kupffer cell,UNMAPPED,synthetic_single_cell_type.tsv,10,1.091,0.2169,0.6932,B_bootstrap(n_boot=10000),,NOT_SIGNIFICANT
HP:9000103,SYNTHETIC developmental delay,microglia,UNMAPPED,synthetic_single_cell_type.tsv,10,1.11,0.1616,0.6932,B_bootstrap(n_boot=10000),,NOT_SIGNIFICANT
HP:9000103,SYNTHETIC developmental delay,oligodendrocyte,UNMAPPED,synthetic_single_cell_type.tsv,10,0.9657,0.372,0.8927,B_bootstrap(n_boot=10000),,NOT_SIGNIFICANT
HP:9000103,SYNTHETIC developmental delay,t cell,UNMAPPED,synthetic_single_cell_type.tsv,10,1.173,0.06379,0.5103,B_bootstrap(n_boot=10000),,NOT_SIGNIFICANT
""", 'tables/celltypes_per_phenotype.csv': """\
hpo_id,hpo_label,cell_type,cl_id,atlas,n_genes_in_set,fold_enrichment,p_value,q_value,method,excluded_genes,status
HP:9000101,SYNTHETIC seizure,excitatory neuron,UNMAPPED,synthetic_single_cell_type.tsv,12,2.077,0.0002,0.0024,B_bootstrap(n_boot=10000),,SIGNIFICANT
HP:9000101,SYNTHETIC seizure,inhibitory neuron,UNMAPPED,synthetic_single_cell_type.tsv,12,2.991,9.999e-05,0.0024,B_bootstrap(n_boot=10000),,SIGNIFICANT
HP:9000102,SYNTHETIC focal seizure,,,synthetic_single_cell_type.tsv,2,,,,,,TERM_TOO_SMALL
HP:9000103,SYNTHETIC developmental delay,,,synthetic_single_cell_type.tsv,10,,,,,,NO_CELL_TYPE_FOUND
"""})
